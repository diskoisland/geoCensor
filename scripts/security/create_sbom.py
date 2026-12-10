#!/usr/bin/env python3
"""Build explicitly partial receipts from metadata; never install or restore packages.

python3 -B scripts/security/create_sbom.py --environment DIR --lockfile .github/pkg.lock
Use --allow-missing-lock only to record an explicit not_assessed result.
CRAN purl spelling/case follows package-url/purl-spec types/cran-definition.json.
"""
import argparse
import csv
import datetime
import hashlib
import io
import json
import re
import sys
import uuid
from pathlib import Path
from urllib.parse import quote, unquote, urlsplit, parse_qsl


class EvidenceError(Exception):
    pass


def reject_credentials(value):
    """Fail closed before copying raw lock bytes. Never include matched values in errors."""
    sensitive_key = re.compile(r"(?i)password|passwd|token|secret|credential|authorization|api[_-]?key|private[_-]?key|(?:^|[_-])auth(?:$|[_-])")
    patterns = [r"(?:github_pat_|gh[pousr]_)[A-Za-z0-9_]{16,}",
                r"(?:sk-(?:proj-|svcacct-)?|glpat-|pypi-|npm_|xox[baprs]-)[A-Za-z0-9_-]{20,}",
                r"(?:AKIA|ASIA)[A-Z0-9]{16}", r"-----BEGIN [^-]*PRIVATE KEY-----",
                r"(?i)\b(?:bearer|basic)\s+[A-Za-z0-9+/=_-]{12,}",
                r"(?i)\b(?:token|password|secret|credential|api[_-]?key)\s*[=:]\s*[^\s&\"',}]+"]
    if isinstance(value, dict):
        for key, item in value.items():
            if sensitive_key.search(str(key)) and item not in (None, "", [], {}, False):
                raise EvidenceError("Credential-like metadata rejected; values withheld")
            reject_credentials(str(key))
            reject_credentials(item)
    elif isinstance(value, list):
        for item in value:
            reject_credentials(item)
    elif isinstance(value, str):
        decoded = value
        for _ in range(3):
            if any(re.search(p, decoded) for p in patterns):
                raise EvidenceError("Credential-like metadata rejected; values withheld")
            for url in re.findall(r"[a-zA-Z][a-zA-Z+.-]*://[^\s<>\"']+", decoded):
                try:
                    parts = urlsplit(url)
                    if "@" in parts.netloc or parts.username is not None or parts.password is not None:
                        raise EvidenceError("Credential-bearing URL rejected; values withheld")
                    for key, val in parse_qsl(parts.query, keep_blank_values=True):
                        if val and re.search(r"(?i)(token|secret|signature|credential|password|authorization|api.?key|access.?key|x-amz|x-goog|^sig$|^key$)", key):
                            raise EvidenceError("Credential-bearing URL rejected; values withheld")
                except ValueError:
                    raise EvidenceError("Malformed URL metadata rejected; values withheld") from None
            new = unquote(decoded)
            if new == decoded:
                break
            decoded = new


def read_bytes(path, max_size=25 * 1024 * 1024):
    if not path.is_file() or path.is_symlink() or path.stat().st_size > max_size:
        raise EvidenceError("Missing, oversized, or symlink metadata input")
    return path.read_bytes()


def read_csv(path, required):
    raw = read_bytes(path)
    rows = list(csv.DictReader(io.StringIO(raw.decode("utf-8-sig"))))
    # Empty tables still need an explicit header.
    header = next(csv.reader(raw.decode("utf-8-sig").splitlines()), [])
    if not set(required) <= set(header):
        raise EvidenceError("Metadata table schema mismatch")
    reject_credentials(rows)
    return rows


def lock_records(data):
    if not isinstance(data, dict) or data.get("lockfile_version") != 1:
        raise EvidenceError("Unsupported generated lockfile format")
    packages = data.get("packages")
    if not isinstance(packages, list) or not all(isinstance(p, dict) for p in packages):
        raise EvidenceError("Unsupported generated lockfile packages format")
    records = {}
    for row in packages:
        name, version = row.get("package"), row.get("version")
        if not isinstance(name, str) or not isinstance(version, str):
            raise EvidenceError("Generated lockfile lacks package/version metadata")
        if name in records and records[name]["version"] != version:
            raise EvidenceError("Conflicting generated lockfile versions")
        records[name] = row
    return records


FLOOR_PINS = {
    "survival": ("3.5-8", 6728556, "71edf845a26714d206430b7fce91901d4d0774640ad8a46ca3b2022008df18b4"),
    "ggplot2": ("3.4.4", 3159578, "2d76ec065d3e604d019506f45b3b713ae20f38e47dbebfb5ba1648b47fe63e46"),
}


def floor_receipts(directory, observed):
    if directory is None:
        return []
    receipts = []
    for name, (version, size, expected) in FLOOR_PINS.items():
        archive = directory / (name + "_" + version + ".tar.gz")
        raw = read_bytes(archive)
        actual = hashlib.sha256(raw).hexdigest()
        if len(raw) != size or actual != expected:
            raise EvidenceError("Floor artifact failed reviewed size/SHA-256 verification")
        if name not in observed or observed[name]["version"] != version:
            raise EvidenceError("Floor artifact does not match observed installed version")
        receipts.append({"package": name, "version": version, "artifact": archive.name,
                         "url": "https://cran.r-project.org/src/contrib/Archive/" + name + "/" + archive.name,
                         "bytes": len(raw), "sha256": actual,
                         "verification": "actual_bytes_match_reviewed_official_CRAN_pin",
                         "publisher_signature_verified": False,
                         "installation_from_this_artifact_independently_proven": False})
    return receipts


def make_receipts(environment, lockfile, allow_missing=False, floor_dir=None):
    if environment.is_symlink():
        raise EvidenceError("Symlink evidence directory rejected")
    marker = environment / "SECURITY_METADATA_STATUS.json"
    if marker.exists() or marker.is_symlink():
        # A failed rerun must never leave a previous success marker active.
        marker.unlink()
    tables = {
        "packages": read_csv(environment / "packages.csv", ["package", "version", "priority", "repository", "library_role"]),
        "runtime": read_csv(environment / "runtime.csv", ["key", "value"]),
        "missing": read_csv(environment / "missing_dependencies.csv", ["package", "status"]),
        "edges": read_csv(environment / "dependency_edges.csv", ["from", "to", "kind"]),
    }
    observed = {}
    for row in tables["packages"]:
        if not re.fullmatch(r"[A-Za-z][A-Za-z0-9.]*", row["package"]) or not re.fullmatch(r"[0-9A-Za-z.+_-]+", row["version"]):
            raise EvidenceError("Invalid observed package identity")
        if row["package"] in observed:
            raise EvidenceError("Duplicate observed package identity")
        observed[row["package"]] = row
    runtime = {row["key"]: row["value"] for row in tables["runtime"]}
    if len(runtime) != len(tables["runtime"]) or not runtime.get("r_version"):
        raise EvidenceError("Runtime metadata missing or conflicting")
    raw_lock, locked = None, {}
    lock_info = {"status": "not_assessed_missing_lock", "reason": "upstream_removed_or_not_generated", "replay_guarantee": False,
                 "note": "No generated lock available; no lock was invented or re-resolved."}
    if lockfile.is_symlink():
        raise EvidenceError("Symlink lock metadata rejected")
    if lockfile.is_file():
        raw_lock = read_bytes(lockfile)
        decoded = raw_lock.decode("utf-8-sig")
        reject_credentials(decoded)
        data = json.loads(decoded)
        reject_credentials(data)
        locked = lock_records(data)
        lock_info = {"status": "preserved_after_credential_scan", "file": "generated_pkg.lock.json",
                     "bytes": len(raw_lock), "sha256": hashlib.sha256(raw_lock).hexdigest(),
                     "lockfile_version": data["lockfile_version"], "packages": len(locked),
                     "replay_guarantee": False,
                     "artifact_hashes_independently_verified": False}
    elif not allow_missing:
        raise EvidenceError("Generated lock missing; explicitly allow missing lock for not_assessed receipt")
    floor = floor_receipts(floor_dir, observed)
    floor_names = {r["package"] for r in floor}
    differences, absent = [], []
    for name, row in observed.items():
        if raw_lock is None:
            continue
        if name not in locked:
            if row["priority"] != "base":
                absent.append(name)
        elif row["version"] != locked[name]["version"]:
            differences.append({"package": name, "locked_version": locked[name]["version"],
                                "observed_version": row["version"],
                                "status": "verified_floor_artifact_override" if name in floor_names else "unresolved_version_difference"})
    reconciliation = {"status": "assessed_observed_packages" if raw_lock is not None else "not_assessed_missing_lock",
                      "version_differences": differences, "observed_nonbase_absent_from_lock": sorted(absent),
                      "floor_artifacts": floor,
                      "note": "Floor overrides require actual installed metadata; source-byte matching is not independent proof of the installation path."}
    now = datetime.datetime.now(datetime.timezone.utc).isoformat().replace("+00:00", "Z")
    scope = "Observed validation metadata only; native/system dependency closure incomplete. No safety certification or reproducible-restore guarantee."
    manifest = {"format": "geoCensor-observed-validation-v1", "captured_utc": now, "scope": scope,
                "runtime": runtime, "packages": tables["packages"], "missing_metadata": tables["missing"],
                "dependency_edges": tables["edges"], "generated_lock": lock_info,
                "lock_reconciliation": reconciliation,
                "operations": {"installed": False, "restored": False, "network_requests": False},
                "native_inventory": "partial_base_R_metadata; sf/arrow/compiler/OS closure not claimed"}
    components, refs = [], {}
    r_ref = "runtime-R"
    components.append({"type": "application", "bom-ref": r_ref, "name": "R", "version": runtime["r_version"]})
    for name, row in sorted(observed.items()):
        ref = "R-package-" + name
        refs[name] = ref
        component = {"type": "library", "bom-ref": ref, "name": name, "version": row["version"],
                     "properties": [{"name": "geoCensor:identity_basis", "value": "installed_DESCRIPTION_metadata_only"},
                                    {"name": "geoCensor:library_role", "value": row["library_role"]},
                                    {"name": "geoCensor:repository_assertion", "value": row["repository"]}]}
        # Case-sensitive CRAN type, no namespace; base R packages are not CRAN artifacts.
        if row["repository"] == "CRAN" and row["priority"] != "base":
            component["purl"] = "pkg:cran/" + quote(name, safe="") + "@" + quote(row["version"], safe="")
        components.append(component)
    for row in tables["missing"]:
        if row["package"] not in refs:
            ref = "unresolved-R-package-" + row["package"]
            refs[row["package"]] = ref
            components.append({"type": "library", "bom-ref": ref, "name": row["package"],
                               "properties": [{"name": "geoCensor:metadata_status", "value": row["status"]}]})
    root_ref = "root-package"
    root_component = {"type": "application", "bom-ref": root_ref,
                      "name": runtime.get("root_package", "unknown-root-package")}
    if runtime.get("root_version"):
        root_component["version"] = runtime["root_version"]
    graph = {ref: set() for ref in refs.values()}
    graph[r_ref] = set()
    graph[root_ref] = {r_ref}
    for edge in tables["edges"]:
        if edge["from"] in refs and edge["to"] in refs:
            graph[refs[edge["from"]]].add(refs[edge["to"]])
        elif edge["from"] == runtime.get("root_package") and edge["to"] in refs:
            graph[root_ref].add(refs[edge["to"]])
    bom = {"bomFormat": "CycloneDX", "specVersion": "1.6", "serialNumber": "urn:uuid:" + str(uuid.uuid4()),
           "version": 1, "metadata": {"timestamp": now, "component": root_component,
                       "properties": [{"name": "geoCensor:scope", "value": scope},
                       {"name": "geoCensor:schema_validation", "value": "basic_local_structure_only; external_schema_validator_not_run"}]},
           "components": components,
           "dependencies": [{"ref": key, "dependsOn": sorted(values)} for key, values in sorted(graph.items())],
           "compositions": [{"aggregate": "incomplete", "assemblies": [r_ref]}]}
    reject_credentials(manifest)
    reject_credentials(bom)
    # All checks precede preservation. Raw generated lock is preserved byte for byte.
    outputs = {"observed_validation_manifest.json": (json.dumps(manifest, indent=2) + "\n").encode(),
               "dependency_sbom.cdx.json": (json.dumps(bom, indent=2) + "\n").encode()}
    if raw_lock is not None:
        outputs["generated_pkg.lock.json"] = raw_lock
    for name in outputs:
        if (environment / name).is_symlink():
            raise EvidenceError("Refusing symlink evidence target")
    for name, content in outputs.items():
        (environment / name).write_bytes(content)
    if raw_lock is None and (environment / "generated_pkg.lock.json").exists():
        (environment / "generated_pkg.lock.json").unlink()
    allowed = {"packages.csv", "runtime.csv", "missing_dependencies.csv", "dependency_edges.csv"} | set(outputs)
    files = []
    for path in sorted(environment.iterdir()):
        if path.name not in allowed:
            raise EvidenceError("Unexpected file in dedicated metadata directory")
        content = read_bytes(path)
        reject_credentials(content.decode("utf-8-sig"))
        files.append({"path": path.name, "bytes": len(content), "sha256": hashlib.sha256(content).hexdigest()})
    marker.write_text(json.dumps({"format": "geoCensor-security-metadata-status-v1", "status": "pass",
                                  "credential_scan_passed": True, "files": files}, indent=2) + "\n", encoding="utf-8")
    print("Observed packages:", len(observed), "; generated lock:", lock_info["status"], "; version differences:", len(differences))
    return manifest, bom


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--environment", required=True, type=Path)
    parser.add_argument("--lockfile", required=True, type=Path)
    parser.add_argument("--allow-missing-lock", action="store_true")
    parser.add_argument("--floor-artifacts", type=Path)
    args = parser.parse_args()
    try:
        make_receipts(args.environment, args.lockfile, args.allow_missing_lock, args.floor_artifacts)
    except (EvidenceError, ValueError, OSError, UnicodeError, csv.Error):
        print("Environment receipt rejected or incomplete; sensitive values and parser details withheld.", file=sys.stderr)
        return 2
    return 0


if __name__ == "__main__":
    sys.exit(main())
