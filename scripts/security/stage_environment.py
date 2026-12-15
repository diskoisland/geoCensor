#!/usr/bin/env python3
"""Copy only the exact credential-scanned validation metadata. Stdlib only.

The destination root must already exist. Only one owned prefix and a fresh
label directory are created; no existing output is overwritten. This is an
integrity/privacy guard, not a sandbox for adversarial co-resident processes.
"""
from pathlib import Path, PurePosixPath
import argparse
import hashlib
import json
import os
import re
import stat

MARKER = "SECURITY_METADATA_STATUS.json"
FORMAT = "geoCensor-security-metadata-status-v1"
REQUIRED = {"packages.csv", "runtime.csv", "missing_dependencies.csv",
            "dependency_edges.csv", "observed_validation_manifest.json",
            "dependency_sbom.cdx.json"}
ALLOWED = REQUIRED | {"generated_pkg.lock.json"}
MAX_FILE_BYTES = 32 * 1024 * 1024
MAX_TOTAL_BYTES = 64 * 1024 * 1024


def reject_duplicates(pairs):
    result = {}
    for key, value in pairs:
        if key in result:
            raise ValueError("Duplicate JSON key in metadata marker")
        result[key] = value
    return result


def linked(path):
    return path.is_symlink() or getattr(path, "is_junction", lambda: False)()


def identity(path):
    if linked(path):
        raise ValueError("Linked source or destination directory is not allowed")
    info = path.stat()
    if not stat.S_ISDIR(info.st_mode):
        raise ValueError("Expected an existing directory")
    return info.st_dev, info.st_ino


def file_bytes(path, maximum):
    info = path.lstat()
    if linked(path) or not stat.S_ISREG(info.st_mode) or info.st_size > maximum:
        raise ValueError("Metadata must be bounded regular files without links")
    flags = os.O_RDONLY | getattr(os, "O_NOFOLLOW", 0)
    with os.fdopen(os.open(path, flags), "rb") as stream:
        opened = os.fstat(stream.fileno())
        if (opened.st_dev, opened.st_ino) != (info.st_dev, info.st_ino):
            raise ValueError("Metadata file identity changed while opening")
        content = stream.read(maximum + 1)
        after = os.fstat(stream.fileno())
    if len(content) > maximum or (after.st_size, after.st_mtime_ns) != (info.st_size, info.st_mtime_ns):
        raise ValueError("Metadata file changed or exceeded the size limit")
    return content


def stage(source, destination):
    source = source.absolute()
    destination = destination.absolute()
    source_id = identity(source)
    # The single allowed prefix is created inside an already existing root.
    if destination.parent.name not in {"security-artifacts", "security-environment"}:
        raise ValueError("Destination must be in an owned security metadata prefix")
    if not re.fullmatch(r"[A-Za-z0-9][A-Za-z0-9._-]{0,127}", destination.name):
        raise ValueError("Unsafe metadata label")
    anchor = destination.parent.parent
    anchor_id = identity(anchor)
    src_real = source.resolve(strict=True)
    dst_real = destination.resolve(strict=False)
    if src_real == dst_real or src_real in dst_real.parents or dst_real in src_real.parents:
        raise ValueError("Source and destination must be separate trees")
    marker_bytes = file_bytes(source / MARKER, 1024 * 1024)
    marker = json.loads(marker_bytes, object_pairs_hook=reject_duplicates)
    if set(marker) != {"format", "status", "credential_scan_passed", "files"}:
        raise ValueError("Unsupported metadata marker fields")
    if marker["format"] != FORMAT or marker["status"] != "pass" or marker["credential_scan_passed"] is not True:
        raise ValueError("A successful credential scan is required before staging")
    if not isinstance(marker["files"], list):
        raise ValueError("Missing metadata inventory")
    blobs = {}
    for item in marker["files"]:
        if not isinstance(item, dict) or set(item) != {"path", "bytes", "sha256"}:
            raise ValueError("Unsupported metadata file entry")
        name = item["path"]
        if not isinstance(name, str) or name not in ALLOWED or PurePosixPath(name).name != name:
            raise ValueError("Unexpected metadata filename")
        if name.casefold() in {x.casefold() for x in blobs}:
            raise ValueError("Duplicate metadata filename")
        if type(item["bytes"]) is not int or not 0 <= item["bytes"] <= MAX_FILE_BYTES:
            raise ValueError("Invalid metadata byte count")
        if not isinstance(item["sha256"], str) or not re.fullmatch(r"[0-9a-f]{64}", item["sha256"]):
            raise ValueError("Invalid metadata SHA256")
        content = file_bytes(source / name, MAX_FILE_BYTES)
        if len(content) != item["bytes"] or hashlib.sha256(content).hexdigest() != item["sha256"]:
            raise ValueError("Scanned metadata size or hash changed")
        blobs[name] = content
    if not REQUIRED <= blobs.keys() or sum(map(len, blobs.values())) > MAX_TOTAL_BYTES:
        raise ValueError("Incomplete or excessive metadata inventory")
    expected = set(blobs) | {MARKER}
    if {p.name for p in source.iterdir()} != expected:
        raise ValueError("Unscanned source files or directories are not allowed")
    blobs[MARKER] = marker_bytes

    def guard():
        if identity(source) != source_id or identity(anchor) != anchor_id:
            raise ValueError("Source or destination root identity changed")

    guard()
    if destination.exists() or linked(destination):
        raise ValueError("Destination already exists; previous outputs are preserved")
    if not destination.parent.exists():
        destination.parent.mkdir()  # No recursive ancestor creation.
    identity(destination.parent)
    guard()
    destination.mkdir()  # Atomic refusal if another writer already created it.
    dest_id = identity(destination)
    for name, content in blobs.items():
        guard()
        if identity(destination) != dest_id:
            raise ValueError("Destination directory identity changed")
        with (destination / name).open("xb") as stream:
            stream.write(content)
            stream.flush()
            os.fsync(stream.fileno())
        if file_bytes(destination / name, MAX_FILE_BYTES) != content:
            raise ValueError("Staged metadata readback failed")
    guard()
    if {p.name for p in destination.iterdir()} != expected:
        raise ValueError("Unexpected staged metadata member")
    return {"status": "pass", "files": len(blobs),
            "marker_sha256": hashlib.sha256(marker_bytes).hexdigest(),
            "credential_scan_passed": True}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--source", type=Path, required=True)
    parser.add_argument("--destination", type=Path, required=True)
    args = parser.parse_args()
    try:
        print(json.dumps(stage(args.source, args.destination), indent=2))
    except (AssertionError, OSError, ValueError, TypeError, KeyError) as error:
        raise SystemExit("Metadata staging refused: " + str(error)) from error


if __name__ == "__main__":
    main()
