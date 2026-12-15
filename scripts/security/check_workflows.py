#!/usr/bin/env python3
"""Narrow repository workflow-policy guard; Python standard library only.

This validates the explicit syntax used by these workflows. It is not a full
YAML parser, compromise detector, or substitute for independent release review.
"""
from pathlib import Path
import argparse, json, re

CREDENTIAL_KEYS = ('GITHUB_PAT', 'GITHUB_TOKEN', 'GH_TOKEN')
CREDENTIAL_GUARD = '''keys <- c("GITHUB_PAT", "GITHUB_TOKEN", "GH_TOKEN")
empty <- !nzchar(Sys.getenv(keys, unset = ""))
cat("Installer credential environment empty:", all(empty), "\\n")
if (!all(empty)) stop("Installer credential variables must be empty", call. = FALSE)'''


def step_blocks(lines):
    """Only explicit name/uses steps; no YAML aliases or generated steps."""
    starts = [(i, len(m.group(1))) for i, line in enumerate(lines)
              if (m := re.match(r'^(\s*)-\s+(?:name|uses)\s*:', line))]
    result = []
    for i, indent in starts:
        end = i + 1
        while end < len(lines):
            line = lines[end]
            if line.strip() and not line.lstrip().startswith('#') and len(line) - len(line.lstrip()) <= indent:
                break
            end += 1
        result.append((i, lines[i:end]))
    return result


def field(block, key):
    values = []
    for line in block:
        match = re.match(r'^\s*(?:-\s*)?' + re.escape(key) + r'\s*:\s*(.*?)\s*$', line)
        if match:
            values.append(match.group(1).split(' #', 1)[0].strip())
    return values[0] if len(values) == 1 else None


def child_mapping(block, key):
    found = []
    for i, line in enumerate(block):
        match = re.match(r'^(\s*)' + re.escape(key) + r'\s*:\s*$', line)
        if not match:
            continue
        indent = len(match.group(1)); entries = {}; valid = True
        for following in block[i + 1:]:
            if not following.strip() or following.lstrip().startswith('#'):
                continue
            if len(following) - len(following.lstrip()) <= indent:
                break
            item = re.match(r'^\s{' + str(indent + 2) + r'}([A-Za-z_][A-Za-z0-9_-]*)\s*:\s*(.*?)\s*$', following)
            if not item or item.group(1) in entries:
                valid = False; break
            entries[item.group(1)] = item.group(2).split(' #', 1)[0].strip()
        found.append(entries if valid else None)
    return found[0] if len(found) == 1 else None


def run_body(block):
    for i, line in enumerate(block):
        match = re.match(r'^(\s*)run:\s*\|\s*$', line)
        if match:
            indent = len(match.group(1)) + 2
            body = []
            for following in block[i + 1:]:
                if following.strip() and len(following) - len(following.lstrip()) < indent:
                    break
                body.append(following[indent:] if following.strip() else '')
            return '\n'.join(body).rstrip()
    return None


def empty_credentials(block):
    env = child_mapping(block, 'env')
    return env is not None and all(env.get(key) in ("''", '""') for key in CREDENTIAL_KEYS)


def inspect(text, approved):
    errors = []; lines = text.splitlines(); uses = []; steps = step_blocks(lines)
    for i, line in enumerate(lines):
        if line.lstrip().startswith('#'):
            continue
        if re.match(r'^\s*(pull_request_target|workflow_run)\s*:', line):
            errors.append((i + 1, 'privileged trigger requires a separate security review'))
        if re.search(r'^\s*permissions\s*:\s*write-all\b', line) or re.search(r'^\s*[\w-]+\s*:\s*write\s*(?:#.*)?$', line):
            errors.append((i + 1, 'write token permission is not allowed in package checks'))
        key = re.match(r'^(\s*)(?:-\s*)?uses\s*:\s*(.*?)\s*$', line)
        if not key:
            continue
        value = key.group(2).split('#', 1)[0].strip().strip('"\'')
        match = re.fullmatch(r'([A-Za-z0-9_.-]+/[A-Za-z0-9_.-]+(?:/[A-Za-z0-9_./-]+)?)@([0-9a-f]{40})', value)
        if not match:
            errors.append((i + 1, 'Action must use an explicit full approved commit SHA')); continue
        action, sha = match.groups(); expected = approved.get(action)
        if not expected or sha != expected['sha']:
            errors.append((i + 1, 'Action source is not in the reviewed pin ledger'))
        uses.append((action, sha))
        containing = [(number, block) for number, block in steps if number <= i < number + len(block)]
        block = containing[-1][1] if containing else []
        if action == 'actions/checkout':
            if (child_mapping(block, 'with') or {}).get('persist-credentials') != 'false':
                errors.append((i + 1, 'checkout must set persist-credentials: false explicitly'))
        if action == 'r-lib/actions/check-r-package':
            settings = child_mapping(block, 'with') or {}
            if settings.get('upload-results') not in ("'never'", '"never"'):
                errors.append((i + 1, 'disable raw check uploads with quoted upload-results: never'))
            if settings.get('upload-snapshots') not in ("'false'", '"false"'):
                errors.append((i + 1, 'disable snapshot uploads with quoted upload-snapshots: false'))
        if action == 'r-lib/actions/setup-r-dependencies':
            if not empty_credentials(block):
                errors.append((i + 1, 'installer must explicitly empty GITHUB_PAT, GITHUB_TOKEN and GH_TOKEN'))
            preceding = [(number, prior) for number, prior in steps if number < containing[-1][0]] if containing else []
            guard = preceding[-1][1] if preceding else []
            if (field(guard, 'id') != 'installer-credentials' or field(guard, 'shell') != 'Rscript {0}'
                    or not empty_credentials(guard) or run_body(guard) != CREDENTIAL_GUARD):
                errors.append((i + 1, 'installer must immediately follow the reviewed value-free R-startup credential guard'))
    dependency_steps = [i for i, (_, block) in enumerate(steps)
                        if (field(block, 'uses') or '').strip('"\'').startswith('r-lib/actions/setup-r-dependencies@')]
    if dependency_steps:
        ids = {field(block, 'id'): i for i, (_, block) in enumerate(steps) if field(block, 'id') is not None}
        capture = ids.get('security-metadata'); stage = ids.get('stage-security-metadata')
        if capture is None or stage != capture + 1 or stage + 1 >= len(steps):
            errors.append((1, 'stage and upload environment metadata immediately after capture'))
        else:
            upload = steps[stage + 1][1]
            if not (field(upload, 'uses') or '').startswith('actions/upload-artifact@'):
                errors.append((1, 'upload staged environment metadata immediately after staging'))
            settings = child_mapping(upload, 'with') or {}
            upload_path = settings.get('path', '')
            if not upload_path.startswith('${{ runner.temp }}/security-artifacts/') or '..' in upload_path or upload_path.endswith('|'):
                errors.append((1, 'environment upload must use only the staged runner-temp metadata path'))
            if field(upload, 'if') != "${{ always() && steps.stage-security-metadata.outcome == 'success' }}":
                errors.append((1, 'environment upload must depend only on successful metadata staging'))
            for j, (line, block) in enumerate(steps):
                body = '\n'.join(block)
                if ('r-lib/actions/check-r-package@' in body or re.search(r'R CMD INSTALL\s+\.', body)
                        or re.search(r'Rscript(?:\s+--vanilla)?\s+docs/examples/hf-icpms-ag-maps/(?:check|run)\.R', body)) and j <= stage + 1:
                    errors.append((line + 1, 'retain diagnostic environment metadata before package/HF execution'))
    if not uses:
        errors.append((1, 'no explicit reviewed Action steps found'))
    if not re.search(r'^permissions:\s*\n\s+contents:\s*read\s*(?:\n|$)', text, re.M):
        errors.append((1, 'declare explicit workflow contents: read permission'))
    return errors, uses


def main():
    parser = argparse.ArgumentParser(description=__doc__); parser.add_argument('--root', type=Path, default=Path('.'))
    root = parser.parse_args().root.resolve()
    approved = json.loads((root / 'scripts/security/action-pins.json').read_text())['actions']
    paths = sorted(set((root / '.github/workflows').glob('*.yml')) | set((root / '.github/workflows').glob('*.yaml')))
    if not paths:
        raise SystemExit('No workflow files found')
    count = 0; failures = []
    for path in paths:
        if path.is_symlink():
            raise SystemExit('Refuse linked workflow file')
        errors, uses = inspect(path.read_text(), approved); count += len(uses)
        failures.extend((str(path.relative_to(root)), line, message) for line, message in errors)
    for file, line, message in failures:
        print(f'{file}:{line}: {message}')
    if failures:
        raise SystemExit(1)
    print(f'PASS: {len(paths)} workflows, {count} reviewed direct Action pins, read-only policy and checkout guards')


if __name__ == '__main__':
    main()
