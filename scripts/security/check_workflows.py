#!/usr/bin/env python3
"""Narrow repository workflow-policy guard; Python standard library only.

This validates the explicit syntax used by these workflows. It is not a full
YAML parser, compromise detector, or substitute for review/branch protection.
"""
from pathlib import Path
import argparse, json, re

def inspect(text,approved):
    errors=[];lines=text.splitlines();uses=[]
    for i,line in enumerate(lines):
        if line.lstrip().startswith('#'):continue
        if re.match(r'^\s*(pull_request_target|workflow_run)\s*:',line):
            errors.append((i+1,'privileged trigger requires a separate security review'))
        if re.search(r'^\s*permissions\s*:\s*write-all\b',line) or re.search(r'^\s*[\w-]+\s*:\s*write\s*(?:#.*)?$',line):
            errors.append((i+1,'write token permission is not allowed in package checks'))
        key=re.match(r'^(\s*)(?:-\s*)?uses\s*:\s*(.*?)\s*$',line)
        if not key:continue
        value=key.group(2).split('#',1)[0].strip().strip('"\'')
        match=re.fullmatch(r'([A-Za-z0-9_.-]+/[A-Za-z0-9_.-]+(?:/[A-Za-z0-9_./-]+)?)@([0-9a-f]{40})',value)
        if not match:
            errors.append((i+1,'Action must use an explicit full approved commit SHA'));continue
        action,sha=match.groups();expected=approved.get(action)
        if not expected or sha!=expected['sha']:
            errors.append((i+1,'Action source is not in the reviewed pin ledger'))
        uses.append((action,sha))
        if action=='actions/checkout':
            indent=len(line)-len(line.lstrip());block=[]
            for following in lines[i+1:]:
                if following.strip() and not following.lstrip().startswith('#') and len(following)-len(following.lstrip())<=indent:break
                block.append(following)
            if not any(re.match(r'^\s*persist-credentials\s*:\s*false\s*(?:#.*)?$',s) for s in block):
                errors.append((i+1,'checkout must set persist-credentials: false explicitly'))
    if not uses:errors.append((1,'no explicit reviewed Action steps found'))
    if not re.search(r'^permissions:\s*\n\s+contents:\s*read\s*(?:\n|$)',text,re.M):
        errors.append((1,'declare explicit workflow contents: read permission'))
    return errors,uses

def main():
    parser=argparse.ArgumentParser(description=__doc__);parser.add_argument('--root',type=Path,default=Path('.'))
    args=parser.parse_args();root=args.root.resolve()
    ledger=root/'scripts/security/action-pins.json'
    approved=json.loads(ledger.read_text())['actions']
    paths=sorted(set((root/'.github/workflows').glob('*.yml'))|set((root/'.github/workflows').glob('*.yaml')))
    if not paths:raise SystemExit('No workflow files found')
    count=0;failures=[]
    for path in paths:
        if path.is_symlink():raise SystemExit('Refuse linked workflow file')
        errors,uses=inspect(path.read_text(),approved);count+=len(uses)
        failures.extend((str(path.relative_to(root)),line,message) for line,message in errors)
    for file,line,message in failures:print(f'{file}:{line}: {message}')
    if failures:raise SystemExit(1)
    print(f'PASS: {len(paths)} workflows, {count} reviewed direct Action pins, read-only policy and checkout guards')
if __name__=='__main__':main()
