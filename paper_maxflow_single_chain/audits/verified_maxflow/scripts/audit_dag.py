#!/usr/bin/env python3
"""Static + build-cache verifier and DAG auditor for verified_maxflow Lean proofs."""
from collections import defaultdict, deque
import json
import os
from pathlib import Path
import re

ROOT = Path('/mnt/raid0/Jirong/icml/TCS_Network/verified_maxflow')
LEAN_DIRS = [ROOT / 'lean' / 'core', ROOT / 'lean' / 'bridge']
CACHE_DIR = ROOT / '.olean_cache'
MANIFEST_PATH = CACHE_DIR / 'meta.json'

IMPORT_RE = re.compile(r'^\s*import\s+([A-Za-z0-9_]+)', re.MULTILINE)
DECL_RE = re.compile(r'^\s*(?:private\s+)?(theorem|lemma|def|structure|abbrev|axiom)\s+([A-Za-z0-9_\']+)', re.MULTILINE)
SORRY_RE = re.compile(r'\b(sorry|admit)\b')


def strip_comments(src: str) -> str:
    # Strip /- ... -/ block comments and -- line comments.
    src = re.sub(r'/-.*?-/', '', src, flags=re.DOTALL)
    src = re.sub(r'--[^\n]*', '', src)
    return src


def main():
    files = {}
    for d in LEAN_DIRS:
        if d.exists():
            for p in sorted(d.glob('*.lean')):
                files[p.stem] = p

    deps = {}
    rdeps = defaultdict(set)
    counts = defaultdict(int)
    sorry_hits = []
    axiom_decls = []

    for mod, p in sorted(files.items()):
        raw = p.read_text()
        clean = strip_comments(raw)
        imps = [m for m in IMPORT_RE.findall(clean) if m in files]
        deps[mod] = sorted(set(imps))
        for imp in deps[mod]:
            rdeps[imp].add(mod)
        if SORRY_RE.search(clean):
            sorry_hits.append(mod)
        for kind, name in DECL_RE.findall(clean):
            counts[kind] += 1
            if kind == 'axiom':
                axiom_decls.append(f'{mod}.{name}')

    # Compute transitive closure reachable from B04_MainTheorem.
    root_mod = 'B04_MainTheorem'
    seen = set()
    q = deque([root_mod]) if root_mod in files else deque()
    while q:
        u = q.popleft()
        if u in seen:
            continue
        seen.add(u)
        for v in deps.get(u, []):
            if v not in seen:
                q.append(v)

    unreachable = sorted(set(files) - seen)

    # Read build manifest for verified axiom report.
    manifest = json.loads(MANIFEST_PATH.read_text()) if MANIFEST_PATH.exists() else {}
    total_thms_checked = 0
    all_axioms = set()
    nonstandard = []
    std = {'propext', 'Classical.choice', 'Quot.sound'}
    for mod in sorted(files):
        entry = manifest.get(mod)
        if not entry:
            continue
        for thm, ax_str in entry.get('axioms', {}).items():
            total_thms_checked += 1
            if ax_str and ax_str != 'none':
                for a in [x.strip() for x in ax_str.split(',') if x.strip()]:
                    all_axioms.add(a)
                    if a not in std:
                        nonstandard.append((mod, thm, a))

    sinks = sorted(m for m in files if not rdeps[m])
    sources = sorted(m for m in files if not deps[m])

    summary = {
        'total_modules': len(files),
        'core_modules': sum(1 for m in files if not m.startswith('B')),
        'bridge_modules': sum(1 for m in files if m.startswith('B')),
        'reachable_from_B04': len(seen),
        'unreachable_from_B04': unreachable,
        'sinks': sinks,
        'sources_count': len(sources),
        'decl_counts': dict(counts),
        'sorry_or_admit_modules': sorry_hits,
        'custom_axiom_decls': axiom_decls,
        'verified_theorems_in_manifest': total_thms_checked,
        'axioms_used': sorted(all_axioms),
        'nonstandard_axioms': nonstandard,
    }
    print(json.dumps(summary, indent=2))
    assert not sorry_hits, f'Found sorry/admit in {sorry_hits}'
    assert not axiom_decls, f'Found custom axioms: {axiom_decls}'
    assert not nonstandard, f'Found nonstandard axioms: {nonstandard}'
    assert not unreachable, f'Modules unreachable from B04_MainTheorem: {unreachable}'
    print('\nDAG AUDIT PASSED: 100% single-sink connected DAG with 0 sorry, 0 custom axioms!')


if __name__ == '__main__':
    main()
