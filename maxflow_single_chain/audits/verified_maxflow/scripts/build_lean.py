"""Standalone cached Lean 4 compiler and axiom auditor for verified_maxflow."""
from concurrent.futures import ThreadPoolExecutor
import hashlib
import json
from pathlib import Path
import re
import subprocess
import sys

ROOT = Path(__file__).resolve().parents[1]
CORE_DIR = ROOT / 'lean' / 'core'
BRIDGE_DIR = ROOT / 'lean' / 'bridge'
CACHE_DIR = ROOT / '.olean_cache'
BENCH = Path('/mnt/raid0/Jirong/icml/lean_accel/bench')
ALLOWED = {'propext', 'Classical.choice', 'Quot.sound'}


def collect_files(include_bridge=True):
    files = {}
    for p in sorted(CORE_DIR.glob('*.lean')):
        files[p.stem] = p
    if include_bridge:
        for p in sorted(BRIDGE_DIR.glob('*.lean')):
            assert p.stem not in files, f'Duplicate module name {p.stem}'
            files[p.stem] = p
    return files


def parse_imports(path, files):
    deps = set()
    for row in path.read_text().splitlines():
        if not re.match(r'^\s*import\b', row):
            continue
        name = row.strip().split(maxsplit=1)[1]
        if re.fullmatch(r'Mathlib(\.\w+)+', name):
            continue
        if name not in files:
            raise ValueError(f'Unknown import {name} in {path}')
        deps.add(name)
    return deps


def parse_declarations(path):
    src = path.read_text()
    namespaces = re.findall(r'^namespace (\S+)', src, re.M)
    ns = namespaces[0] if namespaces else ''
    out = []
    for m in re.finditer(r'^(theorem|lemma) (\S+)', src, re.M):
        kind, name = m.groups()
        full = f'{ns}.{name}' if ns else name
        out.append((kind, full))
    return out


def compute_hash(path, deps, dep_hashes):
    h = hashlib.sha256()
    h.update(path.read_bytes())
    for d in sorted(deps):
        h.update(f'{d}:{dep_hashes[d]}\n'.encode())
    return h.hexdigest()


def compile_one(name, path, deps, dep_hashes, meta, force=False):
    src = path.read_text()
    if re.search(r'\b(sorry|admit|axiom)\b', src):
        raise ValueError(f'Forbidden keyword (sorry/admit/axiom) in {path}')
    h = compute_hash(path, deps, dep_hashes)
    olean = CACHE_DIR / f'{name}.olean'
    if not force and olean.exists() and meta.get(name, {}).get('hash') == h:
        return name, h, meta[name]['axioms'], True

    decls = parse_declarations(path)
    src_copy = CACHE_DIR / f'{name}.lean'
    checks = ''.join(f'#print axioms {full}\n' for _, full in decls)
    src_copy.write_text(src + '\n' + checks)

    cmd = [
        'lake', 'env', 'sh', '-c',
        'export LEAN_PATH="$1:$LEAN_PATH"; shift; exec lean "$@"',
        'lean-verify', str(CACHE_DIR), '-j2', f'--root={CACHE_DIR}',
        '-o', str(olean), str(src_copy)
    ]
    proc = subprocess.run(cmd, cwd=BENCH, text=True,
                          stdout=subprocess.PIPE, stderr=subprocess.STDOUT)
    if proc.returncode or re.search(r'(warning|error):', proc.stdout):
        raise RuntimeError(f'Lean failed on {path}:\n{proc.stdout}')

    records = {}
    for full, ax in re.findall(
        r"'([^']+)' (?:depends on axioms: \[([^\]]*)\]|does not depend on any axioms)",
        proc.stdout
    ):
        ax = ' '.join(ax.split())
        used = set(ax.split(', ')) if ax else set()
        if used - ALLOWED:
            raise ValueError(f'Disallowed axiom in {full}: {used - ALLOWED}')
        records[full] = ax or 'none'

    expected = {full for _, full in decls}
    if set(records) != expected:
        raise ValueError(f'Axiom output mismatch in {name}: got {set(records)}, expected {expected}\n{proc.stdout}')

    return name, h, records, False


def main():
    args = sys.argv[1:]
    force = '--force' in args
    targets = [a for a in args if not a.startswith('--')]

    CACHE_DIR.mkdir(parents=True, exist_ok=True)
    meta_file = CACHE_DIR / 'meta.json'
    meta = json.loads(meta_file.read_text()) if meta_file.exists() else {}

    files = collect_files(include_bridge=True)
    deps = {name: parse_imports(p, files) for name, p in files.items()}

    if targets:
        needed = set()
        stack = list(targets)
        while stack:
            cur = stack.pop()
            if cur in needed:
                continue
            if cur not in files:
                raise ValueError(f'Unknown target {cur}')
            needed.add(cur)
            stack.extend(deps[cur])
        active = {k: files[k] for k in needed}
    else:
        active = files

    done = {}
    cached_cnt = 0
    built_cnt = 0

    with ThreadPoolExecutor(max_workers=6) as pool:
        while len(done) < len(active):
            ready = [n for n in active if n not in done and deps[n] <= done.keys()]
            if not ready:
                raise RuntimeError('Cyclic dependency detected')
            futs = {
                n: pool.submit(compile_one, n, active[n], deps[n], done, meta, force)
                for n in ready
            }
            for n, f in futs.items():
                mod, h, axioms, was_cached = f.result()
                done[mod] = h
                meta[mod] = {'hash': h, 'axioms': axioms}
                if was_cached:
                    cached_cnt += 1
                else:
                    built_cnt += 1
                    print(f'[BUILT] {mod} ({len(axioms)} theorems)', flush=True)

    meta_file.write_text(json.dumps(meta, indent=2, sort_keys=True))
    total_thms = sum(len(meta[n]['axioms']) for n in active)
    print(f'OK: {len(active)} modules ({built_cnt} built, {cached_cnt} cached), {total_thms} theorems verified (standard axioms only, 0 sorry)')


if __name__ == '__main__':
    main()
