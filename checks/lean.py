"""Replay only reviewed proofs in an existing Lake environment with Mathlib."""
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor
import re
import subprocess
import sys

ROOT = Path(__file__).resolve().parents[1]
ALLOWED = {'propext', 'Classical.choice', 'Quot.sound'}


def module_order(path):
    prefix = path.stem.split('_')[0]
    return (0, int(prefix[1:])) if prefix.startswith('M') else (1, prefix)


def declarations(p):
    src = p.read_text()
    ns, = re.findall(r'^namespace (\S+)', src, re.M)
    return [(kind, ns + '.' + name, src.count('\n', 0, m.start()) + 1)
            for m in re.finditer(r'^(theorem|lemma) (\S+)', src, re.M)
            for kind, name in [m.groups()]]


def replay(p):
    src = p.read_text()
    if re.search(r'\b(sorry|admit|axiom)\b', src):
        raise ValueError(p)
    names = [name for _, name, _ in declarations(p)]
    cmd = ['lake', 'env', 'lean', '-j2', '--stdin']
    proc = subprocess.run(cmd, cwd=bench, input=src + '\n' + ''.join(
        '#print axioms ' + name + '\n' for name in names),
        text=True, stdout=subprocess.PIPE, stderr=subprocess.STDOUT)
    if proc.returncode or re.search(r'(warning|error):', proc.stdout):
        raise RuntimeError(f'{p.name}\n{proc.stdout}')
    records = {}
    for name, deps in re.findall(r"'([^']+)' (?:depends on axioms: \[([^\]]*)\]|does not depend on any axioms)", proc.stdout):
        deps = " ".join(deps.split())
        used = set(deps.split(', ')) if deps else set()
        if used - ALLOWED or name in records:
            raise ValueError((name, deps))
        records[name] = deps or 'none'
    if set(records) != set(names):
        raise ValueError((p, proc.stdout))
    return [f'{p.stem.split("_")[0]}\t{kind}\t{name}\t{records[name]}'
            for kind, name, _ in declarations(p)]


if __name__ == '__main__':
    bench = Path(sys.argv[1]).resolve() if len(sys.argv) > 1 else ROOT.parents[1] / 'lean_accel/bench'
    files = sorted((ROOT / 'proofs').glob('*.lean'), key=module_order)
    if not files or any(p.is_symlink() for p in files):
        raise ValueError('Expected local proof files')
    print(subprocess.check_output(['lean', '--version'], cwd=bench, text=True).strip(), file=sys.stderr)
    with ThreadPoolExecutor(max_workers=6) as pool:
        result = list(pool.map(replay, files))
    print('module\tkind\tdeclaration\taxioms')
    for rows in result:
        print(*rows, sep='\n')
