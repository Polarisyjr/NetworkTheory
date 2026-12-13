"""Compile the dependency closure of the static-decomposition Lean files in a private dir."""
import re, subprocess, sys, os
from pathlib import Path
ROOT = Path('/mnt/raid0/Jirong/icml/NetworkTheory_clean')
BENCH = Path('/mnt/raid0/Jirong/icml/lean_accel/bench')
BUILD = Path(__file__).resolve().parent / 'lean_build'
BUILD.mkdir(exist_ok=True)
allf = {}
for g in ROOT.iterdir():
    d = g / 'proofs'
    if d.is_dir():
        for p in d.glob('*.lean'):
            allf[p.stem] = p
def deps(p):
    out = []
    for row in p.read_text().splitlines():
        m = re.match(r'^\s*import\s+(\S+)', row)
        if m and not m.group(1).startswith('Mathlib'):
            out.append(m.group(1))
    return out
targets = [s for s in allf if re.match(r'M(106|112|151|17[4-8]|18[0-2]|185|19[0-2]|19[4-5]|19[7-9]|20\d|21[0-5])_', s)]
order, seen = [], set()
def visit(s):
    if s in seen: return
    seen.add(s)
    for d in deps(allf[s]): visit(d)
    order.append(s)
for t in sorted(targets): visit(t)
print('closure', len(order), order, flush=True)
bad = 0
for s in order:
    src = allf[s].read_text()
    if re.search(r'\b(sorry|admit|axiom)\b', src):
        print('FORBIDDEN TOKEN', s); bad += 1
    names = []
    ns = re.findall(r'^namespace (\S+)', src, re.M)
    for m in re.finditer(r'^(theorem|lemma) (\S+)', src, re.M):
        names.append(ns[0] + '.' + m.group(2))
    cp = BUILD / (s + '.lean')
    cp.write_text(src + '\n' + ''.join('#print axioms ' + n + '\n' for n in names))
    cmd = ['lake', 'env', 'sh', '-c', 'export LEAN_PATH="$1:$LEAN_PATH"; shift; exec lean "$@"',
           'lean-replay', str(BUILD), '-j4', '--root=' + str(BUILD), '-o', str(BUILD / (s + '.olean')), str(cp)]
    pr = subprocess.run(cmd, cwd=BENCH, text=True, stdout=subprocess.PIPE, stderr=subprocess.STDOUT)
    ax = set(re.findall(r'depends on axioms: \[([^\]]*)\]', pr.stdout))
    flag = pr.returncode or re.search(r'(warning|error):', pr.stdout)
    print(s, 'rc', pr.returncode, 'decls', len(names), 'axiomsets', sorted(ax), 'PROBLEM' if flag else 'ok', flush=True)
    if flag:
        bad += 1
        print(pr.stdout[:3000], flush=True)
print('DONE bad =', bad)
