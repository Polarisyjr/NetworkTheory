"""Replay only reviewed proofs in an existing Lake environment with Mathlib."""
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor
import re
import subprocess
import sys
from tempfile import TemporaryDirectory

ROOT = Path(__file__).resolve().parents[1]
ALLOWED = {'propext', 'Classical.choice', 'Quot.sound'}
# Topic folders. Each may hold checks/, proofs/ and evidence/; file names are unique across them.
# paper_*: candidates for a full paper; note_*: candidates for a short note;
# research_*: open research notes; archive_*: historical material.
GROUPS = ('paper_maxflow_single_chain', 'paper_maxflow_cycle_table', 'paper_static_cycle_family',
          'paper_inverse_frame', 'paper_resistance_basis', 'paper_graph_recovery',
          'paper_terminal_operator', 'paper_resistance_transport',
          'paper_predicted_maxflow', 'paper_box_sdd_qp', 'paper_order_scan', 'paper_tree_repair',
          'note_single_conductance', 'note_cycle_reduction', 'note_random_flow_path',
          'note_far_field_lower_bound', 'research_polylog_maxflow', 'research_dynamic_shortcuts',
          'archive_route1')


def locate(kind, name):
    """The one topic folder file kind/name, e.g. locate('evidence', 'cones.txt')."""
    path, = [p for p in (ROOT / g / kind / name for g in GROUPS) if p.is_file()]
    return path


def group_files(kind, pattern):
    return [p for g in GROUPS for p in (ROOT / g / kind).glob(pattern)]


def proof_files():
    return sorted(group_files('proofs', '*.lean'), key=module_order)


def module_order(path):
    prefix = path.stem.split('_')[0]
    return (0, int(prefix[1:])) if prefix.startswith('M') else (1, prefix)


def declarations(p):
    src = p.read_text()
    ns, = re.findall(r'^namespace (\S+)', src, re.M)
    return [(kind, ns + '.' + name, src.count('\n', 0, m.start()) + 1)
            for m in re.finditer(r'^(theorem|lemma) (\S+)', src, re.M)
            for kind, name in [m.groups()]]


def dependencies(p, files):
    """Only single-name imports, from Mathlib or earlier reviewed sources."""
    local = {f.stem: f for f in files if module_order(f) < module_order(p)}
    deps = set()
    for row in p.read_text().splitlines():
        if not re.match(r'^\s*import\b', row):
            continue
        name = row.strip().split(maxsplit=1)[1]
        if re.fullmatch(r'Mathlib(\.\w+)+', name):
            continue
        if name not in local:
            raise ValueError((p, name))
        deps.add(local[name])
    return deps


def replay(p, bench, build, export):
    src = p.read_text()
    if re.search(r'\b(sorry|admit|axiom)\b', src):
        raise ValueError(p)
    names = [name for _, name, _ in declarations(p)]
    # Resolve imports against a new, private build first. Never reuse a local olean.
    src_copy = build / p.name
    src_copy.write_text(src + '\n' + ''.join('#print axioms ' + name + '\n' for name in names))
    cmd = ['lake', 'env', 'sh', '-c',
           'export LEAN_PATH="$1:$LEAN_PATH"; shift; exec lean "$@"',
           'lean-replay', str(build), '-j2', '--root='+str(build)]
    if export:
        cmd += ['-o', str(build / (p.stem+'.olean'))]
    proc = subprocess.run(cmd+[str(src_copy)], cwd=bench,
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


def replay_all(files, bench):
    deps = {p: dependencies(p, files) for p in files}
    export = set().union(*deps.values())
    result = {}
    with TemporaryDirectory(prefix='route1_lean_') as directory, ThreadPoolExecutor(max_workers=6) as pool:
        while len(result) < len(files):
            ready = [p for p in files if p not in result and deps[p] <= result.keys()]
            if not ready:
                raise ValueError('Cyclic or missing proof dependency')
            futures = {p: pool.submit(replay, p, bench, Path(directory), p in export)
                       for p in ready}
            result.update((p, f.result()) for p, f in futures.items())
    return [result[p] for p in files]


if __name__ == '__main__':
    bench = Path(sys.argv[1]).resolve() if len(sys.argv) > 1 else ROOT.parent / 'lean_accel/bench'
    files = proof_files()
    if not files or any(p.is_symlink() for p in files):
        raise ValueError('Expected local proof files')
    print(subprocess.check_output(['lean', '--version'], cwd=bench, text=True).strip(), file=sys.stderr)
    result = replay_all(files, bench)
    print('module\tkind\tdeclaration\taxioms')
    for rows in result:
        print(*rows, sep='\n')
