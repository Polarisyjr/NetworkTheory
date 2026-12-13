"""Move notes, checks and evidence between topic folders and keep every link valid.

    python3 -B tools/move.py <destination folder> <path> [<path> ...]

Paths are given from the repository root, e.g. research_polylog_maxflow/random_curve.md or
research_polylog_maxflow/checks/random_curve.py. Each keeps its place below the folder
(checks/, evidence/, proofs/). Links in all active notes, and paths quoted in the root
documents, are rewritten for both the moved files and the files that point at them.
"""
import os
import re
import subprocess
import sys

from lean import ROOT, GROUPS


def main(dest, paths):
    if dest not in GROUPS:
        raise SystemExit('destination must be one of ' + ', '.join(GROUPS))
    moves = {}
    for p in paths:
        p = os.path.normpath(p)
        group, _, rest = p.partition(os.sep)
        if group not in GROUPS or not (ROOT / p).is_file():
            raise SystemExit('not a file in a topic folder: ' + p)
        moves[p] = os.path.join(dest, rest)
        if (ROOT / moves[p]).exists():
            raise SystemExit('already exists: ' + moves[p])
    docs = sorted(ROOT.glob('*.md')) + sorted(q for g in GROUPS for q in (ROOT / g).glob('*.md'))
    count = 0
    for doc in docs:
        old = str(doc.relative_to(ROOT))
        new = moves.get(old, old)
        src = doc.read_text()

        def link(mo):
            nonlocal count
            name, sep, fragment = mo.group(1).partition('#')
            if '://' in name or not name:
                return mo.group(0)
            target = os.path.normpath(os.path.join(os.path.dirname(old), name))
            if not (ROOT / target).exists():
                return mo.group(0)
            rel = os.path.relpath(moves.get(target, target), os.path.dirname(new) or '.')
            if rel != name:
                count += 1
            return '](' + rel + sep + fragment + ')'

        out = re.sub(r'\]\(([^)\s]+)\)', link, src)
        if doc.parent == ROOT:
            for a, b in moves.items():
                out = out.replace(a, b)
        if out != src:
            doc.write_text(out)
    for a, b in moves.items():
        (ROOT / b).parent.mkdir(parents=True, exist_ok=True)
        subprocess.run(['git', 'mv', a, b], cwd=ROOT, check=True)
    print('moved', len(moves), 'files into', dest + ',', 'rewrote', count, 'links')


if __name__ == '__main__':
    if len(sys.argv) < 3:
        raise SystemExit(__doc__)
    main(sys.argv[1], sys.argv[2:])
