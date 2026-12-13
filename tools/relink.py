"""Place files that arrive in the old flat layout and repair links to match the folders.

After merging a branch that still uses the flat layout (notes at the root, code under
checks/, proofs/ and evidence/), run from the repository root:

    python3 -B tools/relink.py [folder]

Stray files move into `folder` (default research_polylog_maxflow); a stray file whose name
already exists in a topic folder replaces that file in place. Every relative link in an
active note that no longer resolves is pointed at the file of the same name, which is
unique across the topic folders. Commands in the root documents are rewritten to use
tools/run. Finish with tools/validate.py.
"""
import os
import re
import subprocess
import sys

from lean import ROOT, GROUPS

KEEP = {'README.md', 'ROADMAP.md', 'reproduce.md', 'index.md', 'POTENTIAL.md'}
TOOLS = {'checks/lean.py', 'checks/index.py', 'checks/validate.py', 'checks/recheck.py',
         'evidence/axioms.tsv', 'evidence/tests.txt'}


def tracked():
    return subprocess.run(['git', 'ls-files'], cwd=ROOT, text=True, check=True,
                          stdout=subprocess.PIPE).stdout.split()


def place(folder):
    moved = []
    existing = {k: v for k, v in names().items() if not v.startswith('tools/')}
    for f in tracked():
        top = f.split('/')[0]
        stray = ('/' not in f and f.endswith('.md') and f not in KEEP) or top in ('checks', 'proofs', 'evidence')
        if not stray:
            continue
        if f in TOOLS:
            raise SystemExit(f'{f} conflicts with tools/{os.path.basename(f)}; merge it by hand')
        # A file of this name already placed in some folder is replaced where it lives.
        target = ROOT / existing.get(f, folder + '/' + f)
        target.parent.mkdir(parents=True, exist_ok=True)
        subprocess.run(['git', 'mv', '-f', f, str(target.relative_to(ROOT))], cwd=ROOT, check=True)
        moved.append(f)
    for d in ('checks', 'proofs', 'evidence'):
        if (ROOT / d).is_dir() and not any((ROOT / d).iterdir()):
            (ROOT / d).rmdir()
    return moved


def names():
    """Old flat path -> current path, for files inside the topic folders and tools."""
    table = {'README.md': 'ROADMAP.md'}
    for f in tracked():
        parts = f.split('/')
        if parts[0] in GROUPS and (len(parts) == 2 or parts[1] in ('checks', 'proofs', 'evidence')):
            if parts[-1] != 'README.md' and len(parts) <= 3:
                table['/'.join(parts[1:])] = f
        elif parts[0] == 'tools':
            kind = 'evidence' if f.endswith(('.tsv', '.txt')) else 'checks'
            table[kind + '/' + parts[1]] = f
    return table


def repair(table, fresh=()):
    """Notes listed in `fresh` were written against the flat layout: rewrite all their links."""
    docs = sorted(ROOT.glob('*.md')) + sorted(p for g in GROUPS for p in (ROOT / g).glob('*.md'))
    fixed = 0
    for doc in docs:
        src = doc.read_text()

        def link(mo):
            nonlocal fixed
            target = mo.group(1)
            name, sep, fragment = target.partition('#')
            if '://' in target or not name:
                return mo.group(0)
            if doc not in fresh and (doc.parent / name).exists():
                return mo.group(0)
            # Links were written against the flat layout: the path from the old root is the key.
            key = os.path.normpath(name)
            while key.startswith('../'):
                key = key[3:]
            if key not in table:
                return mo.group(0)
            fixed += 1
            return '](' + os.path.relpath(ROOT / table[key], doc.parent) + sep + fragment + ')'

        out = re.sub(r'\]\(([^)\s]+)\)', link, src)
        if doc.parent == ROOT and doc.name != 'README.md':
            def command(mo):
                key = 'checks/' + mo.group(2) + '.py'
                if key not in table:
                    return mo.group(0)
                new = table[key]
                if new.startswith('tools/'):
                    return 'python3 -B ' + new
                return ('PYFLAGS=-Bu ' if mo.group(1) == 'u' else '') + 'tools/run ' + new
            out = re.sub(r'python3 -B([Su]?) checks/(\w+)\.py', command, out)
        if out != src:
            doc.write_text(out)
    return fixed


if __name__ == '__main__':
    folder = sys.argv[1] if len(sys.argv) > 1 else 'research_polylog_maxflow'
    if folder not in GROUPS:
        raise SystemExit('folder must be one of ' + ', '.join(GROUPS))
    moved = place(folder)
    print('moved', len(moved), 'files into', folder)
    table = names()
    fresh = {ROOT / table[f] for f in moved if f.endswith('.md')}
    print('repaired', repair(table, fresh), 'links')
