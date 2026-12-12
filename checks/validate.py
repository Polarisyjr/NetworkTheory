"""Verify local links, line references, and coverage of recorded checks."""
import csv
import re
from lean import ROOT, ALLOWED, declarations
from index import modules, render


def evidence(name):
    with (ROOT / 'evidence' / name).open() as f:
        return list(csv.DictReader(f, delimiter='\t'))


def main():
    if not __debug__:
        raise RuntimeError("Assertions required")
    count = 0
    for doc in ROOT.glob('*.md'):
        src = doc.read_text()
        for target in re.findall(r'\]\(([^)]+)\)', src):
            name, _, fragment = target.partition('#')
            path = ROOT / name
            if doc.name == 'README.md' and name == 'deprecated/README.md':
                continue  # The optional archive is not needed to run this check.
            assert not path.is_symlink() and ROOT in path.resolve().parents
            assert 'deprecated' not in path.resolve().relative_to(ROOT).parts
            assert path.is_file(), (doc, target)
            if fragment:
                assert fragment.startswith("L") and 1 <= int(fragment[1:]) <= len(
                    path.read_text().splitlines()), (doc, target)
            count += 1
        width = None
        for row in src.splitlines():
            if not row.startswith('|'):
                width = None
                continue
            size = len(re.findall(r'(?<!\\)\|', row))
            if width is None:
                width = size
            assert width == size, (doc, row)
    assert (ROOT / 'index.md').read_text() == render(), 'Regenerate index.md'
    files = modules()
    for p in files:
        assert not p.is_symlink()
        assert all(name.startswith('Mathlib.') for name in
                   re.findall(r'^import (\S+)', p.read_text(), re.M)), p
    expected = [(p.stem.split('_')[0], kind, name)
                for p in files for kind, name, _ in declarations(p)]
    rows = evidence('axioms.tsv')
    assert [(r['module'], r['kind'], r['declaration']) for r in rows] == expected
    assert all(set(r['axioms'].split(', ')) <= ALLOWED | {'none'} for r in rows)
    assert len(expected) == len({name for _, _, name in expected})
    print(f'OK: {count} active links, {len(files)} modules, {len(rows)} public declarations')


if __name__ == '__main__':
    main()
