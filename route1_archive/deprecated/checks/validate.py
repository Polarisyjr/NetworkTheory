"""Verify local links, line references, and coverage of recorded checks."""
import csv
import re
from lean import ROOT, declarations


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
    files = sorted((ROOT / 'proofs').glob('M*.lean'))
    assert len(files) == 48
    expected = [(p.stem.split('_')[0], kind, name)
                for p in files + [ROOT / 'checks/Repairs.lean']
                for kind, name, _ in declarations(p)]
    rows = evidence('axioms.tsv')
    assert [(r['module'], r['kind'], r['declaration']) for r in rows] == expected
    assert len(rows) == 215 and sum(k == 'theorem' and m != 'Repairs' for m, k, _ in expected) == 192
    statuses = evidence('experiments.tsv')
    scripts = sorted(p.name for p in (ROOT / 'experiments').glob('verify*.py'))
    assert len(scripts) == 75 and [r['script'] for r in statuses] == scripts
    assert all(r['exit'] == '0' for r in statuses)
    print(f'OK: {count} links, {len(rows)} declarations, {len(scripts)} script records')


if __name__ == '__main__':
    main()
