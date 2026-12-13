"""Verify local links, line references, and coverage of recorded checks."""
from ast import literal_eval
import csv
import re
from lean import ROOT, ALLOWED, GROUPS, declarations, dependencies, group_files, locate
from index import modules, render


def evidence(name):
    with (ROOT / 'tools' / name).open() as f:
        return list(csv.DictReader(f, delimiter='\t'))


def certificate(name, n, arcs, record=None):
    if record is None:
        record = locate('evidence', name+'.txt').read_text().strip()
    prefix = 'zero start, stage, certificate, counts '
    assert record.startswith(prefix)
    stage, tail = record[len(prefix):].split(' ',1)
    int(stage)
    solution, data = tail.split(') [',1)
    value, flow, side = literal_eval(solution+')')
    assert type(value) is int and value >= 0 and len(flow) == len(arcs)
    assert side <= set(range(n)) and 0 in side and n-1 not in side
    balance = [0]*n
    cut = 0
    for x,(u,v,cap) in zip(flow,arcs):
        assert type(x) is int and 0 <= x <= cap
        balance[u] += x
        balance[v] -= x
        if u in side and v not in side:
            cut += cap
    assert cut == value and balance == [value]+[0]*(n-2)+[-value]
    stats = dict(literal_eval('['+data))
    assert all(stats[k]>0 for k in ('move0','move1','move2','redraw0','redraw1',
                                    'overflow','weight'))
    if name.startswith(('integrated_', 'cones_')):
        assert all(stats[k]>0 for k in ('activation','nonzero','packs','split','prune','evict','carry'))
    else:
        assert stats['probes'] == stats['marks']+2*stats['reported']
        assert stats['pieces'] == stats['blocks']+stats['boundary']
        assert stats['reverse']>0
        if name.startswith('scalar_'):
            for i in ('0_', '1_'):
                assert stats[i+'nodes'] >= stats[i+'exact'] == stats[i+'accepted'] > 0
                assert stats[i+'checks'] > stats[i+'rejects'] > 0
                assert stats[i+'averages'] > 0 and stats[i+'sweeps'] > 0
            assert stats['double']==0
        else:
            assert stats['double']>0
        if name.startswith(('term_','scalar_','gap_')):
            assert stats['augmentations'] > 0 and stats['routed'] > 0
        if name.startswith('gap_'):
            assert int(stage)==17 and all(stats[k]>0 for k in ('0_compressed','1_compressed'))
        if name.startswith(('term_','delta_')):
            for i in ('0_', '1_'):
                assert all(stats[i+k]>0 for k in ('degree_scans','refresh','compressed','budget'))
                assert stats[i+'cancel']<=stats[i+'released']
    print(name, 'flow = cut =', cut, 'moves', sum(stats['move'+str(i)] for i in range(3)))


def last_certificate(name,n,arcs,seed):
    data = locate('evidence', 'last_'+name+'.txt').read_text().splitlines()
    assert len(data)==4
    prefix = 'n, arcs, seed, b, stages, resets '+str(n)+' '+str(arcs)+' '+str(seed)+' '
    assert data[0].startswith(prefix)
    b,stages,resets = map(int,data[0][len(prefix):].split())
    assert b>=4 and stages==12*b+1 and 0<=resets<=stages
    prefix = 'value, flow, side '
    assert data[1].startswith(prefix)
    num, lists = data[1][len(prefix):].split(' ',1)
    left,right = lists.split('] [')
    value = int(num)
    flow,side = literal_eval(left+']'),set(literal_eval('['+right))
    assert 0 in side and n-1 not in side and side<=set(range(n))
    assert value>=0 and len(flow)==len(arcs)
    bal = [0]*n
    for (u,v,w),x in zip(arcs,flow):
        assert type(x) is int and 0<=x<=w
        bal[u]+=x
        bal[v]-=x
    assert bal==[value]+[0]*(n-2)+[-value]
    assert sum(w for u,v,w in arcs if u in side and v not in side)==value
    stats = dict(literal_eval(data[3]))
    assert all(type(v) is int and v>=0 for v in stats.values())
    assert all(stats[key]>0 for key in ('move0','move1','move2','redraw0','redraw1',
                                        'promote','overflow','weight','blocks','reported'))
    steps = sum(stats['move'+str(i)] for i in range(3))
    assert data[2]=='audited steps '+str(steps)
    print('last_'+name,'flow = cut =',value,'stages',stages,'moves',steps)


def main():
    if not __debug__:
        raise RuntimeError("Assertions required")
    count = 0
    # Active notes: the root documents and the top level of each topic folder.
    # misc/, audit folders and archive_route1/deprecated/ are not part of the checked library.
    docs = sorted(ROOT.glob('*.md')) + sorted(p for g in GROUPS for p in (ROOT / g).glob('*.md'))
    for doc in docs:
        src = doc.read_text()
        for target in re.findall(r'\]\(([^)]+)\)', src):
            if '://' in target:
                continue
            name, _, fragment = target.partition('#')
            path = doc.parent / name
            assert not path.is_symlink() and ROOT in path.resolve().parents
            if doc.parent == ROOT and doc.name in ('README.md', 'ROADMAP.md', 'POTENTIAL.md'):
                assert path.exists(), (doc, target)  # the entry pages may point anywhere in the tree
                continue
            parts = path.resolve().relative_to(ROOT).parts
            assert 'deprecated' not in parts and parts[0] != 'misc', (doc, target)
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
        dependencies(p, files)
    expected = [(p.stem.split('_')[0], kind, name)
                for p in files for kind, name, _ in declarations(p)]
    rows = evidence('axioms.tsv')
    assert [(r['module'], r['kind'], r['declaration']) for r in rows] == expected
    assert all(set(r['axioms'].split(', ')) <= ALLOWED | {'none'} for r in rows)
    assert len(expected) == len({name for _, _, name in expected})
    tests = (ROOT / 'tools' / 'tests.txt').read_text()
    names = re.findall(r'^checks/test_\w+\.py$',tests,re.M)
    assert names == sorted('checks/'+f.name for f in group_files('checks', 'test_*.py'))
    single = [(0,1,3)]
    triangle = [(0,1,4),(1,2,2),(0,2,1)]
    last_certificate('single',2,single,111)
    last_certificate('triangle',3,triangle,109)
    integrated = tests.split('checks/test_integrated.py\n',1)[1].split('\n\n',1)[0]
    cones = locate('evidence', 'cones.txt').read_text().strip()
    for version,group in (('integrated',integrated), ('cones',cones)):
        trace,one,three = group.splitlines()
        tag = 'controlled entry '
        assert trace.startswith(tag)
        assert literal_eval(trace[len(tag):]) == [('weight',1),('failure',1),('alerts',(0,1)),
                                                ('weight',0),('overflow',0)]
        certificate(version+'_single',2,single,one)
        certificate(version+'_triangle',3,triangle,three)
    for version in ('paths', 'delta', 'term', 'scalar', 'gap'):
        certificate(version+'_single',2,single)
    for version in ('paths','delta'):
        certificate(version+'_triangle',3,triangle)
    print(f'OK: {len(names)} recorded test scripts, {count} active links, {len(files)} modules, {len(rows)} public declarations')


if __name__ == '__main__':
    main()
