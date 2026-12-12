"""Re-execute the Python evidence, checking every line, without rewriting it."""
import argparse
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import subprocess
import sys

ROOT = Path(__file__).resolve().parents[1]


def check(args):
    name, expected = args
    result = subprocess.run([sys.executable, '-BS', *name], cwd=ROOT,
                            text=True, stdout=subprocess.PIPE, check=True)
    compare(name, expected, result.stdout)


def compare(name, expected, actual):
    if expected.rstrip('\n') != actual.rstrip('\n'):
        a, b = expected.splitlines(), actual.splitlines()
        first = next((i for i,(x,y) in enumerate(zip(a,b)) if x!=y), min(len(a),len(b)))
        raise ValueError(('output differs', name, first+1, a[first:first+1], b[first:first+1]))


def cases(full=False):
    names = sorted(str(p.relative_to(ROOT)) for p in (ROOT/'checks').glob('test_*.py'))
    log = (ROOT/'evidence/tests.txt').read_text()
    for i,name in enumerate(names):
        if not log.startswith(name+'\n'):
            raise ValueError(('expected script header',name))
        log = log[len(name)+1:]
        if i+1<len(names):
            end = log.index('\n'+names[i+1]+'\n')+1
        else:
            end = len(log)
        yield [name],log[:end]
        log = log[end:]
    if full:
        for item,opts in [('single',[]),('triangle',['--triangle'])]:
            yield ['checks/chain_last.py',*opts],(ROOT/'evidence'/('last_'+item+'.txt')).read_text()


if __name__=='__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--jobs', type=int, default=1)
    parser.add_argument('--full', action='store_true', help='also run the full multiplier checks')
    options = parser.parse_args()
    records = list(cases(options.full))
    with ThreadPoolExecutor(max_workers=options.jobs) as pool:
        for i,_ in enumerate(pool.map(check,records),1):
            if i%10==0:
                print('checked',i,flush=True)
    print('matched',len(records),'executions')
