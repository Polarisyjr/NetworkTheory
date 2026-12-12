"""Run legacy scripts unchanged. Exit status is not a mathematical verdict."""
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import os
import subprocess
import sys

root = Path(__file__).resolve().parents[1]
out = Path(sys.argv[1]).resolve()
out.mkdir(parents=True, exist_ok=True)


def run(p):
    env = dict(os.environ, OPENBLAS_NUM_THREADS='1', OMP_NUM_THREADS='1',
               MKL_NUM_THREADS='1', PYTHONHASHSEED='0')
    env.pop("PYTHONOPTIMIZE", None)
    with (out / (p.stem + '.log')).open('wb') as log:
        try:
            proc = subprocess.run([sys.executable, '-B', '-u', p.name],
                                  cwd=p.parent, stdout=log, stderr=subprocess.STDOUT,
                                  env=env, timeout=480)
            status = str(proc.returncode)
        except subprocess.TimeoutExpired:
            status = 'timeout'
    print(p.name, status, file=sys.stderr, flush=True)
    return p.name + '\t' + status


if __name__ == '__main__':
    files = sorted((root / 'experiments').glob('verify*.py'))
    with ThreadPoolExecutor(max_workers=8) as pool:
        rows = list(pool.map(run, files))
    (out / 'status.tsv').write_text('script\texit\n' + '\n'.join(rows) + '\n')
    sys.exit(any(not row.endswith('\t0') for row in rows))
