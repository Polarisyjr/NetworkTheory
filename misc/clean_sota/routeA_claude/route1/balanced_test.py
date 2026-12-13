import sys, math, time, numpy as np
sys.path.insert(0, '.'); sys.dont_write_bytecode = True
sys.path.insert(0, '/mnt/raid0/Jirong/icml/TCS_Network'); sys.path.insert(0, '../lab')
from balanced_ipm import run
import verify_sprint18_p0_serial_bottleneck_refutes_boxquad as S18
from core import make_instance

def serial(r, pad):
    _, ch, _, _, _ = S18.build_serial_bottleneck_chain(r, W_main=1.0, K_bg=0, centered=True)
    E = [(a[1], a[2]) for a in ch]; c = [a[6] for a in ch]; lo = [a[4] for a in ch]; hi = [a[5] for a in ch]; f0 = [a[7] for a in ch]
    n = r + 1
    for t in range(pad):        # centred zero-cost triangles (only inflate m, hence q = 2m)
        a, b, d = n, n + 1, n + 2; n += 3
        E += [(a, b), (b, d), (d, a)]; c += [0.0] * 3; lo += [0.0] * 3; hi += [1.0] * 3; f0 += [0.5] * 3
    E += [(0, r + 1)] if pad else []   # connect components (zero cost, centred, cap 1)
    if pad: c += [0.0]; lo += [0.0]; hi += [1.0]; f0 += [0.5]
    return n, E, c, lo, hi, f0

def grid(k):
    n, E, c, f0 = make_instance("grid", k, 0); m = len(E)
    return n, [tuple(e) for e in E], list(c), [0.0] * m, [1.0] * m, list(f0)

alphas = [1, 4, 16, 64, 1e9]
print("instance                m     " + "  ".join(f"a={a:<5g}" for a in alphas))
for name, inst in [("serial r=8  pad r^2", serial(8, 64)), ("serial r=16 pad r^2", serial(16, 256)),
                   ("serial r=32 pad r^2", serial(32, 1024)), ("grid 8", grid(8)), ("grid 16", grid(16))]:
    row = []
    for a in alphas:
        t0 = time.time(); it, rg = run(*inst, alpha=a, max_it=2000)
        row.append(f"{str(it):>7s}")
    print(f"{name:20s} {len(inst[1]):6d}  " + "  ".join(row), flush=True)
