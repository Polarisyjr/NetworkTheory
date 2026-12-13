import sys, math, time, numpy as np
sys.path.insert(0, '.'); sys.dont_write_bytecode = True
sys.path.insert(0, '/mnt/raid0/Jirong/icml/TCS_Network')
from balanced_ipm import run
from balanced_test import serial, grid
from amplifier import series
import verify_sprint24_diode_domino_kills_semismooth_newton as S24

def amp(mt):
    G = max(1, round(mt ** (1/3))); k = mt // G - 1; m = G * (k + 1); R = 2 * math.log(m)
    deltas = [max(1, round(math.exp(R * j / max(1, G - 1)))) for j in range(G)]
    n, E, c, lo, hi, f0 = series(G, k, deltas); return n, E, c, lo, hi, f0

def diode(r):
    n, m, B, cap, cost, f0, isd = S24.build_diode_domino_mincost_flow(r)
    E = [(int(np.where(B[i] == 1)[0][0]), int(np.where(B[i] == -1)[0][0])) for i in range(m)]
    return n, E, cost, np.zeros(m), cap, f0

alphas = [1, 4, 16, 64]
print("instance                  m     " + "  ".join(f"a={a:<5g}" for a in alphas))
tests = [("serial r=64 pad r^2", lambda: serial(64, 4096)), ("amplifier m~1000", lambda: amp(1000)),
         ("amplifier m~8000", lambda: amp(8000)), ("diode r=16", lambda: diode(16)), ("diode r=64", lambda: diode(64)),
         ("grid 24", lambda: grid(24))]
for name, mk in tests:
    inst = mk(); row = []
    for a in alphas:
        if name.startswith("serial") and a == 1: row.append("  skip"); continue
        it, rg = run(*inst, alpha=a, max_it=2000); row.append(f"{str(it):>6s}")
    print(f"{name:22s} {len(inst[1]):6d}  " + "  ".join(row), flush=True)
