"""Summarise results/main/*.csv (no pandas).  Usage: python analyze.py [dir]"""
import csv
import glob
import os
import sys
from collections import defaultdict

import numpy as np

d = sys.argv[1] if len(sys.argv) > 1 else os.path.join(os.path.dirname(__file__), "..", "results", "main")
runs = defaultdict(list)          # (inst, mode, policy) -> list of per-run dicts
for f in sorted(glob.glob(os.path.join(d, "*.csv"))):
    inst, seed, mode, pol = os.path.basename(f)[:-4].split("_")
    rows = list(csv.DictReader(open(f)))
    stalled = any(r.get("stalled") == "1" for r in rows)
    R = [r for r in rows if r.get("S_maint")]
    A = {k: np.array([float(r[k]) for r in R]) for k in R[0] if R[0][k] not in ("",)}
    A["stalled"] = stalled
    A["seed"] = seed
    runs[(inst, mode, pol)].append(A)


def fmt(x):
    return f"{x:8.3g}"


print("inst      mode      policy  | steps(med) gap_end(max) rebuilds(med) stalls | q_wit min / med | q_opt med | "
      "S_maint/S_fresh med / max | drift_shr med | Thm2.1 viol")
for key in sorted(runs):
    L = runs[key]
    steps = np.median([a["step"].max() for a in L])
    gap_end = max(a["gap_rel"].min() for a in L)
    reb = np.median([a["rebuilds"].max() for a in L])
    stalls = sum(a["stalled"] for a in L)
    qw = np.concatenate([a["q_wit"] for a in L])
    qo = np.concatenate([a["q_orc"] for a in L])
    sr = np.concatenate([a["S_maint"] / a["S_fresh"] for a in L])
    ds = np.concatenate([a["drift_shr"] for a in L])
    viol = int(sum(((a["q_wit"] < a["thm21_lb"] - 1e-9)).sum() for a in L))
    print(f"{key[0]:9s} {key[1]:9s} {key[2]:7s} | {steps:8.0f} {gap_end:10.1e} {reb:10.0f} {stalls:6d} | "
          f"{np.nanmin(qw):6.3f} / {np.nanmedian(qw):6.3f} | {np.median(qo):6.3f} | {np.median(sr):6.2f} / {np.max(sr):8.2f} | "
          f"{np.median(ds):6.3f} | {viol}")

# amortisation: steps per rebuild relative to m, adaptive vs oblivious, policies all/cut
print("\nsteps per rebuild / m   (higher = cheaper; periodic-rebuild analysis needs this >= 1/polylog)")
M = {"grid10": 180, "grid14": 364, "reg4100": 200, "reg4200": 400}
for pol in ("all", "cut"):
    for mode in ("adaptive", "oblivious"):
        line = []
        for inst in ("grid10", "grid14", "reg4100", "reg4200"):
            L = runs.get((inst, mode, pol), [])
            if L:
                v = np.median([a["step"].max() / max(1, a["rebuilds"].max()) / M[inst] for a in L])
                line.append(f"{inst}={v:5.2f}")
        print(f"  {pol:4s} {mode:9s} " + "  ".join(line))
