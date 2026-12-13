"""Scaling summary for results/scale/*.csv (no pandas)."""
import csv
import glob
import os
import sys
from collections import defaultdict

import numpy as np

d = sys.argv[1] if len(sys.argv) > 1 else os.path.join(os.path.dirname(__file__), "..", "results", "scale")
M = {}
runs = defaultdict(list)
for f in sorted(glob.glob(os.path.join(d, "*.csv"))):
    inst, seed, mode, pol = os.path.basename(f)[:-4].split("_")
    rows = [r for r in csv.DictReader(open(f)) if r.get("S_maint")]
    if not rows:
        continue
    A = {k: np.array([float(r[k]) if r[k] not in ("", "nan") else np.nan for r in rows]) for k in rows[0]}
    runs[(inst, pol, mode)].append(A)

kinds = {"grid": [8, 12, 16, 20], "reg4": [64, 128, 256, 512]}
m_of = {"grid": lambda k: 2 * k * (k - 1), "reg4": lambda n: 2 * n}
cols = ("m", "gap_end", "steps/reb/m", "q_wit_min", "q_wit_med", "Sratio_med", "Sratio_max",
        "drift_tree_med", "load_rank_med", "load_drift/all", "cross/cut")
for pol in ("all", "cut"):
    print(f"\n===== policy {pol} =====")
    print(f"{'inst':9s} {'mode':9s} " + " ".join(f"{c:>13s}" for c in cols))
    for kind, sizes in kinds.items():
        for s in sizes:
            inst = f"{kind}{s}"
            for mode in ("adaptive", "oblivious"):
                L = runs.get((inst, pol, mode), [])
                if not L:
                    continue
                m = m_of[kind](s)
                cat = lambda k: np.concatenate([a[k] for a in L])
                spr = np.median([a["step"].max() / max(1.0, a["rebuilds"].max()) / m for a in L])
                ld = cat("load_drift") / cat("load_all")
                nc, ncu = cat("n_cross"), cat("n_cut")
                cc = nc[ncu > 0] / ncu[ncu > 0]
                vals = (m, max(a["gap_rel"].min() for a in L), spr, np.nanmin(cat("q_wit")), np.nanmedian(cat("q_wit")),
                        np.nanmedian(cat("S_maint") / cat("S_fresh")), np.nanmax(cat("S_maint") / cat("S_fresh")),
                        np.nanmedian(cat("n_drift_tree")), np.nanmedian(cat("load_rank")), np.nanmedian(ld),
                        np.median(cc) if len(cc) else np.nan)
                print(f"{inst:9s} {mode:9s} " + " ".join(f"{v:13.3g}" for v in vals))
