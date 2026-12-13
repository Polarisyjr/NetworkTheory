import sys, time, numpy as np
sys.path.insert(0, '.'); sys.path.insert(0, '../lab')
from central_path import trace
from core import make_instance
for kind, sizes in [("grid", [6, 10, 16, 24]), ("reg4", [50, 200, 800])]:
    for s in sizes:
        n, E, c, f0 = make_instance(kind, s, 0)
        u = np.ones(len(E))
        t0 = time.time(); r = trace(n, E, c, u, f0)
        print(f"{kind}{s:4d} m={len(E):5d}  N_inf={r['N_inf']:4d}  L_inf={r['L_inf']:7.1f}  log-mu range={r["log_mu_range"]:5.1f}  avg speed={r["L_inf"]/r["log_mu_range"]:5.2f}  samples={r['samples']} complete={r['complete']}  {time.time()-t0:.0f}s", flush=True)
