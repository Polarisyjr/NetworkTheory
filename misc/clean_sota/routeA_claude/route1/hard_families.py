"""N_inf and Newton counts of the central path on Route 1's hard families (poly-bounded data only)."""
import sys, time, numpy as np
sys.path.insert(0, '.'); sys.dont_write_bytecode = True
sys.path.insert(0, '/mnt/raid0/Jirong/icml/TCS_Network')
from central_path import trace_box
import verify_sprint18_p0_serial_bottleneck_refutes_boxquad as S18
import verify_sprint11_redteam_boxquad_and_real_lp_free as S11

def serial(r):
    _, ch, _, _, _ = S18.build_serial_bottleneck_chain(r, W_main=1.0, K_bg=0, centered=True)
    E = [(a[1], a[2]) for a in ch]; return r + 1, E, [a[6] for a in ch], [a[4] for a in ch], [a[5] for a in ch], [a[7] for a in ch]

def fam(builder):
    def f(r):
        n, E, c, f0, lo, hi, _ = builder(r); return n, E, c, lo, hi, f0
    return f

fams = {"SerialBottleneck": serial, "CoupledDomino": fam(S11.make_coupled_domino_reversal_chain),
        "CascadingBypass": fam(S11.make_cascading_bypass_domino)}
for name, b in fams.items():
    for r in [4, 8, 16, 32, 64, 128]:
        n, E, c, lo, hi, f0 = b(r)
        t0 = time.time()
        try:
            R = trace_box(n, E, c, lo, hi, f0)
        except Exception as ex:
            print(f"{name:17s} r={r:4d} FAILED {ex}"); continue
        print(f"{name:17s} r={r:4d} m={len(E):4d}  N_inf={R['N_inf']:4d}  avg speed={R['L_inf']/R['log_mu_range']:5.2f}  "
              f"log-mu range={R['log_mu_range']:5.1f}  Newton solves={R['newton']:5d}  complete={R['complete']}  {time.time()-t0:.0f}s", flush=True)
