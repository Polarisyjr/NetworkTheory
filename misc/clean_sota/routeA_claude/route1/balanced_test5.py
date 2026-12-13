import sys, io, contextlib, numpy as np
sys.path.insert(0, '.'); sys.dont_write_bytecode = True
sys.path.insert(0, '/mnt/raid0/Jirong/icml/TCS_Network')
with contextlib.redirect_stdout(io.StringIO()):
    from balanced_test3 import centred
    import verify_sprint11_redteam_boxquad_and_real_lp_free as S11
from balanced_ipm import run
def wrap(b):
    def f(r):
        n, E, c, f0, lo, hi, _ = b(r); return n, E, c, lo, hi, f0
    return f
def centred_box(inst):
    n, E, c, lo, hi, f0 = inst
    lo = np.asarray(lo, float); hi = np.asarray(hi, float)
    _, _, _, _, _, x = centred((n, E, c, np.zeros(len(E)), hi - lo, np.asarray(f0, float) - lo))
    return n, E, c, lo, hi, np.asarray(x) + lo
for name, b in [("CoupledDomino", wrap(S11.make_coupled_domino_reversal_chain)), ("CascadingBypass", wrap(S11.make_cascading_bypass_domino))]:
    for r in (8, 32, 128):
        inst = centred_box(b(r)); it, _ = run(*inst, alpha=1.0, eps=1e-4, max_it=1500)
        rr = np.array(run.ratios)
        print(f"{name:16s} r={r:4d} m={len(inst[1]):4d}  iters={it}  slow steps(>0.8)={(rr>0.8).sum()}  worst ratio={rr.max():.3f}", flush=True)
