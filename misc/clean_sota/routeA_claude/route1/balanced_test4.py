import sys, io, contextlib, numpy as np
sys.path.insert(0, '.'); sys.dont_write_bytecode = True
with contextlib.redirect_stdout(io.StringIO()):
    from balanced_test3 import centred, centred_serial, amp
    from balanced_test import grid
from balanced_ipm import run
print("start = analytic centre, alpha = 1:  exact LP step  vs  3/4-approximate step with random junk")
for name, mk in [("serial r=16 pad (K=256 triangles)", lambda: centred_serial(16, 256)),
                 ("serial r=32 pad (K=1024 triangles)", lambda: centred_serial(32, 1024)),
                 ("amplifier m~8000", lambda: centred(amp(8000))), ("grid 16", lambda: centred(grid(16))),
                 ("grid 24", lambda: centred(grid(24)))]:
    inst = mk()
    a, _ = run(*inst, alpha=1.0, max_it=1500)
    b = [run(*inst, alpha=1.0, max_it=1500, junk=np.random.default_rng(s))[0] for s in (0, 1)]
    print(f"  {name:36s} m={len(inst[1]):6d}  exact={a}  approx(junk)={b}", flush=True)
