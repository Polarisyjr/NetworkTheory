import sys, math, numpy as np, io, contextlib
sys.path.insert(0, '.'); sys.dont_write_bytecode = True
sys.path.insert(0, '/mnt/raid0/Jirong/icml/TCS_Network')
with contextlib.redirect_stdout(io.StringIO()):
    from balanced_ipm import run
    from balanced_test import serial
    from balanced_test2 import amp
import central_path as C

def centred(inst):
    n, E, c, lo, hi, f0 = inst
    E = np.asarray(E); lo = np.asarray(lo, float); hi = np.asarray(hi, float); f0 = np.asarray(f0, float)
    B = C.incidence(n, E)[:-1]; x = f0 - lo
    for _ in range(50):
        x, ok = C.newton_center(B, np.zeros(len(E)), hi - lo, 1.0, x)
        if ok: break
    assert ok
    return n, E, c, lo, hi, x + lo

def centred_serial(r, pad):
    base = centred(serial(r, 0)); full = list(serial(r, pad))
    f0 = np.asarray(full[5], float); f0[:2 * r + 1] = np.asarray(base[5])[:2 * r + 1]; full[5] = f0
    return tuple(full)

print("start = analytic centre;  q = 2m potential reduction, alpha-balanced LP steps")
print("instance                  m     a=1     a=4     a=16")
for name, mk in [("serial r=16 pad", lambda: centred_serial(16, 256)), ("serial r=32 pad", lambda: centred_serial(32, 1024)),
                 ("serial r=64 pad", lambda: centred_serial(64, 4096)), ("amplifier m~1000", lambda: amp(1000)),
                 ("amplifier m~8000", lambda: amp(8000)), ("amplifier m~64000", lambda: amp(64000))]:
    inst = mk() if name.startswith("serial") else centred(mk()); row = []
    for a in (1, 4, 16):
        it, rg = run(*inst, alpha=a, max_it=2000); row.append(f"{str(it):>6s}")
    print(f"{name:22s} {len(inst[1]):6d}  " + "  ".join(row), flush=True)
