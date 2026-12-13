"""Single amplifier gadget under weighted barriers (symmetric 1-D reduction, exact derivative).
Parametrise by s = upper slack of e; x_f = (1+s)/k.  Rows: e-upper (s), e-lower (k-s), f-lower (x_f) x k, f-upper (1-x_f) x k.
M = A^T S^-2 A = alpha I + beta 11^T on the k-dim cycle space, alpha = 1/x_f^2 + 1/(1-x_f)^2, beta = 1/s^2 + 1/(k-s)^2.
Volumetric barrier V = 1/2 log det M = 1/2[(k-1) log alpha + log(alpha + k beta)].
Barrier = w_vol * V + w_log * (standard log barrier).  Vaidya's hybrid: w_vol = 1, w_log = dim/rows = k/(2k+2)."""
import math, sys, numpy as np

def dobj(s, k, lam, w_vol, w_log):
    xf = (1 + s) / k
    a = 1 / xf**2 + 1 / (1 - xf)**2; b = 1 / s**2 + 1 / (k - s)**2
    da = (-2 / xf**3 + 2 / (1 - xf)**3) / k; db = -2 / s**3 + 2 / (k - s)**3
    dV = 0.5 * ((k - 1) * da / a + (da + k * db) / (a + k * b))
    dL = -1 / s + 1 / (k - s) - (1 / xf - 1 / (1 - xf))
    return lam + w_vol * dV + w_log * dL          # lam = Delta/mu ; increasing in s (convex objective)

def solve(k, lam, w_vol, w_log):
    lo = np.full_like(lam, math.log(1e-300)); hi = np.full_like(lam, math.log(k - 1.0) - 1e-12)
    for _ in range(200):
        mid = 0.5 * (lo + hi); d = dobj(np.exp(mid), k, lam, w_vol, w_log)
        pos = d > 0; hi = np.where(pos, mid, hi); lo = np.where(pos, lo, mid)
    return np.exp(0.5 * (lo + hi))

def profile(k, w_vol, w_log, h=None):
    h = h or 0.02 / math.sqrt(k)
    lam = np.exp(np.arange(math.log(1e-6 * k), math.log(1e6 * k), h))
    s = solve(k, lam, w_vol, w_log)
    xf = (1 + s) / k
    L = np.stack([np.log(s), np.log(k - s), np.log(xf), np.log(1 - xf)])
    sp = np.max(np.abs(np.diff(L, axis=1)), axis=0) / h
    N, st = 1, 0
    for i in range(1, L.shape[1]):
        if np.max(np.abs(L[:, i] - L[:, st])) > 0.25: N += 1; st = i
    mono = bool(np.all(np.diff(s) <= 1e-12 * s[1:]))
    return float(sp.max()), N, mono

print(" k      | log barrier: peak  N   | volumetric: peak  N   | Vaidya hybrid: peak  N")
for k in [16, 64, 256, 1024, 4096, 16384]:
    r1 = profile(k, 0.0, 1.0); r2 = profile(k, 1.0, 0.0); r3 = profile(k, 1.0, k / (2 * k + 2))
    print(f"{k:6d}  | {r1[0]:8.2f} {r1[1]:4d}       | {r2[0]:8.2f} {r2[1]:4d}       | {r3[0]:8.2f} {r3[1]:4d}   monotone={r1[2] and r2[2] and r3[2]}", flush=True)
