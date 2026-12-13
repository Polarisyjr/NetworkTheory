"""Exact central path of a series of amplifier gadgets via symmetry reduction.
Gadget (k, Delta): edge e (cap k, cost 0) and k edges f (cap 1, cost Delta) in parallel, throughput D = k+1.
By symmetry all f carry the same flow; with s = k - x_e (upper slack of e), x_f = (1+s)/k.
Stationarity in s:  F(s) = -Delta/mu - 1/(k-s) + 1/s + k/(1+s) - 1/(1-(1+s)/k)  = 0  -- wait, sign derived below.
We minimise  Phi(s) = Delta*k*x_f/mu - log(k-s) - log(s) - k[log x_f + log(1-x_f)]  over s in (0, k-1),
x_f = (1+s)/k, using the exact monotone derivative and bisection in log s."""
import math, sys, numpy as np

def dPhi(s, k, Delta, mu):
    xf = (1.0 + s) / k
    return Delta / mu + 1.0 / (k - s) - 1.0 / s - (1.0 / xf - 1.0 / (1.0 - xf))

def solve(k, Delta, mu):
    """vectorised over mu: returns s(mu) by bisection on log s in (log tiny, log(k-1))."""
    lo = np.full_like(mu, math.log(1e-300)); hi = np.full_like(mu, math.log(k - 1.0) - 1e-15)
    for _ in range(200):
        mid = 0.5 * (lo + hi); s = np.exp(mid)
        d = dPhi(s, k, Delta, mu)            # dPhi increasing in s (convex objective)
        pos = d > 0
        hi = np.where(pos, mid, hi); lo = np.where(pos, lo, mid)
    return np.exp(0.5 * (lo + hi))

def logslacks(s, k):
    xf = (1.0 + s) / k
    return np.stack([np.log(s), np.log(k - s), np.log(xf), np.log(1.0 - xf)])

def N_inf(gadgets, rho=0.5, h=None, gap=1e-2):
    m = sum(k + 1 for k, _ in gadgets)
    kmax = max(k for k, _ in gadgets)
    mu_hi = 1e3 * max(D for _, D in gadgets) * m; mu_lo = gap / (2 * m)
    h = h or 0.05 / math.sqrt(kmax)
    lm = np.arange(math.log(mu_hi), math.log(mu_lo), -h); mu = np.exp(lm)
    L = np.concatenate([logslacks(solve(k, D, mu), k) for k, D in gadgets])   # (4G, T)
    N, st = 1, 0
    T = L.shape[1]
    # greedy cover on the sup metric
    i = 1
    while i < T:
        if np.max(np.abs(L[:, i] - L[:, st])) > rho / 2:
            N += 1; st = i
        i += 1
    speed = np.max(np.abs(np.diff(L, axis=1)), axis=0) / h
    return N, float(speed.max()), float(speed.mean()), m

if __name__ == "__main__":
    # sanity: single gadget peak vs the generic tracer (k=4..256 gave 1.18, 2.38, 4.46, 8.48)
    for k in [4, 16, 64, 256, 1024, 4096, 16384]:
        N, pk, av, m = N_inf([(k, 1.0)])
        print(f"single k={k:6d}: peak={pk:7.2f} (0.53*sqrt(k)={0.53*math.sqrt(k):6.1f})  N_inf={N}", flush=True)
