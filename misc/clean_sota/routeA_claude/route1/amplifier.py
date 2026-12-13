"""Amplifier gadget(s) in series.  Gadget j: nodes v_{j-1} -> v_j; edge e (cap k, cost 0) and k edges f (cap 1, cost Delta_j).
Throughput D = k + 1 through every gadget.  Optimum: e saturated, each f carries 1/k."""
import sys, math, numpy as np
sys.path.insert(0, '.')
import central_path as C

def series(G, k, deltas):
    E, c, lo, hi, f0 = [], [], [], [], []
    for j in range(G):
        E.append((j, j + 1)); c.append(0.0); lo.append(0.0); hi.append(float(k)); f0.append(k - 0.5)
        for _ in range(k):
            E.append((j, j + 1)); c.append(float(deltas[j])); lo.append(0.0); hi.append(1.0); f0.append(1.5 / k)
    return G + 1, np.array(E), np.array(c), np.array(lo), np.array(hi), np.array(f0)

def speed_profile(n, E, c, lo, hi, f0):
    """trace and return (N_inf, peak speed, avg speed)."""
    C.NEWTON[0] = 0
    u = hi - lo; x0 = f0 - lo
    B = C.incidence(n, E)[:-1]
    mu = 1e3 * (abs(c).max() + 1) * float(u.sum()); x = x0.copy()
    for _ in range(20):
        x, ok = C.newton_center(B, c, u, mu, x)
        if ok: break
    assert ok, 'initial centering failed'
    m = len(E); mu_min = 1e-2 / (2 * m); pts = [(mu, x.copy())]; factor = 0.5
    while mu > mu_min:
        nmu = max(mu * factor, mu_min * 0.999)
        nx, ok = C.newton_center(B, c, u, nmu, x.copy())
        if not ok or C.dist(nx, x, u) > 0.02:
            factor = 1 - (1 - factor) / 2
            if 1 - factor < 1e-10: break
            continue
        x, mu = nx, nmu; pts.append((mu, x.copy()))
        if C.dist(pts[-1][1], pts[-2][1], u) < 0.005: factor = max(0.5, 1 - (1 - factor) * 2)
    sp = [C.dist(pts[i][1], pts[i-1][1], u) / math.log(pts[i-1][0] / pts[i][0]) for i in range(1, len(pts))]
    N, st = 1, 0
    for i in range(1, len(pts)):
        if C.dist(pts[i][1], pts[st][1], u) > 0.25: N += 1; st = i
    L = sum(C.dist(pts[i][1], pts[i-1][1], u) for i in range(1, len(pts)))
    return N, max(sp), L / math.log(pts[0][0] / pts[-1][0]), C.NEWTON[0]

def lower_bound_family(m_target, c_exp):
    """G = m^c_exp gadgets, k = m/G - 1, transition points spread over a log-range 2 log m (costs <= m^2, integers)."""
    G = max(1, int(round(m_target ** c_exp))); k = max(2, m_target // G - 1)
    m = G * (k + 1)
    R = 2.0 * math.log(m)
    deltas = [max(1, int(round(math.exp(R * j / max(1, G - 1))))) for j in range(G)]
    return G, k, m, series(G, k, deltas)

if __name__ == "__main__" and len(sys.argv) > 1 and sys.argv[1] == "family":
    print("series of G amplifiers, G = m^c, transitions spread over log-range 2 log m; integer costs <= m^2")
    for c_exp in (0.25, 1/3):
        for mt in (256, 1024, 4096, 16384):
            G, k, m, inst = lower_bound_family(mt, c_exp)
            N, peak, avg, nw = speed_profile(*inst)
            print(f"  c={c_exp:.2f} m={m:6d} G={G:3d} k={k:5d}  N_inf={N:4d}  peak={peak:6.2f}  avg speed={avg:5.2f}  Newton={nw}", flush=True)
    sys.exit(0)

if __name__ == "__main__":
    print("single gadget: peak speed vs k  (prediction ~ sqrt(k))")
    for k in [4, 16, 64, 256, 1024, 4096]:
        N, peak, avg, nw = speed_profile(*series(1, k, [1.0]))
        print(f"  k={k:5d}  peak speed={peak:7.2f}  sqrt(k)={math.sqrt(k):6.1f}  N_inf={N:3d}  avg speed={avg:5.2f}", flush=True)
