"""Deza-Nematollahi-Terlaky redundant Klee-Minty cube (Math. Prog. 2008) as a weighted-log-barrier LP, and
(1) the sequence of cube vertices whose delta-neighbourhoods its central path visits,
(2) outer iterations of potential reduction from the analytic centre with slack-space box LP steps.
Constraints a_i.x <= b_i with multiplicities w_i (redundant copies = barrier weights).  Objective: min x_n (optimum 0).
h is reconstructed from the (garbled) PDF text: h_k = ceil( 4 d_k / (delta eps^{k-1}) * (4/eps^{n-k+1} - 1/eps) ).
The construction is accepted only if the central path is verified to visit all 2^n vertex neighbourhoods."""
import itertools, math, sys
import numpy as np
from scipy.optimize import linprog


def build(n):
    eps = n / (2.0 * (n + 1)); delta = 1.0 / (4 * (n + 1))
    d = [n * 2.0 ** (n - k + 5) for k in range(1, n + 1)]
    h = [math.ceil(4 * d[k - 1] / (delta * eps ** (k - 1)) * (4 / eps ** (n - k + 1) - 1 / eps)) for k in range(1, n + 1)]
    A, b, w = [], [], []
    def row(coef, rhs, mult=1.0):
        A.append(coef); b.append(rhs); w.append(mult)
    for k in range(n):
        lo = np.zeros(n); lo[k] = -1.0
        up = np.zeros(n); up[k] = 1.0
        if k > 0:
            lo[k - 1] = eps; up[k - 1] = eps          # eps x_{k-1} <= x_k  and  x_k <= 1 - eps x_{k-1}
        row(lo, 0.0); row(up, 1.0)
        red = np.zeros(n); red[k] = -1.0
        if k > 0:
            red[k - 1] = eps                           # eps x_{k-1} <= d_k + x_k  (repeated h_k times)
        row(red, d[k], float(h[k]))
    c = np.zeros(n); c[-1] = 1.0
    return np.array(A), np.array(b), np.array(w), c, eps, delta


def vertices(n, eps):
    V = {}
    for S in itertools.product([0, 1], repeat=n):
        x = np.zeros(n)
        for k in range(n):
            base = eps * x[k - 1] if k > 0 else 0.0
            x[k] = base if S[k] == 0 else 1 - base
        V[S] = x
    return V


def newton(A, b, w, c, mu, x, iters=200):
    for _ in range(iters):
        s = b - A @ x
        g = c / mu + A.T @ (w / s)
        H = (A * (w / s ** 2)[:, None]).T @ A
        dx = -np.linalg.solve(H, g)
        lam = math.sqrt(max(0.0, -g @ dx))
        if lam < 1e-12:
            break
        t = 1.0 / (1 + lam) if lam > 0.25 else 1.0
        while np.any(b - A @ (x + t * dx) <= 0):
            t *= 0.5
        x = x + t * dx
    return x


def central_path_vertices(A, b, w, c, n, eps, delta):
    V = vertices(n, eps); x = np.full(n, 0.5) * np.array([1] + [1] * (n - 1)) * 0.3 + 0.1
    x = newton(A, b, w, 0 * c, 1.0, x)
    seq, mu = [], 1.0
    while mu > eps ** n / 10:
        x = newton(A, b, w, c, mu, x)
        for S, v in V.items():
            if np.max(np.abs(x - v)) <= delta and (not seq or seq[-1] != S):
                seq.append(S)
        mu *= 0.97
    return seq


def box_potential(A, b, w, c, n, eps, beta=0.25, q=None, max_it=5000):
    x = newton(A, b, w, 0 * c, 1.0, np.full(n, 0.3))
    q = q or 2.0 * w.sum()
    target = eps ** n
    def phi(y):
        s = b - A @ y
        if np.any(s <= 0) or c @ y <= 0:
            return math.inf
        return q * math.log(c @ y) - w @ np.log(s)
    for it in range(max_it):
        if c @ x <= target:
            return it
        s = b - A @ x
        g = q / (c @ x) * c + A.T @ (w / s)
        r = linprog(g, A_ub=np.vstack([A, -A]), b_ub=np.concatenate([beta * s, beta * s]), bounds=[(None, None)] * n, method="highs")
        dx = r.x; cur = phi(x); t = 1.0
        while t > 1e-14 and phi(x + t * dx) >= cur:
            t *= 0.5
        if t <= 1e-14:
            return None
        x = x + t * dx
    return None


if __name__ == "__main__":
    for n in range(2, int(sys.argv[1]) + 1 if len(sys.argv) > 1 else 7):
        A, b, w, c, eps, delta = build(n)
        seq = central_path_vertices(A, b, w, c, n, eps, delta)
        it = box_potential(A, b, w, c, n, eps)
        print(f"n={n}  N=sum(w)={w.sum():.3g}  central path visits {len(set(seq))}/{2**n} vertex nbhds (in order {len(seq)})  "
              f"box potential-reduction iterations to gap eps^n: {it}", flush=True)
