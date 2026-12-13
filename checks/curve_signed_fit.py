"""Dense checks of feedback, signed responses, quadrature and one-layer conversion."""
import numpy as np

rng = np.random.default_rng(821632)
norm = lambda x: np.linalg.norm(x, 2)


def normalized(mat):
    return mat / np.sqrt(np.outer(mat.sum(1), mat.sum(0)))


def coupling(left, right, k):
    """Shared circle with exactly integral marginals."""
    total = left.sum()
    assert total == right.sum() and total <= 100000
    x = np.repeat(np.arange(len(left)), left)
    y = np.repeat(np.arange(len(right)), right)
    out = np.zeros((len(left), len(right)))
    for _ in range(k):
        np.add.at(out, (x, np.roll(y, rng.integers(total))), 1.)
    assert np.array_equal(out.sum(1), left*k)
    assert np.array_equal(out.sum(0), right*k)
    return out/k


def split(N, n):
    A, B = N[:-n, :-n], N[:-n, -n:]
    C, D = N[-n:, :-n], N[-n:, -n:]
    h = N[-n:].sum(1)
    assert np.allclose(h, N[:, -n:].sum(0), rtol=1e-11)
    return A, B, C, D, h


def halve(N, n):
    A, B, C, D, h = split(N, n)
    return np.block([[A, B/2], [C/2, D*0]]) + (N[:, -n:]/h) @ N[-n:, :]/2


def trace_kernel(N, n):
    A, B, C, D, h = split(N, n)
    return A + B @ np.linalg.solve(np.diag(h)-D, C)


def sv_error(N, M):
    assert np.allclose(N.sum(1), M.sum(1))
    assert np.allclose(N.sum(0), M.sum(0))
    K = normalized(N)
    diff = normalized(M)-K

    def whitener(K):
        val, vec = np.linalg.eigh(np.eye(len(K))-K@K.T)
        nz = val > 1e-10
        return (vec[:, nz] / np.sqrt(val[nz])) @ vec[:, nz].T

    return norm(whitener(K) @ diff @ whitener(K.T))


def feedback_test():
    worst_exact = worst_bound = 0.
    for _ in range(12):
        n = 9
        h = rng.integers(1, 14, size=n)
        B = rng.integers(1, 9, size=(5, n))
        C = coupling(B.sum(0), np.array([3, 8, 4, B.sum()-15]), 3)
        D = coupling(h, h, 5) * 500
        N = np.block([[rng.random((5, 4)), B], [C, D]])
        F = trace_kernel(N, n)
        for _ in range(15):
            plus = halve(N, n)
            assert np.allclose(plus[-n:].sum(1), N[-n:].sum(1)/2)
            worst_exact = max(worst_exact, norm(normalized(trace_kernel(plus, n))-normalized(F)))
            # A non-symmetric, degree-preserving change to one rank-one block.
            i = rng.integers(n)
            l, r = N[:, -n+i], N[-n+i, :]
            multi = np.outer(l, r)/l.sum()
            left, right = l/l.sum(), r/r.sum()
            v = np.r_[0., np.cumsum(left)]
            z = np.r_[0., np.cumsum(right)]
            corr = l.sum()*np.maximum(0, np.minimum(v[1:, None], z[None, 1:]) -
                                      np.maximum(v[:-1, None], z[None, :-1]))
            other = plus + .04*(corr-multi)
            assert np.min(other) > -1e-10
            rho = sv_error(plus, other)
            assert rho < .081
            err = norm(normalized(trace_kernel(other, n))-normalized(F))
            assert err <= 2*rho+1e-10
            worst_bound = max(worst_bound, err/(2*rho))
            N = plus
    assert worst_exact < 1e-10
    print("asymmetric feedback: 180 halvings, max exact drift %.3g, max error/(2 rho) %.5f" %
          (worst_exact, worst_bound))


def grid(length, retain, weighted):
    n = length**3
    edges = []
    for i in range(n):
        for step in (1, length, length**2):
            if (i//step) % length < length-1 and rng.random() < retain:
                edges.append((i, i+step))
    D = np.eye(n)[np.array(edges)[:, 0]] - np.eye(n)[np.array(edges)[:, 1]]
    D = D[:, np.any(D != 0, 0)]
    weights = np.exp2(rng.integers(-5, 6, len(D))) if weighted else np.ones(len(D))
    grad = np.sqrt(weights[:, None])*D
    return grad, abs(D)/2


def fit_test(grad, E):
    m, n = E.shape
    L = grad.T @ grad
    J = grad @ np.linalg.pinv(L, rcond=1e-12) @ grad.T
    la = np.linalg.eigvalsh(L)
    lo, hi = 1e-5/la[-1], 1e5/min(la[la > 1e-10])
    intervals = int(np.ceil(np.log(hi/lo)/.25))
    du = np.log(hi/lo)/intervals
    ans = np.zeros((m, m))
    worst_ratio = drift = worst_col = 0.
    B2 = 4*np.log(n+1)
    for t in np.exp(np.log(lo)+du*np.arange(intervals)):
        P = np.linalg.inv(np.eye(n)+t*L)
        G = np.sqrt(t)*grad @ P
        W = (E@P+1/n)/2
        worst_col = max(worst_col, np.max((G**2/W).sum(0)))
        ans += du*G@G.T
        if rng.random() > .25:
            continue
        U = rng.normal(size=(m, 6))
        V = rng.normal(size=(n, 6))
        V[:, :3] = G.T@U[:, :3]*3
        den = np.sqrt(np.sum(U**2)+np.sum(V**2))
        U, V = U/den, V/den
        a = np.sum(U**2, 1)+1/m
        w = P@(E.T@a)
        N = np.block([[np.zeros((m, n)), a[:, None]*E],
                      [np.diag(w), t*w[:, None]*(np.diag(np.diag(L))-L)]])
        direct = normalized(a[:, None]*W)
        via = normalized((trace_kernel(halve(N, n), n)+a[:, None]/n)/2)
        drift = max(drift, norm(direct-via))
        inner = U@V.T
        cosine = inner/np.outer(np.linalg.norm(U, axis=1), np.linalg.norm(V, axis=1))
        response = direct*cosine
        R = np.sum(response*inner)
        T = np.sum(G*inner)
        worst_ratio = max(worst_ratio, T*T/(2*B2*R))
        assert norm(abs(response)) <= 1+1e-10
        assert 2*(T-7*R) <= B2/7
    assert worst_ratio <= 1 and worst_col <= B2
    assert drift < 1e-7 and norm(ans-J) < 3e-5
    print("grid n=%d m=%d: column/B^2 %.5f, max signed ratio %.5f, bias drift %.3g, integration error %.3g" %
          (n, m, worst_col/B2, worst_ratio, drift, norm(ans-J)))


def online_test():
    # Dense, empirical steps instead of the conservative theorem parameters.
    grad, E = grid(2, 1, True)
    m, n = E.shape
    P = np.linalg.inv(np.eye(n)+grad.T@grad)
    W = (E@P+1/n)/2
    G = grad@P
    H = np.zeros_like(G)
    errors = []
    for i in range(1, 501):
        Z = (i-1)*G-H
        vals, vec = np.linalg.eigh(np.block([[np.zeros((m, m)), Z], [Z.T, np.zeros((n, n))]]))
        Y = (vec*np.exp(.5*(vals-vals[-1])))@vec.T
        short = Y@rng.choice([-1., 1.], (m+n, 512))
        short /= np.linalg.norm(short)
        U, V = short[:m], short[m:]
        a = (U**2).sum(1)+1/m
        c = (U@V.T)/np.outer(np.linalg.norm(U, axis=1), np.linalg.norm(V, axis=1))
        H += 6*normalized(a[:, None]*W)*c
        if i in (1, 10, 100, 500):
            errors.append(norm(G-H/i))
    assert errors[-1] < .1 and errors[-1] < errors[0]
    print("dense empirical mean response errors at 1,10,100,500:", " ".join("%.5g"%x for x in errors))


def single_layer():
    X = rng.integers(-3, 4, (20, 7))
    X[0] *= 8
    V = abs(X)@abs(X).T
    v = np.ceil(10*(1+V.sum(1)/norm(V))).astype(int)
    bound = np.max((V@v)/v)
    Z = np.zeros_like(V, dtype=float)
    rho = 0.
    for x in X.T:
        active = x != 0
        y = abs(x[active])*v[active]
        block = coupling(y, y, 256)
        rho = max(rho, norm(normalized(block)-normalized(np.outer(y, y))))
        scale = np.sign(x[active])/v[active]
        Z[np.ix_(active, active)] += (block+block.T)*y.sum()/2*np.outer(scale, scale)
    assert norm(abs(Z)) <= bound+1e-10 and norm(Z-X@X.T) <= rho*bound+1e-10
    print("signed outer products: relative error %.5f, error/bound %.5f" %
          (norm(Z-X@X.T)/norm(X@X.T), norm(Z-X@X.T)/(rho*bound)))


if __name__ == "__main__":
    feedback_test()
    for args in [(3, 1, False), (4, .73, True), (5, .54, True)]:
        fit_test(*grid(*args))
    online_test()
    single_layer()
