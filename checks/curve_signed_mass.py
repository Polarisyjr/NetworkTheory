"""Small dense tests. The input to mass_test is an exactly balanced sparse coupling."""
import numpy as np
from curve_signed_fit import grid, normalized

rng = np.random.default_rng(56781)


def op(A):
    return np.linalg.norm(A, 2)


def mass_test():
    worst = np.zeros(3)
    zero = 0
    for _ in range(40):
        m, n = 144, 36
        U, V = rng.normal(size=(m, 5)), rng.normal(size=(n, 5))
        U[:m//3] = 0
        U[m//3:m//2] *= 1e-25
        V[0] = 0
        denom = np.sqrt((U*U).sum()+(V*V).sum())
        U, V = U/denom, V/denom
        s, t = np.linalg.norm(U, axis=1), np.linalg.norm(V, axis=1)
        a = s*s+1/m
        # Split vertices into independent sparse components for the test coupling.
        Wh = np.zeros((m, n))
        for i in range(m):
            choices = rng.choice(11, size=4, replace=False) + (i//48)*12
            Wh[i, choices] = .25
            Wh[i] *= .5
            Wh[i, (i//48)*12+i%12] += .5
        w = Wh.T @ a
        Q = np.eye(n)
        for j in range(n-1):
            h = min(w[j], w[j+1])*.11
            Q[j, j+1], Q[j+1, j] = h/w[j], h/w[j+1]
            Q[j, j] -= h/w[j]
            Q[j+1, j+1] -= h/w[j+1]
        W = Wh@Q
        assert np.allclose(W.T@a, w)
        zeta = op(np.sqrt(a[:, None]/w)*(Wh-W))
        dot = U@V.T
        val = np.divide(dot, t, out=np.zeros_like(dot), where=t>0)
        d = np.sum(W*val**2, axis=0)
        dh = np.sum(Wh*val**2, axis=0)
        zero += np.count_nonzero(dh == 0)
        X = np.divide(Wh*val, np.sqrt(dh), out=np.zeros_like(Wh), where=dh>0)
        col = np.divide(X*X, Wh, out=np.zeros_like(X), where=Wh>0).sum(0)
        assert np.allclose(col, (dh>0).astype(float))
        assert np.allclose(np.sum(dot*X), t@np.sqrt(dh))
        # Exact best response under the true kernel, including zero columns.
        G = np.divide(W*val, np.sqrt(d), out=np.zeros_like(W), where=d>0)
        losses = [np.sum(abs(dh-d))/(2*zeta), op(abs(X)),
                  abs(np.sum((G-X)*dot))/np.sqrt(2*zeta)]
        worst = np.maximum(worst, losses)
    assert max(worst) <= 1+1e-10 and zero>0
    print("column normalization: zeros %d, max ratios d / abs norm / payoff" % zero,
          *(round(z, 6) for z in worst))


def proj(g):
    return g@np.linalg.pinv(g, rcond=1e-12)


def register(Z, b):
    M = abs(Z)
    v = np.ones(len(M))
    H = op(M)
    for _ in range(12):
        v = 1+M@v/(2*H)
    assert max((M@v)/v) <= 2*H
    kept = np.diag(np.diag(Z))
    owner = [[] for _ in v]
    for i, j in zip(*np.triu_indices(len(Z), 1)):
        if v[i]>v[j]:
            i, j = j, i
        prob = min(1., b*M[i, j]*v[j]/v[i])
        if prob > 0 and rng.random() < prob:
            kept[i, j] = kept[j, i] = Z[i, j]/prob
            owner[i].append((j, kept[i, j]))
    return owner, kept


def read(owner, diag, U):
    index = {i: j for j, i in enumerate(U)}
    ans = np.diag(diag[U])
    for i in U:
        for j, z in owner[i]:
            if j in index:
                ans[index[i], index[j]] = ans[index[j], index[i]] = z
    return ans


def local_test():
    g, _ = grid(5, .84, True)
    J = proj(g)
    m = len(J)
    owner, Z = register(J, 2400.)
    err = op(Z-J)
    print("storage: edges %d, owned pairs %d of %d, spectral error %.5g" %
          (m, sum(map(len, owner)), m*(m-1)//2, err))
    # Choose changes after reading the table. Verify all restricted outputs.
    ratios = []
    for _ in range(30):
        order = np.argsort(np.diag(Z)+rng.random(m)*.2)
        F = order[:18]
        U = np.unique(np.r_[F, rng.integers(m, size=35)])
        r = np.ones(m)
        r[F[:10]] = 0
        r[F[10:]] = rng.uniform(1.2, 3., 8)
        Jp = proj(r[:, None]*g)
        mu = 1-max(np.linalg.eigvalsh(J[np.ix_(F[:10], F[:10])]))
        assert mu > 0
        R = np.diag(r[U])
        Delta = R@R-np.eye(len(R))
        P = J[np.ix_(U, U)]
        B = read(owner, np.diag(Z), U)
        assert np.allclose(B, Z[np.ix_(U, U)])
        right = np.eye(len(U))+Delta@B
        exact_right = np.eye(len(U))+Delta@P
        direct = Jp[np.ix_(U, U)]
        assert op(R@P@np.linalg.inv(exact_right)@R-direct) < 1e-9
        Y = np.linalg.solve(right, R)
        approx = R@B@Y
        assert op(approx-direct-R@np.linalg.inv(exact_right.T)@(B-P)@Y) < 1e-9
        ratios.append(op(approx-direct)/(op(R@np.linalg.inv(exact_right.T))*err*op(Y)))
        vec = rng.normal(size=len(U))
        vec /= op(vec)
        y = np.zeros_like(vec)
        h = 1/op(right)**2
        for _ in range(5000):
            y += h*right.T@(R@vec-right@y)
            if op(right@y-R@vec)<1e-10:
                break
        assert op(y-Y@vec)<1e-7
    assert max(ratios)<1+1e-10
    print("post-selected mixed changes: 30 batches, max observed / perturbation bound %.5g" %
          max(ratios))


def cut_test():
    # Parallel edges, deleting the first leaves only a very weak edge.
    for v in [1e-2, 1e-4, 1e-6]:
        J = proj(np.array([[1.], [np.sqrt(v)]]))
        R = np.diag([0., 1.])
        Delta = R-np.eye(2)
        Z = J.copy()
        mu = 1-J[0, 0]
        Z[0, 0] += mu/10
        approx = R@Z@np.linalg.inv(np.eye(2)+Delta@Z)@R
        loss = abs(approx[1, 1]-1)
        assert .10<loss<.12
        print("weak survivor: mu %.3g, input %.3g, output %.4g" % (mu, mu/10, loss))


def sandwich():
    g, _ = grid(3, 1., False)
    # Remove three edges with short detours, and change all other conductances.
    m = len(g)
    keep = np.arange(m)
    keep = np.delete(keep, [1, 14, 31])
    scale = rng.uniform(.6, 1.7, len(keep))
    new = scale[:, None]*g[keep]
    A = np.zeros((m, len(keep)))
    A[keep, np.arange(len(keep))] = 1/scale
    for i in [1, 14, 31]:
        for j in keep:
            if np.dot(g[i], g[j]) == 0:
                continue
            # Enumerate length-three detours.
            for l in keep:
                for s in (1, -1):
                    rest = g[i]-np.dot(g[i], g[j])*g[j]-s*g[l]
                    k = np.flatnonzero(np.all(g[keep]==rest, 1) | np.all(g[keep]==-rest, 1))
                    if k.size:
                        A[i, np.where(keep==j)[0]] += np.dot(g[i], g[j])
                        A[i, np.where(keep==l)[0]] += s
                        A[i, k[0]] += np.dot(g[keep[k[0]]], rest)/2
                        break
                if np.any(A[i]):
                    break
            if np.any(A[i]):
                break
        A[i] /= scale
    assert op(A@new-g)<1e-10
    T = scale[:, None]*proj(g)[keep]@A
    J = proj(new)
    assert op(J@T-T)+op(T@J-J)<1e-10
    assert op(T-T.T)>.1
    E = rng.normal(size=J.shape)
    E = (E+E.T)/op(E+E.T)
    Z = J+.025*E
    B = T@Z@T.T
    I = np.eye(len(B))
    base = op(B-J)
    assert base <= op(T)**2*.025 + 1e-10
    for q in (1, 3, 6, 9):
        good = op(I-np.linalg.matrix_power(I-B, q)-J)
        bad = op(I-np.linalg.matrix_power(I-Z, q)-J)
        assert good < base**q+1e-11
        print("nonproduct grid: q %d, corrected %.4g, raw %.4g" % (q, good, bad))


if __name__ == "__main__":
    mass_test()
    local_test()
    cut_test()
    sandwich()
