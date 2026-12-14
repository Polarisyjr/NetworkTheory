"""Dense algebra checks. No implementation of fast signed fitting or Laplacian solves."""
import numpy as np
from curve_cross_transfer import grid, norm
from curve_terminal_particles import pinv, schur, sqrt_psd


def trace_data(lap, active, check=False):
    a = np.array(sorted(active), dtype=int)
    rest = np.setdiff1d(np.arange(len(lap)), a)
    h = np.eye(len(lap))[:, a]
    inv = np.linalg.inv(lap[np.ix_(rest, rest)])
    h[rest] = -inv@lap[np.ix_(rest, a)]
    s = h.T@lap@h
    d = np.diag(s)
    probs = h[rest]/(np.diag(inv)[:, None]*d+h[rest]**2)
    if check:
        for i, v in enumerate(rest):
            t = schur(lap, np.r_[a, v])
            assert norm(probs[i]+t[:-1, -1]/np.diag(t)[:-1]) < 1e-7
    return a, rest, h, s, probs, inv


def estimate(lap, active, sources):
    a, rest, h, s, p, inv = trace_data(lap, active, True)
    sel = np.isin(a, list(sources))
    if len(active) == 1:
        return rest, p.sum(axis=1)
    w = h[rest][:, sel]/(np.diag(inv)[:, None]*np.diag(s)[sel])
    mass = p[:, sel].sum(axis=1)
    estimate = np.zeros(len(rest))
    for j in range(len(sources).bit_length()):
        bit = (np.arange(len(sources)) >> j) % 2
        estimate += np.minimum(w@bit, w@(1-bit))
    tail = w.sum(axis=1)-np.max(w, axis=1)
    assert np.all(estimate >= tail-1e-7)
    assert np.all(tail <= 2*mass+1e-7)
    assert np.all(mass <= 1+tail+1e-7)
    return rest, estimate


def restore(lap, a, rng, threshold):
    active, src = set(a), set(a)
    while src:
        cand = set(range(len(lap)))-active
        new = set()
        for j in range(len(lap).bit_length(), -1, -1):
            if not cand:
                break
            rest, estimates = estimate(lap, active, src)
            cand &= set(rest[estimates >= threshold])
            batch = {v for v in sorted(cand) if rng.random() < 2.**(-j)}
            active |= batch
            new |= batch
            cand -= batch
        src = new
    return active


def build(lap, rng):
    chain = [set(range(len(lap)))]
    while len(chain[-1]) > 1:
        a, _, _, mat, _, _ = trace_data(lap, chain[-1])
        d = np.sqrt(np.diag(mat))
        adj = np.eye(len(a))-mat/d[:, None]/d
        while True:
            sel = rng.random(len(a)) < .35
            gone = set(a[sel & (adj@sel < .48)])
            if gone:
                break
        # The small tests use a constant threshold. Retry without extra
        # insertions if this test-only parameter would defeat shrinking.
        nxt = restore(lap, chain[-1]-gone, rng, 10.)
        chain.append(nxt if len(nxt)<len(a) else chain[-1]-gone)
    for j in range(len(chain)-2, -1, -1):
        chain[j] |= chain[j+1]
    columns, maxload = [], 1.
    for active, nxt in zip(chain, chain[1:]):
        a, _, h, mat, probs, _ = trace_data(lap, active, True)
        maxload = max(maxload, np.max(probs.sum(axis=1), initial=0.))
        u = np.isin(a, sorted(active-nxt))
        block = h[:, u]/np.sqrt(np.diag(mat)[u])
        g = block.T@lap@block
        assert np.max(abs(g-np.eye(len(g))).sum(axis=1), initial=0.) <= .5000001
        columns.append(block)
    w = np.column_stack(columns)
    gram = w.T@lap@w
    assert np.linalg.eigvalsh(gram).min() > .499999
    assert np.max(abs(np.linalg.inv(gram)).sum(axis=0)) <= 2.000001
    return chain, w, gram, maxload


def envelope(lap, chain, b, terminals):
    energy = b@pinv(lap)@b
    bound = 0.
    for active in chain[:-1]:
        a, _, h, mat, probs, _ = trace_data(lap, active)
        u = np.array(sorted(set(terminals)-active), dtype=int)
        s = schur(lap, np.r_[a, u])
        k = -s[:len(a), len(a):].sum(axis=1)
        dplus = np.diag(s)[:len(a)]
        loads = k/dplus
        assert loads.sum() <= len(terminals)*max(1., probs.sum(axis=1).max(initial=0.))+1e-7
        z = h.T@b
        d = np.diag(mat)
        assert (z*z/d).sum() <= 2*energy+1e-7
        large = np.isin(a, terminals) | (loads > .5)
        if len(u):
            volts = np.linalg.solve(s[len(a):, len(a):], b[u])
            arrival = -s[:len(a), len(a):]@volts
            assert norm(arrival+b[a]-z)<1e-7
            assert b[u]@volts <= energy+1e-7
        bound += np.sqrt(2*large.sum()*energy)+np.sqrt(2*loads.sum()*energy)
        assert np.sum(abs(z[~large])/np.sqrt(d[~large])) <= np.sqrt(2*loads.sum()*energy)+1e-7
    return bound


def max_residual(d, f, tau, rng):
    # Incremental dyadic reading with bounded simulated packet errors.
    lo, hi = np.linalg.eigvalsh(d)[[0,-1]]
    u = np.zeros_like(f)
    rhs = f+rng.uniform(-1, 1, len(f))*tau/16
    blocks = []
    charges = {}
    def objective(v):
        return v@d@v/2-v@f
    for j in range(3000):
        est = rhs-sum((p[2] for p in blocks), np.zeros_like(f))
        assert norm(est-(f-d@u)) <= np.sqrt(len(f))*tau/8
        g = np.where(abs(est)>tau/2, est, 0.)
        if not np.any(g):
            assert np.max(abs(f-d@u)) <= tau
            assert max(charges.values(),default=0.) <= 100*(hi+1)**2*(1+1/lo)**3*norm(f)**2
            return u, j
        step = g/hi
        assert objective(u)-objective(u+step) >= g@g/(4*hi)-1e-10
        u += step
        size = 1
        while blocks and blocks[-1][0] == size:
            step = step + blocks.pop()[1]
            size *= 2
        charges[size] = charges.get(size,0.)+step@step
        blocks.append((size, step, d@step+rng.uniform(-1,1,len(f))*tau/(16*16)))
    raise AssertionError("readout iteration failed")


def trial(label, f, rng):
    lap = f@f.T
    lg = pinv(lap)
    n = len(f)
    chain, w, g, peak = build(lap, rng)
    term = np.sort(rng.choice(n, size=8, replace=False))
    b = np.zeros(n)
    b[term] = rng.normal(size=len(term))
    b[term] -= b[term].mean()
    exact = np.linalg.solve(g, w.T@b)
    assert norm(f.T@w@exact-f.T@lg@b) < 1e-7
    assert norm(exact) <= np.sqrt(2*b@lg@b)+1e-8
    bound = envelope(lap, chain, b, term)
    assert np.sum(abs(exact)) <= 2*bound+1e-8

    # Dense well-conditioned input frame and perturbed harmonic gradients.
    frame = sqrt_psd(lg) * rng.uniform(.8,1.2,n)
    r = f.T@w
    noise = rng.normal(size=r.shape)
    r0 = r+noise*(1.e-5/norm(noise))
    m = r0.T@f.T@frame
    d = m@m.T
    g0 = r0.T@r0
    step = 1/np.linalg.eigvalsh(d)[-1]
    def read(b):
        if not np.any(b):
            return np.zeros(n), 0
        z = frame.T@b
        tau = .00005*norm(z)/np.sqrt(len(term))
        v = np.zeros(len(w.T))
        x = np.linalg.solve(g,w.T@b)
        for _ in range(100):
            a = v+step*(m@z-d@v)
            approx = a+rng.uniform(-1,1,n-1)*tau
            v = np.sign(approx)*np.maximum(abs(approx)-2*tau,0)
            assert (v-x)@(v-x) <= (a-x)@(a-x)+6*tau*abs(x).sum()+1e-10
        u, steps = max_residual(d,g0@v,tau,rng)
        phi = frame@(m.T@u+rng.uniform(-1,1,n)*tau)
        return phi, steps
    phi, steps = read(b)
    err = (phi-lg@b)[term]
    st = schur(lap,term)
    dual = np.sqrt(max(0.,err@st@err)/(b@lg@b))
    assert dual < .01
    print("%s n=%d levels=%d load=%.3g l1_ratio=%.4g dual_err=%.4g steps=%d" %
          (label,n,len(chain)-1,peak,abs(exact).sum()/np.sqrt(len(term)*b@lg@b),dual,steps))
    return lg, term, st, read


def rewire(f, data, rng):
    lg, t, st, read = data
    n = len(f)
    # Use the exact Schur graph as preconditioner. Each call uses fresh noise.
    i,j = np.where(np.triu(st,1)<-1e-10)
    h = (np.eye(n)[:,t[i]]-np.eye(n)[:,t[j]])*np.sqrt(-st[i,j])
    jh = h.T@lg@h
    b = np.zeros(n)
    b[t] = np.arange(len(t))-(len(t)-1)/2
    for scale in (1.e-4,1.,1.e4):
        e = (np.eye(n)[:,t[:3]]-np.eye(n)[:,t[-3:]])*scale
        a = np.column_stack((h,e))
        ai = np.linalg.pinv(a,rcond=1.e-12)
        q = np.eye(a.shape[1])-ai@a
        wf = ai@b
        w = wf.copy()
        for _ in range(8):
            y = w[:-3]
            phi,_ = read(h@y)
            grad = np.r_[h.T@phi+y-jh@y,w[-3:]]
            w = wf+q@(w-wf-grad/2)
        want = np.linalg.lstsq(np.column_stack((f,e)), b, rcond=1.e-12)[0]
        err = norm(w[-3:]-want[-3:])/norm(want)
        assert err < .01
        print("new edges c=%.0e normalized_error=%.4g" % (scale**2,err))


def two_components(f, data, rng):
    lg, t, st, read = data
    n = len(f)
    i,j = np.where(np.triu(st,1)<-1.e-10)
    local = (np.eye(n)[:,t[i]]-np.eye(n)[:,t[j]])*np.sqrt(-st[i,j])
    h = np.kron(np.eye(2),local)
    jh = h.T@np.kron(np.eye(2),lg)@h
    e = (np.eye(2*n)[:,t[:3]]-np.eye(2*n)[:,n+t[-3:]])*np.array([.03,3.,100.])
    a = np.column_stack((h,e))
    ai = np.linalg.pinv(a,rcond=1.e-12)
    q = np.eye(a.shape[1])-ai@a
    aug = np.column_stack((np.kron(np.eye(2),f),e))
    # Cross-component net demand and a projected edge input.
    for mode in ("point","projection"):
        if mode=="point":
            b = np.eye(2*n)[:,t[0]]-np.eye(2*n)[:,n+t[4]]
        else:
            b = e@rng.normal(size=3)
        wf = ai@b
        w = wf.copy()
        for _ in range(8):
            y = w[:-3]
            r = h@y
            assert max(abs(r[:n].sum()),abs(r[n:].sum())) < 1.e-8
            phi = np.r_[read(r[:n])[0],read(r[n:])[0]]
            w = wf+q@(w-wf-np.r_[h.T@phi+y-jh@y,w[-3:]]/2)
        want = np.linalg.lstsq(aug,b,rcond=1.e-12)[0]
        err = norm(w[-3:]-want[-3:])/norm(want)
        assert err < .01
        print("cross-component %s normalized_error=%.4g" % (mode,err))


def decrease(f,data):
    lg,t,st,read = data
    n = len(f)
    inside = np.flatnonzero(np.sum(abs(f[t]),axis=0)>1.9)
    assert len(inside) > 0
    r = .7*f[:,inside]
    b = np.eye(n)[:,t[0]]-np.eye(n)[:,t[-1]]
    v = np.zeros(len(inside))
    for _ in range(24):
        v = r.T@read(b+r@v)[0]
    phi = read(b+r@v)[0]
    newlap = f@f.T-r@r.T
    want = pinv(newlap)@b
    diff = (phi-want)[t]
    err = np.sqrt((diff@schur(newlap,t)@diff)/(b@want))
    assert err < .01
    print("decrease edges=%d mu>=.51 dual_err=%.4g" % (len(inside),err))


def main():
    rng = np.random.default_rng(500713)
    star = np.eye(41)[:,1:]-np.eye(41)[:,[0]]
    s = set(range(1,41))
    oldload = trace_data(star@star.T,s)[4].sum()
    assert restore(star@star.T,s,rng,8.) == set(range(41))
    print("star: hub restored after load=%.0f" % oldload)
    path = np.diff(np.eye(44),axis=1)*np.geomspace(.2,5,43)
    trial("weighted path",path,rng)
    points, edges, box = grid(4)
    cut = [j for j,(u,v) in enumerate(edges) if u[0]==1 and v[0]==2]
    f = np.delete(box,cut[1:],axis=1)
    f[:,cut[0]] *= .01
    f *= rng.uniform(.7,1.4,f.shape[1])
    trial("weak bridge",f,rng)
    data = trial("full box",box,rng)
    rewire(box,data,rng)
    two_components(box,data,rng)
    decrease(box,data)


if __name__ == "__main__":
    main()
