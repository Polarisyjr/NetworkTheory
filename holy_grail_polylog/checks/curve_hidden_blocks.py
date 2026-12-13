"""A large implicit complete bipartite block. No pair array or dense n-by-n matrix."""
import numpy as np

from curve_hidden_graph import apply_blocks,refine


def series(history,Z,degree):
    # B=I. The historical sum is applied only via its two-sided groups.
    term = Z.copy()
    out = Z.copy()
    for i in range(1,degree+1):
        new = np.zeros_like(Z)
        for rate,groups in history:
            new += rate*apply_blocks(groups,term,[1.])[0]
        term = new/(2*i)
        out += term
    return out


def check(n,rng):
    r = 32
    left,right = list(range(n//2)),list(range(n//2,n))
    groups = [(0,left,right)]
    history = []
    tests = rng.normal(size=(n,12))
    # Check the initial complete block against its known eigenvalues.
    mean = tests.mean(axis=0)
    jump = (tests[left].mean(axis=0)-tests[right].mean(axis=0))/2
    signed = np.where((np.arange(n)<n//2)[:,None],jump,-jump)
    analytic = mean+np.exp(.05)*signed+np.exp(.025)*(tests-mean-signed)
    direct = series([(.1/n,groups)],tests,10)
    assert np.max(abs(analytic-direct))<1e-10
    q = [16.]
    W = 0.
    max_endpoints = 0
    sampled = 0
    discrepancy = 0.
    pairs = []
    for j in range(6):
        Z = 2*rng.integers(0,2,(n,r))-1.
        v = series(history,Z,6)
        v /= np.linalg.norm(v)
        codes = np.floor(v*np.sqrt(r)+rng.random(r))
        remaining = refine(groups,{0:codes})
        count = sum(len(l)*len(h) for _,l,h in remaining)
        endpoints = sum(len(l)+len(h) for _,l,h in remaining)
        assert endpoints<=n
        max_endpoints = max(max_endpoints,endpoints)
        pairs.append(count)
        old = apply_blocks(groups,tests,q)[0]
        step,profit = apply_blocks(remaining,tests,q)
        assert np.min(np.sum(tests*(old-step),axis=0))>=-1e-6
        assert profit==count*q[0]
        est = np.zeros(tests.shape[1])
        for _,l,h in remaining:
            # Test the output sampling step using a deliberately small budget.
            take = 12*(len(l)+len(h))
            i,k = rng.choice(l,take),rng.choice(h,take)
            est += ((tests[i]-tests[k])**2).mean(axis=0)*len(l)*len(h)
            sampled += take
        energy = (tests*step).sum(axis=0)
        discrepancy = max(discrepancy,np.max(abs(est-energy)/np.maximum(1,energy)))
        rate = .1*(1.06**j)/n**2
        W += rate*profit
        history.append((rate,remaining))
        groups = remaining
    assert discrepancy<.12 and pairs[0]>pairs[-1]>0
    print('n=%d initial_pairs=%d max_live_endpoints=%d pairs=%s sampled=%d worst_probe=%.5g'
          %(n,len(left)*len(right),max_endpoints,pairs,sampled,discrepancy))


if __name__=='__main__':
    rng = np.random.default_rng(391)
    for n in [2048,8192]:
        check(n,rng)
