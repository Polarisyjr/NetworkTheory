"""Audit the dyadic displacement bound and sparse prefix reconstruction."""
from curve_anchor_grid import run


def test(L,seed):
    import numpy as np
    radius = .012
    power = 16
    nu = 32*radius
    stack = []
    state = None
    count = fixed = scanned = written = 0
    depth = 20
    eta = radius/(2048*power*depth)

    def audit(t,z,i):
        nonlocal state,count,fixed,scanned,written
        if state is None:
            assert max(abs(z))<1e-10
            state = (t,z.copy(),np.zeros_like(z),np.full(len(z),-1))
            return
        assert max(abs(z))<=4*radius
        a,x,total,last = state
        if i is not None:
            last[i] = count
        count += 1
        k = 1
        while True:
            untouched = last < count-k
            diff = z-x
            energy = diff[untouched]@diff[untouched]
            lam = (t-a)/(t+1/(len(z)//2-1))
            # Use the proof bound with both the time and support terms.
            limit = (512*len(z)*min(lam**2,radius**2)
                     +2048*nu**2*radius**2*(~untouched).sum())
            assert energy<=limit+1e-14
            fixed += int(t==a and k>1)
            sparse = np.rint(diff/eta)
            written += np.count_nonzero(sparse)
            scanned += len(z)
            if not stack or stack[-1][0]!=k:
                total += sparse
                stack.append((k,a,x,sparse))
                break
            _,a,x,old = stack.pop()
            total -= old
            k *= 2
        assert count<1<<depth and max(abs(total*eta-z))<=depth*eta
        state = (t,z.copy(),total,last)

    ans = run(L,seed,power,0.,radius,audit)
    return (*ans[:6],fixed,written,scanned)


if __name__ == '__main__':
    print('L seed N flow steps updates fixed_merges nonzero dense')
    for L in (3,4):
        print(*test(L,123+L))
