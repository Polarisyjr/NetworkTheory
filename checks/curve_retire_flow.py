"""Grid integration using an enumerated cycle oracle, floating prices and larger trial steps."""
from collections import Counter
from fractions import Fraction as F
from math import floor, log, log2, ceil
from random import Random
from curve_sample_retire import Store
from curve_broken_cycles import cycles
from deficit import div, round_deficit

stats = Counter()
rng = Random(703)
unit = 1 << 55


def decide(n, arcs, target):
    u, m = sum(a[2] for a in arcs), len(arcs)+1
    eps = 2.**-ceil(log2(16*m))
    alpha = 1/(256*ceil(log2(128*(4+n+m)*(1+u))))
    ext = arcs+[(n-1, 0, 2*u)]
    words = list(cycles(dict(enumerate(ext, 1))))
    ids = range(m)

    def data(y):
        h = float(target-.25-y[-1])
        low = [float(y[i])+(eps if i<m-1 else 1.) for i in ids]
        high = [float(ext[i][2]-y[i])+(eps if i<m-1 else 1.) for i in ids]
        assert min(low+high+[h]) > 0
        wm = [a**(-1-alpha) for a in low]
        wp = [a**(-1-alpha) for a in high]
        g = [alpha*(a-b) for a,b in zip(wp,wm)]
        ell = [a+b for a,b in zip(wp,wm)]
        g[-1] -= m/h
        ell[-1] += m/h
        return m*log(h)+sum(a**(-alpha) for a in low+high), g, ell

    x = [F(0)]*m
    _, grad, length = data(x)
    db = Store([round(unit*l) for l in length])
    for tick in range(20000):
        assert db.written[m-1] == x[-1]
        if db.written[m-1] >= target-F(1, 2):
            db.reset({i:1 for i in ids})
            assert all(db.written[i] == x[i] for i in ids)
            scale = min(F(1), target/db.written[m-1])
            den = 1 << 20
            num = [min(w*den, max(0, round(db.written[i]*scale*den)))
                   for i, (_,_,w) in enumerate(arcs)]
            demand = [target]+[0]*(n-2)+[-target]
            flow = round_deficit(n, arcs, num, den, demand)
            assert div(n, arcs, flow) == demand
            assert all(0 <= f <= a[2] for f,a in zip(flow, arcs))
            stats['integer_flows'] += 1
            return flow
        pot, true_g, true_l = data(x)
        assert all(db.leaves[i].length == round(unit*length[i]) for i in ids)
        stale = max(abs(length[i]/true_l[i]-1) for i in ids)
        stats['stale_queries'] += stale > 1e-10
        stats['max_relative_ppm'] = max(stats['max_relative_ppm'], round(stale*10**6))
        best = 0
        for word in words:
            l = sum(db.leaves[abs(j)-1].length for j in word)/unit
            gain = sum(grad[abs(j)-1]*(1 if j < 0 else -1) for j in word)
            if abs(gain)/l > best:
                best = abs(gain)/l
                chosen = word if gain > 0 else [-j for j in word]
                cost = l
        if best < alpha/4:
            stats['rejected_targets'] += 1
            return None
        root = db.leaves[abs(chosen[0])-1]
        sign = 1 if chosen[0] > 0 else -1
        for j in chosen[1:]:
            root = db.join(root, db.leaves[abs(j)-1], sign if j > 0 else -sign)
        repeat = rng.randint(1, 8)
        for _ in range(repeat):
            root = db.join(root, root)
        step = F(2)**floor(log2(.125/cost))
        while True:
            y = x[:]
            for j in chosen:
                y[abs(j)-1] += step if j > 0 else -step
            py, gy, ly = data(y)
            if py <= pot-.2*best*float(step)*cost:
                break
            step /= 2
            assert step > F(1, 10**18)
        db.inject(root, sign*step/(1 << repeat))
        assert all(db.exact[i] == y[i] for i in ids)
        hits = {root.rank(rng.randrange(root.length))[0] for _ in range(8)}
        hits.add(m-1)
        db.reset({i:round(unit*ly[i]) for i in sorted(hits)})
        for i in hits:
            assert db.written[i] == y[i]
            grad[i], length[i] = gy[i], ly[i]
        assert not any(div(n, ext, y))
        x = y
        stats['steps'] += 1
        stats['refreshed'] += len(hits)
    raise AssertionError('step limit')


for omit in [set(), {(1,3), (2,6), (4,5), (4,6)}]:
    n = 8
    arcs = [(x,x+s,1) for x in range(n) for s in (1,2,4)
            if not (s & x) and (x,x+s) not in omit]
    value, cut = min((sum(w for x,y,w in arcs if (mask >> x)&1 and not (mask >> y)&1),
                      mask) for mask in range(1,1 << (n-1),2))
    lo, hi = 0, len(arcs)+1
    while hi-lo > 1:
        mid = (lo+hi)//2
        if decide(n, arcs, mid) is None:
            hi = mid
        else:
            lo = mid
    assert lo == value
    print('grid arcs',len(arcs),'flow and cut',value,'cut mask',cut)
assert stats['stale_queries'] and stats['rejected_targets'] and stats['integer_flows']
for name in sorted(stats):
    print(name, stats[name])
