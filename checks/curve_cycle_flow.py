"""Small exact arithmetic tests for retired counters, and a dense ratio oracle."""
from collections import Counter
from math import ceil, log, log2, floor
from random import Random
from curve_broken_cycles import cycles, flow
from deficit import div, round_deficit


def counters():
    rng = Random(505)
    n = 14
    children, weight, pending, expected = {}, {}, Counter(), Counter()
    charge = triggers = forced = 0
    for v in range(n):
        weight[v] = rng.randint(1,8)

    def push(v,delta,flush=False):
        nonlocal triggers,forced
        pending[v] += delta
        if v < n:
            return
        if not flush and weight[v]*abs(pending[v]) < 800:
            return
        if pending[v]:
            if flush:
                forced += 1
            else:
                triggers += 1
        value = pending[v]
        pending[v] = 0
        if value:
            for u,s in children[v]:
                push(u,s*value)

    def expansion(v,x,z):
        if v < n:
            z[v] += x
        else:
            for u,s in children[v]:
                expansion(u,s*x,z)

    def check():
        actual = Counter()
        for v in weight:
            expansion(v,pending[v],actual)
            if v >= n:
                assert weight[v]*abs(pending[v]) < 800
        assert all(actual[v] == expected[v] for v in range(n))

    serial = n
    for step in range(1500):
        while len(children) < 24:
            links = [(rng.choice(list(weight)),rng.choice([-1,1])) for _ in range(2)]
            if sum(weight[v] for v,s in links)>200:
                continue
            children[serial] = links
            weight[serial] = sum(weight[v] for v,s in links)
            serial += 1
        root = rng.choice(list(children))
        amount = rng.randint(-19,19)
        charge += weight[root]*abs(amount)
        expansion(root,amount,expected)
        push(root,amount)
        check()
        if step%5 == 0:
            leaf = rng.randrange(n)
            retire = {leaf}
            for v in sorted(children):
                if step%155 == 0 or any(u in retire for u,s in children[v]):
                    retire.add(v)
            for v in sorted(retire-{leaf},reverse=True):
                push(v,0,True)
                del children[v],weight[v]
            assert pending[leaf] == expected[leaf]
            weight[leaf] = rng.randint(1,8)
            check()
    assert triggers*800 <= charge*24
    print("DAG pushes",1500,"retirements",300,"threshold deliveries",triggers,
          "nonzero forced deliveries",forced)


def decide(n,arcs,target):
    m = len(arcs)+1
    u = sum(w for _,_,w in arcs)
    p = ceil(log2(128*(4+n+m)*(1+u)))
    alpha = 1/(256*p)
    eps = 2.**(-ceil(log2(16*m)))
    ext = arcs+[(n-1,0,2*u)]
    g = {i:a for i,a in enumerate(ext,1)}
    moves = [flow(c) for c in cycles(g)]
    x = [0.]*m
    edges = list(range(m))

    def data(y):
        h = target-.25-y[-1]
        low = [y[i]+(eps if i<m-1 else 1.) for i in edges]
        high = [ext[i][2]-y[i]+(eps if i<m-1 else 1.) for i in edges]
        assert h>0 and min(low+high)>0
        wm = [l**(-1-alpha) for l in low]
        wp = [l**(-1-alpha) for l in high]
        grad = [alpha*(a-b) for a,b in zip(wp,wm)]
        lens = [a+b for a,b in zip(wp,wm)]
        grad[-1] -= m/h
        lens[-1] += m/h
        return m*log(h)+sum(l**(-alpha) for l in low+high),grad,lens

    for it in range(10000):
        if x[-1]>=target-.5:
            scale = min(1,target/x[-1])
            den = 1<<20
            num = [min(w*den,max(0,round(a*scale*den)))
                   for (_,_,w),a in zip(arcs,x)]
            b = [target]+[0]*(n-2)+[-target]
            y = round_deficit(n,arcs,num,den,b)
            assert div(n,arcs,y)==b
            return True,it
        pot,grad,lens = data(x)
        best = 0
        for w in moves:
            l = sum(lens[j-1]*abs(v) for j,v in w.items())
            gain = -sum(grad[j-1]*v for j,v in w.items())
            if abs(gain)/l>best:
                best = abs(gain)/l
                record = w,l,1 if gain>0 else -1
        if best<alpha/4:
            return False,it
        w,l,s = record
        # Larger trial steps than the sufficient bound. Verify actual decrease.
        step = 2.**floor(log2(.125/l))
        while True:
            y = [x[i]+step*s*w[i+1] for i in edges]
            if data(y)[0] <= pot-.25*best*step*l:
                break
            step *= .5
            assert step>1e-18
        assert max(map(abs,div(n,ext,y)))<1e-10
        x = y
    raise AssertionError("iteration limit")


def decisions():
    rng = Random(2202)
    yes = no = steps = 0
    for n in (4,5,6):
        for _ in range(6):
            arcs = [(i,i+1,rng.randint(1,4)) for i in range(n-1)]
            arcs.extend((*rng.sample(range(n),2),rng.randint(1,4)) for _ in range(5))
            opt = min(sum(w for a,b,w in arcs if (mask>>a)&1 and not (mask>>b)&1)
                      for mask in range(1,1<<(n-1),2))
            for r in sorted({1,opt,opt+1}):
                ok,it = decide(n,arcs,r)
                assert ok == (r<=opt)
                yes += int(ok)
                no += int(not ok)
                steps += it
    print("feasible targets",yes,"infeasible targets",no,"accepted steps",steps)
    print("counter identities, circulation, decrease, Euler rounding and exact cuts passed")


counters()
decisions()
