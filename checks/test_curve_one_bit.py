"""Finite resampling identities, overlap factors and an end-to-end weak-bit probe."""
from collections import Counter
from fractions import Fraction as Q
from random import Random
from curve_one_bit import full_oracle,parameters,pack,probe,visible
from curve_reuse import plan,stream
from curve_edge_load import Dynamic


def exact():
    # Three two-edge layers on two labels, 4^6 equally likely graphs.
    # Root is edge 0. Density = 2 times the number of rooted triangles.
    num = 4**6
    L,J,g = [],[],[]
    joint = [[],[]]
    for x in range(num):
        edges = [divmod((x>>(2*i))&3,2) for i in range(6)]
        a,b = edges[0]
        paths = [(i,j) for i in (2,3) for j in (4,5)
                 if edges[i][0]==b and edges[i][1]==edges[j][0] and edges[j][1]==a]
        L.append(2*len(paths))
        J.append(2*sum(1 if i==2 else -1 for i,j in paths))
        g.append((J[-1]>0)-(J[-1]<0))
        for i in range(2):
            joint[i].append(2*sum(1 for u,v in paths if u==i+2))
    assert sum(L)==num and sum(J)==0
    def integrate(arr,e):
        out = []
        bit = 1<<(2*e)
        for x in range(num):
            y = x&~(3*bit)
            out.append(Q(sum(arr[y+i*bit] for i in range(4)),4))
        return out
    def layer(arr,l):
        return integrate(integrate(arr,2*l),2*l+1)
    assert not any(layer(J,1))
    assert not any(layer(layer(J,0),2))
    F = g
    for i in range(6):
        F = [(7*u+v)/8 for u,v in zip(F,integrate(F,i))]
    energy = sum((u-v)**2 for i in range(6) for u,v in zip(F,integrate(F,i)))/num
    assert energy<=8
    # Reweight by a broken path, retaining the identity of the central edge.
    direct = projected = mass = 0
    for i in range(2):
        h = [abs(u-v) for u,v in zip(F,integrate(F,i+2))]
        A = layer(joint[i],2)
        mass += sum(u*u for u in A)
        for j in range(2):
            # Holding the other edge fixed, integrate the true hidden id.
            H = integrate(h,j+4)
            for x in range(num):
                a,b = divmod(x&3,2)
                c,d = divmod((x>>(4+2*i))&3,2)
                p,q = divmod((x>>(8+2*j))&3,2)
                if b==c and d==p and q==a:
                    direct += 2*H[x]
        projected += sum(u*v for u,v in zip(A,h))
    assert projected==direct and projected**2<=energy*num*mass
    print('exact graphs, score, energy, overlap, erased expectation',
          num,Q(sum(abs(u) for u in J),num),energy,mass/num,projected/num)


def overlap(bits,h):
    w,cuts = plan(bits,h)
    k = w<<h
    n = 1<<bits
    total = 0
    for S in range(1,(1<<k)-1,2):
        selected = [i for i in range(k) if S>>i&1]
        positions = {v for i in selected for v in (i,(i+1)%k)}
        extra = sum((cuts[i]-cuts[i-1])*max(0,sum(l%(w<<i)==0 for l in positions)-1)
                    for i in range(1,h))
        q = len(selected)
        logratio = (bits+1)*(1-q)+2*q*bits-len(positions)*bits+extra
        runs = []
        for i in selected:
            if S>>((i-1)%k)&1:
                continue
            j = i
            while S>>(j%k)&1:
                j += 1
            runs.append(j-i)
        cap = 1+(len(runs)-1)*(cuts[-2]-bits)
        for r in runs:
            cap += -r+sum((cuts[i]-cuts[i-1])*(r//(w<<i)) for i in range(1,h))
        assert logratio<=cap
        total += 1
    print('checked circular overlap sets',k,total)


def run(bits,h,R,buckets,samples,seed=891):
    n = 1<<bits
    rng = Random(n+seed)
    _,mask = parameters(bits,h)
    k = len(mask)
    pairs = [(rng.randrange(n),rng.randrange(n)) for _ in range(2*n*k)]
    all_rows = Dynamic(n,bits,h,pairs).root.rows
    w,cuts = plan(bits,h)
    layers = [range(2*n*i,2*n*(i+1)) for i in range(k)]
    assert {p for _,p in stream(n,pairs,layers,w,cuts,0,{},n*n)}==all_rows
    true = Counter()
    for p in all_rows:
        true[p[0]] += 1 if p[k//2]%(2*n)<n else -1
    def oracle(X):
        return full_oracle(n,mask,X)
    assert oracle(pairs)==[int(true[f]>0)-int(true[f]<0) for f in range(2*n)]
    lists,calls = probe(n,pairs,oracle,rng,R,buckets,samples,256,0.35)
    original = set(visible(n,mask,pairs,lists,R))
    assert original=={p for p in all_rows
                      if all(p[l] in lists[p[0]].get(l,()) for l in range(R,k-R+1))}
    chosen,cycles = pack(n,mask,pairs,lists,R,rng)
    assert set(chosen)<=original
    assert bool(chosen)==bool(original)
    assert len(set(e for p in chosen for e in p))==k*len(chosen)
    used = []
    for cycle in cycles:
        path = [e for e,d in cycle if d==1]
        assert len(path)==len(cycle)==len({pairs[e][0] for e in path})
        assert all(pairs[e][1]==pairs[f][0] for e,f in zip(path,path[1:]+path[:1]))
        used.extend(path)
    assert sorted(used)==sorted(e for p in chosen for e in p)
    print('n, oracle calls, candidates, visible, packed, simple cycles, covered',
          n,calls,len(all_rows),len(original),len(chosen),len(cycles),len(used))
    return len(chosen)


if __name__=='__main__':
    exact()
    overlap(4,3)
    overlap(8,3)
    run(4,3,1,4,8)
    run(4,3,1,8,8,892)
    run(4,3,1,2,4,893)
    run(4,3,1,8,12,893)
    count = run(7,3,2,4,4)
    assert count>0
