"""Check parameter rounding, shared runs, full lists, and lifted edge IDs."""
from itertools import product
from random import Random
from curve_corridor import depth,plan,schedule,candidates,flatten,pack,TooWide
from curve_grid import cube
from curve_bridge import draw,lift


def parameters():
    for a in range(121,4097):
        h,w,e,r = plan(1<<a)
        cuts,mu = schedule(h,w,e,r)
        assert 0<=e<=h+1 and r+2*h+w==a
        assert mu==1<<(r-h-6-h.bit_length())
        assert r-cuts[-2]==h+6+h.bit_length()+2*(w+3*h-3-e)-2*h+1
        assert 2*h+w<=2*int(a**.5)+16
    checked = 0
    for h in range(2,5):
        q = 1<<h
        w,e = h+3,h
        r = (h+1)*w+h*(h-1)-e+6+h.bit_length()
        cuts,mu = schedule(h,w,e,r)
        for mask in range(1,(1<<q)-1):
            shared = {i for i in range(q) if mask>>i&1}
            fixed = shared|{(i+1)%q for i in shared}
            runs,starts = [],[]
            for j in sorted(shared):
                if (j-1)%q in shared:
                    continue
                length = 1
                while (j+length)%q in shared:
                    length += 1
                runs.append(length)
                starts.append(j)
            t = len(runs)
            assert len(fixed)==t+len(shared)
            exact = -r*t-w*len(shared)+sum(depth(j,h) for j in fixed)
            peaks = sum(max(depth((j+k)%q,h) for k in range(l+1))
                        for j,l in zip(sorted(starts),runs))
            for i in range(1,h):
                u = sum(j%(1<<i)==0 for j in fixed)
                exact += (cuts[i]-cuts[i-1])*max(0,u-1)
            cost = sum(w+2*i-(e if i==h-1 else 0)
                       for l in runs for i in range(h) if l>>i&1)
            assert exact<=-r+(t-1)*(cuts[-2]-r)-cost+peaks
            checked += 1
    print('integer plans',4096-120,'shared masks',checked)


def lists():
    rng = Random(71)
    total = 0
    for _ in range(80):
        raw = [(rng.randrange(4),rng.randrange(4),j) for j in range(20)]
        for bits in range(3):
            expected = set()
            for ids in product(*(range(i,i+5) for i in range(0,20,5))):
                vs = [raw[i][0] for i in ids]
                if (all(raw[j][1]==vs[(i+1)%4] for i,j in enumerate(ids))
                        and vs[0]==0 and vs[2]<2
                        and not (vs[0]^vs[2])% (1<<bits)):
                    expected.add(ids)
            rows = candidates(raw,4,5,[0,bits,2],10000,1000)
            assert len(rows)==len(expected)
            assert {tuple(flatten(z)) for x,y,z in rows}==expected
            total += len(rows)
    raw = [(0,0,i) for i in range(20)]
    for budget,limit in [(20,1000),(10000,624)]:
        try:
            candidates(raw,4,5,[0,1,2],budget,limit)
        except TooWide:
            continue
        assert False
    print('full lists',240,'candidates',total)


def verify(n,pairs,params,cap,batches=1):
    h,w,e,r = params
    q,M = 1<<h,1<<r
    B = n//(4*q*M)
    stats = {}
    out = pack(n,pairs,stats,params,cap,limit=131072,budget=1000000,batches=batches)
    assert len(out)==stats['success']*cap and out,stats
    used = set()
    for c in out:
        assert q*B<=3*len(c)<=3*q*B
        assert sum(j>=len(pairs)//2 for j in c)==q
        for i,j in enumerate(c):
            u = pairs[j][0]
            assert u==pairs[c[i-1]][1] and u not in used
            used.add(u)
    print('ports cycles coverage',n,len(out),len(used),stats)
    return out,stats


def run():
    parameters()
    lists()
    assert pack(4096,[(0,0)]*100,{},(2,2,1,4),1)==[]
    try:
        pack(12345,[],{},(3,3,0,5),9)
    except AssertionError:
        pass
    else:
        assert False
    for n,params,cap in [(4096,(2,2,1,4),1),(8300,(2,2,1,4),2),
                         (24576,(3,3,0,5),1)]:
        rng = Random(n)
        pairs = [(rng.randrange(n),rng.randrange(n))
                 for _ in range(n*(n+1).bit_length()**2)]
        out,stats = verify(n,pairs,params,cap)
        if cap==2:
            assert stats['conflict']
            assert not pack(n,pairs,stats,params,cap,budget=1,batches=1)
            assert stats['wide']==2
            half = len(pairs)//2
            assert not pack(n,pairs[:half]+[(0,0)]*half,stats,params,cap,batches=1)
            assert stats['short']==2
            multi,report = verify(n,pairs,(2,2,1,3),1,batches=None)
            assert report["success"]>2
        del pairs
    n,g = cube(5,3,False)
    N = 2*len(g)
    pairs,paths = draw(n,g,N*80,12,Random(1))
    assert not pack(N,pairs,stats,(2,1,2,2),1,limit=131072,budget=1000000,batches=1)
    assert stats["short"]==2
    print("grid insufficient chords",n,N,stats["short"])
    del pairs,paths
    n,g = cube(6,3,False)
    N = 2*len(g)
    pairs,paths = draw(n,g,N*480,12,Random(1))
    out,_ = verify(N,pairs,(2,1,2,2),1)
    cols = lift(g,paths,[[(i,1) for i in z] for z in out])
    print('grid',n,len(g),'nonzero columns',sum(map(bool,cols)))


if __name__=='__main__':
    run()
