"""Verify the seam count, enumeration, fresh endpoint law and physical links."""
from collections import Counter
from itertools import product
from random import Random
from curve_reuse import plan, stream, sample, choose, reveal, solve, shallow


def ranks():
    # Log probability cost in bits. Two ports per edge. Pin all shared
    # coordinates, using the all-zero valid path without loss of generality.
    w,cuts = plan(4,3)
    k = 8
    d = 6
    def cost(mask):
        result = 0
        for bit in range(d):
            parent = list(range(2*k+1))
            def root(x):
                while parent[x]!=x:
                    x = parent[x]
                return x
            def equal(x,y):
                parent[root(x)] = root(y)
            for j in range(k):
                if mask>>j&1:
                    equal(2*j,2*k)
                    equal(2*j+1,2*k)
            before = len({root(x) for x in parent})
            for j in range(1,k):
                equal(2*j-1,2*j)
            for i,c in enumerate(cuts):
                if bit<c:
                    length = w<<i
                    for j in range(0,k,length):
                        equal(2*j,2*(j+length)-1)
            result += before-len({root(x) for x in parent})
        return result
    base = cost(0)
    assert (d+1)*k-base==d
    counts = Counter()
    for mask in range(1,(1<<k)-1):
        touch = [j for j in range(k) if mask>>j&1 or mask>>((j-1)%k)&1]
        f = bin(mask).count('1')
        runs = len(touch)-f
        both = (mask&1)*(mask>>(k-1))
        repay = 0
        for i in range(1,len(cuts)-1):
            hits = sum(j%(w<<i)==0 for j in touch)
            repay += max(hits-1,0)*(cuts[i]-cuts[i-1])
        assert base-cost(mask)-(d+1)*f==-d*runs-f-both*(d-cuts[-1])+repay
        counts[both] += 1
    print('seam rank cases, ordinary and pinned twice',counts[0],counts[1])


def naive(pairs,layers,w,cuts,shift):
    g = 1<<cuts[-1]
    adj = [{} for layer in layers]
    for j,layer in enumerate(layers):
        for e in layer:
            adj[j].setdefault(pairs[e][0],[]).append(e)
    def search(path,labels):
        if len(path)==len(layers):
            yield (labels[0]^shift,tuple(path))
            return
        for e in (adj[len(path)].get(labels[-1],[]) if path else layers[0]):
            x,y = pairs[e]
            if not path:
                labels = [(x%g)^shift]
            elif labels[-1]!=x:
                continue
            level = len(path)+1
            if level==len(layers):
                y = (y%g)^shift
            if all(level%(w<<i) or (labels[-(w<<i)]^y)%(1<<c)==0
                   for i,c in enumerate(cuts)):
                yield from search(path+[e],labels+[y])
    return set(search([],[]))


def snapshots():
    rng = Random(32)
    total = 0
    for bits,h,s in [(4,3,3),(7,3,2),(8,3,3),(8,4,2)]:
        n = s<<bits
        w,cuts = plan(bits,h)
        k = w<<h
        pairs = [(rng.randrange(n),rng.randrange(n)) for _ in range(2*k*n)]
        layers = [range(i,i+2*n) for i in range(0,len(pairs),2*n)]
        for shift in [0,1,(1<<bits)-1]:
            rows = list(stream(n,pairs,layers,w,cuts,shift,{},100))
            assert set(rows)==naive(pairs,layers,w,cuts,shift) and len(set(rows))==len(rows)
            total += len(rows)
    print('full enumeration',total)


def hidden():
    # One interior reused twice, with two possible suffix values per end.
    n = 32
    w,cuts = plan(4,3)
    seen = Counter()
    for values in product(range(2),repeat=4):
        pairs = [(0,0)]*6
        for i in range(2):
            pairs.extend([(16*values[2*i],0),(0,16*values[2*i+1])])
        paths = []
        for i in range(2):
            order = [6+2*i]+list(range(6))+[7+2*i]
            paths.extend(choose(stream(n,pairs,[[e] for e in order],w,cuts,0,{}),64))
        assert len(paths)==2
        rows = reveal(pairs,[[p for c,p in paths]],range(10))[0]
        seen[tuple(z for x,y,p in rows for z in (x,y))] += 1
    assert len(seen)==16 and max(seen.values())==1
    print('private assignments',len(seen))


def integrated():
    rng = Random(719)
    n = 8192
    old = [(4096+i*4+(j-1)//2,4096+i*4+j) for i in range(256) for j in (3,2,1)]
    rows = [(rng.randrange(512),rng.randrange(512)) for _ in range(2*512*(6+2*32))]
    old += rows
    new = [(i,4096+64*(i%16)+rng.randrange(64)) for i in range(512)]
    shifts = [rng.randrange(16) for _ in range(32)]
    none,bad = sample(512,rows,4,3,shifts,2,0)
    assert none is None and all(i['overflow'] for i in bad)
    paths,stats = sample(512,rows,4,3,shifts,2,8)
    assert paths and len(paths)==16
    load = Counter()
    for c,group in enumerate(paths):
        assert len(group)==64
        for path in group:
            assert len(path)==8 and rows[path[0]][0]%16==rows[path[-1]][1]%16==c
            assert all(rows[x][1]==rows[y][0] for x,y in zip(path,path[1:]))
            load.update(path)
    assert all(t<=64*len(stats) if e<6144 else t==1 for e,t in load.items())
    assert max(load.values())>1
    print('rounds, output, distinct IDs, max reuse',len(stats),sum(map(len,paths)),len(load),max(load.values()))
    changed = list(rows)
    for e in range(6144,len(rows)):
        x,y = changed[e]
        if e//1024%2==0:
            x = (x+16)%512
        else:
            y = (y+16)%512
        changed[e] = x,y
    assert sample(512,changed,4,3,shifts,2,8)==(paths,stats)
    edges = old+new
    partial,_ = sample(512,rows[:18432],4,3,shifts[:6],2,8,True)
    amount = sum(bool(group) for group in partial)
    assert 0<amount<16 and all(len(group) in (0,64) for group in partial)
    assert not any(shallow(reveal(rows,partial,range(len(rows))),32,Random(7),0))
    print('colors after six rounds',amount)
    for few,seed,run in [(False,10,shifts),(True,3,shifts[:6])]:
        ans,info = solve(n,edges,len(old),4,4,3,run,2,Random(seed),16,128,8,few)
        assert ans
        used = set()
        for cycle in ans:
            assert sum(e>=len(old) for e,s in cycle)==2
            for j,(e,s) in enumerate(cycle):
                f,t = cycle[j-1]
                x,y = edges[e][::s]
                assert edges[f][::t][1]==x and x not in used
                used.add(x)
        print('hand-built input',info,len(ans),len(used))


if __name__=='__main__':
    ranks()
    snapshots()
    hidden()
    integrated()
