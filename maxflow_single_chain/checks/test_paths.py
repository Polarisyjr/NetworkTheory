"""M162–164. Compare every activation with explicit LCA closure and live cuts."""
from collections import Counter
from itertools import product
from random import Random
from local_rooted import LocalRooted
from paths import Selector


def check(ref, sel, g, stats):
    assert ref.roots == sel.roots and ref.cut == sel.cut
    assert sel.rep == [ref.rep[x] for x in range(ref.n)]
    mass = Counter()
    for v,r in enumerate(sel.rep):
        mass[r] += g[v]
    assert dict(mass) == sel.mass and dict(Counter(sel.rep)) == sel.size
    assert len(sel.cut)+1 == len(sel.roots)
    top = [(0,0)]
    for e in ref.cap:
        seg = sel.owner[e]
        if seg is None:
            assert e not in ref.choice
        else:
            assert seg.cut == ref.choice[e]
        if e in ref.cut:
            continue
        S = ref.side(e)
        endpoint,z = sel.descriptor(e)
        assert endpoint in S and S.isdisjoint(ref.roots)
        assert z == sum(g[v] for v in S)
        assert ref.width(S,ref.G) <= 2*ref.cap[e]
        stats['sides'] += 1
        stats['reverse'] += endpoint != e
        top.append((sel.J*abs(z)-2*ref.cap[e],-e))
    score, neg = max(top)
    found = sel.best()
    if score <= 0:
        assert found is None
        stats['silent'] += 1
    else:
        e,v,z,c = found
        assert e == -neg and c == 2*ref.cap[e]
        assert score == sel.J*abs(z)-c
        stats['hits'] += 1


def run(tree, edges, g, requests, stats):
    n = len(tree)+1
    ref = LocalRooted(n,tree,edges)
    sel = Selector([ref.par[i] for i in range(n)],ref.cap,g,5)
    check(ref,sel,g,stats)
    for i,x in enumerate(requests):
        old = ref.rep
        oldroots,oldcut = ref.roots,ref.cut
        ref.mark(x)
        moved,born,cut = sel.mark(x)
        assert set(cut) == ref.cut-oldcut and set(born) == ref.roots-oldroots
        assert len(moved) == len(set(moved))
        assert set(moved) == {v for v in range(n) if old[v]!=ref.rep[v]}
        assert all(old[y]==old[x] for y in moved)
        # Between activations all gradient changes lie on current roots.
        for u in (0,x):
            d = (-1)**(i+u)*(1<<(i%16))
            g[u] += d
            sel.add_root_mass(u,d)
        # Huge graph edits between roots leave the true prices protected.
        ref.G[-i-1] = (x,0,1<<40)
        check(ref,sel,g,stats)
        assert ref.heavy == sel.stats['heavy']
        stats['requests'] += 1
    assert sel.stats['extend'] <= n-1
    assert sel.stats['retag'] <= (n-1)*(n.bit_length()-1)
    stats.update(sel.stats)


def exhaustive():
    stats = Counter()
    for n in range(2,6):
        for par in product(*(range(i) for i in range(1,n))):
            tree = list(enumerate(par,1))
            for cap in product((1,3),repeat=n-1):
                edges = [(a,b,c) for (a,b),c in zip(tree,cap)]
                # Enumerate permutations of all requests, including repeat
                # requests to points already promoted to a root.
                from itertools import permutations
                for order in permutations(range(1,n)):
                    run(tree,edges,[(-1)**i*(2*i+1) for i in range(n)],order,stats)
                    stats['orders'] += 1
    print('all recursive trees orders, requests, sides, reverse, heavy',
          *(stats[k] for k in ('orders','requests','sides','reverse','heavy')))


def random():
    stats = Counter()
    rng = Random(162)
    for i in range(80):
        n = rng.randrange(8,55)
        tree = [(j,j-1 if i%3==0 else rng.randrange(j)) for j in range(1,n)]
        rng.shuffle(tree)
        edges = [(u,v,rng.randint(1,16)) for u,v in tree]
        edges.extend((*rng.sample(range(n),2),rng.randint(1,5)) for _ in range(n))
        order = rng.sample(range(n),n)
        g = [rng.randint(-100,100) for _ in range(n)]
        run(tree,edges,g,order,stats)
    assert all(stats[k] for k in ('stale','split','heavy','silent','reverse','hits'))
    print('random histories',sorted(stats.items()))


def stress():
    n = 1<<15
    # A path with equal fundamental widths creates many nested intervals.
    # Activating vertices close to the cut tests re-tagging and gradients.
    sel = Selector([None]+list(range(n-1)),{i:7 for i in range(1,n)},
                   [(-1)**i*(i+1) for i in range(n)],8)
    moves = Counter()
    for i in reversed(range(1,n)):
        moved,_,_ = sel.mark(i)
        moves.update(moved)
        sel.add_root_mass(i,1<<30)
        sel.best()
    assert len(sel.roots)==n and not sel.heap
    assert max(moves.values()) <= 2*(n.bit_length()-1)+1
    s = sel.stats
    assert s['extend'] == n-1 and s['split']==n-2
    assert s['retag'] <= (n-1)*(n.bit_length()-1)
    assert s['push'] <= 4*n
    print('path vertices, max switches, stats',n,max(moves.values()),sorted(s.items()))


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Assertions required')
    exhaustive()
    random()
    stress()
