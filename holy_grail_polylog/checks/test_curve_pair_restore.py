"""Integer two-sided cleanup on perturbed feasible states, including components."""
from random import Random
from curve_pair_restore import repair
from deficit import div


def trial(seed):
    rng = Random(seed)
    n = rng.randrange(4,12)
    arcs = []
    y = []
    # Parallel edges and an isolated vertex, with signed circulations.
    for _ in range(2*n):
        cycle = rng.sample(range(n-1),rng.randrange(2,n))
        v = rng.randrange(-1000,1001)
        for a,b in zip(cycle,cycle[1:]+cycle[:1]):
            arcs.append((a,b,1))
            y.append(v)
    assert not any(div(n,arcs,y))
    pi = [rng.randrange(-2000,2001) for _ in range(n)]
    width = [1<<rng.randrange(4,11) for _ in y]
    read = [x+rng.randrange(-w//16,w//16+1) for x,w in zip(y,width)]
    band = [rng.randrange(1,100) for _ in y]
    center = [pi[a]-pi[b]+rng.randrange(-w,w+1) for (a,b,_),w in zip(arcs,band)]
    out,den,dual,stats = repair(n,arcs,read,width,center,band)
    assert not any(div(n,arcs,out))
    assert all(abs(z-x*den)*16<=3*w*den for z,x,w in zip(out,y,width))
    guess = {0:0}
    for _ in range(n):
        for v,(a,b,_) in zip(dual,arcs):
            if a in guess:
                guess[b] = guess[a]-v
            if b in guess:
                guess[a] = guess[b]+v
    assert all(guess[a]-guess[b]==z for z,(a,b,_) in zip(dual,arcs))
    assert all(abs(z-v)<=w for z,v,w in zip(dual,center,band))
    return stats


if __name__=='__main__':
    stats = [trial(i) for i in range(150)]
    print('cases moves passes trees',len(stats),*map(sum,zip(*stats)))
