"""Two-sided sampling for the difference of two perturbed constrained inverses."""
from math import ceil
from statistics import median


def series(draw,diag,e,depth,rng):
    # Degree j with probability 2**(-1-j)/(1-2**(-depth)).
    slot = rng.randrange(1,(1<<depth))
    j = depth-slot.bit_length()
    i,val = draw(e,rng)
    for _ in range(j):
        val *= -diag[i]
        if val==0:
            return i,0.
        i,mul = draw(i,rng)
        val *= mul
    return i,val*2**(j+1)*(1-2.**(-depth))


def estimate(draw,n,left,right,src,patch,trend,dt,weights,depth,budget,repeats,rng):
    """src(i) is the left input. 'patch' lists the union of changed coordinates.
    The right input differs by patch plus dt times trend.
    'budget' includes the accuracy and sampler moment factors.
    """
    seen = {}
    assert repeats%2
    paths = reverse = 0
    for step in range(repeats):
        def put(i,val):
            if i not in seen:
                seen[i] = [0.]*repeats
            seen[i][step] += val
        for i,b in patch.items():
            d = right[i]-left[i]
            count = ceil(budget*(b*b+d*d*weights[i]))
            paths += count
            for _ in range(count):
                load = b
                if d:
                    j,w = series(draw,left,i,depth,rng)
                    load -= d*w*src(j)
                    reverse += 1
                k,z = series(draw,right,i,depth,rng)
                put(k,z*load/count)
        count = ceil(budget*n*dt*dt)
        paths += count
        for _ in range(count):
            i = rng.randrange(n)
            k,z = series(draw,right,i,depth,rng)
            put(k,z*dt*trend(i)*n/count)
    return {i:median(row) for i,row in seen.items()},paths,reverse
