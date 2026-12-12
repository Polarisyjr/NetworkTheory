"""M100. Enumerate adaptive restarts, escalation coins and hidden spikes exactly."""
from fractions import Fraction as F
from functools import lru_cache


def game(depth,steps,k,spike):
    zero = (F(0),)*(2*depth+3)
    R = 3**depth
    def mix(items):
        ret = list(zero)
        for weight,vec in items:
            for i,z in enumerate(vec):
                ret[i] += weight*z
        return tuple(ret)

    def draw(h):
        if len(h)==depth:
            yield F(1),h
            return
        for c,p in ((0,F(spike-1,spike)),(spike,F(1,spike))):
            for w,row in draw(h+(c,)):
                yield p*w,row

    @lru_cache(None)
    def state(t,h,c):
        if t==0:
            return zero
        hazard = tuple(F(1,2**(k-x)) for x in c)
        choices = []
        # WIN from any level after observing all previous samples and counters.
        for i in range(depth):
            row = mix((p,state(t-1,z,c[:i]+(0,)*(depth-i))) for p,z in draw(h[:i]))
            row = list(row)
            for j in range(i,depth):
                row[2+j] += F(1,2**k)
            choices.append(tuple(row))
        if sum(h)>=2*R:
            w = F(sum(h),2*R)
            escalated = F(1)
            items = []
            for i in reversed(range(depth)):
                chance = escalated*(1-hazard[i])
                if chance:
                    b = c[:i]+(c[i]+1,)+(0,)*(depth-i-1)
                    for p,z in draw(h[:i]):
                        items.append((chance*p,state(t-1,z,b)))
                escalated *= hazard[i]
            row = list(mix(items))
            row[0] += w*escalated
            row[1] += escalated
            for i in range(depth):
                row[2+depth+i] += escalated*h[i]
            row[-1] += 1
            choices.append(tuple(row))
        # Adversary prioritizes the probability of breaking through the top.
        return max(choices,key=lambda z:(z[1],z[0],z[-1]))

    row = list(mix((p,state(steps,z,(0,)*depth)) for p,z in draw(())))
    f,abort = row[:2]
    for i in range(depth):
        row[2+i] += F(1,2**k)
    y = row[2+depth:-1]
    assert 0<abort<=f and 2*R*f<=sum(y)
    for i in range(depth):
        assert y[i]<=row[2+i]+2*(f+sum(y[:i]))
    assert f<=sum(row[2:2+depth])
    return state.cache_info().currsize,abort


if __name__=='__main__':
    if not __debug__:
        raise RuntimeError('Assertions required')
    for depth,t,k in ((1,10,6),(2,8,4),(3,6,3)):
        size,p = game(depth,t,k,4*3**depth)
        print('levels, states, optimal escape probability',depth,size,p)
