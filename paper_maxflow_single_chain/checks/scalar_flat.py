"""One decremental table using the general scalar decomposition and M165 rate.
Weights are stored before the single common 1/(1-epsilon) adjustment.
"""
from fractions import Fraction

from flat import Static, ObservedBlock, Flat
from scalar_partition import partition
from height_prune import Heights
from targets import inverse


class ScalarBlock(ObservedBlock):
    pruner = Heights

    def rate(self,pairs,d,ctx):
        value = inverse(ctx.N,d,self.prune.b,ctx.delta)
        ctx.stats['exact' if value==1 else 'random'] += 1
        return value


class ScalarStatic(Static):
    block_type = ScalarBlock

    def __init__(self,edges,cap,N,delta,rng):
        self.N = N
        super().__init__(edges,cap,1,delta,rng)

    def partition(self,vertices,pairs,d):
        # d is the real port bound; use the *padded* degree for M151.
        return partition(vertices,pairs,2*d,self.N,self.rng,self.stats)


class ScalarFlat(Flat):
    def __init__(self,edges,n,B,N,epsilon,rng):
        assert N>=max(16,4*n) and 0<epsilon<1
        self.N = N
        h = (2*N-1).bit_length()
        cap = 17*h*49152*(512*h)**2
        # delta <= epsilon*3*phi/16 at the worst terminal round.
        upper = Fraction(9,256*cap)*Fraction(epsilon)
        delta = Fraction(1,1<<((upper.denominator-1)//upper.numerator).bit_length())
        assert delta<=upper<2*delta
        self.factor = 1/(1-Fraction(epsilon))
        super().__init__(edges,n,B,1,delta,rng)

    def static_type(self,edges,cap,target,delta,rng):
        return ScalarStatic(edges,cap,self.N,delta,rng)
