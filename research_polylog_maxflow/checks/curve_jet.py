"""Small exact reference for total-degree selection with signed circular shifts."""
from curve_hessian import unpack


class Jet:
    def __init__(self,values,mod):
        self.c = [x%mod for x in values]
        self.mod = mod

    def __add__(self,b):
        if isinstance(b,int):
            return Jet([self.c[0]+b]+self.c[1:],self.mod)
        return Jet([x+y for x,y in zip(self.c,b.c)],self.mod)

    __radd__ = __add__

    def __mul__(self,b):
        if isinstance(b,int):
            return Jet([x*b for x in self.c],self.mod)
        out = [0]*len(self.c)
        for i,x in enumerate(self.c):
            if x:
                for j,y in enumerate(b.c[:len(out)-i]):
                    out[i+j] += x*y
        return Jet(out,self.mod)

    __rmul__ = __mul__


def signed_digits(x,D,width):
    out = []
    for _ in range(D):
        v,x = unpack(x,width)
        out.append(v)
    # Carry beyond D negates the constant since the base to power D is -1.
    out[0] -= x
    return out


def sample(F,shifts,direction,constants=(),width=64,scale=1):
    k = F.k
    D = 1<<k.bit_length()
    mod = (1<<(width*D))+1
    def first(x):
        return Jet([0,x]+[0]*(k-1),mod)
    def take(x,i):
        if isinstance(x,int):
            return [0]*D
        return signed_digits((x.c[i]*scale)%mod,D,width)
    def constant(c):
        value = c.numerator*pow(c.denominator,-1,mod)
        return Jet([value]+[0]*k,mod)
    z = [first(pow(2,width*i,mod)) for i in shifts]+list(map(constant,constants))
    v = [first(x) for x in direction]+[0]*len(constants)
    value,h = F.apply(z,v)
    return take(value,k),[take(x,k-1) for x in h[:F.anchor]]
