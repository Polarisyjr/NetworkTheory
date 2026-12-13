"""Dyadic interval reporting for changing diagonal metrics.

The oracle returns two dictionaries. Entries whose scales changed overwrite
the previous absolute reading, the others add a normalized flow difference.
"""
from fractions import Fraction as F


class Prefix:
    def __init__(self,initial,oracle):
        self.oracle = oracle
        self.start = initial
        self.count = 0
        self.blocks = {}
        self.rows = {}

    def add(self,version):
        self.count += 1
        touched = set()
        level = 0
        left = self.count-1
        while level in self.blocks:
            left,keys = self.blocks.pop(level)
            touched.update(keys)
            for i in keys:
                del self.rows[i][level]
            level += 1
        reset,diff = self.oracle(left,version)
        assert not (reset.keys() & diff.keys())
        keys = reset.keys() | diff.keys()
        self.blocks[level] = left,keys
        for i in keys:
            self.rows.setdefault(i,{})[level] = (i in reset,
                                                 reset.get(i,diff.get(i)))
        return touched | keys

    def read(self,i):
        val = self.start[i]
        row = self.rows.get(i,{})
        for level in sorted(row,reverse=True):
            reset,x = row[level]
            val = x if reset else val+x
        return val


def dyadic(h2):
    """Nearest power of two to the square root on a logarithmic scale."""
    a = F(1)
    while h2>2*a*a:
        a *= 2
    while 2*h2<a*a:
        a /= 2
    return a


def edit(i,S,b,reading,h2,increment=None):
    """Set g=S^2 y-b. For a scale reset, pivot about a cheap reading."""
    s = S[i]
    if increment is None:
        S[i] = dyadic(h2)
        b[i] += (S[i]**2-s**2)*reading
    else:
        b[i] += s*increment
