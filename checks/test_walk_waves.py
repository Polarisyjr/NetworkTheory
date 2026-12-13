"""Check forced label changes in a directed acyclic network of total degree three."""
from random import Random
from walk_height import run,power
from walk_regions import Regions


def constants():
    for ell in range(1,81):
        h = ell+1
        k = 1<<ell
        rows = power((1<<20)*k*h*h)
        depth = rows.bit_length()-1
        # Three trees per row and one merging tree per column.
        width = 4+3*ell+depth
        m = rows*(6*(k-1)+2+2*k)+2*k*(rows-1)+64*h*k*(k+1)
        H = power(16*m)
        L = H.bit_length()
        K = power(16*k*L)
        P = H*K//(16*m)
        assert 1<=P and L<=40*h and width<=31*h
        assert K<=power(m) and rows>=2*k*L
        assert H>4*(128*h*k+width)*P and 512*h>8*width+3
    print('full parameters verified for exponents 1 to 80')


def network(k,rows):
    n = 2
    a = []

    def tree(size,forward):
        nonlocal n
        base = n
        n += 2*size-1
        for i in range(1,2*size-1):
            x,y = base+(i-1)//2,base+i
            a.append((x,y,1) if forward else (y,x,1))
        return base,list(range(base+size-1,n))

    def match(xs,ys):
        assert len(xs)==len(ys)
        a.extend((u,v,1) for u,v in zip(xs,ys))

    first = {}
    probes,ends = [],[]
    for i in range(rows):
        start,leaves = tree(k,True)
        mid,inputs = tree(k,False)
        last,columns = tree(k,True)
        first[start] = i
        a.extend([(0,start,1),(mid,last,1)])
        match(leaves,inputs)
        probes.append(list(range(start,mid)))
        ends.append(columns)
    width = 4+3*(k.bit_length()-1)+rows.bit_length()-1
    lengths = [(2*width+1)*(j+1) for j in range(k)]
    exits = {}
    for j,length in enumerate(lengths):
        gate,inputs = tree(rows,False)
        match([end[j] for end in ends],inputs)
        exits[gate] = j
        path = [gate]+list(range(n,n+length-1))+[1]
        n += length-1
        a.extend((u,v,1) for u,v in zip(path,path[1:]))
    deg = [0]*n
    for u,v,_ in a:
        deg[u] += 1
        deg[v] += 1
    assert max(deg[2:])==3 and len(a)==len(set(a))
    assert len(a)==rows*(6*(k-1)+2+2*k)+2*k*(rows-1)+sum(lengths)
    return n,a,first,probes,exits,width,lengths


class Trace:
    def __init__(self,n,arcs,first,probes,exits,width,lengths):
        self.arcs,self.first,self.probes = arcs,first,probes
        self.exits,self.width,self.lengths = exits,width,lengths
        self.rises = [0]*n
        self.fresh = set(range(len(probes)))
        self.used = 0
        self.prev = {}

    def rise(self,u):
        self.rises[u] += 1

    def push(self,active,d,prices,scale):
        nodes = [0]
        while nodes[-1]!=1:
            u = nodes[-1]
            i = active[u]
            v = self.arcs[i][1]
            assert d[u]>=d[v]+prices[i]
            nodes.append(v)
            if u in self.exits:
                gate = u
        j = self.exits[gate]
        assert len(nodes)-1==self.width+self.lengths[j]
        if j==self.used:
            self.used += 1
            t = self.lengths[j]
            assert d[gate]>=(4*t-3)*scale
            for r in self.fresh:
                for z in self.probes[r]:
                    assert (4*t-3-4*self.width)*scale<=d[z]<=4*(t+self.width)*scale
                    if j:
                        assert self.prev[z]<d[z]
                    self.prev[z] = d[z]
        else:
            assert j<self.used
        self.fresh.discard(self.first[nodes[1]])


def check(k,shuffled):
    data = network(k,16*k)
    n,a,first,probes,exits,width,lengths = data
    trace = Trace(*data)
    def layout(n,arcs,s,t,audit):
        order = list(range(n))
        Random(17).shuffle(order)
        return Regions(n,arcs,s,t,audit,[order])
    H = power(4*(width+lengths[-1])+1)
    y,x,z,stats,d,p = run(n,a,0,1,H,[1]*len(a),regions=layout if shuffled else Regions,trace=trace)
    assert trace.used==k and len(trace.fresh)>=8*k
    untouched = [u for r in trace.fresh for u in probes[r]]
    assert min(trace.rises[u] for u in untouched)>=k-1
    assert x==sum(y[i] for i,(u,_,_) in enumerate(a) if u==0)
    print('waves',k,int(shuffled),len(a),x,len(trace.fresh),
          (k-1)*len(untouched),sum(trace.rises),stats[6],stats[8])


if __name__=='__main__':
    constants()
    for k in (2,4,8):
        for shuffled in (False,True):
            check(k,shuffled)
