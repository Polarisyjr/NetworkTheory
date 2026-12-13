"""Block rank-one approximation. Construction does not enumerate the open paths."""
from collections import defaultdict
from curve_reuse import plan


class Approx:
    def __init__(self,bits,h,pairs):
        self.n = n = 1<<bits
        self.w,self.cuts = plan(bits,h)
        self.k = self.w<<h
        self.W = 1<<self.w
        self.h = h
        assert len(pairs)==self.k*2*n

        def propagate(layers,swap):
            v = [1]*n
            for l in layers:
                t = [0]*n
                for e in range(2*n*l,2*n*(l+1)):
                    x,y = pairs[e]
                    if swap:
                        x,y = y,x
                    t[y] += v[x]
                v = t
            return v

        self.forward,self.reverse = [],[]
        for i in range(0,self.k,self.w):
            layers = range(i,i+self.w)
            self.forward.append(propagate(reversed(layers),True))
            self.reverse.append(propagate(layers,False))

    def factors(self,level,index):
        assert 0<=level<self.h and 0<=index<1<<(self.h-level)
        scale = self.W if level+1<self.h else 1<<(self.cuts[-1]-self.h*self.w)
        a = self.forward[index<<level]
        b = self.reverse[((index+1)<<level)-1]
        classes = 1<<self.cuts[level]
        return a,b,classes,scale

    def apply(self,level,index,x,transpose=False):
        """Numerator vector and common denominator of the approximation times x."""
        a,b,c,B = self.factors(level,index)
        if transpose:
            a,b = b,a
        assert len(x)==self.n
        z = [0]*c
        for v,y in enumerate(x):
            z[v%c] += b[v]*y
        return [B*a[v]*z[v%c] for v in range(self.n)],(self.n//c)*self.W**2


def cut_rows(n,pairs,mask,L):
    """At the chosen cut read neither the last head nor the first tail."""
    k = len(mask)
    d = 2*n
    forward,back = defaultdict(list),defaultdict(list)
    for e,(u,v) in enumerate(pairs):
        l = e//d
        if 0<l<L:
            forward[l,u].append(e)
        elif l>=L:
            back[l,v].append(e)
    def extend(start,root,layers,reverse):
        adj = back if reverse else forward
        counts = {start:1}
        for l in layers:
            nxt = defaultdict(int)
            for z,value in counts.items():
                for e in adj[l,z]:
                    if l==(L if reverse else L-1):
                        nxt[e] += value*(-1 if l==k//2 and e%d>=n else 1)
                    else:
                        y = pairs[e][0 if reverse else 1]
                        if not ((root^y)&mask[l if reverse else l+1]):
                            nxt[y] += value*(-1 if l==k//2 and e%d>=n else 1)
            counts = nxt
        return counts
    for f,(x,y) in enumerate(pairs[:d]):
        left = {f:1} if L==1 else extend(y,x,range(1,L),False)
        right = extend(x,x,range(k-1,L-1,-1),True)
        yield f,left,right


def predict(n,pairs,mask,L,batch_size):
    """Two exact protocols. Local work is not included in the communicated word count."""
    score = []
    words = 0
    group = set()
    for f,left,right in cut_rows(n,pairs,mask,L):
        group.update(i for i,t in left.items() if t)
        if (f+1)%batch_size==0 or f+1==2*n:
            words += len(group)
            group.clear()
        counts = defaultdict(int)
        for j,value in right.items():
            counts[pairs[j][0]] += value
        score.append(sum(x*counts[pairs[i][1]] for i,x in left.items()))
    return score,words,2*n*((2*n+batch_size-1)//batch_size)
