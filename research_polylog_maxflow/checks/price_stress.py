"""Optional stress runs. Report phase counts, not a bound. Random costs use 256 bits."""
from random import Random
from price_repair import repair

def stress(n,rows,seed,mode='series',bits=256):
    R=1<<bits
    rng=Random(seed)
    edges=rows+[(n-1,0,sum(w for u,v,w in rows))]
    c=[rng.randint(1,R) for e in edges]
    c[-1]-=2*len(c)*R
    def empty(n,a):
        raise AssertionError(('unexpected kernel',len(a)))
    x,log=repair(n,edges,c,1,[-c[-1]]+[0]*(n-1),1,empty,batch=True,hard=mode)
    return len(log)-1

def matching(k,deg,rng):
    return 2*k+2,[(0,i+1,1) for i in range(k)]+[(k+i+1,2*k+1,1) for i in range(k)]+[(i+1,k+j+1,1) for i in range(k) for j in rng.sample(range(k),deg)]

def layers(k,h,deg,rng):
    return k*h+2,[(0,i+1,1) for i in range(k)]+[(k*(h-1)+i+1,k*h+1,1) for i in range(k)]+[(k*z+i+1,k*(z+1)+j+1,1) for z in range(h-1) for i in range(k) for j in rng.sample(range(k),deg)]

def dense(k,rng):
    return k,[(i,j,rng.randint(1,20)) for i in range(k-1) for j in range(1,k) if i!=j and rng.randrange(4)==0]

def ladder(k,rng):
    return k+2,[(0,i,1) for i in range(1,k+1)]+[(i,k+1,1) for i in range(1,k+1)]+[(i,i+1,k) for i in range(1,k)]

if __name__=='__main__':
    for k in [8,16,32,64,128]:
        for label,gen in [('match',lambda r:matching(k,4,r)),('ladder',lambda r:ladder(k,r)),('layer',lambda r:layers(k,5,3,r)),('dense',lambda r:dense(k,r))]:
            result=[]
            for i in range(3):
                n,a=gen(Random(297+i))
                result.append(stress(n,a,298+i))
            print(k,label,len(a),result,flush=True)
