import sys, time
from hp2 import scenario
t0=time.time()
for (seed,n,base,cfac) in [(1,7,[4],1),(2,8,[3],1),(3,7,[4],2),(4,9,[3],1)]:
    res = scenario(seed,n,base,cfac,False,'vertex',maxdel=45)
    print(n,base,cfac,res,round(time.time()-t0,1),flush=True)
