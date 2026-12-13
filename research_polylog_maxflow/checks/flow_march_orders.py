from flow_march import pieces,order
from flow_order_cost import price_step,dual2
from deficit import mass,residual,round_deficit,div
from curve_grid import cube
from test_flow_cut_lift import unit_optimum

def trial(n,e,target,unit=256,steps=1,limit=30):
    es=[(a,v,c*unit) for a,v,c in e]
    b=[target*unit,-target*unit]+[0]*(n-2)
    zero=[0]*len(es)
    p=[0]*n
    val=0
    if target==0:
        return 0
    for j in range(1,limit+1):
        cols,F=pieces(n,es,b,zero,p)
        best=val
        for rev in (False,True):
            level=order(n,cols,F,unit,steps,rev)
            cut,q,z,lb=price_step(n,es,b,zero,p,level)
            if cut is not None:
                assert sum(b[i] for i in cut)>sum(c for a,v,c in es if a in cut and v not in cut)
                return -j
            pp=[x+y-q[1] for x,y in zip(p,q)]
            vv,yy=dual2(es,b,zero,pp)
            assert vv>=val+2*lb
            if vv>best:
                best,pnew,ynew=vv,pp,yy
        if best==val: break
        val,p,y=best,pnew,ynew
        if mass(residual(n,es,y,b))<unit:
            d=[target,-target]+[0]*(n-2)
            f=round_deficit(n,e,y,unit,d)
            assert div(n,e,f)==d and all(0<=a<=c for a,(_,_,c) in zip(f,e))
            return j
    return None

if __name__=='__main__':
    for l in (3,4,6,8):
        n,e=cube(l,42,True)
        F=unit_optimum(n,e)
        print(l,F,trial(n,e,F,steps=1),flush=True)
