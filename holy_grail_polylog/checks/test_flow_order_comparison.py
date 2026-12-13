"""Only the ordering proposal and diagnostic angle code use floating point."""
import numpy as np

from flow_box_angle import BoxGraph
from test_flow_order import strip, cube, unit_optimum
from flow_order import sweep, bfs, recover, residual, mass


def integer_trial(G, F, cap, scale=1<<24):
    # Use the best squared displacement. All chosen steps use the exact
    # rational scan rounded up to integer units, and a rounded midpoint.
    n,e = G.n,G.edges
    edges = [(i,j,c*scale) for i,j,c in e]
    demand = [F,-F]+[0]*(n-2)
    b = [a*scale for a in demand]
    x = [0]*len(e)
    for j in range(1,cap+1):
        d = residual(n,edges,x,b)
        order = (-G.inv@np.array(d,float)).tolist()
        best = -1
        for lev in [bfs(n,edges,b,x), bfs(n,edges,b,x,True), order]:
            cut,w,p = sweep(n,edges,b,x,lev,grid=1)
            assert cut is None
            assert all(t.denominator==1 for t in w)
            w = list(map(int,w))
            err = mass(residual(n,edges,w,b))
            if err*2<scale:
                from deficit import round_deficit, div
                f = round_deficit(n,e,w,scale,demand)
                assert div(n,e,f)==demand
                return j, True
            gain = sum((a-t)**2 for a,t in zip(w,x))
            if gain>best:
                best,z = gain,w
        x = [(a+t+1)//2 for a,t in zip(z,x)]
    return cap, False


if __name__=='__main__':
    for l in [8,16,32,64,128]:
        G = BoxGraph(*strip(l))
        kind,_,calls,_ = G.test(2,K=2,modes=4)
        assert integer_trial(G,2,1)==(1,True)
        print('strip length angle_status projections modes BFS_rounds',l,kind,calls,len(G.learned),1)
    print('faces L m target rounds success within 32 rounds')
    for faces in [False,True]:
        for l in [3,4,6,8]:
            n,e = cube(l,42,faces)
            F = unit_optimum(n,e)
            rounds,ok = integer_trial(BoxGraph(n,e),F,32)
            print(int(faces),l,len(e),F,rounds,ok)
