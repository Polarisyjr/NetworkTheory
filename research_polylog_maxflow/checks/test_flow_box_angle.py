"""Small numerical stress cases. Only the final integer certificates are exact."""
from random import Random

from curve_grid import cube
from flow_box_angle import BoxGraph
from test_flow_cut_groups import mincut
from test_flow_cut_lift import unit_optimum


def short_reverse(length):
    e = [(1,0,1)]
    for j in range(2):
        path = [0]+list(range(2+j*(length-1),2+(j+1)*(length-1)))+[1]
        e.extend((a,b,1) for a,b in zip(path,path[1:]))
    return 2*length,e


def unequal_blocks(lengths):
    joints = [0]+list(range(2,len(lengths)+1))+[1]
    n = len(joints)
    arcs = []
    for a,b,l in zip(joints,joints[1:],lengths):
        arcs.append((b,a,1))
        for _ in range(2):
            path = [a]+list(range(n,n+l-1))+[b]
            n += l-1
            arcs.extend((u,v,1) for u,v in zip(path,path[1:]))
    return n,arcs


def cells(copies):
    e = []
    prev = 0
    for j in range(copies):
        a,b,c,x,y,z = range(2+6*j,8+6*j)
        e += [(prev,a,1),(a,b,1),(b,c,1),(x,y,1),(y,z,1),
              (a,x,1),(c,z,1),(y,b,1)]
        prev = z
    return 2+6*copies,e+[(prev,1,1)]


def run():
    rng = Random(492)
    answered = 0
    for _ in range(80):
        n = rng.randrange(3,9)
        e = [(*rng.sample(range(n),2),rng.randrange(1,15)) for j in range(3*n)]
        g = BoxGraph(n,e)
        val,calls = g.search(4,4)
        if val is not None:
            assert val==mincut(n,e)
            answered += 1
    print('capacitated graphs certified out of 80',answered)
    for copies in [1,4,12,24]:
        n,e = cells(copies)
        val,calls = BoxGraph(n,e).search(2,4)
        assert val==1
        print('cells m value projections',copies,len(e),val,calls)
    for l in [32,64,128]:
        n,e = short_reverse(l)
        g = BoxGraph(n,e)
        assert g.test(2,2)[0]=='angle'
        kind,f,calls,_ = g.test(2,2,modes=1)
        assert kind=='flow' and calls==2 and len(g.learned)==1
        print('reverse L m angle modes projections',l,len(e),round(g.learned[0][0],6),1,calls)
    for lengths in [[32,40,48],[33,55,67,91]]:
        n,e = unequal_blocks(lengths)
        g = BoxGraph(n,e)
        kind,f,calls,_ = g.test(2,2,modes=1)
        assert kind=='flow' and calls==2 and len(g.learned)==1
        print('unequal lengths m modes projections',lengths,len(e),len(g.learned),calls)
    assert BoxGraph(4,[(0,2,3),(1,3,1)]).search()[0]==0
    print('faces L seed m value plain_K2_calls_or_stop learned_K2_calls max_modes '
          'dual_iterations_K2 plain_K8_calls')
    for faces in [False,True]:
        for l in [3,4,6,8]:
            for seed in [42,43,44]:
                n,e = cube(l,seed,faces)
                g = BoxGraph(n,e)
                want = unit_optimum(n,e)
                val,c = g.search(2)
                assert val is None or val==want
                v2,c2 = g.search(2,8)
                hist = g.history
                v8,c8 = g.search(8)
                assert v2==v8==want
                print(int(faces),l,seed,len(e),v2,c if val is not None else 'stop',
                      c2,max(r[3] for r in hist),sum(r[4] for r in hist),c8)


if __name__=='__main__':
    run()
