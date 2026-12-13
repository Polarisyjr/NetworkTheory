"""The values are supplied by an independent calculation. Test feasible targets only."""
from flow_order_predict import price_trial
from test_flow_order import cube, unit_optimum


def run():
    print('faces L seed m F direct rounds status wins(BFS reverse plain weighted ray) final_deficit')
    for faces,l,seed in [(False,3,42),(False,4,42),(False,6,42),(False,8,42),
                         (True,3,42),(True,4,42),(True,6,42),(True,8,42),
                         (True,6,43),(True,8,43),(True,8,44)]:
        n,e = cube(l,seed,faces)
        F = unit_optimum(n,e)
        for direct in ([True,False] if (faces and l>=6 and seed==42) else [True]):
            kind,z,j,w = price_trial(n,e,F,direct=direct)
            assert kind!='cut'
            print(int(faces),l,seed,len(e),F,int(direct),j,kind,*w,
                  0 if kind=='flow' else z,flush=True)


if __name__=='__main__':
    run()
