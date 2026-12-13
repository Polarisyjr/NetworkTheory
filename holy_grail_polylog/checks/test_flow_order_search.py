"""Unknown values, certified binary search. All suggestions use only their order."""
from curve_grid import cube
from flow_order_predict import search


if __name__=='__main__':
    for l in (4,6,8):
        n,e = cube(l,42,True)
        result,stats = search(n,e,direct=False)
        print('wired L m value target/type/rounds',l,len(e),result[0] if result else None,
              stats,flush=True)
