import itertools
src = open('misc.py').read()
i = src.index('def tie_prob'); j = src.index('N = 4')
exec(src[i:j], globals())
N=3; arcs=[(0,1),(1,2),(0,2),(0,2)]
for d in ([2,0,-2],[3,1,-4],[1,1,-2]):
    for base in ([0,0,0,0],[5,5,10,10],[5,5,9,10]):
        for r in (8,16):
            print(d, base, r, tie_prob(N,arcs,base,d,r))
