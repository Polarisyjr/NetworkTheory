"""Check padded balls, degree charges and distances to complements in Section 7."""
from heapq import heappush, heappop
from random import Random
from curve_cycle_chain import adjacency, ends, grid


def reach(g,adj,allowed,sources):
    q = []
    for v,d in sources:
        heappush(q,(d,v,-1))
    seen = {}
    while q:
        d,x,parent = heappop(q)
        if x in seen:
            continue
        seen[x] = d
        yield x,d,parent
        for i in adj[x]:
            y = ends(g,i)[1]
            if y in allowed and y not in seen:
                heappush(q,(d+g[abs(i)][2],y,x))


def test(g):
    adj = adjacency(g,g)
    V = set(adj)
    weight = {x:1+len(adj[x]) for x in V}
    W = sum(weight.values())
    dist = {v:{x:d for x,d,p in reach(g,adj,V,[(v,0)])} for v in V}
    rounds = blocks = unpadded = scans = 0
    for k in range(11):
        r = 1<<k
        pending = set(V)
        while pending:
            rounds += 1
            left = set(V)
            mass = {v:weight[v]*len(pending)+W*(v in pending) for v in V}
            eligible = set(pending)
            covered = set()
            cost = 0
            while left:
                root = min(left)
                stream = reach(g,adj,left,[(root,0)])
                next_item = next(stream)
                visited = {}
                parents = {}
                j = 0
                while True:
                    while next_item is not None and next_item[1]<=(j+2)*r:
                        x,d,p = next_item
                        visited[x] = d
                        parents[x] = p
                        next_item = next(stream,None)
                    inner = {v for v in visited if visited[v]<=j*r}
                    if 8*sum(mass[v] for v in visited)<=9*sum(mass[v] for v in inner):
                        break
                    j += 2
                cost += sum(weight[v] for v in visited)
                block = {v for v in visited if visited[v]<=(j+1)*r}
                assert all(v==root or parents[v] in block for v in block)
                assert all({y for y,d in dist[x].items() if d<=r}<=block for x in eligible&inner)
                covered.update(eligible&inner)
                eligible.difference_update(visited)
                left -= block
                blocks += 1
                boundary = [(v,g[abs(i)][2]) for v in block for i in adj[v]
                            if ends(g,i)[1] not in block]
                complement = {x:d for x,d,p in reach(g,adj,block,boundary)}
                for v in block:
                    assert min(r,complement.get(v,r))==min([r]+[d for y,d in dist[v].items()
                                                                if y not in block])
            assert not eligible and 4*(len(pending)-len(covered))<=len(pending)
            assert 8*cost<=18*W
            scans += cost
            pending -= covered
            unpadded += len(pending)
    print('n',len(V),'m',len(g),'rounds',rounds,'blocks',blocks,'deferred',unpadded,
          'scanned mass',scans,'budget',round(2.25*W*rounds))


if __name__=='__main__':
    rng = Random(2038)
    test(grid(5))
    test({i:(i-1,i,1) for i in range(1,301)})
    test({i:(i-1,i,rng.choice((1,4,16,64))) for i in range(1,301)})
    test({i:(0,i,1<<rng.randrange(11)) for i in range(1,180)})
    print('all padded centers, rooted blocks, scan budgets and boundary distances passed')
