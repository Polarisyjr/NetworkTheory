"""Batch terminal exchanges using an ordinary, possibly approximate flow solver."""
from collections import defaultdict
from cut_factors import compress,exchanges,recover,solve,sums
from deficit import div,round_deficit
from tight_tree import verify_transport


def ordinary(n,arcs,s,t):
    return solve(n,arcs,s,t,width=0)


def port_indices(factors,edges):
    """For re-reading terminal divergence after dyadic rounding."""
    out = []
    for f in factors:
        ix = {v:i for i,v in enumerate(f.ports)}
        entries = []
        stack = [f]
        while stack:
            g = stack.pop()
            if isinstance(g.op,int):
                u,v,_ = edges[g.op]
                if u in ix:
                    entries.append((ix[u],g.op,1))
                if v in ix:
                    entries.append((ix[v],g.op,-1))
            elif g.op is not None:
                stack.extend(g.op)
        out.append(entries)
    return out


def denominator(factors,balances,delta):
    ratio = 1
    for f,b,d in zip(factors,balances,delta):
        for cost,used,change in zip(f.table,sums(b),sums(d)):
            if change>0:
                slack = cost-used
                assert slack>0
                ratio = max(ratio,(change+slack-1)//slack)
    return 1<<(ratio-1).bit_length()


def batch(n,edges,s,t,factors,stats,oracle=ordinary,rho=1):
    assert isinstance(rho,int) and rho>=1
    ids = {s:0,t:1}
    for f in factors:
        for v in f.ports:
            ids.setdefault(v,len(ids))
    balances = [[0]*len(f.ports) for f in factors]
    incidence = port_indices(factors,edges)
    upper = max([1]+[len(f.ports)**2//4 for f in factors])
    bound = 1<<(upper-1).bit_length()
    U = sum(c for u,v,c in edges)
    x = [0]*len(edges)
    F = 0
    stats.update(calls=0,vertices=len(ids),largest=0,volume=0,scale=1,rounded=0)
    while True:
        groups = defaultdict(list)
        for h,(f,b) in enumerate(zip(factors,balances)):
            for u,v,c,i,j in exchanges(f,b):
                groups[ids[u],ids[v]].append((c,h,i,j))
        arcs = [(u,v,sum(row[0] for row in rows)) for (u,v),rows in groups.items()]
        stats['largest'] = max(stats['largest'],len(arcs))
        stats['volume'] += len(arcs)
        stats['calls'] += 1
        assert stats['calls']<=2+bound*rho*(1+U.bit_length())
        value,flow,_ = oracle(len(ids),arcs,0,1)
        assert isinstance(value,int) and value>=0
        assert len(flow)==len(arcs) and all(isinstance(z,int) and 0<=z<=c
                                           for z,(_,_,c) in zip(flow,arcs))
        assert div(len(ids),arcs,flow)==[value,-value]+[0]*(len(ids)-2)
        if value==0:
            answer = verify_transport(n,edges,s,t,[v for a in x for v in (a,0)]+[F])
            assert answer is not None
            return answer
        delta = [[0]*len(f.ports) for f in factors]
        for z,rows in zip(flow,groups.values()):
            for c,h,i,j in rows:
                portion = min(z,c)
                delta[h][i] += portion
                delta[h][j] -= portion
                z -= portion
            assert z==0
        den = denominator(factors,balances,delta)
        assert den<=bound
        stats['scale'] = max(stats['scale'],den)
        stats['rounded'] += int(value%den!=0)
        num = [[den*a+y for a,y in zip(b,d)] for b,d in zip(balances,delta)]
        raw = recover(factors,num,len(edges),den)
        F += (value+den-1)//den
        demand = [0]*n
        demand[s],demand[t] = F,-F
        x = round_deficit(n,edges,raw,den,demand)
        assert div(n,edges,x)==demand
        for h,entries in enumerate(incidence):
            row = [0]*len(factors[h].ports)
            for j,i,sign in entries:
                row[j] += sign*x[i]
            balances[h] = row
            assert sum(row)==0 and all(z<=a for z,a in zip(sums(row),factors[h].table))


def solve_batched(n,edges,s=0,t=None,*,width=4,extra=(),order=None,stats=None,
                  oracle=ordinary,rho=1):
    if t is None:
        t = n-1
    if stats is None:
        stats = {}
    assert 0<=s<n and 0<=t<n and s!=t and width>=0
    assert all(0<=u<n and 0<=v<n and isinstance(c,int) and c>=0 for u,v,c in edges)
    factors = compress(n,edges,s,t,width,set(extra),order,stats)
    return batch(n,edges,s,t,factors,stats,oracle,rho)
