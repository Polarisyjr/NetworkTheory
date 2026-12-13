"""M75. Reciprocal response, local corrections on overlapping heavy paths."""
from heapq import heapify,heappop,heappush
from math import isqrt
from dataclasses import dataclass
from cut_sweep import spanning
from harmonic import Potential
from kernel import connected,assemble
from balance import repair,core


@dataclass
class Work:
    steps: int = 0
    score: int = 0
    alarms: int = 0
    heavy_reads: int = 0
    promotions: int = 0
    joined: int = 0
    kernels: int = 0
    peak: int = 0
    flips: int = 0
    frontier: int = 0
    reason: str = ''


def local(P,C,work,*,kernel_builder=spanning,beta=None,limit=None,audit=False):
    """One phase. Abort on excess component size, time, or kernel quality."""
    T,J,m = P.T,P.J,P.m
    inc = C.inc
    old = P.current()
    if min(old)<256*J:
        work.reason = 'precision'
        return None
    h = old.copy()
    squares = [0]*len(C.parent)
    err = C.targets([P.K*T*((v==P.s)-(v==P.t)) for v in range(P.n)])
    count = len(err)
    width,degree,clock,shift = ([0]*count for _ in range(4))
    heaps = [[] for _ in err]
    active = [set() for _ in err]
    version = [0]*m
    pending = dict.fromkeys(range(count))

    def light_timers(e):
        unit = 256*J*max(1,len(inc[e]))*old[e]
        gap = (T*T+unit-1)//unit
        for j,_ in inc[e]:
            heap = heaps[j]
            heappush(heap,(clock[j]+gap,e,version[e]))
            if len(heap)>2*degree[j]+1:
                heap[:] = [v for v in heap if v[2]==version[v[1]]]
                heapify(heap)

    for e,path in enumerate(inc):
        for j,sig in path:
            width[j] += old[e]
            squares[j] += old[e]**2
            degree[j] += 1
            err[j] -= sig*h[e]
        light_timers(e)

    def value(e):
        a,b,_ = P.arcs[e]
        z = P.p[a]-P.p[b]+sum(s*shift[j] for j,s in inc[e])
        return P.value(e,z)

    def read(e):
        now = value(e)
        if now<256*J:
            raise OverflowError('precision')
        version[e] += 1
        if h[e]<=2*old[e]<now:
            work.promotions += 1
        for j,sig in inc[e]:
            err[j] -= sig*(now-h[e])
            squares[j] += (now**2 if now<=2*old[e] else 0) - (h[e]**2 if h[e]<=2*old[e] else 0)
            if now>2*old[e]:
                active[j].add(e)
            else:
                active[j].discard(e)
            pending[j] = None
        h[e] = now
        if now<=2*old[e]:
            light_timers(e)

    try:
        while pending:
            j,_ = pending.popitem()
            if not active[j]:
                if J*abs(err[j])<=width[j]:
                    continue
                coeff,r,W,heavy = {j:1},err[j],width[j],set()
            else:
                rows,heavy = connected(j,inc,active,limit)
                work.kernels += 1
                work.peak = max(work.peak,len(heavy))
                for k in rows:
                    pending.pop(k,None)
                obj = assemble(C,P.arcs,rows,heavy,width,h,err)
                info = obj.violation(J,builder=kernel_builder,quality=beta)
                if not info:
                    continue
                coeff,r,W = info
                work.joined += 1
            if W<=0 or P.moves>=P.max_steps:
                raise OverflowError('steps')
            if audit:
                sign = [sum(s*coeff.get(i,0) for i,s in path) for path in inc]
                assert all(abs(s)<=1 for s in sign)
                assert sum(x*abs(s) for s,x in zip(sign,h))<=2*W
                assert r==sum(sig*err[k] for k,sig in coeff.items())
            S = sum(squares[k] for k in coeff)
            S += sum(h[e]**2 for e in heavy if sum(sig*coeff.get(k,0) for k,sig in inc[e]))
            if S==0:
                raise OverflowError('empty cut')
            if audit:
                assert sum(abs(s)*v*v for s,v in zip(sign,h))<=S<=4*W*W
            step = min(T*T//(4*(isqrt(S-1)+1)),T*T*abs(r)//(4*S))
            assert step>0
            work.steps += 1
            work.score += step*abs(r)
            P.moves += 1
            due = set()
            for k,s in coeff.items():
                shift[k] += s*(step if r>0 else -step)
                clock[k] += step
                heap = heaps[k]
                while heap and heap[0][0]<=clock[k]:
                    _,e,v = heappop(heap)
                    if v==version[e]:
                        due.add(e)
                pending[k] = None
            work.alarms += len(due)
            work.heavy_reads += len(heavy)
            for e in heavy|due:
                read(e)
            if audit:
                for e,z in enumerate(h):
                    assert abs(value(e)-z)*16*J<=z
                    assert z<=2*old[e] or value(e)==z
                    assert all((e in active[i])==(z>2*old[e]) for i,_ in inc[e])
    except OverflowError as exc:
        work.reason = str(exc)
        return None
    delta = shift+[0]
    for j in reversed(range(count)):
        delta[j] += delta[C.parent[j]]
    P.p = [z+v for z,v in zip(P.p,delta)]
    assert work.alarms*T*T<=256*J*J*C.width*work.score
    return P.current()


def adaptive(n,arcs,s,t,K,*,builder=spanning,alpha=1,beta=1,limit=None,
             kernel_builder=spanning,trace=None,audit=False,check_quality=False,
             quotient=False,depth=1,height=16):
    """Return a certified M49 weak candidate for rho=2, or cut/open."""
    solve,stat = local,Work
    if quotient in ("reuse","selective","tree","absorb","promote"):
        from reuse_hot import solve,Epochs
        stat = Epochs
        if quotient=="promote":
            assert height>=1 and beta>=1
            from functools import partial
            solve = partial(solve,promotion=(height,beta))
        if quotient=="absorb":
            from functools import partial
            solve = partial(solve,absorb_beta=beta)
        if quotient in ("selective","tree"):
            from functools import partial
            solve = partial(solve,selective=True,tree_beta=beta if quotient=="tree" else None)
    elif quotient in ("batches","reserve","transfer"):
        from batches import phase,BatchTrace
        from functools import partial
        assert height>=1 and beta>=1
        scale = beta+depth if quotient=="transfer" else beta
        solve = partial(phase,height=height,scale=scale,reserve=quotient!="batches",
                        transfer_depth=depth if quotient=="transfer" else None)
        stat = BatchTrace
    elif quotient in ("signed","stamped"):
        from functools import partial
        from hot import project,Trace
        solve,stat = partial(project,signed=height,stamped=quotient=="stamped"),Trace
    elif quotient=="conflicts":
        from functools import partial
        from hot import project,Trace
        solve,stat = partial(project,conflict=True),Trace
    elif quotient=="proxy":
        from proxy import phase
        solve = phase
    elif quotient=="groups":
        from functools import partial
        from hot import project
        from groups import GroupTrace
        solve,stat = partial(project,groups=True),GroupTrace
    elif quotient:
        from hot import project,Trace
        solve,stat = project,Trace
    keep,cut = core(n,arcs,s,t)
    if keep is None:
        return 'cut',cut
    a = [arcs[e] for e in keep]
    m = len(a)
    quality = beta+height if quotient=="promote" else beta
    if quotient in ("batches","reserve","transfer"):
        quality = scale+((2 if quotient=="batches" else 4)*n.bit_length()+1)*height
    P = Potential(n,a,s,t,K,128*alpha*quality*(depth if quotient=="groups" else 1))
    total,envelope = [0]*m,[0]*m
    den = 0
    while den<m:
        before = P.current()
        C = builder(n,a,before)
        if check_quality and (C.quality>alpha or (quotient=="groups" and C.width>depth)):
            return 'open',None
        work = stat()
        if trace is not None:
            trace.append(work)
        after = solve(P,C,work,kernel_builder=kernel_builder,
                      beta=beta if check_quality else None,limit=limit,audit=audit)
        if after is None:
            return 'open',None
        power = den+1
        total = [x+power*y for x,y in zip(total,after)]
        envelope = [x+power*(u+v) for x,u,v in zip(envelope,before,after)]
        den += power
    # Double total and denominator to use (old+new)/2 as the repair width.
    def checked(n,a,w):
        C = builder(n,a,w)
        if check_quality and C.quality>alpha:
            raise OverflowError('repair quality')
        return C
    try:
        trial = repair(n,a,s,t,K,alpha,checked,[2*z for z in total],envelope,2*den*P.T)
    except OverflowError:
        return 'open',None
    if trial is None:
        return 'open',None
    result = [0]*len(arcs)
    for e,z in zip(keep,trial):
        result[e] = z
    return 'weak',result
