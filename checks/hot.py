"""M77. Scan the quotient only when the ordinary M66 queue has drained."""
from dataclasses import dataclass
from math import isqrt
from cut_sweep import spanning
from quotient import Boxes


@dataclass
class Trace:
    steps: int = 0
    score: int = 0
    alarms: int = 0
    queries: int = 0
    joint_moves: int = 0
    peak: int = 0
    square_cost: int = 0
    reason: str = ''
    fixed: int = 0
    residual_pairs: int = 0
    seen: int = 0
    released: int = 0
    expired: int = 0
    joins: int = 0
    visited: int = 0
    saved: int = 0
    retained: int = 0


def project(P,C,work,*,kernel_builder=spanning,beta=None,limit=None,audit=False,groups=False,conflict=False,signed=None,stamped=False):
    J,T = P.J,P.T
    h = P.current()
    if min(h)<256*J:
        work.reason = 'precision'
        return None
    err = C.targets([P.K*T*((v==P.s)-(v==P.t)) for v in range(P.n)])
    width = [0]*len(err)
    shifts = [0]*len(err)
    dirty = {}
    hot = set()
    for e,path in enumerate(C.inc):
        for j,s in path:
            err[j] -= s*h[e]
            width[j] += h[e]
    old = width.copy()
    initial = h.copy() if conflict else None
    boxes = Boxes(C,P.arcs,h,T,J)

    if signed is not None:
        if stamped:
            from stamped import Stamped as Signed
        else:
            from signed import Signed
        active = Signed(C,h,old,err,J,work,limit,signed)
    if groups:
        from groups import Groups
        active = Groups(C,h,old,err,J,work,limit)

    def mark(j):
        if groups:
            active.mark(j)
        if width[j]>2*old[j]:
            hot.add(j)
        else:
            hot.discard(j)
        if J*abs(err[j])>width[j]:
            dirty[j] = None
        else:
            dirty.pop(j,None)

    def value(e):
        u,v,_ = P.arcs[e]
        return P.value(e,P.p[u]-P.p[v]+sum(shifts[j]*s for j,s in C.inc[e]))

    for j in range(len(err)):
        mark(j)
    while True:
        if dirty:
            j,_ = dirty.popitem()
            coeff,r,W = {j:1},err[j],width[j]
        elif signed is not None:
            try:
                move = active.next(boxes)
            except OverflowError as exc:
                work.reason = str(exc)
                return None
            if audit:
                active.audit(h)
                from conflicts import decide
                info = decide(C,P.arcs,[max(0,x-2*y) for x,y in zip(h,active.initial)],
                              [J*z for z in err],[2*z for z in old])
                if stamped and move is None:
                    relaxed = decide(C,P.arcs,[2*max(0,x-2*y) for x,y in zip(h,active.initial)],
                                     [J*z for z in err],[4*z for z in old])
                    assert relaxed.flow is not None
                else:
                    assert (move is None)==(info.flow is not None)
            if move is None:
                break
            coeff,r,W = move
        elif conflict:
            if not hot:
                break
            from conflicts import decide
            work.queries += 1
            try:
                info = decide(C,P.arcs,[max(0,x-2*y) for x,y in zip(h,initial)],
                              [J*z for z in err],[2*z for z in old],limit)
            except OverflowError as exc:
                work.reason = str(exc)
                return None
            work.peak = max(work.peak,info.nodes)
            work.fixed += info.forced
            work.residual_pairs += info.pairs
            if info.flow is not None:
                break
            coeff = {i:c for i,c in enumerate(info.coeff) if c}
            r = sum(c*err[i] for i,c in coeff.items())
            W = sum(abs(sum(c*coeff.get(j,0) for j,c in path))*z for path,z in zip(C.inc,h))
            assert J*r>W
            work.joint_moves += 1
        elif groups:
            try:
                move = active.next(boxes,kernel_builder,beta)
            except OverflowError as exc:
                work.reason = str(exc)
                return None
            if audit:
                active.audit(h)
            if move is None:
                break
            coeff,r,W = move
        elif not hot:
            break
        else:
            work.peak = max(work.peak,len(hot))
            if limit is not None and len(hot)>limit:
                work.reason = 'hot rows'
                return None
            work.queries += 1
            work.square_cost += len(hot)**2
            try:
                info = boxes.query(hot,err,J,kernel_builder,beta)
            except OverflowError as exc:
                work.reason = str(exc)
                return None
            if info is None:
                break
            work.joint_moves += 1
            coeff,r,W = info
        if not W or P.moves>=P.max_steps:
            work.reason = 'steps'
            return None
        scan = conflict and len(coeff)>1
        if scan:
            crossing = [e for e,path in enumerate(C.inc) if sum(s*coeff.get(i,0) for i,s in path)]
            S = sum(h[e]**2 for e in crossing)
        else:
            keys = list(boxes.boundary(coeff))
            assert W==sum(boxes.mass[k] for k in keys)
            S = sum(boxes.sq[k] for k in keys)
        assert 0<S<=W*W and J*abs(r)>W
        step = min(T*T//(4*(isqrt(S-1)+1)),T*T*abs(r)//(4*S))
        assert step>0
        P.moves += 1
        work.steps += 1
        work.score += step*abs(r)
        for j,s in coeff.items():
            shifts[j] += s*(step if r>0 else -step)
            mark(j)
        if scan:
            due = crossing
        else:
            due = boxes.advance(keys,step)
            work.alarms += len(due)
        for e in due:
            v = value(e)
            if v<256*J:
                work.reason = 'precision'
                return None
            if groups:
                active.change(e,v-h[e])
            boxes.refresh(e,h[e],v)
            for j,s in C.inc[e]:
                err[j] -= s*(v-h[e])
                width[j] += v-h[e]
                mark(j)
            if signed is not None:
                active.change(boxes,e,h[e],v)
            h[e] = v
        if audit:
            if scan:
                keyset = set(crossing)
            else:
                assert len(set(keys))==len(keys)
                keyset = set(keys)
            for e,path in enumerate(C.inc):
                sig = sum(s*coeff.get(j,0) for j,s in path)
                if scan:
                    assert abs(sig)==int(e in keyset)
                else:
                    assert abs(sig)==sum(k in keyset for k in boxes.paths[e])<=1
                assert 16*J*abs(value(e)-h[e])<=h[e]
    delta = shifts+[0]
    for j in reversed(range(len(err))):
        delta[j] += delta[C.parent[j]]
    P.p = [z+v for z,v in zip(P.p,delta)]
    assert work.alarms*T*T<=128*J*max(map(len,boxes.paths))*J*work.score
    return P.current()
