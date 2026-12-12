"""M78. Reuse a sampled tree while its aggregated widths are comparable."""
from dataclasses import dataclass
from math import isqrt
from cut_sweep import spanning
from hot import Trace
from quotient import Boxes
from replay_tree import Reusable


@dataclass
class Epochs(Trace):
    builds: int = 0
    wakeups: int = 0
    reused: int = 0
    hot_peak: int = 0
    avoided: int = 0
    tree_pass: int = 0
    absorb_pass: int = 0
    terminal_peak: int = 0
    label_visits: int = 0
    label_pass: int = 0


def solve(P,C,work,*,kernel_builder=spanning,beta=None,limit=None,audit=False,selective=False,tree_beta=None,absorb_beta=None,promotion=None):
    T,J = P.T,P.J
    h = P.current()
    if min(h)<256*J:
        work.reason = 'precision'
        return None
    B = Boxes(C,P.arcs,h,T,J)
    err = C.targets([P.K*T*((v==P.s)-(v==P.t)) for v in range(P.n)])
    width = [0]*len(err)
    for e,path in enumerate(C.inc):
        for j,s in path:
            err[j] -= s*h[e]
            width[j] += h[e]
    old = width.copy()
    shifts = [0]*len(err)
    dirty = {}
    hot,covered,seeds,missed = set(),set(),set(),set()
    if selective:
        from closure import Influence
        influence = Influence(C.inc,h,old)
    Q = None
    labels = None
    if promotion is not None:
        assert not selective and tree_beta is None
        from promote import Promotion
        labels = Promotion(C,P.arcs,h,old,J,*promotion,anchor=P.s)

    def mark(j):
        if width[j]>2*old[j]:
            hot.add(j)
            if Q is not None and j in Q.links:
                covered.add(j)
        else:
            hot.discard(j)
            covered.discard(j)
        if selective and J*abs(err[j])>2*old[j]:
            seeds.add(j)
            if Q is None or j not in Q.links:
                missed.add(j)
        else:
            seeds.discard(j)
            missed.discard(j)
        if J*abs(err[j])>width[j]:
            dirty[j] = None
        else:
            dirty.pop(j,None)

    def value(e):
        a,b,_ = P.arcs[e]
        diff = P.p[a]-P.p[b]+sum(s*shifts[j] for j,s in C.inc[e])
        if Q is not None:
            diff += Q.value(e)
        return P.value(e,diff)

    for j in range(len(err)):
        mark(j)
    while True:
        joint = False
        if dirty:
            j,_ = dirty.popitem()
            keys = list(B.boundary({j:1}))
            r,W,S = err[j],width[j],sum(B.sq[k] for k in keys)
        elif not hot or (selective and not seeds):
            if hot:
                work.avoided += 1
            break
        else:
            if absorb_beta is not None:
                from absorb import projected
                if projected(C,P.arcs,h,P.s,err,hot,J,absorb_beta):
                    work.absorb_pass += 1
                    break
                absorb_beta = None
            if labels is not None and (Q is None or not Q.dirty):
                U = labels.settle(err)
                work.label_visits = labels.visits
                work.terminal_peak = len(U)
                if audit:
                    labels.audit(err)
                if not U:
                    work.label_pass += 1
                    break
            work.queries += 1
            work.hot_peak = max(work.hot_peak,len(hot))
            if (Q is not None and Q.witness is not None and Q.witness.passed()
                    and (len(covered)==len(hot) or (not Q.dirty and selective and not missed and influence.stable(Q.links)))):
                work.tree_pass += 1
                break
            old_ok = Q is not None and not Q.dirty and not Q.changed
            if old_ok:
                if labels is not None:
                    old_ok = len(Q.links)==len(U)
                else:
                    old_ok = len(covered)==len(hot) or (selective and not missed and influence.stable(Q.links))
            if old_ok:
                work.reused += 1
                break
            if Q is None or not Q.dirty:
                if Q is not None:
                    Q.close(shifts)
                    work.wakeups += Q.wakeups
                if not selective and limit is not None and len(U if labels is not None else hot)>limit:
                    work.reason = 'hot rows'
                    return None
                try:
                    if labels is None:
                        U = influence.select(seeds,hot,limit) if selective else hot
                    Q = Reusable(B,U,err,J,kernel_builder,beta,tree_beta)
                except OverflowError as exc:
                    work.reason = str(exc)
                    return None
                work.builds += 1
                work.peak = max(work.peak,len(U))
                work.square_cost += len(U)**2
                # Keep a count of omitted hot rows without scanning the entire set.
                covered = {j for j in U if j in hot}
                if selective:
                    missed.clear()
                if Q.witness is not None and Q.witness.passed():
                    work.tree_pass += 1
                    break
            else:
                work.reused += 1
            if not Q.dirty:
                assert not Q.changed
                if labels is not None:
                    assert set(Q.links)==U
                else:
                    assert len(covered)==len(hot) or (selective and not missed and influence.stable(Q.links))
                break
            joint = True
            work.joint_moves += 1
            j,_ = Q.dirty.popitem()
            r,W,S = Q.err[j],Q.width[j],Q.sq[j]
        if not W or P.moves>=P.max_steps:
            work.reason = 'steps'
            return None
        assert 0<S<=W*W and J*abs(r)>W
        step = min(T*T//(4*(isqrt(S-1)+1)),T*T*abs(r)//(4*S))
        assert step>0
        work.steps += 1
        P.moves += 1
        work.score += step*abs(r)
        amount = step if r>0 else -step
        if joint:
            Q.mark(j)
            due,rearm = Q.apply(j,amount)
        else:
            mark(j)
            shifts[j] += amount
            if Q is not None:
                due,rearm = Q.direct(keys,step)
            else:
                due = B.advance(keys,step)
        work.alarms += len(due)
        for e in due:
            v = value(e)
            if v<256*J:
                work.reason = 'precision'
                return None
            if Q is None:
                B.refresh(e,h[e],v)
            else:
                Q.replace(e,h[e],v,rearm)
            if labels is not None:
                labels.change(e,v-h[e])
            if selective:
                influence.change(e,v-h[e])
            for k,s in C.inc[e]:
                err[k] -= s*(v-h[e])
                width[k] += v-h[e]
                mark(k)
            h[e] = v
        if Q is not None:
            for key in rearm:
                Q.arm(key)
        if audit:
            for e,v in enumerate(h):
                assert 16*J*abs(value(e)-v)<=v
            if Q is not None:
                assert covered==hot.intersection(Q.links)
                from deficit import residual
                d = residual(P.n,P.arcs,h,[P.K*T*((v==P.s)-(v==P.t)) for v in range(P.n)])
                assert C.targets(d)==err
                _,_,b,_ = B.shrink(Q.links,err)
                assert Q.tree.targets(b)==Q.err
    if Q is not None:
        Q.close(shifts)
        work.wakeups += Q.wakeups
    pot = shifts+[0]
    for j in reversed(range(len(err))):
        pot[j] += pot[C.parent[j]]
    P.p = [z+v for z,v in zip(P.p,pot)]
    assert work.alarms*T*T<=128*J*J*max(map(len,B.paths))*work.score
    return P.current()
