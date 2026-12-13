"""M80. Separate joint checks by components of rapidly growing common widths."""
from dataclasses import dataclass
from hot import Trace


@dataclass
class GroupTrace(Trace):
    seen: int = 0
    max_seeds: int = 0
    released: int = 0


class Groups:
    def __init__(self,C,h,old,err,J,work,limit):
        self.C,self.old,self.err,self.J = C,old,err,J
        self.work,self.limit = work,limit
        self.adj = [set() for _ in old]
        self.base = {}
        for e,path in enumerate(C.inc):
            for i,_ in path:
                for j,_ in path:
                    if i<j:
                        self.base[i,j] = self.base.get((i,j),0)+h[e]
        self.common = self.base.copy()
        self.valid = {}
        self.pending = {}
        self.seeds = set()

    def mark(self,i):
        if self.J*abs(self.err[i])>2*self.old[i]:
            self.seeds.add(i)
            if i not in self.valid:
                self.pending[i] = None
        else:
            self.seeds.discard(i)
            self.pending.pop(i,None)

    def change(self,e,delta):
        if not delta:
            return
        path = self.C.inc[e]
        for i,_ in path:
            if i in self.valid:
                # Discard the whole certificate once. No graph search on removal.
                group = self.valid[i]
                self.work.released += len(group)
                for k in group:
                    del self.valid[k]
                    self.mark(k)
            for j,_ in path:
                if i<j:
                    self.common[i,j] += delta
                    if self.common[i,j]>2*self.base[i,j]:
                        self.adj[i].add(j)
                        self.adj[j].add(i)
                    else:
                        self.adj[i].discard(j)
                        self.adj[j].discard(i)

    def next(self,B,builder,beta):
        self.work.max_seeds = max(self.work.max_seeds,len(self.seeds))
        while self.pending:
            i,_ = self.pending.popitem()
            queue,U = [i],{i}
            for j in queue:
                for k in self.adj[j]:
                    if k not in U:
                        U.add(k)
                        if self.limit is not None and len(U)>self.limit:
                            raise OverflowError('group size')
                        queue.append(k)
            assert not any(j in self.valid for j in U)
            self.work.queries += 1
            self.work.peak = max(self.work.peak,len(U))
            self.work.seen += len(U)
            self.work.square_cost += len(U)**2
            move = B.query(U,self.err,self.J,builder,beta)
            if move is not None:
                self.pending[i] = None
                self.work.joint_moves += 1
                return move
            for j in U:
                self.valid[j] = U
                self.pending.pop(j,None)
        return None

    def audit(self,h):
        assert self.seeds=={j for j,r in enumerate(self.err) if self.J*abs(r)>2*self.old[j]}
        assert set(self.pending)==self.seeds-set(self.valid)
        assert all(self.valid[k] is U for j,U in self.valid.items() for k in self.adj[j])
        assert self.work.released<=self.work.seen
        use = [0]*len(self.old)
        for e,path in enumerate(self.C.inc):
            # Count one contribution per OTHER component touched.
            comp = {id(self.valid[i]) for i,_ in path if i in self.valid}
            for j,_ in path:
                use[j] += h[e]*(len(comp)-(j in self.valid))
        assert all(v<=2*self.C.width*w for v,w in zip(use,self.old))
