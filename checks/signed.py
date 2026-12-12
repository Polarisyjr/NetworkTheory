"""M95. Maintain components joined only by incompatible corrections on growing edges."""
from collections import defaultdict
from conflicts import maxflow


class Signed:
    def __init__(self,C,h,old,err,J,work,limit,degree):
        self.C,self.initial,self.old,self.err = C,h.copy(),old,err
        self.work,self.J,self.limit,self.degree = work,J,limit,degree
        self.valid,self.pending = {},{}
        self.together = [dict() for _ in old]
        self.adj = [set() for _ in old]
        self.total = [0]*len(old)
        self.mass = defaultdict(int)
        self.signs = [self.need(j) for j in range(len(old))]
        for j in range(len(old)):
            self.mark(j)

    def need(self,j):
        if len(self.together[j])>self.degree:
            return (-1,1)
        return tuple(s for s in (-1,1) if s*self.J*self.err[j]+self.total[j]>2*self.old[j])

    def mark(self,j):
        if j not in self.valid and self.J*abs(self.err[j])>2*self.old[j]:
            self.pending[j] = None
        else:
            self.pending.pop(j,None)

    def revoke(self,j):
        if j in self.valid:
            group = self.valid[j]
            self.work.released += len(group)
            for i in group:
                del self.valid[i]
                self.mark(i)

    def contact(self,i,j,on):
        self.revoke(i)
        self.revoke(j)

    def change(self,B,e,old,new):
        if old==new:
            return
        path = self.C.inc[e]
        delta = max(0,new-2*self.initial[e])-max(0,old-2*self.initial[e])
        pairs = set()
        for i,s in path:
            self.revoke(i)
            self.total[i] += delta
            if delta:
                for j,t in path:
                    if i==j:
                        continue
                    p = self.together[i]
                    z = p.get(j,0)+delta*s*t
                    if z:
                        assert z*s*t>0
                        p[j] = z
                    else:
                        del p[j]
                    pairs.add((min(i,j),max(i,j)))
        if delta:
            for key in B.paths[e]:
                self.mass[key] += delta
        for i,s in path:
            sign = self.need(i)
            if sign!=self.signs[i]:
                self.signs[i] = sign
                assert len(self.together[i])<=self.degree+len(path)
                for j in self.together[i]:
                    pairs.add((min(i,j),max(i,j)))
            self.mark(i)
        for i,j in pairs:
            product = self.together[i].get(j,0)
            on = any(a*b*product<0 for a in self.signs[i] for b in self.signs[j])
            if on!=(j in self.adj[i]):
                self.contact(i,j,on)
                if on:
                    self.adj[i].add(j)
                    self.adj[j].add(i)
                else:
                    self.adj[i].remove(j)
                    self.adj[j].remove(i)

    def trivial(self,U):
        assert all(i not in self.valid for i in U)
        return False

    def commit(self,U):
        for i in U:
            self.valid[i] = U
            self.pending.pop(i,None)

    def next(self,B):
        while self.pending:
            j,_ = self.pending.popitem()
            todo,U = [j],{j}
            for v in todo:
                for u in self.adj[v]:
                    if u not in U:
                        U.add(u)
                        if self.limit is not None and len(U)>self.limit:
                            raise OverflowError('signed component')
                        todo.append(u)
            if self.trivial(U):
                continue
            self.work.seen += len(U)
            self.work.peak = max(self.work.peak,len(U))
            self.work.queries += 1
            self.work.square_cost += len(U)**2
            _,links,demand,chords = B.shrink(U,self.err,self.mass)
            graph = [(x,y,2*self.old[i],2*self.old[i]) for i,(x,y) in links.items()]
            graph.extend((x,y,c,c) for x,y,c in chords)
            self.work.residual_pairs += len(chords)
            _,cut = maxflow(len(demand),graph,[self.J*x for x in demand])
            if cut is not None:
                self.pending[j] = None
                coeff = {i:cut[x]-cut[y] for i,(x,y) in links.items() if cut[x]!=cut[y]}
                r = sum(a*self.err[i] for i,a in coeff.items())
                w = sum(B.mass[k] for k in B.boundary(coeff))
                assert self.J*r>w
                self.work.joint_moves += 1
                return coeff,r,w
            self.commit(U)
        return None

    def audit_valid(self):
        assert self.work.released<=self.work.seen
        assert set(self.pending)=={i for i,z in enumerate(self.err)
                                  if self.J*abs(z)>2*self.old[i] and i not in self.valid}
        assert all(self.valid[k] is U for j,U in self.valid.items() for k in self.adj[j])

    def audit(self,h):
        self.audit_valid()
        assert all(self.signs[j]==self.need(j) for j in range(len(self.old)))
        adj = [set() for _ in self.old]
        total = [0]*len(self.old)
        for e,path in enumerate(self.C.inc):
            g = max(0,h[e]-2*self.initial[e])
            if g:
                for i,s in path:
                    total[i] += g
                    for j,t in path:
                        if i!=j and any(a*s*b*t<0 for a in self.signs[i] for b in self.signs[j]):
                            adj[i].add(j)
        assert total==self.total and adj==self.adj
