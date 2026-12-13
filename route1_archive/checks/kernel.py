"""M74. Cut constraints on the union of paths of edges above their old widths."""
from dataclasses import dataclass
from cut_sweep import spanning


@dataclass
class Kernel:
    nodes: list
    rows: list
    heavy: list
    arcs: list
    demand: list

    def violation(self,J,builder=spanning,quality=None):
        """Return a signed combination of old rows, or None on success.

        A failed bound on the quality of this small tree raises OverflowError.
        """
        n = len(self.nodes)
        w = [v for _,_,v in self.arcs]
        family = builder(n,self.arcs,w)
        if quality is not None and family.quality>quality:
            raise OverflowError('kernel quality')
        err = family.targets(self.demand)
        cap = [0]*len(err)
        for path,v in zip(family.inc,w):
            for i,_ in path:
                cap[i] += v
        j = max(range(len(err)),key=lambda i:J*abs(err[i])-cap[i])
        if J*abs(err[j])<=cap[j]:
            return None
        coeff = {row:sig for row,path in zip(self.rows,family.inc)
                 for i,sig in path if i==j}
        assert coeff and cap[j]>0
        return coeff,err[j],cap[j]


def connected(seed,inc,active,limit=None):
    """Rows sharing at least one heavy edge, closed transitively."""
    rows,seen,heavy = [seed],{seed},set()
    for j in rows:
        for e in active[j]:
            if e in heavy:
                continue
            heavy.add(e)
            if limit is not None and len(heavy)>limit:
                raise OverflowError('path component')
            for k,_ in inc[e]:
                if k not in seen:
                    seen.add(k)
                    rows.append(k)
    return rows,heavy


def assemble(C,arcs,rows,heavy,old,budget,residual):
    """old contains row widths. budget contains individual edge weights."""
    names = {}
    def node(v):
        return names.setdefault(v,len(names))
    links = [(node(j),node(C.parent[j]),old[j]) for j in rows]
    assert len(names)==len(rows)+1
    demand = [0]*len(names)
    for j,(a,b,_) in zip(rows,links):
        demand[a] += residual[j]
        demand[b] -= residual[j]
    for e in heavy:
        a,b,_ = arcs[e]
        links.append((names[a],names[b],budget[e]))
    return Kernel(list(names),rows,list(heavy),links,demand)
