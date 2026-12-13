"""Sparse dyadic history for simultaneous primal and dual increments."""


class History:
    def __init__(self,project):
        # project(v) returns the sparse normalized circulation component.
        self.project = project
        self.blocks = {}
        self.flow = {}
        self.dual = {}
        self.cost = 0
        self.peak = 0

    def apply(self,x,q,sign,touched):
        for i in x.keys() | q.keys():
            a = q.get(i,0)
            self.flow[i] = self.flow.get(i,0)+sign*a
            self.dual[i] = self.dual.get(i,0)+sign*(a-x.get(i,0))
            touched.add(i)

    def add(self,i,step):
        touched = set()
        x = {i:step}
        level = 0
        while level in self.blocks:
            old,q = self.blocks.pop(level)
            self.apply(old,q,-1,touched)
            for j,w in old.items():
                x[j] = x.get(j,0)+w
                if not x[j]:
                    del x[j]
            level += 1
        q = self.project(x) if x else {}
        self.blocks[level] = x,q
        self.apply(x,q,1,touched)
        self.cost += len(x)+sum(a*a for a in x.values())
        self.peak = max(self.peak,max(map(abs,x.values()),default=0))
        return touched
