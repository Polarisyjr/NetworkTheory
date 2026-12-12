"""M98. Nonnegative propagation under rewiring. Use exact fractions for audits."""
from fractions import Fraction as F


class Relay:
    def __init__(self,theta,degree,loss):
        self.theta = F(theta)
        self.degree = degree
        self.loss = loss  # inclusive bounds on missing mass, in units of theta
        self.arcs = {}
        self.buf = {}
        self.sent = {}
        self.alerts = set()
        self.pushed = 0
        self.extra = self.volume = F(0)
        self.initial = self.removed = 0

    def add(self,u):
        assert u not in self.arcs
        self.arcs[u] = {}
        self.buf[u] = self.sent[u] = F(0)

    def join(self,u,v,c):
        assert u[0]<v[0] and 0<c and v not in self.arcs[u]
        self.arcs[u][v] = F(c)
        assert len(self.arcs[u])<=self.degree and sum(self.arcs[u].values())<=1

    def cut(self,u,v,cover=True):
        c = self.arcs[u].pop(v)
        self.removed += 1
        if cover:
            credit = c*self.loss[u[0]]*self.theta
            self.extra += credit
            self.push(v,credit)

    def retire(self,u):
        assert not self.arcs[u] and all(u not in d for d in self.arcs.values())
        assert u not in self.alerts
        del self.buf[u],self.arcs[u],self.sent[u]

    def push(self,u,x):
        self.buf[u] += x
        if self.buf[u]<self.theta:
            return
        amount,self.buf[u] = self.buf[u],F(0)
        self.sent[u] += amount
        self.pushed += 1
        if u[0]==len(self.loss)-1:
            self.alerts.add(u)
        for v,c in self.arcs[u].items():
            self.push(v,c*amount)

    def feed(self,u,x):
        assert x>=0
        self.initial += 1
        self.volume += x
        self.push(u,x)

    def audit(self):
        load = {u:1 for u in self.arcs}
        for u,d in self.arcs.items():
            for v,c in d.items():
                load[v] += c*self.loss[u[0]]
        assert all(b<=self.loss[u[0]] for u,b in load.items())
        assert self.pushed*self.theta<=len(self.loss)*(self.volume+self.extra)

    def exact(self,values):
        data = {u:F(values.get(u,0)) for u in self.arcs}
        for u in sorted(self.arcs,key=lambda x:x[0]):
            for v,c in self.arcs[u].items():
                data[v] += c*data[u]
        return data
