"""M83. Dynamic signed-demand certificate on a fixed spanning forest."""
class RangeMax:
    """Range increments and global maximum on a fixed array."""
    def __init__(self,size):
        self.n = size
        self.best = [0]*(4*size)
        self.shift = [0]*(4*size)

    def add(self,a,b,x):
        if a>=b or not x:
            return
        todo = [(1,0,self.n)]
        while todo:
            j,l,r = todo.pop()
            if j<0:
                k = -j
                self.best[k] = self.shift[k]+max(self.best[2*k:2*k+2])
            elif a<=l and r<=b:
                self.best[j] += x
                self.shift[j] += x
            elif l<b and a<r:
                mid = (l+r)//2
                todo.extend([(-j,l,r),(2*j,l,mid),(2*j+1,mid,r)])

    def get(self,v):
        j,l,r = 1,0,self.n
        ans = 0
        while True:
            ans += self.shift[j]
            if r-l==1:
                return ans
            mid = (l+r)//2
            if v<mid:
                j,r = 2*j,mid
            else:
                j,l = 2*j+1,mid


class TreeCheck:
    def __init__(self,n,arcs,demand,J,beta):
        self.arcs,self.J,self.beta = arcs,J,beta
        self.pos,self.head,self.depth = [0]*n,[0]*n,[0]*n
        self.parent,self.edge = [-1]*n,[-1]*n
        self.child = {}
        # Kruskal in decreasing initial width, preserving parallel edge IDs.
        root = list(range(n))
        rank = [1]*n
        def find(x):
            while x!=root[x]:
                root[x] = root[root[x]]
                x = root[x]
            return x
        adj = [[] for _ in range(n)]
        for e in sorted(range(len(arcs)),key=lambda i:-arcs[i][2]):
            x,y,_ = arcs[e]
            a,b = find(x),find(y)
            if a==b:
                continue
            if rank[a]<rank[b]:
                a,b = b,a
            root[b] = a
            rank[a] += rank[b]
            adj[x].append((y,e))
            adj[y].append((x,e))
        order,roots = [],[]
        for v in range(n):
            if self.parent[v]!=-1:
                continue
            roots.append(v)
            self.parent[v] = v
            stack = [v]
            while stack:
                u = stack.pop()
                order.append(u)
                for x,e in adj[u]:
                    if x!=self.parent[u]:
                        self.parent[x] = u
                        self.edge[x] = e
                        self.child[e] = x
                        self.depth[x] = self.depth[u]+1
                        stack.append(x)
        self.order = order
        value = list(demand)
        size,heavy = [1]*n,[-1]*n
        for u in reversed(order):
            p = self.parent[u]
            if p!=u:
                value[p] += value[u]
                size[p] += size[u]
                if heavy[p]<0 or size[u]>size[heavy[p]]:
                    heavy[p] = u
        self.balanced = all(value[u]==0 for u in roots)
        index = 0
        for u in order:
            if heavy[self.parent[u]]==u:
                continue
            v = u
            while v>=0:
                self.head[v],self.pos[v] = u,index
                index += 1
                v = heavy[v]
        assert index==n
        self.plus,self.minus = RangeMax(n),RangeMax(n)
        for u in order:
            if u!=self.parent[u]:
                w = beta*arcs[self.edge[u]][2]
                i = self.pos[u]
                self.plus.add(i,i+1,J*value[u]-w)
                self.minus.add(i,i+1,-J*value[u]-w)

    def difference(self,x,y,delta):
        # Change the scaled demand by +delta at x and -delta at y.
        while self.head[x]!=self.head[y]:
            u,v = self.head[x],self.head[y]
            if self.depth[u]<self.depth[v]:
                x,y,delta = y,x,-delta
                u = self.head[x]
            i,j = self.pos[u],self.pos[x]+1
            self.plus.add(i,j,delta)
            self.minus.add(i,j,-delta)
            assert u!=self.parent[u]
            x = self.parent[u]
        if self.depth[x]<self.depth[y]:
            x,y,delta = y,x,-delta
        i,j = self.pos[y]+1,self.pos[x]+1
        self.plus.add(i,j,delta)
        self.minus.add(i,j,-delta)

    def update(self,e,change,oriented):
        """Width grows by change and cached flow in the stored direction by oriented."""
        x,y,_ = self.arcs[e]
        self.difference(x,y,-self.J*oriented)
        if e in self.child:
            i = self.pos[self.child[e]]
            self.plus.add(i,i+1,-self.beta*change)
            self.minus.add(i,i+1,-self.beta*change)

    def passed(self):
        return self.balanced and max(self.plus.best[1],self.minus.best[1])<=0
