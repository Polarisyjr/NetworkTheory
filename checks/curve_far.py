"""Dense audit of a nested inverse updated on a pruned spatial tree.
The reference code expands bases and uses dense SVDs to check the block identities.
It is not the complexity implementation.
"""
from collections import defaultdict
from itertools import product
import numpy as np


def close(a,b):
    return max(abs(i-j) for i,j in zip(a[1:],b[1:]))<=1


def parent(a):
    return (a[0]-1,)+tuple(v//2 for v in a[1:])


def block(basis,boxes):
    rows = sum(basis[a].shape[0] for a in boxes)
    cols = sum(basis[a].shape[1] for a in boxes)
    z = np.zeros((rows,cols))
    i=j=0
    for a in boxes:
        r,c = basis[a].shape
        z[i:i+r,j:j+c] = basis[a]
        i += r
        j += c
    return z


def basis_of(y,tol):
    u,s,_ = np.linalg.svd(y,full_matrices=False)
    return u[:,s>tol]


class Tree:
    def __init__(self,points,depth):
        rows = defaultdict(list)
        for i,p in enumerate(points):
            rows[(depth,)+p].append(i)
        self.levels = [[] for _ in range(depth+1)]
        self.son = defaultdict(list)
        self.depth = depth
        self.levels[-1] = sorted(rows)
        for d in reversed(range(depth)):
            for b in self.levels[d+1]:
                self.son[parent(b)].append(b)
            self.levels[d] = sorted({parent(a) for a in self.levels[d+1]})
            for a in self.levels[d]:
                rows[a] = sum((rows[b] for b in self.son[a]),[])
        self.rows = rows
        self.root, = self.levels[0]
        self.boxes = sum(self.levels,[])
        self.far = {a:sum((rows[b] for b in level if not close(a,b)),[])
                    for level in self.levels for a in level}

    def marked(self,E):
        return {a for level in self.levels for a in level for b in level
                if close(a,b) and not set(E).isdisjoint(self.rows[b])}

    def expose(self,marked):
        nodes = set()
        pairs = []
        def visit(a,b):
            nodes.update([a,b])
            if not close(a,b):
                pairs.append((a,b,'far'))
            elif a not in marked and b not in marked:
                pairs.append((a,b,'lazy'))
            elif a[0]==self.depth:
                pairs.append((a,b,'leaf'))
            else:
                pairs.append((a,b,'split'))
                for x,y in product(self.son[a],self.son[b]):
                    visit(x,y)
        visit(self.root,self.root)
        tip = [a for a in nodes if not nodes.intersection(self.son[a])]
        assert all(a[0]==self.depth or a not in marked for a in tip)
        return pairs,tip

    def nested(self,M,marked,old,tol):
        # Dense audit of the bottom-up change of coordinates.
        U = old.copy()
        for a in reversed(self.boxes):
            if a not in marked:
                continue
            if not self.son[a]:
                U[a] = np.eye(len(self.rows[a]))
            else:
                child = block(U,self.son[a])
                U[a] = child@basis_of(child.T@M[np.ix_(self.rows[a],self.far[a])],tol)
        return U


class Version:
    def __init__(self,tree,K,y,tol=1e-11):
        self.tr = tree
        self.U = tree.nested(K,set(tree.boxes),{},tol)
        self.tags = {}
        self.vec = {}
        self.y = y.copy()
        self.cells = {}
        for a,b,what in tree.expose(set(tree.boxes))[0]:
            if what!='split':
                self.cells[a,b] = self.U[a].T@K[np.ix_(tree.rows[a],tree.rows[b])]@self.U[b]

    def transfer(self,b):
        a = parent(b)
        ix = {v:i for i,v in enumerate(self.tr.rows[a])}
        return self.U[b].T@self.U[a][[ix[v] for v in self.tr.rows[b]]]

    def read(self,marked,child=None):
        # Push old tags only until the traversal stops. Unread descendants persist.
        tr,U = self.tr,self.U
        L = len(self.y)
        A,y = np.zeros((L,L)),self.y.copy()
        pairs,tips = tr.expose(marked)
        pending = {}
        for a,b,kind in pairs:
            z = pending.pop((a,b),np.zeros((U[a].shape[1],U[b].shape[1])))
            if (a,b) in self.tags:
                z += self.tags[a,b]
                if child is not None:
                    del child.tags[a,b]
            if kind=='split':
                for r,c in product(tr.son[a],tr.son[b]):
                    pending[r,c] = self.transfer(r)@z@self.transfer(c).T
            elif kind=='lazy':
                if child is not None:
                    child.tags[a,b] = z
            else:
                A[np.ix_(tr.rows[a],tr.rows[b])] = U[a]@(self.cells[a,b]+z)@U[b].T
        assert not pending
        for a in tr.boxes:
            if a not in marked and (a==tr.root or parent(a) not in marked):
                continue
            z = self.vec.get(a,np.zeros(U[a].shape[1]))
            if child is not None:
                z = child.vec.pop(a,np.zeros(U[a].shape[1]))
            if a not in marked:
                if child is not None:
                    child.vec[a] = z
            elif not tr.son[a]:
                y[tr.rows[a]] += U[a]@z
            else:
                assert child is not None
                for b in tr.son[a]:
                    child.vec[b] = child.vec.get(b,0)+self.transfer(b)@z
        return A,y

    def clone(self):
        out = object.__new__(Version)
        out.tr,out.U,out.y = self.tr,self.U,self.y
        out.cells,out.tags,out.vec = self.cells.copy(),self.tags.copy(),self.vec.copy()
        return out

    def full(self):
        return self.read(set(self.tr.boxes),self.clone())

    def edit(self,E,delta,db,tol=1e-11):
        tr = self.tr
        marked = tr.marked(E)
        pairs,tips = tr.expose(marked)
        out = self.clone()
        A,y = self.read(marked,out)
        rows = tr.rows
        full,old_y = self.full()
        assert np.allclose(A[:,E],full[:,E],atol=1e-9,rtol=0)
        assert np.allclose(y[E],old_y[E],atol=1e-9,rtol=0)
        # Verify that the active columns fit entirely on the exposed frontier.
        for a in tips:
            z = A[np.ix_(rows[a],E)]
            assert np.linalg.norm(z-self.U[a]@(self.U[a].T@z))<2e-9
        H = A[np.ix_(E,E)]
        inverse = np.linalg.inv(np.eye(len(E))+delta[:,None]*H)
        change = -A[:,E]@(inverse*delta)@A[E,:]
        dy = A[:,E]@(inverse@(db-delta*y[E]))
        target = A+change
        V = tr.nested(target,marked,self.U,tol)
        out.U = V
        for a,b,kind in pairs:
            ix = np.ix_(rows[a],rows[b])
            if kind=='lazy':
                out.tags[a,b] = out.tags[a,b]+V[a].T@change[ix]@V[b]
            elif kind!='split':
                out.cells[a,b] = V[a].T@target[ix]@V[b]
        for a in tr.boxes:
            if a in marked and not tr.son[a]:
                y[rows[a]] += dy[rows[a]]
            if a not in marked and parent(a) in marked:
                out.vec[a] = out.vec[a]+V[a].T@dy[rows[a]]
        out.y = y
        assert np.linalg.norm(out.full()[0]-full-change)<1e-7
        return out,dy,len(marked),sum(self.U[a].shape[1] for a in tips)
