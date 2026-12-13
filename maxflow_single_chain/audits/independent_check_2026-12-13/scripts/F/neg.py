# Negative controls: the simulation must FAIL when a rule of the discipline is broken.
from random import Random
import sim1
from sim1 import Sim, run, rnd, adversary

def attempt(label, patch):
    saved = {k: getattr(Sim, k) for k in ('edit', 'cut', 'step')}
    patch()
    fails = 0
    for seed in range(40):
        try:
            run(seed, 5, 15, 31, 12, (1, 2, 4), adversary, 300, 3)
        except AssertionError:
            fails += 1
    for k, v in saved.items():
        setattr(Sim, k, v)
    print(label, 'failing seeds:', fails, '/ 40')

def p1():   # edits at the exact left boundary are (wrongly) excluded from the new block
    def edit(self, e, W):
        u, v, _ = self.arcs[e]
        self.arcs[e] = (u, v, W)
        self.read[e] = self.z(e)
        for w in self.win:
            w.changed.add(e)
    Sim.edit = edit

def p2():   # a later lifetime overwrites the first-cut record
    def cut(self, name):
        u, v = self.tree.pop(name)
        g = self.p[u]-self.p[v]
        for w in self.win:
            if name in w.born:
                w.born.remove(name)
                if name in w.dead:
                    w.dead[name] = (u, v, g)
            else:
                w.dead[name] = (u, v, g)
        return u, v
    Sim.cut = cut

def p0():
    pass

attempt('control (no change)   ', p0)
attempt('left-boundary excluded', p1)
attempt('dead overwritten      ', p2)
