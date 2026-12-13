"""Adversarial search for min-cost flow instances on which potential reduction from the analytic centre with
symmetric l_inf-box LP steps (balanced_ipm.run, alpha = 1) needs many outer iterations.
Hill climbing over costs / capacities / endpoints of a small graph.  Usage: python search_hard.py SEED [N M STEPS]"""
import io, contextlib, json, math, sys, time
import numpy as np
sys.path.insert(0, '.')
import central_path as C
from balanced_ipm import run


def centre(n, E, caps):
    f0 = caps / 2.0
    B = C.incidence(n, E)[:-1]
    x = f0.copy()
    for _ in range(30):
        x, ok = C.newton_center(B, np.zeros(len(E)), caps, 1.0, x)
        if ok:
            return x
    return None


def evaluate(n, E, c, caps, eps=1e-4):
    x = centre(n, E, caps)
    if x is None:
        return -1
    try:
        it, _ = run(n, E, c, np.zeros(len(E)), caps, x, alpha=1.0, eps=eps, max_it=600)
    except Exception:
        return -1
    if it is None:
        return 10000.0
    r = np.array(run.ratios)
    return float((r > 0.8).sum()) + float(r.max())       # number of slow steps (+ worst ratio as tie-break)


def random_instance(rng, n, m):
    E = [(int(rng.integers(v)), v) for v in range(1, n)]          # random spanning tree (connected)
    while len(E) < m:
        a, b = rng.choice(n, 2, replace=False); E.append((int(a), int(b)))
    E = np.array(E)
    flip = rng.random(m) < 0.5; E[flip] = E[flip][:, ::-1]
    c = rng.integers(-5, 6, m).astype(float)
    caps = rng.integers(1, 9, m).astype(float)
    return E, c, caps


def mutate(rng, n, E, c, caps):
    E, c, caps = E.copy(), c.copy(), caps.copy()
    e = int(rng.integers(len(E))); kind = rng.integers(3)
    if kind == 0:
        c[e] = float(np.clip(c[e] + rng.choice([-3, -2, -1, 1, 2, 3]), -50, 50))
    elif kind == 1:
        caps[e] = float(np.clip(caps[e] * rng.choice([0.5, 2.0]) if rng.random() < 0.5 else caps[e] + rng.choice([-1, 1]), 1, 256))
    elif e >= n - 1:                                                 # rewire a non-tree edge
        a, b = rng.choice(n, 2, replace=False); E[e] = (a, b)
    return E, c, caps


if __name__ == "__main__":
    seed = int(sys.argv[1]); n = int(sys.argv[2]) if len(sys.argv) > 2 else 12
    m = int(sys.argv[3]) if len(sys.argv) > 3 else 36; steps = int(sys.argv[4]) if len(sys.argv) > 4 else 400
    rng = np.random.default_rng(seed)
    E, c, caps = random_instance(rng, n, m)
    best = evaluate(n, E, c, caps); t0 = time.time(); hist = [best]
    for s in range(steps):
        E2, c2, caps2 = mutate(rng, n, E, c, caps)
        v = evaluate(n, E2, c2, caps2)
        if v >= best:
            E, c, caps, best = E2, c2, caps2, v
        hist.append(best)
    out = dict(seed=seed, n=n, m=m, best=best, hist=hist[::20], E=E.tolist(), c=c.tolist(), caps=caps.tolist(),
               secs=time.time() - t0)
    json.dump(out, open(f"../results/search2/seed{seed}_n{n}_m{m}.json", "w"))
    print(f"seed={seed} n={n} m={m} best_score={best:.3f} start={hist[0]:.3f} secs={time.time()-t0:.0f}", flush=True)
