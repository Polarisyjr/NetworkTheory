import math, sys
from amplifier_exact import N_inf
def fam(mt, cexp, Rmult=2.0):
    G = max(1, int(round(mt ** cexp))); k = max(2, mt // G - 1); m = G * (k + 1)
    R = Rmult * math.log(m)
    deltas = sorted(set(max(1, int(round(math.exp(R * j / max(1, G - 1))))) for j in range(G)))
    return [(k, float(d)) for d in deltas], G, k
print("  c      m      G      k   N_inf(series)  N_inf(single gadget, same k)   ratio   N_inf/log m")
for cexp in (0.25, 1/3, 0.5):
    for mt in (1000, 8000, 64000, 512000):
        gs, G, k = fam(mt, cexp)
        N, pk, av, m = N_inf(gs)
        N1, _, _, _ = N_inf([(k, 1.0)])
        print(f"{cexp:5.2f} {m:7d} {len(gs):5d} {k:6d}   {N:6d}        {N1:6d}                       {N/N1:6.2f}   {N/math.log(m):6.2f}", flush=True)
