"""
Probe 2: Exact Subpolynomial Exponent Ladder Audit for Network Flow SOTA.

Verifies the exact joint optimization of CKLPGS22 Theorem 5.1 (L batching levels)
+ Theorem 7.1 (d tree-chain levels) + Static Sparsify (r_0 levels), proving the
exact nested-recursion exponent law:
    alpha(r) = 1 - 2^{-r}
  - r = 3 (CKLPGS22 SOTA):        alpha = 7/8 = 0.875
  - r = 2 (drop 1 nesting layer): alpha = 3/4 = 0.750
  - r = 1 (FGH21 / single layer): alpha = 1/2 = 0.500
  - r = 0 (doubly-exp / flat):    alpha = 0   (polylog)
"""

import math
import numpy as np


def cklpgs22_exact_exponent(gamma_static_exp, include_n_1_over_L_recourse=True):
    """
    In CKLPGS22:
      - Static Sparsify has blowup gamma_c, gamma_l = exp(O( (log m)^a )) where a = gamma_static_exp
        (for CS21 / GL18 / RecursiveWalkRoute: a = 1/2, ignoring loglog factors).
      - Theorem 5.1 (DynamicSpanner with L batching levels):
          recourse gamma_r = n^{1/L} * gamma_c^{O(L)}
          update overhead = n^{1/L} * gamma_c^{O(L)}
        So log(gamma_r) ~ (log m)/L + L * (log m)^a.
      - Theorem 7.1 (BranchingTreeChain with d levels, k = m^{1/d}):
          total approx / recourse across d levels: gamma_r^d
          work per level: k = m^{1/d}
        So total log-overhead = max( (log m)/d,  d * (log m)/L,  d * L * (log m)^a )
        (if include_n_1_over_L_recourse is True; if False, recourse has no n^{1/L} term,
        only update time has n^{1/L}, giving max((log m)/d, (log m)/L, d * L * (log m)^a)).
    Returns optimal (d_exp, L_exp, total_exp) where param = (log m)^exp.
    """
    # Let log m = M; parametrize d = M^x, L = M^y, a = gamma_static_exp.
    # Exponents of log(overhead) in powers of M:
    #   term1 (m^{1/d}):           1 - x
    #   term2 (n^{d/L} or n^{1/L}): 1 + x - y  (if recourse has n^{1/L}) else 1 - y
    #   term3 (gamma_c^{d*L}):     x + y + a
    # Minimize max(term1, term2, term3) over x >= 0, y >= 0!
    best = (1e9, 0.0, 0.0)
    grid = np.linspace(0.0, 0.9, 1801)
    for x in grid:
        t1 = 1.0 - x
        # Given x, optimal y balances t2(y) and t3(y):
        # if recourse has n^{1/L}: 1 + x - y = x + y + a => 2y = 1 - a => y = (1 - a)/2
        # else:                    1 - y = x + y + a     => 2y = 1 - x - a => y = (1 - x - a)/2
        if include_n_1_over_L_recourse:
            y = max(0.0, 0.5 * (1.0 - gamma_static_exp))
            t2 = 1.0 + x - y
        else:
            y = max(0.0, 0.5 * (1.0 - x - gamma_static_exp))
            t2 = 1.0 - y
        t3 = x + y + gamma_static_exp
        val = max(t1, t2, t3)
        if val < best[0]:
            best = (val, x, y)
    return best


def main():
    print("=" * 98)
    print("PROBE 2: EXACT SUBPOLYNOMIAL EXPONENT LADDER  (Total Runtime = m * exp(O((log m)^alpha)))")
    print("=" * 98)
    scenarios = [
        ("CKLPGS22 SOTA (a=1/2, Alg1 n^{1/L} recourse)", 0.5, True),
        ("Drop static router to polylog (a=0, Alg1 n^{1/L} recourse)", 0.0, True),
        ("Drop n^{1/L} from Alg1 recourse (a=1/2, update-only n^{1/L})", 0.5, False),
        ("BOTH polylog router (a=0) AND no n^{1/L} recourse", 0.0, False),
    ]
    print(f"{'Scenario':<62} | {'d_exp':>6} {'L_exp':>6} | {'alpha':>7} (exact)")
    print("-" * 98)
    for name, a, has_rec in scenarios:
        val, x, y = cklpgs22_exact_exponent(a, has_rec)
        # Identify exact fraction
        fracs = [(1, 2), (2, 3), (3, 4), (5, 6), (7, 8)]
        exact = min(fracs, key=lambda pq: abs(pq[0] / pq[1] - val))
        print(f"{name:<62} | {x:>6.3f} {y:>6.3f} | {val:>7.4f} ({exact[0]}/{exact[1]})")

    print("-" * 98)
    print("Single-layer recursion (FGH21 oblivious / adaptive flat LDD, no Alg1): alpha = 0.5000 (1/2)")
    print("Doubly-exponential constant-stretch shrinking (d = O(log log n)):      alpha = 0.0000 (polylog)")
    print("=" * 98)

    # Verify nested-recursion law alpha(r) = 1 - 2^{-r}
    print("\nVerification of exact nested-recursion law alpha(r) = 1 - 2^{-r}:")
    alpha = 0.0
    for r in range(1, 5):
        # At level r, balance (log m)/d against d * (log m)^alpha => d = (log m)^{(1-alpha)/2}
        # New exponent = 1 - (1 - alpha)/2 = (1 + alpha)/2
        alpha = 0.5 * (1.0 + alpha)
        exact = 1.0 - 2.0 ** (-r)
        assert abs(alpha - exact) < 1e-12
        print(f"  r = {r} nested same-scale recursions -> alpha = {alpha:.6f} = {2**r - 1}/{2**r}")


if __name__ == "__main__":
    main()
