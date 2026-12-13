"""M125. Exact binary escalation with history-dependent repair and restart laws."""
from fractions import Fraction as F
from functools import lru_cache
from itertools import product


def exercise(d, K, horizon, b, z):
    R = 1+2*z
    fees = [F(0)]
    for i in range(d):
        fees.append(R*fees[-1]+1)
    J = 6*(3+R**d+2*b*fees[d])
    if b == 3*z:
        assert J <= 24*R**d
    # Hidden high states are large enough to satisfy the far-step inequality.
    H = J
    eps = H*F(1, 2**K)
    stats = [0, 0, 0]

    @lru_cache(None)
    def bank(s):
        value, prob = F(), F(1)
        for n, h in s:  # shallowest first
            prob *= F(1, 2**(K-n))
            value = R*value + prob*h
        return value

    def reset(s, salt):
        # A reset may depend on all previous outcomes, including its own ancestors.
        while len(s) < d:
            high = (salt+len(s)+sum(bool(h) for _, h in s)) % 3 != 0
            s += ((0, H if high else F(0)),)
        return s

    @lru_cache(None)
    def adversary(t, s):
        # Keep both the actual escape probability and the accumulated charges.
        if not t:
            return F(0), F(0)
        choices = [(F(0), F(0))]
        for i in range(d):
            row = reset(s[:i], t+i)
            assert bank(row) <= bank(s)+fees[d-i]*eps
            p, cost = adversary(t-1, row)
            choices.append((p, cost+fees[d-i]*eps))
        for W in (F(1), F(3, 2)):
            m = sum(h for _, h in s)
            # Largest score permitted by the trace with full drift W.
            if J*W/2 > 7*W+3*m:
                continue
            debit = R**d+2*b*W*fees[d]-m
            assert debit <= 0
            branch = F(1)
            prob = after = F(0)
            cost = fees[d]*eps
            for i in reversed(range(d)):
                n, h = s[i]
                p = F(1, 2**(K-n))
                if n == K:
                    stats[1] += 1
                else:
                    mu = b*W+z*sum(x for _, x in s[:i])
                    heavy = min(F(1), mu/H)
                    for q, x in ((heavy, H), (1-heavy, F(0))):
                        if not q:
                            continue
                        row = reset(s[:i]+((n+1, x),), t+n+int(bool(x)))
                        weight = branch*(1-p)*q
                        a, c = adversary(t-1, row)
                        prob += weight*a
                        cost += weight*c
                        after += weight*bank(row)
                branch *= p
            assert after+branch <= bank(s)+branch*debit+fees[d]*eps
            choices.append((prob+branch, cost))
            stats[0] += 1
        a, c = max(choices, key=lambda item: (item[0], -item[1]))
        assert a-c <= bank(s)
        stats[2] += 1
        return a, c

    worst = F(0)
    for row in product((F(0), H), repeat=d):
        initial = tuple((0, x) for x in row)
        escape, cost = adversary(horizon, initial)
        assert escape <= cost+fees[d]*eps <= (horizon+1)*fees[d]*eps
        worst = max(worst, escape)
    assert worst > 0 and stats[0] > 0
    print('depth, K, R, J, failures, forced pass, states, worst escape',
          d, K, R, J, *stats, worst)
    return stats[1]


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Assertions required')
    forced = exercise(2, 2, 6, F(3), F(1))
    forced += exercise(3, 2, 5, F(6), F(2))
    exercise(3, 4, 5, F(6), F(0))
    exercise(2, 22, 6, F(3), F(1, 2))
    assert forced
