"""Shoot from the grounded end. Aggregate sources only, keep both masks."""
from decimal import Decimal, localcontext
from math import hypot, log

R = 1/64


def drain(p, real):
    b = R/2
    cut = b+8*b/(1-4*b*b)
    if not real and p > cut:
        return b+(p-cut)/(1+1/(.5-b)**2+1/(.5+b)**2)
    # p=d-phi'(.5-d). Fixed point derivative has magnitude at most 1/8.
    d = 0.
    for _ in range(19):
        t = p-d
        d = .5*t/(2+hypot(2,t))
    return d


def check_final(n, delta, estimate):
    # Direct unshifted equations in high precision near the upper capacity.
    with localcontext() as ctx:
        ctx.prec = 45
        one, delta = Decimal(1), Decimal(delta)
        u, eta = delta/(16*n), one/(10000*n*n)
        cap = 8*n

        def exact_drop(i):
            if i >= cap-1:
                return Decimal("Infinity")
            return delta*(1-one/(cap-1))+i/(1+i)+i/((cap-1)*(cap-1-i))

        def residual(i):
            p = exact_drop(i)
            for _ in range(n-1):
                if p > 43*n:
                    return Decimal("Infinity")
                d = Decimal(0)
                for _ in range(38):
                    t = p-d
                    d = t/(4+2*(4+t*t).sqrt())
                i += d+eta*p
                p += exact_drop(i)
            v = (i+eta*p)*delta/(64*n)
            return v*(16/(3*(3+4*v))+16/(1-4*v)+u*u)+u*p-8*delta/3

        lo, hi = Decimal(estimate)-Decimal("1e-6"), Decimal(estimate)+Decimal("1e-6")
        assert residual(lo) < 0 < residual(hi)
        assert int(lo) == int(hi)


def run(h, delta=2**-12):
    n = h+1
    cap = 8*n
    u = delta/(16*n)
    eta = 1/(10000*n*n)
    count = 1024*n*n/delta**2
    bias = delta*(1-1/(cap-1))
    # F(-beta)=0. Newton for the small current offset.
    beta = 0.
    for _ in range(5):
        beta += (bias-beta/(1-beta)-beta/((cap-1)*(cap-1+beta)))/(
            1/(1-beta)**2+1/(cap-1+beta)**2)
    assert 0 < beta < 2*delta
    assert abs(bias-beta/(1-beta)-beta/((cap-1)*(cap-1+beta))) < 1e-18

    def drop(j, real):
        # Difference from F(-beta), stable for very small shifted currents j.
        z = j if real else min(j, beta+R)
        a = 1-beta+z
        b = cap-a
        if b <= 0:
            return float("inf")
        return z*(1/(a*(1-beta))+1/(b*(cap-1+beta)))+(j-z)*(1/a**2+1/b**2)

    links, loads = set(), set()
    largest = rounds = 0
    while True:
        def shoot(last, record=False):
            # last is J_h, the shifted current on the final link.
            j = last
            p = drop(j, h in links)
            di, ii = {}, {h: last-beta}
            for depth in range(h, 0, -1):
                if p >= 43*n:
                    return float("inf")
                d = drain(p, depth in loads)
                j += d+eta*p
                p += drop(j, depth-1 in links)
                if record:
                    di[depth] = d
                    ii[depth-1] = j-beta
            v = (j-beta+eta*p)/(count*u)
            if p >= 43*n or v >= .25:
                return float("inf")
            err = v*(1/(.75*(.75+v))+1/(.25*(.25-v))+u*u)+u*p-8*delta/3
            if record:
                tol = 1e-8 if len(links) == n and len(loads) == h else 1e-10
                assert abs(err) < tol*delta and abs(v) <= delta/3
                return di, ii
            return err

        lo, hi = 0., 64.*n
        assert shoot(lo) < 0 < shoot(hi)
        for _ in range(h+120):
            mid = (lo+hi)/2
            if mid == lo or mid == hi:
                break
            if shoot(mid) <= 0:
                lo = mid
            else:
                hi = mid
        di, ii = shoot(lo, True)
        nl = {i for i in ii if i not in links and abs(ii[i]) >= .75*R}
        nd = {i for i in di if i not in loads and abs(di[i]) >= .75*R/2}
        if not nl and not nd:
            assert len(links) == n and len(loads) == h
            assert min(ii.values()) > n/2 and min(di.values()) > R/2
            check_final(n, delta, ii[h])
            print(h, rounds, largest, int(ii[h]))
            return
        depth = max([0, *loads, *(i+1 for i in links)])
        loads.update(nd)
        links.update(nl)
        step = max([0, *loads, *(i+1 for i in links)])-depth
        largest = max(step, largest)
        assert largest <= 1+log(43*n/(.9*5*R/8), 1.09)
        rounds += 1


if __name__ == "__main__":
    print("h batches max_advance floor_final_current")
    for size in (8, 32, 64, 128, 256, 512):
        run(size)
