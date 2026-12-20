#!/usr/bin/env python3
"""Which side of 1/2? Integer enclosures for the hub neighbourhood exponent."""
from fractions import Fraction
from functools import lru_cache
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "round5-parity"))
from cost import INITIAL, LEAF, grow, row, select  # noqa: E402

if not __debug__:
    raise SystemExit("Assertions must be enabled")

Q = 1 << 48
LIMIT = 32


def div(x, d, upper):
    assert x >= 0 and d > 0
    return (x + (d-1 if upper else 0)) // d


def immediate(v, upper):
    """Analytic continuation bounds, v/Q encloses (Kf)(root) on the chosen side."""
    if upper:
        return div(4*Q+2*v, 3, True)
    return (4*v*(Q+v)*Q+v**3) // (6*Q*Q)


def cell_rates(k, cell, upper):
    """Outward rates in units 1/Q for the five visible changes, and reward."""
    d, l, m, n = cell
    h = d-1-l-m-n
    assert d >= 2 and min(l, m, n, h) >= 0
    b = Q if upper else 0
    u = [div(Q, d, upper), div(3*(2*l+m+n)*Q+2*b*h, 6*d, upper)]
    g = [Q//2, div(u[0]+Q, 2, upper)]
    for t in range(2, k+1):
        g.append(div(u[t-1]+g[t-2], 2, upper))
        a = (Q if t % 2 == 0 else 0)+l*u[t-2]+m*g[t-1]+b*h
        u.append(div(2*a+n*(u[t-2]+b), 2*d, upper))
    return (d*u[k], l*u[k-1], m*(u[k-1]+g[k-2]),
            m*g[k-1], n*(u[k-1]+b)), sum(u[1:k:2])


def successors(d, l, m, n):
    return ((d+1, l+1, m, n), (d, l-1, m+1, n), (d, l, m-1, n),
            (d, l, m-1, n+1), (d, l, m, n-1))


def robust(values, low, high, score, upper):
    """Extremize a linear fraction by expanding favourable rates in order."""
    assert all(0 <= x <= y for x, y in zip(low, high))
    a = score*Q + sum(r*v for r, v in zip(low, values))
    b = Q//2 + sum(low)
    for i in sorted(range(5), key=values.__getitem__, reverse=upper):
        change = values[i]*b-a
        if (change > 0 if upper else change < 0):
            a += (high[i]-low[i])*values[i]
            b += high[i]-low[i]
    return div(a, b, upper)


def table(k):
    assert k in (3, 5)
    upper = k == 3
    opt = min if upper else max
    out = {}
    for d in range(LIMIT+1, 1, -1):
        for l in range(d):
            for m in range(d-l):
                for n in range(d-l-m):
                    cell = d, l, m, n
                    hidden = d-1-l-m-n
                    v = div((3*(2*l+m+n)+(2*hidden if upper else 0))*Q, 6*d, upper)
                    result = immediate(v, upper)
                    if d <= LIMIT:
                        low, s = cell_rates(k, cell, False)
                        high, t = cell_rates(k, cell, True)
                        values = []
                        for nxt, rate in zip(successors(*cell), high):
                            values.append(out[nxt] if rate else 0)
                        result = opt(result, robust(values, low, high, t if upper else s, upper))
                    out[cell] = result
    return out


@lru_cache(maxsize=50000)
def degree(tree):
    return 1+sum(v for _, v in tree)


def certificate(k, budget, max_size=300):
    assert k in (3, 5, 7, 9, 11)
    upper = k == 3
    opt = min if upper else max
    cells = table(k) if k in (3, 5) else {}

    @lru_cache(maxsize=50000)
    def boundary(t):
        d = degree(t)
        v = div(sum(div(j*Q, degree(branch), upper) for branch, j in t), d, upper)
        bound = immediate(v, upper)
        if cells and d <= LIMIT+1:
            l = m = n = 0
            for child, copies in t:
                if child == LEAF:
                    l += copies
                elif child == INITIAL:
                    m += copies
                elif degree(child) == 2:
                    n += copies
            bound = opt(bound, cells[d, l, m, n])
        return bound

    # Selection only saves work. Every exit uses a valid bound for the
    # entire unvisited future, independently of how the set was chosen.
    keep = list(select(k, budget, max_size))
    now, after = {}, {}
    size = keep[-1][0]
    for level, tree in reversed(keep):
        if size != level:
            assert level == size-1
            after, now, size = now, {}, level
        den, s, _, rates = row(tree, k)
        a, b = 2*s*Q, den
        for path, rate in rates:
            nxt = grow(tree, path)
            value = after.get(nxt)
            if value is None:
                value = boundary(nxt)
            a += 2*rate*value
            b += 2*rate
        now[tree] = div(a, b, upper)
    x = now[INITIAL]
    boundary.cache_clear()
    return len(keep), x


def early_stars():
    # For a>=6 every summand is bounded below by the same summand at a=6.
    acc, reach = Fraction(0), Fraction(1)
    for j in range(1, 6):
        b = (1-Fraction(1, 2*j))**6
        den = j + Fraction(1, 2) + b/2
        acc += reach*(1-b)/den
        reach *= (j-b/2)/den
    return acc


if __name__ == "__main__":
    for k, budget in [(3, 30000), (5, 1200000), (7, 30000), (9, 30000), (11, 30000)]:
        count, value = certificate(k, budget)
        assert (value < Q if k == 3 else value > Q)
        op = "<=" if k == 3 else ">="
        print(f"PASS k={k} {count} exact rows, U(1/2) {op} {value}/{Q}", flush=True)
    assert early_stars() > Fraction(101, 100)
    print("PASS all odd k >= 13, U(1/2) > 101/100 from the first five stars")
