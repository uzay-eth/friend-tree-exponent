#!/usr/bin/env python3
"""Outward bounds for transition.tex. Inputs come from early.cpp via run.sh.

The only noninteger operation in this program is math.isqrt, which returns
the integer floor of a square root. Comparisons use disjoint endpoints.
"""
from math import isqrt, factorial
from pathlib import Path
import sys


def require(condition, message):
    if not condition:
        raise ValueError(message)


P = 160
U = 1 << P
E = 1 << 48
CUT = (0, 70000, 100000, 120000, 140000, 155000, 170000, 182000, 190000,
       197000, 202000, 206000, 209000, 211000, 213000, 214500, 215500,
       216200, 216700, 217000, 217234)


class I:
    """Closed interval [lo,hi]/2^160. The constructor takes raw integers."""
    __slots__ = ("lo", "hi")

    def __init__(self, lo, hi=None):
        self.lo = lo
        self.hi = lo if hi is None else hi
        require(lo <= self.hi, "empty interval")

    def __add__(self, other):
        other = box(other)
        return I(self.lo + other.lo, self.hi + other.hi)

    __radd__ = __add__

    def __neg__(self):
        return I(-self.hi, -self.lo)

    def __sub__(self, other):
        return self + (-other)

    def __rsub__(self, other):
        return other + (-self)

    def __mul__(self, other):
        if type(other) is int and other >= 0:
            return I(self.lo * other, self.hi * other)
        other = box(other)
        a, b = self.lo, self.hi
        c, d = other.lo, other.hi
        if min(a, c) >= 0:
            return I(a*c >> P, -(-b*d >> P))
        prods = (a*c, a*d, b*c, b*d)
        return I(min(prods) >> P, -(-max(prods) >> P))

    __rmul__ = __mul__

    def __truediv__(self, other):
        if type(other) is int and other > 0:
            return I(self.lo // other, -(-self.hi // other))
        other = box(other)
        require(other.lo > 0, "nonpositive denominator")
        return self * I(U*U // other.hi, -(-U*U // other.lo))

    def __rtruediv__(self, other):
        return box(other) / self

    def __pow__(self, n):
        require(type(n) is int and n >= 0, "power")
        if n == 0:
            return box(1)
        if n == 1:
            return self
        y = self**(n//2)
        z = y*y
        return z if n % 2 == 0 else z*self

    def __lt__(self, other):
        return self.hi < box(other).lo

    def __gt__(self, other):
        return self.lo > box(other).hi

    def __repr__(self):
        def fmt(n):
            a, b = divmod(abs(n), 10**10)
            return f"{'-' if n < 0 else ''}{a}.{b:010d}"
        return f"[{fmt(self.lo*10**10//U)}, {fmt(-(-self.hi*10**10//U))}]"


def box(x):
    if isinstance(x, I):
        return x
    require(type(x) is int, "integer required")
    return I(x*U)


def rat(n, d):
    return box(n) / d


def span(l, r):
    return I(box(l).lo, box(r).hi)


def positive(x):
    return I(max(0, x.lo), max(0, x.hi))


def sqrt(x):
    x = box(x)
    require(x.lo >= 0, "sqrt domain")
    return I(isqrt(x.lo*U), isqrt(x.hi*U)+1)


# atanh(y) through y^119. For 0<=y<=1/3 the tail is <2/3^121.
require(2*U < 3**121, "log tail")


def log_unit(x):
    require(U <= x <= 2*U, "normalized log domain")
    y = rat(x-U, x+U)
    z = y*y
    r = box(0)
    for n in range(119, 0, -2):
        r = z*r + rat(1, n)
    return 2*(r*y + I(0, 1))


LOG2 = log_unit(2*U)


def log_point(x):
    require(x > 0, "log domain")
    n = x.bit_length()-1-P
    if n <= 0:
        return n*LOG2 + log_unit(x << (-n))
    return n*LOG2 + span(log_unit(x >> n), log_unit(-(-x >> n)))


def log(x):
    x = box(x)
    a = log_point(x.lo)
    return a if x.lo == x.hi else span(a, log_point(x.hi))


# Taylor through order 34 on [0,1/4]. The remainder is <= 2/(4^35*35!).
require(2*U < 4**35 * factorial(35), "exp tail")


def exp_point(x):
    if x < 0:
        return 1 / exp_point(-x)
    n = max(0, x.bit_length()+2-P)
    a, b = x >> n, -(-x >> n)
    require(b <= U//4, "normalized exp domain")
    l = h = U
    for i in range(34, 0, -1):
        l = U + ((l*a >> P)//i)
        h = U - ((-h*b >> P)//i)
    h += 1
    for _ in range(n):
        l = l*l >> P
        h = -(-h*h >> P)
    return I(l, h)


def exp(x):
    x = box(x)
    a = exp_point(x.lo)
    return a if x.lo == x.hi else span(a, exp_point(x.hi))


def power(x, y):
    return box(0) if box(x).hi == 0 else exp(y*log(x))


def atan_unit(n):
    s = sum(rat((-1)**j, (2*j+1)*n**(2*j+1)) for j in range(40))
    return span(s, s+rat(1, 81*n**81))


PI = 16*atan_unit(5) - 4*atan_unit(239)
A = span(rat(43029665312420, 10**14), rat(43029665312421, 10**14))
D, C, H = 1+A, 1-2*A, rat(5, 4)
Q = span(rat(2172336282112, 10**13), rat(2172336282113, 10**13))


def trig(x, offset):
    require(0 < x < 2, "trigonometric domain")
    s = sum((-1)**j * x**(2*j+offset) / factorial(2*j+offset) for j in range(24))
    return span(s, s+x**(48+offset)/factorial(48+offset))


def critical():
    def test(a):
        x = PI*a
        return trig(x, 1) - PI*(1+a)*trig(x, 0)
    require(test(I(A.lo)) < 0 < test(I(A.hi)), "minimizer")
    q = trig(PI*A, 1)/(PI*D)
    require(Q.lo <= q.lo <= q.hi <= Q.hi, "rate")
    require(Q < rat(CUT[-1], 10**6), "rate cover")
    require(rat(3, 5) * Q < A/(1+H), "small ages")
    print("PASS critical intervals", A, Q, 1/(1+Q))


LATE = ((120, 150, 31), (150, 180, 38), (180, 220, 42), (220, 300, 46))


def constants():
    """Small intervals for parameters quoted in the overview."""
    pc = 1/(1+Q)
    # For a decreasing function the integral bounds the tail up to its
    # first term.  Here the integral from N to infinity is 1/(2+A+N).
    n = 40_000
    psi = sum(1/(2+A+j)**2 for j in range(n)) + 1/(2+A+n)
    psi = span(psi, psi+1/(2+A+n)**2)
    kappa = 1 - 2*psi/PI**2
    rate = PI**2 * kappa * sqrt(pc*(1-pc)/2)
    require(rat(89718246, 10**8) < kappa < rat(89718247, 10**8), "critical power")
    require(rat(239748064, 10**8) < rate < rat(239748065, 10**8), "critical rate")
    print("PASS critical correction", kappa, "singularity", rate,
          "leader", 1/(1+2*A))
    # At p=5/6 the selected root is on the decreasing branch of B.
    a = span(rat(3065410774588, 10**13), rat(3065410774589, 10**13))
    def at_five(x):
        return PI*(1+x)-5*trig(PI*x, 1)
    require(0 < a < A and at_five(I(a.lo)) > 0 > at_five(I(a.hi)), "five sixths")
    print("PASS p=5/6 fixed", 1+a, "maximum", 1+2*a, "leader", 1/(1+2*a))


def early(folder):
    grid = [0]
    while grid[-1] < 300*E:
        grid.append(min(300*E, grid[-1]+(E+grid[-1])//640))
    t = [rat(s, E) for s in grid]
    a = [power(s, A) for s in t]
    eta = [A*u/(u+H) for u in a]
    ia = next(j for j, s in enumerate(grid) if s >= 120*E)
    scale120 = 120*(power(120, A)+H)
    scale300 = 300*(a[-1]+H)
    w = [0]*ia
    slack, ymax, amax, imax, tailmax = U, 0, 0, 0, 0
    for band, (lo, hi) in enumerate(zip(CUT, CUT[1:])):
        with (folder / f"b{band}").open("r", encoding="ascii") as f:
            require(f.readline().split() == [
                "walk-mix-v1", str(lo), str(hi), "48", "640", "22", str(len(t))
            ], f"band {band} header")
            rows = [tuple(map(int, line.split())) for line in f]
        require(len(t) == len(rows), f"band {band} grid size")
        require(rows[0] == (0, (hi*E+999999)//10**6, E, 0, 0, E, E, E),
                f"band {band} initial values")
        q = rat(hi, 10**6)
        ys = rat(rows[ia][4], E)/scale120
        ymax = max(ymax, ys.hi)
        M = rat(rows[-1][4], E)/scale300
        total = weight = box(0)
        for i, (s, k, m, yl, yh, second, inv, solitary) in enumerate(rows):
            require(s == grid[i] and E >= k >= 0 and m >= E and yh >= yl >= s and
                    0 <= min(second, inv, solitary) <= max(second, inv, solitary) <= E,
                    f"band {band} row {i}")
            if i+1 == len(t):
                break
            r = rows[i+1]
            require(k >= r[1] and r[3] >= yl and r[4] >= yh, "row order")
            if r[0] > E:
                gap = 1+eta[i] - t[i]*rat(r[2], yl)
                slack = min(slack, gap.lo)
            if i < ia:
                v = M*rat(k, E)*rat(min(120*E, r[0]), E)/Q
                w[i] = max(w[i], v.hi)
            sig = sqrt(positive(rat(second, E) - rat(r[6], E)**2))
            ds = (t[i+1]-t[i])*I(min(sig.hi, U//2))
            total += ds
            weight += ds*sqrt(t[i+1])
        amax = max(amax, (q*total).hi)
        imax = max(imax, (q*q*weight).hi)
        tailmax = max(tailmax, (q*sqrt(300**2 * rat(solitary, E)+rat(1, 10**20))).hi)
    require(I(slack) > 0 and I(ymax) < rat(39, 100), "early barrier")
    require(I(amax) < rat(58, 100) and I(imax) < rat(45, 100) and
            I(tailmax) < rat(8, 100), "early concentration")
    print("PASS 20 bands,", len(t), "knots, barrier gap >=", I(slack), "scale <=", I(ymax))
    print("PASS sigma bounds <=", I(amax), I(imax), I(tailmax))
    # Smallest decreasing majorant of the grid bounds, rounded upwards.
    end = power(120, A)
    level = ((1-H*rat(LATE[0][2], 100)/end)/end).hi
    integral = box(0)
    maxb = 0
    for i in reversed(range(ia)):
        level = max(level, w[i])
        high = rat(min(120*E, grid[i+1]), E)
        integral += I(level)*(high-t[i])
        b = power(high, A)/H*positive(1-a[i]*I(level))
        maxb = max(maxb, b.hi)
    require(I(maxb) < rat(65, 100), "upper b")
    require(integral < rat(207, 10), "early integral")
    print("PASS decreasing envelope, integral", integral, "b <=", I(maxb))
    return integral


def gain():
    # This proof uses only the rounded upper integral 20.70.
    J = (power(120, 1-A)/(1-A)-rat(207, 10))/H
    for l, r, b in LATE:
        J += rat(b, 100)*(power(r, C)-power(l, C))/C
    start = C*J/power(300, C)
    require(start > rat(357, 1000), "insufficient initial gain")
    # The positive series for 1-(1-z)^a, with remaining mass bounded at z=1.
    coef = A
    mass = beta = box(0)
    for n in range(1, 2001):
        mass += coef
        beta += coef/(C+n)
        coef = coef*(n-A)/(n+1)
    beta += (1-mass)/(C+2001)
    require(beta < rat(49, 100), "integral loss")
    require(1-power(rat(3, 5), A) < rat(51, 100)*rat(2, 5), "chord")
    base, step, least, count = box(300), rat(101, 100), U, 0
    while True:
        end = base*step
        final = base > 10**6
        x = rat(46, 100) - rat(103, 1000)*power(300/base, C)
        v = box(0) if final else H/power(end, A)
        loss = rat(46*49, 10000) + rat(19*51, 10000)*power(120/base, 1+C)/(1+C)
        margin = (D+v)*x/C-D*loss-A/(Q*(1+v))-1/(1-A)
        require(margin > 0, f"gain at {base} with margin {margin}")
        least = min(least, margin.lo)
        count += 1
        if final:
            break
        base = end
    print("PASS gain at 300 >=", start, "global margin >=", I(least), count, "cells")


def late_cell(t, u, b100, trap):
    # All intermediate inequalities are uniform on [t,u]. L is fixed.
    B = rat(39, 100)*(power(u, A)+H)
    sigma = rat(58, 100) + rat(8, 100)*positive(log(u/300))
    mom = rat(45, 100) + 2*Q*rat(8, 100)*positive(sqrt(u)-sqrt(300))
    f = ((1+sigma**2)*D**2/(2*D-1)*B-1/B)/t
    G = mom*D*log(1+u*B)/t
    L = 4*log(t)
    # Bound exp(d*y/t) by its chord on [0,L].
    h = f + 2*G*(exp(D*L/t)-1)/L
    b = 1-G
    r = b-h*L/2
    require(0 < L < t and h > 0 and r > 0, "Taylor domain")
    # Combine factors before rounding a very small exponential.
    cap = exp(log(u)+log(B)-L*r)
    if trap:
        n = 256
        delta = L/n
        total = (1+exp(-L*r))/2
        for i in range(1, n):
            y = i*delta
            total += exp(y*(h*y/2-b))
        cap += total*delta
    else:
        cap += 1/b + h/b**3 + 3*h**2/b**5 + 15*h**3/b**7 + 105*h**4/r**9
    # (1+z)(1-b_i z) is increasing for 0 <= z <= H/120^a.
    z = H/power(u, A)
    target = (1+z)*(1-rat(b100, 100)*z)
    margin = (target-cap)/z
    require(margin > 0, f"cap at {t} through {u}, margin {margin}")
    return margin.lo


def late():
    require(H/power(120, A) < rat(1, 5), "monotonicity")
    total, least = 0, U
    for left, right, b100 in LATE + ((300, 10**27, 46),):
        trap = left < 300
        step = rat(1003 if trap else 1020, 1000)
        here = box(left)
        while here.lo < right*U:
            nxt = here*step
            if nxt.hi >= right*U:
                nxt = box(right)
            least = min(least, late_cell(here, nxt, b100, trap))
            here = nxt
            total += 1
    require(log(10**27) > 60, "large age overlap")
    # For u=log t >= 60, use the elementary estimates in the paper.
    tail = (rat(16, 100)*60*exp(-60*(rat(1, 2)-A)) +
            rat(4, 100)*60**2*exp(-60*C) + exp(-60*(2-A)))
    require(tail < rat(1, 2), "large age bound")
    print("PASS late cap,", total, "cells, scaled margin >=", I(least),
          "large-age estimate <=", tail)


if __name__ == "__main__":
    require(len(sys.argv) == 2, "usage: verify.py FOLDER")
    critical()
    constants()
    early(Path(sys.argv[1]))
    gain()
    late()
    print("PASS all deterministic comparisons")
