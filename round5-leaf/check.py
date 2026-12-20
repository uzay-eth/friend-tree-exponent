#!/usr/bin/env python3
"""Exact small cases and independent floating-point diagnostics for leaf.tex.

Only the Fraction computations are exact. Quadrature, uniformization and
asymptotic probes check the analytic derivation and are not proof certificates.
"""
import math as m
from fractions import Fraction as F
from itertools import combinations

PI = m.pi
B = (PI / 2) ** 2
LAMBDA = 4 / (27 * B)


def require(cond, desc):
    if not cond:
        raise AssertionError(desc)


def close(a, b, rtol=3e-11, atol=3e-15):
    require(m.isclose(a, b, rel_tol=rtol, abs_tol=atol), (a, b))


def recurrence(n):
    cells = {(1, 0): F(1, 2)}
    for d in range(2, n + 1):
        for k in range(d - 1, -1, -1):
            inc = (k - 1) * cells.get((d - 1, k - 1), 0)
            inc += (k + 1) * cells.get((d, k + 1), 0)
            if (d, k) == (2, 1):
                inc += F(1, 2)
            cells[d, k] = F(inc, 2 * k + 1)
    return cells


def words(d, k):
    # Enumerate all possible histories in order, without the recurrence.
    length = 2 * d - 3 - k
    total = F(0)
    for up in combinations(range(length), d - 2):
        height, prob = 1, F(1, 2)
        for step in range(length):
            if height == 0:
                break
            prob *= F(height, 2 * height + 1)
            height += 1 if step in up else -1
        else:
            require(height == k, (d, k, up))
            total += prob / (2 * k + 1)
    return total


def exact_checks():
    cells = recurrence(90)
    count = 0
    for d in range(2, 12):
        for k in range(d):
            require(cells[d, k] == words(d, k), (d, k))
            count += 1
    print(f"PASS {count} joint probabilities by exact path enumeration")
    table = [F(s) for s in ("1/2", "1/3", "7/90", "157/4725", "8759/496125",
                             "6059588/573024375", "19626289636/2867986996875")]
    for d, want in enumerate(table, 1):
        require(sum(cells[d, k] for k in range(d)) == want, d)
    print("PASS exact marginal table d=1..7")
    return cells


def log_integrand(u, d, y, tail):
    # The variable u=log(w) isolates the small-frequency saddle.
    w = m.exp(u)
    theta = m.atan2(y * w, 1 - y)
    lz = m.log1p(w * w)
    cost = (m.atan(w) + theta - PI) / w - m.log(-m.expm1(-PI / w))
    return cost - d * lz + (lz if tail else 2 * u)


def integral(d, y, tail=False, scaled=False):
    # Integrate the positive kernel in log-frequency on a fine uniform grid.
    # For the large-d test, return a ratio to the predicted equivalent.
    shift, coef = 0, 1
    lo, hi, steps = -10, 45, 2048
    if scaled:
        lam = LAMBDA if y == 1 else LAMBDA / 4
        s = (d / lam) ** (1 / 3)
        shift = s
        coef = m.exp(1 + (y / (1 - y) if y < 1 else 0)) * m.sqrt(PI / s)
        if not tail:
            coef /= 3 * lam * s**2
        center = m.log(s / (3 * d)) / 2
        lo, hi, steps = center - 3, center + 3, 8192
    du = (hi - lo) / steps
    return m.fsum(m.exp(shift + log_integrand(lo + (i + .5) * du, d, y, tail))
                  for i in range(steps)) * du / coef


def integral_checks(cells):
    count = 0
    for d in (2, 3, 4, 5, 6, 9, 15, 30, 60, 90):
        for y in (F(0), F(1, 7), F(2, 3), F(9, 10), F(1)):
            want = sum(cells[d, k] * y**k for k in range(d))
            close(integral(d, float(y)), float(want), atol=1e-21)
            count += 1
    for d in (2, 3, 5, 20, 60, 90):
        want = 1 - sum(p for (j, k), p in cells.items() if j < d)
        close(integral(d, 1, tail=True), float(want), atol=1e-20)
        count += 1
    print(f"PASS {count} coefficient and tail integrals vs rational recurrence")


def spectrum(t, y, count):
    eta = (1 - y) / y if y else m.inf
    for j in range(count):
        a = PI * (j + .5)
        lo, hi = 0.0, (j + 1) * PI / t
        for _ in range(60):
            w = (lo + hi) / 2
            if t * w + m.atan(w) - m.atan(eta / w) > a:
                hi = w
            else:
                lo = w
        w = (lo + hi) / 2
        z = 1 + w * w
        der = eta / (w * w + eta * eta) if y else 0
        yield m.log1p(w * w), 2 / (z * (t + 1 / z + der))


def uniformize(t, max_b):
    # Kill at split max_b+1. The remaining states have K<=max_b+1.
    # Poisson uniformization is independent of the Riccati equation.
    rate = 2 * (max_b + 1)
    p, result = {(0, 1): 1.0}, {}
    wt = m.exp(-rate * t)
    for i in range(320):
        nxt = {}
        for (b, k), v in p.items():
            result[b, k] = result.get((b, k), 0) + wt * v
            nxt[b, k] = nxt.get((b, k), 0) + v * (1 - 2 * k / rate)
            if k:
                nxt[b, k - 1] = nxt.get((b, k - 1), 0) + v * k / rate
                if b < max_b:
                    nxt[b + 1, k + 1] = nxt.get((b + 1, k + 1), 0) + v * k / rate
        p, wt = nxt, wt * rate * t / (i + 1)
    return result


def spectral_checks():
    count = 0
    for t in (.2, 1, 2.5, 6):
        probs = uniformize(t, 8)
        for y in (0, .1, .5, .99, 1):
            modes = list(spectrum(t, y, 512))
            for b in (2, 3, 4, 6, 8):
                want = m.fsum(probs.get((b, k), 0) * y**k for k in range(b + 2))
                got = m.fsum(wt * (-m.expm1(-lz)) * m.exp(-b * lz)
                             for lz, wt in modes)
                close(got, want, atol=2e-14)
                count += 1
    print(f"PASS {count} spectral masses vs independent continuous-time chain")


def asymptotic_checks():
    ratios = [integral(10**10, y, tail, True)
              for y in (0, .5, 1) for tail in (False, True)]
    require(max(abs(z - 1) for z in ratios) < .01, ratios)
    print("PASS large-degree mass and tail ratios at 10^10",
          " ".join(f"{x:.6f}" for x in ratios))
    errors = []
    for threshold in (10**12, 10**16):
        r = (2 * B * threshold) ** (1 / 3)
        for u in (-2, 0, 2):
            t = r - 1 + u * m.sqrt(r / 3)
            base, w_base = next(spectrum(t, 1, 1))
            for h in (.25, 1, 2):
                mark, w_mark = next(spectrum(t, m.exp(-B * h / r**1.5), 1))
                got = h * m.sqrt(r) + m.log(w_mark / w_base) - threshold * (mark - base)
                errors.append(abs(got - (h * u / m.sqrt(3) + h * h / 2)))
    require(max(errors[:9]) < .2 and max(errors[9:]) < .05, errors)
    print("PASS conditional Gaussian transform probes, worst log errors",
          f"{max(errors[:9]):.6g}", f"{max(errors[9:]):.6g}")


if __name__ == "__main__":
    integral_checks(exact_checks())
    spectral_checks()
    asymptotic_checks()
