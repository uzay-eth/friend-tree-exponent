#!/usr/bin/env python3
"""Exact site-only certificate for all histories at one or two draws."""
from fractions import Fraction as F

SCALE = 1 << 32
CAP = 128


def require(ok, msg):
    if not ok:
        raise AssertionError(msg)


def check(m):
    h = {(CAP, l): m*SCALE for l in range(CAP+1)}
    for c in range(CAP-1, 0, -1):
        for l in range(c+1):
            beta = F(m*l, m+c)
            child = h.get((c, l-1), 0) + SCALE
            h[c, l] = max(-(-(a*h[c+1, l+1] + beta*child)//(1+a+beta))
                          for a in (l, l+F(m*(m+c-l), m+1)))
    gap = SCALE - h[1, 1]
    require(400*gap >= SCALE, "shift")
    for (c,l), u in h.items():
        require(0 <= u <= m*SCALE, (m,c,l,u))
        if l:
            require(u >= h[c,l-1], (m,c,l,"not monotone"))
        if c == CAP:
            require(u == m*SCALE, "tail")
            continue
        # Recheck directly in cleared-denominator form.
        for r in (0, m+c-l):
            drift = ((m+1)*l + m*r) * (m+c) * (h[c+1,l+1]-u)
            if l:
                drift += (m+1)*m*l*(SCALE+h[c,l-1]-u)
            require(drift <= (m+1)*(m+c)*u, (m,c,l,"drift"))
    print(f"PASS m={m}: {len(h)} site rows, shift {gap}/2^32 >= 1/400")


if __name__ == "__main__":
    check(1)
    check(2)
