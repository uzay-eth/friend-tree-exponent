#!/usr/bin/env python3
"""Independent regression probes. The mathematical certificate is early.cpp + verify.py."""
from bisect import bisect_right
from decimal import Decimal, localcontext
from fractions import Fraction
import hashlib
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parent))
import verify as v  # noqa: E402

SCALE = 1 << 48
FINGERPRINT = "70df3e2229008ac8ecf5bc6a4101397c11ddf6e1fec3e9ba6096c8a9d09a140d"


def check(ok, msg):
    if not ok:
        raise SystemExit("FAIL " + msg)


def fingerprint(folder):
    digest = hashlib.sha256()
    for i in range(20):
        digest.update((folder / f"b{i}").read_bytes())
    check(digest.hexdigest() == FINGERPRINT, "unexpected table bytes")
    print("PASS table regression", digest.hexdigest())


def elementary():
    with localcontext() as ctx:
        ctx.prec = 100
        count = 0
        for i in range(-68, 104):
            for k in (1, 3, 7, 41, 997):
                a = v.rat(k * 2**max(0, i), 2**max(0, -i))
                x = Decimal(k)*Decimal(2)**i
                for fun, val in ((v.log, x.ln()), (v.sqrt, x.sqrt())):
                    out = fun(a)
                    check(out.lo <= val * v.U <= out.hi, f"{fun.__name__}({x})")
                    count += 1
                b = v.rat(i*k, 317)
                y = Decimal(i*k)/317
                out = v.exp(b)
                check(out.lo <= y.exp() * v.U <= out.hi, f"exp({y})")
                count += 1
    print("PASS independent decimal probes", count)


def read(folder, band):
    with (folder / f"b{band}").open(encoding="ascii") as f:
        f.readline()
        return [list(map(int, line.split())) for line in f]


def poisson(folder):
    # In the band starting at zero, the lower family always has size one.
    # The kernel and second moment rows must majorize exact Poisson values.
    with localcontext() as ctx:
        ctx.prec = 80
        rec = read(folder, 0)
        sample = {r[0] for r in rec[1::97]}
        for t, k, m, lo, hi, second, inv, single in rec[1:]:
            s = Decimal(t)/SCALE
            z = (-s).exp()
            first = (1-z)/s
            check(first * Decimal("0.07") * SCALE <= k, "Poisson first moment")
            check(inv <= first*SCALE, "immigration reciprocal")
            check(lo <= hi and m >= SCALE, "renewal order")
            if t not in sample and t != rec[-1][0]:
                continue
            prob = z
            m2 = z
            for j in range(1, 1200):
                prob *= s/j
                m2 += prob/((j+1)**2)
            check(min(single, second) >= m2*SCALE, "Poisson second moment")
    print("PASS direct-only band, independent Poisson moment checks")


def probe_renewal(rows, ids):
    # Re-index the integral by jumps of the profile, rather than by
    # differences of the primitive. All arithmetic here is rational.
    t, k, m, lo, hi, *_ = map(list, zip(*rows))
    cum = [0]
    for i, (u, w) in enumerate(zip(t, t[1:])):
        cum.append(cum[-1] - (-(w-u)*k[i] // SCALE))
        if hi[i+1]-hi[i] < Fraction((w-u)*m[i+1], SCALE):
            return False

    def primitive(x):
        j = bisect_right(t, x)-1
        if t[j] == x:
            return cum[j]
        return cum[j]+Fraction((cum[j+1]-cum[j])*(x-t[j]), t[j+1]-t[j])

    for i in ids:
        val = m[1]*cum[i]
        for j in range(1, i):
            val += (m[j+1]-m[j])*primitive(t[i]-t[j])
        if val > (m[i]-SCALE)*SCALE:
            return False
    return True


def renewal(folder):
    ids = (1, 2, 5, 10, 50, 103, 307, 853, 1500, 2101, 2863, 3308, 3656)
    for band in range(20):
        rec = read(folder, band)
        check(probe_renewal(rec, ids), f"exact renewal probes, band {band}")
    print("PASS rational renewal probes", 20*len(ids))
    rec[ids[-1]][2] = SCALE
    check(not probe_renewal(rec, ids), "negative control on m")
    rec = read(folder, 19)
    rec[-1][4] = rec[-2][4]
    check(not probe_renewal(rec, ids), "negative control on Y")
    print("PASS underestimated terminal m and Y rejected")


if __name__ == "__main__":
    check(len(sys.argv) == 2, "usage: check.py TABLE_FOLDER")
    root = Path(sys.argv[1])
    fingerprint(root)
    elementary()
    poisson(root)
    renewal(root)
