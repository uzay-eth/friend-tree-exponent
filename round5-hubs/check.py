#!/usr/bin/env python3
"""Exact checks of the projection, boundary inequalities and old-edge cuts."""
from fractions import Fraction as F
from itertools import product
from pathlib import Path
from random import Random
import sys

if not __debug__:
    raise SystemExit("Run without -O. Assertions are part of the checks.")

here = Path(__file__).resolve().parent
sys.path[:0] = [str(here), str(here.parent / "round5-parity")]
import half  # noqa: E402
from check import graph, literal_rows, rooted_at, rooted_trees  # noqa: E402

Q = half.Q


def cell(tree):
    l = tree.count(())
    m = tree.count(((),))
    n = sum(len(t) == 1 for t in tree)-m
    return len(tree)+1, l, m, n


def weight(tree):
    return sum(F(1, len(t)+1) for t in tree)/(len(tree)+1)


def bound(w, k):
    return (4+2*w)/3 if k == 3 else 2*(w+w*w)/3+w**3/6


def rows():
    # Use individually marked vertices and walk powers, without cost.row().
    checked = 0
    for size, shapes in rooted_trees(10).items():
        if size == 1:
            continue
        for shape in shapes:
            adj, _ = graph(shape)
            nxt = [rooted_at(adj, 0, None, x) for x in range(size)]
            changes = [cell(t) for t in nxt]
            start = cell(shape)
            dest = half.successors(*start)
            assert all(x == start or x in dest for x in changes)
            w = weight(shape)
            for a, (s, _, rates) in enumerate(literal_rows(shape, 2)):
                if not a:
                    continue
                k = 2*a+1
                lo, sl = half.cell_rates(k, start, False)
                hi, sh = half.cell_rates(k, start, True)
                assert sl <= Q*s <= sh
                for i, target in enumerate(dest):
                    actual = sum(r for r, x in zip(rates, changes) if x == target)
                    assert lo[i] <= Q*actual <= hi[i]
                b = bound(w, k)
                lb = sum(r*(bound(weight(t), k)-b) for t, r in zip(nxt, rates))
                assert (b/2-lb >= s if k == 3 else b/2-lb <= s)
                checked += 1
    return checked


def boxes():
    rng = Random(371351)
    for _ in range(2000):
        lo = [rng.randrange(7*Q) for _ in range(5)]
        hi = [v+rng.randrange(3*Q) for v in lo]
        values = [rng.randrange(4*Q) for _ in range(5)]
        s = rng.randrange(2*Q)
        full = [F(s*Q+sum(x*y for x, y in zip(rates, values)), Q//2+sum(rates))
                for rates in product(*zip(lo, hi))]
        assert half.robust(values, lo, hi, s, False) == min(full).__floor__()
        assert half.robust(values, lo, hi, s, True) == max(full).__ceil__()


def cuts():
    # Compare walks killed at the cut without conditioning on the past,
    # plus separate injections for each possible last crossing.
    rng = Random(153)
    cases = 0
    for seed in range(3, 9):
        for _ in range(8):
            edges = [(x, (x+1) % seed) for x in range(seed)]
            marked = {rng.randrange(seed), rng.randrange(seed)}
            cut = [(x, y) for x, y in edges if x in marked or y in marked]
            edges.extend((v, rng.randrange(v)) for v in range(seed, seed+12))
            real = [[] for _ in range(seed+12)]
            kept = [[] for _ in real]
            for x, y in edges:
                real[x].append(y)
                real[y].append(x)
                if (x, y) not in cut:
                    kept[x].append(y)
                    kept[y].append(x)

            def step(adj, mass):
                return [sum((mass[x]/len(real[x]) for x in row), F(0))
                        for row in adj]

            full = restart = [F(1)]*len(real)
            for t in range(1, 14):
                restart = step(kept, restart)
                for x, y in cut:
                    restart[y] += full[x]/len(real[x])
                    restart[x] += full[y]/len(real[y])
                full = step(real, full)
                assert full == restart and sum(full) == len(real)
                assert all(v <= len(row) for v, row in zip(full, real))
                cases += 1
    return cases


if __name__ == "__main__":
    print(f"PASS {rows()} exact projected generators and boundary inequalities")
    boxes()
    print("PASS 2000 endpoint optimizations versus all 32 corners on both sides")
    print(f"PASS {cuts()} full-walk and cut-walk identities on cyclic seeds")
