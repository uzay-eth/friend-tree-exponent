#!/usr/bin/env python3
"""Certified bounds for the single-branch constant in parity.tex.

Only the search for a finite set uses a reach threshold. The proof uses
outward-rounded first-jump equations on that set, with valid boundary
bounds everywhere outside it. The scale, cutoffs, and threshold influence
precision only. Requires Python 3.10+ and the standard library.
"""

from argparse import ArgumentParser
from collections import Counter, defaultdict
from fractions import Fraction
from math import lcm

# A rooted tree is a tuple of (child_tree, multiplicity) in sorted order.
LEAF = ()
INITIAL = ((LEAF, 1),)
SCALE = 1 << 72


def grow(tree, path):
    """Add one leaf at the vertex indexed by the path of child classes."""
    children = Counter(dict(tree))
    new_child = LEAF
    if path:
        child = tree[path[0]][0]
        children[child] -= 1
        new_child = grow(child, path[1:])
    children[new_child] += 1
    return tuple(sorted((t, k) for t, k in children.items() if k))


def classes(tree):
    """Preorder, with root counted once and each class in its full orbit."""
    paths, parent, count, degree = [], [], [], []

    def visit(t, path, up, mult):
        index = len(paths)
        paths.append(path)
        parent.append(up)
        count.append(mult)
        degree.append(1 + sum(c for _, c in t))
        for i, (child, copies) in enumerate(t):
            visit(child, path + (i,), index, mult * copies)

    visit(tree, (), -1, 1)
    return paths, parent, count, degree


def row(tree, k):
    """Return a common denominator and numerators for S,L,rho.

    Send one unit from every vertex and inject one at the root after
    each positive even step. An injection can exit only on odd steps.
    Consequently the sum of even exits is S, and the final mass is rho.
    L follows by summing the two parity balances, as proved in README.md.
    """
    paths, parent, mult, degree = classes(tree)
    base = lcm(*degree)
    n = len(paths)
    down = [(parent[i], i, mult[i] // mult[parent[i]]) for i in range(1, n)]
    factors = [base // d for d in degree]
    mass = mult[:]
    scale, exits = 1, 0
    for step in range(1, k + 1):
        scale *= base
        exits *= base
        flow = [x * f for x, f in zip(mass, factors)]
        mass = [0] * n
        for up, child, copies in down:
            mass[up] += flow[child]
            mass[child] = copies * flow[up]
        if step % 2 == 0:
            exits += flow[0]
            mass[0] += scale
    size = sum(mult)
    loss = sum(mass) - (size - 1) * scale + exits
    odd = [i for i, path in enumerate(paths) if len(path) % 2]
    if sum(mass[i] for i in range(n) if len(paths[i]) % 2 == 0) != (
        sum(mult[i] for i in odd) * scale - exits
    ):
        raise ArithmeticError("parity balance failed")
    if not (0 <= exits <= (k // 2) * scale and scale <= 2 * loss <= (k + 1) * scale):
        raise ArithmeticError("cost outside proved range")
    return scale, exits, loss, [(path, x) for path, x in zip(paths, mass) if x]


def select(k, budget, max_size):
    """Accumulate discounted reach weights, retaining just the current level."""
    frontier = {INITIAL: SCALE}
    for size in range(2, max_size + 1):
        nxt = defaultdict(int)
        for tree, weight in frontier.items():
            if weight * budget < SCALE:
                continue
            yield size, tree
            if size == max_size:
                continue
            den, _, _, rates = row(tree, k)
            total = den + sum(value for _, value in rates)
            for path, value in rates:
                nxt[grow(tree, path)] += weight * value // total
        if not nxt:
            break
        frontier = nxt


def boundary(tree, a):
    """Bounds on U and V scaled to integers, at an arbitrary exit tree."""
    paths, _, mult, degrees = classes(tree)
    r = sum(c for p, c in zip(paths, mult) if len(p) % 2)
    j = degrees[0]
    # U <= r by parity and V >= 1-1/j by monotone root degree.
    # S <= a(1-1/j), L <= (a+1)(1-1/j). For both upper bounds use
    # E[1/j(t)] >= exp(-t)/j, then integrate with discount exp(-t).
    return (0, min(r * SCALE, a * SCALE - a * SCALE // (2 * j)),
            SCALE - (SCALE + j - 1) // j,
            (a + 1) * SCALE - (a + 1) * SCALE // (2 * j))


def enclose(k, budget=10_000, max_size=500):
    """Enclose U,V at the initial branch by backward substitution."""
    if k < 1 or k % 2 != 1 or budget < 1 or max_size < 2:
        raise ValueError("need odd k >= 1, budget >= 1, max_size >= 2")
    explored = list(select(k, budget, max_size))
    current, following = {}, {}
    last_size = explored[-1][0]
    for size, tree in reversed(explored):
        if size != last_size:
            if size != last_size - 1:
                raise ArithmeticError("nonconsecutive levels")
            last_size, following, current = size, current, {}
        den, s, loss, rates = row(tree, k)
        sums = [s * SCALE, s * SCALE, loss * SCALE, loss * SCALE]
        total = den
        for path, value in rates:
            nxt = grow(tree, path)
            bounds = following.get(nxt)
            if bounds is None:
                bounds = boundary(nxt, k // 2)
            for j, b in enumerate(bounds):
                sums[j] += value * b
            total += value
        current[tree] = tuple((x + (total - 1 if j % 2 else 0)) // total
                              for j, x in enumerate(sums))
    values = tuple(Fraction(x, SCALE) for x in current[INITIAL])
    return len(explored), explored[-1][0], values


def interval(values):
    """An infinite upper endpoint denotes insufficient precision only."""
    ul, uh, vl, vh = values
    if not (0 <= ul <= uh and ul < 1 and 0 <= vl <= vh):
        raise ArithmeticError("invalid enclosure")
    return 1 + vl / (1 - ul), (1 + vh / (1 - uh) if uh < 1 else None)


def fmt(x, upper=False, digits=6):
    if x is None:
        return "unresolved"
    factor = 10**digits
    z = (x.numerator * factor + (x.denominator - 1 if upper else 0)) // x.denominator
    return f"{z // factor}.{z % factor:0{digits}d}"


def display(values):
    return f"[{fmt(values[0])}, {fmt(values[1], True)}]"


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("k", nargs="*", type=int, default=[1, 3, 5, 7, 9, 11, 13])
    parser.add_argument("--budget", type=int, default=10_000, help="inverse reach threshold")
    parser.add_argument("--max-size", type=int, default=500)
    args = parser.parse_args()
    for k in args.k:
        count, size, values = enclose(k, args.budget, args.max_size)
        print(f"k={k:2} states={count:6} largest={size:4} U={display(values[:2])} "
              f"V={display(values[2:])} lambda={display(interval(values))}", flush=True)


if __name__ == "__main__":
    main()
