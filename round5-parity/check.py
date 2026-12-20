#!/usr/bin/env python3
"""Finite, exact checks for parity.tex, independent of cost.py's walk engine."""
from collections import Counter, defaultdict
from fractions import Fraction as Q
from functools import lru_cache
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parent))
import cost  # noqa: E402

if not __debug__:
    raise SystemExit("Run without -O. This checker uses assertions.")


def rooted_trees(limit):
    """Every unordered rooted tree as a recursively sorted tuple of children."""
    levels = {1: [()]}
    for n in range(2, limit + 1):
        choices = [(size, t) for size, trees in levels.items() for t in trees]

        def extend(left, start, children):
            if left == 0:
                yield tuple(sorted(children))
                return
            for pos in range(start, len(choices)):
                size, child = choices[pos]
                if size > left:
                    break
                yield from extend(left - size, pos, children + [child])

        trees = list(extend(n - 1, 0, []))
        assert len(trees) == len(set(trees))
        levels[n] = trees
    return levels


@lru_cache(maxsize=2048)
def encode(tree):
    return tuple(sorted(Counter(map(encode, tree)).items()))


def graph(tree):
    adj, depth = [], []

    def visit(t, parent):
        x = len(adj)
        adj.append([])
        depth.append(0 if parent is None else depth[parent] + 1)
        if parent is not None:
            adj[x].append(parent)
            adj[parent].append(x)
        for c in t:
            visit(c, x)

    visit(tree, None)
    return adj, depth


def rooted_at(adj, x, parent, extra=-1):
    children = [rooted_at(adj, z, x, extra) for z in adj[x] if z != parent]
    if extra == x:
        children.append(())
    return tuple(sorted(children))


def step(adj, degree, vec):
    """Backward expectation. A root stub is included only in the divisor."""
    return [sum((vec[y] for y in nb), Q(0)) / d for nb, d in zip(adj, degree)]


def transpose_step(adj, degree, mass):
    result = [Q(0)] * len(adj)
    for i, nb in enumerate(adj):
        for j in nb:
            result[j] += mass[i] / degree[i]
    return result


def literal_rows(tree, max_a):
    """Killed walks, without orbit compression or injections into a combined mass."""
    adj, depth = graph(tree)
    degree = list(map(len, adj))
    degree[0] += 1
    n = len(adj)
    f = [Q(1, d) for d in degree]
    defect = [1 - x for x in f]
    root = [Q(1)] + [Q(0)] * (n - 1)
    influx = [Q(0)] * n
    exits, loss = Q(0), defect[0]
    odd = [i for i, h in enumerate(depth) if h % 2]
    even = [i for i, h in enumerate(depth) if h % 2 == 0]
    for a in range(max_a + 1):
        f = step(adj, degree, f)
        defect = step(adj, degree, defect)
        root = transpose_step(adj, degree, root)
        rates = [d * x + incoming for d, x, incoming in zip(degree, f, influx)]
        # The two parity balances and the net-crossing expression for L-S.
        assert sum(rates[i] for i in even) == len(odd) - exits
        assert sum(rates[i] for i in odd) == len(even) - 1 + loss
        assert all(0 <= degree[i] - rates[i] <= len(odd) for i in odd)
        assert exits <= loss <= len(odd)
        assert loss - exits == sum(root[i] * ((depth[i] + 1) // 2) for i in odd)
        yield exits, loss, rates
        exits += f[0]
        influx = [x + y for x, y in zip(influx, root)]
        f = step(adj, degree, f)
        defect = step(adj, degree, defect)
        root = transpose_step(adj, degree, root)
        loss += defect[0]


def branch_checks(levels):
    cases = 0
    for size, trees in levels.items():
        if size == 1:
            continue
        for tree in trees:
            adj, _ = graph(tree)
            children = [encode(rooted_at(adj, 0, None, x)) for x in range(size)]
            encoded = encode(tree)
            for a, (exits, loss, rates) in enumerate(literal_rows(tree, 6)):
                den, s, ell, fast = cost.row(encoded, 2 * a + 1)
                assert Q(s, den) == exits and Q(ell, den) == loss
                by_vertex, by_class = defaultdict(Q), defaultdict(Q)
                for nxt, rate in zip(children, rates):
                    if rate:
                        by_vertex[nxt] += rate
                for path, val in fast:
                    by_class[cost.grow(encoded, path)] += Q(val, den)
                assert by_vertex == by_class
                cases += 1
    print(f"PASS {cases} killed branch rows at odd lengths 1..13, all successors and both balances")


def weight(t, m):
    """Literal piecewise-linear score; exact even for tiny corrections."""
    r = 1 + (8 << m)
    return min(t, Q(1)) + sum(
        max(0, min(t - j, Q(1))) * (1 - Q(1, r ** (m + 1 - j)))
        for j in range(1, m + 1)
    )


def constants(m):
    gap = Q(1, (1 << m) * (1 + (8 << m))**m)
    return gap / (8 * (2 * m + 2)), 1 - gap / (2 * (m + 1))


def score_checks():
    cases = 0
    for m in list(range(1, 14)) + [20, 32, 64]:
        alpha, beta = constants(m)
        sigma = Q(1, 2**m)
        assert weight(0, m) == 0 and weight(1, m) == 1
        for j in range(1, m + 1):
            for fraction in [0, alpha, Q(1, 3), 1 - alpha]:
                t = j + fraction
                w = weight(t, m)
                increment = weight(t + 1, m) - w
                assert 0 <= increment <= 1
                assert t - w <= sigma * (1 - increment) / 8
                assert t - sigma * (1 - increment) + alpha * (2*m + 2) <= beta * w
                cases += 1
        assert m <= beta * weight(m + 1, m)
        assert weight(m + 1, m) == weight(10**6, m)
    print(f"PASS {cases} rational score probes through m=64, including both sides of slope changes")


def full_graph_checks(levels):
    cases = 0
    for n, trees in levels.items():
        if n < 2:
            continue
        for tree in trees:
            adj, depth = graph(tree)
            d = list(map(len, adj))
            leaves = [i for i, degree in enumerate(d) if degree == 1]
            l = sum(d[y] == 1 for y in adj[0])
            c = d[0] - l
            branches = []
            for y in adj[0]:
                members = [y]
                for i in members:
                    members.extend(z for z in adj[i] if depth[z] > depth[i])
                r = sum(depth[i] % 2 == 0 for i in members)
                branches.append((members, r, len(members)-1-r))
            mass = [Q(1)]*n
            f = [Q(1, j) for j in d]
            for k in range(14):
                assert mass == [j*x for j, x in zip(d, f)]
                assert sum(mass) == n and all(0 <= x <= j for x, j in zip(mass, d))
                if k % 2 == 0:
                    assert sum(mass[i] for i in leaves) >= Q(len(leaves)**2, 2*(n-1))
                    assert mass[0] <= d[0] - (d[0]-1)*Q(l, d[0])**(k//2)
                else:
                    m = max(1, k//2)
                    assert mass[0] >= d[0] - (k//2+1)*c
                    alpha, beta = constants(m)
                    score = drift = Q(0)
                    for members, r, u in branches:
                        t = r + alpha*u
                        w = weight(t, m)
                        score += w
                        inc = [weight(t + alpha, m)-w, weight(t + 1, m)-w]
                        drift += sum(mass[i]*inc[depth[i] % 2] for i in members)
                    # Here every component at the root is a child branch.
                    assert c <= score <= (m+1)*c and drift <= 1 + beta*score
                mass = transpose_step(adj, d, mass)
                f = step(adj, d, f)
                cases += 1
    print(f"PASS {cases} full-tree walk rows, k=0..13, leaf bound, reversibility and odd drift")


def seeded_examples():
    """All 360 attachment histories from a triangle through size seven, plus stresses."""
    def descend(prefix, missing):
        if not missing:
            yield 3, prefix
            return
        for i in range(3 + len(prefix)):
            yield from descend(prefix + [i], missing - 1)

    yield from descend([], 4)
    yield 4, [0]*30 + [4]*10 + [5, 6, 6, 7, 17, 34, 39, 44, 46]
    yield 3, [0] + [i for i in range(3, 16)]
    yield 4, [3, 1, 0, 2, 4, 4, 6, 9, 9, 11, 5, 6]


def cyclic_checks():
    """Old edges of the complete seed need not preserve walk parity."""
    rows = total = 0
    for seed, parents in seeded_examples():
        n = seed + len(parents)
        adj = [[j for j in range(seed) if j != i] for i in range(seed)]
        children = [[] for _ in range(n)]
        for v, up in enumerate(parents, seed):
            children[up].append(v)
            adj.append([up])
            adj[up].append(v)
        degree = list(map(len, adj))
        masses = [[Q(1)]*n]
        for _ in range(11):
            masses.append(transpose_step(adj, degree, masses[-1]))
        # Sample different lengths across histories, and all lengths on stresses.
        lengths = (1, 3, 5, 7, 9, 11) if n > 7 else (1+2*(total % 6),)
        total += 1
        for a in lengths:
            m = max(1, a//2)
            alpha, beta = constants(m)
            for v in range(n):
                d = degree[v]
                c = sum(degree[w] > 1 for w in adj[v])
                b = len(adj[v]) - len(children[v])
                vsignal = [mass[v]/d for mass in masses]
                score = drift = exits = loss = leaf_mass = Q(0)
                for y in children[v]:
                    members = [y]
                    parity = {y: 1}
                    for x in members:
                        for u in children[x]:
                            members.append(u)
                            parity[u] = 1 - parity[x]
                    r = len(members)-sum(parity.values())
                    t = r + alpha*(len(members)-1-r)
                    w = weight(t, m)
                    score += w
                    inc = [weight(t + alpha, m)-w, weight(t + 1, m)-w]
                    drift += sum(masses[a][i]*inc[parity[i]] for i in members)
                    if len(members) == 1:
                        assert masses[a][y] == vsignal[a-1]
                        leaf_mass += masses[a][y]
                        continue

                    # Full mass in B via influx z_j at each time, then killed propagation.
                    local = {x: Q(1) for x in members}
                    for j in range(a):
                        nxt = defaultdict(Q)
                        for x in members:
                            for u in adj[x]:
                                if u != v:
                                    nxt[u] += local[x]/degree[x]
                        nxt[y] += vsignal[j]
                        local = nxt
                    assert all(local[x] == masses[a][x] for x in members)
                    t0 = rooted_at(adj, y, v)
                    s, ell, _ = list(literal_rows(t0, a//2))[-1]
                    exits += s
                    loss += ell
                assert c-b <= score <= (m+1)*c
                assert drift <= 1 + a*b + beta*score
                # Explicit bounds from one-step unrolling of the local expansion.
                err = b + 2*(c+b)*Q(1+(m+1)*c, d)
                assert abs(d - masses[a][v] - loss) <= (m+1)*err
                assert abs(leaf_mass - exits) <= 1 + (m+1)*err
                rows += 1
    print(f"PASS {rows} rooted cyclic-seed rows on {total} histories and stresses, last exits and drift")


def star_checks():
    cases = 0
    for j in (1, 2, 3, 7, 20, 50, 100):
        tree = (((),) * (j-1),)
        for a, (s, loss, rates) in enumerate(literal_rows(tree, 60)):
            b = (1-Q(1, 2*j))**a
            assert 1 - s == b
            assert rates[1] == j - b/2
            assert loss == 1 - b/2
            cases += 1
    print(f"PASS {cases} initial-star identities, k up to 121 and degree up to 100")


def cost_checks():
    """Evaluate the complete stopped chain independently, without rounding."""
    for k in (1, 3, 7, 11):
        n = 8

        @lru_cache(maxsize=None)
        def solve(t):
            adj, depth = graph(t)
            if len(adj) == n:
                r = sum(h % 2 for h in depth)
                a, j = k // 2, len(adj[0]) + 1
                return (Q(0), min(Q(r), a*(1-Q(1, 2*j))),
                        1-Q(1, j), (a+1)*(1-Q(1, 2*j)))
            s, loss, rates = list(literal_rows(t, k//2))[-1]
            v = [s, s, loss, loss]
            for x, rate in enumerate(rates):
                child = solve(rooted_at(adj, 0, None, x))
                v = [a + rate*b for a, b in zip(v, child)]
            return tuple(x/(1+sum(rates)) for x in v)

        exact = solve(((),))
        _, _, bounded = cost.enclose(k, cost.SCALE, n-1)
        for j, (a, b) in enumerate(zip(bounded, exact)):
            assert 0 <= (-1 if j % 2 else 1)*(b-a) <= Q(n+2, cost.SCALE)
        _, _, coarse = cost.enclose(k, 50, 5)
        for j, (loose, fine) in enumerate(zip(coarse, bounded)):
            assert (loose <= fine if j % 2 == 0 else loose >= fine)
    print("PASS exact unrounded size-8 cost recursions at k=1,3,7,11")


def paired_checks(levels):
    """Exact leading terms of the two graphs in the one-promotion coupling.

    Append L common leaves at the hub. Work at x=1/L=0 using pairs
    (constant, linear coefficient) of each backward probability. The
    first derivative at a common leaf determines the total promotion
    weight left over after matching the L common outcomes.
    """
    def attach(adj, trees):
        adj = [list(row) for row in adj]
        for tree in trees:
            block, _ = graph(tree)
            offset = len(adj)
            adj[0].append(offset)
            adj.extend([[offset+j for j in row] for row in block])
            adj[offset].append(0)
        return adj

    def leading(adj):
        d = list(map(len, adj))
        f = [(Q(0), Q(1))] + [(Q(1, j), Q(0)) for j in d[1:]]
        leaf = Q(1), Q(0)
        for k in range(1, 14):
            # At 0 use (leaf+x*sum of other neighbours)/(1+d[0]*x).
            root = (leaf[0], leaf[1]+sum(f[j][0] for j in adj[0])-d[0]*leaf[0])
            nxt = [root]
            for nb in adj[1:]:
                nxt.append(tuple(sum(f[j][i] for j in nb)/len(nb) for i in (0, 1)))
            leaf, f = f[0], nxt
            if k % 2:
                assert root[0] == 1 and leaf[0] == 0
                yield root[1]+d[0], leaf[1], [d[j]*f[j][0] for j in range(1, len(d))]

    examples = [(t,) for i in range(2, 8) for t in levels[i]]
    examples.extend((t, ((), ((),))) for t in levels[6])
    cases = 0
    for base in ([[]], [[1], [0, 2], [1]], [[1, 2], [0, 2, 3], [0, 1], [1]]):
        for trees in examples:
            first = attach(base, trees)
            r = len(first)-len(base)
            second = attach(base, [()]*r)
            target = zip(*(literal_rows(t, 6) for t in trees))
            for row1, row2, rows in zip(leading(first), leading(second), target):
                hub1, leaf1, q1 = row1
                hub2, leaf2, q2 = row2
                common = len(base)-1
                s = sum(x[0] for x in rows)
                rho = [q for x in rows for q in x[2]]
                assert q1[:common] == q2[:common] and q2[common:] == [0]*r
                assert q1[common:] == rho
                assert leaf1-leaf2 == s
                assert hub2-hub1 == s+sum(rho)
                cases += 1
    print(f"PASS {cases} paired graph expansions at 1/L=0, including a triangle and two promotions")


def negative_controls():
    # A two-vertex branch at k=3 rejects omitted influx and off-by-two exits.
    s, _, rates = list(literal_rows(((),), 1))[-1]
    assert s == Q(1, 2) and rates == [Q(1, 2), Q(3, 4)]
    den, exit_num, _, rates_fast = cost.row(cost.INITIAL, 3)
    packed = [Q(x, den) for _, x in rates_fast]
    assert rates == packed and exit_num == den*s
    no_influx = packed.copy()
    no_influx[1] -= Q(1, 2)
    assert rates != no_influx
    wrong_horizon = list(literal_rows(((),), 2))[-1][0]
    assert Q(exit_num, den) != wrong_horizon
    # A star at k=1 has leaf hit weight one. Applying the even PSD bound fails.
    adj, _ = graph(((),)*4)
    wrong = transpose_step(adj, list(map(len, adj)), [Q(1)]*5)
    assert sum(wrong[1:]) < Q(4**2, 2*4)
    # Linear uncapped score preserves r exactly and cannot give strict drift.
    _, beta = constants(1)
    assert s + (1-s) > beta
    # Upper denominator straddling zero must never produce a finite upper bound.
    assert cost.interval((Q(1, 2), Q(1), Q(1, 2), Q(2)))[1] is None
    print("PASS negative controls for missing influx, exit horizon, wrong parity, no taper and denominator")


if __name__ == "__main__":
    levels = rooted_trees(10)
    assert [len(x) for x in levels.values()] == [1, 1, 2, 4, 9, 20, 48, 115, 286, 719]
    print("Rooted shapes by size 1..10:", [len(x) for x in levels.values()], flush=True)
    score_checks()
    branch_checks(levels)
    full_graph_checks(levels)
    cyclic_checks()
    star_checks()
    cost_checks()
    paired_checks(levels)
    negative_controls()
