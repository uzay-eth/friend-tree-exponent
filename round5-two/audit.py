#!/usr/bin/env python3
"""Small independent checks of the reductions. Only the standard library."""
from collections import defaultdict
from decimal import Decimal as D, getcontext
from fractions import Fraction as F
from itertools import product

if not __debug__:
    raise SystemExit("Assertions must be enabled")


def rooted_trees(limit):
    # All unlabelled rooted shapes. At each size take a multiset of earlier roots.
    earlier = [(1, ())]
    for n in range(2, limit + 1):
        def partitions(start, remaining, children):
            if remaining == 0:
                yield children
            for pos in range(start, len(earlier)):
                count, subtree = earlier[pos]
                if count > remaining:
                    break
                yield from partitions(pos, remaining-count, children+(subtree,))
        level = list(partitions(0, n-1, ()))
        yield from level
        earlier.extend((n, t) for t in level)


def expand(tree):
    children = []

    def visit(node):
        i = len(children)
        children.append([])
        for sub in node:
            children[i].append(visit(sub))
        return i

    visit(tree)
    return children


def endpoints(children, stub):
    # Run a walk by listing all ordered triples of real vertices.
    adj = [list(row) for row in children]
    for i, row in enumerate(children):
        for j in row:
            adj[j].append(i)
    degrees = list(map(len, adj))
    degrees[0] += stub
    mass = [F(0) for _ in adj]
    for x, row in enumerate(adj):
        for y in row:
            for z in adj[y]:
                mass[z] += F(1, degrees[x]*degrees[y])
    return mass


def cell(children):
    row = children[0]
    l = sum(not children[x] for x in row)
    both = [children[x][0] for x in row if len(children[x]) == 1]
    m = sum(not children[x] for x in both)
    return len(row)+1, l, m, len(both)-m


def marks(children):
    d = len(children[0])+1
    return F(1, d), sum(F(1, len(children[x])+1) for x in children[0])/d


def branch(tree):
    children = expand(tree)
    mass = endpoints(children, 1)
    a = F(53, 100)
    mass[0] += a
    start = cell(children)
    d, l, m, n = start
    j, k = marks(children)
    lo = F(2*l+m+n, 2*d)
    assert lo <= k <= lo+F(d-1-l-m-n, 3*d)
    rates = defaultdict(F)
    loss = F(0)
    for x, weight in enumerate(mass):
        children[x].append(len(children))
        children.append([])
        change = tuple(b-a for a, b in zip(start, cell(children)))
        rates[change] += weight
        loss += weight*max(0, k-marks(children)[1])
        children.pop()
        children[x].pop()
    assert loss <= k
    assert a+k+F(m, 2) <= rates.pop((1, 1, 0, 0)) <= a+d-1-(d-1)*k-F(n, 4)
    assert rates.pop((0, -1, 1, 0), 0) == l*k
    assert rates.pop((0, 0, -1, 0), 0) == m*(k+F(1, 2))
    assert rates.pop((0, 0, -1, 1), 0) == m*(1+j)/2
    assert n*k <= rates.pop((0, 0, 0, -1), 0) <= n*(k+1)
    assert not rates.keys() - {(0, 0, 0, 0)}

    # Reattach the root to a vertex with additional leaf neighbours.
    for degree in (1, 2, 7):
        actual = [[1]+list(range(len(children)+1, len(children)+degree))]
        actual += [[x+1 for x in row] for row in children]
        actual += [[] for _ in range(degree-1)]
        hits = endpoints(actual, 0)
        assert hits[0] == k+j/degree+F(degree-1, degree)
        assert hits[1] == mass[0]-a+(j+degree-1)/degree
        for x in range(1, len(children)):
            assert hits[x+1] == mass[x]+(j/degree if x in children[0] else 0)


def geometry():
    # New law with density proportional to squared integer weights on four
    # atoms, reference uniform. Compare the unscaled and normalized forms.
    getcontext().prec = 75
    J, K = D(".25"), D(".5")
    Z = ((J*J+4*K).sqrt()-J)/2
    A0, H = (Z+J)/(1+Z), K/(1+Z)
    q = D(".75")
    atoms = [(D(".5"), K), (J, K), (D(".125"), q), (D(".125"), J)]
    for i, limit in [(0, ".196"), (1, ".256"), (2, ".284")]:
        marks = [((j, k, k+q*j)[i]) for j, k in atoms]
        mean = sum(marks)/4
        assert mean == (J, K, K+q*J)[i]
        assert sum((x-mean)**2 for x in marks)/4 < D(limit)**2

    def side(m, s, r, a):
        if r*s > a*m:
            return m/r
        return 2*a*s+r*(m-s*s/m)

    checked = 0
    near = 10**14
    for weights in [*product(range(5), repeat=4), (near, near+1, near, near)]:
        total = sum(x*x for x in weights)
        if not total:
            continue
        affinity = sum(weights)/(2*D(total).sqrt())
        r = max(D(0), 1-affinity**2).sqrt()
        j, k = (sum(w*w*t[i] for w, t in zip(weights, atoms))/total for i in (0, 1))
        for m, b, s in [(J, j, ".196"), (K, k, ".256"), (1-K, 1-k, ".256"),
                        (K+q*J, k+q*j, ".284"), (D(".5")-J, D(".5")-j, ".196")]:
            assert m-b <= r*side(m, D(s), r, affinity) + D("1e-60")
        for z in [D(".36"), D(".4"), Z-D("1e-14"), Z, Z+D("1e-14"), D(".86"), D(1)]:
            A = (z+j)/(1+z)
            h = z*A
            delta = z-Z
            R = (h+H+(A.sqrt()-A0.sqrt())**2)/2
            value = R*affinity-(h*H).sqrt()+q*delta*(k-z*(z+j))
            L = max(abs(delta), r)
            assert value <= -D("1e-5")*L*L + D("1e-57")
            if L:
                u, d, y = r/L, delta/L, (j-J)/L
                p = ((z+A0)*d+z*y)/((1+z)*(h.sqrt()+H.sqrt()))
                w = ((1-A0)*d+y)/((1+z)*(A.sqrt()+A0.sqrt()))
                form = (p*p+affinity*w*w-(H+h)*u*u/(1+affinity))/2
                form += q*(d*(k-K)/L-(z+Z+J)*d*d-z*d*y)
                assert abs(form-value/(L*L)) < D("1e-40")
            checked += 1
    return checked


if __name__ == "__main__":
    count = 0
    for shape in rooted_trees(11):
        branch(shape)
        count += 1
    assert count == 3046
    print(f"PASS {count} killed branch rows, {3*count} exact reattachments")
    print(f"PASS {geometry()} direct affinity and normalized drift comparisons")
