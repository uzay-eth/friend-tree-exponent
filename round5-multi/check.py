#!/usr/bin/env python3
"""Adversarial verifier tests and direct checks on finite forests and multigraphs."""
from fractions import Fraction as F
from itertools import combinations, product
import mmap
import random
from pathlib import Path
from struct import pack_into
import subprocess
import sys

SCALE = 1 << 40
C, T, H = 60, 12, 200


def require(test, message):
    if not test:
        raise AssertionError(message)


def count(u):
    return sum(c + 1 for c in range(1, u+1))


def index(z, u):
    c, l = z
    return ((u-c) * (u+c+3)) // 2 + l


N, K = count(C), count(T)
EDGE = count(H)
PATH = EDGE + N*N
FORK = PATH + K**3
END = FORK + K**3


def project(z):
    c, l = z
    return index((min(c, C), min(l, C)), C)


def edge(x, p):
    return EDGE + N*project(x) + project(p)


def wedge(path, x, a, b):
    return ((PATH if path else FORK) + K*K*index(x, T)
            + K*index(a, T) + index(b, T))


def defects(data, verifier):
    """Each modification occurs in memory, leaving the witness unchanged."""
    first = (1, 1)
    dead = (1, 0)
    # Each input is in range, apart from the specific property it should fail.
    cases = [
        (index(first,H), SCALE, "birth gap"),
        (index((4, 4),H), 0, "site"),
        (edge(first, dead), 0, "edge monotonicity"),
        (wedge(True,dead,dead,first), -16*SCALE, "wedge funding"),
        (wedge(False,(2,0),first,dead), -16*SCALE, "wedge symmetry"),
    ]
    raw = bytearray(data)
    for i, value, why in cases:
        pack_into("=q", raw, 8*i, value)
        proc = subprocess.run([verifier], input=raw, capture_output=True, check=False)
        require(proc.returncode == 1 and b"REJECT " + why.encode() in proc.stderr,
                (why, proc.returncode, proc.stdout, proc.stderr))
        raw[8*i:8*i+8] = data[8*i:8*i+8]
    print(f"PASS {len(cases)} corrupted candidates rejected")


def potential(table, st, par):
    """Evaluate the actual sum on the whole forest, without local inequalities."""
    shift = SCALE - table[index((1, 1), H)]
    total = 0
    children = [[] for _ in st]
    for i, p in enumerate(par):
        x = st[i]
        total += table[0 if x[0] >= H else index(x, H)] + shift
        if p >= 0:
            total += table[edge(x, st[p])]
            children[p].append(i)
    for i, succ in enumerate(children):
        x = st[i]
        for a, b in combinations(([par[i]] if par[i] >= 0 else []) + succ, 2):
            if max(x[0], st[a][0], st[b][0]) <= T:
                total += table[wedge(a==par[i], x, st[a], st[b])]
    return total


def direct(table, st, par):
    # Compute the generator from the definition of its three moves.
    u = potential(table, st, par)
    n = len(st)
    drift = F(0)
    for i, (c, l) in enumerate(st):
        plus = st.copy()
        plus[i] = (c+1, l+1)
        rate = F(l)
        for j, (d, _) in enumerate(st):
            if par[i] == j or par[j] == i:
                rate += F(3, 3+d)
        drift += rate * (potential(table, plus, par)-u)
        if l:
            minus = st + [(1, 1)]
            minus[i] = (c, l-1)
            drift += F(3*l, 3+c) * (potential(table, minus, par+[i])-u)
    require(u*400 >= n*SCALE and 500*(u-drift) >= n*SCALE, (st, par, u, drift))


def forest_checks(table):
    cases = 0
    for n in range(1, 7):
        for parents in product(*(range(i) for i in range(1,n))):
            par = [-1] + list(parents)
            for leaves in product((0, 1), repeat=n):
                st = [(max(1, l+par.count(i)), l) for i, l in enumerate(leaves)]
                direct(table, st, par)
                cases += 1
    print(f"PASS {cases} direct forest drifts on small labelled trees")
    rng = random.Random(1946)
    cuts = (1, 2, 3, 10, 11, 12, 13, 58, 59, 60, 61, 62, 63, 199, 200, 201, 10**9)
    for _ in range(750):
        n = rng.randint(2, 13)
        par = [rng.randrange(-1,i) for i in range(n)]
        st = []
        for i in range(n):
            r = par.count(i)
            c = max(r, rng.choice(cuts))
            l = min(c-r, rng.choice(cuts+(0, c-r)))
            st.append((c,l))
        direct(table, st, par)
    # Actual degrees can be large even where the projected parent has r=0.
    for n in (64, 65, 128):
        for l in (0, 1, 59, 60, 61, 62, 200, 10**7):
            st = [(n+l,l)] + [(1, 1)]*n
            direct(table, st, [-1]+[0]*n)
    print("PASS 774 boundary forests including high-degree stars and c=10^9")


def walk_law(rows):
    n = len(rows)
    return [sum(F(row[j], sum(row)) for row in rows)/n for j in range(n)]


def append(rows, hits):
    return [row+[h] for row,h in zip(rows,hits)] + [list(hits)+[0]]


def graph_checks():
    # Iterate all unordered batches up through size 5, then check all ordered
    # batches for one more step. Compute p in the old and new graph separately.
    graphs = [[[0,1], [1,0]]]
    cases = 0
    for n in range(2,6):
        following = []
        for rows in graphs:
            old = walk_law(rows)
            deg = list(map(sum,rows))
            mass = F(0)
            for draw in product(range(n),repeat=3):
                hit = [draw.count(i) for i in range(n)]
                g = append(rows,hit)
                if n<5 and draw[0]<=draw[1]<=draw[2]:
                    following.append(g)
                mass += old[draw[0]]*old[draw[1]]*old[draw[2]]
                after = walk_law(g)
                for i in range(n):
                    loss = sum(F(rows[v][i]*hit[v],deg[v]*(deg[v]+hit[v]))
                               for v in range(n))
                    require((n+1)*after[i] == n*old[i]+F(hit[i],3)-loss,
                            (n,i,draw,rows))
                cases += 1
            require(mass == 1, mass)
        graphs = following
    print(f"PASS {cases} ordered three-draw updates, exact endpoint and loss identities")


if __name__ == "__main__":
    witness, verifier = map(Path, sys.argv[1:])
    with witness.open("rb") as f, mmap.mmap(f.fileno(), 0, access=mmap.ACCESS_READ) as data:
        require(len(data) == 8*END, "format")
        defects(data, verifier.resolve())
        with memoryview(data).cast('q') as table:
            forest_checks(table)
    graph_checks()
