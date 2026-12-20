#!/usr/bin/env python3
"""Direct tests of the signed lower bound using exact rational rates."""
from fractions import Fraction as F
from itertools import product
import random
from pathlib import Path
import subprocess
import sys
from array import array

C = 44
Q = 1 << 36
N = (C+1)*(C+2)//2


def require(x, desc):
    if not x:
        raise AssertionError(desc)


def get_tables(program):
    for arg, reason in (("--damage-site", b"site drift"), ("--damage-edge", b"edge drift")):
        p = subprocess.run([program, arg], capture_output=True, check=False)
        require(p.returncode == 1 and b"REJECT " + reason in p.stderr,
                (arg, p.returncode, p.stdout, p.stderr))
    print("PASS lower site and edge corruptions rejected")
    values = array('q')
    values.frombytes(subprocess.check_output([program, "--dump"]))
    require(len(values) == N+N*N, "format")
    return values


def index(z):
    if z is None:
        return 0
    c, l = z
    return 1 + sum(d+1 for d in range(c+1, C+1)) + l


def potential(t, states, parents, extra):
    # For each live vertex use one slot to its parent, exterior or live.
    # The slots from retired children have fixed endpoints of index zero.
    h = [index(z) for z in states]
    total = 0
    for i, x in enumerate(h):
        p = h[parents[i]] if parents[i] >= 0 else 0
        total += t[N+x*N+p]
        if x:
            total += t[x]+Q-t[N-1]+extra[i]*t[N+x]
    return total


def direct(t, states, parents, outside, birth_rates, external_rates):
    count = len(states)
    value = potential(t, states, parents, outside)
    drift = F(0)
    for i, (c, l) in enumerate(states):
        # Retiring i leaves the old links as boundary slots. A parent index
        # pointing at None therefore still contributes an edge in potential().
        plus = states.copy()
        plus[i] = (c+1,l+1) if c<C else None
        r = l + external_rates[i]
        for j in range(count):
            if parents[i] == j or parents[j] == i:
                r += birth_rates[j]
        drift += r * (potential(t, plus, parents, outside)-value)
        if l:
            minus = states+[(1,1)]
            minus[i] = (c,l-1)
            drift += l*birth_rates[i]*(potential(t,minus,parents+[i],outside+[0])-value)
    require(200*drift >= 201*value+count*Q, (states,parents,drift,value))


def checks(t):
    rng = random.Random(319)
    cases = 0
    for n in range(1,6):
        for ps in product(*(range(-1,i) for i in range(n))):
            parents = list(ps)
            for _ in range(12):
                states, extra, kr, ext = [], [], [], []
                for i,p in enumerate(ps):
                    k = parents.count(i)
                    c = max(k,rng.choice((1,2,3,7,30,43,44)))
                    l = rng.choice((0, c-k, rng.randint(0,c-k)))
                    states.append((c,l))
                    extra.append(c-l-k)
                    # Each sender may choose a different admissible m.
                    m = rng.choice((4,5,7,100,10**9))
                    kr.append(rng.choice((F(m,m+c),F(1))))
                    stubs = extra[-1]+(p<0)
                    ext.append(rng.choice((F(0), F(stubs), F(rng.randrange(11)*stubs,10))))
                direct(t, states, parents, extra, kr, ext)
                cases += 1
    print(f"PASS {cases} direct signed drift checks, including boundary slots and retirements")


if __name__ == "__main__":
    checks(get_tables(Path(sys.argv[1]).resolve()))
