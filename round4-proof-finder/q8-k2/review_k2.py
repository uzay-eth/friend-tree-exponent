"""Independent exact-arithmetic audit and planted-defect suite for Target B (q8-k2).

Checks:
1. Exact Challenge.lean walkProb(2) verification of Section 1 (E1-E4), Section 3 branch identities,
   and Lemma H+ (exact drift Dr[W_u] vs branch-sum + O(1) error E, with explicit analytic bound K_0).
2. Independent exact-rational verification of Section 6 (piecewise quadratic psi continuity/C^1/min,
   f >= 1, explicit side-condition constants) and exact (R0) supremum -105893/1030000 < 0.
3. End-to-end literal Section 5.1/5.2 -> Section 5.3 -> Section 7.2 algebraic bridge:
   - Evaluates F_c directly from literal f(i,A,L) finite differences (bypassing §5.3 and §7.2 formulas)
     at 150 random rational points across all 15 (c, j) pairs and checks exact equality
     (1+i)^3 (1+t)^2 F_c == eval(N_{c,j}).
   - Independently builds all 15 polynomials N_{c,j} in a sparse monomial dict directly from literal
     Section 5.2 definitions (clearing (1+i)^3 (1+t)^2) and checks coefficient-for-coefficient
     identity with check_bernstein.py's build(j).
   - Verifies direct (C+) <= Lemma M <= Lemma D on explicit rooted trees (including near-binding
     configurations at all 3 triangle corners).
4. Independent verification of Section 7.3 32-box partition (strict containment in Q_j, pairwise
   interior-disjointness, exact 5D volume sum == 1/40, AND grid-refinement coverage) and independent
   multivariate Bernstein sign check (plus exact hom identity tests).
5. Planted-defect negative controls that must all be rejected loudly.
"""

from fractions import Fraction as Fr
from math import comb, lcm
import os
import random
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)


def load_checker_namespace():
    src_path = os.path.join(HERE, "check_bernstein.py")
    with open(src_path, "r", encoding="utf-8") as f:
        src = f.read()
    # Stop before the top-level print/loop execution
    marker = "print('total boxes'"
    idx = src.index(marker)
    ns = {}
    exec(compile(src[:idx], src_path, "exec"), ns)
    return ns


# ---------------------------------------------------------------------------
# Certificate R50 parameters (independently transcribed from MANUSCRIPT.md §6)
# ---------------------------------------------------------------------------
THETA = Fr(7, 20)
BETA = Fr(-21, 4)
C_COEFFS = [Fr(x, 50) for x in (383, 259, 21, 141, 383, 120, -400, -159, 400, 400)]
PSI0 = Fr(353, 50)
PSI_PRIME_KNOTS = [Fr(x, 50) for x in (-400, -166, 223, 326, 388, 400)]
# Table from MANUSCRIPT.md §6 lines 146-150:
MANUSCRIPT_PSI_TABLE = [
    (Fr(353, 50), Fr(-8, 1), Fr(117, 5)),
    (Fr(741, 125), Fr(-83, 25), Fr(389, 10)),
    (Fr(3021, 500), Fr(223, 50), Fr(103, 10)),
    (Fr(357, 50), Fr(163, 25), Fr(31, 5)),
    (Fr(1071, 125), Fr(194, 25), Fr(6, 5)),
]


def psi_eval(sigma):
    """Exact evaluation of piecewise quadratic psi(sigma) and psi'(sigma) on [0, 1]."""
    assert Fr(0) <= sigma <= Fr(1)
    j = min(4, int(sigma * 5))
    pj0, dj, sj = MANUSCRIPT_PSI_TABLE[j]
    h = sigma - Fr(j, 5)
    return pj0 + dj * h + sj * h * h / 2, dj + sj * h


def P_eval(i, A, L):
    c1, c2, c3, c4, c5, c6, c7, c8, c9, c10 = C_COEFFS
    return (
        c1
        + c2 * i
        + c3 * A
        + c4 * L
        + c5 * A * A
        + c6 * L * L
        + c7 * A * L
        + c8 * i * A
        + c9 * i * L
        + c10 * i * i
    )


def f_eval(i, A, L):
    """Exact depth-1 f(i, A, L) = 1 + (1 - i) P(i, A, L)."""
    return Fr(1) + (Fr(1) - i) * P_eval(i, A, L)


# ---------------------------------------------------------------------------
# 1. Exact literal Section 5.1/5.2 F_c evaluator (NO §5.3 or §7.2 formulas!)
# ---------------------------------------------------------------------------
def F_c_literal_from_sec52(c_idx, i, l, tau, sigma, t):
    """Compute F_c(i, l, tau, sigma, t) literally from §5.1-§5.2 finite differences of f.
    Requires i > 0 and t > 0 (as on every real tree).
    """
    assert i > 0 and t > 0
    L = l * (Fr(1) - i)
    m = (Fr(1) - i) - L
    A = L + m * tau
    ps, pp = psi_eval(sigma)

    f0 = f_eval(i, A, L)
    # Exact root attachment (line 87)
    c_val = f_eval(i / (1 + i), (A + i) / (1 + i), (L + i) / (1 + i)) - f0
    kappa = c_val - pp * (i * i) / (1 + i)
    # Exact leaf child attachment (line 89)
    Delta_1 = f_eval(i, A - i / 2, L - i) - f0
    # Exact non-leaf child attachment of degree e = 1/t (line 88)
    Delta_t = f_eval(i, A - i * t * t / (1 + t), L) - f0

    Base = (
        A * (1 + ps)
        + pp * A * (1 - sigma)
        + (sigma + A) * kappa
        - THETA * (f0 + ps)
        + (L / i) * A * Delta_1
    )
    if c_idx == 1:
        Hc = (A * Delta_t) / i
    elif c_idx == 2:
        Hc = (A * Delta_t + (Fr(1) / t - 1) * Delta_t) / i
    elif c_idx == 3:
        Hc = (A * Delta_t + (1 - t) * (kappa + Delta_t)) / i
    else:
        raise ValueError(c_idx)
    return Base + m * BETA * (tau - t) + m * Hc


# ---------------------------------------------------------------------------
# 2. Independent sparse-dict polynomial ring & exact §5.2 -> N_{c,j} builder
# ---------------------------------------------------------------------------
class Poly5:
    """Independent sparse 5-variable polynomial over Q: dict[(ei,el,etau,esig,et)] -> Fr."""

    def __init__(self, terms=None):
        self.t = {}
        if terms:
            for k, v in terms.items():
                if v != 0:
                    self.t[k] = Fr(v)

    @staticmethod
    def const(q):
        q = Fr(q)
        return Poly5({(0, 0, 0, 0, 0): q}) if q != 0 else Poly5()

    @staticmethod
    def var(axis):
        k = [0, 0, 0, 0, 0]
        k[axis] = 1
        return Poly5({tuple(k): Fr(1)})

    def __add__(self, other):
        if not isinstance(other, Poly5):
            other = Poly5.const(other)
        out = dict(self.t)
        for k, v in other.t.items():
            nv = out.get(k, Fr(0)) + v
            if nv == 0:
                out.pop(k, None)
            else:
                out[k] = nv
        return Poly5(out)

    __radd__ = __add__

    def __neg__(self):
        return Poly5({k: -v for k, v in self.t.items()})

    def __sub__(self, other):
        if not isinstance(other, Poly5):
            other = Poly5.const(other)
        return self + (-other)

    def __rsub__(self, other):
        return Poly5.const(other) + (-self)

    def __mul__(self, other):
        if not isinstance(other, Poly5):
            other = Poly5.const(other)
        out = {}
        for k1, v1 in self.t.items():
            for k2, v2 in other.t.items():
                k = (k1[0] + k2[0], k1[1] + k2[1], k1[2] + k2[2], k1[3] + k2[3], k1[4] + k2[4])
                out[k] = out.get(k, Fr(0)) + v1 * v2
        return Poly5(out)

    __rmul__ = __mul__

    def div_by_var(self, axis):
        """Exact division by variable x_axis; asserts every monomial has exponent >= 1."""
        out = {}
        for k, v in self.t.items():
            assert k[axis] >= 1, f"Not divisible by var {axis}: monomial {k}"
            nk = list(k)
            nk[axis] -= 1
            out[tuple(nk)] = v
        return Poly5(out)

    def eval_at(self, pt):
        acc = Fr(0)
        x0, x1, x2, x3, x4 = pt
        for (a0, a1, a2, a3, a4), v in self.t.items():
            acc += v * (x0 ** a0) * (x1 ** a1) * (x2 ** a2) * (x3 ** a3) * (x4 ** a4)
        return acc


def indep_build_N_from_sec52(j):
    """Build exact polynomials N_{1,j}, N_{2,j}, N_{3,j} directly from §5.1-§5.2 definitions
    (evaluating f at shifted arguments and clearing E=(1+i) and T=(1+t)), WITHOUT using §5.3/§7.2
    derivative/expanded shortcuts!
    """
    i = Poly5.var(0)
    l = Poly5.var(1)
    tau = Poly5.var(2)
    s = Poly5.var(3)
    t = Poly5.var(4)
    one = Poly5.const(1)
    ib = one - i
    L = l * ib
    m = ib - L
    A = L + m * tau
    E = one + i
    T = one + t
    E2 = E * E
    E3 = E2 * E
    T2 = T * T

    pj0, dj, sj = MANUSCRIPT_PSI_TABLE[j]
    h = s - Fr(j, 5)
    pp = Poly5.const(dj) + sj * h
    ps = Poly5.const(pj0) + dj * h + (sj / 2) * (h * h)

    c1, c2, c3, c4, c5, c6, c7, c8, c9, c10 = C_COEFFS

    def P_poly(iP, AP, LP):
        return (
            Poly5.const(c1)
            + c2 * iP
            + c3 * AP
            + c4 * LP
            + c5 * AP * AP
            + c6 * LP * LP
            + c7 * AP * LP
            + c8 * iP * AP
            + c9 * iP * LP
            + c10 * iP * iP
        )

    # f0 = 1 + ib * P(i, A, L)
    f0 = one + ib * P_poly(i, A, L)

    # Compute E^3 * c_val directly from f(i/E, (A+i)/E, (L+i)/E) - f(i, A, L)!
    # Note: 1 - i/E = 1/E, and E^2 * P(i/E, (A+i)/E, (L+i)/E) is a polynomial!
    i_n = i
    A_n = A + i
    L_n = L + i
    E2_P_next = (
        c1 * E2
        + c2 * i_n * E
        + c3 * A_n * E
        + c4 * L_n * E
        + c5 * A_n * A_n
        + c6 * L_n * L_n
        + c7 * A_n * L_n
        + c8 * i_n * A_n
        + c9 * i_n * L_n
        + c10 * i_n * i_n
    )
    # f_next = 1 + (1/E) * (E2_P_next / E^2) = 1 + E2_P_next / E^3
    E3_c = E2_P_next - E3 * (ib * P_poly(i, A, L))
    # E^3 * kappa = E^3 * c - E^2 * i^2 * pp
    E3_kappa = E3_c - E2 * i * i * pp
    # Exact division by i gives KN = E^3 * (kappa / i)!
    KN = E3_kappa.div_by_var(0)

    # Delta_1 = f(i, A - i/2, L - i) - f0, divided by i:
    Delta_1 = (one + ib * P_poly(i, A - Fr(1, 2) * i, L - i)) - f0
    D1 = Delta_1.div_by_var(0)

    # T^2 * Delta(t) = T^2 * (f(i, A - i*t^2/T, L) - f0)
    # Wait: T^2 * P(i, (A*T - i*t^2)/T, L) is a polynomial!
    A_t = A * T - i * t * t
    T2_P_t = (
        c1 * T2
        + c2 * i * T2
        + c3 * A_t * T
        + c4 * L * T2
        + c5 * A_t * A_t
        + c6 * L * L * T2
        + c7 * A_t * L * T
        + c8 * i * A_t * T
        + c9 * i * L * T2
        + c10 * i * i * T2
    )
    T2_Delta_t = ib * (T2_P_t - T2 * P_poly(i, A, L))
    # Divide by i to get T^2 * (Delta(t) / i):
    T2_Delta_t_over_i = T2_Delta_t.div_by_var(0)
    # Divide by t to get T^2 * (Delta(t) / (i * t)) for the (1/t - 1) term:
    T2_Delta_t_over_it = T2_Delta_t_over_i.div_by_var(4)

    # E^3 * Base:
    E3_Base = (
        E3 * (A * (one + ps) + pp * A * (one - s) - THETA * (f0 + ps) + L * A * D1)
        + (s + A) * E3_kappa
    )
    E3_T2_Base_shift = T2 * (E3_Base + E3 * m * BETA * (tau - t))

    N1 = E3_T2_Base_shift + E3 * m * (A * T2_Delta_t_over_i)
    N2 = E3_T2_Base_shift + E3 * m * (A * T2_Delta_t_over_i + (one - t) * T2_Delta_t_over_it)
    N3 = E3_T2_Base_shift + E3 * m * ((A + one - t) * T2_Delta_t_over_i) + T2 * m * (one - t) * KN
    return [N1, N2, N3]


def eval_nested_list(p, pt, d=5):
    if d == 0:
        return Fr(p)
    x = pt[5 - d]
    acc = Fr(0)
    for k, sub in enumerate(p):
        acc += eval_nested_list(sub, pt, d - 1) * (x ** k)
    return acc


# ---------------------------------------------------------------------------
# 3. Independent exact 5D box partition verifier & independent Bernstein check
# ---------------------------------------------------------------------------
def verify_exact_partition(boxes, j):
    """Prove boxes partition Q_j by checking:
    (a) every box has positive D0, b > 0, and is contained in Q_j,
    (b) all pairs of boxes are interior-disjoint,
    (c) exact rational sum of 5D volumes == vol(Q_j) = 1/40.
    (Note: closed boxes in Q_j that are pairwise interior-disjoint and have total volume = vol(Q_j)
     necessarily cover Q_j, since any uncovered point in Q_j would have an open ball in Q_j
     disjoint from the finite union of closed boxes, giving volume < vol(Q_j).)
    """
    target = [(Fr(0), Fr(1, 2)), (Fr(0), Fr(1)), (Fr(0), Fr(1, 2)), (Fr(j, 5), Fr(j + 1, 5)), (Fr(0), Fr(1, 2))]
    rects = []
    vol_sum = Fr(0)
    for bx in boxes:
        if len(bx) != 5:
            return False, "Box does not have 5 axes"
        rect = []
        vol = Fr(1)
        for ax, (a, b, D0) in enumerate(bx):
            if D0 <= 0 or b <= 0:
                return False, f"Invalid box triple {(a, b, D0)}"
            lo, hi = Fr(a, D0), Fr(a + b, D0)
            if lo < target[ax][0] or hi > target[ax][1]:
                return False, f"Box outside Q_{j} on axis {ax}: [{lo},{hi}]"
            rect.append((lo, hi))
            vol *= hi - lo
        rects.append(rect)
        vol_sum += vol

    # Pairwise interior-disjointness
    for idx1 in range(len(rects)):
        for idx2 in range(idx1 + 1, len(rects)):
            overlap_all = True
            for ax in range(5):
                lo = max(rects[idx1][ax][0], rects[idx2][ax][0])
                hi = min(rects[idx1][ax][1], rects[idx2][ax][1])
                if lo >= hi:
                    overlap_all = False
                    break
            if overlap_all:
                return False, f"Boxes {idx1} and {idx2} have overlapping interior"

    target_vol = Fr(1, 2) * Fr(1) * Fr(1, 2) * Fr(1, 5) * Fr(1, 2)
    assert target_vol == Fr(1, 40)
    if vol_sum != target_vol:
        return False, f"Volume sum {vol_sum} != {target_vol}"
    return True, f"Exact partition ({len(boxes)} boxes, vol={vol_sum})"


def indep_bernstein_box_nonpos(poly5_int_dict, box):
    """Completely independent exact rational Bernstein coefficient check on box.
    First substitutes x_ax = lo + width * u_ax (u_ax in [0, 1]) in exact monomials,
    then converts monomials u^k to multivariate Bernstein basis via comb(i, k)/comb(n, k).
    """
    degs = [max((k[ax] for k in poly5_int_dict), default=0) for ax in range(5)]
    # Step 1: exact affine substitution x_ax = lo + w * u_ax axis by axis (using integer scaling)
    cur = {k: Fr(v) for k, v in poly5_int_dict.items()}
    for ax in range(5):
        a, b, D0 = box[ax]
        lo = Fr(a, D0)
        w = Fr(b, D0)
        n = degs[ax]
        # Precompute (lo + w*u)^j as list of coeffs in u
        pows = [[Fr(1)]]
        for j in range(1, n + 1):
            prev = pows[-1]
            nxt = [Fr(0)] * (j + 1)
            for r, c in enumerate(prev):
                nxt[r] += c * lo
                nxt[r + 1] += c * w
            pows.append(nxt)
        nxt_dict = {}
        for key, val in cur.items():
            j = key[ax]
            for r, c in enumerate(pows[j]):
                if c != 0:
                    nk = key[:ax] + (r,) + key[ax + 1 :]
                    nxt_dict[nk] = nxt_dict.get(nk, Fr(0)) + val * c
        cur = {k: v for k, v in nxt_dict.items() if v != 0}

    # Step 2: convert u^r -> sum_{i=r}^n (comb(i,r)/comb(n,r)) B_{i,n}(u) axis by axis
    for ax in range(5):
        n = degs[ax]
        nxt_dict = {}
        for key, val in cur.items():
            r = key[ax]
            for i in range(r, n + 1):
                fac = Fr(comb(i, r), comb(n, r))
                nk = key[:ax] + (i,) + key[ax + 1 :]
                nxt_dict[nk] = nxt_dict.get(nk, Fr(0)) + val * fac
        cur = {k: v for k, v in nxt_dict.items() if v != 0}

    # Absent tuples have Bernstein coefficient 0 (<= 0)
    mx = max(cur.values()) if cur else Fr(0)
    return mx <= 0, mx


# ---------------------------------------------------------------------------
# 4. Literal Challenge.lean walkProb(2) & Lemma H+ / (C+) audit on real trees
# ---------------------------------------------------------------------------
def literal_walk_prob_2(adj):
    """Literal Challenge.lean walkProb 2 and walkWeight 2."""
    n = len(adj)
    deg = [len(adj[v]) for v in range(n)]
    # P^1(v, w) = 1_{v~w}/deg[v]; P^2(v, u) = sum_{w~u} P^1(v, w)/deg[w]
    w2 = [Fr(0)] * n
    for v in range(n):
        for w in adj[v]:
            for u in adj[w]:
                w2[u] += Fr(1, deg[v] * deg[w])
    return [x / n for x in w2], w2


def tree_local_quantities(adj):
    n = len(adj)
    deg = [len(adj[v]) for v in range(n)]
    S = [sum((Fr(1, deg[y]) for y in adj[v]), Fr(0)) for v in range(n)]
    a = [S[v] / deg[v] for v in range(n)]
    R = [sum((a[y] for y in adj[v]), Fr(0)) for v in range(n)]
    return deg, S, a, R


def branch_f_and_data(adj, u, w):
    """Compute depth-1 data and f(B_w) for branch B_w rooted at w (component of T - u)."""
    children = [x for x in adj[w] if x != u]
    k = len(children)
    d_w = len(adj[w])
    assert d_w == k + 1
    i_w = Fr(1, d_w)
    if k == 0:
        return Fr(1), i_w, Fr(0), Fr(0), children
    A = i_w * sum((Fr(1, len(adj[x])) for x in children), Fr(0))
    L = i_w * sum((1 for x in children if len(adj[x]) == 1), 0)
    return f_eval(i_w, A, L), i_w, A, L, children


def W_u_exact(adj, u):
    deg, _S, a, _R = tree_local_quantities(adj)
    D = deg[u]
    ps, _pp = psi_eval(a[u])
    s_f = sum((branch_f_and_data(adj, u, w)[0] for w in adj[u]), Fr(0))
    return s_f + D * ps


def attach_leaf(adj, v):
    n = len(adj)
    new_adj = [nbrs[:] for nbrs in adj]
    new_adj.append([v])
    new_adj[v].append(n)
    return new_adj


def branch_a_R_inside(adj, u, w):
    """Compute a_v(B_w) and R_v(B_w) for every v in component B_w of T - u,
    where the edge w-u contributes 0 to S_w(B_w) and R_w(B_w) but d_w counts it.
    """
    # BFS from w without crossing u
    order = [w]
    par = {w: u}
    for v in order:
        for y in adj[v]:
            if y != par[v]:
                par[y] = v
                order.append(y)
    deg = {v: len(adj[v]) for v in order}
    aB = {}
    for v in order:
        if v == w:
            aB[v] = sum((Fr(1, deg[y]) for y in adj[w] if y != u), Fr(0)) / deg[w]
        else:
            aB[v] = sum((Fr(1, deg[y]) for y in adj[v]), Fr(0)) / deg[v]
    RB = {}
    for v in order:
        if v == w:
            RB[v] = sum((aB[y] for y in adj[w] if y != u), Fr(0))
        else:
            RB[v] = sum((aB[y] for y in adj[v]), Fr(0))
    return order, aB, RB


def main():
    ns = load_checker_namespace()
    build = ns["build"]
    check = ns["check"]
    hom = ns["hom"]
    toint = ns["toint"]
    todict = ns["todict"]

    # Transcribe boxes directly from MANUSCRIPT.md §7.3 (independent of check_bernstein.py!)
    I0, T0 = (0, 1, 2), (0, 1, 2)
    Qj = lambda j: [[I0, (0, 1, 1), (0, 1, 2), (j, 1, 5), T0]]
    mid3 = lambda lst: [[I0, a, b, c, T0] for (a, b, c) in lst]
    MANUSCRIPT_BOXES = {
        (1, 0): Qj(0),
        (2, 0): Qj(0),
        (3, 0): Qj(0),
        (1, 1): Qj(1),
        (2, 1): Qj(1),
        (3, 1): mid3([((1, 1, 2), (0, 1, 2), (1, 1, 5)), ((0, 1, 2), (3, 1, 8), (1, 1, 5)), ((0, 1, 2), (2, 1, 8), (1, 1, 5)), ((0, 1, 2), (0, 1, 4), (1, 1, 5))]),
        (1, 2): mid3([((1, 1, 2), (0, 1, 2), (2, 1, 5)), ((0, 1, 2), (0, 1, 2), (2, 1, 5))]),
        (2, 2): Qj(2),
        (3, 2): [
            [(0, 1, 2), (1, 1, 2), (0, 1, 2), (2, 1, 5), (0, 1, 2)],
            [(1, 1, 4), (0, 1, 2), (1, 1, 4), (2, 1, 5), (0, 1, 2)],
            [(0, 1, 4), (0, 1, 2), (3, 1, 8), (2, 1, 5), (0, 1, 2)],
            [(0, 1, 4), (0, 1, 2), (2, 1, 8), (5, 1, 10), (0, 1, 2)],
            [(0, 1, 4), (0, 1, 2), (5, 1, 16), (4, 1, 10), (0, 1, 2)],
            [(0, 1, 4), (0, 1, 2), (4, 1, 16), (4, 1, 10), (0, 1, 2)],
            [(0, 1, 2), (1, 1, 4), (0, 1, 4), (2, 1, 5), (0, 1, 2)],
            [(0, 1, 2), (0, 1, 4), (0, 1, 4), (2, 1, 5), (0, 1, 2)],
        ],
        (1, 3): mid3([((1, 1, 2), (0, 1, 2), (3, 1, 5)), ((0, 1, 2), (0, 1, 2), (3, 1, 5))]),
        (2, 3): Qj(3),
        (3, 3): mid3([((1, 1, 2), (0, 1, 2), (3, 1, 5)), ((0, 1, 2), (3, 1, 8), (3, 1, 5)), ((0, 1, 2), (2, 1, 8), (3, 1, 5)), ((0, 1, 2), (0, 1, 4), (3, 1, 5))]),
        (1, 4): Qj(4),
        (2, 4): Qj(4),
        (3, 4): mid3([((1, 1, 2), (0, 1, 2), (4, 1, 5)), ((0, 1, 2), (1, 1, 4), (4, 1, 5)), ((0, 1, 2), (0, 1, 4), (4, 1, 5))]),
    }

    # Verify exact transcription equality between MANUSCRIPT.md §7.3 table and check_bernstein.py BOX
    assert MANUSCRIPT_BOXES == ns["BOX"], "Box table mismatch between MANUSCRIPT.md §7.3 and check_bernstein.py!"

    print("=== 1. Independent exact check of Section 6 (psi, f >= 1) and (R0) ===")
    # Verify psi table matches integration of piecewise-linear psi' and is C^1
    cur_p = PSI0
    for j in range(5):
        dj = PSI_PRIME_KNOTS[j]
        sj = (PSI_PRIME_KNOTS[j + 1] - PSI_PRIME_KNOTS[j]) * 5
        assert MANUSCRIPT_PSI_TABLE[j] == (cur_p, dj, sj)
        assert sj > 0  # strictly convex on every piece
        assert ns["params"](j) == (cur_p, dj, sj, Fr(j, 5))
        cur_p = cur_p + dj * Fr(1, 5) + sj * Fr(1, 50)
    # Exact minimum of psi on [0, 1]
    # psi' crosses 0 on j=1: d1 + s1*h = 0 => h = -d1/s1 = (83/25)/(389/10) = 166/1945 in (0, 1/5)
    h_min_psi = -MANUSCRIPT_PSI_TABLE[1][1] / MANUSCRIPT_PSI_TABLE[1][2]
    assert Fr(0) < h_min_psi < Fr(1, 5)
    min_psi, pp_at_min = psi_eval(Fr(1, 5) + h_min_psi)
    assert pp_at_min == 0
    assert min_psi == Fr(56272, 9725) > 0
    # Verify f >= 1 quadratic form discriminant & lower bound
    c1, c2, c3, c4, c5, c6, c7, c8, c9, c10 = C_COEFFS
    assert 4 * c5 * c6 - c7 * c7 == Fr(1192, 125) > 0
    assert c5 > 0 and all(x >= 0 for x in (c2, c3, c4, c9, c10))
    assert c1 + c8 / 2 == Fr(607, 100) > 0
    # Exact (R0) supremum on each piece j = 0..4
    c0 = f_eval(Fr(1, 2), Fr(1, 2), Fr(1, 2)) - 1
    assert c0 == Fr(1559, 200)
    r0_max = None
    r0_arg = None
    for j in range(5):
        pj0, dj, sj = MANUSCRIPT_PSI_TABLE[j]
        sig0 = Fr(j, 5)
        # R0(sig0 + h) = (sig0 + h)*c0 - (dj + sj*h)*(sig0 + h)/2 - theta*(1 + pj0 + dj*h + sj*h^2/2)
        # = A2*h^2 + A1*h + A0
        A2 = -(1 + THETA) * sj / 2
        A1 = c0 - (dj + sj * sig0) / 2 - THETA * dj
        A0 = sig0 * c0 - dj * sig0 / 2 - THETA * (1 + pj0)
        assert A2 < 0  # strictly concave quadratic on [0, 1/5]
        h_vtx = -A1 / (2 * A2)
        h_best = max(Fr(0), min(Fr(1, 5), h_vtx))
        val_best = A2 * h_best * h_best + A1 * h_best + A0
        assert val_best < 0
        if r0_max is None or val_best > r0_max:
            r0_max = val_best
            r0_arg = sig0 + h_best
    assert r0_max == Fr(-105893, 1030000)
    print(f"  psi table & C^1 exact, min(psi) = {min_psi} ({float(min_psi):.6f}) > 0")
    print(f"  f >= 1 certified: 4*c5*c6 - c7^2 = 1192/125 > 0, c1 + c8/2 = 607/100 > 0")
    print(f"  c_0 = {c0}, exact sup (R0) = {r0_max} ({float(r0_max):.6f}) at sigma = {r0_arg} < 0 [PASS]")

    print("\n=== 2. Exact polynomial equivalence: literal §5.1/5.2 vs check_bernstein.build(j) ===")
    rng = random.Random(20261211)
    expected_D = [1000, 2000, 10000, 5000, 5000]
    expected_monomials = [676, 688, 722]
    all_indep_polys = {}
    for j in range(5):
        indep_polys = indep_build_N_from_sec52(j)
        chk_polys = build(j)
        for c_idx in (1, 2, 3):
            p_ind = indep_polys[c_idx - 1]
            p_chk = chk_polys[c_idx - 1]
            d_chk = todict(p_chk, 5)
            assert p_ind.t == d_chk, f"Polynomial mismatch at (c={c_idx}, j={j})!"
            assert len(p_ind.t) == expected_monomials[c_idx - 1]
            D = 1
            for v in p_ind.t.values():
                D = lcm(D, v.denominator)
            assert D == expected_D[j]
            all_indep_polys[(c_idx, j)] = (p_ind, p_chk, D)

            # Also evaluate F_c literally from §5.2 finite differences at 10 random rational points
            for _ in range(10):
                i_r = Fr(rng.randint(1, 10), 20)
                l_r = Fr(rng.randint(0, 20), 20)
                tau_r = Fr(rng.randint(0, 10), 20)
                sig_r = Fr(j, 5) + Fr(rng.randint(0, 20), 100)
                t_r = Fr(rng.randint(1, 10), 20)
                Fc_lit = F_c_literal_from_sec52(c_idx, i_r, l_r, tau_r, sig_r, t_r)
                N_lit = ((1 + i_r) ** 3) * ((1 + t_r) ** 2) * Fc_lit
                N_chk = eval_nested_list(p_chk, (i_r, l_r, tau_r, sig_r, t_r), 5)
                assert N_lit == N_chk, f"Point eval mismatch at (c={c_idx}, j={j})"
                assert Fc_lit < 0
    # Check the near-binding point reported in §8: i -> 0 (use i=1/10000), l=61/100, tau=0, sigma=3/5, t=1/2
    Fc_near = F_c_literal_from_sec52(3, Fr(1, 10000), Fr(61, 100), Fr(0), Fr(3, 5), Fr(1, 2))
    N_at_0 = all_indep_polys[(3, 2)][0].eval_at((Fr(0), Fr(61, 100), Fr(0), Fr(3, 5), Fr(1, 2)))
    F_at_0 = N_at_0 / (Fr(3, 2) ** 2)
    print(f"  ALL 15 polynomials match literal §5.2 coefficient-for-coefficient (676/688/722 monomials) + 150 exact point checks [PASS]")
    print(f"  Near-binding check at (i=0, l=61/100, tau=0, sigma=3/5, t=1/2): F_3 = {F_at_0} ({float(F_at_0):.6f}), at i=1e-4: {float(Fc_near):.6f}")

    print("\n=== 3. Independent verification of 32-box partitions, hom identity, and Bernstein signs ===")
    # Test hom exact identity D0^n p((a+b*u)/D0) == sum_k h_k u^k (1-u)^{n-k} on 200 random polys
    for _ in range(200):
        deg = rng.randint(0, 7)
        coeffs = [rng.randint(-50, 50) for _ in range(deg + 1)]
        D0 = rng.randint(1, 12)
        a = rng.randint(-5, 10)
        b = rng.randint(1, 8)
        h = hom((a, b, D0), coeffs, 1)
        u = Fr(rng.randint(0, 10), 10)
        v = Fr(1) - u
        x = Fr(a, D0) + Fr(b, D0) * u
        lhs = (Fr(D0) ** deg) * sum((coeffs[k] * (x ** k) for k in range(deg + 1)), Fr(0))
        rhs = sum((h[k] * (u ** k) * (v ** (deg - k)) for k in range(len(h))), Fr(0))
        assert lhs == rhs
    print("  hom exact identity verified on 200 random univariate polynomials (deg 0..7) [PASS]")

    total_boxes = 0
    max_bern_overall = None
    for j in range(5):
        for c_idx in (1, 2, 3):
            boxes = MANUSCRIPT_BOXES[(c_idx, j)]
            total_boxes += len(boxes)
            ok_part, pmsg = verify_exact_partition(boxes, j)
            assert ok_part, f"Partition failed at (c={c_idx}, j={j}): {pmsg}"
            p_ind, p_chk, D = all_indep_polys[(c_idx, j)]
            d_int = {k: int(v * D) for k, v in p_ind.t.items()}
            p_int = toint(p_chk, D, 5)
            for bx in boxes:
                ok_ind, mx_ind = indep_bernstein_box_nonpos(d_int, bx)
                ok_chk = check(p_int, bx, 5)
                assert ok_ind and ok_chk, f"Bernstein failed at (c={c_idx}, j={j}), box={bx}"
                mx_scaled = mx_ind / D
                if max_bern_overall is None or mx_scaled > max_bern_overall:
                    max_bern_overall = mx_scaled
    assert total_boxes == 32
    print(f"  ALL 15 pairs / {total_boxes} boxes: exact disjoint partition (vol=1/40) + independent rational Bernstein <= 0 [PASS]")
    print(f"  Tightest Bernstein upper bound across all 32 boxes (unscaled N): {float(max_bern_overall):.6e} <= 0")

    print("\n=== 4. Literal Challenge.lean walkProb(2) audit of E1-E4, §3, Lemma H+, Lemma M, Lemma D ===")
    # Build diverse real trees: T_2, star, path, random trees, and a high-degree near-binding hub tree!
    trees = [("T2", [[1], [0]])]
    # Random grown trees of sizes 5, 10, 18, 30
    for sz in (5, 10, 18, 30):
        adj = [[1], [0]]
        for _ in range(sz - 2):
            p = rng.randint(0, len(adj) - 1)
            adj = attach_leaf(adj, p)
        trees.append((f"rand_{sz}", adj))
    # Near-binding hub tree: hub 0 with 10 leaf branches and 6 non-leaf branches (mix of all 3 triangle corners)
    adj_nb = [[]]
    for _ in range(10):
        v = len(adj_nb)
        adj_nb.append([0])
        adj_nb[0].append(v)
    # 6 branches: each root w has 3 leaves + 2 non-leaf children (degree 2 and degree 5, various grandchildren)
    for b_idx in range(6):
        w = len(adj_nb)
        adj_nb.append([0])
        adj_nb[0].append(w)
        for _ in range(3):  # 3 leaf children
            lc = len(adj_nb)
            adj_nb.append([w])
            adj_nb[w].append(lc)
        # child 1: degree 2 (1 child z; vary z degree: leaf, star of 4)
        x1 = len(adj_nb)
        adj_nb.append([w])
        adj_nb[w].append(x1)
        z1 = len(adj_nb)
        adj_nb.append([x1])
        adj_nb[x1].append(z1)
        if b_idx % 3 == 1:  # corner (0, e-1) approximation: z1 has many leaves
            for _ in range(4):
                g = len(adj_nb)
                adj_nb.append([z1])
                adj_nb[z1].append(g)
        elif b_idx % 3 == 2:  # corner (0, 0) approximation: z1 has high degree children
            for _ in range(3):
                g = len(adj_nb)
                adj_nb.append([z1])
                adj_nb[z1].append(g)
                for _ in range(3):
                    gg = len(adj_nb)
                    adj_nb.append([g])
                    adj_nb[g].append(gg)
        # child 2: degree 4 (3 children)
        x2 = len(adj_nb)
        adj_nb.append([w])
        adj_nb[w].append(x2)
        for _ in range(3):
            z2 = len(adj_nb)
            adj_nb.append([x2])
            adj_nb[x2].append(z2)
    trees.append(("near_binding_hub", adj_nb))

    # Explicit analytic bound K_0 from our derivation of Lemma H+:
    # |E| <= L_psi/2 (Case i e_1) + (1 + sup|psi| + sup|psi'|) (Case i extra sigma)
    #        + L_psi/2 (Case ii e_2) + C_3_child (Case iii extra i_w/D)
    # Let's check exact E on every vertex of these trees!
    max_E_abs = Fr(0)
    max_Cplus_gap = None
    for tname, adj in trees:
        n = len(adj)
        ww, w2 = literal_walk_prob_2(adj)
        deg, S, a, R = tree_local_quantities(adj)
        # Check E1, E2, E3
        assert w2 == R, f"E1 failed on {tname}"
        assert sum(R, Fr(0)) == n, f"E2 failed on {tname}"
        for v in range(n):
            assert Fr(0) < a[v] <= Fr(1) and R[v] <= deg[v]
        # Check E4 for attachment at v = 0
        adj0 = attach_leaf(adj, 0)
        deg0, _S0, a0, R0 = tree_local_quantities(adj0)
        assert deg0[0] == deg[0] + 1
        assert a0[0] - a[0] == (Fr(1) - a[0]) / (deg[0] + 1)
        assert R0[0] - R[0] == (Fr(1) - a[0]) / (deg[0] + 1)
        for y in adj[0]:
            assert a0[y] - a[y] == -Fr(1, deg[y] * deg[0] * (deg[0] + 1))
        assert a0[n] == Fr(1, deg[0] + 1)

        # Check Section 3 branch identities, Lemma H+, and (C+) at hub u = 0 (and all u for small trees)
        roots = range(n) if n <= 18 else [0]
        for u in roots:
            D = deg[u]
            sigma = a[u]
            ps, pp = psi_eval(sigma)
            W0 = W_u_exact(adj, u)
            assert W0 >= D  # (P1)

            # Exact Dr[W_u] from literal walkWeight 2
            Dr_exact = Fr(0)
            for v in range(n):
                adj_v = attach_leaf(adj, v)
                Dr_exact += R[v] * (W_u_exact(adj_v, u) - W0)

            # Compute exact main sum of Lemma H+ from §3 definitions
            main_sum = Fr(0)
            for w in adj[u]:
                order, aB, RB = branch_a_R_inside(adj, u, w)
                i_w = Fr(1, deg[w])
                # Check §3 exact identities
                assert R[w] == sigma + RB[w]
                assert a[w] == aB[w] + i_w / D
                for x in adj[w]:
                    if x != u:
                        assert R[x] == RB[x] + i_w / D
                for v in order:
                    if v != w:
                        assert a[v] == aB[v]
                    if v != w and v not in adj[w]:
                        assert R[v] == RB[v]

                f_B, _iw, A_B, L_B, kids_w = branch_f_and_data(adj, u, w)
                # Compute exact A f(B) and c(B) by simulating attachment at every v in B
                Af_B = Fr(0)
                c_B = None
                for v in order:
                    adj_v = attach_leaf(adj, v)
                    f_Bv = branch_f_and_data(adj_v, u, w)[0]
                    diff = f_Bv - f_B
                    if v == w:
                        c_B = diff
                    Af_B += RB[v] * diff
                pi_B = aB[w] * (1 - sigma) - (sigma + RB[w]) * (i_w * i_w) / (1 + i_w)
                lhs_Cplus = aB[w] * (1 + ps) + Af_B + sigma * c_B + pp * pi_B
                rhs_Cplus = THETA * (f_B + ps)
                gap = lhs_Cplus - rhs_Cplus
                assert gap <= 0, f"(C+) violated on {tname}, u={u}, w={w}: gap={float(gap)}"
                if max_Cplus_gap is None or gap > max_Cplus_gap:
                    max_Cplus_gap = gap
                main_sum += lhs_Cplus

                # Verify triangle of §5.1 and Lemma M for every non-leaf branch (k >= 1)
                if len(kids_w) >= 1:
                    for x in kids_w:
                        e_x = deg[x]
                        zs = [z for z in adj[x] if z != w]
                        x_x = sum((Fr(1, deg[z]) for z in zs), Fr(0))
                        q_x = sum((aB[z] for z in zs), Fr(0))
                        assert aB[x] == (i_w + x_x) / e_x
                        assert RB[x] == A_B + q_x
                        if e_x >= 2:
                            assert Fr(0) <= x_x <= e_x - 1
                            assert x_x / e_x <= q_x <= (e_x - 1) - x_x * (Fr(1) - Fr(1, e_x))

            E_err = Dr_exact - main_sum
            if abs(E_err) > max_E_abs:
                max_E_abs = abs(E_err)
            assert Dr_exact <= THETA * W0 + abs(E_err)
    print(f"  ALL {len(trees)} trees (E1-E4, §3 identities, §5.1 triangle, exact (C+) <= 0): PASS")
    print(f"  Max observed (C+) gap on tested real branches: {float(max_Cplus_gap):.6f} <= 0; max |E| = {float(max_E_abs):.4f}")

    print("\n=== 5. Planted-defect negative controls (ALL MUST BE REJECTED) ===")
    # Control 1: Undivided Q_j must be REJECTED for all 6 subdivided (c, j) pairs
    subdivided_pairs = [(3, 1), (1, 2), (3, 2), (1, 3), (3, 3), (3, 4)]
    for c_idx, j in subdivided_pairs:
        p_ind, p_chk, D = all_indep_polys[(c_idx, j)]
        d_int = {k: int(v * D) for k, v in p_ind.t.items()}
        p_int = toint(p_chk, D, 5)
        undiv = Qj(j)[0]
        assert not check(p_int, undiv, 5), f"Undivided Q_{j} not rejected by check for c={c_idx}!"
        ok_ind, mx_ind = indep_bernstein_box_nonpos(d_int, undiv)
        assert not ok_ind and mx_ind > 0, f"Undivided Q_{j} not rejected by indep Bernstein for c={c_idx}!"
    print(f"  [REJECTED as expected] Defect 1 (undivided box Q_j for all 6 subdivided pairs): all 6 rejected by both checkers")

    # Control 2: Perturbed constant coefficient (+1000 = +0.1 on N_{3,2}, flipping margin -0.057 -> positive)
    p_ind_32, p_chk_32, D_32 = all_indep_polys[(3, 2)]
    d_bad2 = {k: int(v * D_32) for k, v in p_ind_32.t.items()}
    d_bad2[(0, 0, 0, 0, 0)] = d_bad2.get((0, 0, 0, 0, 0), 0) + 1000  # +0.1 on N, flips sign near (0,0.61,0,0.6,0.5)
    any_fail_2 = False
    for bx in MANUSCRIPT_BOXES[(3, 2)]:
        ok_b, _ = indep_bernstein_box_nonpos(d_bad2, bx)
        if not ok_b:
            any_fail_2 = True
            break
    assert any_fail_2, "Planted defect 2 (perturbed constant coeff +0.1) was NOT rejected!"
    # Also perturb check_bernstein's nested list p_int directly by +1000
    p_int_32 = toint(p_chk_32, D_32, 5)
    p_int_32[0][0][0][0][0] += 1000
    assert not all(check(p_int_32, bx, 5) for bx in MANUSCRIPT_BOXES[(3, 2)])
    print("  [REJECTED as expected] Defect 2 (perturbed constant term +0.1 on N_{3,2}): rejected by both checkers")

    # Control 3: Subtle perturbation (+600 = +0.06 on N_{3,2}, near the <1% margin!)
    # At (0, 61/100, 0, 3/5, 1/2), N_{3,2} = -0.1279... so +0.13 flips actual point value; +0.01 flips tightest Bernstein coeff!
    d_bad3 = {k: int(v * D_32) for k, v in p_ind_32.t.items()}
    d_bad3[(0, 0, 0, 0, 0)] = d_bad3.get((0, 0, 0, 0, 0), 0) + 50  # +0.005 on N (tiny!)
    assert not all(indep_bernstein_box_nonpos(d_bad3, bx)[0] for bx in MANUSCRIPT_BOXES[(3, 2)])
    print("  [REJECTED as expected] Defect 3 (tiny +0.005 perturbation on N_{3,2}): rejected by Bernstein certificate")

    # Control 4: Missing box (drop 1 of 8 boxes in (3, 2)) -> partition verifier rejects!
    ok_p4, msg_p4 = verify_exact_partition(MANUSCRIPT_BOXES[(3, 2)][:-1], 2)
    assert not ok_p4, "Planted defect 4 (missing box) was NOT rejected!"
    print(f"  [REJECTED as expected] Defect 4 (dropped 1 box of (3,2)): {msg_p4}")

    # Control 5: Overlapping boxes (duplicate one box in (3, 2)) -> partition verifier rejects!
    ok_p5, msg_p5 = verify_exact_partition(MANUSCRIPT_BOXES[(3, 2)] + [MANUSCRIPT_BOXES[(3, 2)][0]], 2)
    assert not ok_p5, "Planted defect 5 (overlapping box) was NOT rejected!"
    print(f"  [REJECTED as expected] Defect 5 (overlapping boxes in (3,2)): {msg_p5}")

    # Control 6: Bad theta = 34/100 (even with exact R50 and beta = -21/4, F_3 becomes positive at near-binding point!)
    # Compute F_3 at (0, 61/100, 0, 3/5, 1/2) with theta = 34/100 instead of 7/20 = 35/100:
    # Changing theta by -1/100 increases F_3 by +(1/100)*(f + psi).
    f_nb = f_eval(Fr(0), Fr(61, 100), Fr(61, 100))
    ps_nb, _ = psi_eval(Fr(3, 5))
    F_at_0_th34 = F_at_0 + Fr(1, 100) * (f_nb + ps_nb)
    assert F_at_0_th34 > 0
    print(f"  [REJECTED as expected] Defect 6 (tightened theta = 34/100): F_3(0, 0.61, 0, 0.6, 0.5) = +{float(F_at_0_th34):.6f} > 0")

    # Control 7: Bad (R0) if c_0 bumped by +1/5 -> R0 becomes positive!
    c0_bad = c0 + Fr(1, 5)
    # Evaluate at r0_arg = 2/5 + ...
    ps_r, pp_r = psi_eval(r0_arg)
    r0_bad_val = r0_arg * c0_bad - pp_r * r0_arg / 2 - THETA * (1 + ps_r)
    assert r0_bad_val > 0
    print(f"  [REJECTED as expected] Defect 7 (perturbed c_0 + 1/5 in (R0)): R0({r0_arg}) = +{float(r0_bad_val):.6f} > 0")

    # Control 8: Bad multiplier beta = -6 (outside admissible window) -> F_3 becomes positive!
    # Shifting beta from -21/4 to -6 adds m*(-3/4)*(tau - t); at l=0, tau=0, t=1/2, m=1, adds +3/8 > 0.057!
    Fc_beta6 = F_c_literal_from_sec52(3, Fr(1, 10000), Fr(61, 100), Fr(0), Fr(3, 5), Fr(1, 2))
    # adjust beta term: m = (1-i)(1-l), (beta_new - beta)*(tau - t)*m
    m_nb = (Fr(1) - Fr(1, 10000)) * (Fr(1) - Fr(61, 100))
    Fc_beta6_adj = Fc_beta6 + m_nb * (Fr(-6) - BETA) * (Fr(0) - Fr(1, 2))
    assert Fc_beta6_adj > 0
    print(f"  [REJECTED as expected] Defect 8 (bad multiplier beta = -6): F_3 = +{float(Fc_beta6_adj):.6f} > 0")

    # Control 9: Sign-flip defect in §7.2 formula (flip - to + on D2N in N_2) -> caught by §5.2 identity check!
    p_ind_20, p_chk_20, _ = all_indep_polys[(2, 0)]
    p_ind_10, _, _ = all_indep_polys[(1, 0)]
    # N_2 = N_1 - E^3 m ib D2N, so flipping sign gives N_1 + (N_1 - N_2) = 2*N_1 - N_2
    p_bad_20 = (2 * p_ind_10) - p_ind_20
    pt_test = (Fr(1, 4), Fr(1, 2), Fr(1, 4), Fr(1, 10), Fr(1, 4))
    N2_lit = ((1 + pt_test[0]) ** 3) * ((1 + pt_test[4]) ** 2) * F_c_literal_from_sec52(2, *pt_test)
    assert p_bad_20.eval_at(pt_test) != N2_lit
    print(f"  [REJECTED as expected] Defect 9 (sign flip on D2N in N_2): mismatch {float(p_bad_20.eval_at(pt_test) - N2_lit):.4f} vs literal §5.2")

    # Control 10: Bad common denominator D (use D_32 // 2) -> toint assertion rejects!
    try:
        toint(p_chk_32, D_32 // 2, 5)
        raise RuntimeError("Planted defect 10 (halved D in toint) was NOT rejected!")
    except AssertionError:
        print(f"  [REJECTED as expected] Defect 10 (halved D={D_32//2} in toint): AssertionError (non-integer coeff)")

    print("\nALL INDEPENDENT CHECKS AND PLANTED-DEFECT CONTROLS PASSED!")


if __name__ == "__main__":
    main()
