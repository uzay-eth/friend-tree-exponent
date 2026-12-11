"""Independent exact-arithmetic audit and planted-defect suite for Target A (q8-k11).

Checks:
1. Independent explicit vertex-level (non-compressed) computation of K^i, e_{2i}, S(B), r0_x, I_x, rho_x
   against check_certificate.py's multiplicity-tree data(t) and variants(t).
2. Exact Challenge.lean walkProb(11) audit of Lemma 1 (last-exit decomposition and bounds i-iii),
   Lemma 2 (drift with 61*eps*G*C error term, including negative g_B(x) and C=0), and Lemma 3's
   leaf-bounce bound q_v >= L(L/D)^5 >= D - 6C.
3. Independent exact-arithmetic check of the degree-only envelope (G) (two-step bound e_{2p+2} <= u_p,
   monotonicity 0 < G_2 <= ... <= G_J = 5/beta0, and exact Bernstein/de Casteljau certification of all
   398 rows for A and 38 rows for B/C).
4. Independent verification of (SUP) for all states in E (Certificates A, B, C), off-E frontier states
   (including off-E states transitioning INTO E, conveyor trees, huge stars, j >= J), and Section 6 /
   Lemma 3 explicit constants.
5. Planted-defect negative controls that must be rejected loudly.
"""

from fractions import Fraction as Fr
from math import comb
import hashlib
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)


# ---------------------------------------------------------------------------
# Load check_certificate helpers WITHOUT triggering its top-level print run
# ---------------------------------------------------------------------------
def load_checker_namespace():
    src_path = os.path.join(HERE, "check_certificate.py")
    with open(src_path, "r", encoding="utf-8") as f:
        lines = f.readlines()
    # Keep everything up to the top-level certificate(...) calls
    body = "".join(line for line in lines if not line.startswith("certificate("))
    ns = {}
    exec(compile(body, src_path, "exec"), ns)
    return ns


# ---------------------------------------------------------------------------
# 1. Independent explicit vertex-level branch representation & killed walk
# ---------------------------------------------------------------------------
def unpack_mult_tree(t):
    """Unpack canonical multiplicity tree t into explicit vertex adjacency list.
    Returns (adj, root=0, vertex_to_class, class_sizes) where vertex_to_class maps
    each explicit vertex to its preorder class index in struct(t).
    """
    adj = [[]]
    v_class = [0]
    class_counter = [0]

    def assign_classes(node):
        # Return tree of (class_id, [(child_node, mult, child_class_tree), ...])
        cid = class_counter[0]
        class_counter[0] += 1
        ch_info = []
        for c, m in node:
            ch_info.append((c, m, assign_classes(c)))
        return cid, ch_info

    ctree = assign_classes(t)
    num_classes = class_counter[0]
    class_sizes = [0] * num_classes
    class_sizes[0] = 1

    def expand(parent_v, ch_info):
        for _c, m, (cid, sub_ch) in ch_info:
            for _ in range(m):
                v = len(adj)
                adj.append([parent_v])
                adj[parent_v].append(v)
                v_class.append(cid)
                class_sizes[cid] += 1
                expand(v, sub_ch)

    expand(0, ctree[1])
    return adj, v_class, class_sizes


def canonicalize_explicit_branch(adj, u, parent):
    """Compute canonical multiplicity tuple for rooted tree (adj, u)."""
    counts = {}
    for w in adj[u]:
        if w == parent:
            continue
        ct = canonicalize_explicit_branch(adj, w, u)
        counts[ct] = counts.get(ct, 0) + 1
    return tuple(sorted(counts.items()))


def explicit_branch_walk_data(adj):
    """Compute S(B), e_{2i}, r0_v, I_v, rho_v directly on explicit vertices (root=0).
    Root degree in full tree is len(adj[0]) + 1 (edge to hub v); all other vertices have
    full-tree degree len(adj[x]).
    """
    n = len(adj)
    deg = [len(adj[x]) + (1 if x == 0 else 0) for x in range(n)]
    assert deg[0] >= 2

    # Build explicit killed transition matrix K[w][x] = 1_{w~x} / deg[w]
    # Propagate forward mass from unit start at every vertex (for r0 and direct first-exit e_s)
    # and backward f = 1/deg (for (K^i f)(x)), and forward from e_0 (for K^i(y, x)).
    f = [Fr(1, deg[x]) for x in range(n)]
    Kf = [f[:]]  # Kf[i][x] = (K^i f)(x)
    for _ in range(11):
        prev = Kf[-1]
        nxt = [sum((prev[w] for w in adj[x]), Fr(0)) / deg[x] for x in range(n)]
        Kf.append(nxt)

    # Forward from uniform mass 1 at each vertex in B: mass[i][x] = sum_{w in B} K^i(w, x)
    mass = [[Fr(1)] * n]
    for _ in range(11):
        prev = mass[-1]
        nxt = [Fr(0)] * n
        for w in range(n):
            share = prev[w] / deg[w]
            for x in adj[w]:
                nxt[x] += share
        mass.append(nxt)

    # Check killed reversibility directly: mass[i][x] == deg[x] * Kf[i][x]
    for i in range(12):
        for x in range(n):
            assert mass[i][x] == deg[x] * Kf[i][x], f"Killed reversibility failed at i={i}, x={x}"

    # First-exit masses e_s for s = 2, 4, 6, 8, 10, 12:
    # mass[s-1][0] / deg[0] == (K^{s-1} f)(0)
    e = {}
    for s in (2, 4, 6, 8, 10, 12):
        e_from_mass = mass[s - 1][0] / deg[0]
        e_from_f = Kf[s - 1][0]
        assert e_from_mass == e_from_f
        assert Fr(0) <= e_from_f <= Fr(1)
        e[s] = e_from_f

    S = e[2] + e[4] + e[6] + e[8] + e[10]
    r0 = [mass[11][x] for x in range(n)]
    for x in range(n):
        assert r0[x] == deg[x] * Kf[11][x]

    # Forward killed walk from root y=0: row[i][x] = K^i(0, x)
    row = [[Fr(1) if x == 0 else Fr(0) for x in range(n)]]
    for _ in range(11):
        prev = row[-1]
        nxt = [Fr(0)] * n
        for w in range(n):
            if prev[w] != 0:
                share = prev[w] / deg[w]
                for x in adj[w]:
                    nxt[x] += share
        row.append(nxt)

    # Parity: I_0 = 0
    for i in (1, 3, 5, 7, 9):
        assert row[i][0] == 0

    I = [sum((row[i][x] for i in (1, 3, 5, 7, 9)), Fr(0)) for x in range(n)]
    rho = [r0[x] + I[x] for x in range(n)]
    return S, e, r0, I, rho, row, deg


# ---------------------------------------------------------------------------
# 2. Literal Challenge.lean walkProb & full-tree Lemma 1 / Lemma 2 audit
# ---------------------------------------------------------------------------
def full_tree_walk_probs(adj, max_k=11):
    """Literal Challenge.lean walkProb: P[k][v][u] = walkProb t k v u."""
    n = len(adj)
    deg = [len(adj[x]) for x in range(n)]
    # Instead of storing full n x n x 12, store mass[k][u] = sum_v P^k(v, u)
    # and also verify exactness against full P^k for small n.
    mass = [[Fr(1)] * n]
    for _ in range(max_k):
        prev = mass[-1]
        nxt = [Fr(0)] * n
        for w in range(n):
            share = prev[w] / deg[w]
            for u in adj[w]:
                nxt[u] += share
        mass.append(nxt)
    return mass, deg


def build_full_tree_from_hub_and_branches(L_leaves, branch_tuples):
    """Build full tree with hub v=0, L_leaves leaf neighbors, and branches from canonical tuples."""
    adj = [[]]
    for _ in range(L_leaves):
        leaf = len(adj)
        adj.append([0])
        adj[0].append(leaf)
    branch_maps = []  # list of (branch_tuple, branch_adj, local_to_global)
    for bt in branch_tuples:
        badj, _, _ = unpack_mult_tree(bt)
        offset = len(adj)
        for _ in range(len(badj)):
            adj.append([])
        for u in range(len(badj)):
            for w in badj[u]:
                adj[offset + u].append(offset + w)
        # connect hub 0 to branch root offset+0
        adj[0].append(offset)
        adj[offset].append(0)
        branch_maps.append((bt, badj, [offset + i for i in range(len(badj))]))
    return adj, branch_maps


def extract_G_and_val(ns, BETA, J, THRden):
    """Run the exact G and E / val construction using checker logic, returning (G, E, val)."""
    Fr_ = Fr
    ceilq = ns["ceilq"]
    polyadd = ns["polyadd"]
    polymul = ns["polymul"]
    bern_nonpos = ns["bern_nonpos"]
    data = ns["data"]
    variants = ns["variants"]

    G = {J: Fr_(5) / BETA}
    for j in range(J - 1, 1, -1):
        t = Fr_(j - 1, j)
        e0 = (4 * t + (j - 1) * G[j + 1]) / (BETA + j - 1)
        e1 = (sum(t ** i for i in range(1, 6)) + j * t ** 6 * G[j + 1]) / (BETA + j * t ** 6)
        g = ceilq(max(e0, e1), 10 ** 9) + Fr_(1, 10 ** 9)
        while True:
            s = G[j + 1] - g
            u = [[Fr_(0), Fr_(1)]]
            for _ in range(5):
                u.append(polyadd([t, Fr_(-1)], polymul([Fr_(0), Fr_(1)], u[-1])))
            P = [Fr_(0)]
            for p in range(5):
                P = polyadd(P, u[p])
            P = polyadd(P, [x * j * s for x in u[5]])
            P = polyadd(P, [-BETA * g])
            if s >= 0 and bern_nonpos(P, t):
                break
            g += Fr_(1, 10 ** 6)
        G[j] = g

    B0 = (((), 1),)
    SC = 1 << 40
    thr = SC // THRden
    levels = {2: {B0: SC}}
    E = []
    s = 2
    while levels:
        cur = levels.pop(s, {})
        for t, w in cur.items():
            if w < thr:
                continue
            S, rho = data(t)
            den = BETA + sum(rho)
            E.append((s, t))
            for x, tv in enumerate(variants(t)):
                q = w * rho[x] / den
                nxt_lvl = levels.setdefault(s + 1, {})
                nxt_lvl[tv] = nxt_lvl.get(tv, 0) + q.numerator // q.denominator
        s += 1

    val = {}
    for _s, t in sorted(E, key=lambda z: -z[0]):
        S, rho = data(t)
        num = S
        for x, tv in enumerate(variants(t)):
            u = val.get(tv)
            if u is None:
                u = G[min(1 + sum(m for _c, m in tv), J)]
            num += rho[x] * u
        v = ceilq(num / (BETA + sum(rho)), 1 << 60)
        val[t] = v
    return G, E, val


# ---------------------------------------------------------------------------
# 3. Independent polynomial & Bernstein checker (from scratch)
# ---------------------------------------------------------------------------
def indep_row_poly_coeffs(j, g_curr, g_next, beta0):
    """Build exact monomial coefficients of P_j(a) = u_0+...+u_4 + j*s_j*u_5 - beta0*g_curr."""
    t = Fr(j - 1, j)
    s = g_next - g_curr

    def mul_a(poly):
        return [Fr(0)] + poly

    def add(p, q):
        L = max(len(p), len(q))
        return [(p[i] if i < len(p) else Fr(0)) + (q[i] if i < len(q) else Fr(0)) for i in range(L)]

    u = [[Fr(0), Fr(1)]]  # u_0(a) = a
    for _ in range(5):
        u.append(add([t, Fr(-1)], mul_a(u[-1])))
    P = [Fr(0)]
    for p in range(5):
        P = add(P, u[p])
    P = add(P, [c * j * s for c in u[5]])
    P = add(P, [-beta0 * g_curr])
    return P


def indep_eval_poly(coeffs, a):
    acc = Fr(0)
    for c in reversed(coeffs):
        acc = acc * a + c
    return acc


def indep_bernstein_nonpos_on_0T(coeffs, T, max_depth=40):
    """Independent Bernstein conversion + exact de Casteljau certificate of P(a) <= 0 on [0, T]."""
    deg = len(coeffs) - 1
    # Rescale Q(x) = P(T x) = sum_{k=0}^deg q_k x^k
    q = [coeffs[k] * (T ** k) for k in range(deg + 1)]
    # Convert to Bernstein basis on [0, 1]
    b = [
        sum((Fr(comb(i, k), comb(deg, k)) * q[k] for k in range(i + 1)), Fr(0))
        for i in range(deg + 1)
    ]
    # Sanity check: exact Bernstein evaluation matches Q(x) at x = 3/7
    x_test = Fr(3, 7)
    val_bern = sum(
        (b[i] * comb(deg, i) * (x_test ** i) * ((1 - x_test) ** (deg - i)) for i in range(deg + 1)),
        Fr(0),
    )
    assert val_bern == indep_eval_poly(coeffs, T * x_test)

    max_used_depth = [0]

    def prove(ctrl, depth):
        if depth > max_used_depth[0]:
            max_used_depth[0] = depth
        if max(ctrl) <= 0:
            return True
        if ctrl[0] > 0 or ctrl[-1] > 0 or depth >= max_depth:
            return False
        # de Casteljau midpoint split
        tri = [ctrl[:]]
        for _ in range(deg):
            prev = tri[-1]
            tri.append([(prev[i] + prev[i + 1]) / 2 for i in range(len(prev) - 1)])
        left = [tri[r][0] for r in range(deg + 1)]
        right = [tri[deg - r][r] for r in range(deg + 1)]
        return prove(left, depth + 1) and prove(right, depth + 1)

    ok = prove(b, 0)
    return ok, max_used_depth[0]


def verify_G_table_independent(G, J, beta0):
    """Independently verify monotonicity, positivity, cap, and every row P_j <= 0 on [0, (j-1)/j]."""
    if G[J] != Fr(5) / beta0:
        return False, f"G[J] != 5/beta0: {G[J]} vs {Fr(5)/beta0}"
    if not (Fr(0) < beta0 < Fr(1)):
        return False, f"beta0 not in (0,1): {beta0}"
    max_depth = 0
    for j in range(J - 1, 1, -1):
        if G[j] < 0:
            return False, f"G[{j}] < 0"
        if G[j] > G[j + 1]:
            return False, f"G non-monotone at j={j}: {G[j]} > {G[j+1]}"
        P = indep_row_poly_coeffs(j, G[j], G[j + 1], beta0)
        ok, d = indep_bernstein_nonpos_on_0T(P, Fr(j - 1, j))
        if not ok:
            return False, f"Row j={j} failed Bernstein nonpositivity"
        if d > max_depth:
            max_depth = d
    return True, f"All {J - 2} rows verified (max de Casteljau depth={max_depth})"


def ubar_lookup(t, val, G, J):
    if t in val:
        return val[t]
    j = 1 + sum(m for _c, m in t)
    return G[min(j, J)]


def verify_sup_on_branch_explicit(t, val, G, J, beta0):
    """Verify (SUP) at the EXPLICIT vertex level (no multiplicity compression)."""
    adj, v_class, class_sizes = unpack_mult_tree(t)
    S, e, r0, I, rho, _row, deg = explicit_branch_walk_data(adj)
    u_B = ubar_lookup(t, val, G, J)
    lhs = S
    n = len(adj)
    for x in range(n):
        # Attach a leaf to explicit vertex x
        adj_new = [nbrs[:] for nbrs in adj]
        new_v = len(adj_new)
        adj_new.append([x])
        adj_new[x].append(new_v)
        t_new = canonicalize_explicit_branch(adj_new, 0, -1)
        u_Bx = ubar_lookup(t_new, val, G, J)
        lhs += rho[x] * (u_Bx - u_B)
    rhs = beta0 * u_B
    return lhs <= rhs, rhs - lhs, S, e, r0, I, rho, deg


# ---------------------------------------------------------------------------
# Main audit suite
# ---------------------------------------------------------------------------
def main():
    ns = load_checker_namespace()
    data = ns["data"]
    variants = ns["variants"]

    print("=== 1. Building Certificates A, B, C and checking exact denominators ===")
    certs = {}
    for label, BETA, J, THRden in [
        ("A", Fr(97, 100), 400, 10000),
        ("B", Fr(99, 100), 40, 3000),
        ("C", Fr(99, 100), 40, 1000),
    ]:
        G, E, val = extract_G_and_val(ns, BETA, J, THRden)
        B0 = (((), 1),)
        u0 = val[B0]
        h = hashlib.sha256(repr(sorted(t for _, t in E)).encode()).hexdigest()
        # Check exact DP <= G on E and exact (SUP) on every state in E via compressed data
        min_dp_margin = min(G[min(1 + sum(m for _c, m in t), J)] - val[t] for _s, t in E)
        assert min_dp_margin >= 0
        assert u0 < 1
        certs[label] = (BETA, J, G, E, val)
        print(
            f"  Cert {label}: |E|={len(E)}, Ubar(B0)={u0.numerator}/{u0.denominator} "
            f"(den=2^{u0.denominator.bit_length()-1}, float={float(u0):.12f}), "
            f"min(G-DP)={float(min_dp_margin):.6f}, sha256={h[:16]}"
        )
        # Note the print bug on Cert C: check_certificate.py prints u0.numerator / 2^60 even when den=2^56!
        if label == "C":
            assert u0.denominator == (1 << 56), f"Unexpected denominator for C: {u0.denominator}"
            print("    [NOTE] Cert C Ubar(B0) exact denominator is 2^56 (reduced from 2^60); check_certificate.py line 115 prints hardcoded '/ 2^60'.")

    print("\n=== 2. Independent verification of ALL G-table rows (A: 398 rows, B/C: 38 rows) ===")
    for label in ("A", "B", "C"):
        BETA, J, G, E, val = certs[label]
        ok, msg = verify_G_table_independent(G, J, BETA)
        assert ok, f"Cert {label} G-table failed: {msg}"
        print(f"  Cert {label}: PASS - {msg}")

    print("\n=== 3. Explicit vertex-level verification vs multiplicity-tree data(t) & variants(t) ===")
    # Check ALL 245 states of Cert C up to 75 vertices, plus 60 states across Cert A (up to 60 vertices)
    BETA_C, J_C, G_C, E_C, val_C = certs["C"]
    checked_C = 0
    for _s, t in E_C:
        adj, v_class, class_sizes = unpack_mult_tree(t)
        assert len(adj) == _s
        S_exp, e_exp, r0_exp, I_exp, rho_exp, _row, deg = explicit_branch_walk_data(adj)
        S_chk, rho_chk = data(t)
        assert S_exp == S_chk, f"S mismatch on {t}"
        # Sum explicit rho_v per class
        n_cls = len(class_sizes)
        rho_cls = [Fr(0)] * n_cls
        for v, cid in enumerate(v_class):
            rho_cls[cid] += rho_exp[v]
        assert tuple(rho_cls) == rho_chk, f"rho mismatch on {t}"

        # Also verify every single vertex attachment matches variants(t)[cid]
        vars_chk = variants(t)
        assert len(vars_chk) == n_cls
        for v in range(len(adj)):
            adj_new = [nbrs[:] for nbrs in adj]
            nv = len(adj_new)
            adj_new.append([v])
            adj_new[v].append(nv)
            t_new = canonicalize_explicit_branch(adj_new, 0, -1)
            assert t_new == vars_chk[v_class[v]], f"variants mismatch at v={v}"

        # Also verify the two-step degree-only envelope e_{2p+2} <= u_p and r0_y <= j*u_5!
        j = deg[0]
        t_param = Fr(j - 1, j)
        a_val = e_exp[2]
        assert a_val == sum((Fr(1, deg[z]) for z in adj[0]), Fr(0)) / j
        assert Fr(0) <= a_val <= t_param
        u_env = [a_val]
        for _ in range(5):
            u_env.append(t_param - a_val + a_val * u_env[-1])
        for p in range(6):
            assert e_exp[2 * p + 2] <= u_env[p], f"Envelope failed at p={p}"
        assert r0_exp[0] <= j * u_env[5]
        checked_C += 1
    print(f"  Cert C: ALL {checked_C} states verified at explicit vertex level (S, rho, variants, two-step envelope).")

    # Also check diverse states of Cert A including the largest 254-vertex tree explicitly!
    BETA_A, J_A, G_A, E_A, val_A = certs["A"]
    sample_A = [t for s, t in E_A if s <= 35]
    sample_A += [t for s, t in E_A if 40 <= s <= 80][:10]
    largest_A = max(E_A, key=lambda z: z[0])
    sample_A.append(largest_A[1])
    for t in sample_A:
        adj, v_class, class_sizes = unpack_mult_tree(t)
        S_exp, e_exp, r0_exp, I_exp, rho_exp, _row, deg = explicit_branch_walk_data(adj)
        S_chk, rho_chk = data(t)
        assert S_exp == S_chk
        rho_cls = [Fr(0)] * len(class_sizes)
        for v, cid in enumerate(v_class):
            rho_cls[cid] += rho_exp[v]
        assert tuple(rho_cls) == rho_chk
    print(f"  Cert A: {len(sample_A)} states (including max size {largest_A[0]} vertices) verified at explicit vertex level.")

    print("\n=== 4. Direct (SUP) check on E (all states) and off-E adversarial branches ===")
    # Check ALL states of E_A using compressed check (already equivalent to explicit by #3)
    for label in ("A", "B", "C"):
        BETA, J, G, E, val = certs[label]
        min_sup_margin = None
        for _s, t in E:
            S, rho = data(t)
            u_B = val[t]
            lhs = S + sum((rho[x] * (ubar_lookup(tv, val, G, J) - u_B) for x, tv in enumerate(variants(t))), Fr(0))
            rhs = BETA * u_B
            assert lhs <= rhs, f"(SUP) violated on E state in Cert {label}"
            m = rhs - lhs
            if min_sup_margin is None or m < min_sup_margin:
                min_sup_margin = m
        print(f"  Cert {label}: ALL {len(E)} states in E satisfy (SUP), min margin = {float(min_sup_margin):.3e}")

    # Find off-E states that transition INTO E (if any!) and check them explicitly!
    # Also construct adversarial off-E branches: deep paths (conveyors), large stars, high degree j >= J
    def make_path(length):
        t = ()
        for _ in range(length - 1):
            t = ((t, 1),)
        return t

    def make_star(leaves):
        return (((), leaves),)

    def make_broom(handle_len, star_leaves):
        t = make_star(star_leaves)
        for _ in range(handle_len):
            t = ((t, 1),)
        return t

    off_E_tests = [
        ("path_12", make_path(12)),
        ("path_25", make_path(25)),
        ("star_50", make_star(50)),
        ("star_405 (j>J_A)", make_star(405)),
        ("broom_3_30", make_broom(3, 30)),
        ("broom_5_20", make_broom(5, 20)),
        ("double_star_j42 (j>J_C)", ((make_star(10), 2), ((), 39))),
        ("mixed_deep_shallow", ((make_path(4), 2), (make_star(8), 2), ((), 3))),
    ]
    # Add frontier states of E_C (states tv = B+x with B in E_C and tv not in E_C)
    frontier_C = []
    seen_f = set()
    for _s, t in E_C:
        for tv in variants(t):
            if tv not in val_C and tv not in seen_f:
                seen_f.add(tv)
                frontier_C.append(tv)
    # Search for any B not in E_C that has some B+x in E_C!
    off_to_in_C = []
    for _s, t in E_C:
        # Remove one leaf from t to get a predecessor B; check if B not in E_C
        adj, _, _ = unpack_mult_tree(t)
        if len(adj) <= 2:
            continue
        for v in range(1, len(adj)):
            if len(adj[v]) == 1:
                # delete leaf v
                p = adj[v][0]
                adj2 = [[w for w in nbrs if w != v] for nbrs in adj]
                # keep vertex indices by rooting at 0 (v is disconnected, never reached)
                t_pred = canonicalize_explicit_branch(adj2, 0, -1)
                if t_pred not in val_C and len(t_pred) > 0:
                    off_to_in_C.append((t_pred, t))
                    break
        if len(off_to_in_C) >= 5:
            break

    print(f"  Found {len(off_to_in_C)} off-E states in Cert C that transition INTO E_C (testing Lemma 5 off-E -> in-E case!).")
    for idx, (t_pred, t_in) in enumerate(off_to_in_C):
        ok, margin, *_ = verify_sup_on_branch_explicit(t_pred, val_C, G_C, J_C, BETA_C)
        assert ok, f"Off-E -> In-E state {idx} failed (SUP)!"
        assert t_in in variants(t_pred)
    print(f"  PASS: All {len(off_to_in_C)} off-E -> in-E states satisfy (SUP) explicitly.")

    for name, bt in off_E_tests:
        # Check on Cert C (explicit) and Cert A (compressed for j=405, explicit for <=60 vertices)
        S_c, rho_c = data(bt)
        u_C = ubar_lookup(bt, val_C, G_C, J_C)
        lhs_C = S_c + sum((rho_c[x] * (ubar_lookup(tv, val_C, G_C, J_C) - u_C) for x, tv in enumerate(variants(bt))), Fr(0))
        assert lhs_C <= BETA_C * u_C, f"(SUP) failed on {name} for Cert C"
        u_A = ubar_lookup(bt, val_A, G_A, J_A)
        lhs_A = S_c + sum((rho_c[x] * (ubar_lookup(tv, val_A, G_A, J_A) - u_A) for x, tv in enumerate(variants(bt))), Fr(0))
        assert lhs_A <= BETA_A * u_A, f"(SUP) failed on {name} for Cert A"
    for bt in frontier_C[:40]:
        ok, margin, *_ = verify_sup_on_branch_explicit(bt, val_C, G_C, J_C, BETA_C)
        assert ok, "Frontier state failed (SUP)"
    print(f"  PASS: {len(off_E_tests)} adversarial off-E trees (both A and C) and 40 frontier states (explicit, C) satisfy (SUP).")

    print("\n=== 5. Full-tree Challenge.lean walkProb(11) audit of Lemmas 1, 2, 3 ===")
    theta_C = Fr(1) - val_C[(((), 1),)]
    Gmax_C = Fr(5) / BETA_C

    def h_C(bt):
        return theta_C + ubar_lookup(bt, val_C, G_C, J_C)

    # Check if negative g_B(x) actually occurs in Cert C!
    neg_g_examples = 0
    for _s, t in E_C:
        hB = h_C(t)
        for tv in variants(t):
            if h_C(tv) < hB:
                neg_g_examples += 1
    print(f"  [OBSERVATION] Cert C has {neg_g_examples} transitions with g_B(x) < 0 (confirming |g|<=G is genuinely needed in Lemma 2).")
    assert neg_g_examples > 0

    full_tree_configs = [
        ("T2 (C=0, L=1)", 1, []),
        ("Star_10 (C=0, L=9)", 9, []),
        ("Hub + 1 B0 (L=20)", 20, [(((), 1),)]),
        ("Hub + 2 mixed branches (L=50)", 50, [(((), 1),), make_path(4)]),
        ("Hub + 3 branches incl off-E & neg-g (L=100)", 100, [make_star(3), make_path(5), make_broom(2, 4)]),
        ("Hub + 4 branches (L=10, high C/D)", 10, [(((), 1),), make_star(2), make_path(3), ((make_star(2), 1), ((), 1))]),
        ("Hub + 2 branches (L=0, C=D)", 0, [(((), 1),), make_path(3)]),
    ]
    for name, L_cnt, brs in full_tree_configs:
        adj, bmaps = build_full_tree_from_hub_and_branches(L_cnt, brs)
        mass, deg = full_tree_walk_probs(adj, max_k=11)
        # For small trees (n <= 15), also cross-check against literal Challenge.lean walkProb(k, v, u)
        if len(adj) <= 15:
            n_t = len(adj)
            wp = [[Fr(1) if v == u else Fr(0) for u in range(n_t)] for v in range(n_t)]
            for step in range(1, 12):
                nwp = [[Fr(0)] * n_t for _ in range(n_t)]
                for v in range(n_t):
                    for u in range(n_t):
                        nwp[v][u] = sum((wp[v][w] / deg[w] for w in adj[u]), Fr(0))
                wp = nwp
                for u in range(n_t):
                    assert sum((wp[v][u] for v in range(n_t)), Fr(0)) == mass[step][u]
        q = mass[11]
        D = deg[0]
        C = len(brs)
        assert D == L_cnt + C
        mu = [mass[s][0] for s in range(12)]
        a = [mu[s] / D for s in range(12)]

        # Check Lemma 1 bounds (i), (ii), (iii)
        for s in range(11):
            assert Fr(0) <= a[s] <= Fr(1), f"Bound (i) failed on {name}"
        for s in (1, 3, 5, 7, 9):
            assert a[s] >= Fr(L_cnt, D) ** ((s + 1) // 2), f"Bound (ii) failed on {name}"

        # Leaf bounce bound from Lemma 3(b)
        assert q[0] >= L_cnt * (Fr(L_cnt, D) ** 5)
        assert q[0] >= D - 6 * C

        # Exact leaf weights q_l == mu_10 / D
        for l_idx in range(1, L_cnt + 1):
            assert q[l_idx] == mu[10] / D

        # Check Lemma 1 exact identity & mu_s(v) bound (iii)
        branch_e = []
        sum_Psi = Fr(0)
        for bt, badj, l2g in bmaps:
            S_b, e_b, r0_b, I_b, rho_b, Krow_b, _bdeg = explicit_branch_walk_data(badj)
            branch_e.append(e_b)
            # Lemma 1 exact identity for every vertex x in B
            for lx, gx in enumerate(l2g):
                rhs_q = r0_b[lx] + sum((a[s] * Krow_b[10 - s][lx] for s in range(11)), Fr(0))
                assert q[gx] == rhs_q, f"Lemma 1 failed on {name}, gx={gx}"
            # Compute Psi(B) = S(B)*1 + sum_x rho_x g_B(x)
            hB = h_C(bt)
            psi_B = S_b
            for lx in range(len(badj)):
                badj_new = [nbrs[:] for nbrs in badj]
                nv = len(badj_new)
                badj_new.append([lx])
                badj_new[lx].append(nv)
                bt_new = canonicalize_explicit_branch(badj_new, 0, -1)
                g_val = h_C(bt_new) - hB
                assert abs(g_val) <= Gmax_C
                psi_B += rho_b[lx] * g_val
            assert psi_B <= BETA_C * hB
            sum_Psi += psi_B

        for s in (0, 2, 4, 6, 8, 10):
            bound_s = Fr(1) + sum((sum((eb[2 * i] for i in range(1, s // 2 + 1)), Fr(0)) for eb in branch_e), Fr(0))
            assert mu[s] <= bound_s <= Fr(1) + Fr(s // 2) * C
        assert mu[10] <= Fr(1) + sum((eb[2] + eb[4] + eb[6] + eb[8] + eb[10] for eb in branch_e), Fr(0))

        # Exact direct drift N = sum_{u in T} q_u * (X_v(T+u) - X_v(T))
        X_old = sum((h_C(bt) for bt in brs), Fr(0))
        N_exact = Fr(0)
        # u = 0: X unchanged
        # u = 1..L_cnt: adds B0, increment h(B0)=1
        for l_idx in range(1, L_cnt + 1):
            N_exact += q[l_idx] * Fr(1)
        # u in branch B
        for bt, badj, l2g in bmaps:
            hB = h_C(bt)
            for lx, gx in enumerate(l2g):
                badj_new = [nbrs[:] for nbrs in badj]
                nv = len(badj_new)
                badj_new.append([lx])
                badj_new[lx].append(nv)
                bt_new = canonicalize_explicit_branch(badj_new, 0, -1)
                N_exact += q[gx] * (h_C(bt_new) - hB)

        eps_tree = Fr(C, D)  # exact smallest eps with C <= eps * D
        rhs_lem2 = Fr(1) + sum_Psi + 61 * eps_tree * Gmax_C * C
        assert N_exact <= rhs_lem2, f"Lemma 2 failed on {name}: {float(N_exact)} > {float(rhs_lem2)}"
        print(
            f"  Tree '{name}': N={float(N_exact):.6f} <= 1+sumPsi={float(1+sum_Psi):.6f} "
            f"+ 61*eps*G*C={float(61*eps_tree*Gmax_C*C):.6f} = {float(rhs_lem2):.6f} [PASS]"
        )

    print("\n=== 6. Section 6 & Lemma 3 explicit rational constants (Certificate A) ===")
    u0_A = val_A[(((), 1),)]
    h_min = Fr(1) - u0_A
    G_A_max = Fr(5) / BETA_A
    eps = Fr(1, 10 ** 6)
    beta = BETA_A + 61 * eps * G_A_max / h_min
    assert Fr(0) < beta < Fr(1)
    K0 = Fr(1) + Fr(24) / (h_min * beta * (1 - beta)) + Fr(2) / (eps * h_min * beta)
    s0 = int(2 * K0) + 1
    assert s0 >= 3
    # Verify exact Lemma 3 lower bound >= 1/2 at this s0
    lb = Fr(s0 - 1, s0) - Fr(24) / (h_min * beta * (1 - beta) * s0) - Fr(2) / (eps * h_min * beta * s0)
    assert lb >= Fr(1, 2)
    p0 = Fr(1, s0 - 1)  # star centered at 0
    c_explicit = min(p0 / 4, Fr(1, s0 + 2))
    print(f"  h_min = {float(h_min):.10f} (>= 0.02862: {h_min >= Fr(2862, 100000)})")
    print(f"  G = 500/97 = {float(G_A_max):.10f}")
    print(f"  beta = {float(beta):.10f} (<= 0.981: {beta <= Fr(981, 1000)})")
    print(f"  Explicit s0 = {s0}, lb = {float(lb):.6f} >= 1/2, p0 = 1/{s0-1}, c = {float(c_explicit):.3e} > 0 [PASS]")

    print("\n=== 7. Planted-defect negative controls (ALL MUST BE REJECTED) ===")
    # Control 1: Damaged G-table row (lower G[10] by 1e-6 -> P_10(a) > 0 near endpoints)
    G_bad1 = dict(G_C)
    G_bad1[10] -= Fr(1, 10 ** 6)
    ok1, msg1 = verify_G_table_independent(G_bad1, J_C, BETA_C)
    assert not ok1, "Planted defect 1 (damaged G[10]) was NOT rejected!"
    # Also verify check_certificate.py's own bern_nonpos rejects this damaged row!
    P10_bad = indep_row_poly_coeffs(10, G_bad1[10], G_bad1[11], BETA_C)
    assert not ns["bern_nonpos"](P10_bad, Fr(9, 10))
    print(f"  [REJECTED as expected] Defect 1 (damaged G[10] - 1e-6): {msg1}")

    # Control 2: Non-monotone G-table (raise G[5] above G[6])
    G_bad2 = dict(G_C)
    G_bad2[5] = G_bad2[6] + Fr(1, 100)
    ok2, msg2 = verify_G_table_independent(G_bad2, J_C, BETA_C)
    assert not ok2, "Planted defect 2 (non-monotone G) was NOT rejected!"
    print(f"  [REJECTED as expected] Defect 2 (non-monotone G[5] > G[6]): {msg2}")

    # Control 3: beta0 = 1 (fresh G table at beta0 = 1 passes G-rows & Ubar(B0)<1,
    # showing check_certificate.py does not guard beta0 < 1, whereas Lemma 3 requires beta < 1!)
    G_1, E_1, val_1 = extract_G_and_val(ns, Fr(1), 40, 1000)
    u0_1 = val_1[(((), 1),)]
    assert u0_1 < 1  # checker's own output would say <1: True even at beta0 = 1!
    ok3, msg3 = verify_G_table_independent(G_1, 40, Fr(1))
    assert not ok3, "Planted defect 3 (beta0 = 1) was NOT rejected!"
    # Also check beta0 = 90/100 where Ubar(B0) > 1
    _, _, val_90 = extract_G_and_val(ns, Fr(90, 100), 40, 1000)
    u0_90 = val_90[(((), 1),)]
    assert u0_90 >= 1, f"Expected Ubar(B0) >= 1 at beta0=0.90, got {float(u0_90)}"
    print(f"  [REJECTED as expected] Defect 3a (fresh cert at beta0 = 1, Ubar(B0)={float(u0_1):.6f}<1): {msg3}")
    print(f"  [REJECTED as expected] Defect 3b (beta0 = 9/10): Ubar(B0) = {float(u0_90):.6f} >= 1")

    # Control 4: Damaged Ubar on E (bump B0 above G[2] -> violates DP <= G; lower B0 -> violates SUP)
    val_bad4a = dict(val_C)
    B0 = (((), 1),)
    val_bad4a[B0] = G_C[2] + Fr(1, 1000)
    assert any(val_bad4a[t] > G_C[min(1 + sum(m for _c, m in t), J_C)] for _s, t in E_C)
    print("  [REJECTED as expected] Defect 4a (Ubar(B0) > G[2]): DP <= G check fails")

    val_bad4b = dict(val_C)
    val_bad4b[B0] = val_C[B0] - Fr(1, 10 ** 6)
    ok4b, margin4b, *_ = verify_sup_on_branch_explicit(B0, val_bad4b, G_C, J_C, BETA_C)
    assert not ok4b, "Planted defect 4b (lowered Ubar(B0)) was NOT rejected!"
    print(f"  [REJECTED as expected] Defect 4b (lowered Ubar(B0) - 1e-6): (SUP) margin = {float(margin4b):.3e} < 0")

    # Control 5: Floor rounding instead of ceil rounding in backward recursion
    val_bad5 = dict(val_C)
    S_b0, rho_b0 = data(B0)
    num_b0 = S_b0 + sum((rho_b0[x] * ubar_lookup(tv, val_C, G_C, J_C) for x, tv in enumerate(variants(B0))), Fr(0))
    exact_b0 = num_b0 / (BETA_C + sum(rho_b0))
    # floor to 2^-60 (strictly below exact_b0 since exact_b0 is non-dyadic)
    den60 = 1 << 60
    floor_b0 = Fr((exact_b0.numerator * den60) // exact_b0.denominator, den60)
    assert floor_b0 < exact_b0
    val_bad5[B0] = floor_b0
    ok5, margin5, *_ = verify_sup_on_branch_explicit(B0, val_bad5, G_C, J_C, BETA_C)
    assert not ok5, "Planted defect 5 (floor instead of ceil) was NOT rejected!"
    print(f"  [REJECTED as expected] Defect 5 (floor_2^-60 instead of ceil): (SUP) margin = {float(margin5):.3e} < 0")

    # Control 6: Dropping influx I_x from rho_x
    adj_b0, _, _ = unpack_mult_tree(B0)
    _, _, r0_b0, I_b0, rho_b0_exp, _, _ = explicit_branch_walk_data(adj_b0)
    assert tuple(r0_b0) != data(B0)[1] and sum(I_b0) == Fr(31, 32) > 0
    print(f"  [REJECTED as expected] Defect 6 (dropping I_x on B0): r0={r0_b0} != rho={rho_b0_exp}")

    print("\nALL INDEPENDENT CHECKS AND PLANTED-DEFECT CONTROLS PASSED!")


if __name__ == "__main__":
    main()
