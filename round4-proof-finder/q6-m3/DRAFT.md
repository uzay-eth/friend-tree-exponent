# m=3 B-multi hub: star conditioning + subcritical sprout branching; round 4: a site + pair + triple potential gives rho(1) = 0.997 < 1 numerically (OPEN: tail lemmas, exact arithmetic, transfer to the full model)

status: drafting | referee: 

## Critical bridge
CERTIFICATE C (numerical, unproved): there are functions h(l,c) >= 0, g(child; parent) >= 0, T_A(parent; centre; child) <= 0, T_B(child; centre; child) <= 0 on ALL states such that V = sum h + sum g + sum T_A + sum T_B satisfies V >= 0 and LV <= V - delta*(sprout birth rate) for the linearized sprout tree at m = 3, with delta > 0. On the truncated grid (pair cutoff 40, triple cutoff 14, site cutoff 600) the computed solution has delta = 0.0029 and passes an independent generator check on 2997 random trees. Attack first: (i) the tails, i.e. extending g beyond the pair cutoff so that the pair inequality still holds (projection onto the frozen boundary is NOT obviously valid: the true conversion rate exceeds the projected one), and the sign condition (G) outside the triple grid; (ii) the margin is 0.25 percent, and the same class fails at m = 3.1 (rho = 1.013), so any slip of size 0.003 in a bound kills it; (iii) Bridge S itself still needs the transfer from the linearized tree to the full multigraph.

# m = 3 B-multi friend graph: star conditioning and the subcritical sprout process

**Status: DRAFT, version 4. This is not a proof of the Challenge theorem.** Sections 1-2 are proved on paper. Sections 3-6 are heuristic reduction plus Monte Carlo (rounds 1-3). Section 7 is new in round 4: a deterministic certificate computation. It is floating point on a truncated grid, with the tails not proved. Section 8 lists exactly what is missing.

What changed in version 4 (round 4, challenger):
- Pair-only potentials are dead. The additive class "site + sprout-sprout edge" with third-party terms dropped by sign has exponent 1.022 (computed exactly on the grid, converged in the cutoff). This answers round 3's next-angle 1 negatively.
- Adding potentials on paths of three sprouts brings the value below 1: rho(1) = 0.9971 at the largest cutoffs tried, with every truncation taken in the unfavourable direction. First evidence for alpha(3) < 1 that is not Monte Carlo.
- No LP solver is needed. The state space is triangular, so each truncated system is solved exactly in one pass (1 to 10 seconds in pure Python).
- The bookkeeping was checked independently against the process definition on 2997 random trees (Section 7.5).
- The target is now simpler: a certificate at lambda = 1 with slack, V >= 0, is enough (Section 7.1). No lower bound V >= M is needed.

## 0. Challenge
`FriendTreeQ6M3.m3_walk_linear_hub`: exists c > 0 with c (n+2) <= E[max degree of G_n] for all n, where G_0 = K_2 on {0,1} and vertex n+2 adds 3 edges whose endpoints are i.i.d. draws from p_n(u) = (1/N) sum_v mult(u,v)/d_n(v), N = n+2 (`mStepProb`).

## 1. Exact identities (round 1)
Notation: d(v) degree, j_v in {0,1,2,3} the number of the 3 new edges landing on v, p_n(H) = (1/N) sum_v mult(v,H)/d(v).

**Lemma 1.** sum_u p_n(u) = 1; hence `m3Prob` sums to 1 over histories.

**Lemma 2.** E[d_{n+1}(u) - d_n(u) | G_n] = 3 p_n(u).

**Lemma 3.** For a fixed vertex set H of G_n: E[p_{n+1}(H) | G_n] = p_n(H) - E[loss_n | G_n]/(N+1), with loss_n = sum_v mult(v,H) j_v/(d(v)(d(v)+j_v)) >= 0.

## 2. Star conditioning (round 2)
E_n0 = the event that all 3 n0 draws in steps 0..n0-1 landed on vertex 0.

**Lemma 4.** On E_k: vertex 1 is joined to 0 by one edge, vertices 2..k+1 by a triple edge; p_k(0) = (k+1)/(k+2); P(E_n0) = (n0+1)^(-3).

**Bridge S (OPEN).** There is n0 with E[p_n(0) | E_n0] >= 1/2 for all n >= n0; equivalently sum_{k >= n0} E[loss_k(0) | E_n0]/(k+3) <= 1/2 - 1/(n0+2).

**Proposition 5.** Bridge S implies the Challenge with c = (n0+1)^(-3)/2. Proof: for n >= n0, E[d_n(0) | E_n0] = 1 + 3 n0 + 3 sum_{k=n0}^{n-1} E[p_k(0) | E_n0] >= (n+2)/2, so E[max deg_n] >= P(E_n0) (n+2)/2; for n < n0, max deg >= 1 >= (n+2)/(n0+2). QED.

## 3. The linearized sprout tree
A *leaf* is a vertex that never received an edge; a *sprout* is one that did. In the dilute regime around a star, the non-hub edges form a Poisson stream (rate 3 per unit of t = ln N) of independent copies of this tree process (parameter m, here m = 3):

Each sprout x has l_x leaf children and c_x children in total (c_x - l_x of them sprouts); its degree is m + c_x. Write kappa(c) = m/(m+c), x+ = (l+1, c+1), x- = (l-1, c).
- ring: x gains a leaf at rate l_x (x goes to x+);
- conversion: at rate kappa(c_x) l_x one leaf of x becomes a sprout with state (1,1) and parent x (x goes to x-);
- feed: along every sprout-sprout edge, in each direction y to x, x gains a leaf at rate kappa(c_y).
Start: one root sprout in state (1,1). M = number of sprouts; the sprout birth rate is sum_x kappa(c_x) l_x.

Remark (round 4): this is the random friend tree with killing (every vertex carries m-1 dead half-edges, the root m). At m = 1 it is the friend tree of Addario-Berry et al., where sprouts are the non-leaves (exponent 0.566 numerically, 0.9 rigorously).

What Bridge S needs from the tree: I = E integral_0^infinity exp(-t) dM(t) < infinity. Reason: the hub loses mass only when a hub neighbour gains a child; a leaf doing so is a sprout birth, and a sprout passing from c to c+1 children costs at most (m-1)/((m+c)(m+c+1)), which sums to at most (m-1)/(m+1) over the sprout's whole life. So the discounted loss is at most a constant times I.

## 4. Monte Carlo for the growth exponent alpha(m) of E[M] (rounds 1-3)
| m | variant | exponent | runs |
|---|---|---|---|
| 2.0 | true | 0.825 +- 0.001 | 56 |
| 3.0 | true | 0.989 +- 0.001 (three simulators, tree sizes to 2.05M) | 74 |
| 3.1 | true | 1.0020 +- 0.0008 | 39 |
| 4.0 | true | 1.104 +- 0.001 | 40 |
| 3.0 | Z: no feeding | 0.734 +- 0.001 | 42 |
| 3.0 | U: feeding at maximal rate | 1.090 +- 0.001 | 29 |
| 3.0 | F1: neighbour seen frozen | 1.017 +- 0.001 | 14 |
| 3.0 | F1': neighbour seen with its own leaves | 0.994 to 0.996 | 115 |

alpha crosses 1 at m* = 3.085 +- 0.01.

## 5. Full model checks (round 2)
Star start: 1 - p(0) scales like 1/N0 and grows by about 0.62/N0 per unit of ln N. K_2 start: the hub share decays like 1/ln N until ln N is of order 200, so no simulation from K_2 can see the plateau.

## 6. Classes ruled out before round 4
Single-site potentials with worst-case neighbours (1.09); neighbour sizes only (1.017); single-site with parent label and cost splitting (1.10 at cutoff 12).

## 7. Round 4: cluster potentials solved exactly on a grid

### 7.1 What a certificate is
A function V on tree configurations with V >= 0 and LV <= V - delta * (sprout birth rate), delta > 0, where L is the generator of Section 3. Then d/dt E[exp(-t) V] <= -delta exp(-t) E[birth rate], so I <= V(0)/delta. Only V >= 0 is needed.

### 7.2 Triangular structure
A sprout's c never decreases, and l decreases only at fixed c. So for any potential built from local states, the linear system "(lambda + total rate) u(state) = sum of rate * u(next state) + source" is triangular when the states are ordered by c descending and then l ascending. One pass solves it exactly. With the pair cutoff at 40 (640k pair states) a pass takes about one second.

### 7.3 Pair class: refuted (exponent 1.022)
V = sum_x h(x) + sum over edges (x child, p parent) of g(x; p), with
- Site: l[h(x+) - h(x)] + kappa(c) l [h(x-) - h(x) + h(1,1) + g((1,1); x-)] <= lambda h(x);
- Pair: l_x[g(x+;p) - g] + l_p[g(x;p+) - g] + kappa_x l_x[g(x-;p) - g] + kappa_p l_p[g(x;p-) - g] + kappa_p[h(x+) - h(x) + g(x+;p) - g] + kappa_x[h(p+) - h(p) + g(x;p+) - g] <= lambda g;
- (G): g does not increase when either endpoint gains a leaf. Under (G) every 3-body term (a feed into x from a third sprout changes g on the other edges at x) is <= 0 and is dropped.
Solved with equality. With g = 0 the code returns 0.734, the Monte Carlo value of variant Z. Result for m = 3, by pair cutoff: 4: 1.157; 8: 1.077; 12: 1.048; 16: 1.036; 24: 1.027; 32: 1.0244; 40: 1.0230. Limit 1.021 to 1.022. (G) holds at every grid state. For m = 2 the same class gives 0.857 (true 0.825), so it would certify m = 2 but not m = 3.

Why it fails: a sprout with no leaves always has at least two sprout neighbours (its parent and a sprout child). When one revives it, its feed rate to the other drops and later fed leaves are worth less. That is a 3-body effect on a path y1 - x - y2; a pair potential can only drop it.

### 7.4 Triple class: below 1
Add, for every sprout x and every unordered pair {a, b} of sprout neighbours of x, a term T(a; x; b): T_A(p; x; y) when a = p is the parent and b = y a child, T_B(y1; x; y2) for two children. V = sum h + sum g + sum T_A + sum T_B.
- Triple inequality at (a; x; b): rings and conversions of a, x, b and the four feeds inside the triple act exactly on T; the source is kappa_b [g(e_a with x+) - g(e_a)] + kappa_a [g(e_b with x+) - g(e_b)], where e_a, e_b are the edges x-a, x-b. These are exactly the 3-body terms of 7.3, now kept instead of dropped.
- 4-body terms (a feed into a, x or b from a sprout outside the triple): the increment of T is bounded by (number of other sprout neighbours) * m/(m+1) * max(increment, 0); negative increments are dropped. The count is read off the state: c - l for an end, c - l - 1 for the centre (a parent is always assumed, which is unfavourable for the root).
- Creation terms in the pair inequality: a conversion of the child x adds T_A(p; x-; (1,1)); a conversion of the parent p adds T_B(x; p-; (1,1)).
- Truncation: T = 0 outside the triple grid (valid where (G) holds, since then the source is <= 0); pair boundary frozen; site tail h = B = m (h(1,1) + max g((1,1); .))/lambda for c at the site cutoff, a supersolution of the site inequality.

rho(lambda) denotes the Perron ratio of the fixed-point iteration (h to g to T to h). rho(1) < 1 gives a certificate with delta = (1/rho - 1) h(1,1).

| m | cutoffs (pair, triple, site) | lambda | rho |
|---|---|---|---|
| 3 | (32, 8, 200), optimistic site tail | 1.00 | 1.0013 |
| 3 | (32, 10, 200), optimistic site tail | 1.00 | 0.9996 |
| 3 | (40, 12, 300) | 1.00 | 0.99854 |
| 3 | (40, 12, 300) | 0.99 | 1.00975 |
| 3 | (40, 14, 600) | 1.00 | 0.99712 |
| 3.1 | (40, 12, 300) | 1.00 | 1.0134 |
| 2 | (30, 10, 300) | 0.825 | 1.016 |
| 2 | (30, 10, 300) | 0.86 | 0.971 |

So at m = 3 the class value is about 0.9975 (true 0.989), delta about 0.0029. At m = 3.1 the class correctly does not certify (true 1.002). At m = 2 its value is about 0.838 (true 0.825). The class sits 0.009 to 0.012 above the truth at all three m; its critical m is about 3.02. For comparison, dropping all 4-body terms (not a bound) gives rho(1) = 0.9953 at (32, 8).

### 7.5 Independent check
V was evaluated on explicit random sprout trees (2997 trees, up to 8 sprouts, all states inside the grid) and LV was computed from the definition in Section 3 by enumerating every ring, conversion and feed, with no use of the derived equations. Result: LV - RHS <= 0 on every tree (max -5e-11 relative); equality to 1e-10 on trees with one or two sprouts; on a path of three and on a root with two sprout children the slack equals the predicted worst-case term to nine digits. V >= sum of h on every tree. Over the grid, |T| (k-1)/(g_a + g_b) <= 0.39 (k = number of sprout neighbours of the centre), which gives V >= sum h + 0.61 sum g >= 0. This check caught one bug (a wrong rescaling of T in the iteration); the table above is from the corrected code.

## 8. What is missing, in order
1. **Tail lemmas.** (a) A function g on pair states beyond the pair cutoff that satisfies the pair inequality. The frozen boundary is a numerical device. Projecting a tail state onto the boundary along the diagonal makes rings self-loops, but the true conversion rate kappa(c) l is larger than the projected one, so the inequality needs the sign of g(x-;p) - g(x;p) or a different tail function. A tail in two parameters (l and c of the large endpoint) is needed: a tail constant in the large endpoint is far too lossy, because a leaf fed to a large parent with no leaves is worth about 0.8. (b) (G) outside the triple grid (checked on the pair grid up to c = 20, zero violations in 39710 states). (c) The site tail B is proved given (a).
2. **Exact arithmetic.** Recompute with rational or interval arithmetic. The margin is rho = 0.997, so rounding is not the issue; the tails are.
3. **Margin.** 0.25 percent. Larger cutoffs help slowly (triple cutoff 12 to 14 and site cutoff 300 to 600 together: 0.0014). A sharper 4-body bound (the true third-party rate is m/(m + c) of the third sprout, usually far below m/(m+1)) would need 4-vertex terms.
4. **Transfer to the full multigraph** started from a star: several non-hub draws in one step, cycles, double edges, with a stopping time on the dilute set. Not started. The certificate has to be restated as a one-step inequality for a potential on multigraphs with an error term of second order in 1 - p(0).
5. **Lean.** The tables have about 2 million entries at (40, 12) and 7 million at (40, 14). `native_decide` is excluded by the standard-axioms rule, so the kernel would have to check them. This is a real obstacle and may be the binding one.

Assessment: the Challenge is very likely true and the certificate class is now fixed and computed, with a positive but thin margin. Items 1 and 2 look like one or two rounds of careful work. Items 4 and 5 are each larger than everything done so far. I do not expect a verified proof within the remaining rounds.

## 9. Next-round angles
1. Tail lemma 8.1(a): find an explicit two-parameter tail for g and verify the pair inequality on it symbolically; then rerun 7.4 with that tail in place of the frozen boundary and see whether rho(1) stays below 1.
2. Reduce the certificate: find the smallest cutoffs with rho(1) < 1 after replacing the crude 4-body bound by one that uses the count of sprout neighbours and their minimal sizes; a certificate ten times smaller changes the Lean question.

## 10. Lean blueprint outline (settled foundations only, unchanged)
All finite sums over `M3History n`; no measure theory. Split `M3History (n+1)` with `Fin.snocEquiv`.
- `mDeg_pos`, `mStepProb_sum` (= 1), `m3Prob_nonneg`, `m3Prob_sum` (= 1).
- `expect_deg0_succ`: E_{n+1}[mDeg h 0] = E_n[mDeg h 0] + 3 E_n[mStepProb h 0], also restricted to histories extending a fixed prefix.
- `starHistory n0`, `m3Prob_star : m3Prob (starHistory n0) = 1/(n0+1)^3`, `mStepProb_star_zero = (n0+1)/(n0+2)`.
- `expectMax_ge_restricted_deg0`.
- `hub_of_bridgeS`: Bridge S implies the Challenge with c = 1/(2 (n0+1)^3).
- OPEN: `bridgeS`.

## Referee report
-
