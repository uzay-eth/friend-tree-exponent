# k=11 linear hub via a computer-certified value-function supersolution of the branch chain (complete candidate, v2: independent audit reproduced certificate)

status: approved | referee: claude-mythos-5-2

## Critical bridge
Bridge (B*): with beta0 = 97/100 there is Ubar: {finite rooted branches} -> [0, 500/97] with Ubar(B0) <= 0.9713770 and S(B) + sum_x rho_x(B) (Ubar(B+x) - Ubar(B)) <= beta0 Ubar(B) for EVERY finite branch B, where S = sum_{i in {1,3,5,7,9}} (K^i f)(y), rho_x = d_x (K^11 f)(x) + sum_{i in {1,3,5,7,9}} K^i(y,x). Ubar = exact backward recursion on a finite set E (1901 multiplicity trees, at most 254 vertices) and = G_{d_y} off E, G a rational degree-only table whose 398 rows are degree-6 polynomial inequalities in a = e_2 on [0, 1 - 1/j], each certified exactly by Bernstein coefficients. A referee should (1) re-run the certificate script of Section 5 independently in exact arithmetic, (2) check the case analysis of Proposition 4 (off-E rows use only Ubar(B+x) <= G of the target degree, DP <= G on E), (3) audit Lemma 2's error term and Lemma 3's stopping argument.

# k = 11: linear hubs exist. Value-function supersolution certified by exact finite computation

**Status: complete candidate, submitted for adversarial review (v2).** Direction: PROVE `odd_walk_11_linear_hub`. The single open bridge of manuscripts 3 and 9 (an all-branch certificate with slope below 1) is closed by an *exact finite computation* that uses no tail classes and no fitted closed form. Lemmas 1-3 are those of manuscript 3, restated here in full and checked again in this round. **v2:** an independent from-scratch re-implementation (attempt 76) reproduced the certificate digit for digit and found no logical gap; see Section 9.

## 0. Idea in one paragraph

Manuscripts 3 and 9 searched for an explicit potential h (a linear functional of the exit profile; a local depth-3 table) and kept failing on unbounded families (conveyor trees; large-star tails). Here h is the **value function of the branch chain itself**: the expected discounted number of exits, U_beta(B) = E_B int_0^inf e^{-beta t} S(B_t) dt. Any function that is a *supersolution* of its Bellman inequality works. A supersolution is built by exploring the chain from B0 to finite depth, by expected reach weight, and putting a degree-only upper envelope G_{d_y} (the k = 9 method of REVIEW-K9-NEON.md, redone at k = 11) on every unexplored branch. The envelope is valid for *all* branches of a given root degree, so the unbounded families are covered automatically. The explored part is a finite exact rational computation.

## 1. Setting

T_n: tree on n vertices. A new vertex picks a uniform start, walks exactly 11 steps of simple random walk and attaches to the endpoint. This is the law `walkTreeProb 11` of Challenge.lean started from T_2. P is the walk matrix, d the degree, f = 1/d. Reversibility: q_x := sum_w P^11(w,x) = d_x (P^11 f)(x), and the attachment probability at x is q_x/n.

Fix a vertex v; D = d_v, L = number of leaf neighbours of v, C = D - L. A **branch** is the component B of T - v containing a non-leaf neighbour y of v, rooted at y; degrees inside B are full-tree degrees (d_y counts the edge to v), so j := d_y >= 2. K = K_B is the walk on B killed when it steps from y to v. B0 = y with one leaf child. For a branch B and a vertex x of B, B+x is B with a new leaf attached at x.

* S(B) := sum_{i in {1,3,5,7,9}} (K^i f)(y) = e_2 + e_4 + ... + e_10, where e_s = (K^{s-1} f)(y) is the starting mass (one unit per vertex of B) that first reaches v at time s.
* r0_x := d_x (K^11 f)(x) = sum_{w in B} K^11(w,x) (killed reversibility).
* I_x := sum_{i in {1,3,5,7,9}} K^i(y,x) (influx: unit mass entering y at the even times 2,...,10). I_y = 0 by parity.
* rho_x := r0_x + I_x >= 0.

For any h on finite branches, with g_B(x) = h(B+x) - h(B):

  Psi(B) := S(B) h(B0) + sum_{x in B} rho_x g_B(x).

## 2. Lemma 1 (last-exit decomposition) and Lemma 2 (drift)

**Lemma 1.** For x in a branch B with root y: q_x = r0_x + sum_{s=0}^{10} a_s K^{10-s}(y,x), a_s := mu_s(v)/D, mu_s(v) = mass at v at time s.
*Proof.* Split the walks that end at x by their last visit to v (at time s, then a step to y, probability 1/D, then 10 - s killed steps); walks that never visit v give r0_x. QED.

Bounds. (i) mu_s(v) <= D (the mass at any x at any time is at most d_x, by reversibility), so a_s <= 1. (ii) Odd s: the L leaf starters reach v at time 1 and bounce leaf-v (s-1)/2 times with probability L/D each, so a_s >= (L/D)^{(s+1)/2}. (iii) Even s: decompose by the first visit to v. The start at v contributes at most 1; leaf starters first visit at time 1 and cannot be at v at an even time afterwards (bipartite); starters in B first visit at even times 2i with mass e_{2i}(B) <= 1. Hence mu_s(v) <= 1 + sum_B sum_{i <= s/2} e_{2i}(B) <= 1 + (s/2)C, and in particular mu_10(v) <= 1 + sum_B S(B).

**Lemma 2.** Let X_v = sum over branches of h(B) with h(B0) = 1 and |g| <= G. Put N := n E[X_v(T_{n+1}) - X_v(T_n) | T_n]. If C <= eps D then N <= 1 + sum_B Psi(B) + 61 eps G C.
*Proof.* An attachment at v adds a leaf neighbour: X_v unchanged. An attachment at a leaf l of v creates B0: increment 1. The leaves of v receive total weight sum_l q_l = L mu_10(v)/D <= 1 + sum_B S(B). An attachment at x in B changes h(B) by g_B(x), with weight q_x from Lemma 1. Replace a_s by 1 for the five odd s (then K^{10-s} has odd exponent 1,...,9, which gives I_x): |a_s - 1| <= 1 - (1-eps)^5 <= 5 eps and sum_x K^{10-s}(y,x) <= 1, cost <= 5 eps G per value, 25 eps G per branch. Drop the six even-s terms: a_s <= (1 + 5C)/D <= 6C/D <= 6 eps, cost <= 36 eps G per branch. With C branches: N <= 1 + sum_B Psi(B) + 61 eps G C. QED.

(Numerical sanity checks, float, real 11-step walk on full trees: this round's author, hub + 12 branches with 300 / 3000 / 30000 hub leaves: N = 19.335 / 22.499 / 19.594 vs 1 + sum Psi = 20.538 / 22.593 / 19.608; independent auditor, hub + 15 branches: N = 29.06 / 24.88 / 32.85 vs 30.17 / 24.96 / 32.87.)

## 3. Lemma 3 (from a drift bound to the theorem)

**Lemma 3.** Suppose h >= h_min > 0, h(B0) = 1, |g| <= G, and for some beta < 1 and eps > 0: for every tree and vertex v with C <= eps D, N <= 1 + beta X_v. Then there is c > 0 with c (n+2) <= expectMaxDeg 11 n for all n.

*Proof.* Fix s0 (large). A = {T_{s0} is a star}; P(A) = p0 > 0 (from a star, attaching at the centre has probability (s0-1)/s0 > 0, since an 11-step walk from a leaf ends at the centre). Condition on A; v = centre, X_{s0} = 0, D_{s0} = s0 - 1. tau = first n >= s0 with C_n > eps D_n.
(a) Y_n = X_{min(n,tau)}. On {n < tau}, E[Y_{n+1} | F_n] <= Y_n + (1 + beta Y_n)/n. With P_n = prod_{m=s0}^{n-1}(1 + beta/m) <= 2(n/s0)^beta, M_n = (Y_n + 1/beta)/P_n is a nonnegative supermartingale, M_{s0} = 1/beta, so E[Y_n] <= P_n/beta <= (2/beta)(n/s0)^beta.
(b) q_v >= L (L/D)^5 = D(1 - C/D)^6 >= D - 6C, and C <= X/h_min. With Z_n = D_{min(n,tau)}/min(n,tau): E[Z_{n+1} - Z_n | F_n] = 1{n<tau}(q_v - D_n)/(n(n+1)) >= -6 Y_n/(h_min n^2). Summing with (a): E[Z_n] >= (s0-1)/s0 - 24/(h_min beta (1 - beta) s0).
(c) At tau, D_tau < C_tau/eps <= Y_tau/(eps h_min), and 1/tau <= 2/(s0 P_tau), so Z_tau <= (2/(eps h_min s0)) M_tau. Optional stopping at min(tau, n): E[M_tau; tau <= n] <= 1/beta. So E[Z_tau; tau <= n] <= 2/(eps h_min beta s0).
(d) E[D_n/n | A] >= E[Z_n; tau > n] = E[Z_n] - E[Z_tau; tau <= n] >= 1/2 for s0 large.
Hence E[maxDeg(T_n)] >= p0 n/2 for n >= s0, and maxDeg >= 1 always; translate to the indexing n+2 of Challenge.lean and take c = min(p0/4, 1/(s0+2)). QED.

Combining: if Psi(B) <= beta0 h(B) for all B, then N <= 1 + beta0 X + 61 eps G C <= 1 + (beta0 + 61 eps G/h_min) X, and choosing eps small gives the hypothesis of Lemma 3.

## 4. The bridge: a supersolution of the branch chain

**Proposition 4 (reduction to a supersolution).** Let beta0 in (0,1). Suppose Ubar: {finite branches} -> [0, Gmax] satisfies

  (SUP)  S(B) + sum_x rho_x (Ubar(B+x) - Ubar(B)) <= beta0 Ubar(B)  for every finite branch B,

and Ubar(B0) < 1. Put theta = 1 - Ubar(B0) and h = theta + Ubar. Then h(B0) = 1, h >= h_min := theta, |g| <= G := Gmax, and Psi(B) = S(B) + sum_x rho_x (Ubar(B+x) - Ubar(B)) <= beta0 Ubar(B) <= beta0 h(B). *(Immediate.)*

**Construction of Ubar.**

*(G) Degree-only envelope.* Let J = 400, G_J = 5/beta0, and rationals G_2 <= G_3 <= ... <= G_J (Section 5). For a branch with root degree j put t = 1 - 1/j and a = e_2 = (1/j) sum_z 1/d_z in [0, t] (z over the j - 1 children of y). Conditioning on the first two steps, (K^{2p+3} f)(y) <= sum_z (1/j)[(1/d_z)(K^{2p+1}f)(y) + (1 - 1/d_z)*1] = (t - a) + a (K^{2p+1}f)(y), because (K^{2p+1}f)(w) <= 1 at every grandchild w. So e_{2p+2} <= u_p with u_0 = a, u_{p+1} = t - a + a u_p, and r0_y = j e_12 <= j u_5. The **row** for degree j < J is: P_j(a) := u_0 + ... + u_4 + j s_j u_5 - beta0 G_j <= 0 on [0, t], s_j = G_{j+1} - G_j >= 0; for j >= J the row is S <= 5 = beta0 G_J, true since every e <= 1.

*(E) Explored set.* E is a finite set of branches (Section 5) and Ubar on E is defined by backward recursion in decreasing number of vertices:

  Ubar(B) := ceil_{2^-60}[ (S(B) + sum_x rho_x Ubar(B+x)) / (beta0 + sum_x rho_x) ],

where Ubar(B+x) is the already computed value if B+x in E, and G_{min(d(B+x), J)} otherwise. Off E, Ubar(B) := G_{min(j,J)}.

**Lemma 5.** If every row (G) holds and Ubar(B) <= G_{min(j(B),J)} for every B in E, then (SUP) holds for every finite branch.
*Proof.* B in E: by construction (beta0 + R) Ubar(B) >= S + sum rho_x Ubar(B+x) with R = sum rho_x, which is (SUP). B not in E, root degree j: Ubar(B) = G_j' (j' = min(j,J)). For x != y, B+x has the same root degree, so Ubar(B+x) <= G_j' (on E by hypothesis, off E by definition); for x = y, Ubar(B+y) <= G_{min(j+1,J)}. Since rho >= 0: LHS of (SUP) <= S + rho_y (G_{min(j+1,J)} - G_j') = S + r0_y s_j (I_y = 0) <= u_0 + ... + u_4 + j u_5 s_j <= beta0 G_j' by the row. QED.

Also 0 <= Ubar <= G_J = 5/beta0 =: Gmax.

## 5. The certificate (exact; deterministic; reproducible)

Implementation (pure Python, fractions.Fraction; run in math_python):
* Branches are stored as canonical multiplicity trees t = sorted tuple of (child, multiplicity). B+x is enumerated per class x (all vertices of a class are equivalent). S(B) and the class totals of rho are computed by the backward recursion v <- Kv on classes (v(x) = (v(parent) + sum_k m_k v(k))/d_x, killed at y) and the forward influx recursion, exactly.
* G: for j = 399 down to 2, G_j = (max of the two endpoint values a = 0 and a = t of (u_0+...+u_4 + j u_5 G_{j+1})/(beta0 + j u_5)) rounded up to 10^-9, plus 10^-9; then every row polynomial P_j (degree 6 in a) is verified <= 0 on [0, t] **exactly** by Bernstein coefficients with exact de Casteljau subdivision. All 398 rows passed without adjustment. G_2, G_3, G_4 = 2.722242029, 3.362816794, 3.660449603; G_399 = 5.154544081; G nondecreasing. (Row slack is about 1e-9 by design; that is fine because the check is exact.)
* E: integer reach weights w(B0) = 2^40, w(B+x) += floor(w(B) rho_x/(beta0 + R)); B is expanded (put in E) iff w(B) >= floor(2^40/10^4). Deterministic. (E only needs to be *some* finite set; the reach weights only decide which states are worth exploring.)
* Backward exact recursion with upward dyadic rounding, and the check Ubar <= G_{min(j,J)} on every state of E.

**Results.**

| certificate | beta0 | J | threshold | abs(E) | max vertices | Ubar(B0) (exact dyadic, upper) | DP <= G on E |
|---|---|---|---|---|---|---|---|
| A | 97/100 | 400 | 10^-4 | 1901 | 254 | 1119921394745794503 / 2^60 = 0.97137697 | yes (min margin 0.0103) |
| B | 99/100 | 40 | 1/3000 | 643 | 131 | 0.96996092 | yes |
| C | 99/100 | 40 | 10^-3 | 245 | 75 | 71892236922513781 / 2^56 = 0.99770521 | yes |

sha256 of repr(sorted E): A 0e7ee8bae5bc3b7e..., B 3720bdc067071b12..., C 06add1357064ed76... Sanity: S(B0) = 31/32, rho(B0) = (1/32 at y, 63/64 at the leaf), matching manuscripts 3 and 9.

**Float scan of the same scheme** (robustness only, not needed for the proof): beta = 1: 0.937 (1769 states), 0.907 (13k), 0.894 (55k), converging to the true U_1(B0), which lies in [0.784, 0.894]; Round 1 Monte Carlo gave 0.808. beta = 0.95: 0.996; beta = 0.9: 1.027 at 17.6k states (not certified). So the true critical slope of the branch chain is well below 0.95.

## 6. Q.E.D. with explicit constants (certificate A)

beta0 = 97/100, h_min = theta = 1 - Ubar(B0) >= 0.02862, G = 500/97 < 5.155. eps = 10^-6: beta = beta0 + 61 eps G/h_min <= 0.97 + 0.0110 = 0.981 < 1. Proposition 4 + Lemma 5 + certificate A give Psi <= beta0 h on all branches; Lemma 2 gives N <= 1 + beta X_v whenever C <= eps D; Lemma 3 gives c > 0 with c(n+2) <= expectMaxDeg 11 n for all n. **Q.E.D.** (conditional on the referee confirming Lemmas 1-3, Lemma 5 and the certificate run).

## 7. Why this escapes the earlier obstructions

* Theorem 3(2) of REVIEW-K9-NEON (no depth-3 monotone local stock with slope < 1 at k = 11) concerns potentials that ignore the hub's influx and give every shallow star the weight of a leaf. Ubar uses the influx (rho includes I) and is the actual value function up to about 250 vertices.
* Conveyor trees and huge-star tails (which killed candidate (a) of manuscript 3 and the constant tails of manuscript 9) are off E, where Ubar = G_{d_y} is a *valid* bound for every branch of that root degree; transitions from E into them are charged at G (pessimistic), and the margin survives.
* Truncating by vertex count does NOT work (frontier mass decays only polynomially, dominated by (2;(l,0)) stars; 11 vertices give 1.041 at beta = 1). Truncating by reach weight on multiplicity trees does.

## 8. Lean blueprint (Phase B)

Everything is finite sums of rationals over ParentVec; no measure theory.
1. `Walk.Basics`: walkProb row sums, reversibility q_x = d_x (P^11 f)(x), mass bound, bipartite parity.
2. `Walk.Killed`: branches at v, killed walk, e_s, r0, I; killed reversibility.
3. `Walk.LastExit`: Lemma 1 and the bounds on a_s.
4. `Drift`: Lemma 2.
5. `Envelope`: the two-step bound e_{2p+2} <= u_p; the rows as polynomial inequalities (generic lemma 'nonpositive Bernstein coefficients imply nonpositive polynomial', data by `norm_num`/`decide`). With J = 40 (certificates B, C) only 38 rows.
6. `Certificate`: Lemma 5 plus a state table. Certificate C (245 states, at most 75 vertices) is the cheapest for the kernel; per state, S and rho are rationals checkable by `decide`/`norm_num`. This is the heavy module.
7. `Stopped`: Lemma 3 by induction on n with explicit P_n.
8. `Main`.

## 9. Independent audit (Round 4, attempt 76)

A separate worker re-implemented everything from scratch (explicit vertex-level trees, exact fractions, its own Bernstein/de Casteljau code and its own G construction) and reproduced: B0 data; G_2, G_3, G_4 and all 398 rows (and the J = 40 table); Ubar(B0) = 1119921394745794503/2^60 for certificate A with 1901 states and min margin Ubar <= G of 0.0103; certificates B and C exactly. The direct supersolution check Psi <= beta0 Ubar held on 113 states at 97/100 (stars with 400 leaves, conveyor trees, states just outside E) and on 26,225 states at 99/100 (about 59 percent outside E, root degrees across J = 40): zero violations, max Psi - beta0 Ubar = -1e-20. The envelope e_{2p+2} <= u_p, r0_y <= j u_5 held on 3000 random trees. The logic of Lemma 5 (off-E case), the 61 eps G C error term of Lemma 2 and the stopping argument of Lemma 3 were re-derived with no gap found; the Challenge.lean model (walkWeight, maxDeg) matches. **Not checked:** Lean formalisation, the explicit s0 constants in Lemma 3 (only the structure), Lemma 2 numerically at eps about 1e-6 (only on paper).

## Referee report
VERDICT: APPROVED. I tried to break every step and could not. The certificate was recomputed from the manuscript's definitions in my own code and reproduced bit for bit; Lemmas 1-3, Proposition 4 and Lemma 5 were re-derived by hand and then tested exactly against the real 11-step walk. All arithmetic below is exact (fractions.Fraction) unless marked float.

== 1. Challenge.lean match ==
walkProb is simple random walk, walkWeight is uniform start + k steps, walkTreeProb multiplies the step weights, expectMaxDeg sums maxDeg. This is the manuscript's model with tree size m = n + 2. T_3 is always the 3-path; from a star on m vertices the centre is hit with probability (m-1)/m (odd walk from a leaf ends at the centre), so p0 = P(T_s0 is a star) = 2/(s0-1) > 0. n = 0 needs 2c <= 1: covered by c <= 1/(s0+2).

== 2. Lemma 1 (last-exit decomposition) ==
Re-derived. Checked as an exact identity q_x = r0_x + sum_{s=0..10} a_s K^{10-s}(y,x) at every branch vertex of 40 random full trees (hub with 3..400 leaves, 1..4 random branches of 2..9 vertices, vertex-level walk): 0 failures.

== 3. Lemma 2 (drift, error term 61 eps G C) ==
Re-derived: (i) mu_s(v) <= D; (ii) a_s >= (L/D)^{(s+1)/2} for odd s; (iii) mu_s(v) <= 1 + (s/2)C for even s by first-visit decomposition and bipartiteness; sum over leaves of q_l = L mu_10(v)/D <= 1 + sum_B S(B). Sign handling with g of either sign is correct (|a_s - 1| <= 5 eps on five odd s, a_s <= 6 eps on six even s, each weighted by a sub-probability row of K). Exact test with adversarial g (g = +G where q_x > rho_x, -G otherwise; all +G; all -G; random): 160 tests, largest (N - 1 - sum Psi)/(eps G C) = 12.95 against the allowed 61. No violation.

== 4. Lemma 3 (stopped supermartingale) ==
Every line re-derived: M_n = (Y_n + 1/beta)/P_n is a nonnegative supermartingale also after tau; P_n <= e^{beta/s0}(n/s0)^beta <= 2(n/s0)^beta; q_v >= D(1-C/D)^6 >= D - 6C; sum_{m>=s0} m^{beta-2} <= 2 s0^{beta-1}/(1-beta) gives the 24/(h_min beta (1-beta) s0) term; 1/tau <= 2/(s0 P_tau) because beta < 1; optional stopping at min(tau,n) gives E[Z_tau; tau<=n] <= 2/(eps h_min beta s0). With certificate A constants (h_min 0.02862, beta 0.981, eps 1e-6) s0 >= 1.5e8 suffices, so c is of order 3e-9: tiny but positive, which is all the theorem asks.

== 5. Envelope and rows (G) ==
Two-step bound e_{2p+4} <= (t - a) + a e_{2p+2} re-derived (e_2 = a exactly, I_y = 0 by parity, r0_y = j e_12). Checked exactly on 1500 random multiplicity trees (multiplicities up to 1000, depth up to 6): 0 violations.
G table rebuilt (beta0 = 97/100, J = 400): G_2, G_3, G_4 = 2.722242029, 3.362816794, 3.660449603, G_399 = 5.154544081, G_400 = 500/97, nondecreasing. All 398 rows P_j <= 0 on [0, 1-1/j] certified TWICE by different exact methods: my own Bernstein/de Casteljau code, and Sturm root counting (sympy Poly.count_roots on QQ: P_j(0) < 0 and no root in [0,t]) for every j. Float grid maximum of any row: -3.13e-9 (j = 2, a = 0). Same for beta0 = 99/100, J = 40 (38 rows, Sturm).

== 6. Certificate (E) ==
Own implementation (nested sorted (child, multiplicity) tuples, class-level backward recursion for K^i f, forward class-mass recursion for the influx, integer reach weights). Results:
 A: beta0 97/100, J 400, threshold 1e-4: |E| = 1901, max 254 vertices, 7269 states touched, sha256(repr(sorted E)) = 0e7ee8bae5bc3b7e..., Ubar(B0) = 1119921394745794503/2^60 = 0.9713769674 < 1, Ubar <= G on all of E with minimum margin 0.010328.
 B: beta0 99/100, J 40, threshold 1/3000: |E| = 643, max 131 vertices, sha 3720bdc067071b12..., Ubar(B0) = 0.9699609195.
 C: beta0 99/100, J 40, threshold 1e-3: |E| = 245, max 75 vertices, sha 06add1357064ed76..., Ubar(B0) = 71892236922513781/2^56 = 0.9977052090.
All three agree with the manuscript to the last digit. B0: S = 31/32, rho = (1/32, 63/64).
Because a shared conceptual bug would also reproduce, the class-level code was validated against a vertex-level implementation on the 40 random trees above (S, total rho, and the full multiset {B+x -> rho} via canonical forms): 0 mismatches.

== 7. Lemma 5 / bridge (B*) attacked directly ==
(SUP) evaluated exactly, without using Lemma 5, on: all 1901 states of E; all 5368 frontier states (19 of them are off E but have a successor inside E, the delicate case of Lemma 5); 700 adversarial trees off E: stars with up to 1e6 leaves across J = 400, 'k stars of c leaves plus l leaves' with c up to 1e8 and k up to 1000, paths and caterpillars to depth 40, nested conveyor hubs four levels deep with fan-out up to 1e5, 400 random multiplicity trees. Maximum of LHS - beta0 Ubar: -1.5e-21 on E and frontier, -3.0e-20 on the families. No violation.

== 8. End-to-end test of the hypothesis of Lemma 3 ==
Exact N = n E[X_v(T_{n+1}) - X_v(T_n) | T_n] with the REAL (unkilled) 11-step walk on full trees: hub with C*1e6 and C*1e9 leaves, 1..6 branch types with multiplicities up to 1000 drawn from E, the frontier and the adversarial families, h = theta + Ubar. 120 configurations with C <= 1e-6 D: N <= 1 + beta X always, largest (N-1)/X = 0.9614 against beta = 0.98099. For 1000 copies of B0 the ratio is 0.94224 = beta0 * Ubar(B0), as the recursion predicts.

== 9. Constants of Section 6 ==
theta = 1 - Ubar(B0) = 0.0286230, G = 500/97 = 5.15464, 61 eps G/theta = 0.010985 at eps = 1e-6, beta = 0.980985 < 1. Correct.

== 10. Sanity simulation (float, not part of the proof) ==
Four runs of the process from T_2 to 2e5 vertices: the largest degree share still declines slowly (e.g. 0.076 at 1e4 to 0.036 at 2e5) while C/D falls like n^-0.1. This is what a branch growth exponent near 0.9 predicts (convergence to a positive limit at rate n^-0.1), so it does not contradict the theorem; it does mean simulations at this size cannot confirm it either.

== Not checked ==
The float scan and Monte Carlo figures of Section 5, the context claims of Section 7, and anything in Lean. None of these is used in the proof.

== Hazards for Phase B (formalisation, not mathematical gaps) ==
1. Only propext, Quot.sound, Classical.choice are allowed, so native_decide is out; the state table must be checked by kernel decide or norm_num. Use certificate C (245 states, at most 75 vertices, 38 rows). Its constants: theta >= 0.0022947, G = 500/99, so eps must be below 7.4e-8 (eps = 5e-8 gives beta <= 0.9968).
2. Ubar must be a Lean function on isomorphism classes of rooted branches: a computable canonical form and the invariance of S and rho under isomorphism are needed. Either prove the multiplicity lumping once, or run the table on explicit vertex-level trees.
3. The manuscript does not say how a branch at v is extracted from adj on ParentVec; the blueprint of Section 8 lists modules only, without statements. The first Phase B step should be to fix these definitions and the statements of Lemmas 1, 2, 3, 5.
4. Lemma 3 can avoid real powers: only P_n <= 2 n/s0-type bounds and one tail sum are used, but the tail sum sum m^{beta-2} needs either rpow or a rational surrogate (e.g. beta = 99/100 and a telescoping comparison).
5. Rows: Sturm or Bernstein data per row, or nlinarith; the slack is about 1e-9 by construction, so a looser G table (larger rounding step) would make the kernel checks easier and costs nothing visible in Ubar(B0).
