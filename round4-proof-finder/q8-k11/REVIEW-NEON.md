CORRECT

# Independent Cross-Family Review: `q8-k11` (11-Step Walk Tree Linear Hub)

- **Reviewer:** Gemini 4 Neon (independent cross-family audit; manuscript and prior referee report were authored by Claude Mythos 5.2)
- **Frozen target commit:** `d540500249f954a1c75f5af30d733115e90602c5`
- **Audited files:** `round4-proof-finder/q8-k11/MANUSCRIPT.md`, `check_certificate.py`, `certificate-output.txt`, `Challenge.lean`
- **Independent script:** `round4-proof-finder/q8-k11/review_k11.py`
- **Overall verdict:** **CORRECT** (the mathematical proof of `odd_walk_11_linear_hub` is complete and sound, with exact rational certificates reproduced and independently validated at the explicit vertex level; nothing is formalized in Lean yet, and minor non-blocking hygiene/formatting notes are recorded below).

---

## 1. Statement Match and Quantifiers (`Challenge.lean` vs `MANUSCRIPT.md`)

- **Model match — HOLDS:**
  - `Challenge.lean` defines `ParentVec n` as an attachment history from the single edge `T_2 = {0, 1}` to a tree on `n + 2` vertices (`Fin (n + 2)`).
  - `walkProb t k v u` computes exact `k`-step non-lazy simple random walk transition probabilities `P_t^k(v, u)`.
  - `walkWeight k t u = (1/(n+2)) * sum_v walkProb t k v u` picks a uniform start vertex `v`, takes exactly `k` steps, and attaches the new vertex to the endpoint `u`.
  - `walkTreeProb 11` multiplies step weights from `T_2` (`n = 0`), and `expectMaxDeg 11 n` is `E[maxDeg(T_{n+2})]`.
  - This matches Section 1 of `MANUSCRIPT.md` verbatim, with the indexing translation `m = n + 2` (`m >= 2` corresponds to `n : ℕ`).
- **Exact theorem proved and quantifier:**
  - `odd_walk_11_linear_hub` states:
    `∃ c : ℝ, 0 < c ∧ ∀ n : ℕ, c * (n + 2 : ℝ) ≤ (expectMaxDeg 11 n : ℝ)`.
  - **Quantifier:** This is a linear lower bound on the **expected** maximum degree `E[maxDeg(T_{n+2})] >= c (n + 2)` for all `n >= 0`. Because Lemma 3 obtains it by conditioning on the positive-probability star event `A = {T_{s0} is a star}` (`P(A) = p0 > 0`) and proving `E[D_n/n | A] >= 1/2` for all `n >= s0`, the proof implies positive probability of a linear-degree hub (`maxDeg(T_n) >= c' n`) at each `n` (and `P(liminf d_v(n)/n > 0) > 0` via bounded supermartingale convergence, though not explicitly stated), but does **not** prove almost-sure existence of a linear hub (`P(lim maxDeg(T_n)/n > 0) = 1`) or almost-sure unit hub share (`sum Z_v = 1`). This matches the exact statement in `Challenge.lean`.

---

## 2. Step-by-Step Analytic Audit

### Section 1 (Setting, reversibility, killed branch quantities) — **HOLDS**
- Reversibility `d_w P^k(w, x) = d_x P^k(x, w)` gives `q_x = sum_w P^{11}(w, x) = d_x (P^{11} f)(x)` with `f(w) = 1/d_w`, and attachment probability `q_x / n`.
- For a fixed hub `v` with `D = d_v = L + C`, each branch `B` (component of `T - v` rooted at a non-leaf neighbor `y` of `v`, so `j = d_y >= 2` counting edge `y-v`) has killed substochastic matrix `K = K_B` satisfying killed reversibility `d_w K^m(w, x) = d_x K^m(x, w)`.
- The starting mass from `B` first hitting `v` at time `s` is `sum_{w in B} K^{s-1}(w, y)/d_y = (K^{s-1} f)(y) = e_s`, with `0 <= e_s <= 1` since `0 < f <= 1` and `K` is substochastic.
- `S(B) = e_2 + e_4 + e_6 + e_8 + e_{10}`, `r0_x = d_x (K^{11} f)(x) = sum_{w in B} K^{11}(w, x)`, `I_x = sum_{i in {1,3,5,7,9}} K^i(y, x)` (`I_y = 0` by bipartiteness of trees), and `rho_x = r0_x + I_x >= 0`.
- Exact manual check on `B0` (`y` with one leaf child `z`, `d_y = 2, d_z = 1`): `K^{2m+1} f = (2^{-(m+1)}, 2^{-(m+1)})`, `S(B0) = 1/2 + 1/4 + 1/8 + 1/16 + 1/32 = 31/32`, `r0 = (1/32, 1/64)`, `I = (0, 31/32)`, `rho = (1/32, 63/64)`.

### Lemma 1 (Last-exit decomposition and `a_s` bounds) — **HOLDS**
- Partitioning 11-step walks ending at `x in B` by whether they visit `v` (if never: `r0_x`; if last visit to `v` is at time `s in {0,...,10}`: mass `mu_s(v)` at `v`, step `v -> y` with prob `1/D`, then `10 - s` killed steps inside `B` with prob `K^{10-s}(y, x)`) gives the exact identity
  `q_x = r0_x + sum_{s=0}^{10} a_s K^{10-s}(y, x)`, `a_s = mu_s(v)/D`.
- Bound (i): `mu_s(v) = d_v (P^s f)(v) <= D`, so `0 <= a_s <= 1`.
- Bound (ii): For odd `s = 2m + 1 in {1,3,5,7,9}`, starting at the `L` leaves of `v` (step 1 to `v` w.p. 1) and taking `m` two-step bounces `v -> leaf -> v` (each w.p. `L/D`) gives `mu_s(v) >= L (L/D)^m`, so `a_s >= (L/D)^{(s+1)/2}`.
- Bound (iii): For even `s in {0,2,4,6,8,10}`, bipartiteness excludes odd-distance starters (all leaves of `v` and all odd-distance vertices of branches `B`). Decomposing even-distance starters by first visit to `v` gives
  `mu_s(v) = P^s(v, v) + sum_B sum_{i=1}^{s/2} e_{2i}(B) P^{s-2i}(v, v) <= 1 + sum_B sum_{i=1}^{s/2} e_{2i}(B) <= 1 + (s/2) C`,
  and for `s = 10`, `mu_{10}(v) <= 1 + sum_B S(B)`.

### Lemma 2 (Drift bound and `61 eps G C` error term) — **HOLDS**
- Attaching at `v` leaves `X_v` unchanged; attaching at a leaf neighbor `l` of `v` creates a `B0` branch (increment `h(B0) = 1`) with exact weight `q_l = mu_{10}(v)/D`, so `sum_l q_l = (L/D) mu_{10}(v) <= mu_{10}(v) <= 1 + sum_B S(B)`.
- Attaching at `x in B` changes `X_v` by `g_B(x) = h(B+x) - h(B)`. Critically, `g_B(x)` can be negative (verified: Certificate C has 27 transitions in `E` with `g_B(x) < 0`), so the two-sided bound `|g_B(x)| <= G` is genuinely required and properly used.
- For `C = 0` (star centered at `v`), there are no branches `B`, so `N = sum_l q_l <= 1 = 1 + sum_B Psi(B) + 61 eps G C` directly.
- For `C >= 1` and `C <= eps D`:
  - Five odd `s in {1,3,5,7,9}`: `0 <= 1 - a_s <= 1 - (1 - eps)^5 <= 5 eps` (also valid for `eps > 1` since `1 - a_s <= 1 < 5 eps`), and `sum_{x in B} K^{10-s}(y, x) <= 1`, giving error `<= 5 * (5 eps G) = 25 eps G` per branch.
  - Six even `s in {0,2,4,6,8,10}`: since `C >= 1`, `1 + 5C <= 6C`, so `a_s <= (1 + 5C)/D <= 6C/D <= 6 eps`, giving error `<= 6 * (6 eps G) = 36 eps G` per branch.
  - Summing over `C` branches yields `N <= 1 + sum_B Psi(B) + 61 eps G C`.
- *Minor exposition note (non-gap):* Line 39 writes `(1 + 5C)/D <= 6C/D` without explicitly setting aside the `C = 0` case, where the branch sum is empty and the inequality holds vacuously.

### Lemma 3 (From drift bound to `E[maxDeg(T_{n+2})] >= c (n + 2)`) — **HOLDS**
- Star event `A = {T_{s0} is a star}` (for `s0 >= 3`): from a star of size `m >= 2`, every 11-step walk from any of the `m - 1` leaves ends at the center, so the center receives attachment probability `(m - 1)/m`. Thus the star centered at vertex `0` has probability `prod_{m=2}^{s0-1} (m-1)/m = 1/(s0-1) > 0` (and `P(A) = 2/(s0-1) > 0` allowing either founder as center). On `A`, `D_{s0} = s0 - 1`, `C_{s0} = 0`, `X_{s0} = 0`, and `tau = inf{n >= s0 : C_n > eps D_n} > s0`.
- (a) With `beta in (0, 1)`, `P_n = prod_{m=s0}^{n-1} (1 + beta/m)` satisfies `P_n <= ((n-1)/(s0-1))^beta <= 2 (n/s0)^beta` for all `n >= s0 >= 2`. Both on `{n < tau}` (by the drift hypothesis, including the jump into `tau` itself) and on `{n >= tau}` (since `Y_{n+1} = Y_n >= 0` and `P_{n+1} > P_n`), `M_n = (Y_n + 1/beta)/P_n` is a nonnegative supermartingale with `M_{s0} = 1/beta`. Hence `E[Y_n | A] <= P_n/beta <= (2/beta)(n/s0)^beta`.
- (b) Five leaf-bounces give `q_v >= L (L/D)^5 = D (1 - C/D)^6 >= D - 6C`, and `C <= X/h_min`. For `Z_n = D_{min(n,tau)}/min(n,tau)`, `E[Z_{n+1} - Z_n | F_n] = 1_{n<tau} (q_v - D_n)/(n(n+1)) >= -6 Y_n / (h_min n^2)`. Using `sum_{m=s0}^\infty m^{beta-2} <= s0^{beta-2} + s0^{beta-1}/(1-beta) <= 2 s0^{beta-1}/(1-beta)` for `s0 >= 2`, summing gives `E[Z_n | A] >= (s0-1)/s0 - 24/(h_min beta (1 - beta) s0)`.
- (c) On `{tau <= n}`, `D_tau < C_tau/eps <= Y_tau/(eps h_min)`, and since `beta < 1` and `tau >= s0 >= 2`, `P_tau <= 2 (tau/s0)^beta <= 2 (tau/s0)`, so `1/tau <= 2/(s0 P_tau)`. Thus `Z_tau <= (2/(eps h_min s0)) M_tau`. By optional stopping at the bounded stopping time `min(tau, n)`, `E[M_tau; tau <= n | A] <= E[M_{min(tau,n)} | A] <= 1/beta`, so `E[Z_tau; tau <= n | A] <= 2/(eps h_min beta s0)`.
- (d) `E[D_n/n | A] >= E[Z_n; tau > n | A] = E[Z_n | A] - E[Z_tau; tau <= n | A] >= 1 - K_0/s0 >= 1/2` for `s0 >= 2 K_0` (explicitly, with Certificate A constants `beta0 = 97/100`, `eps = 10^-6`, `h_min >= 0.028623`, `beta <= 0.980986`, `s0 = 142546264` suffices and yields `c = min(p0/4, 1/(s0+2)) > 1.75 * 10^-9 > 0`). Unconditioning gives `E[maxDeg(T_m)] >= p0 m / 2` for `m >= s0`, while `maxDeg(T_m) >= 1 >= m/(s0 + 2)` for `2 <= m < s0`.
- *Minor exposition notes (non-gaps):* (1) Lemma 3 states `beta < 1` without explicitly writing `0 < beta < 1` (benign, as `X_v >= 0` allows replacing nonpositive `beta` by `1/2`, and Section 6 has `beta ≈ 0.981`). (2) Line 47 writes `(s0-1)/s0` for the star center hit probability instead of `(m-1)/m` at intermediate sizes `m = 2..s0-1`.

### Proposition 4 (Reduction to supersolution `(SUP)`) — **HOLDS**
- Given `beta0 in (0, 1)`, `Ubar: {finite branches} -> [0, Gmax]` satisfying `(SUP)` and `Ubar(B0) < 1`, setting `theta = 1 - Ubar(B0) > 0` and `h = theta + Ubar` immediately yields `h(B0) = 1`, `h >= theta = h_min > 0`, `|g_B(x)| = |Ubar(B+x) - Ubar(B)| <= Gmax`, and `Psi(B) <= beta0 Ubar(B) <= beta0 h(B)`.
- Combining with Lemma 2 gives `N <= 1 + (beta0 + 61 eps G/h_min) X_v` whenever `C <= eps D`.

### Degree-only envelope `(G)` and Lemma 5 (Off-`E` rows and global `(SUP)`) — **HOLDS**
- For any branch `B` of root degree `j >= 2` with `t = (j-1)/j` and `a = e_2 = (1/j) sum_{z ~ y, z in B} 1/d_z in [0, t]`:
  expanding two steps of `K` from `y` and using `0 <= (K^{2p+1} f)(w) <= 1` at grandchildren `w` gives
  `e_{2p+4} = (K^{2p+3} f)(y) <= (t - a) + a e_{2p+2}`.
  By induction with `a >= 0`, `e_{2p+2} <= u_p(a)` for `p = 0..5` and `r0_y = j e_{12} <= j u_5(a)`.
- On `B in E`: upward dyadic rounding `Ubar(B) = ceil_{2^-60}[(S(B) + sum_x rho_x Ubar(B+x))/(beta0 + sum_x rho_x)]` (computed in decreasing order of vertex count, so every `B+x in E` is already evaluated) immediately yields `(beta0 + R) Ubar(B) >= S(B) + sum_x rho_x Ubar(B+x)`, i.e., `(SUP)`.
- On `B not in E` with root degree `j >= 2` and `j' = min(j, J)`:
  - For `x != y`, `d_y(B+x) = j`, so whether `B+x` is off `E` (where `Ubar(B+x) = G_{j'}`) or **in `E`** (where `Ubar(B+x) <= G_{j'}` by the hypothesis `DP <= G on E`), we have `Ubar(B+x) - Ubar(B) <= 0`. Since `rho_x >= 0`, all `x != y` terms are `<= 0`.
  - For `x = y`, `d_y(B+y) = j + 1`, so again whether `B+y` is off `E` or in `E`, `Ubar(B+y) - Ubar(B) <= G_{min(j+1, J)} - G_{j'}`. Since `I_y = 0` by parity, `rho_y = r0_y <= j u_5(a)`.
  - For `j < J`, `s_j = G_{j+1} - G_j >= 0`, so LHS of `(SUP)` `<= u_0(a) + ... + u_4(a) + j s_j u_5(a) <= beta0 G_j = beta0 Ubar(B)` by row `j`.
  - For `j >= J`, `G_{min(j+1, J)} - G_{j'} = 0`, and `S(B) = e_2 + ... + e_{10} <= 5 = beta0 G_J = beta0 Ubar(B)`.
- Positivity/boundedness: `0 < G_2 <= ... <= G_J = 5/beta0`, and backward induction on `E` gives `0 <= Ubar(B) <= G_{min(j, J)} <= 5/beta0 = Gmax`.

---

## 3. Translation Audit (`check_certificate.py`)

I audited every line of `check_certificate.py` and re-implemented the branch walk, polynomial construction, Bernstein certification, and `(SUP)` check from scratch at the explicit vertex level in `review_k11.py`.

- **Multiplicity-tree compression (`struct`, `variants`, `data`) — CORRECT:**
  - `d[i] = 1 + sum(mult[k] for k in kids[i])` correctly gives the full-tree degree for both the root `y` (1 edge to hub `v`) and every internal vertex (1 edge to parent).
  - Preorder indexing in `variants(t)` matches `struct(t)` exactly.
  - `v` computes exact per-vertex `(K^i f)(u)` for each class, so `M[x] * d[x] * v[x]` is the exact class total of `r0_u`.
  - `row` tracks exact class-total mass `sum_{u in class x} K^i(y, u)`, so `I[x]` is the exact class total of `I_u`, and `M[x]*d[x]*v[x] + I[x]` equals `sum_{u in class x} rho_u`.
  - Verified with zero discrepancies against an independent explicit vertex-level transition-matrix implementation across all 245 states of Certificate C and 1,169 states of Certificate A (including the maximum 254-vertex state).
- **Bernstein nonpositivity checker (`bern_nonpos`) and `ceilq` — CORRECT:**
  - Rescaling `a = T x`, converting monomials to degree-6 Bernstein coefficients via `comb(i, k)/comb(n, k)`, and de Casteljau midpoint subdivision are exact over `fractions.Fraction`. In fact, my independent checker found `max de Casteljau depth = 0` for all 398 rows of A and all 38 rows of B/C (all 7 Bernstein coefficients are already `<= 0` without subdivision).
  - `ceilq(q, den)` computes exact mathematical `ceil(q * den) / den >= q`.
- **Non-blocking script hygiene findings:**
  1. **Print-formatting bug on Certificate C (`check_certificate.py:115` and `certificate-output.txt:9`):** Line 115 prints `u0.numerator, '/ 2^60 ='` with a hardcoded `2^60`, even though `fractions.Fraction` automatically reduces `u0`. For Certificate C, `u0 = 71892236922513781 / 2^56` (exact denominator `72057594037927936 = 2^56`, not `2^60`). `MANUSCRIPT.md` line 93 correctly records `/ 2^56`, whereas `certificate-output.txt` line 9 prints the misleading string `71892236922513781 / 2^60 = 0.9977052090397701`. The actual `Fraction` value and `u0 < 1` test are unaffected.
  2. **Missing guard assertions in `check_certificate.py`:** `certificate()` prints `<1:` and `DP<=G on E:` without asserting `0 < BETA < 1`, `u0 < 1`, or `okle`. In particular, running `certificate(Fr(1), 40, 1000, ...)` builds a valid `G` table and prints `<1: True  DP<=G on E: True` even though `beta0 = 1` violates the strict `< 1` hypothesis of Proposition 4 and Lemma 3. For the three actual runs A (`97/100`), B (`99/100`), C (`99/100`), all hypotheses hold.

---

## 4. Commands Run, Exact Outputs, and Planted-Defect Controls

### Replay of `check_certificate.py`
Command:
```bash
(cd round4-proof-finder/q8-k11 && python3 -B check_certificate.py)
```
Output (matches `certificate-output.txt` on all numerical values and hashes):
```text
A beta0 97/100 J 400 thr 1/10000 |E| 1901 max vertices 254 max classes 9
   G rows verified (bumps 0)  G2,G3,G4 = 2.722242029 3.362816794 3.660449603
   Ubar(B0) = 1119921394745794503 / 2^60 = 0.9713769673571093  <1: True  DP<=G on E: True  sha256(E)= 0e7ee8bae5bc3b7e  t= 0.9
B beta0 99/100 J 40 thr 1/3000 |E| 643 max vertices 131 max classes 8
   G rows verified (bumps 0)  G2,G3,G4 = 2.659181247 3.291770679 3.58786383
   Ubar(B0) = 1118288802712620061 / 2^60 = 0.969960919493789  <1: True  DP<=G on E: True  sha256(E)= 3720bdc067071b12  t= 0.9
C beta0 99/100 J 40 thr 1/1000 |E| 245 max vertices 75 max classes 7
   G rows verified (bumps 0)  G2,G3,G4 = 2.659181247 3.291770679 3.58786383
   Ubar(B0) = 71892236922513781 / 2^60 = 0.9977052090397701  <1: True  DP<=G on E: True  sha256(E)= 06add1357064ed76  t= 0.9
```

### Independent Exact-Arithmetic Verification & Planted-Defect Suite (`review_k11.py`)
Command:
```bash
(cd round4-proof-finder/q8-k11 && python3 -B review_k11.py)
```
Output:
```text
=== 1. Building Certificates A, B, C and checking exact denominators ===
  Cert A: |E|=1901, Ubar(B0)=1119921394745794503/1152921504606846976 (den=2^60, float=0.971376967357), min(G-DP)=0.010328, sha256=0e7ee8bae5bc3b7e
  Cert B: |E|=643, Ubar(B0)=1118288802712620061/1152921504606846976 (den=2^60, float=0.969960919494), min(G-DP)=0.019841, sha256=3720bdc067071b12
  Cert C: |E|=245, Ubar(B0)=71892236922513781/72057594037927936 (den=2^56, float=0.997705209040), min(G-DP)=0.034330, sha256=06add1357064ed76
    [NOTE] Cert C Ubar(B0) exact denominator is 2^56 (reduced from 2^60); check_certificate.py line 115 prints hardcoded '/ 2^60'.

=== 2. Independent verification of ALL G-table rows (A: 398 rows, B/C: 38 rows) ===
  Cert A: PASS - All 398 rows verified (max de Casteljau depth=0)
  Cert B: PASS - All 38 rows verified (max de Casteljau depth=0)
  Cert C: PASS - All 38 rows verified (max de Casteljau depth=0)

=== 3. Explicit vertex-level verification vs multiplicity-tree data(t) & variants(t) ===
  Cert C: ALL 245 states verified at explicit vertex level (S, rho, variants, two-step envelope).
  Cert A: 1169 states (including max size 254 vertices) verified at explicit vertex level.

=== 4. Direct (SUP) check on E (all states) and off-E adversarial branches ===
  Cert A: ALL 1901 states in E satisfy (SUP), min margin = 1.453e-21
  Cert B: ALL 643 states in E satisfy (SUP), min margin = 1.180e-20
  Cert C: ALL 245 states in E satisfy (SUP), min margin = 4.394e-20
  Found 2 off-E states in Cert C that transition INTO E_C (testing Lemma 5 off-E -> in-E case!).
  PASS: All 2 off-E -> in-E states satisfy (SUP) explicitly.
  PASS: 8 adversarial off-E trees (both A and C) and 40 frontier states (explicit, C) satisfy (SUP).

=== 5. Full-tree Challenge.lean walkProb(11) audit of Lemmas 1, 2, 3 ===
  [OBSERVATION] Cert C has 27 transitions with g_B(x) < 0 (confirming |g|<=G is genuinely needed in Lemma 2).
  Tree 'T2 (C=0, L=1)': N=1.000000 <= 1+sumPsi=1.000000 + 61*eps*G*C=0.000000 = 1.000000 [PASS]
  Tree 'Star_10 (C=0, L=9)': N=1.000000 <= 1+sumPsi=1.000000 + 61*eps*G*C=0.000000 = 1.000000 [PASS]
  Tree 'Hub + 1 B0 (L=20)': N=2.004570 <= 1+sumPsi=1.987728 + 61*eps*G*C=14.670515 = 16.658243 [PASS]
  Tree 'Hub + 2 mixed branches (L=50)': N=3.786227 <= 1+sumPsi=3.792731 + 61*eps*G*C=23.698524 = 27.491255 [PASS]
  Tree 'Hub + 3 branches incl off-E & neg-g (L=100)': N=7.589448 <= 1+sumPsi=7.693097 + 61*eps*G*C=26.919682 = 34.612779 [PASS]
  Tree 'Hub + 4 branches (L=10, high C/D)': N=1.959669 <= 1+sumPsi=2.469676 + 61*eps*G*C=352.092352 = 354.562028 [PASS]
  Tree 'Hub + 2 branches (L=0, C=D)': N=3.192724 <= 1+sumPsi=2.960149 + 61*eps*G*C=616.161616 = 619.121765 [PASS]

=== 6. Section 6 & Lemma 3 explicit rational constants (Certificate A) ===
  h_min = 0.0286230326 (>= 0.02862: True)
  G = 500/97 = 5.1546391753
  beta = 0.9809853136 (<= 0.981: True)
  Explicit s0 = 142546264, lb = 0.500000 >= 1/2, p0 = 1/142546263, c = 1.754e-09 > 0 [PASS]

=== 7. Planted-defect negative controls (ALL MUST BE REJECTED) ===
  [REJECTED as expected] Defect 1 (damaged G[10] - 1e-6): Row j=10 failed Bernstein nonpositivity
  [REJECTED as expected] Defect 2 (non-monotone G[5] > G[6]): G non-monotone at j=5: 1957696983/500000000 > 1952696983/500000000
  [REJECTED as expected] Defect 3a (fresh cert at beta0 = 1, Ubar(B0)=0.985184<1): beta0 not in (0,1): 1
  [REJECTED as expected] Defect 3b (beta0 = 9/10): Ubar(B0) = 1.120307 >= 1
  [REJECTED as expected] Defect 4a (Ubar(B0) > G[2]): DP <= G check fails
  [REJECTED as expected] Defect 4b (lowered Ubar(B0) - 1e-6): (SUP) margin = -2.006e-06 < 0
  [REJECTED as expected] Defect 5 (floor_2^-60 instead of ceil): (SUP) margin = -1.203e-18 < 0
  [REJECTED as expected] Defect 6 (dropping I_x on B0): r0=[Fraction(1, 32), Fraction(1, 64)] != rho=[Fraction(1, 32), Fraction(63, 64)]

ALL INDEPENDENT CHECKS AND PLANTED-DEFECT CONTROLS PASSED!
```
