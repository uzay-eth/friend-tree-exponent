CORRECT

# Independent Cross-Family Review: `q8-k2` (2-Step Walk Tree `7/20` Upper Bound)

- **Reviewer:** Gemini 4 Neon (independent cross-family audit; manuscript and prior round-4 referee report were authored by Claude Mythos 5.2)
- **Frozen target commit:** `d540500249f954a1c75f5af30d733115e90602c5`
- **Audited files:** `round4-proof-finder/q8-k2/MANUSCRIPT.md`, `check_bernstein.py`, `bernstein-output.txt`, `Challenge.lean`
- **Independent script:** `round4-proof-finder/q8-k2/review_k2.py`
- **Overall verdict:** **CORRECT** (the mathematical proof of `even_walk_2_upper_seven_twentieths` is complete and sound; every analytic step, the exact algebraic passage from literal §5.1/5.2 finite differences to the 15 §7.2 polynomials, `(R0)`, the §6 side conditions, and the 32-box exact Bernstein certificate were independently re-derived and verified in exact rational arithmetic. Nothing is formalized in Lean yet, and minor non-blocking text/script scope notes are recorded below.)

---

## 1. Statement Match and Quantifiers (`Challenge.lean` vs `MANUSCRIPT.md`)

- **Model match — HOLDS:**
  - `Challenge.lean` defines `ParentVec n` as an attachment history from the single edge `T_2 = {0, 1}` to a tree on `N = n + 2` vertices (`Fin (n + 2)`).
  - `walkProb t 2 v u` computes exact 2-step non-lazy simple random walk transition probabilities `P_t^2(v, u)`.
  - `walkWeight 2 t u = (1/(n+2)) * sum_v walkProb t 2 v u` chooses a uniform start vertex, walks 2 steps, and attaches to the endpoint `u`.
  - `walkTreeProb 2` multiplies step weights from `T_2` (`n = 0`), and `expectMaxDeg 2 n` is `E[maxDeg(T_{n+2})]`.
  - This matches `MANUSCRIPT.md` Section 1 verbatim with `N = n + 2 >= 2`.
- **Exact theorem proved and quantifier:**
  - `even_walk_2_upper_seven_twentieths` states:
    `∀ ε : ℝ, 0 < ε → ∃ C : ℝ, 0 < C ∧ ∀ n : ℕ, (expectMaxDeg 2 n : ℝ) ≤ C * ((n + 2 : ℝ) ^ ((7 : ℝ) / 20 + ε))`.
  - **Quantifier:** This is an upper bound on the **expected** maximum degree `E[maxDeg(T_N)] <= C N^(7/20 + eps)` for all `N >= 2` and every `eps > 0` (the proof actually yields `E[maxDeg(T_N)^p] <= C_p N^{p(7/20 + eps)}` for every sufficiently large integer `p`, from which an almost-sure `O(N^{7/20 + eps})` bound also follows via Borel–Cantelli, though the theorem statement is purely in expectation, matching `Challenge.lean`).

---

## 2. Step-by-Step Analytic Audit

### Section 1 (Exact local calculus E1–E4) — **HOLDS**
- `S_v = sum_{y ~ v} 1/d_y`, `a_v = S_v/d_v`, `R_v = sum_{y ~ v} a_y`.
- **E1:** `sum_v walkProb t 2 v u = sum_{w ~ u} (1/d_w) sum_{v ~ w} (1/d_v) = sum_{w ~ u} a_w = R_u`, so `walkWeight 2 t u = R_u/N`.
- **E2:** `sum_u R_u = sum_w d_w a_w = sum_w S_w = sum_v d_v (1/d_v) = N`.
- **E3:** In any tree on `N >= 2` vertices, `d_y >= 1`, so `0 < a_v <= 1` and `R_v <= d_v`.
- **E4:** Attaching leaf `z` at `v` gives `d'_v = d_v + 1`, `a'_v - a_v = (1 - a_v)/(d_v + 1)`, `a'_y - a_y = -1/(d_y d_v (d_v + 1))` for `y ~ v`, `a'_z = 1/(d_v + 1)`, and `R'_v - R_v = 1/(d_v + 1) - S_v/(d_v(d_v+1)) = (1 - a_v)/(d_v + 1)`.
- Verified literally against `Challenge.lean`'s `walkProb 2` on explicit trees in `review_k2.py`.

### Proposition R (Moment transfer, Section 2) — **HOLDS**
- Fix `theta in (0, 1)`, `eps > 0`, and integer `p >= 2` with `q = p(theta + eps) > 1`.
- Taylor bound: for `x >= 1`, `|delta| <= B`, `x + delta >= 0`, Lagrange remainder gives `(x + delta)^p = x^p + p x^{p-1} delta + (1/2) p(p-1) xi^{p-2} delta^2` with `0 <= xi <= max(x, x + B) <= (1 + B) x`, so `xi^{p-2} <= (1 + B)^{p-2} x^{p-2}`. (Also exact at `p = 2` where `c = 1`.)
- Using (P1) `W >= 1`, (P3) `E[delta | T] <= (theta W + K)/N`, (P4) `E[delta^2 | T] <= B(W + 1)/N`, and `W^{p-2} <= W^{p-1} <= delta' W^p + c'` gives `E[W'^p | T] <= (1 + q/N) W^p + C_1/N`.
- For `m_N = E[W_u(T_N)^p]` (`N >= b`, birth size `b >= 2`; note `T_2` has two founder vertices at `b = 2` and one vertex is born at each `b = 3, ..., N`), (P2) gives `m_b <= B^p`. Since `q > 1`, Bernoulli's inequality gives `1 + q/N <= (1 + 1/N)^q`, so telescoping `m_{N+1} + C_1/q <= ((N+1)/N)^q (m_N + C_1/q)` yields `m_N <= (N/b)^q (B^p + C_1/q)`.
- Summing over all `u in T_N` (`2 * 2^{-q} + sum_{b=3}^N b^{-q} <= 2 sum_{b=2}^\infty b^{-q} < \infty` as `q > 1`), using `maxDeg^p <= sum_u d_u^p <= sum_u W_u^p` by (P1) and Jensen for `y -> y^{1/p}` gives `E[maxDeg(T_N)] <= C N^{theta + eps}` for all `N >= 2` with `C > 0`.

### Section 3 Identities and Lemma H+ (Cases (i)–(iv)) — **HOLDS**
- With `D = d_u`, `i_w = 1/d_w`, `sigma = a_u = (1/D) sum_{w ~ u} i_w`, and `B_w` counting edge `w-u` in `d_w` while contributing `0` to `S_w(B_w)` and `R_w(B_w)`:
  - `a_w(T) = a_w(B_w) + i_w/D`, `a_x(T) = a_x(B_w)` for all `x in B_w \ {w}`;
  - `R_w(T) = sigma + R_w(B_w)`, `R_x(T) = R_x(B_w) + i_w/D` for children `x` of `w`, `R_v(T) = R_v(B_w)` deeper in `B_w`;
  - `R_u(T) = sum_{w ~ u} a_w(B_w) + sigma`.
- Because `psi` is `C^1([0, 1])` with `L_psi`-Lipschitz `psi'`, FTC gives `|psi(y) - psi(x) - psi'(x)(y - x)| <= (L_psi/2)(y - x)^2` for **all** `x, y in [0, 1]`, including pairs straddling the piecewise-quadratic knots `j/5`.
- Case (i) (`v = u`): new leaf branch `pt` adds `f(pt) = 1`; `(D+1)psi(sigma') - D psi(sigma) = psi(sigma) + (D+1)(psi(sigma') - psi(sigma)) = psi(sigma) + psi'(sigma)(1 - sigma) + e_1` with `|e_1| <= (L_psi/2)/(D+1)` (strictly sharper than the manuscript's `(2 sup|psi'| + L_psi)/(D+1)`). Since `R_u <= D` and `0 <= sigma <= 1`, both `R_u e_1` and the extra rate `sigma` contribute `O(1)`.
- Case (ii) (`v = w ~ u`): rate `sigma + r_w(B_w)`. `f(B_w)` changes by `c(B_w)` (`r_w c(B_w)` enters `A f(B_w)` with no double-counting; `sigma c(B_w)` is explicit). `i_w` drops by `i_w^2/(1 + i_w)`, so `sigma` shifts by `-(1/D) i_w^2/(1 + i_w)`, and `D(psi(sigma') - psi(sigma)) = -psi'(sigma) i_w^2/(1 + i_w) + e_2` with `|e_2| <= L_psi i_w^4/(2 D)`. Using `R_w(T) <= d_w = 1/i_w`, `sum_w R_w |e_2| <= (L_psi/(2 D)) sum_w i_w^3 <= L_psi/2 = O(1)`.
- Case (iii) (`v = x`, child of `w`): rate `R_x(B_w) + i_w/D`, `sigma` unchanged; `R_x(B_w) Delta_x` enters `A f(B_w)`, and the extra rate contributes at most `sum_w (i_w/D) C_3 <= C_3`.
- Case (iv) (deeper in `B_w`): rates match exactly and `sigma` is unchanged; contributes directly to `A f(B_w)`.
- Regrouping yields `Dr[W_u] = sum_{w ~ u} [LHS of (C+) at (B_w, sigma)] + E` with `|E| <= K_0`.

### Section 4 (Certificate `C+(theta)` and Conditional Theorem) — **HOLDS**
- (P1): `f >= 1`, `psi >= 0` `=> W_u >= D = d_u`.
- (P2): At birth (and in `T_2`), `u` is a leaf (`D = 1`), so `W_u <= F + sup|psi|`.
- (P3): Summing `(C+)` over `w ~ u` at `sigma = a_u` and applying Lemma H+ gives `Dr[W_u] <= theta W_u + K_0`.
- (P4) first part: `|Delta_v W_u|` is bounded by `1 + sup|psi| + sup|psi'|` (`v = u`), `F + sup|psi'|` (`v = w`), and `F` (`v` below `w`).
- (P4) second part: `v = u` contributes `<= D B^2`; each `v = w` has `R_w <= d_w = 1/i_w` and `|Delta_w W_u| = O(i_w)` (using `|c(B_w)| <= C_3 i_w`), contributing `O(i_w) <= O(1)` per neighbor (`O(D)` total); vertices below `w` contribute `<= C_3 + (i_w/D) C_3^2` per neighbor (`<= D C_3 + C_3^2` total). Thus `N E[(Delta W_u)^2 | T] <= B'(D + 1) <= B'(W_u + 1)`. Proposition R applies.

### Section 5.1 (Depth-1 form of `f` and the `(x_x, q_x)` triangle) — **HOLDS**
- With `i = 1/(k+1)`, `A = i sum_x 1/e_x`, `L = i n_1`, `f(pt) = 1`, `f = 1 + (1 - i) P(i, A, L)` (which agrees with `1` at `i = 1`), exact attachment updates are:
  - root: `(i/(1+i), (A+i)/(1+i), (L+i)/(1+i))` (also holds at `B = pt`, `i = 1, A = L = 0`);
  - child of degree `e >= 2` (`t = 1/e`): `A -> A - i/(e(e+1)) = A - i t^2/(1+t)`;
  - leaf child (`e = 1`): `(A, L) -> (A - i/2, L - i)`;
  - deeper vertices: unchanged (`Delta = 0`).
- Exact child quantities: `a_x = (i + x_x)/e_x`, `r_w = A + sum_x x_x/e_x`, `R_x(B) = A + q_x`; leaf children have `x_x = q_x = 0`.
- For `e_x >= 2`, each child `z` of `x` has `0 <= sum_{y child of z} 1/d_y <= d_z - 1`, giving `1/(d_z e_x) <= a_z <= 1 - (1/d_z)(1 - 1/e_x)`. Summing over the `e_x - 1` children `z` of `x` gives the exact triangle:
  `x_x >= 0`, `q_x >= x_x/e_x`, `q_x <= (e_x - 1) - x_x (1 - 1/e_x)` (implying `x_x <= e_x - 1`),
  whose three vertices are `(0, 0)`, `(0, e_x - 1)`, and `(e_x - 1, (e_x - 1)/e_x)`.
- Since `(C+)` depends on `(x_x, q_x)` affinely as `(x_x/e_x) kappa + q_x Delta_x` (with `kappa = c(B) - psi'(sigma) i^2/(1+i)` and `Delta_x` independent of `(x_x, q_x)`), maximizing over the convex triangle yields `max(0, (e_x - 1) Delta_x, ((e_x - 1)/e_x)(kappa + Delta_x))`.

### Section 5.2 (Lemma M) — **HOLDS**
- Writing `w_e = i * #(children of degree e)` gives `sum_{e>=1} w_e = 1 - i`, `L = w_1`, `m = 1 - i - L = sum_{e>=2} w_e`, `A - L = sum_{e>=2} w_e/e`.
- Substituting the §5.1 corner maximum at `t = 1/e` (so `1/t - 1 = e - 1` and `1 - t = (e - 1)/e`) and collecting the `L/i` leaf children gives `(C+) LHS - RHS <= Base + sum_{e>=2} w_e H(1/e)`.

### Section 5.3 Algebra and Lemma D — **HOLDS**
- Every algebraic identity (`di, dA, dL`, `dP`, `c/i = r dP + i r P`, `K = c/i - i r psi'`, `D1`, `Dt`, `D2`, `Base`, `H_1, H_2, H_3`) was re-derived by hand and independently verified in exact rational arithmetic (both by sparse polynomial ring expansion from literal §5.2 shifts of `f` and by 150 random rational point evaluations).
- Lemma D:
  - `B = pt` (`k = 0, i = 1, a_w = r_w = 0, A f = 0`): `(C+)` reduces exactly to `(R0)`.
  - `k >= 1`: `i = 1/(k+1) in (0, 1/2]`, `l = n_1/k in [0, 1]`.
  - If `m = 0` (`l = 1`): Lemma M gives `Base = F_c(i, 1, tau, sigma, t) <= 0`.
  - If `m > 0`: `tau = (A - L)/m = sum_{e>=2} (w_e/m)(1/e) in (0, 1/2]`, every `1/e in (0, 1/2]`, and `sum_{e>=2} w_e (tau - 1/e) = 0`, so `Base + sum_{e>=2} w_e H(1/e) = sum_{e>=2} (w_e/m) max_{c in {1,2,3}} F_c(i, l, tau, sigma, 1/e) <= 0` for any constant `beta` (here `-21/4`).

### Section 6 (Certificate R50 & side conditions) and `(R0)` — **HOLDS**
- Piecewise quadratic `psi` table matches exact integration of piecewise-linear `psi'` with `psi` `C^1`, strictly convex (`sj > 0` on all 5 pieces), `Lip(psi') = 389/10`, and exact minimum `56272/9725 > 0` at `sigma = 1/5 + 166/1945`.
- `f >= 1`: `4 c5 c6 - c7^2 = 1192/125 > 0`, `c5 > 0`, `c2, c3, c4, c9, c10 >= 0`, `c1 + c8/2 = 607/100 > 0`, so `P >= 607/100 > 0` on `[0, 1/2] x [0, 1]^2` and `1 <= f <= F`.
- `|c(B)| <= C_3 i`, `sum_x |Delta_x| <= C_3`, and `sum_{v != root} R_v(B) Delta_v^2 <= C_3` all hold by compactness of `P`'s derivatives on `[0, 1]^3` and `R_x(B) = A + q_x <= 1 + (e - 1) = e` for `e >= 2` (with `Delta_v = 0` below depth 1).
- `(R0)`: `c_0 = f(1/2, 1/2, 1/2) - 1 = 1559/200`. On each piece `[j/5, (j+1)/5]`, the LHS of `(R0)` is a strictly concave quadratic (`h^2` coeff `-(1 + theta) sj / 2 < 0`). Exact maximization across all 5 pieces yields supremum `-105893/1030000 ≈ -0.102809` at `sigma = 278/515`.

### Section 7.1 (Lemma B: nested Bernstein sign check) — **HOLDS**
- For `p(x) = sum_{j=0}^n c_j x^j`, `x = (a + b u)/D0` (`D0 > 0`, `u in [0, 1]`, `v = 1 - u`), `X = (a+b)u + a v = D0 x`, `Y = D0(u + v) = D0`: the Horner recursion `G_n = c_n`, `G_j = c_j Y^{n-j} + X G_{j+1}` produces `G_0(u, v) = sum_{r=0}^n c_r X^r Y^{n-r} = D0^n p(x) = sum_{k=0}^n h_k u^k v^{n-k}`.
- Because `add` and `smul` commute with point evaluation at any fixed `(x_2, ..., x_d)` regardless of varying inner list lengths (trailing zeros are implicit; empty lists represent `0`), induction on dimension `d` proves that `check(p, box) = true` implies `p <= 0` everywhere on `box` whenever every axis has `D0 > 0`.

### Sections 7.2–7.3 (Polynomials `N_{c,j}` and 32-box exact certificate) — **HOLDS**
- All 15 polynomials `N_{c,j} = (1+i)^3 (1+t)^2 F_c` on `[j/5, (j+1)/5]` built directly from literal §5.1/5.2 definitions match `check_bernstein.py`'s `build(j)` **coefficient for coefficient** (676 / 688 / 722 monomials; common denominators `D_j = 1000, 2000, 10000, 5000, 5000`).
- All 15 box lists (32 boxes total, transcribed directly from `MANUSCRIPT.md` §7.3 and confirmed identical to `check_bernstein.py`'s `BOX`) have `D0 > 0, b > 0`, lie inside `Q_j`, are pairwise interior-disjoint, and have exact 5D volume sum `1/40 = vol(Q_j)` — hence exactly partition `Q_j`.
- Both `check_bernstein.py` and my independent rational multivariate Bernstein converter certify all Bernstein coefficients `<= 0` on every one of the 32 boxes (tightest unscaled Bernstein upper bound across all 32 boxes: `-4.3125e-3`; near-binding point `F_3(0, 61/100, 0, 3/5, 1/2) = -1420117/25000000 ≈ -0.056805`).

---

## 3. Translation Audit (`check_bernstein.py`) and Minor Notes

- **`check_bernstein.py` faithfully implements §7.1–§7.3:**
  - `hom` implements the exact Horner recursion on homogeneous binary forms (index `k` = coefficient of `u^k v^{m-k}`), verified against the exact polynomial identity on 200 random polynomials.
  - `toint` asserts `x.denominator == 1` on every scaled rational coefficient (positive `D` preserves sign).
  - `BOX` matches the §7.3 table in `MANUSCRIPT.md` entry for entry.
- **Non-blocking text/tooling notes (not mathematical gaps):**
  1. **Prose slip in `MANUSCRIPT.md` §7.3 line 198:** Line 198 states `(i and t are never subdivided)`, whereas `i` **is** subdivided into `[0, 1/4]` and `[1/4, 1/2]` in the 8 boxes of `(c = 3, j = 2)` (line 207 explicitly prints all 5 triples `(i; l; tau; sigma; t)` for those boxes). Only `t` is never subdivided. Both line 207 and `check_bernstein.py` use the correct 5-triple boxes.
  2. **Scope of `check_bernstein.py`:** `check_bernstein.py` verifies `(R*c)` from the §7.2 formulas `build(j)`, but does not check `(R0)`, the §6 side conditions (`psi >= 0`, `C^1`, `f >= 1`), or the equivalence between literal §5.1/5.2 finite differences of `f` and §7.2 `build(j)`. All of these are now independently verified in `review_k2.py`.
  3. **Lean probe `toInt` (already noted by manuscript §9.1 line 268):** In the unsubmitted Lean snippet of §9.2 line 381, `toInt` takes `(q * D).num` without checking `(q * D).den = 1`. The Python checker (`check_bernstein.py:73`) does assert `x.denominator == 1`.

---

## 4. Commands Run, Exact Outputs, and Planted-Defect Controls

### Replay of `check_bernstein.py`
Command:
```bash
(cd round4-proof-finder/q8-k2 && python3 -B check_bernstein.py)
```
Output (matches `bernstein-output.txt` on every line):
```text
total boxes 32
1 0 D 1000 cover True manus True tensor True undivided manus/tensor True True bits 45 0.1
2 0 D 1000 cover True manus True tensor True undivided manus/tensor True True bits 45 0.1
3 0 D 1000 cover True manus True tensor True undivided manus/tensor True True bits 47 0.1
1 1 D 2000 cover True manus True tensor True undivided manus/tensor True True bits 45 0.2
2 1 D 2000 cover True manus True tensor True undivided manus/tensor True True bits 45 0.2
3 1 D 2000 cover True manus True tensor True undivided manus/tensor False False bits 55 0.3
1 2 D 10000 cover True manus True tensor True undivided manus/tensor False False bits 50 0.4
2 2 D 10000 cover True manus True tensor True undivided manus/tensor True True bits 47 0.4
3 2 D 10000 cover True manus True tensor True undivided manus/tensor False False bits 67 0.6
1 3 D 5000 cover True manus True tensor True undivided manus/tensor False False bits 49 0.7
2 3 D 5000 cover True manus True tensor True undivided manus/tensor True True bits 46 0.7
3 3 D 5000 cover True manus True tensor True undivided manus/tensor False False bits 56 0.8
1 4 D 5000 cover True manus True tensor True undivided manus/tensor True True bits 46 0.9
2 4 D 5000 cover True manus True tensor True undivided manus/tensor True True bits 46 0.9
3 4 D 5000 cover True manus True tensor True undivided manus/tensor False False bits 54 1.0
ALL True max bits manuscript checker 67
```

### Independent Exact-Arithmetic Verification & Planted-Defect Suite (`review_k2.py`)
Command:
```bash
(cd round4-proof-finder/q8-k2 && python3 -B review_k2.py)
```
Output:
```text
=== 1. Independent exact check of Section 6 (psi, f >= 1) and (R0) ===
  psi table & C^1 exact, min(psi) = 56272/9725 (5.786324) > 0
  f >= 1 certified: 4*c5*c6 - c7^2 = 1192/125 > 0, c1 + c8/2 = 607/100 > 0
  c_0 = 1559/200, exact sup (R0) = -105893/1030000 (-0.102809) at sigma = 278/515 < 0 [PASS]

=== 2. Exact polynomial equivalence: literal §5.1/5.2 vs check_bernstein.build(j) ===
  ALL 15 polynomials match literal §5.2 coefficient-for-coefficient (676/688/722 monomials) + 150 exact point checks [PASS]
  Near-binding check at (i=0, l=61/100, tau=0, sigma=3/5, t=1/2): F_3 = -1420117/25000000 (-0.056805), at i=1e-4: -0.056903

=== 3. Independent verification of 32-box partitions, hom identity, and Bernstein signs ===
  hom exact identity verified on 200 random univariate polynomials (deg 0..7) [PASS]
  ALL 15 pairs / 32 boxes: exact disjoint partition (vol=1/40) + independent rational Bernstein <= 0 [PASS]
  Tightest Bernstein upper bound across all 32 boxes (unscaled N): -4.312500e-03 <= 0

=== 4. Literal Challenge.lean walkProb(2) audit of E1-E4, §3, Lemma H+, Lemma M, Lemma D ===
  ALL 6 trees (E1-E4, §3 identities, §5.1 triangle, exact (C+) <= 0): PASS
  Max observed (C+) gap on tested real branches: -0.105311 <= 0; max |E| = 11.5395

=== 5. Planted-defect negative controls (ALL MUST BE REJECTED) ===
  [REJECTED as expected] Defect 1 (undivided box Q_j for all 6 subdivided pairs): all 6 rejected by both checkers
  [REJECTED as expected] Defect 2 (perturbed constant term +0.1 on N_{3,2}): rejected by both checkers
  [REJECTED as expected] Defect 3 (tiny +0.005 perturbation on N_{3,2}): rejected by Bernstein certificate
  [REJECTED as expected] Defect 4 (dropped 1 box of (3,2)): Volume sum 7/320 != 1/40
  [REJECTED as expected] Defect 5 (overlapping boxes in (3,2)): Boxes 0 and 8 have overlapping interior
  [REJECTED as expected] Defect 6 (tightened theta = 34/100): F_3(0, 0.61, 0, 0.6, 0.5) = +0.128625 > 0
  [REJECTED as expected] Defect 7 (perturbed c_0 + 1/5 in (R0)): R0(278/515) = +0.005152 > 0
  [REJECTED as expected] Defect 8 (bad multiplier beta = -6): F_3 = +0.089333 > 0
  [REJECTED as expected] Defect 9 (sign flip on D2N in N_2): mismatch 0.9554 vs literal §5.2
  [REJECTED as expected] Defect 10 (halved D=5000 in toint): AssertionError (non-integer coeff)

ALL INDEPENDENT CHECKS AND PLANTED-DEFECT CONTROLS PASSED!
```
