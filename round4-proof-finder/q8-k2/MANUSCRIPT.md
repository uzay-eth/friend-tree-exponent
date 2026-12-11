# k = 2 friend tree, 7/20: additive hub tilt, certificate R50 with constant multiplier -21/4; (R*) proved in exact arithmetic by a 32-box Bernstein certificate that the Lean kernel accepts

status: under_review | referee: claude-mythos-5-2

## Critical bridge
(R*c): with theta = 7/20, certificate R50 and the constant multiplier beta = -21/4, F_c(i, l, tau, sigma, t; -21/4) <= 0 for all (i, l, tau, sigma, t) in [0,1/2] x [0,1] x [0,1/2] x [0,1] x [0,1/2] and c = 1, 2, 3. NOW PROVED IN EXACT ARITHMETIC: N_{c,j} := (1+i)^3 (1+t)^2 F_c on the sigma-piece [j/5,(j+1)/5] is a polynomial with rational coefficients (676 / 688 / 722 monomials, degrees (7,3,3,2,4) or (7,3,3,2,5)); on each of 32 listed boxes (Section 7) every coefficient of N in the basis prod_k u_k^a_k (1-u_k)^(n_k-a_k) of the box is <= 0 (exact integers, at most 67 bits). Margin: sup F is about -0.057 on a scale of 10-24. What a referee should attack: (1) Lemma B (soundness of the nested Bernstein sign check, Section 7.1) and whether the Python/Lean checker computes what Lemma B says; (2) the identity N = (1+i)^3 (1+t)^2 F (checked exactly against a second, independent sympy expansion of the Section 5.3 formulas, but both come from the same formulas of 5.3); (3) unchanged from v6 and still the place where an error would be fatal at <1% relative margin: Lemma H+, the triangle of 5.1, Lemma M, the algebra of 5.3, Lemma D. NOT YET DONE: the Lean soundness theorem for the checker is stated, not proved; the kernel has run the checker on one complete sigma-piece (all three c, 11 boxes) only; no Lean skeleton yet for the process-calculus modules 2, 3, 6, 7 (referee requirement 2 of round 4 is unmet).

# k = 2 friend tree: E[maxDeg] <= C N^(7/20 + eps). Additive hub tilt, rational depth-1 certificate R50, constant multiplier, exact Bernstein certificate for (R*)

**Status (version 7, round 5): complete candidate proof; the computational step is now exact and small. Nothing is proved in Lean yet.** Read these points first.

1. Sections 1-6 are paper arguments, unchanged from version 6 except that the multiplier beta is now the constant -21/4 (found by the round 4 referee). The round 4 referee re-derived all of them and found no error.
2. **New in this version (Section 7).** The five-variable inequality (R*) is no longer verified by floating-point interval branch-and-bound. It is proved in exact integer arithmetic: 15 polynomials, 32 boxes in total, on each box all Bernstein-type coefficients are <= 0. 9 of the 15 polynomials need no subdivision at all. The whole exact check takes 9 seconds in Python.
3. **Lean kernel measurement (Section 9.2).** The checker was written in Lean (structural recursion on nested lists, no `native_decide`) and the kernel accepted, by `decide +kernel`, the certificate of the complete piece sigma in [2/5, 3/5] (all three c, 11 boxes; this is the hardest piece). A negative control (the undivided box for c = 3, which must fail) was rejected. Measured: 52 s for a file with one box, 302 s for a file with ten accepted boxes plus the control. Projection for all 32 boxes: about 15 minutes of kernel time, unoptimised, split over 15 theorems.
4. **Not done.** (a) The soundness theorem of the checker (Lemma B) has a paper proof here and a Lean statement, no Lean proof. (b) The kernel has not yet run the other four sigma-pieces (21 boxes; Python exact check passes on all). (c) There is still no Lean skeleton for the process-calculus modules 2, 3, 6, 7. This was requirement 2 of the round 4 referee and it is unmet.
5. The margin is small: sup of F_c with beta = -21/4 is about -0.057 on a right-hand side of size 10 to 24. Any error in the formulas of Sections 3-5 of that relative size breaks the proof.

N = number of vertices of the tree T (N = n + 2 in `Challenge.lean`), d_v = degree, theta = 7/20.

## 1. Exact local calculus (checked in exact arithmetic against the literal `walkProb` recursion: 60 random trees in round 1, 80 more by the round 4 referee)

- S_v = sum_{y ~ v} 1/d_y,  a_v = S_v/d_v (2-step return probability),  R_v = sum_{y ~ v} a_y.
- **E1.** `walkWeight 2 t u = R_u/N`. Proof: walkProb t 1 v w = [v ~ w]/d_v, so walkProb t 2 v u = sum_{w ~ u, w ~ v} 1/(d_v d_w); sum over v and swap: sum_{w ~ u} (1/d_w) sum_{v ~ w} 1/d_v = sum_{w ~ u} a_w. (A Lean proof of E1 compiled in round 4, see the round 4 referee report; it was not submitted.)
- **E2.** sum_v R_v = N (so `walkTreeProb 2` is a probability on histories).
- **E3.** 0 < a_v <= 1, R_v <= d_v.
- **E4.** Attach a new leaf z at v: d_v rises by 1; a_v and R_v rise by (1 - a_v)/(d_v + 1); for y ~ v: a_y falls by 1/(d_y d_v (d_v + 1)); a_z = 1/(d_v + 1); no degree changes except d_v.

Dr[X] := N * E[X(T_{N+1}) - X(T_N) | T_N] = sum_v R_v(T) * (change of X when a leaf is attached at v).

## 2. Moment transfer

**Proposition R.** Fix theta in (0,1). Suppose for every tree T and vertex u there is W_u(T) and constants B, K with

- (P1) W_u >= d_u (so W_u >= 1);
- (P2) W_u <= B when u is born (and for both vertices of T_2);
- (P3) Dr[W_u] <= theta W_u + K;
- (P4) |W_u(T') - W_u(T)| <= B for one attachment, and N E[(Delta W_u)^2 | T] <= B (W_u + 1).

Then for every eps > 0 there is C with E[maxDeg(T_N)] <= C N^(theta + eps) for all N >= 2.

*Proof.* Fix an integer p >= 2 with p(theta + eps) > 1. For x >= 1 and |delta| <= B with x + delta >= 0, Taylor gives (x + delta)^p <= x^p + p x^(p-1) delta + c x^(p-2) delta^2 with c = p(p-1)(1+B)^(p-2)/2. Taking conditional expectations and using (P3), (P4): E[W'^p | T] <= W^p + (1/N)[p theta W^p + p K W^(p-1) + c B W^(p-2)(W + 1)] <= (1 + q/N) W^p + C_1/N with q = p(theta + eps), because W^(p-1) <= delta' W^p + c' for every delta' > 0. With m_N = E[W_u(T_N)^p] for N >= b (b = birth size of u): m_{N+1} <= (1 + q/N) m_N + C_1/N, m_b <= B^p. Then m_{N+1} + C_1/q <= (1 + q/N)(m_N + C_1/q) and 1 + q/N <= (1 + 1/N)^q (Bernoulli, q >= 1), so m_N + C_1/q <= (N/b)^q (B^p + C_1/q). Finally maxDeg^p <= sum_u d_u^p <= sum_u W_u^p, so by Jensen E[maxDeg] <= (sum_u E W_u^p)^(1/p) <= (C_2 N^q sum_b b^(-q))^(1/p) <= C N^(theta + eps), as q > 1. QED.

All expectations are finite sums over `ParentVec n`.

## 3. Branches and the potential

Fix u of degree D with neighbours w. The branch B_w is the component of T - u containing w, rooted at w. For a finite rooted tree B, degrees are counted with one extra edge at the root (the edge to u) and a_v(B), R_v(B) are computed inside B with that extra edge contributing 0 (a parent of infinite degree). Put i_w = 1/d_w, sigma = a_u = (1/D) sum_w i_w. Then

- R_w(T) = sigma + R_w(B_w) exactly (for a child x of w, a_x is the same in T and in B_w, because d_w already counts the edge to u);
- a_w(T) = a_w(B_w) + i_w/D, hence R_x(T) = R_x(B_w) + i_w/D for children x of w;
- all other a's and R's inside B_w agree with those of T.

For f on finite rooted trees: c(B) = f(B + leaf at root) - f(B); A f(B) = sum_{v in B} R_v(B) [f(B + leaf at v) - f(B)]; r_w = R_w(B_w); pt = single vertex.

  **W_u = sum_{w ~ u} f(B_w) + D psi(a_u).**

**Lemma H+.** Let 1 <= f <= F with f(pt) = 1, |c(B)| <= C_3 i_w, and sum over children x of the root of |f(B + leaf at x) - f(B)| <= C_3. Let psi be C^1 on [0,1] with psi' Lipschitz. Then for every T and u,

  Dr[W_u] = sum_{w ~ u} [ a_w(B_w)(1 + psi(sigma)) + A f(B_w) + sigma c(B_w) + psi'(sigma) pi_{B_w}(sigma) ] + E,  |E| <= K_0,

  pi_B(sigma) = a_w(B)(1 - sigma) - (sigma + r_w(B)) i_w^2/(1 + i_w),

with K_0 depending only on F, C_3, sup|psi|, sup|psi'|, Lip(psi').

*Proof.* Every vertex other than u lies in exactly one branch. (i) Attachment at u, rate R_u(T) = sum_w a_w(T) = sum_w a_w(B_w) + sigma. A new branch pt appears (value 1); sigma becomes sigma + (1 - sigma)/(D + 1), and (D + 1) psi(sigma') - D psi(sigma) = psi(sigma) + psi'(sigma)(1 - sigma) + e_1 with |e_1| <= (2 sup|psi'| + Lip(psi'))/(D + 1). Since R_u <= D the error is O(1), and the extra rate sigma <= 1 contributes O(1). (ii) Attachment at a neighbour w, rate sigma + r_w. f(B_w) changes by c(B_w). i_w falls by i_w^2/(1 + i_w), so D psi changes by -psi'(sigma) i_w^2/(1 + i_w) + e_2, |e_2| <= Lip(psi') i_w^4/(2D); the rate is at most d_w and sum_w d_w i_w^4/D <= 1. (iii) Attachment at a child x of w, rate R_x(B_w) + i_w/D; f(B_w) changes, sigma does not. The extra rate contributes at most sum_w (i_w/D) C_3 <= C_3. (iv) Deeper in B_w: rates agree, sigma does not change. Regroup. QED.

## 4. Certificate C+ and the conditional theorem

**C+(theta).** f as in Lemma H+, and in addition sum_{v in B, v != root} R_v(B)[f(B + leaf at v) - f(B)]^2 <= C_3; psi >= 0, psi' Lipschitz; and for every finite rooted tree B and every sigma in [0,1]:

  a_w(B)(1 + psi(sigma)) + A f(B) + sigma c(B) + psi'(sigma) pi_B(sigma) <= theta (f(B) + psi(sigma)).   (C+)

**Conditional theorem.** C+(theta) implies E[maxDeg(T_N)] <= C N^(theta + eps) for every eps > 0.

*Proof.* (P3): sum (C+) over w ~ u at sigma = a_u and use H+; the right side is theta (sum_w f(B_w) + D psi) = theta W_u. (P1): f >= 1, psi >= 0. (P2): a newborn u is a leaf with one branch: W_u <= F + sup psi. (P4), first part: an attachment at u changes W_u by 1 + psi(sigma') + D(psi(sigma') - psi(sigma)), bounded by 1 + sup psi + sup|psi'|; at a neighbour w by at most F + sup|psi'|; inside a branch by at most F. Second part: N E[(Delta W)^2 | T] = sum_v R_v(T)(Delta_v W)^2; the term v = u is at most D B^2; for each neighbour w the rate is at most d_w and the change is O(i_w), giving O(1); the vertices below w give at most C_3 + (i_w/D) C_3^2. Total O(D) <= B'(W_u + 1). Proposition R applies. QED.

## 5. Depth-1 certificates: reduction of (C+) to (R0) and (R*c)

### 5.1 Form of f and what the adversary controls

Let k = number of children of the root, i = 1/(k + 1), e_x >= 1 the degree of child x (leaf child: e = 1),

  A = a_w(B) = i sum_x 1/e_x,  L = i * #(leaf children),  f(pt) = 1,  f = 1 + (1 - i) P(i, A, L) for k >= 1,

P a polynomial. (From here on A is this number; the operator of Section 3 is always written 'A f'.) Only attachments at the root and at its children change f:

- at the root (rate r_w in B): (i, A, L) -> (i/(1+i), (A+i)/(1+i), (L+i)/(1+i));
- at a child of degree e >= 2 (rate R_x(B)): A -> A - i/(e(e+1)) = A - i t^2/(1+t), t = 1/e;
- at a leaf child (rate R_x(B)): (A, L) -> (A - i/2, L - i).

For a child x put x_x = sum over children z of x of 1/d_z and q_x = sum over children z of x of a_z. Then a_x = (i + x_x)/e_x, r_w = sum_x a_x = A + sum_x x_x/e_x, R_x(B) = A + q_x. A leaf child has x_x = q_x = 0. For e_x >= 2, from 1/(d_z e_x) <= a_z <= 1 - 1/d_z + 1/(d_z e_x): 0 <= x_x <= e_x - 1 and x_x/e_x <= q_x <= (e_x - 1) - x_x(1 - 1/e_x), a triangle with corners (0,0), (0, e-1), (e-1, (e-1)/e). This triangle contains every realisable pair (a relaxation in the safe direction).

With c = c(B) and kappa = c - psi'(sigma) i^2/(1+i), the terms of (C+) containing r_w are (sigma + r_w) kappa. So (C+) is affine in each (x_x, q_x) separately, with coefficient kappa/e_x for x_x and Delta_x := f(B + leaf at x) - f(B) for q_x. Its maximum over the triangle is at a corner: the child contributes at most max(0, (e-1) Delta_x, ((e-1)/e)(kappa + Delta_x)).

### 5.2 Lemma M (sum over child degrees)

Put w_e = i * #(children of degree e), so sum_e w_e = 1 - i, L = w_1, A = sum_e w_e/e, m := 1 - i - L = sum_{e >= 2} w_e, and A - L = sum_{e >= 2} w_e/e. Define (psi, psi' at sigma)

- Delta(t) = f(i, A - i t^2/(1+t), L) - f(i, A, L),  Delta_1 = f(i, A - i/2, L - i) - f(i, A, L),
- H(t) = (1/i)[A Delta(t) + max(0, (1/t - 1) Delta(t), (1 - t)(kappa + Delta(t)))],
- Base = A(1 + psi) + psi' A (1 - sigma) + (sigma + A) kappa - theta (f + psi) + (L/i) A Delta_1.

**Lemma M.** For every finite rooted tree B with k >= 1 and every sigma: (left side minus right side of (C+)) <= Base + sum_{e >= 2} w_e H(1/e).

*Proof.* Left minus right = A(1 + psi) + (sigma + r_w) c + sum_x R_x(B) Delta_x + psi'[A(1 - sigma) - (sigma + r_w) i^2/(1+i)] - theta(f + psi) = A(1 + psi) + psi' A(1 - sigma) + (sigma + A) kappa - theta(f + psi) + sum_x [A Delta_x + (x_x/e_x) kappa + q_x Delta_x]. Leaf children give n_1 A Delta_1 = (L/i) A Delta_1. Each child of degree e >= 2 gives at most A Delta(1/e) + max(...) = i H(1/e) by 5.1, and there are w_e/i of them. QED.

### 5.3 Non-singular form and the constant multiplier (Lemma D)

Let P = c1 + c2 i + c3 A + c4 L + c5 A^2 + c6 L^2 + c7 A L + c8 i A + c9 i L + c10 i^2. Put ib = 1 - i, r = 1/(1+i), G = c3 + c8 i + c7 L + 2 c5 A (= dP/dA), P_L = c4 + c9 i + 2 c6 L + c7 A, and di = -i r, dA = (1 - A) r, dL = (1 - L) r. Exact algebra gives

- c/i = r dP + i r P, where dP = c2 di + c3 dA + c4 dL + c5(2A dA + i dA^2) + c6(2L dL + i dL^2) + c7(A dL + L dA + i dA dL) + c8(i dA + A di + i di dA) + c9(i dL + L di + i di dL) + c10(2 i di + i di^2)  [because 1 - i/(1+i) = r and r - (1 - i) = i^2 r];
- K := kappa/i = c/i - i r psi'(sigma);
- D1 := Delta_1/i = ib(-G/2 - P_L + i(c5/4 + c6 + c7/2));
- Delta(t)/i = -ib Dt, Dt = G s - c5 i s^2, s = t^2/(1+t);  (1/t - 1) Dt = D2 := G q - c5 i q s, q = t(1-t)/(1+t).

Hence Base = A(1 + psi) + psi' A(1 - sigma) + (sigma + A) i K - theta(f + psi) + L A D1 and H(t) = max(H1, H2, H3) with

  H1 = -ib A Dt,  H2 = H1 - ib D2,  H3 = -ib (A + 1 - t) Dt + (1 - t) K.

Use the coordinates l = L/(1 - i) and tau = (A - L)/m (mean of 1/e over the non-leaf children), so L = l ib, m = ib(1 - l), A = L + m tau. For c in {1,2,3} define on the box

  Q = { i in [0,1/2], l in [0,1], tau in [0,1/2], sigma in [0,1], t in [0,1/2] }:

  **F_c(i, l, tau, sigma, t) = Base + m beta (tau - t) + m H_c,  with the constant beta = -21/4.**

**(R*c)** F_c <= 0 on Q for c = 1, 2, 3.

**(R0)** sigma c_0 - psi'(sigma) sigma/2 - theta(1 + psi(sigma)) <= 0 for sigma in [0,1], where c_0 = f(one leaf child) - 1.

**Lemma D.** (R*c) and (R0) imply (C+) for every finite rooted tree and every sigma.

*Proof.* B = pt: a_w = r_w = 0, A f = 0, i = 1, so (C+) is (R0). Let k >= 1. Then i = 1/(k+1) <= 1/2, l = n_1/k in [0,1]. If m = 0, Lemma M gives left - right <= Base = F_c at l = 1 (any tau, t), which is <= 0. If m > 0 then tau = (A - L)/m is a weighted mean of numbers 1/e in (0, 1/2]. Since sum_{e>=2} w_e (tau - 1/e) = m tau - (A - L) = 0,

  Base + sum_{e>=2} w_e H(1/e) = sum_{e>=2} (w_e/m)[Base + m H(1/e) + m beta (tau - 1/e)] = sum_{e>=2} (w_e/m) max_c F_c(i, l, tau, sigma, 1/e) <= 0.

Lemma M finishes. QED. (Version 6 allowed beta to depend on (i, l, tau, sigma); the proof never used that. A constant is what makes (R*c) a plain polynomial inequality.)

## 6. The certificate R50

theta = 7/20.  50 (c1, ..., c10) = (383, 259, 21, 141, 383, 120, -400, -159, 400, 400).  beta = -21/4.

psi(0) = 353/50; psi' is continuous and piecewise linear with 50 psi' = (-400, -166, 223, 326, 388, 400) at sigma = 0, 1/5, 2/5, 3/5, 4/5, 1. So psi is C^1, piecewise quadratic, psi' is Lipschitz and increasing. On the piece sigma in [j/5, (j+1)/5]: psi' = dj + sj (sigma - j/5), psi = pj0 + dj (sigma - j/5) + (sj/2)(sigma - j/5)^2 with

| j | pj0 | dj | sj |
|---|---|---|---|
| 0 | 353/50 | -8 | 117/5 |
| 1 | 741/125 | -83/25 | 389/10 |
| 2 | 3021/500 | 223/50 | 103/10 |
| 3 | 357/50 | 163/25 | 31/5 |
| 4 | 1071/125 | 194/25 | 6/5 |

Side conditions of C+:

- psi >= 0: exact minimum of psi on [0,1] is 56272/9725 = 5.786 (Fractions).
- f >= 1: c5 A^2 + c7 A L + c6 L^2 is positive definite (4 c5 c6 - c7^2 = 1192/125 > 0); c2, c3, c4, c9, c10 >= 0; c8 i A >= c8/2 for i <= 1/2, A <= 1. So P >= c1 + c8/2 = 607/100 and f = 1 + (1 - i) P >= 1 for k >= 1. f <= 1 + sum |c_j| = F.
- |c(B)| <= C_3 i: c/i = r dP + i r P is bounded on i in [0,1], A, L in [0,1].
- changes at children: |Delta(1/e)| <= C i /(e(e+1)) for e >= 2 and |Delta_1| <= C i; there are k children, so sum_x |Delta_x| <= C k i <= C. For the squares: a leaf child has R_x = A <= 1, and there are at most k of them, giving at most C^2 i^2 k <= C^2; a child of degree e >= 2 has R_x = A + q_x <= e and Delta_x^2 <= C^2 i^2/(e(e+1))^2, giving at most C^2 i^2 k <= C^2 in total. Attachments deeper than the children do not change f.

## 7. Proof of (R0) and (R*c) for R50, exact arithmetic

**(R0), exact.** c_0 = f(1/2, 1/2, 1/2) - 1 = 1559/200. On each interval [j/5, (j+1)/5] the left side is a quadratic in sigma with rational coefficients. Its exact supremum over [0,1] is -105893/1030000 = -0.10281 (vertex or end points, Fractions; reproduced by the round 4 referee).

### 7.1 Lemma B (nested Bernstein sign check)

*One variable.* Let p(x) = sum_{j=0}^n c_j x^j with real c_j, and let a, b, D0 be integers with D0 > 0. For u in [0,1] put v = 1 - u and x = (a + b u)/D0, so D0 x = (a+b) u + a v =: X and D0 = D0 (u + v) =: Y. Then

  D0^n p(x) = sum_j c_j X^j Y^(n-j) = sum_{k=0}^n h_k u^k v^(n-k),

where h_k = sum_j M_kj c_j and M_kj is the integer coefficient of u^k v^(n-k) in ((a+b)u + a v)^j (D0 u + D0 v)^(n-j). If h_k <= 0 for all k then p(x) <= 0 for all x in [a/D0, (a+b)/D0], because u^k v^(n-k) >= 0 and D0^n > 0. (h_k is the k-th Bernstein coefficient of p on the interval times binom(n,k) D0^n.)

The numbers h_k are computed by the Horner recursion G_n = c_n, G_j = c_j Y^(n-j) + X G_{j+1}, on binary forms stored as coefficient lists; G_0 = (h_0, ..., h_n). This is the function `hom` below.

*Several variables.* A polynomial in x_1, ..., x_d is stored as a list of polynomials in x_2, ..., x_d (coefficients of powers of x_1). Define check(p, box_1 x ... x box_d): apply `hom` for box_1 to the outer list (it uses only sums and integer multiples of the inner polynomials), obtaining h_0, ..., h_n, each a polynomial in x_2, ..., x_d; return true iff check(h_k, box_2 x ... x box_d) is true for every k; for d = 0 the polynomial is an integer c and check is c <= 0.

**Lemma B.** If check(p, box) is true then p <= 0 on box.

*Proof.* Induction on d. Fix (x_2, ..., x_d) in box_2 x ... x box_d and let c_j be the value there of the j-th inner polynomial. Evaluation at a point commutes with sums and integer multiples, so the value of h_k at that point is sum_j M_kj c_j. By induction each of these is <= 0. The one-variable statement gives p(x_1, ..., x_d) <= 0 for x_1 in box_1. QED.

The inner lists may have different lengths (each inner polynomial carries its own formal degree); Lemma B does not care.

### 7.2 The polynomials

On the sigma-piece j, N_{c,j} := (1+i)^3 (1+t)^2 F_c is a polynomial in (i, l, tau, sigma, t) with rational coefficients. With E = 1+i, T = 1+t, uA = 1-A, uL = 1-L, pp = psi'(sigma), ps = psi(sigma) on the piece:

- dP1 = -c2 i + c3 uA + c4 uL + 2 c5 A uA + 2 c6 L uL + c7 (A uL + L uA) + c8 (i uA - A i) + c9 (i uL - L i) - 2 c10 i^2,
- dP2 = c5 i uA^2 + c6 i uL^2 + c7 i uA uL - c8 i^2 uA - c9 i^2 uL + c10 i^3,  so dP = r dP1 + r^2 dP2,
- KN := E^3 K = E dP1 + dP2 + E^2 i (P - pp),
- baseN := E^3 Base = E^3 [A(1+ps) + pp A(1-sigma) - theta(f+ps) + L A D1] + (sigma + A) i KN,
- XN := T^2 [baseN + E^3 m beta (tau - t)],  DtN := T^2 Dt = G t^2 T - c5 i t^4,  D2N := T^2 D2 = G t(1-t) T - c5 i t^3 (1-t),
- N_1 = XN - E^3 m ib A DtN,  N_2 = N_1 - E^3 m ib D2N,  N_3 = XN - E^3 m ib (A + 1 - t) DtN + T^2 m (1-t) KN.

N_1, N_2, N_3 have 676, 688, 722 monomials, degrees (7,3,3,2,4), (7,3,3,2,4), (7,3,3,2,5) in (i, l, tau, sigma, t). Exact check: the polynomials produced by these formulas (nested-list arithmetic, Appendix A) are identical, coefficient by coefficient, to a second expansion that takes the formulas of 5.3 literally with r = 1/(1+i) and 1/(1+t) as extra symbols and then clears denominators (sympy sparse rings over Q), for all 15 pairs (c, j). The common denominators of the coefficients are D_j = 1000, 2000, 10000, 5000, 5000 for j = 0, ..., 4.

Since (1+i)^3 (1+t)^2 > 0 on Q, (R*c) is equivalent to N_{c,j} <= 0 on Q_j := [0,1/2] x [0,1] x [0,1/2] x [j/5,(j+1)/5] x [0,1/2] for all c, j.

### 7.3 The certificate (32 boxes)

A box is written as five triples (a, b, D0) for (i, l, tau, sigma, t), meaning [a/D0, (a+b)/D0]. The undivided box is Q_j = [(0,1,2), (0,1,1), (0,1,2), (j,1,5), (0,1,2)]. In every box below the first and last triples are (0,1,2) (i and t are never subdivided) and are omitted; listed are the triples for (l, tau, sigma).

| j | c | boxes (l; tau; sigma) |
|---|---|---|
| 0 | 1, 2, 3 | Q_0 undivided |
| 1 | 1, 2 | Q_1 undivided |
| 1 | 3 | (1,1,2;0,1,2;1,1,5), (0,1,2;3,1,8;1,1,5), (0,1,2;2,1,8;1,1,5), (0,1,2;0,1,4;1,1,5) |
| 2 | 1 | (1,1,2;0,1,2;2,1,5), (0,1,2;0,1,2;2,1,5) |
| 2 | 2 | Q_2 undivided |
| 2 | 3 | eight boxes, here with all five triples (i; l; tau; sigma; t): (0,1,2;1,1,2;0,1,2;2,1,5;0,1,2), (1,1,4;0,1,2;1,1,4;2,1,5;0,1,2), (0,1,4;0,1,2;3,1,8;2,1,5;0,1,2), (0,1,4;0,1,2;2,1,8;5,1,10;0,1,2), (0,1,4;0,1,2;5,1,16;4,1,10;0,1,2), (0,1,4;0,1,2;4,1,16;4,1,10;0,1,2), (0,1,2;1,1,4;0,1,4;2,1,5;0,1,2), (0,1,2;0,1,4;0,1,4;2,1,5;0,1,2) |
| 3 | 1 | (1,1,2;0,1,2;3,1,5), (0,1,2;0,1,2;3,1,5) |
| 3 | 2 | Q_3 undivided |
| 3 | 3 | (1,1,2;0,1,2;3,1,5), (0,1,2;3,1,8;3,1,5), (0,1,2;2,1,8;3,1,5), (0,1,2;0,1,4;3,1,5) |
| 4 | 1, 2 | Q_4 undivided |
| 4 | 3 | (1,1,2;0,1,2;4,1,5), (0,1,2;1,1,4;4,1,5), (0,1,2;0,1,4;4,1,5) |

Total 3 + 6 + 11 + 7 + 5 = 32 boxes. For each (c, j) the listed boxes cover Q_j (they are the leaves of a bisection tree; sum of volumes = 0.025 = vol Q_j in every case).

**Result (exact integer arithmetic, Appendix A).** For every (c, j) and every listed box, check(D_j N_{c,j}, box) is true. The integers that occur have at most 67 bits. For the six pairs (c, j) that are subdivided, check on the undivided Q_j is false, so the subdivision is needed. By Lemma B, N_{c,j} <= 0 on Q_j for all c, j. Hence (R*c).

How the boxes were found (not part of the proof): floating-point Bernstein coefficients, bisect along the coordinate that most reduces the positive part, 49 nodes in total.

**Theorem.** For every eps > 0 there is C with E[maxDeg(T_N)] <= C N^(7/20 + eps) for the 2-step walk tree, i.e. `expectMaxDeg 2 n <= C (n + 2)^(7/20 + eps)`.

*Proof.* Section 7 gives (R0) and (R*c) for R50; Lemma D gives (C+); Section 6 gives the side conditions; the conditional theorem of Section 4 with theta = 7/20 gives the bound. QED.

## 8. Cross-checks (evidence, not part of the proof)

New in round 5:

| check | result |
|---|---|
| N_{c,j} from 7.2 against the literal 5.3 formulas with denominators cleared (sympy, exact), 15 pairs | identical |
| `hom` identity D0^n p(x) = sum h_k u^k (1-u)^(n-k), 2000 random integer polynomials of degree <= 7, random boxes, exact | 0 failures |
| exact value of N_{c,j} at the 32 corners and 6 random rational points of each of the 32 boxes | all negative; largest -0.127 (piece 2 and 3), -5.1 (piece 0) |
| Lean kernel, piece j = 2, c = 1, 2, 3 (11 boxes) | accepted by `decide +kernel` |
| Lean kernel, negative control: c = 3, j = 2 on undivided Q_2 | rejected, as in Python |

From rounds 3 and 4 (floating point unless stated):

| check | result |
|---|---|
| version 6 interval branch-and-bound for (R*) with a cell-dependent beta: 168,040 cells evaluated, 84,060 accepted; rerun by the referee with constant beta = -21/4: 200,266 evaluated, 100,173 accepted, accepted volume 0.25 | independent confirmation of (R*c) by a different method |
| referee: 3,000,000 random points of Q, beta = -21/4 | sup max_c F_c = -0.0568 at i = 0, l = 0.61, tau = 0, sigma = 0.6, t = 0.5; admissible constants roughly [-5.5, -5.0] |
| formula of 5.3 against the definitions of 5.2 (differences of f), 200,000 random points (referee) | max difference 7.7e-13 |
| (C+) computed from its definition (true a_v, R_v, every attachment enumerated) on 6,000 random rooted trees of depth up to 4, 201 values of sigma | max of left - right = -0.10281, at the single vertex, equal to the exact (R0) value |
| exact Fractions, all states with k = 1 (child degree <= 40), k = 2 (<= 14), k = 3 (<= 9), k = 4 (<= 7), k = 5 (<= 6), worst corners, sigma in multiples of 1/40 (31,652 evaluations) | max -0.10643 at k = 4, children (1,1,2,2), sigma = 23/40 |
| exact drift of W_u on real trees from the definition of W_u and the true rates (author: 290 random trees, hub degree up to 640, and 11 trees built from near-binding branches with D up to 2000; referee: six process-grown trees of size 3000, all 18,000 vertices, and the binding configurations with all three triangle corners) | Dr[W_u] - 0.35 W_u <= 11.5 everywhere; about -0.10 per neighbour at the binding configurations for large D; error term E of Lemma H+ between 5 and 11.3 |
| rejection test at theta = 0.34 with the same certificate | fails, as it must |

Known limits of the method: round 2's LP found the depth-1 family infeasible at theta = 0.33 and feasible at 0.34; direct simulation puts the true exponent near 0.32-0.33.

## 9. Lean blueprint

### 9.1 Modules

All sums are `Finset` sums over `ParentVec n` and `Fin (n+2)`; reals enter through `Real.rpow` only in the last step.

1. `walkWeight_two_eq` (E1; compiled in round 4, referee report Section 4), `walkTreeProb_sum_one` (E2).
2. `attach_update_deg`, `attach_update_a`, `attach_update_R` (E4), by case analysis on `adj` after `initVec` / `lastParent`. **No Lean statement yet.**
3. `expect_succ`: E_{n+1}[X] = sum_t walkTreeProb 2 t * sum_u walkWeight 2 t u * X(t extended by u). **No Lean statement yet.**
4. `moment_recursion` (pure analysis): `one_add_mul_self_le_rpow_one_add` (Mathlib.Analysis.Convex.SpecificFunctions.Basic), `Real.mul_rpow`.
5. `maxDeg_le_sum_pow` and the p-th root step: `Real.pow_arith_mean_le_arith_mean_pow` (Mathlib.Analysis.MeanInequalitiesPow) with weights `walkTreeProb`.
6. `branch_decomposition`: Section 3. Only depth-1 data of each neighbour is needed for f, so no rooted-tree type is required: k_w = deg w - 1, child degrees = degrees of the other neighbours of w. **No Lean statement yet.**
7. `hub_identity`: Lemma H+ specialised to the depth-1 f. **No Lean statement yet.**
8. `triangle`, `lemma_M`, `lemma_D`: Section 5 (real algebra; `lemma_D` is a finite weighted sum).
9. `R0_exact`: five rational quadratics (`nlinarith` / explicit vertex form). `side_conditions`: Section 6 (`positivity`, `nlinarith`).
10. `R_star`, now in four parts:
    - 10a `BernCert` (definitions below, compiled): `addL`, `mulL`, `PR` (ring operations on nested rational lists), `buildN` (Section 7.2 as a program), `hom`, `PC.check`, `toInt`.
    - 10b `eval` for nested lists and the homomorphism lemmas `eval_add`, `eval_mul`, `eval_neg` (induction on lists); then `eval_buildN`: the real value of `buildN` at (i, l, tau, sigma, t) equals (1+i)^3 (1+t)^2 F_c. With the homomorphism lemmas this is `simp` followed by `field_simp; ring` on an identity whose two sides have the same structure (7.2 against 5.3); it can be split along KN, baseN, XN.
    - 10c `check_sound`: Lemma B. `hom_spec` (one variable, real coefficients, induction along the Horner recursion) and the induction on depth through the class instance. Statement: `PC.check p bs = true -> forall x in box bs, eval p x <= 0`. `toInt` needs an added test that every `(q * D).den = 1` (the Python reference asserts it; the Lean probe below does not check it yet).
    - 10d fifteen theorems `cert_j_c : checkAll ... = true := by decide +kernel`, plus the cover lemma for each list of boxes (each bisection is `x <= mid or mid <= x`).
11. `Main`: assemble with theta = 7/20.

Modules 1-9 and 11 are standard but long (the process calculus over `ParentVec` is the bulk and has no skeleton yet). Module 10 was the blocker in version 6 and is now routine.

### 9.2 Lean probe of module 10a/10d (scratch `lean_check`, `import Mathlib`, not saved, not submitted)

The following compiled with 0 errors. `cert_2_2` alone: 51.8 s for the whole file (includes the Mathlib import and the build of the polynomial inside the kernel). `cert_2_1` + `cert_2_3` + a negative control in one file: 302 s; the two certificates were accepted and the only error was the control, as intended. That is at most about 30 s per box, so at most about 16 minutes for all 32 boxes, with no optimisation (each box currently rebuilds the polynomial from rationals; building once in integers would be faster). The split between polynomial build and Bernstein transform was not measured. `decide +kernel` produces an `Eq.refl` proof checked by kernel reduction; it does not use `Lean.ofReduceBool`, so the axiom policy is respected (to be confirmed with `#print axioms` when the module is submitted).

```lean
import Mathlib
namespace BernCert

def addL {α : Type} (add : α → α → α) : List α → List α → List α
  | [], q => q
  | p, [] => p
  | a :: p, b :: q => add a b :: addL add p q

class PR (α : Type) where
  zero : α
  add : α → α → α
  mul : α → α → α
  neg : α → α

instance : PR ℚ := ⟨0, (· + ·), (· * ·), fun x => -x⟩

def mulL {α : Type} [PR α] : List α → List α → List α
  | [], _ => []
  | a :: p, q => addL PR.add (q.map (PR.mul a)) (PR.zero :: mulL p q)

instance {α : Type} [PR α] : PR (List α) := ⟨[], addL PR.add, mulL, fun p => p.map PR.neg⟩

abbrev L5 := List (List (List (List (List ℚ))))
structure Q5 where
  p : L5
instance : Add Q5 := ⟨fun a b => ⟨PR.add a.p b.p⟩⟩
instance : Mul Q5 := ⟨fun a b => ⟨PR.mul a.p b.p⟩⟩
instance : Neg Q5 := ⟨fun a => ⟨PR.neg a.p⟩⟩
instance : Sub Q5 := ⟨fun a b => ⟨PR.add a.p (PR.neg b.p)⟩⟩
def k (q : ℚ) : Q5 := ⟨[[[[[q]]]]]⟩
def vi : Q5 := ⟨[[], [[[[1]]]]]⟩
def vl : Q5 := ⟨[[[], [[[1]]]]]⟩
def vtau : Q5 := ⟨[[[[], [[1]]]]]⟩
def vs : Q5 := ⟨[[[[[], [1]]]]]⟩
def vt : Q5 := ⟨[[[[[0, 1]]]]]⟩
def sc (c : ℚ) (X : Q5) : Q5 := X * k c

def buildN (pj0 dj sj sig0 : ℚ) : Q5 × Q5 × Q5 :=
  let c1 : ℚ := 383/50; let c2 : ℚ := 259/50; let c3 : ℚ := 21/50; let c4 : ℚ := 141/50
  let c5 : ℚ := 383/50; let c6 : ℚ := 120/50; let c7 : ℚ := -400/50; let c8 : ℚ := -159/50
  let c9 : ℚ := 400/50; let c10 : ℚ := 400/50
  let th : ℚ := 7/20; let beta : ℚ := -21/4
  let i := vi; let l := vl; let tau := vtau; let s := vs; let t := vt
  let one := k 1
  let ib := one - i
  let L := l * ib
  let m := ib - L
  let A := L + m * tau
  let h := s - k sig0
  let pp := k dj + sc sj h
  let ps := k pj0 + sc dj h + sc (sj/2) (h * h)
  let E := one + i
  let T := one + t
  let G := k c3 + sc c8 i + sc c7 L + sc (2*c5) A
  let PL := k c4 + sc c9 i + sc (2*c6) L + sc c7 A
  let P := k c1 + sc c2 i + sc c3 A + sc c4 L + sc c5 (A*A) + sc c6 (L*L) + sc c7 (A*L)
            + sc c8 (i*A) + sc c9 (i*L) + sc c10 (i*i)
  let uA := one - A
  let uL := one - L
  let dP1 := sc (-c2) i + sc c3 uA + sc c4 uL + sc (2*c5) (A*uA) + sc (2*c6) (L*uL)
            + sc c7 (A*uL + L*uA) + sc c8 (i*uA - A*i) + sc c9 (i*uL - L*i) - sc (2*c10) (i*i)
  let dP2 := sc c5 (i*(uA*uA)) + sc c6 (i*(uL*uL)) + sc c7 (i*(uA*uL)) - sc c8 ((i*i)*uA)
            - sc c9 ((i*i)*uL) + sc c10 (i*(i*i))
  let KN := E*dP1 + dP2 + (E*E)*(i*(P - pp))
  let D1 := ib * (sc (-(1/2)) G - PL + sc (c5/4 + c6 + c7/2) i)
  let f := one + ib*P
  let E3 := E*(E*E)
  let T2 := T*T
  let baseN := E3*(A*(one + ps) + pp*(A*(one - s)) - sc th (f + ps) + L*(A*D1)) + (s + A)*(i*KN)
  let XN := T2*(baseN + E3*(m * sc beta (tau - t)))
  let t2 := t*t
  let DtN := G*(t2*T) - sc c5 (i*(t2*t2))
  let D2N := G*(t*((one - t)*T)) - sc c5 (i*((t2*t)*(one - t)))
  let mib := m*ib
  let N1 := XN - E3*(mib*(A*DtN))
  let N2 := N1 - E3*(mib*D2N)
  let N3 := XN - E3*(mib*((A + one - t)*DtN)) + T2*(m*((one - t)*KN))
  (N1, N2, N3)

class PC (α : Type) where
  zero : α
  add : α → α → α
  smul : ℤ → α → α
  check : α → List (ℤ × ℤ × ℤ) → Bool

instance : PC ℤ := ⟨0, (· + ·), (· * ·), fun c _ => decide (c ≤ 0)⟩

def homStep {α : Type} [PC α] (a b D0 : ℤ) (c : α) (st : List α × List ℤ) : List α × List ℤ :=
  (addL PC.add (st.2.map (fun z => PC.smul z c))
        (addL PC.add (PC.zero :: st.1.map (PC.smul (a + b))) (st.1.map (PC.smul a))),
   addL (· + ·) (0 :: st.2.map (D0 * ·)) (st.2.map (D0 * ·)))

def hom {α : Type} [PC α] (a b D0 : ℤ) (p : List α) : List α :=
  (p.foldr (homStep a b D0) ([], [1])).1

instance {α : Type} [PC α] : PC (List α) :=
  ⟨[], addL PC.add, fun z p => p.map (PC.smul z),
   fun p bs => match bs with
     | [] => false
     | (a, b, D0) :: bs' => (hom a b D0 p).all (fun q => PC.check q bs')⟩

def toInt (D : ℚ) (p : L5) : List (List (List (List (List ℤ)))) :=
  p.map (·.map (·.map (·.map (·.map (fun q => (q * D).num)))))

def N2j : Q5 × Q5 × Q5 := buildN (3021/500) (223/50) (103/10) (2/5)

def checkAll (p : L5) (D : ℚ) (leaves : List (List (ℤ × ℤ × ℤ))) : Bool :=
  leaves.all (fun bx => PC.check (toInt D p) bx)

theorem cert_2_2 :
    PC.check (toInt 10000 N2j.2.1.p) [(0,1,2),(0,1,1),(0,1,2),(2,1,5),(0,1,2)] = true := by
  decide +kernel

theorem cert_2_1 : checkAll N2j.1.p 10000
    [[(0,1,2),(1,1,2),(0,1,2),(2,1,5),(0,1,2)], [(0,1,2),(0,1,2),(0,1,2),(2,1,5),(0,1,2)]] = true := by
  decide +kernel

theorem cert_2_3 : checkAll N2j.2.2.p 10000
    [[(0,1,2),(1,1,2),(0,1,2),(2,1,5),(0,1,2)],
     [(1,1,4),(0,1,2),(1,1,4),(2,1,5),(0,1,2)],
     [(0,1,4),(0,1,2),(3,1,8),(2,1,5),(0,1,2)],
     [(0,1,4),(0,1,2),(2,1,8),(5,1,10),(0,1,2)],
     [(0,1,4),(0,1,2),(5,1,16),(4,1,10),(0,1,2)],
     [(0,1,4),(0,1,2),(4,1,16),(4,1,10),(0,1,2)],
     [(0,1,2),(1,1,4),(0,1,4),(2,1,5),(0,1,2)],
     [(0,1,2),(0,1,4),(0,1,4),(2,1,5),(0,1,2)]] = true := by
  decide +kernel

end BernCert
```

In `buildN` the helper `sc c X` multiplies with the constant on the right; this reproduces the operand order of the Python reference, so both produce the same nested lists (same formal degrees) and the same boxes work.

## 10. What a referee should attack

1. Lemma B and whether `hom` / `check` (Python Appendix A, Lean 9.2) compute what Lemma B says. In particular the Horner recursion on binary forms and the handling of lists of unequal length in `addL`.
2. Section 7.2: N = (1+i)^3 (1+t)^2 F_c. The two expansions that were compared both start from the formulas of 5.3.
3. Whether the 32 boxes cover the five Q_j (Section 7.3).
4. Unchanged from version 6 and already audited once: Lemma H+ and Section 3; the triangle of 5.1 and Lemma M; the algebra of 5.3; (P4) and the side conditions of Section 6.
5. Whether Phase B may start without Lean statements for modules 2, 3, 6, 7 (they are the first thing `proof_compile_blueprint` would have to write).

## Appendix A: reference implementation of the exact certificate (Python, Fractions and integers; about 9 s for all 15 polynomials including the box search)

```python
from fractions import Fraction as Fr
from math import lcm
CC=[383,259,21,141,383,120,-400,-159,400,400]; DPS=[-400,-166,223,326,388,400]
def add(a,b,d):
    if d==0: return a+b
    return [(add(a[k],b[k],d-1) if (k<len(a) and k<len(b)) else (a[k] if k<len(a) else b[k])) for k in range(max(len(a),len(b)))]
def zero(d): return Fr(0) if d==0 else []
def mul(a,b,d):
    if d==0: return a*b
    if not a: return []
    return add([mul(a[0],x,d-1) for x in b],[zero(d-1)]+mul(a[1:],b,d),d)
def neg(a,d): return -a if d==0 else [neg(x,d-1) for x in a]
class Q5:
    def __init__(s,p): s.p=p
    def __add__(s,o): return Q5(add(s.p,c_(o).p,5))
    __radd__=__add__
    def __mul__(s,o): return Q5(mul(s.p,c_(o).p,5))
    __rmul__=__mul__
    def __neg__(s): return Q5(neg(s.p,5))
    def __sub__(s,o): return s+(-c_(o))
    def __rsub__(s,o): return c_(o)+(-s)
def c_(x): return x if isinstance(x,Q5) else Q5([[[[[Fr(x)]]]]])
vi=Q5([[],[[[[Fr(1)]]]]]); vl=Q5([[[],[[[Fr(1)]]]]]); vtau=Q5([[[[],[[Fr(1)]]]]]); vs=Q5([[[[[],[Fr(1)]]]]]); vt=Q5([[[[[Fr(0),Fr(1)]]]]])
def params(j):
    dps=[Fr(x,50) for x in DPS]; cum=[Fr(0)]
    for jj in range(5): cum.append(cum[-1]+(dps[jj]+dps[jj+1])/2*Fr(1,5))
    return Fr(353,50)+cum[j], dps[j], (dps[j+1]-dps[j])*5, Fr(j,5)
def build(j):
    c1,c2,c3,c4,c5,c6,c7,c8,c9,c10=[Fr(x,50) for x in CC]
    th=Fr(7,20); beta=Fr(-21,4); pj0,dj,sj,sig0=params(j)
    i,l,tau,s,t=vi,vl,vtau,vs,vt
    ib=1-i; L=l*ib; m=ib-L; A=L+m*tau
    h=s-sig0; pp=dj+h*sj; ps=pj0+h*dj+h*h*(sj/2)
    E=1+i; T=1+t
    G=c3+c8*i+c7*L+2*c5*A
    PL=c4+c9*i+2*c6*L+c7*A
    P=c1+c2*i+c3*A+c4*L+c5*(A*A)+c6*(L*L)+c7*(A*L)+c8*(i*A)+c9*(i*L)+c10*(i*i)
    uA=1-A; uL=1-L
    dP1=(-c2)*i+c3*uA+c4*uL+(2*c5)*(A*uA)+(2*c6)*(L*uL)+c7*(A*uL+L*uA)+c8*(i*uA-A*i)+c9*(i*uL-L*i)-(2*c10)*(i*i)
    dP2=c5*(i*(uA*uA))+c6*(i*(uL*uL))+c7*(i*(uA*uL))-c8*((i*i)*uA)-c9*((i*i)*uL)+c10*(i*(i*i))
    KN=E*dP1+dP2+(E*E)*(i*(P-pp))
    D1=ib*((-Fr(1,2))*G-PL+(c5/4+c6+c7/2)*i)
    f=1+ib*P
    E3=E*(E*E); T2=T*T
    baseN=E3*(A*(1+ps)+pp*(A*(1-s))-th*(f+ps)+L*(A*D1))+(s+A)*(i*KN)
    XN=T2*(baseN+E3*(m*((tau-t)*beta)))
    t2=t*t
    DtN=G*(t2*T)-c5*(i*(t2*t2))
    D2N=G*(t*((1-t)*T))-c5*(i*((t2*t)*(1-t)))
    mib=m*ib
    N1=XN-E3*(mib*(A*DtN))
    N2=N1-E3*(mib*D2N)
    N3=XN-E3*(mib*((A+1-t)*DtN))+T2*(m*((1-t)*KN))
    return [N1.p,N2.p,N3.p]
def smul(z,a,d): return z*a if d==0 else [smul(z,x,d-1) for x in a]
def hom(box,p,d):                      # p: list of depth-(d-1) integer polynomials
    a,b,D0=box; G=[]; Yp=[1]
    for c in reversed(p):
        mulX=add([([] if d-1>0 else 0)]+[smul(a+b,x,d-1) for x in G],[smul(a,x,d-1) for x in G],d) if G else []
        G=add([smul(z,c,d-1) for z in Yp],mulX,d)
        Yp=[D0*((Yp[k-1] if k>0 else 0)+(Yp[k] if k<len(Yp) else 0)) for k in range(len(Yp)+1)]
    return G
def check(p,boxes,d):
    if d==0: return p<=0
    return all(check(q,boxes[1:],d-1) for q in hom(boxes[0],p,d))
def toint(p,D,d):
    if d==0:
        x=p*D; assert x.denominator==1; return int(x)
    return [toint(x,D,d-1) for x in p]
# usage: p = build(j)[c-1]; D = lcm of coefficient denominators (Section 7.2);
#        all(check(toint(p,D,5), box, 5) for box in BOXES[j][c])   with the boxes of Section 7.3
```

## Appendix B: history

Round 1 (manuscript 5): multiplicative tilt h(a_u) * sum f, forced a threshold 3/5 and had no margin with depth-1 information. Round 2: additive tilt (this manuscript), float candidates from a sampled LP. Round 3: rounding to R50, Lemma M, Lemma D, exact (R0), interval branch-and-bound for (R*) with 84,060 cells (floating point, not replayable in Lean). Round 4 (referee): no mathematical error found; one constant multiplier beta = -21/4 suffices; E1 compiles in Lean; not approved because (R*) had no kernel-checkable form and modules 2, 3, 6, 7 had no Lean statements. Round 5: with the constant multiplier (R*c) is 15 polynomial inequalities; Bernstein sign certificates prove them exactly on 32 boxes; checker written in Lean and one complete sigma-piece accepted by the kernel. The interval branch-and-bound of version 6 is no longer part of the proof.

## Referee report
# Referee report, manuscript 7 (v6), round 4

**Verdict: needs_revision.** I could not break the mathematics. Every paper step re-derives, every number reproduces, and independent code agrees with the manuscript. It is not approved because approval starts Phase B, and the central inequality (R*) has no form the Lean kernel can check (the manuscript says so itself in Section 9 item 10), and the process-calculus modules have no Lean statements yet. One new finding below (constant multiplier) simplifies (R*) and should go into the revision.

## 1. What I checked and found correct

All code below was written by me independently unless stated; run in `math_python`.

1. **Challenge.lean vs Section 1.** E1, E2 and E4 hold exactly (Fractions, literal `walkProb` recursion with the Challenge's `adj`/`deg`) on 80 random histories with n <= 12, plus one attachment each: 0 mismatches. E1 is also machine-checked in Lean, see Section 4.
2. **Hand re-derivation, line by line, no error found:** Proposition R (Taylor constant, the absorption into q = p(theta+eps), the Bernoulli step, the sum over birth times); Section 3 (R_w(T) = sigma + R_w(B_w), a_w(T) = a_w(B_w) + i_w/D, R_u(T) = sum a_w(B_w) + sigma); Lemma H+ cases (i)-(iv) including the three error terms; (P1)-(P4) in Section 4; the three update rules and the triangle with corners (0,0), (0,e-1), (e-1,(e-1)/e) in 5.1; Lemma M; every identity of 5.3 (c/i = r dP + i r P with dP = (P'-P)/i, K, D1, Dt, D2, H1-H3); Lemma D including m = 0 and B = pt; the side conditions of Section 6 (4 c5 c6 - c7^2 = 1192/125, P >= 607/100).
3. **(R0) exact:** c_0 = 1559/200, sup = -105893/1030000 at sigma = 0.5398, min psi = 56272/9725. All as stated.
4. **Appendix A rerun verbatim:** (168040, 84060, -1.083e-05) in 17 s. I added an accumulator for the volume of accepted cells: 0.2500000000 = volume of the box, so coverage holds independently of the bisection bookkeeping.
5. **Formula of 5.3 against the definitions of 5.2** (my own evaluator built from differences of f): 200,000 random points, max |max_c F_c - definition| = 7.7e-13.
6. **Interval and automatic-differentiation enclosures:** for all 15 combinations (sigma piece, c), 400 random boxes each with widths from 1e-3 to 0.25 of the range, 60 points per box including box corners: the value enclosure and all five partial-derivative enclosures were compared with sympy symbolic derivatives. 360,000 point evaluations, zero violations. The mean-value bound is therefore sound as implemented.
7. **Floating point is not a risk.** Rerun with the widening raised from 1e-14 to 1e-10 and the acceptance margin from 1e-5 to 1e-3: still terminates with nothing left (169,474 evaluated, 84,777 accepted, volume 0.25). Rounding errors would have to be 10^4 times larger than IEEE to matter.
8. **Independent search for a violation of (R*):** concave envelope in t on an 81-point grid, 225,000 random (i, l, tau, sigma) plus local refinement from the best 400. Largest value found -0.09989 at i -> 0, l = 0, tau = 0.289, sigma = 0.433. No positive value. Agrees with the manuscript's -0.0996 / -0.100.
9. **Exact drift of W_u on real trees** (my own code, from the definition of W_u and the true rates R_v(T), no use of Lemma H+ or M):
   - six trees of size 3000 grown by the 2-step process, all 18,000 vertices: max of Dr[W_u] - 0.35 W_u is 8.16, attained at degree 4-5; at the maximum-degree vertex (degree 32-55) it is between -1.1 and -14.4;
   - star, D = 2000: -0.0998 per neighbour (manuscript -0.0998);
   - 44% leaves + neighbours with children (1,1,2,2), grandchildren leaves, D = 2000: -0.1043 (manuscript -0.1046);
   - the same with the degree-2 children at the other two triangle corners (grandchild a hub of 900 leaves; grandchild of degree 31 with children of degree 31), D = 300: -0.376 and -0.213;
   - k = 4 with 1 or 2 leaf children and the rest of degree 2, sigma = 0.50, 0.56, 0.62, all three corner types, D = 300: between -0.086 and -0.705 per neighbour (these include the O(1)/D error term).
   No tree with positive drift per neighbour at large D.

## 2. Why this is not approved

**B1 (blocking). (R*) cannot be checked by Lean.** The verification is 8 million floating-point box evaluations. Lean needs exact arithmetic, `native_decide` is excluded by the axiom policy, and kernel evaluation cannot do this volume. Until a certificate exists whose check the kernel can run, Phase B cannot close the root theorem. The true exponent is near 0.32-0.33, so any Lyapunov certificate at 7/20 has relative margin below about 8%; the inequality will stay computation-heavy whatever family is used. The revision must show a measured, not estimated, Lean cost.

**B2 (blocking). No Lean statements for modules 2, 3, 6, 7.** `expect_succ` for `walkTreeProb`, the attach-update lemmas for `adj`/`deg` of an extended `ParentVec`, the branch data of a neighbour, and the hub identity are described in words only. Approval requires a skeleton (definitions + statements with `sorry`) that compiles through `lean_check`.

**B3.** Modules 7-9 depend on the exact certificate, which will probably change when B1 is solved (see Section 3). They should not be formalized before the certificate is frozen. Modules 1-5 are independent of it and can start now.

## 3. New finding: one constant multiplier suffices

(R*) asks for a beta depending on (i, l, tau, sigma). **beta = -21/4 works everywhere.**

- Appendix A with `beta` replaced by the constant -5.25 (no other change, widening 1e-14, margin 1e-5): terminates with nothing left; 200,266 cells evaluated, 100,173 accepted, accepted volume 0.25, largest cell-centre value -0.0657.
- 3,000,000 random points of the 5-box, 16% of each coordinate placed on the faces: sup of max_c F_c is -0.0568 at beta = -5.25 (at i = 0, l = 0.61, tau = 0, sigma = 0.6, t = 0.5). For other constants: -0.011 at -5.0, -0.054 at -5.2, -0.047 at -5.3, -0.007 at -5.5; positive at -4.9 (+0.014) and -5.6 (+0.014). So the admissible window is roughly [-5.5, -5.0].

Consequences for the revision:

- (R*) becomes a statement with universal quantifiers only: F_c(i, l, tau, sigma, t; -21/4) <= 0 on the box Q for c = 1, 2, 3. Lemma D is unchanged (it never used that beta varies).
- After multiplying by (1+i)^3 (1+t)^2 > 0 these are 15 polynomial inequalities (3 values of c x 5 pieces of sigma) on boxes, of degree 2 in sigma and 5 in t. That is the input format for Bernstein-coefficient or Positivstellensatz certificates, with no per-cell data.
- Cost: the margin drops from 0.100 to about 0.057.

## 4. Lean: E1 compiles

The round 3 timeouts were caused by the `rfl` unfolding, not by the project LSP. This compiles against `import Challenge` with 0 errors and 0 `sorry` (49 s cold, 1 s warm):

```lean
import Challenge
open FriendTree FriendTreeQ8Even2
namespace RefereeProbe

lemma walkProb_one {n : ℕ} (t : ParentVec n) (v u : Fin (n + 2)) :
    walkProb t 1 v u = if adj t v u then (1 : ℚ) / (deg t v : ℚ) else 0 := by
  simp only [walkProb]
  rw [Finset.sum_eq_single v]
  · simp
  · intro b _ hb
    simp [Ne.symm hb]
  · simp

noncomputable def aRet {n : ℕ} (t : ParentVec n) (w : Fin (n + 2)) : ℚ :=
  (∑ v : Fin (n + 2), if adj t v w then (1 : ℚ) / (deg t v : ℚ) else 0) / (deg t w : ℚ)

lemma walkWeight_two_eq {n : ℕ} (t : ParentVec n) (u : Fin (n + 2)) :
    walkWeight 2 t u =
      (1 / ((n + 2 : ℕ) : ℚ)) * ∑ w : Fin (n + 2), if adj t w u then aRet t w else 0 := by
  unfold walkWeight
  congr 1
  have h2 : ∀ v : Fin (n + 2), walkProb t 2 v u =
      ∑ w : Fin (n + 2), if adj t w u then walkProb t 1 v w / (deg t w : ℚ) else 0 := by
    intro v
    simp only [walkProb]
  simp only [h2]
  rw [Finset.sum_comm]
  refine Finset.sum_congr rfl ?_
  intro w _
  by_cases hw : adj t w u = true
  · simp only [hw, ite_true, aRet, walkProb_one]
    rw [← Finset.sum_div]
  · simp [hw]

end RefereeProbe
```

It was checked only, not saved or submitted. `aRet` sums over v with `adj t v w`; symmetry of `adj` is still to be proved where the manuscript's a_w is used.

## 5. Smaller points to fix in the text

1. Section 7 should report the accepted volume (0.25) as the coverage check, and the 1e-10 / 1e-3 rerun as the floating-point argument. The present argument does not cover the operations that are not widened: the constant c5/4 + c6 + c7/2, the cumulative sums in `PJ0`, theta = 0.35 as a float, and the final sum `b.v.hi + sum(cs)`. They are harmless (item 7 above) but the text claims more than it shows.
2. The sigma pieces are selected with float knots (3 * 0.2 = 0.6000000000000001). Harmless by continuity of psi and psi'; say so, or use rational knots in the final checker.
3. Section 8, last table: state that the last column is computed, not bounded; the bound is K_0 of Lemma H+.
4. Section 9 item 10 option (b) proposes replacing psi by one polynomial. With the constant multiplier this is the natural next experiment; report the margin it leaves.

## 6. What the next version must contain to be approved

1. (R*) in the constant-multiplier form, with an exact-rational certificate and a checker that runs in the Lean kernel on at least one complete piece, with measured time and a total projected from it.
2. A compiling Lean skeleton for modules 1-9 and 11 with every statement written out.
3. The certificate frozen (coefficients, psi, beta) before modules 7-9 are started.

## 7. Limits of this review

Items 8 and 9 of Section 1 are sampling and cannot prove (R*); the proof of (R*) still rests on the branch-and-bound, which I audited and reran but did not re-implement in exact arithmetic. The constant-multiplier result rests on the same verifier. Nothing was formalized apart from the E1 probe.
