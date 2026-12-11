# DRAFT (incomplete): the asymptotic bridge B1'' via a lower process with conditionally independent clusters and gift deficits that decay with the root's age (Lemmas J, V, K, G proved on paper; averaging over the direct clock and the bootstrap are open)

status: drafting | referee: 

## Critical bridge
OPEN, NOT PROVED (B2). For the lower process N^- of sec. 5 (clusters independent given the root's direct clock F), prove for all s in (S0, T], under the stopping hypothesis H_a <= 0 on (0,T] and the induction hypothesis C' <= 1.07 on (S0, s): Y(s) E[1/(1+N^-(s))] <= J(R(s)) / (1 - gap(s)) + err(s) <= 1.07, with gap(s) <= X(s) m(s) I_g(s) / Y(s), R(s) <= kappa(s) m(s)/(p s) + m(s)/Y(s), err negligible. Three unproved steps: (O1) averaging the conditional bound of Lemma J over F (mu_F is a nonlinear functional of the direct clock through 1/(1+N_dir)); (O2) certified bounds for X(s) = q^2 int_0^s [r xi(r) + Y(r) zeta(r)/p] dr (xi, zeta from the bracket of manuscript 1 on (0,S0], by induction beyond); (O3) Var A in the cluster second moment. Estimated sizes (uncertified closure numerics, guessed X = 0.25): gap = 1.4%, R = 0.019 to 0.032, bound on C' about 1.03 to 1.05 at s = 400, decaying like s^(a-1). Referee: attack Lemma G (sec. 4) first, in particular the independence of (Pi_c, G_c) from c's own subtree given F and that the term N^up - N^in is only paid after a gift; then sec. 5 (d)-(e) and Lemma K, which nobody but the author has read.

# STATUS: DRAFT v2 - NOT a proof of the theorem

This is a companion to manuscript 1 (v6). It does not prove the challenge theorem. It attacks the one bridge manuscript 1 leaves open, B1'' (`C'(s) <= 1.07` for `s > 400`), and replaces its four sub-items by one narrower bridge B2 (sec. 6). Proved here on paper: Lemmas J, V, K, G. A subagent of a different model audited J, V, G and sec. 7 (sec. 8); Lemma K and sec. 5 (d)-(f) have been read by nobody but the author. Open: the three steps O1-O3 of sec. 6 and the bootstrap. Nothing was formalized in Lean.

Tags: **[PROVED]** full argument here; **[IMPORTED]** from manuscript 1; **[NUMERICAL]** floating point, not certified; **[OPEN]**.

## 0. Imported setting [IMPORTED from manuscript 1, secs. 1-3]

p = 5/6, q = 1/6. Inert root rho with degree D(s) = 1 + N(s); k(s) = q E[1/D(s)]; v = p + k*v; Y = int v; m = v/p = 1 + U (so m = 1 + k*m, m nondecreasing, m(0) = 1); K(s) := int_0^s k. Clocks: each vertex has a direct clock of rate p; each ordered adjacent pair (w -> u) a clock of rate q with uniform marks U, creating a child of u iff U <= 1/deg(w).

- **Lemma M / Cor. M1.** If systems A and B for the same vertex c use the same clocks and B receives extra children of c (gifts), then deg_B(c) >= deg_A(c), with equality until the first gift. Every vertex x has an inert system D^in_x, a function of the clocks inside x's potential subtree only, with deg(x) >= D^in_x in every system containing x.
- **Upper cluster process N^up.** Immigrants at the points of rho's direct clock; every individual x has offspring at the points of (x -> rho) with U <= 1/D^in_x(age). N <= N^up, E N^up = Y, cluster mean m(u).
- **Lemma A'.** With C'(s) = Y(s) k(s)/q: if H_a(t) = t v(t) - (1+a) Y(t) has a first zero T, then p/q <= Phi_w(T) for every nonincreasing w >= C'(s) s^{-a}.
- **Stopping hypothesis (SH_T).** H_a <= 0 on (0,T]. Then Y(t)/t^{1+a} is nonincreasing on (0,T] and v(t) <= (1+a) Y(t)/t. Always: v nondecreasing, so Y(t) <= t v(t) and Y(t)/t is nondecreasing.

Manuscript 1 needs: C'(s) <= 1.07 for S0 < s <= T under (SH_T), with S0 = 400.

## 1. Lemma J - reciprocal of a sum of independent clusters [PROVED]

Let N = sum_i S_i with the S_i independent, values in {0,1,2,...} (finitely many, or Poisson many: a Poisson cluster process). Put mu = sum E S_i, F = sum E[S_i(S_i - 1)], r = F/mu^2, and J(r) := int_0^{1/r} exp(-t + r t^2/2) dt. Then

    mu * E[1/(1+N)] <= J(r) + mu * exp(-1/(2r))        if mu <= F,
    mu * E[1/(1+N)] <= int_0^mu exp(-t + r t^2/2) dt    if mu > F.

Proof. E[1/(1+N)] = int_0^1 E z^N dz. Put x = 1 - z. For integer S >= 0, 1 - (1-x)^S >= S x - S(S-1) x^2/2 (Bonferroni), and x -> 1 - E z^S is nondecreasing. With prod(1 - a_i) <= exp(-sum a_i) (an equality in the Poisson case): E z^N <= exp(-phi(x)), phi nondecreasing, phi(x) >= x mu - x^2 F/2. Let x0 = min(1, mu/F). On [0,x0] use the quadratic bound; on [x0,1] use phi(x) >= phi(x0). If mu <= F the second piece is at most exp(-mu^2/(2F)). Substitute t = x mu. QED.

Values: J(0.005) = 1.0051, J(0.01) = 1.0103, J(0.02) = 1.0213, J(0.03) = 1.0332, J(0.04) = 1.0462, J(0.05) = 1.0608, J(0.08) = 1.1154. For Poisson many geometric clusters the bound is within 1e-4 of the exact value when r <= 0.02.

**What it replaces.** Manuscript 1, sec. 7 split B1'' into (2) a variance bound, (3) a lower-tail bound P(N < c EN) << 1/EN and (4) a superlinear lower bound on Y. A second moment of N alone cannot bound E[1/(1+N)] (a two-point law on {1, x} has E[1/X] of order Var/mu^2, not 1/mu). Lemma J gets the exponential lower tail from independence of clusters, so items 2 and 3 become one number r. Item 4 is removed by Lemma V.

## 2. Lemma V - variance ratio without a lower bound on Y [PROVED]

For nondecreasing m on [0,s] and Y(s) = p int_0^s m:

    p int_0^s m(u)^2 m(s-u) du <= Y(s)^2 m(s) / (p s).

Proof. Chebyshev's integral inequality for the nondecreasing m^2 and the nonincreasing u -> m(s-u): int m^2 m(s-.) <= (1/s)(int m^2)(int m); and int m^2 <= m(s) int m. QED.

So R2(s) := p int m(u)^2 m(s-u) du / Y(s)^2 <= m(s)/(p s), and under (SH_T), for S0 <= s <= T,

    R2(s) <= (1+a) Y(s)/(p^2 s^2) <= (1+a) Y(S0) S0^{-1-a} s^{a-1} / p^2.

Only the upper bound Y(s) <= Y(S0)(s/S0)^{1+a} is used, which the stopping hypothesis gives for free. [NUMERICAL] the bound is within 35% of R2: closure runs give R2 = 0.0090 to 0.0105 against m/(ps) = 0.0117 to 0.0144 at s = 400.

## 3. Lemma K - kernel mass under the stopping hypothesis [PROVED; not audited]

Under (SH_T), for 0 < u < s <= T: K(u) <= (1+a) (s/(s-u))^a. Hence K(u) <= (1+a) 2^a for u <= T/2 and K(T) <= (1+a) 2^a + (q/p) ln 2 (= 2.08 at a = 0.435).

Proof. v(s) >= int_0^u k(r) v(s-r) dr >= K(u) v(s-u). v(s) <= (1+a)Y(s)/s; v(s-u) >= Y(s-u)/(s-u); Y(s-u) >= Y(s)((s-u)/s)^{1+a}. For the last claim, k(r) <= q/(p r). QED.

If also C' <= c on (S0, s], then K(s) <= K(S0) + c q (S0/Y(S0)) ln(s/S0), because Y(r) >= Y(S0) r/S0. With the closure values at S0 = 400 this is K(s) <= 0.9 + 0.06 ln(s/400).

## 4. Lemma G - gift deficit of a child, given the root's direct clock [PROVED; audited once; Monte Carlo consistent]

Let F be the sigma-field of rho's direct clock, N_dir(t) its counting process, gamma(t) := 1/(1 + N_dir(t)). Since D_rho(t) >= 1 + N_dir(t), every gift from rho to a child c is a point of

    Pi_c := { points of (rho -> c) at times t with U <= gamma(t) }.

Given F, Pi_c is a Poisson process of rate q gamma(t), and it is independent of all clocks inside c's potential subtree. (The true gift rate q/D_rho depends on c's subtree through the return sends; the threshold gamma does not. The auditor asked for this to be explicit.)

For a child c of rho born at b, let A be c's inert system and B c's true subtree. Let N^in_c = children of c in A, N^up_c = upper cluster process of c started by c's direct clock, G_c = total size of the upper clusters started by the points of Pi_c (individuals that are not real vertices get fresh clocks).

**Lemma G.** Pathwise, for every age r,

    deg_B(c) - deg_A(c) <= Delta+_c(r) := 1[Pi_c hits [b, b+r]] * (N^up_c(r) - N^in_c(r)) + G_c(r),

and given F the pair (Pi_c, G_c) is independent of (N^up_c, N^in_c).

Proof. A child of c in B is created by c's direct clock (an immigrant of N^up_c), by a gift (a point of Pi_c, an immigrant of G_c), or at a point of (x' -> c) with U <= 1/deg_B(x') <= 1/D^in_{x'} for an existing child x', in which case it is an offspring of x' in the upper process, in the family of x'. By induction over clock points, children_B(c) lies in the union of the two families. The same argument without gifts puts children_A(c) inside the N^up_c family. Hence the difference is at most (N^up_c - N^in_c) + G_c. By Lemma M the two systems coincide before the first gift, and gifts lie in Pi_c, so the difference is 0 when Pi_c has no point yet; and then G_c = 0 too. Independence: (N^up_c, N^in_c) is a function of c's direct clock and of clocks inside the subtrees of N^up_c-individuals (including the clocks (c -> x) and (x -> c)); (Pi_c, G_c) is a function of F, of the clock (rho -> c) and of the fresh clocks of G-individuals. QED.

**Corollary G1.** With xi(r) := E[(N^up(r) - N(r))/(1+N(r))^2] and zeta(r) := E[1/(1+N(r))^2] for the inert root,

    q E[ 1/D^in_c(r) - 1/(D^in_c(r) + Delta+_c(r)) | F ] <= q [ pi_b(r) xi(r) + Gamma_b(r) zeta(r) ] <= gamma(b) chi(r),

    pi_b(r) = 1 - exp(-q int_b^{b+r} gamma) <= q gamma(b) r,   Gamma_b(r) = q int_0^r gamma(b+u) m(r-u) du <= q gamma(b) Y(r)/p,

    chi(r) := q^2 [ r xi(r) + Y(r) zeta(r)/p ],   X(s) := int_0^s chi.

(Uses 1/D - 1/(D+Delta) <= Delta/D^2 and the independence.) So a child born when the root has N_dir(b) direct children loses kernel mass at most X/(1 + N_dir(b)): the deficit decays with the root's age.

[NUMERICAL] Subagent Monte Carlo with constant gift rate g (B forked from A at the first gift; 168,800 samples; simulator matches the known E[1/D] and EN at s = 1, 2, 3, 5). delta = E[1/D_A - 1/D_B]:

| g | r | delta | second term g Y zeta/p | delta / second term |
|---|---|---|---|---|
| 1/12 | 2 | 0.02871 +- 0.00029 | 0.0569 | 0.504 |
| 1/12 | 4 | 0.02315 +- 0.00023 | 0.0422 | 0.548 |
| 1/12 | 6 | 0.01606 +- 0.00016 | 0.0268 | 0.599 |
| 1/60 | 2 | 0.00614 +- 0.00014 | 0.0114 | 0.539 |
| 1/60 | 4 | 0.00502 +- 0.00011 | 0.0084 | 0.594 |
| 1/60 | 6 | 0.00354 +- 0.00008 | 0.0054 | 0.660 |

The bound holds with a factor 1.5 to 2 to spare at these ages; the ratio rises with r, so the slack is not uniform. Not checked: r >= 8, and a non-constant gift rate.

## 5. The lower process and its mean [(a)-(c) follow from Lemma G; (d)-(f) PROVED on paper, not audited]

**Definition.** N^- counts all direct children of rho and, recursively, the children created at points of (c -> rho) with U <= 1/(D^in_c + Delta+_c)(age) for c already counted.

(a) N^- <= N pathwise: deg(c) <= D^in_c + Delta+_c by Lemma G, so every counted point is a real birth.

(b) Given F, the clusters of distinct direct children are independent (disjoint clock families), and each lower cluster is contained in the upper cluster of the same direct child (U <= 1/(D^in + Delta+) implies U <= 1/D^in).

(c) For an individual born at b, the conditional offspring rate at age r is k^-_b(r) >= k(r) - gamma(b) chi(r) (Cor. G1).

(d) *Cluster mean.* Let m^-_b(s) be the conditional mean size at time s of the lower cluster of an individual born at b. Then d_b := m(s-b) - m^-_b(s) >= 0 satisfies d_b <= phi_b + int k(r) d_{b+r} dr with phi_b <= gamma(b) X(s) m(s-b), so

    d_b <= X(s) m(s) * [ gamma(b) + int_0^{s-b} U'(w) gamma(b+w) dw ].

(e) *Mean gap.* mu_F := sum_i m^-_{tau_i}(s) >= sum_i m(s - tau_i) - X(s) m(s) sum_i g_i, g_i := gamma(tau_i) + int U'(w) gamma(tau_i + w) dw. By the Mecke formula, E sum_i g_i <= I_g(s) := int_0^s v(t) (1 - e^{-pt})/(pt) dt. Hence

    (Y(s) - E mu_F)/Y(s) <= gap(s) := X(s) m(s) I_g(s)/Y(s).

Under (SH_T), I_g(s) <= (1/p)[ I_0 + (1 + 1/a) Y(S0) S0^{-1-a} s^a ] and m(s)/Y(s) <= (1+a)/(p s), so gap(s) = O(X(s) s^{a-1}), and X(s) <= const * K(s) is bounded by Lemma K once zeta(r) <= c/Y(r)^2 is available.

(f) *Second moment.* Given F, the factorial second moment sum is at most sum_i f(s - tau_i), f = m2 - m, m2 = h + U'*h, h = m^2 + Var A (manuscript 1, sec. 8.1). By Lemma V, p int_0^s m2 / Y^2 <= kappa(s) m(s)/(p s) whenever h <= kappa m^2. For Var A: by Minkowski, (E A(u)^2)^{1/2} <= m(u) q int_0^u zeta(r)^{1/2} dr, so h <= kappa m^2 with kappa(u) := 1 + (q int_0^u zeta^{1/2})^2. This bounds E A^2, not Var A, so it is loose (kappa about 2 where K is about 0.9).

## 6. The remaining bridge B2 [OPEN]

> **B2.** For S0 < s <= T, under (SH_T) and C' <= 1.07 on (S0, s):  Y(s) E[1/(1+N^-(s))] <= J(R(s)) / (1 - gap(s)) + err(s) <= 1.07, where R(s) <= kappa(s) m(s)/(p s) + m(s)/Y(s) and err(s) is negligible.

Given B2 (and certified inputs at S0), N^- <= N and a continuity argument in s give C' <= 1.07 on (S0, T], which is B1''. Three steps are not proved:

- **O1 (averaging over F).** Lemma J applies conditionally on F and gives E[1/(1+N^-) | F] <= int_0^1 exp(-x mu_F + x^2 F_F/2) dx (suitably truncated). mu_F is not a linear functional of the direct clock because gamma = 1/(1+N_dir). Proposed route: Hoelder split of exp(-x * linear part) and exp(x X m(s) sum g_i); the linear part has an exact Poisson Laplace functional; for the second, sum_i gamma(tau_i) <= ln(1 + N_dir(s)), and int W(t) gamma(t) dt with W the shot noise of U' is handled on {N_dir(t) >= pt/2} and by a bounded remainder off it. Conditioning costs the step prod(1 - a_i) <= exp(-sum a_i), which is not an equality for a fixed number of clusters: this is the extra term m(s)/Y(s) in R (about 0.004 at s = 400), from the fluctuation of sum_i m(s - tau_i), bounded by p int m^2 / Y^2 <= m(s)/Y(s). Not written out.
- **O2 (constants).** X(s) needs zeta and xi for all ages: on (0, S0] from the bracket of manuscript 1 (zeta(r) <= int_0^1 (-ln z) F_0(r,z) dz; xi(r) <= Y(r) - E N(r) is too crude at r >= 6, where it is comparable to the main term, so xi needs the factor 1/(1+N)^2); beyond S0 by induction (a Lemma-J-type bound for E[1/(1+N)^2]).
- **O3 (Var A).** Replace the E A^2 bound by a variance bound, or carry kappa.

**Expected sizes [NUMERICAL, closure v = p + k*v with k = min(k_1, c q/(1+Y)), c = 1.12; not certified].** Y(400) = 1219 (1032 at c = 1), m(400) = 4.8 (3.9), local exponent t v/Y - 1 = 0.31 (0.26). X(400) is about 0.17 with a Poisson proxy for zeta; the table takes X = 0.25 and omits the term m/Y.

| s | m I_g / Y | gap (X = 0.25) | m/(ps) | J at kappa = 1.3 | J at kappa = 2.2 | bound, kappa = 1.3 | bound, kappa = 2.2 |
|---|---|---|---|---|---|---|---|
| 100 | 0.134 | 3.3% | 0.037 | 1.06 | 1.12 | 1.10 | 1.15 |
| 200 | 0.087 | 2.2% | 0.023 | 1.03 | 1.06 | 1.06 | 1.09 |
| 400 | 0.056 | 1.4% | 0.014 | 1.02 | 1.03 | 1.03 | 1.05 |

Both factors decay like s^{a-1} beyond S0 (times logarithmic growth of X and kappa, controlled through Lemma K). So the perturbative bound should take over from the bracket somewhere between s = 200 and s = 400 and improve from there; at s = 400 it predicts 1.03 to 1.05 against the needed 1.07. With the worst-case Lemma K constant (K <= 2.08) the bound at s = 400 would not close; it closes only with K(400) taken from the certified bracket (about 0.9) and the logarithmic growth of K beyond. These are estimates from an uncertified closure and a guessed X, not bounds.

## 7. Why the lower process must have age-dependent deficits [PROVED, asymptotic statement]

If every individual of a lower cluster process has the same kernel k^- with int (k - k^-) = eps > 0 and int k = 1, the renewal function of k^- is at most 1/eps, so its mean is at most p s/eps: linear, while Y is superlinear. Hence Y/mu^- -> infinity for every lower process with identically distributed marks, including sec. 5.1 of manuscript 1 (g = q/2) and any process built from N^up + G alone (the deficit E[1/(1+N)] - E[1/(1+N^up)] is a fixed positive function). This is why the bracket of manuscript 1 degrades with s. In Lemma G the term N^up - N^in is multiplied by the indicator that a gift occurred, whose probability is at most q gamma(b) r. The auditor notes the effect is slow: with a mass-1 kernel 0.5(1+s)^{-1.5} and eps = 0.02, Y/mu^- = 1.04, 1.06, 1.09, 1.12 at s = 50, 100, 200, 400.

## 8. Audit record

Subagent (claude-sonnet-5-5, 5 tool calls). Lemma J: all steps checked; 6000 random configurations (Poisson or finite sums of geometric, Bernoulli, binomial, two-point heavy tails, mixtures), 0 violations, max actual/bound = 1.000; it supplied the correct statement for mu > F. Lemma V: holds, direction correct, equality for constant m; 4000 random nondecreasing m, max ratio 1.0000000000000002. Lemma G: proof holds given a gift-dominating Poisson process independent of c's subtree (realised here by the threshold gamma(t), sec. 4; the auditor saw the claim with a generic rate g(t), not this construction); Monte Carlo table above. Sec. 7: holds as an asymptotic statement. Not audited: Lemma K, sec. 5 (d)-(f), sec. 6. Sec. 6 numbers are the author's, from an uncertified closure.

## 9. Lean outline (not ready)

Nothing here changes the verdict of manuscript 1, sec. 10: Mathlib has no renewal theory or Poisson cluster processes. Lemmas J, V, K are elementary real analysis and could be formalized on their own. Two `lean_search` probes this round (`MonovaryOn integral_mul`, `AntivaryOn integral`) returned no integral form of Chebyshev's inequality, so Lemma V would need it proved by hand. Do not compile a blueprint before B2 is proved on paper.

## Referee report
-
