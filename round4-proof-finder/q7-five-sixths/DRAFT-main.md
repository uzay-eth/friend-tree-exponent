# DRAFT (incomplete): beta(5/6)=0 via stopping inequality with C'=Y*k/q; rigorous pgf bracket covers ages s<=400, open bridge reduced to the asymptotic claim C'(s)<=1.07 for s>400

status: drafting | referee: 

## Critical bridge
OPEN, NOT PROVED (B1''). For the inert-root degree D=1+N at p=5/6, with k=q E[1/D], v=p+k*v, Y=int v: prove C'(s) := Y(s) E[1/(1+N(s))] <= 1.07 for every s > 400 (it suffices to prove it for 400 < s <= T on any interval (0,T] on which Y(r)/r^{1.435} is nonincreasing). The Round-2 closure puts C' near 1.01 at s=400. For s <= 400 the bound C'(s) <= C_bd(s) <= 1.135 comes from the Bracket Lemma (sec. 5.1-5.2: proved on paper; sec. 5.1 audited once and matched by Monte Carlo at s<=5; sec. 5.2 unaudited; evaluated in floating point, NOT interval-certified, and step-size sensitive: C_bd(100) = 1.090, 1.097, 1.148 at steps 0.05, 0.1, 0.25). Given both, Lemma A' gives sup_T Phi_w(T) <= 4.946 < 5 at a=0.435, hence no first zero of H_a, hence the theorem. Referee: attack (i) sec. 5.2 (index-dependent gift bound and the backward recursion F_i); (ii) the floating-point evaluation and its step-size sensitivity; (iii) sec. 8.1.

# STATUS: DRAFT v6 - NOT a complete proof

This manuscript does **not** prove the challenge theorem. One bridge (B1'', sec. 7) is open. Round 3 results:

1. **Bracket Lemma (sec. 5), proved on paper, audited once, checked by Monte Carlo.** A rigorous upper bound `C'(s) <= C_bd(s)` from a closed system of Volterra equations for generating functions. It replaces the Round-2 bound E0, which was useful only for s <= 2.1. Evaluated in floating point (not interval-certified): `C_bd <= 1.135` on (0, 400].
2. **Consequence (sec. 6, floating point):** `H_a` has no zero on (0, 400] for a = 0.435 and a = 0.47, so `Y(t) <= Y(1) t^{1.47}` on [1, 400].
3. **The open bridge is now purely asymptotic:** `C'(s) <= 1.07` for `s > 400` (sec. 7). In Round 2 it was an explicit envelope for all s > 2.1.
4. **Lemma M has a full proof in the text** (sec. 2); v3 only cited v1.
5. **Two further lemmas proved on paper (sec. 8):** an exact variance identity for the dominating cluster process, and a bound on the majorant gap that is still too loose to use.

One subagent (a different model) audited secs. 2 and 5.1 and ran an independent Monte Carlo; it found no error. Nothing was formalized in Lean.

Tags: **[PROVED]** complete argument written here; **[v3]** carried over unchanged; **[NUMERICAL]** floating-point evidence; **[OPEN]** unproved.

Notation: p = 5/6, q = 1/6, p/q = 5. B(a) = pi(1+a)/sin(pi a), R = min B = 4.6033 at a = 0.435.

## 1. Reduction of the Lean statement [v3]

Process P: every vertex rings at rate 1; when x rings, with probability p a new leaf attaches to x, with probability q to a uniform neighbour of x. Its jump chain has the one-step law `mixedWeight` of Challenge.lean from the seed edge {0,1}; the total rate is the number of vertices, so jump times are independent of the chain.

**Lemma 1 (transfer).** m(t) = E deg_0(t). Since deg_0 is nondecreasing and the n-th jump time tau_n is independent of the chain, m(t) >= mixedRootDeg(n) P(tau_n <= t). The population is a sum of two independent Yule processes, so P(tau_n <= ln(n+2) + c) >= 1/2. Hence mixedRootDeg(n) <= 2 m(ln(n+2) + c).

**Inert root.** A vertex rho whose parent never sends to it (rho may send to the parent; that birth leaves the subtree). D(s) = 1 + N(s), N = number of children. k(s) := q E[1/D(s)], v = p + k*v, Y = int_0^t v, U' = sum_{n>=1} k^{*n}, so v = p(1+U) and v is nondecreasing.

**Closing step [PROVED in v3].** Fix a in (0,1), H(t) = t v(t) - (1+a) Y(t). If H has no positive zero then H < 0 on (0, inf) (H = -a p t + O(t^2) near 0), so Y(t)/t^{1+a} is decreasing, Y(t) <= Y(1) t^{1+a} and v(t) <= (1+a) Y(t)/t for t >= 1. With Cor. M2 below, m(t) <= C (1+t)^{1+a}, and by Lemma 1 mixedRootDeg(n) <= C' (1 + ln(n+2))^{1+a} <= C_eps (n+2)^eps.

> **Lean theorem <= for some a in (0,1), H_a has no positive zero.**

## 2. Graphical construction and Lemma M [PROVED]

**Clocks.** Each vertex x carries a Poisson clock of rate p (direct births). Each ordered pair of adjacent vertices (w -> u) carries a Poisson clock of rate q whose points have independent uniform marks U in [0,1]; a point creates a new leaf child of u iff U <= 1/deg(w). All clocks are independent. Each neighbour u of w then receives from w at rate q/deg(w), with no simultaneous events, which is the law of 'w rings, with probability q picks a uniform neighbour'. A vertex is labelled by the clock point that creates it.

**Two systems on the same clocks.** Let A and B be two systems started from the same vertex c (with a parent stub counted in its degree) driven by the same clocks, where B additionally receives extra children of c ('gifts') at arbitrary times. A vertex is in A, in B, or in both ('common'); a clock point creates the child in system S iff the edge is in S and U <= 1/deg_S(w).

**Lemma M.** At all times, for every common vertex x at even depth below c (c has depth 0): children_A(x) is a subset of children_B(x); for every common vertex at odd depth: children_B(x) is a subset of children_A(x). In particular deg_B(c) >= deg_A(c), and the two systems coincide until the first gift.

Proof. Induction over the (a.s. locally finite) sequence of clock points. Suppose the claim holds before a point. Even common u: (i) a direct point creates a common child. (ii) A point on (w -> u) with w a common child (odd): deg_A(w) >= deg_B(w), so creation in A (U <= 1/deg_A(w)) implies creation in B. (iii) w a B-only child: the new child is B-only. u has no A-only child. (iv) A point on (parent -> u): the parent is odd common, deg_A >= deg_B, so creation in A implies creation in B; for u = c the gifts are B-only. Odd common w with even common parent u: (i) direct points create common children. (ii) A point on (x -> w) with x common (even): deg_B(x) >= deg_A(x), so creation in B implies creation in A; x A-only gives an A-only child; w has no B-only child. (iii) A point on (u -> w): deg_B(u) >= deg_A(u), so creation in B implies creation in A. QED.

**Cor. M1.** Let c be born as a leaf at time b in P, or as a child of an inert root. Then on the clocks of c's own (potential) subtree there is an inert system with degree process D^in_c, with D_c(b+r) >= D^in_c(r) for all r, D^in_c distributed as D and independent of everything outside those clocks (in particular of the history up to b, of the parent's clocks and of the clock (parent -> c)). D_c = D^in_c until the first gift from the parent.

**Cor. M2.** v_N := (E N)' satisfies v_N <= p + k*v_N, so E N <= Y; and m(t) <= 1 + Y(t) + (v(t)-p)/p (vertex 1 is treated as a child of vertex 0 present from time 0).

## 3. Lemma A' - stopping inequality [PROVED in v3, unchanged]

Let C'(s) := Y(s) k(s)/q. If H has a first positive zero T and w is nonincreasing on (0,T] with C'(s) s^{-a} <= w(s), then

    p/q <= Phi_w(T) := (1+a)/(aT) * int_0^T w(s) (T-s)^a ds.

Proof. Y = pt + k*Y and t v = pt + (s k(s))*v + k*(t v), so H = -apt + k*H + (s k(s))*v. H <= 0 on [0,T], H(T) = 0 give a p T <= int_0^T s k(s) v(T-s) ds. (Y/r^{1+a})' = H/r^{2+a} <= 0 gives Y(s) >= Y(T)(s/T)^{1+a}, so with A = q T^{1+a}/Y(T): s k(s) = C'(s) q s/Y(s) <= A C'(s) s^{-a} <= A w(s). The measure dY(r)/Y(T) on [0,T] is stochastically below the law with density (1+a) r^a/T^{1+a}, and r -> w(T-r) is nondecreasing, so int_0^T w(T-r) dY(r) <= Y(T)(1+a)T^{-1-a} int_0^T w(T-r) r^a dr. Combine. QED.

## 4. Early bound [PROVED in v3]

N(s) >= Poisson(ps) (direct births), so k(s) <= k_1(s) := q(1-e^{-ps})/(ps). This is the starting point of sec. 5.

## 5. Bracket Lemma [PROVED on paper; evaluation NUMERICAL]

### 5.1 Statement with a constant gift bound

Let k+ be any function with k <= k+ <= k_1 (start with k+ = k_1). Let v+ = p + k+*v+, Y+ = int v+, m+ = v+/p. Fix a gift rate g (g = q/2 in this subsection). Define, for z in [0,1] and u >= 0:

- psi(u,z) := the solution of psi = z exp( - int_0^u k+(r) (1 - psi(u-r,z)) dr );
- kappa_g(u) := int_0^1 exp( -(p+g) int_0^u (1 - psi(r,z')) dr ) dz';
- Xbar(u,z) := q int_0^u min(1, (1-z) m+(r)) dr, theta(y) := (1-e^{-y})/y;
- rho(r) := ( E[ (1 + Poisson(p r))^{-2} ] )^{1/2}, Q(u,z) := q int_0^u min(1,(1-z)m+(u-r)) rho(r) dr;
- Gbar_g(u,z) := the solution of Gbar = (1-z) + z max( theta(Xbar) L, L - Q^2/2, 0 ), with L(u,z) := q int_0^u kappa_g(r) Gbar(u-r,z) dr;
- pi+(s) := int_0^1 exp( -p int_0^s Gbar_g(u,z) du ) dz.

**Bracket Lemma.** E[1/(1+N(s))] <= pi+(s) for all s. Hence k <= min(k+, q pi+) (so the construction can be iterated) and C'(s) <= C_bd(s) := Y+(s) pi+(s).

Proof. Use the clocks of sec. 2 for the inert root rho.

(a) *Upper process for a child.* Let c be a child of rho born at b; D_c(b+r) = 1 + M_c(r). Children of c come from: c's direct clock; the clock (rho -> c) with U <= 1/D_rho, and D_rho >= 2 once c exists, so these points lie in Pi_c := {points of (rho -> c) with U <= 1/2}, a Poisson process of rate q/2; clocks (x -> c) of children x of c with U <= 1/deg(x), and by Cor. M1 deg(x) >= D^in_x(age). Define M+_c as the branching process with immigrants at the points of c's direct clock and of Pi_c, in which each individual x carries an independent inert system D^in_x and produces a new individual at points of (x -> c) with U <= 1/D^in_x(age); individuals that are not real vertices get fresh independent clocks. By induction over events every real child of c is an individual, so M_c <= M+_c. The processes M+_c for different children c are i.i.d. and independent of rho's direct clock and of the clocks (c -> rho), because they are built from disjoint clock families. Also M+_c >= M_c >= N^in_c, so q E[1/(1+M+(r))] <= k(r).

(b) *Lower process for the root.* Let N- count: all direct children of rho, and recursively the children created at points of (c -> rho) with U <= 1/(1+M+_c(age)) for c already counted. Since 1/(1+M+_c) <= 1/D_c these are real births, so N- <= N. N- is a Poisson cluster process: immigration rate p; each individual has an i.i.d. mark process M+ and, given the mark, offspring at rate q/(1+M+(r)). With Psi(u,z) := E z^{cluster size at age u},

    E z^{N-(s)} = exp( -p int_0^s (1-Psi(u,z)) du ),   Psi(u,z) = z E exp(-X),   X = int_0^u q (1+M+(r))^{-1} (1-Psi(u-r,z)) dr.

(c) *kappa_g <= E[1/(1+M+)].* M+ is a cluster process with immigration rate p+g and Psi_1 = z E exp( - int q/D^in(r) (1-Psi_1(u-r)) dr ) >= z exp( - int k (1-Psi_1) ) >= z exp( - int k+ (1-Psi_1) ) by Jensen and k <= k+. The map phi -> z exp(-int k+(1-phi)) is monotone, so iterating from Psi_1 decreases to its fixed point: Psi_1 >= psi. Hence E z^{M+(u)} >= exp(-(p+g) int_0^u (1-psi)) and, integrating over z, E[1/(1+M+(u))] >= kappa_g(u).

(d) *Psi <= 1 - Gbar.* Write f = 1 - Psi. Cluster sizes are >= 1 with mean <= 1 + U+ = m+ (by the last line of (a)), so 1-z <= f <= min(1,(1-z)m+), and 0 <= X <= Xbar. Two bounds: convexity on [0,Xbar] gives e^{-X} <= 1 - theta(Xbar) X; and e^{-X} <= 1 - X + X^2/2, with E X^2 <= Q^2 by Cauchy-Schwarz and M+(r) >= its Poisson(pr) direct immigrants. If f >= Gbar_n on [0,u] then E X >= q int kappa_g Gbar_n, so f >= (1-z) + z max(theta L_n, L_n - Q^2/2, 0) =: Gbar_{n+1}. Starting from Gbar_0 = 1-z the sequence increases to Gbar. So f >= Gbar.

(e) E[1/(1+N)] <= E[1/(1+N-)] = int_0^1 E z^{N-} dz <= pi+. QED.

Both bounds in (d) are needed: with the convexity bound alone C_bd passes 1.16 at s = 20 and 1.19 at s = 30.

### 5.2 Refinement: gift rate bounded by the child index

Let tau_1 < tau_2 < ... be the points of rho's direct clock. For t >= tau_i, D_rho(t) >= 1 + i. So every child of rho born at or after tau_i, in particular every member of the cluster of the i-th direct child, has its gifts inside {points of (rho -> c) with U <= 1/(i+1)}, a Poisson process of rate g_i := q/(i+1). Given the direct clock the clusters are independent, the i-th with generating function at most Psibar_i := 1 - Gbar_{g_i}, and Gbar_g is nonincreasing in g. Fix i0 and put Psibar_* := 1 - Gbar_{g_{i0+1}}. Define by backward recursion in i = i0, ..., 1 (t = time left after tau_{i-1}):

    F_{i0}(t,z) := exp( -p int_0^t (1 - Psibar_*(u,z)) du ),
    F_{i-1}(t,z) := e^{-pt} + int_0^t p e^{-pw} Psibar_i(t-w,z) F_i(t-w,z) dw.

Then E z^{N-(s)} <= F_0(s,z), and **E[1/(1+N(s))] <= pi+(s) := int_0^1 F_0(s,z) dz.** Proof: condition on the next direct point after tau_{i-1}; if it falls after the horizon the remaining product is 1, otherwise it contributes Psibar_i times the same expression for i. The rest is sec. 5.1 with g replaced by g_i inside each cluster. QED.

### 5.3 Evaluation [NUMERICAL]

Trapezoid Volterra in u, Gauss-Legendre in z (40 to 96 nodes on x = 1-z = t^3 or t^4), no interval arithmetic; the implicit end term of L is taken from the previous step. The iteration k+ <- min(k+, q pi+) changes k+ by under 1e-6 after 3 passes.

*Step-size sensitivity.* Sec. 5.1 at s <= 3: steps 0.1, 0.05, 0.025, 0.0125 agree to 3e-6. Sec. 5.2 (i0 = 10) is sensitive, because of the ten nested convolutions with e^{-pw}: C_bd(100) = 1.0899, 1.0972, 1.1484 at steps 0.05, 0.1, 0.25, which fits a second-order error and extrapolates to about 1.0875; C_bd(400) = 1.135 at step 0.1 and 1.221 at step 0.25, extrapolating to about 1.12. The coarser step gave the larger value in every case seen, so the step-0.1 numbers used for s >= 200 look conservative. That is an observation, not a guarantee. The step-0.25 run is too coarse to use (it would put a first zero at T = 220).

| s | C_bd, sec. 5.1 (g = q/2) | C_bd, sec. 5.2 (i0 = 10) |
|---|---|---|
| 1 | 0.6029 | 0.6030 |
| 2 | 0.8966 | 0.8966 |
| 3 | 1.0336 | 1.0337 |
| 5 | 1.1215 | 1.1213 |
| 6.5 | 1.1342 | 1.1335 |
| 8 | 1.1360 | 1.1342 |
| 10 | 1.1345 | 1.1308 |
| 20 | 1.1304 | 1.1126 |
| 30 | 1.1339 | 1.1021 |
| 50 | 1.1471 | 1.0929 |
| 100 | 1.1845 | 1.0899 |
| 200 | 1.250 | 1.109 |
| 300 | 1.306 | 1.122 |
| 400 | 1.355 | 1.135 |

(Sec. 5.2 column: step 0.05 up to s = 100, step 0.1 for s >= 200. Sec. 5.1 column: step 0.05 up to s = 100, step 0.2 beyond.)

**Monte Carlo check of the lemma [NUMERICAL].** Exact Gillespie simulation of the inert root.

| s | E[1/(1+N(s))], Monte Carlo | bound pi+ (sec. 5.1) | margin |
|---|---|---|---|
| 1 | 0.671766 +- 0.000012 | 0.671782 | 1.3 s.e. |
| 2 | 0.470244 +- 0.000017 | 0.470416 | 10 s.e. |
| 3 | 0.343450 +- 0.000018 | 0.343926 | 26 s.e. |
| 5 | 0.205703 +- 0.000135 | 0.206736 | 7.7 s.e. |

Rows 1-3: 6.0M samples with 1/(1+N_direct) as control variate. Row 5: 1.1M samples, no control variate; the subagent's independent run (464k samples) gave 0.20543 +- 0.00021. Without the control variate the 1.1M-sample run sat 0.9 and 1.0 s.e. above the bound at s = 1 and 2; the control-variate run shows that was noise. The same code with g = 0 (not a bound) gives 0.671700, 0.470068, 0.343270, below the truth, as it must: the truth lies between g = 0 and g = q/2. Also E N = 0.8960, 1.8992, 2.9938, 5.3933 (s.e. 0.001 to 0.003) against Y+ = 0.8975, 1.9059, 3.0052, 5.4246. At s = 1 the margin is 1.3 s.e., so that row confirms tightness, not validity. There is no Monte Carlo beyond s = 10 (Round 2: C' = 1.109 +- 0.015 at s = 10; bound 1.131 to 1.135).

**Why the bracket must fail at large s.** A near-critical renewal process cannot be bracketed by fixed kernels with a mass gap: C_bd grows without bound (sec. 5.1: 1.44 at s = 600). The index refinement removes most of the gift loss but C_bd still rises between s = 100 and s = 400. The bracket is a finite-horizon tool.

## 6. Consequence: no first zero at finite horizon [NUMERICAL, from sec. 3 + sec. 5]

With w(s) = max over s <= s' <= T of C_bd(s') s'^{-a}, values of Phi_w(T):

| bracket | a | T = 10 | 30 | 60 | 100 | 200 | 300 | 400 | first T with Phi_w >= 5 |
|---|---|---|---|---|---|---|---|---|---|
| 5.1 | 0.38 | 3.94 | 4.59 | 4.84 | 4.99 | | | | not reached by 100 |
| 5.1 | 0.435 | 3.65 | 4.36 | 4.64 | 4.81 | 5.03 | | | 181 |
| 5.1 | 0.47 | 3.52 | 4.26 | 4.57 | 4.76 | 5.00 | | | 203 |
| 5.2 | 0.435 | 3.65 | 4.33 | 4.57 | 4.68 | 4.82 | 4.88 | 4.92 | not reached by 400 |
| 5.2 | 0.47 | 3.52 | 4.24 | 4.51 | 4.64 | 4.79 | 4.86 | 4.91 | not reached by 400 |

(Sec. 5.2 rows: T <= 100 from step 0.05, T >= 200 from step 0.1.) By Lemma A', H_a has no zero on (0, 400] for a = 0.435 and 0.47, so Y(t) <= Y(1) t^{1+a} on [1, 400]. It is **not** the theorem: the theorem needs all T.

## 7. The open bridge B1'' [OPEN]

**Sufficient target.** With w built from the sec. 5.2 C_bd (step 0.1) on (0, S0] and a constant cap c on (S0, inf), sup over T of Phi_w(T) (grid to T = 1e8; the limit is c B(a)):

| S0 | a | c = 1.04 | c = 1.06 | c = 1.07 | c = 1.08 |
|---|---|---|---|---|---|
| 200 | 0.435 | 4.841 | 4.880 | 4.926 | 4.972 |
| 400 | 0.435 | 4.928 | 4.936 | 4.946 | 4.972 |
| 400 | 0.47 | 4.925 | 4.941 | 4.964 | 5.010 |

> **B1''.** C'(s) <= 1.07 for all s > 400 (enough: for 400 < s <= T whenever Y(r)/r^{1.435} is nonincreasing on (0,T]).

B1'' plus an interval-certified version of sec. 5.2 on (0,400] proves the theorem. No cap above 5/R = 1.0862 can work for a method of this type. The Round-2 closure puts C' near 1.01 at s = 400, so the target has about six times the estimated excess as slack.

**Decomposition.** With X = 1+N, mu = E X: C' = (Y/mu) (1 + E[(X-mu)^2/X]/mu). So B1'' needs, for s > 400:

1. *Majorant gap* Y/mu - 1 small. Sec. 8.2 proves a bound, about 40 times too loose.
2. *Variance.* By sec. 8.1, Var N <= p int_0^s (m^2 + Var A)(u) m(s-u) du + 2Y(Y - EN), m = v/p. The leading ratio R2(s) := p int_0^s m(u)^2 m(s-u) du / Y(s)^2, evaluated with the bracket's m+ and Y+, is 0.052, 0.032, 0.020, 0.015, 0.012 at s = 50, 100, 200, 300, 400. To bound R2 for s between 400 and an arbitrary T one needs item 4.
3. *Lower tail.* E[(X-mu)^2/X] <= Var X/(c mu) + mu^2 P(X < c mu) for any c in (0,1); so P(N(s) < c EN(s)) must be small compared with 1/EN(s). A lower process with mean above c EN is enough here, and N- of sec. 5 has that up to s of several hundred; beyond that it needs its own argument.
4. *Superlinear lower bound* Y(s) >= c s^{1+a'} on (400, T] with a' > (3a-1)/2 (0.15 for a = 0.435). Without it the bound on R2 grows like s^{3a-1-2a'}. The natural route is a stopping argument in the opposite direction (first time Y/t^{1+a'} stops increasing, using k >= q/(1+Y) and B(a') > 5 for a' < 0.307). Two obstacles seen this round: v = p + (q/(1+Y))*v has no monotone comparison principle (a larger Y gives a smaller kernel), and the initial condition 't v > (1+a') Y on a window' needs a lower bracket for v; the available one (k >= q kappa_0, from psi with g = 0) is about 7% below k+ at s = 30, which looks too weak.

None of items 1-4 is proved. Items 1 and 4 are the hard ones.

**Disproof side.** Not pursued. Nothing found this round supports beta(5/6) > 0: the bracket excludes a first zero up to T = 400, and every estimate of C' beyond s = 50 is below 1.05 against the necessary 1.0862.

## 8. Two lemmas toward B1'' [PROVED on paper; not used yet; not audited]

### 8.1 Variance identity for the dominating cluster process

Let N^up be the Poisson cluster process with immigration rate p in which each individual carries an independent inert system and has offspring at rate q/D^in(age). By sec. 5(a) applied to rho, N <= N^up pathwise, and E N^up = Y. For a cluster of age u with size S(u), mean m(u) = v(u)/p and A(u) := int_0^u q/D^in(r) m(u-r) dr: m2 := E S^2 satisfies m2 = k*m2 + m^2 + Var A, so m2 = h + U'*h with h = m^2 + Var A, and

    Var N^up(s) = p int_0^s m2 = p int_0^s h(u) m(s-u) du.

Hence Var N <= E (N^up)^2 - (EN)^2 <= p int_0^s h(u) m(s-u) du + 2Y(s)(Y(s) - EN(s)).

### 8.2 Majorant gap (loose)

Let sigma(t) := E sum over children c of [ q/D^in_c(t-b_c) - q/D_c(t) ] >= 0 (Cor. M1). Since D^in_c is independent of the history at b_c, v_N = p + k*v_N - sigma, so v - v_N = sigma + U'*sigma and

    Y(t) - E N(t) = int_0^t sigma(s) (1 + U(t-s)) ds <= (v(t)/p) Sigma(t),   Sigma(t) := int_0^t sigma.

The j-th child c sees D_rho >= j+1, so its gifts lie in a Poisson process of rate q/(j+1) independent of D^in_c, and D_c = D^in_c before the first gift. Hence the expected lost sends of c are at most int_0^t (1 - e^{-qu/(j+1)}) k(u) du, and with sum_{j<=n} 1/(j+1) <= ln(n+1) and Jensen,

    Sigma(t) <= q ln(1+Y(t)) int_0^t u k(u) du.

A hand estimate with k+ gives (Y-EN)/Y <= about 9% at t = 10; Monte Carlo has 0.2 to 0.6% for t <= 5. The loss is from charging a gifted child all of its later sends. A usable version must bound E[Delta/(D^in (D^in + Delta))] with Delta the number of B-only children in Lemma M.

## 9. Audit record

Subagent (claude-sonnet-5-5, 4 tool calls): checked every case of the Lemma M induction and the four points of sec. 5.1 (independence of the dominating processes, the q/2 gift bound, the Jensen and convexity directions, the monotone comparison); found no error. Its Monte Carlo (464k samples) had no violation above 3 s.e.; largest positive deviation +0.2 s.e. at s = 1. It did not check the floating-point evaluation, convergence of the Gbar iteration, anything beyond s = 5, or sec. 5.2 (written after the audit). Sec. 5.2 and sec. 8 have been read by nobody but the author.

## 10. Lean blueprint outline (tentative; not ready)

The proof would need, in discrete time on `ParentVec`: (L1) the coupling of sec. 2 and the renewal inequality for `mixedRootDeg`; (L2) Lemma A'; (L3) the generating-function bracket of sec. 5 with a certified numerical table on (0,400]; (L4) B1''. Mathlib has no renewal theory or Poisson cluster processes (two `lean_search` probes in Round 2 returned nothing usable). Do not compile a blueprint before B1'' exists on paper and sec. 5 has been re-evaluated with interval arithmetic.

## Referee report
-
