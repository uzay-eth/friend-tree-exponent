# Balanced-cone ladder: linear reduction of the theorem to switch inequalities for the two extreme-tilt chains (no stability theory)

status: drafting | referee: 

## Critical bridge
Conjecture G (UNPROVED beyond horizon 1): for every signed tree T and every m >= 0 the polynomial G^m_T(q) = (1/2) D (Y^m - X^m)(T) has nonnegative coefficients. By section 12.3 the theorem itself only uses G^m at the stars with a + centre: A_n(q) = 1 + q * sum_{k=0}^{n-3} G^{n-3-k}(St_{k+2}); but every known way to control G on stars passes through general trees. Two sufficient routes, both open: (B) pairwise: W^m(T+b) - W^m(T+a) has nonnegative coefficients for every + vertex a and - vertex b (0 failures in about 60,000 exact cases in round 2); (T) termwise: every word T_{j_1}...T_{j_r} C >= 0 with T_j = (1/4)(Q_+ - Q_-)(Q_-^j - Q_+^j). Do NOT try to get G >= 0 from (i) pairwise sign rules for second bipartite differences of X or E, (ii) q-interlacing 'G^m_T interlaces X^m of the children', (iii) positivity of the finer pieces -D Q_-^i D Q_+^k C, (iv) cone membership of the marked-leaf hitting polynomial over all start trees: all refuted with exact witnesses in sections 14 and 15.5. Falsify first: the interlacing strengthenings looked true up to horizon 6 and broke at horizons 7 to 9 on trees with 4 and 5 vertices, so any new candidate invariant (and B and G themselves) should be stress-tested exactly at horizons 7 to 10 on 4 to 6 vertices before it is trusted. Round 4 constraint (section 15.3): positivity is lost as soon as the degree weights 1/j are raised by a factor tending to 1 as n grows, so a proof has to use E[P_z] = 1 exactly; a second route that needs no general start trees is the defect expansion of section 15.2 (the q^k coefficient only sees histories with at most k defects off the star path; k = 1 is proved, k = 2 is the next concrete target).

# Status: DRAFT. Not a proof. Sections 1-5, 12 and 15.1, 15.2, 15.4 are proved (short algebra, machine-checked exactly where stated). The bridge (Conjecture G, via B or T) is open.

One-line state after round 4: the theorem follows from coefficientwise nonnegativity of one family of polynomials G^m_T (needed only at star start trees); every exact test passes; the first horizon is proved; the q^1 coefficient of A_n is now proved positive for every n (section 15.2); the induction over start trees still has no closing invariant, and section 15.3 shows why no robust argument can exist.

## 0. Setup

Signed tree T on n >= 2 vertices, sign sigma, degree d. Friend step: p_u = (1/n) sum_{v ~ u} 1/d_v, c_u = sigma_u/d_u, T+u = T with a new leaf of sign -sigma_u at u. C = number of vertices of degree >= 2. Known identities (manuscript 6): P_z(T+u) = P_z(T)(1 + c_u z); sum_u p_u = 1; sum_u p_u c_u = 0.

Operators on functionals g of signed trees:

- (S g)(T) = sum_u p_u g(T+u), (D g)(T) = sum_u p_u c_u g(T+u).
- Q_+ = S + D, Q_- = S - D. Both are Markov operators because |c_u| <= 1: Q_+- attaches to u with probability p_u(1 +- c_u). These are the tilted chains at z = +1 and z = -1.
- Mirror: bar(T) is T with all signs flipped. Mirror swaps Q_+ and Q_- and sends D to -D.

Future polynomial from an arbitrary start tree: A^m_T(z) = ((S + zD)^m C)(T). For the single edge e, a_n(z) = E[P_z(T_n) C(T_n)] = A^{n-2}_e(z).

Write x = 1 + z, y = 1 - z, so x + y = 2 and xy = q = 1 - z^2. Then S + zD = (x Q_+ + y Q_-)/2.

Edge form of the operators (used throughout): for an edge ab with a positive and b negative,

n (S + zD) g (T) = sum over edges ab of (1/(d_a d_b)) [ (d_a + z) g(T+a) + (d_b - z) g(T+b) ],  so  D g(T) = (1/n) sum over edges (g(T+a) - g(T+b))/(d_a d_b).

So the tilt acts as a degree shift: a + vertex of degree d is chosen with weight d + z, a - vertex with weight d - z. Equivalent description of the tilted step: pick a uniform vertex v, a uniform neighbour u, a uniform neighbour w of u; if w != v attach at u; if w = v (a backtrack on the edge uv, probability 2/(n d_u d_v) per edge) attach at the + end with probability x/2 and at the - end with probability y/2.

Because sum over + vertices of p_a/d_a equals sum over - vertices of p_b/d_b (=: rho), D g(T) = - sum_{a +, b -} kappa_ab [g(T+b) - g(T+a)] with kappa_ab = (p_a/d_a)(p_b/d_b)/rho >= 0. Call g bipartite-increasing if g(T+b) >= g(T+a) for every T, every positive a and negative b.

## 1. Lemma 1 (proved): the balanced-cone decomposition and its recursion

Define functionals X^m, Y^m, G^m with values in Q[q] by

X^0 = Y^0 = C,  G^m = (1/2) D (Y^m - X^m),  X^{m+1} = Q_+ X^m + q G^m,  Y^{m+1} = Q_- Y^m + q G^m.

Claim: A^m_T(z) = (x X^m_T(q) + y Y^m_T(q))/2 for all T, m.

Proof. Induction. Apply (x Q_+ + y Q_-)/2 to (xX + yY)/2: (1/4)[x^2 Q_+X + xy (Q_+Y + Q_-X) + y^2 Q_-Y]. Use x^2 = 2x - q and y^2 = 2y - q. The result is (x/2) Q_+X + (y/2) Q_-Y + (q/4)(Q_+ - Q_-)(Y - X). Since Q_+ - Q_- = 2D the last term is qG, and qG = (x/2)(qG) + (y/2)(qG) because x + y = 2. QED.

The same lemma holds with C replaced by any terminal functional f (write X^m[f], Y^m[f], W^m[f] = X^m[f] - Y^m[f]).

Remarks. X^m_T(0) = A^m_T(1) and Y^m_T(0) = A^m_T(-1). With A = E + zO (even and odd parts): X = E + O, Y = E - O, G = -D O, W = X - Y = 2O.

## 2. Lemma 2 (proved): G >= 0 for all start trees implies the theorem

Suppose G^k_T has nonnegative q-coefficients for every signed tree T and every k < m. Then X^m_T and Y^m_T have nonnegative q-coefficients for every T (induction: Q_+ and Q_- are nonnegative operators, C >= 0).

For the edge e: by induction X^m_{bar T} = Y^m_T and G^m_{bar T} = G^m_T. The edge is its own mirror, so X^m_e = Y^m_e and a_n(z) = ((x+y)/2) X^{n-2}_e(q) = X^{n-2}_e(1 - z^2). So A_n = X^{n-2}_e and all its coefficients are nonnegative. QED.

## 3. Lemma 3 (proved): unrolled formula for G

For j >= 1 put T_j = (1/2) D (Q_-^j - Q_+^j). Then G^0 = 0 and for m >= 1

G^m = T_m C + q * sum_{k=0}^{m-2} T_{m-1-k} G^k,  hence  G^m = sum_{r >= 1} q^{r-1} * sum over (j_1,...,j_r), j_i >= 1, j_1+...+j_r = m-r+1, of T_{j_1} ... T_{j_r} C.

Proof. The qG terms cancel in Y^m - X^m = Q_- Y^{m-1} - Q_+ X^{m-1}. Unroll and apply D/2. QED.

Meaning: (T_j g)(T) = (1/4)[E_{+,-^j} + E_{-,+^j} - E_{+^{j+1}} - E_{-^{j+1}}] g(T_{j+1}): making the first step disagree with the next j steps increases the mean of g, after symmetrising over the global sign.

Chain Q_+ (Q_- is the mirror): a negative leaf is never hit, the set of negative cores never grows, a positive leaf at a negative core w is hit with probability 2/(n d_w). Hence E_{Q_+}[C(T_1)] = C + 2 lambda_+/n with lambda_+ = sum over negative cores w of l_w/d_w = sum over + leaves of 1/d_parent (for the edge lambda_+ = lambda_- = 1).

## 4. Proposition 4 (proved): T_1 C >= 0

T_1 = -D^2. (D C)(T) = mu(T)/n with mu = lambda_+ - lambda_-. One attachment (n >= 3): at a core of sign s, lambda_{-s} rises by (d - l)/(d(d+1)) >= 0 and lambda_s is unchanged; at a leaf of sign s on the core w, lambda_s falls by 1/d_w and lambda_{-s} rises by 1/2. So mu(T+a) <= mu(T) <= mu(T+b). For the edge, mu(T+b) - mu(T+a) = 2. By the kappa form of D: -D^2 C (T) = (1/(n+1)) sum kappa_ab [mu(T+b) - mu(T+a)] >= 0. QED. This gives G^1 >= 0, hence X^2, Y^2 >= 0 for all T. Not more.

## 5. Lemma 5 (proved, exact check on 420 cases): commutation of Q_+ with a bipartite difference

Let phi be any functional, T with n vertices, a positive, b negative, l the new leaf, s_v = sum_{w ~ v} 1/d_w. Then

(n+1)[(Q_+ phi)(T+b) - (Q_+ phi)(T+a)] = n * sum_v q+_v(T) [phi(T+v+b) - phi(T+v+a)] + Phi_b - Phi_a,

Phi_b = [d_b/(d_b+1) + s_b/(d_b(d_b+1))] phi(T+b+b) + (2/(d_b+1)) phi(T+b+l) - (1/(d_b(d_b+1))) sum_{v ~ b} (1 + 1/d_v) phi(T+b+v),

Phi_a = [(d_a+2)/(d_a+1) - s_a/(d_a(d_a+1))] phi(T+a+a) - (1/(d_a(d_a+1))) sum_{v ~ a} (1 - 1/d_v) phi(T+a+v).

The coefficients in Phi_b sum to 1, and so do those in Phi_a. The only obstruction to 'Q_+ preserves bipartite-increasing' is the term (2/(d_b+1)) [phi(T+b+b) - phi(T+b+l)]: attaching at the fresh + leaf l is worse than attaching at b again.

## 6. The open bridge

(G) [exactly what Lemma 2 needs] G^m_T has nonnegative q-coefficients for all T, m.

(T) [termwise, implies G by Lemma 3] T_{j_1} ... T_{j_r} C >= 0 on every signed tree, for every word.

(B) [pairwise, implies G by the kappa form] W^m = X^m - Y^m is bipartite-increasing coefficientwise for every m.

(M1) [single chain; implies (T) for one-letter words, i.e. the q^0 coefficient of every G^m] psi_k := Q_+^k lambda_+ is bipartite-increasing for every k.

Neither (T) nor (B) is known to imply the other.

## 7. Evidence from round 2 (exact rational arithmetic)

- (G), X >= 0, Y >= 0: 0 failures in 1049 (T, m) cases: all signed trees with 2..9 vertices, horizons up to 9,8,8,7,6,6,5,4.
- (B): 0 failures in 33,156 + 26,313 (T,m,a,b) cases (all signed trees with 2..10 vertices, horizons up to 11,10,9,8,6,5,4,4,3; samples on 11 and 12 vertices). Increments W^m - W^{m-1}: 0 failures in 16,979.
- (T): 0 negative values in 430 (tree, word) cases. (M1): 0 failures in 14,188 cases.
- Finer split G^{m+1} = (-D S O^m) + (-D^2 E^m): both pieces nonnegative in all 850 cases. Also -D^2 X^m >= 0 and -D^2 Y^m >= 0 (850 cases).
- Terminal functionals g with T_j g >= 0 on every tree tested: C, C^2, C_+ * C_-, min(C_+, C_-), number of core-core edges, sum over edges of 1/(d_a d_b), number of degree-2 vertices. Not: lambda_+ + lambda_-, number of vertices of degree >= 3, max degree.

## 8. Refuted in round 2 (do not reuse)

- Monotonicity of X alone or Y alone across the bipartition (3-path with negative centre, m = 2, q^1 coefficient -1/48). Only W = X - Y is monotone.
- Threshold forms W_{T+a} <= W_T <= W_{T+b}. The local bound Phi_b >= phi(T+b+a). Pathwise monotone coupling of the Q_+ chains from T+b and T+a.
- Sliding a whole branch instead of a single leaf. A sign for the commutator -[D,S] O.
- Decoupled gamma-positivity with a free neutral weight. Joint stability with a variable marking C. Layers P(C_n >= 2) are not q-positive.
- Antitone expected + leaf rate on the whole cube of extreme marks (989 exact failures; first from the edge with marks all -).
- Real stability (manuscript 6, H) does not imply the cone property.

## 9. Why the formal induction does not close

W' = S W + 2 D E and E' = S E + ((1-q)/2) D W. Differentiating (B) across a pair produces second differences of E, then third differences of W times (1 - q). For (M1) the induction step is exactly Phi_b >= Phi_a (Lemma 5); at k = 0 it is a direct computation, for k >= 1 one needs a quantitative bound on psi_k(T'+b) - psi_k(T'+l) (fresh leaf versus its parent).

## 12. New in round 3: exact reformulations (proved)

### 12.1 Path-functional form. Everything is a statement about the martingale-difference sequence c_k.

Run the ORIGINAL (untilted) chain from T and let c_k = sigma/d of the vertex chosen at step k. For n >= 2 a vertex is a leaf iff |c| = 1, so

C(T_m) = C(T) + #{k <= m : |c_k| = 1}.

The weight of a history is Theta_m = prod_k (1 + c_k z). Multiplying cone elements gives: Theta_k = (x X_k + y Y_k)/2 with X_0 = Y_0 = 1, W_k = X_k - Y_k and

X_k = (1 + c_k) X_{k-1} - (q c_k/2) W_{k-1},  Y_k = (1 - c_k) Y_{k-1} - (q c_k/2) W_{k-1},  W_k = W_{k-1} + c_k (X_{k-1} + Y_{k-1}).

(Proof: 1 + cz = ((1+c) x + (1-c) y)/2; multiply by (xX + yY)/2 and use x^2 = 2x - q, y^2 = 2y - q, x + y = 2.) Hence X^m_T[f] = E_T[f(T_m) X_m] for every terminal functional f, and in closed form X_m + Y_m = 2 sum_j (1-q)^j e_{2j}(c), W_m = 2 sum_j (1-q)^j e_{2j+1}(c) (elementary symmetric polynomials of c_1..c_m). Two consecutive factors stay in the cone iff c c' <= 0: (1+cz)(1+c'z) has X = (1+c)(1+c') - c c' q. So the theorem says: under the original process, C is positively correlated with sign alternation of the attachment sequence, in the precise form E[C(T_m) X_m] in R_+[q]; since E[X_m] = 1 (martingale), every higher coefficient of X^m_T is a covariance of C(T_m) with a fixed polynomial of (c_1..c_m).

### 12.2 Forward identity (proved; exact check: 713 (T,m) cases, 0 mismatches)

n_m (X^{m+1}_T - X^m_T) = 2 X^m_T[lambda_+] - (q/2) W^m_T[mu],   n_m = n + m, mu = lambda_+ - lambda_-.

Proof. X^{m+1}_T = E[(C(T_m) + 1{|c_{m+1}| = 1}) ((1 + c_{m+1}) X_m - (q c_{m+1}/2) W_m)]. Given the past, E[c_{m+1}] = 0, E[1{|c| = 1}(1 + c)] = 2 lambda_+(T_m)/n_m (a leaf with parent w is chosen with probability 1/(n_m d_w)) and E[1{|c| = 1} c] = mu(T_m)/n_m. QED.

For the edge (mirror symmetry) this reads V_n := n(A_{n+1} - A_n) = (2 - q) X^{n-2}_e[lambda_+] + q Y^{n-2}_e[lambda_+]; hand checks: V_2 = 2, V_3 = q. Mechanism in words: W_k grows when attachments go to + vertices; those create - leaves, which lowers mu; so mu(T_k) and W_k are negatively correlated, and that covariance is the q-part of the increment.

### 12.3 The theorem needs G only at stars (proved; exact check below)

Under Q_+ a - leaf has weight 0, so from the edge and from any star St_j with + centre (j vertices) the chain moves to St_{j+1} with probability 1. Unrolling X^{m+1} = Q_+ X^m + q G^m along this deterministic path:

A_n(q) = X^{n-2}_e(q) = 1 + q * sum_{k=0}^{n-3} G^{n-3-k}(St_{k+2})   (n >= 3, St_2 = e),

and, by the edge form of D, G^m(St_j) = (1/(2j)) [ W^m(Br_j) - W^m(St_{j+1}) ], where Br_j is St_j with one extra vertex hung on a leaf. So the theorem is exactly (B) for the single pair (centre, leaf) of every star, summed along the diagonal. Exact checks: the formula for A_n for n = 3..11; the formula for G^m(St_j) in 30 cases (j = 2..6, m = 0..5); G^1(e) = 1/3, G^2(e) = 1/2, G^1(St_3) = 1/12, A_5 = 1 + (7/12) q. The catch: W^m on Br_j and on the mirrored star involves G on their Q_+ descendants (single - core 'spiders' and beyond), so an induction still has to pass through general trees.

### 12.4 Resolvent form

Q_-^j - Q_+^j = -2 sum_{i+k=j-1} Q_-^i D Q_+^k, so T_j = - sum_{i+k=j-1} D Q_-^i D Q_+^k (machine-checked on C in 132 (tree, j) cases). With R_0(u) = (1 - uS)^{-1} and M = u D R_0(u):

sum_m u^m G^m = (1/u) sum_{r>=0} q^r Pi^{r+1} C,   Pi = sum_j u^{j+1} T_j = -M^2 (1 - M^2)^{-1}.

Proof (by hand, not machine-checked). The first equality is Lemma 3 with u^{j_1+...+j_r+r-1} = u^{-1} prod u^{j_i+1}. For the second, sum_j u^{j+1} T_j = -[uD(1 - uQ_-)^{-1}][uD(1 - uQ_+)^{-1}] and (1 - uQ_+-)^{-1} = R_0 (1 -+ M)^{-1}, so Pi = -M(1+M)^{-1} M (1-M)^{-1}. QED.

So (T) is: every power of the single operator Pi maps C to a power series in u with nonnegative coefficients on every tree. The individual pieces -D Q_-^i D Q_+^k C are NOT all nonnegative (section 14).

## 13. New evidence in round 3 (exact unless marked float)

- X^{m+1}_T - X^m_T has nonnegative coefficients (monotone in the horizon): 713 cases, all signed trees with 2..9 vertices, horizons 0..8,8,7,6,5,4,3,2.
- W^m_T[lambda_+] <= 0 coefficientwise (the expected + leaf rate has a nonpositive odd part), same 713 cases. Consequently W^m_T[mu] <= 0 in that box (by mirror, W_T[lambda_-] = -W_{bar T}[lambda_+], and the box is closed under mirror; also checked directly).
- Real-rootedness in q: X^{m+1}_T and G^m_T have only real simple roots (exact Sturm counts) for all signed trees with 2..7 vertices and m up to 12,11,9,8,6,5 (279 cases each, constants included). G^m_T interlaces X^m_T (same tree, same horizon; exact strict Wronskian test): 235 nontrivial cases, 0 failures, including the (size, horizon) points (4,8), (4,9), (5,7), (5,8) where the cross-tree versions below fail.
- G^m of a tree of size n+1 interlaces G^{m+1}_T (T of size n, all pairs): 1040 nontrivial exact cases, 0 failures, but only for sizes 2..6 at m up to 8,7,6,5,4, i.e. BELOW the horizons where the cross-tree X statements break. Not yet informative.
- Float only: X^m_T interlaces X^{m+1}_T (same tree), 432 cases.
- Roots are widely separated (for A_7..A_10 about -1, -20 to -50, -100 to -300, ...).

## 14. Refuted in round 3 (exact witnesses; do not reuse)

1. Alternating sign rule for iterated bipartite differences (first difference of W >= 0, second difference of X and of E <= 0, ...). Formally this hierarchy closes under the recursion if X and Y are used separately at even order, but it is false pairwise at order 2. X: 515 failures in 6480 cases (first: 3-path with + centre, m = 2, pairs (centre,leaf),(centre,other leaf): second difference has q^0 coefficient +1/540). E: 4 failures in 6480 (first on 7 vertices, m = 2, q^1 coefficient +41/2268000). Only the D-weighted forms (-D^2 X >= 0 etc.) survive.
2. Cone membership of the leaf-rate functional: X^m[lambda_+] has negative coefficients (3-path with + centre, m = 2: (0, -1/96)); the symmetrised X[lambda_+] + Y[lambda_-] also fails (8-star with - centre, m = 2: -23/169344). So in the forward identity the term 2 X[lambda_+] is not nonnegative by itself; it needs the -(q/2) W[mu] term.
3. q-interlacing ladder. Idea: if G^m_T interlaces X^m of every child T+u, then X^{m+1}_T = Q_+X^m + qG^m is real-rooted and the induction could run on interlacing (a convex-cone relation). Exact strict Wronskian test of 'G^m_T interlaces X^m_T'' for T' ranging over ALL trees with one more vertex: no failure for start trees with 2, 3 vertices up to m = 12, 11, with 4 vertices up to m = 7, with 5 and 6 vertices up to m = 6, with 8, 9 vertices at m = 4, 3. Failures (all of them, 28; sizes 4 and 5 were run up to m = 9 and 8): start size 5, m = 7: 8 of 60 pairs (degrees of G, X = 3, 3); size 4, m = 8: 2 of 18 (degrees 3, 4); size 5, m = 8: 12 of 60; size 4, m = 9: 6 of 18 (degrees 4, 4). So it breaks already in degree 3, at horizon 7. Witness (a): T = path on 4 vertices, T' = star on 5 vertices with - centre, m = 8: roots of G are -20.7, -104.6, -535.7, roots of X are -8.26, -114.8, -277.1, -3231.7. (b) Children version (T' = T+u only): in the tested box it fails only at star -> next star, for the 4-star at m = 9 and the 5-star at m = 8 (both signs of the centre). For the 4-star with + centre, m = 9: roots of G^9_T are -22.99, -98.38, -372.3, -4113.8, roots of Q_+X^9(T) = X^9(St_5) are -3.50, -105.5, -145.9, -949.8. X^{10}_T is still real-rooted (-2.24, -49.9, -96.7, -409.3, -4432.8). So real-rootedness of X is not produced by 'G interlaces Q_+X'. Two more cross-tree statements also fail: G^{m+1}_T interlaces X^m of trees with two more vertices (410 failures in 2628; first: T = the edge, 4-star with - centre, m = 4); X^m of a tree with one more vertex interlaces X^{m+1}_T (10 failures in 1346; first: T = 3-path with - centre, 4-star with + centre, m = 5). Method lesson: an interlacing statement that survives m <= 6 has not been tested; test at m = 7..9 on 4 and 5 vertices.
4. Termwise positivity of the finer pieces -D Q_-^i D Q_+^k C: 1 negative in 477 pieces (3-path with - centre, i = 7, k = 0: -0.00186); from the edge the k = 0 pieces decay 0.333, 0.167, 0.0986, ..., 0.0061 at i = 8. Every sum T_j C stayed >= 0 (132 cases).

## 15. New in round 4 (challenger)

All numbers below are exact rational computations from the exact law of T_n (unlabelled trees, n <= 13 or 14), unless marked.

### 15.1 Backtrack-coin form (algebra; follows from section 0, not separately machine-checked)

(1 + sigma z/j) = ((j-1) + x_sigma)/j with x_+ = x, x_- = y. So a step that attaches at a vertex u of degree d is 'marked' with probability 1/d (this is the backtrack of section 0), a marked step carries x or y according to the sign of u, an unmarked step carries 1, and a_n(z) = E[C(T_n) x^{N_+} y^{N_-}] under the ORIGINAL chain, N_+- = number of marked steps at +- vertices. A leaf hit is always marked. Given a backtrack on an edge, the end is a fair coin independent of the past, so the marks are fair coins and the tilt only biases them: with p = y/2 the tilted chain is Q_p = Q_+ + p*Delta, Delta = -2D, and q = 4p(1-p). Statewise: P_z(T) = x^{C_+} y^{C_-} * prod over cores v of prod_{j=1}^{d_v-2} (j + x_{sigma_v})/(j+1), where C_+- = number of +- cores. Consequently A_n(q) = E[C(T_n) q^{min(N_+,N_-)} Lambda_r(q)] with r = |N_+ - N_-| and Lambda_r = (x^r + y^r)/2 = 1, 1, 2-q, 4-3q, 8-8q+q^2, ... (alternating signs): the theorem is a concentration statement for the fair walk N_+ - N_- weighted by C.

### 15.2 Defect expansion around the star path; the q^1 coefficient is positive for every n (PROVED)

Proposition. For n >= 4, A_{n,1} := [q^1] A_n = (1/2) sum_{j=2}^{n-1} (1/j) ( E_{Q_+}[C(T_n) | T_{j+1} = Br_j] - 1 ) > 0, where Br_j is the star St_j (+ centre) with one extra vertex hung on a leaf.

Proof. a_n(z) = A_n(1 - z^2) gives A_n'(0) = -a_n'(1)/2. a_n = (S + zD)^{n-2} C (e), so a_n'(1) = sum_{i=0}^{n-3} Q_+^i D Q_+^{n-3-i} C (e). Under Q_+ the edge moves through the stars with probability 1, so Q_+^i h(e) = h(St_{i+2}). By the edge form of D, D g(St_j) = (1/j)[g(St_{j+1}) - g(Br_j)]. Finally Q_+^r C(St_{j+1}) = 1. So a_n'(1) = sum_j (1/j)(1 - E_{Q_+}[C(T_n) | Br_j]). Positivity: C never decreases; C(Br_j) = 2 for j >= 3, and from Br_2 (3-path with - centre) the first Q_+ step hits a + leaf with probability 2/3. Hence A_{n,1} >= (1/2) sum_{j=3}^{n-1} 1/j + (1/6)*1{n >= 4} > 0. QED.

Exact check: the formula reproduces A_{n,1} for n = 4..11 (1/3, 7/12, 569/720, 25109/25920, 4904693/4354560, ...), with the Q_+ chain from Br_j enumerated exactly.

Note. This does NOT prove (M1) or G(0) >= 0 on general trees; it proves the sum over the star diagonal that the theorem uses, at order q^1.

All orders (algebra; only the case k = 1 is machine-checked). Write a_n = sum_j Omega_j p^j, Omega_j = sum of all words with j letters Delta and n-2-j letters Q_+, applied to C at the edge (j defects off the star path). With t = q/4 = p(1-p) one has p = t*Cat(t) (Catalan series) and p^j = sum_i B(j,i) t^{i+j}, B(j,i) = (j/(2i+j)) binom(2i+j, i) > 0 (ballot numbers). Hence

4^k A_{n,k} = sum_{j=1}^{k} B(j, k-j) Omega_j:   4 A_1 = Omega_1,  16 A_2 = Omega_1 + Omega_2,  64 A_3 = 2 Omega_1 + 2 Omega_2 + Omega_3.

So the q^k coefficient only sees histories with at most k defects off the deterministic star path. The Omega_j are not sign-definite (a_n has degree 2*deg A_n in p with alternating top signs), so positivity is a statement about these ballot-weighted sums. For k = 2: Omega_2 has a negative part -sum_{j<j'} (2/j)(2/j')(E_+[C | Br_j'] - 1) and a positive part sum_j (2/j) sum_r E_{Q_+}[ Delta Q_+^{..} C (T_r) | Br_j ], which lives on the Q_+ descendants of Br_j (trees with a single - core).

### 15.3 The harmonic weights 1/j are exactly critical (evidence, exact)

Replace each factor (1 + sigma z/j) of P_z by (1 + sigma z*omega_j) and keep the original chain and C.

- omega_1 = 1, omega_j = t/j for j >= 2: all coefficients nonnegative for t = 0, 1/4, 1/2, 3/4, 1 (n = 3..14). Fails for t = 5/4 (n = 6: 1.2086 + 0.5997 q - 0.0110 q^2), 3/2, 2. Threshold t*(n) by bisection: 1.0948, 1.1018, 1.0375, 1.0381, 1.0126, 1.0126, 1.0045, 1.0044 for n = 6..13. So t*(n) - 1 shrinks by about 3 every two steps: at t = 1 the margin vanishes as n grows.
- omega_j = 1 for all j: fails at n = 5 (2 - 0.4167 q). omega_j = 2/(j+1): fails at n = 6. omega_j = 1/j^2, omega_j = 1/(2j-1), and the truncation omega_1 = 1, omega_2 = 1/2, omega_j = 0 after: pass for n <= 14.
- omega_1 = s < 1 with omega_j = 1/j for j >= 2: fails from n = 6 (s = 9/10, 3/4) and from n = 5 (s = 1/2). So lowering the leaf weight alone also breaks it.
- omega_2 alone raised above 1/2: threshold 0.753, 0.836, 0.703, 0.724 at n = 8, 10, 12, 13 (no clear trend).

Reading. For t != 1 the product is not a martingale, E[P] != 1, and a is dominated by E[C]*E[P]; only at the harmonic weights does E[P_z] = 1 kill that term, leaving the covariance: for k >= 1, A_{n,k} = [q^k] E[(C(T_n) - c) P_z(T_n)] for every constant c. Example (algebra): for even n the top coefficient is A_{n,n/2-1} = E[ C(T_n) (-1)^{(n_+ - n_-)/2} / prod_v (d_v - 1)! ] (n_+- = number of +- vertices), while the same expectation without C is exactly 0. Values: 1/144 (n = 6), 3011/26127360 (n = 8), 1.2e-6 (n = 10), 9.0e-9 (n = 12). Consequence for strategy: no argument that tolerates a fixed relative increase of the weights omega_j (j >= 2) can prove the theorem for all n; the proof has to use the martingale identity exactly. Arguments that are monotone under LOWERING omega_j for j >= 2 with omega_1 = 1 are not excluded (t in [0,1] passes; t = 0 is the statement that E[C x^{C_+} y^{C_-}] is q-positive).

### 15.4 Pairing identity and the vertexwise refinement R

Identity (proved). For m >= 3, V_m = m(A_{m+1} - A_m) = E_z[ sum over leaves l of x_{sigma_l}/d_{parent(l)} ]. The parent w of l is a core; the step at which w itself was first hit contributed the factor x_{sigma_w} = x_{-sigma_l}. The two factors multiply to exactly q, so

V_m = q * E[ sum over cores w of (l_w/d_w) * P_z(T_m)/(1 + sigma_w z) ]   (l_w = number of leaf neighbours of w).

This explains V_m(0) = 0, and pairs every leaf hit with the earlier leaf hit of its parent (a tree-shaped pairing, not a matching).

Conjecture R (vertexwise; 0 failures in all 55 cases with m <= 11, exact). Let v be the vertex created at step j (or an initial vertex) and m > j. Then rho(j,m;q) := P_z(v is first hit at the step T_m -> T_{m+1}) is a polynomial in q with nonnegative coefficients. The sum over v is A_{m+1} - A_m (checked for m = 2..11), so R implies the theorem and refines the positivity of V_m. Useful form: rho = (1/m) E_z[ x_{sigma_v} 1{v not hit before m} / d_w(T_m) ], w the parent of v: only the degree process of the parent and the survival of v enter.

### 15.5 Refuted in round 4 (exact witness; do not reuse)

All-start-trees cone version of R: for a signed tree T with a marked leaf v, f(z) = E_T[prod(1 + c_k z); v first hit at step m] = (xX + yY)/2 with X, Y >= 0. 123 cases (start sizes 2..6, final size up to 12 or 13): no failure for start sizes 2 and 3 (m up to 9 and 8); 20 failures for sizes 4, 5, 6. First witness: 4-star, v a leaf, m = 3: q^2 coefficient of X and of Y = -1.45e-6, negative for every m = 3..8; the 5-star fails from m = 3 too. So R, like everything else here, is true only after averaging over the history from the edge.

## 10. Proposed attack for the next round

1. Work on (B) only for the star pairs that the theorem uses (section 12.3) and find which auxiliary statements on spiders are needed; the Q_+ chain is closed on trees with a single - core (state: number l of + leaves at the - core, degrees e_i of its + core neighbours), so M1 for that class is a statement about one explicit urn-like chain. (Transition rates for that chain were sketched by hand this round and NOT machine-checked; rederive before use.)
2. Use the path-functional form 12.1: look for a direct covariance argument (C counts the steps with |c_k| = 1; a + leaf hit at step k was created by a step j < k with c_j < 0, and (1+z)(1 - z/d) = (1 - 1/d) x + q/d is in the cone). The obstruction is the conditional law of the other steps given the pair (j,k).
3. If an interlacing invariant is wanted, the only X-statement that survived the horizons where the others broke is same-tree: G^m_T interlaces X^m_T. Its natural recursion is the forward identity 12.2 (same start tree, changing terminal functional), not the first-step recursion.
4. (Round 4) Second coefficient by the defect expansion 15.2: prove 16 A_{n,2} = Omega_1 + Omega_2 >= 0 for all n. It needs only the Q_+ chain on single - core trees with one further defect; if the mechanism is clean, the ballot-weighted sum for general k is the target. This route never leaves a finite-defect neighbourhood of the star path and so avoids the all-start-trees induction that sections 8, 14 and 15.5 keep refuting.
5. (Round 4) Conjecture R from the edge, via the parent-degree form of rho in 15.4.

## 11. Lean blueprint outline (provisional; modules 1-4 are settled mathematics)

Mathlib probe (round 2): nothing relevant for coefficientwise positivity of a composed polynomial; none is needed. This route uses only finite sums over Fin, Polynomial Q ring identities and induction.

1. `Lemmas/Birth.lean`: P_z under appending a parent; `prob` recursion; a_n(z) as a sum over histories of prob * prod(1 + c_k z) * C.
2. `Lemmas/Swap.lean`: the 0 <-> 1 relabelling bijection on `ParentVec n`; gives X_e = Y_e.
3. `Lemmas/Cone.lean`: Lemma 1 for functionals on histories (start = any prefix history), Lemma 2.
4. `Lemmas/Unroll.lean`: Lemma 3 and the star reduction 12.3.
5. `Lemmas/Bridge.lean`: (G) via (T) or (B). OPEN.
6. `Main.lean`: A := X^{n}_e, assemble.

Do not start module 5 before the bridge has a proof on paper.

## Referee report
-
