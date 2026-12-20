# The non-leaf growth exponent of the random friend tree

**Can Uzay** · [Paper (PDF)](paper/friend-tree-exponent.pdf) · [Supplement: complete proofs (PDF)](paper/friend-tree-exponent-supplement.pdf) · [Statement map](docs/proof-map.md) · [Check it yourself](#check-it-yourself) · [December 20, 2026 — Persistent Run](#december-20-2026-persistent-run)

Start with an edge. At each step, pick a vertex uniformly, pick one of its neighbours uniformly, and attach a new leaf to that neighbour. The non-leaves form the **core**, which Krapivsky and Redner call the *nucleus*. $`C_n`$ counts the non-leaves when the tree has $`n`$ vertices.

A leaf becomes a non-leaf only when its one neighbour is chosen and passes it the new leaf. So two trees with the same number of non-leaves can grow at different rates. For example, two adjacent non-leaves with 1 and 3 leaves give a promotion probability of $`5/24`$ at the next step, while 2 and 2 leaves give $`2/9`$.

**Results.**
- $`\log C_n/\log n`$ and $`\log\mathbb E C_n/\log n`$ converge to the same exponent $`\mu`$.
- $`C_n/n^\mu`$ converges almost surely to a positive random variable with a density.
- Exact computer-assisted certificates give $`0.565714341933\le\mu\le0.565736986679`$, rounded outwards. This excludes $`17/30`$, the value Strogatz asked about, and every rational with denominator below 426, but not $`241/426`$.
- The exact value of $`\mu`$, and whether it is rational, are open.
- No human referee has checked the proofs, which were developed and cross-checked with substantial help from AI models.

The paper states each result with the argument behind it. It proves PREC in its own appendix and points to the complete proof of every other result in the supplement. Every result has a persistent tag, which the paper, the supplement and this repository all use.

| Tag | Result | Proof |
|---|---|---|
| EXP | common exponent in mean and almost surely; $`113/200\le\mu\le1133/2000`$ | supplement §EXP, §MOT3 |
| ENC | $`0.565714341933\le\mu\le0.565736986679`$; any rational $`\mu`$ has denominator $`\ge426`$ | supplement §ENC |
| AMP, DEN | $`C_n/n^\mu\to X`$ a.s., $`0<X<\infty`$, with a density | supplement §CORE, §DEN |
| AMP, DEG | fixed-degree fractions of the core converge a.s. to $`p_k\sim\mu Ak^{-1-\mu}`$ (size limit first) | supplement §CORE |
| MASS | limiting degree shares sum to one a.s. | supplement §MASS |
| ORD | founders' shares agree in law; strict stochastic order from label two onward | supplement Part II (birth-order module), §ORD |
| PREC | $`\mathbb E C_n`$ is not P-recursive; says nothing about whether $`\mu`$ is rational | paper, Appendix PREC |

These answer Questions 1–4 of [Addario-Berry et al., *Random friend trees*, §7](https://arxiv.org/html/2403.20185v1#S7). The fixed-degree law takes the size limit before the degree limit; across the full range $`k\to\infty`$, $`k/n\to0`$, the exact-degree law is proved only for means and the almost-sure law only for cumulative counts (supplement §NOTES, narrower review). An almost-sure exact-degree law across that full range is open.

<a id="december-20-2026-persistent-run"></a>
## December 20, 2026 — Persistent Run

Public research checkpoint of six AI-assisted drafts (`round5-*`) exploring extensions of the random friend tree. All research in this run is frozen at this checkpoint; **no human refereeing is claimed**, and **independent source-host replay of the six suites, PDF rebuilds, and Lean build/audit is run separately and not claimed here**.

### Evidence tiers and scope boundaries

- **Lean 4 formalization (narrow fixed-length scope only).** [round5-parity/lean/](round5-parity/lean/README.md) targets **15 named theorems** in [WalkParity.lean](round5-parity/lean/WalkParity.lean) and [WalkPath.lean](round5-parity/lean/WalkPath.lean) (pinned to Lean 4.35.0 and Mathlib `56a005855ea17e0b0958f73ec801ae140b0a1679`, matching the Round 4 `k = 11` model and statement byte for byte, audited against `[propext, Classical.choice, Quot.sound]`). Its scope is strictly **fixed walk length $`k \ge 0`$ starting from a single edge** (expectation and almost-sure parity classifications for linear hubs and leaf density, odd-length unit limiting mass and sublinear core, and even-length upper bounds on maximum degree and leaves). Everything else — variable-length walks, arbitrary connected simple seeds, positive polynomial lower bounds at even lengths, rare-step constants $`\lambda_k`$, height/distance limits, the Round 4 `7/20` two-step bound, and all five other drafts — is **outside** Lean. No sandboxed proof-finder comparator verdict is claimed.
- **Finite reproducible checks.** The Python and C++17 programs in each folder check finite local drift inequalities, cell/tree recursions, interval bounds, or finite regression/diagnostic identities. They do **not** verify the analytic reductions from arbitrary/infinite graphs or the probabilistic limit theorems in the manuscripts.
- **Unrefereed paper proposals.** All six manuscripts (`round5-*/*.pdf`, `*.tex`) are AI-assisted proof proposals awaiting independent human review.

### Drafts, exact models, and replay commands

| Folder | Exact mathematical model | Proposed claims (unrefereed) | Evidence & replay (from repo root) | Scope & remaining gaps |
|---|---|---|---|---|
| [round5-multi](round5-multi/README.md) | **Independent friend attachments (Q6).** Start from one edge; each newcomer takes $`b \ge 1`$ independent uniform old vertices (with replacement, pre-birth graph), traverses a uniform incident edge from each, and attaches to all $`b`$ endpoints **retaining parallel edges** (multigraph). | Threshold at $`b=3`$: asymptotically linear expected maximum degree for $`b \in \{1,2,3\}`$ (full condensation a.s. for $`b=1,2`$; positive-probability condensation vs vanishing-shares / sublinear-maximum dichotomy at $`b=3`$); polynomially sublinear maximum a.s. and in mean for fixed $`b \ge 4`$. | [PDF](round5-multi/multiple.pdf) · [TeX](round5-multi/multiple.tex) · [arguments](round5-multi/threshold/arguments.tex) · [arithmetic](round5-multi/threshold/arithmetic.tex)<br>`bash round5-multi/run.sh`<br>`bash round5-multi/build.sh` | Finite integer/rational drift tables only (not Lean-checked). Whether the non-condensation event at $`b=3`$ has positive probability is **open**. Excludes common-target, collapsed simple-graph, and without-replacement models, and growing $`b`$. |
| [round5-mixed](round5-mixed/README.md) | **Partial redirection (Q7).** Start from one edge; at each step pick a uniform vertex and attach a new leaf to it with fixed probability $`p \in (0,1)`$, or to a uniform neighbour with probability $`1-p`$ (constant redirection with $`\alpha=0`$, $`r=1-p`$). | Sharp degree threshold at $`p_c = R/(1+R) \approx 0.821535`$, $`R = \min_{0<a<1} \pi(1+a)/\sin(\pi a)`$: polynomial exponent $`\beta(p)>0`$ with $`\log(1/\beta(p)) \sim C/\sqrt{p_c-p}`$ for $`p < p_c`$; polylogarithmic fixed/max degrees $`(\log n)^{1+a}`$, $`(\log n)^{1+2a}`$ for $`p \ge p_c`$ (critical $`(\log\log n)^{-\kappa}`$, $`(\log\log n)^{-2\kappa}`$ at $`p=p_c`$), placing $`p=5/6`$ on the polylogarithmic side. | [PDF](round5-mixed/transition.pdf) · [TeX](round5-mixed/transition.tex)<br>`JOBS=4 bash round5-mixed/run.sh`<br>`bash round5-mixed/build.sh` | 20-band integer Volterra/interval checks + regression controls only (not Lean-checked). Stochastic reductions are paper-only. Concerns vertex degrees for $`0 < p < 1`$, not the one-step core exponent $`\mu`$ at $`p=0`$. |
| [round5-parity](round5-parity/README.md) | **Simple random walk attachment (Q8).** Start from any finite connected simple graph ($`s \ge 2`$; single edge only in Lean); at size $`n`$ run a fresh simple random walk (no holding) of length $`K_n \ge 0`$ from a uniform vertex and attach a new leaf at the endpoint. | Fixed length $`k`$: linear hubs with a.s. unit mass and sublinear core iff $`k`$ is odd; sublinear max degree and $`\limsup L_n/n \le \sqrt{3}-1`$ for even $`k \ge 0`$ (plus positive polynomial fixed-degree lower bounds for even $`k \ge 2`$). Adaptive bounded-mean lengths: $`L_n/n \to 1 \iff P_n \to 0`$, linear hubs survive $`\iff \sum p_j/j < \infty`$, rare-even scaling $`n e^{-\lambda_k H_n}`$, distance/height limits. | [PDF](round5-parity/parity.pdf) · [TeX](round5-parity/parity.tex) · [Lean](round5-parity/lean/README.md)<br>`python3 -IBu round5-parity/check.py`<br>`python3 -IBu round5-parity/cost.py`<br>`bash round5-parity/build.sh`<br>Lean: `cd round5-parity/lean && lake exe cache get && lake build && lake env python3 -IBu audit.py --kernels` | **Only** fixed length from a single edge is in Lean (15 theorems; `--kernels` needs extra kernel checkers, initial `cache get` needs network). Variable lengths, arbitrary seeds, even lower bounds, $`\lambda_k`$, and distances are unrefereed paper-only. General even upper bounds do not recover sharp exponents (nor Round 4's $`7/20`$ for $`k=2`$). |
| [round5-hubs](round5-hubs/README.md) | **Odd-walk hub fluctuations.** Fixed odd length $`k = 2a+1`$ simple random walk attachment (no holding) from a uniform vertex, starting from any finite connected simple graph ($`\ge 2`$ vertices). | Permanent strict stabilization of every finite top ranking with Lebesgue-equivalent joint share law; hub non-leaf neighbours grow as $`\log n`$ ($`k=1`$) or $`W_v n^{\gamma_k}`$ ($`k \ge 3`$ odd); fluctuation transition at $`k=5`$ from centred $`\sqrt n`$ Gaussian fluctuations ($`k=1,3`$, $`\gamma_3 < 1/2`$) to eventually positive $`n^{\gamma_k}`$ corrections ($`k \ge 5`$ odd, $`1/2 < \gamma_k < 1`$); critical 3/5-step mixture law. | [PDF](round5-hubs/hubs.pdf) · [TeX](round5-hubs/hubs.tex)<br>`python3 -IBu round5-hubs/half.py`<br>`python3 -IBu round5-hubs/check.py`<br>`bash round5-hubs/build.sh` | Builds on unrefereed companion inputs in [parity.pdf](round5-parity/parity.pdf) (not Lean-checked). Finite code certifies only $`U_k(1/2)`$ bounds and local identities, not stochastic/analytic reductions. $`\gamma_k`$ counts one hub's non-leaf neighbours, distinct from the one-step core exponent $`\mu`$. |
| [round5-two](round5-two/README.md) | **Two-step walk attachment (Q8, $`k=2`$).** Start from any finite connected simple graph ($`n_0 \ge 2`$); from a uniform vertex take two successive uniform neighbour steps (immediate returns allowed) and attach a new leaf at the endpoint. | Unique exponent $`H \in (0.245, 0.380)`$ from a two-equation cemetery-rooted branch fixed-point system; $`n^{-H} d_v(n)`$ and $`n^{-H}\Delta_n`$ converge a.s. and in all positive moments to positive finite limits ($`\ell^p`$ iff $`p > 1/H`$); permanent strict top rankings with Lebesgue-equivalent amplitudes; total-variation convergence of empirical active-branch frequencies. | [PDF](round5-two/two.pdf) · [TeX](round5-two/two.tex)<br>`bash round5-two/run.sh`<br>`bash round5-two/build.sh` | Finite integer C++17 (UBSan) bounds and size $`\le 11`$ tree audit only (not Lean-checked). Gives wide enclosure $`H \in (0.245, 0.380)`$ rather than a closed form or tight value. Separate from the one-step core exponent $`\mu`$. |
| [round5-leaf](round5-leaf/README.md) | **Uniform leaf redirection.** Start from one edge; at each step pick a **leaf** uniformly and attach a new leaf to either end of its incident edge with probability $`1/2`$ each (leaf-targeting limit of closed-neighbourhood / constant redirection; distinct from uniform-vertex partial redirection in `round5-mixed`). | Positive integral formula for every limiting degree/leaf-degree probability $`p_d(y)`$; stretched-exponential tail with exact log-scale shape $`1/3`$ and $`s^{-1/2}`$ prefactor; $`\Delta_n \sim \lambda(\log n)^3`$ a.s. with $`\lambda = 16/(27\pi^2)`$, Gumbel/Poisson extremes with correlation-$`1/2`$ Gaussian log-label and leaf marks; independent protected-vertex ($`d_v \ge 2, k_v = 0`$) extremes with $`\lambda/4`$. | [PDF](round5-leaf/leaf.pdf) · [TeX](round5-leaf/leaf.tex)<br>`python3 -IBu round5-leaf/check.py`<br>`bash round5-leaf/build.sh` | Purely paper-only unrefereed draft (not Lean-checked). `check.py` runs small-degree exact rational checks and floating-point diagnostics only; it proves no limit theorem. Applies to the limiting leaf-targeting rule with no uniformity in a finite targeting exponent. |

### Genuine remaining gaps

- **One-step core exponent $`\mu`$.** None of the December 20 drafts determines the exact value or rationality of the one-step random friend tree core exponent $`\mu`$ (still enclosed only in $`[0.565714341933, 0.565736986679]`$).
- **One-step full-range exact-degree law.** The almost-sure exact-degree law across $`k \to \infty`$, $`k/n \to 0`$ in the main paper remains open.
- **Unrefereed status & pending independent replay.** Independent human mathematical review of all six drafts, formal verification beyond the single-edge fixed-length Lean scope in `round5-parity/lean/`, and independent source-host replay of the six suites, PDF builds, and Lean build/audit remain outside this commit's claims.
- **Draft-level open problems and exclusions.** Positivity of the non-condensation event at $`b=3`$ and the common-target / simple-graph / without-replacement / growing-$`b`$ variants (`round5-multi`); sharp exponents for general even walk lengths $`k \ge 4`$ (`round5-parity`) and a closed form or tight enclosure for $`H \in (0.245, 0.380)`$ (`round5-two`); uniformity in a finite targeting exponent (`round5-leaf`).

## What is new here, and what came before

- **Krapivsky and Redner** estimated $`\mu\approx0.566`$ from fitted slopes between 0.5652 and 0.5673 ([2017, §5.1](https://arxiv.org/abs/1706.01514)).
- **Steven Strogatz** publicized the question in a [2022 post](https://x.com/stevenstrogatz/status/1572287647715934210) relaying Redner's account: “it’s an open problem to prove that 17/30 is really the exponent.”
- **Addario-Berry, Briend, Devroye, Donderwinkel, Kerriou and Lugosi** named the random friend tree, proved bounds on core growth and asked the questions of their Section 7 ([Random friend trees](https://arxiv.org/abs/2403.20185)).
- **[Christopher D. Long](https://github.com/long-mathematics/friend-tree-growth)** gave an earlier certified exclusion of 17/30, $`\mu\le0.5664485422`$, with a [characterization of $`\mu`$ by discounted generation sums and a terminating two-sided approximation](https://github.com/long-mathematics/friend-tree-growth/tree/090bbbe5faec83ec4124bd427eb5fda32c79bef1). He also proved $`\mathbb E C_n\asymp n^\mu`$.
- **Mohamed Sabba** reported the interval $`[0.565615,0.565809]`$ and an estimate of 0.5657237 ([interval](https://x.com/ma_sabba/status/2124768206141206762), [estimate](https://x.com/ma_sabba/status/2124791407667716208)).
- **Hartle, Krapivsky, Redner and Zhang** reported a finite-size fit of 0.569 ([Fig. 6](https://arxiv.org/html/2604.01540v1#S3.F6)), outside the certified interval.

**New here:**
- the enclosure to width about $`2.3\times10^{-5}`$ and the denominator bound;
- the almost-sure limit $`X`$ and its density;
- the fixed-degree law;
- unit hub mass;
- the birth-order module;
- the non-P-recursiveness of the mean.

The three-vertex bounds of Theorem EXP first appeared in the author's [earlier preprint](https://github.com/uzay-eth/friend-tree-exponent/blob/a0972085ad72ad5685ae7b424988648d1965e73c/paper/friend-tree-exponent.pdf).

## Check it yourself

From the repository root on x86-64 Linux:

1. **Compact replay.** `bash verify/compact_replay.sh` needs Python 3.10+ and `g++` with C++17. It runs:
   - the exact checks behind PREC;
   - the receipt arithmetic behind the lower endpoint of ENC, with planted defects;
   - both stochastic-order certificates of ORD, with their audits and controls;
   - the check that the printed enclosure matches the receipts.

   It ends with `=== ALL COMPACT CHECKS PASSED ===`.
2. **Three-vertex bounds.** `bash verify/run_all.sh` checks both sides of the numerical bounds of EXP ([setup](verify/README.md)). It takes about 11 minutes and 2.19 GiB of RAM.
3. **Selected supporting results.** `bash round2/verify/run_all.sh` replays 42 selected results ([setup](round2/verify/README.md)). It takes about 6 minutes and 605 MiB.
4. **Five-vertex upper endpoint.** Rebuild and verify the pair of five-vertex tables as in the [rebuild guide](round2/verify/gold/README.md). Allow 10 GiB of RAM to build, 20 GiB to verify and 12 GiB of disk.
5. **Refined lower endpoint.** The 13 GB lower witness is not stored here. [verify/refined-lower](verify/refined-lower/README.md) explains how to regenerate it byte for byte and how to replay it with the undefined-behaviour sanitizer.
6. **Paper and supplement.** [Building the paper](paper/README.md) rebuilds both PDFs from the [source bundle](paper/friend-tree-exponent-source.tar.gz). The [editorial checks](paper/checks/README.md) compare printed numbers with receipts. They also compare the transcribed proofs with their sources, formula by formula, and check every link.

A passing program run checks finitely many inequalities. The reductions from all trees to those inequalities are proved in the supplement and are not checked by the programs.

## Repository

The [statement map](docs/proof-map.md) links each tag to its proof, sources, checkers and review scope. Earlier repository material is kept unchanged, including every proof, review and research folder cited by the paper. The [credit record](round2/who-did-what.md) and [review archive](round2/reviews/README.md) say which model wrote and which checked each part. Can Uzay directed the work and is responsible for the manuscript.
