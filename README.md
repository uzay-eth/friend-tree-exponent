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

Public research checkpoint of six unrefereed AI-assisted drafts (`round5-*`) extending the random friend tree.

**Replay record.** In a clean git-archive replay, all six verification suites passed (`round5-mixed/run.sh`, `round5-multi/run.sh`, `round5-two/run.sh`, `round5-hubs/{half,check}.py`, `round5-leaf/check.py`, and `round5-parity/{check,cost}.py` defaults), all six rebuilt PDFs matched the checked-in bytes, and the pinned Lean `audit.py --kernels` passed on both modules, all 15 named theorems, and all six kernels with the locked Mathlib revision. This confirms artifact replay only; it is not an independent mathematical derivation or human peer review, and no sandboxed proof-finder comparator verdict is claimed.

| Draft | Model and takeaway (unrefereed proposals) | Files |
|---|---|---|
| **Independent attachments (Q6)** | With $`b \ge 1`$ independent uniform targets and retained parallel edges (multigraph), the proposed threshold is $`b=3`$: asymptotically linear expected maximum for $`b \le 3`$ and polynomially sublinear maximum a.s. and in mean for fixed $`b \ge 4`$. | [README](round5-multi/README.md) · [PDF](round5-multi/multiple.pdf) |
| **Partial redirection (Q7)** | Attaching to a uniform vertex with fixed probability $`p \in (0,1)`$ and otherwise to a uniform neighbour gives a proposed sharp threshold at $`p_c = R/(1+R) \approx 0.821535`$ between polynomial degrees ($`p < p_c`$) and polylogarithmic degrees ($`p \ge p_c`$, including $`p=5/6`$). | [README](round5-mixed/README.md) · [PDF](round5-mixed/transition.pdf) |
| **Walk length parity (Q8)** | Attaching at the end of a length-$`K_n`$ simple random walk (no holding) from a uniform vertex yields linear hubs with unit mass iff $`k`$ is odd at fixed length, and under bounded-mean varying lengths governs leaf density by Cesàro mean and linear hubs by the harmonic sum $`\sum p_j/j`$. | [README](round5-parity/README.md) · [PDF](round5-parity/parity.pdf) · [Lean](round5-parity/lean/README.md) |
| **Odd-walk hub fluctuations** | At fixed odd walk length $`k = 2a+1`$, finite top rankings stabilize permanently and fluctuations around $`n Z_{(i)}`$ shift at $`k=5`$ from centred $`\sqrt n`$ Gaussian ($`k=1,3`$) to eventually positive $`n^{\gamma_k}`$ corrections ($`k \ge 5`$, $`1/2 < \gamma_k < 1`$). | [README](round5-hubs/README.md) · [PDF](round5-hubs/hubs.pdf) |
| **Two-step walks (Q8, $`k=2`$)** | For length-two simple random walks (returns allowed), a two-equation branch fixed-point system defines a unique proposed exponent $`H \in (0.245, 0.380)`$ for all rescaled degrees, maximum degree, permanent rankings, and empirical branch frequencies. | [README](round5-two/README.md) · [PDF](round5-two/two.pdf) |
| **Uniform leaf redirection** | Choosing a uniform **leaf** and attaching to either end of its edge with probability $`1/2`$ gives an exact integral formula, a stretched-exponential degree tail of shape $`1/3`$, and joint Gumbel/Gaussian extreme limits around $`\frac{16}{27\pi^2}(\log n)^3`$ (and $`1/4`$ that scale for protected vertices). | [README](round5-leaf/README.md) · [PDF](round5-leaf/leaf.pdf) |

Replay commands and technical details are in each linked README.

**Scope and remaining gaps.**
- **Lean formal scope:** [round5-parity/lean/](round5-parity/lean/README.md) covers **only** fixed walk length $`k \ge 0`$ from a single edge (15 named theorems in `WalkParity.lean` and `WalkPath.lean`, pinned to Lean 4.35.0 and Mathlib `56a005855ea17e0b0958f73ec801ae140b0a1679`, matching Round 4 `k = 11` byte for byte). Variable-length laws, arbitrary connected simple seeds, even-length positive polynomial lower bounds, rare-step constants $`\lambda_k`$, height/distance limits, Round 4's `7/20` two-step bound, and all five other drafts are **outside** Lean.
- **Finite checks vs paper proofs:** The Python/C++17 suites certify only finite local drift inequalities, cell/tree recursions, interval bounds, or finite regression/diagnostic identities (and in `round5-leaf`, small-degree rationals and floating-point diagnostics only). The analytic reductions and stochastic limit theorems remain unrefereed paper arguments.
- **One-step open problems:** None of these drafts determines the exact value or rationality of the one-step core exponent $`\mu`$ (still enclosed only in $`[0.565714341933, 0.565736986679]`$), nor the full-range almost-sure exact-degree law ($`k \to \infty`$, $`k/n \to 0`$).
- **Draft-specific gaps and exclusions:** Positivity of the non-condensation event at $`b=3`$, common-target/simple-graph/without-replacement models, and growing $`b`$ (`round5-multi`); sharp exponents for general even lengths $`k \ge 4`$ (`round5-parity`); a closed form or tighter enclosure for $`H \in (0.245, 0.380)`$ (`round5-two`); uniformity in a finite targeting exponent (`round5-leaf`).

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
