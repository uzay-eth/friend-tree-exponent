# The degree transition with partial redirection

[Research manuscript](transition.pdf) · [LaTeX source](transition.tex) · [Recompute the bounds](run.sh) · [The separate parity problem](../round5-parity/README.md)

This draft studies the degree question in [Addario-Berry et al., Section 7, Question 7](https://arxiv.org/html/2403.20185v1#S7). Start with one edge. Select a uniform vertex. Attach a leaf to it with probability $p$, and to a uniform neighbour of it otherwise. Keep $0<p<1$ fixed. The same rule is the $\alpha=0$, $r=1-p$ instance of [constant redirection](https://arxiv.org/html/2512.22542v2).

**Status.** Unrefereed AI-assisted research for independent mathematical review. The proof combines probability arguments and a finite interval calculation. Running the code checks that calculation. The stochastic arguments and the translation of the bounds into code still require mathematical scrutiny. No human referee or Lean verification is claimed for this manuscript, and independent source-host replay of `run.sh` and `build.sh` is run separately and not claimed here.

## What changes at the threshold

Let $d_v(n)$ be a fixed label's degree and $\Delta_n$ the maximum. Define

$$
 B(a)=\frac{\pi(1+a)}{\sin(\pi a)},\qquad R=\min_{0<a<1}B(a),
 \qquad p_c=\frac{R}{1+R}=0.8215349763\ldots.
$$

* **Below $p_c$** there is a positive exponent $\beta(p)$. Dividing the degrees by $n^\beta$ gives simultaneous positive limits for every fixed label and the maximum. Only finitely many labels ever lead. The whole degree sequence converges with this normalization in $\ell^r$ for $r>1/\beta$.
* **At and above $p_c$** take the smaller root of $B(a)=p/(1-p)$, allowing the double root at equality. The fixed and maximum degrees have powers $1+a$ and $1+2a$ of $\log n$. At criticality multiply these by powers $-\kappa$ and $-2\kappa$ of $\log\log n$ respectively, where $\kappa=0.897182465\ldots$. The paper gives almost sure equivalents with deterministic leading constants. Every leading label is $n^{1/(1+2a)+o(1)}$.
* **Approaching from below**, $\sqrt{p_c-p}\log(1/\beta(p))$ tends to $\pi^2\kappa\sqrt{p_c(1-p_c)/2}=2.397480649\ldots$. Section 6 also derives the transition of the renewal mean through this window.

In particular, at **$p=5/6$** the exponent relative to $n$ is zero. The powers of $\log n$ are $1.3065410774\ldots$ and $1.6130821549\ldots$. The earlier [five-sixths draft](../round4-proof-finder/q7-five-sixths/DRAFT-main.md) left the large-age comparison open. The new proof includes the double root, where a constant-power comparison would lose its strict margin.

All these claims concern degrees. The exponent $\beta(p)$ measures growth of individual hubs. The [one-step core exponent](../README.md) $\mu$ measures the number of non-leaves in a different process at $p=0$. Its exact value and rationality remain open.

## Proof guide

| Location | Main argument |
| --- | --- |
| Sections 1–2 | Direct-birth time scale, $q=(1-p)/p$, alternating inclusion of subtrees, and the kernel $k(t)=q\,\mathbb E[1/D(t)]$ of a vertex with an inert parent stub. A Laplace inequality forces $q\le1/R$ whenever the kernel has unit mass. |
| Section 3 | Control the first possible contact of the renewal mean with a multiple of $t(t^{a_*}+5/4)$. A decreasing majorant and an integrated gain give a strict comparison for all late ages. |
| Section 4 | Expose whole reproduction schedules in order of birth. A product of conditional generating functions bounds the feedback from siblings. A second-moment estimate gives an inverse-degree bound up to first contact. |
| Section 5 | Renewal averaging selects the smaller root, with an integrable error away from criticality. |
| Section 6 | Linearize on logarithmic time, invert the renewal remainder, and retain the quadratic drift. A separate rigidity argument identifies the time of departure with the inverse growth rate. |
| Section 7 | A nonlinear integral equation gives the exponential cost of a large family. A generation-dependent change of rates produces enough independent trials. Optimizing over ages gives the maximum, leader location and count of high-degree vertices. |
| Section 8 | In the polynomial regime an upper branching population has a positive-mean limit. Subtract the disjoint families lost at first rejected births. Fresh families started late prove strict positivity. |
| Appendix A | Initial ages, inequalities between grid points, direction of rounding, variance bounds and the decreasing majorant. |

## Full calculation

From the repository root, with Python 3.10 or newer, Bash, xargs and a C++17 compiler supporting unsigned 128-bit integers, run

~~~sh
JOBS=4 bash round5-mixed/run.sh
~~~

The launcher creates a temporary directory under the repository's ignored build directory, compiles [early.cpp](early.cpp), computes all twenty bands from scratch and calls [verify.py](verify.py). Set JOBS=1 for serial execution. Each concurrent band needs about 85 MB. The mathematical checks use only integer operations, including integer square roots. No external numerical package, network access or cached output is needed.

* The C++ calculation encloses the Volterra recursions on 3,657 time knots per band. Kernel steps dominate the full cell. Midpoint and trapezoid bounds are applied in opposite directions using convexity.
* The Python calculation recomputes the critical intervals and the decreasing majorant, checks the barrier on every cell and verifies 817 gain comparisons and 3,159 late-age comparisons. The remaining unbounded interval is handled analytically. The gap in the initial ratio exceeds 0.00409. Both late margins in their respective normalizations exceed 0.026.
* [check.py](check.py) adds regression tests. It checks a digest of the generated tables, uses independent Decimal evaluations for elementary functions, compares the first band to Poisson moments, and re-indexes 260 renewal inequalities by jumps of the profile with exact fractions. Two intentionally reduced terminal bounds must fail. The digest and Decimal probes play no role in the proof.

Rebuild the PDF with a pdfLaTeX installation including the packages listed at the top of [transition.tex](transition.tex).

~~~sh
bash round5-mixed/build.sh
~~~

This writes to the ignored build directory by default. The optional first argument selects an output directory.
