# The degree exponent for two-step random walk attachment

[Research draft](two.pdf) · [LaTeX source](two.tex) · [Parity and other lengths](../round5-parity/README.md)

From a uniform vertex, take two successive uniform neighbour choices, allowing an immediate return. Attach one new leaf at the endpoint. This is the length-two case of [Addario-Berry et al., Question 8](https://arxiv.org/html/2403.20185v1#S7).

The draft gives a unique exponent $H$ in $(0.245,0.380)$. The degree of each fixed vertex and the maximum, divided by $n^H$, converge almost surely and in every positive moment to finite, strictly positive limits. The entire vector converges in $\ell^p$ if and only if $p>1/H$, for $1\le p<\infty$. Every finite number of top positions ultimately stabilizes. After any finite history, every prescribed ordered list of distinct labels still has a positive chance of winning those places. The empirical distribution of active branches at a fixed vertex also converges in total variation.

The equation uses one rooted tree with a cemetery edge and external arrivals at rate $A$. Start with one leaf at its root. At an independent exponential age of rate $H$, let $j$ be the reciprocal root degree, counting the cemetery edge. Let $k$ be the sum of the children's reciprocal degrees times $j$. The solution satisfies

$$
  \mathbb E j=A+H-H/A,\qquad \mathbb E k=H(1+H/A).
$$

Section 3 proves existence and bounds on the input. Section 4 proves uniqueness through a contraction for the histories of the branches. Sections 5 and 6 give the error estimates for the adaptive random graph. Section 7 separates the old vertices by a change of rates on infinite histories. It proves that the joint law of any finite collection of limiting amplitudes is equivalent to Lebesgue measure on the positive orthant. The exponent enclosure uses no fitted constants.

## Replay

Use Python 3.10+ and a C++17 compiler supporting signed 128-bit integers and undefined-behaviour sanitization. From the repository root run

~~~sh
bash round5-two/run.sh
~~~

- [branch.cpp](branch.cpp) applies the two cell recursions, with integer rates after clearing denominators. It bounds seven expectations at inspection and three Laplace integrals for arbitrary time-varying inputs. No data download is required.
- [energy.cpp](energy.cpp) checks the normalized dissipation inequality on four closed boxes, including the equilibrium face. The square-root estimate is verified by integer squaring.
- [audit.py](audit.py) independently enumerates the endpoint masses on all 3,046 rooted shapes of sizes 2 through 11, and checks the effect of reconnecting the branch in 9,138 cases. It compares the affinity inequalities and two forms of the drift on explicit measures, including perturbations near equality.

Rebuild with pdfLaTeX using the packages listed in [two.tex](two.tex).

~~~sh
bash round5-two/build.sh
~~~

Both scripts accept an output directory as the first argument. Their default is under the ignored build directory.

This is an unrefereed AI-assisted research draft awaiting human review (not Lean-checked). The programs check the finite estimates; the reductions and the probability arguments are paper-only, and a closed form or tighter enclosure for $H \in (0.245, 0.380)$ remains open. The Lean formalization in the companion directory covers only the fixed-length linear-hub classification from a single edge. The two-step exponent is separate from the one-step core exponent. Independent source-host replay of `run.sh` and `build.sh` is run separately and not claimed here.
