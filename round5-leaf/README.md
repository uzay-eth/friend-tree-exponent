# A cubic logarithm for the largest degree under uniform leaf redirection

[Research draft](leaf.pdf) · [LaTeX source](leaf.tex) · [Independent calculations](check.py)

Start with an edge, choose a leaf uniformly and attach a new vertex to one end of its incident edge by a fair coin. Here the target is always a leaf. In the [partial redirection problem](../round5-mixed/README.md) the target is uniform among all vertices.

[Zhao et al.](https://arxiv.org/html/2512.22542v2) give a recurrence and report a fit with shape about 0.335 and scale about 0.063 for this leaf-targeting limit. [Hartle and Krapivsky, Appendix D](https://arxiv.org/html/2602.01021v1) derive the joint generating function and discuss the difficulty of extracting degree coefficients. The manuscript provides a positive integral for every degree and derives the asymptotics. This is an AI-assisted mathematical draft awaiting human review.

## Results in the draft

* For the limiting fraction with degree at least $d$, put $\lambda=16/(27\pi^2)$ and $s=(d/\lambda)^{1/3}$. The fraction is asymptotic to $e\sqrt{\pi/s}\exp(-s)$ as $d\to\infty$. The shape is $1/3$ on the log scale. The factor $s^{-1/2}$ changes the centering of the extremes.
* The maximum degree is almost surely asymptotic to $\lambda(\log n)^3$. Taking the cube root of $(\Delta_n-2)/\lambda$ and subtracting $\log n-\tfrac12\log\log n+\log(e\sqrt\pi)$ gives a standard Gumbel limit.
* The leader's birth label is $n^{1/3+o_{\mathbb P}(1)}$. Its leaf count is asymptotic in probability to $16(\log n)^2/(9\pi^2)$. The normalized log label and leaf count converge jointly to Gaussian marks with correlation $1/2$, independent of the extreme height.
* Protected vertices have degree at least two and no leaf neighbours. They cannot gain another edge. For their limiting tail and maximum use $\lambda/4$ instead. Their extreme process is asymptotically independent of the overall one.

The proof represents leaves by particles in a Yule process with neutral mutations. Ordinary degree counts accumulated clonal births. The surviving population counts leaf neighbours. A second factorial moment estimate controls dependence between rare types in the same family.

## Checks

Run from the repository root with Python 3.10 or newer, using only its standard library.

~~~sh
python3 -IBu round5-leaf/check.py
bash round5-leaf/build.sh
~~~

The checker compares the recurrence to exact sums over paths and to the published small-degree table. It compares the integral with those rational coefficients, the eigenfunction expansion with a finite continuous-time chain, and the asymptotic formulae with large-parameter evaluations. Only the path and recurrence calculations use exact arithmetic. The floating-point comparisons are diagnostics. Neither they nor the finite checks prove the limit theorems.

The second command uses pdfLaTeX and builds the draft under the ignored build directory. Pass the output directory as its first argument to change the destination. This draft is not Lean-checked, and independent source-host replay of `check.py` and `build.sh` is run separately and not claimed here.
