# When random walk attachment creates linear hubs

[Research manuscript](parity.pdf) · [LaTeX source](parity.tex) · [Lean proof and audit](lean/README.md) · [Partial redirection](../round5-mixed/README.md)

Start each birth with a fresh simple random walk from a uniformly chosen vertex. Add a leaf at the endpoint. How does the largest degree depend on the walk length? This is the example in [Addario-Berry et al., Section 7, Question 8](https://arxiv.org/html/2403.20185v1#S7). [Problem 9 of the GAPCOMB booklet](https://requile.github.io/open_problems_booklet.pdf#page=12) also asks about leaves.

The following are unrefereed AI-assisted research drafts. The indicated fixed-length results from a single edge have a separate Lean 4 development ([lean/README.md](lean/README.md)). The manuscript treats broader assumptions outside that formalization. No human referee review is claimed, and independent source-host replay of the Lean build, finite checks, and PDF build is run separately and not claimed here.

## Fixed lengths

Write $\Delta_n$ for the largest degree, $L_n$ for the number of leaves, $C_n=n-L_n$, and $d_v(n)$ for degree at a fixed label. The manuscript starts from any finite connected simple graph with at least two vertices.

| Length | Maximum | Leaves |
| --- | --- | --- |
| Odd | $\Delta_n/n$ converges almost surely to a strictly positive limit. The limiting degree shares sum to one. | $C_n=O(n^{1-\delta})$ almost surely for some $\delta>0$. |
| Even, including zero | $\Delta_n=O(n^{1-\eta})$ almost surely for some $\eta>0$. At strictly positive even lengths every fixed degree also has a positive polynomial lower bound. | Almost surely the lower limit of $L_n/n$ is at least $1/2$ and the upper limit at most $\sqrt 3-1$. |

The no-bounded-degrees argument in Section 8 builds on a separate analysis by Gemini 4 Neon. The uniform return argument then gives the positive power for every positive even length. The two polynomial upper bounds also hold in expectation. Typical distances are tight at odd lengths and of order $\log n$ at even lengths. The proof leaves open the precise exponents for fixed positive even lengths. In particular its general upper bound does not recover the numerical exponent $7/20$ in the [separate two-step draft](../round4-proof-finder/q8-k2/MANUSCRIPT.md).

The key count at a hub is the number of vertices in each child branch at even distance from that hub. Under an odd walk, a start that stays in the branch produces a newborn of the same parity. The mass of starts escaping across the cut edge admits two complementary bounds. This gives a bounded concave score valid for every odd length. The fixed-length proof requires no search over finite trees.

## Changes of parity

Let $p_n$ be the conditional probability of an even length at size $n$. Under the uniform conditional length bound in Theorem 1, the following tests apply even if the next law depends on the past.

* Leaf density tends to one exactly when $n^{-1}\sum_{j<n} p_j\to0$.
* Linear hubs survive exactly when $H_n=\sum_{j<n}p_j/j$ stays bounded. If it diverges it gives the order of typical distances.

A concrete example is one odd length $k$ with even lengths used precisely at prime sizes. Another is even probability $1/\log n$ from size three. Keep the even lengths bounded. In both examples the leaf density tends to one, the maximum divided by $n/(\log n)^{\lambda_k}$ converges almost surely to a strictly positive finite limit, and typical distances are of order $\log\log n$. Section 10 proves Gaussian limits for heights and distances and a local limit for heights. The exponent is determined by one branch, and $\lambda_k/k\to e^{\gamma_{\rm E}}/4$ as odd $k\to\infty$.

## Independent finite checks

From the repository root, using Python 3.10 or newer and the standard library, run

~~~sh
python3 -IBu round5-parity/check.py
python3 -IBu round5-parity/cost.py
~~~

[check.py](check.py) uses explicit vertices, rational walks and all unordered rooted tree shapes through size 10. It checks 8,428 killed rows, 16,856 full-tree rows, 3,036 cyclic-seed rows, the score near changes of slope and the initial-star formulas. At the paired graphs in Section 10 it computes the constant and linear terms in the inverse number of common leaves. This checks cancellation of the leaf terms, the new branch rates and the missing weight at the hub in 2,184 cases. Separate unrounded recursions through size eight and negative controls test the calculator. The finite examples are regression checks, with unrestricted sizes treated in the proofs.

[cost.py](cost.py) encloses the rare-step constant. Default examples give $1.622671\le\lambda_1\le1.632267$ and $2.347272\le\lambda_3\le2.739719$. More states can improve the precision. For example, run

~~~sh
python3 -IBu round5-parity/cost.py 1 3 --budget 50000 --max-size 500
~~~

### Why the calculator gives bounds

For $k=2a+1$, retain the absent parent's edge in the degree $j$ of the branch root $y$. Start one unit of mass at every vertex and kill on exit. Inject one unit at $y$ just after each positive even step $2,\ldots,2a$. Injected mass can exit only on odd steps. The sum of even exits therefore gives $S$ of Section 5, and the final masses are the growth rates $\rho_x$. The balance $\sum_x\rho_x=|B|-1+L-S$ in Section 10 gives $L$.

The two expected discounted integrals $U,V$ in Section 5 have respective rewards $S,L$. For either reward $R$, the first-jump equation is

$$
 F(B)=\frac{R(B)+\sum_x \rho_x(B)F(B+x)}{1+\sum_x\rho_x(B)}.
$$

At any boundary tree use $0\le U\le r$ by the parity balance (where $r$ counts branch vertices at even distance from the hub, i.e., odd distance from $y$) and $V\ge1-1/j$ by nondecreasing root degree. The initial step of a killed walk survives with probability $1-1/j$, giving $S\le a(1-1/j)$ and $L\le(a+1)(1-1/j)$. The growth rate at $y$ is at most $j$ by killed reversibility and parity of the injected mass. Hence $\mathbb E j(t)\le je^t$ and Jensen gives $\mathbb E[1/j(t)]\ge e^{-t}/j$. Discount and integrate to obtain the additional upper bounds $a(1-1/(2j))$ for $U$ and $(a+1)(1-1/(2j))$ for $V$.

The state selection threshold affects only precision. Every transition out of the selected set uses these boundary inequalities. Backward substitution rounds out to multiples of $2^{-72}$. The calculator forms $1+V/(1-U)$ only with a certified positive denominator for the corresponding endpoint. It reports an unresolved upper endpoint if the upper bound on $U$ reaches one.

Rebuild the paper with pdfLaTeX using the packages in [parity.tex](parity.tex).

~~~sh
bash round5-parity/build.sh
~~~

The default output directory is under the ignored build directory. Pass a directory as the first argument to change it.
