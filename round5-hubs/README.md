# A fluctuation transition at five steps

[Research draft](hubs.pdf) · [LaTeX source](hubs.tex) · [Companion parity proof](../round5-parity/README.md)

Take a fixed odd number $k$ of simple random walk steps from a uniform vertex and add a leaf at the endpoint. Let $\Delta_n$ be the maximum degree and $Z$ its limiting fraction of the graph. This draft builds on the [linear-hub classification](../round5-parity/parity.pdf) for [Question 8 of Addario-Berry et al.](https://arxiv.org/html/2403.20185v1#S7).

**The approach to the line $n Z$ changes at five steps.**

- At one and three steps the difference $\Delta_n-nZ$, divided by $\sqrt n$, tends stably to a centred Gaussian with conditional variance $Z(1-Z)$. The difference has both signs infinitely often almost surely.
- At every odd length from five onwards, $\Delta_n-nZ$ is eventually positive and, divided by $n^{\gamma_k}$, has a strictly positive finite almost sure limit. Here $1/2<\gamma_k<1$.
- A mixture of three and five steps realizes a critical law on the square-root scale with a positive random shift. Mixtures of two odd lengths realize every neighbourhood exponent in $(0,1)$.

For each fixed number of ranks the occupants eventually stabilize. Even after any finite history, every specified list of distinct labels has positive probability of taking those places. Their ordered limiting shares, restricted to this event, have the same null sets as Lebesgue measure in the open ordered simplex.

For a vertex of positive limiting degree share, the number of nonleaf neighbours grows as $\log n$ at length one and as a positive random multiple of $n^{\gamma_k}$ at longer odd lengths. At length three the exponent is below one half. The equation for it uses a single growing tree with one missing parent edge. The exponent for the total number of nonleaves in the one-step model is a separate quantity.

## Checks

From the repository root, using Python 3.10+ and the standard library, run

~~~sh
python3 -IBu round5-hubs/half.py
python3 -IBu round5-hubs/check.py
~~~

[half.py](half.py) checks the finite bounds on the discounted exit integral at $1/2$. It uses the exact walk routine in [cost.py](../round5-parity/cost.py). At the two closest lengths the one-sided bounds are $U_3(1/2)<0.979$ and $U_5(1/2)>1.004$. The latter computation uses 139,578 selected trees and bounds every omitted continuation. The first five stars already suffice for all odd lengths from 13 on.

[check.py](check.py) compares the cells to 2,408 exact individual-vertex generators, tests the fractional optimization on both sides against all corners of 2,000 boxes and checks 624 cut-walk identities. The parity suite independently checks the exact walk routine.

Rebuild the PDF with pdfLaTeX and the packages in [hubs.tex](hubs.tex).

~~~sh
bash round5-hubs/build.sh
~~~

The default output directory is under the ignored build directory. Pass an output directory as the first argument to change it. This is an unrefereed AI-assisted mathematical draft awaiting human review (not Lean-checked, and building on unrefereed inputs from [parity.pdf](../round5-parity/parity.pdf)). The finite estimates have separate runnable checks; the probability arguments and analytic reductions are paper-only. Independent source-host replay of the checks and PDF build is run separately and not claimed here.
