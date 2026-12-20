# The condensation threshold for independent friend attachments

[Manuscript](multiple.pdf) · [LaTeX source](multiple.tex) · [Additional proofs](threshold/arguments.tex) · [Run the checks](run.sh)

Start with one edge. At each birth take $b$ independent uniform targets. From each target follow a uniform incident edge in the old graph. Join the newcomer to all $b$ endpoints, retaining multiplicities. This is the independent-target version of [Addario-Berry et al., Question 6](https://arxiv.org/html/2403.20185v1#S7). The common-target and simple-graph variants are outside this result.

## Proposed results in the draft

**Three is the last integer with an asymptotically linear expected maximum degree.** Let $A_n$ count the two founders and the vertices that have received edges since birth. A limiting share is the limit of a fixed vertex's probability of receiving a single draw. Full condensation means these shares sum to one.

| Independent draws | Maximum degree | Share limits |
| --- | --- | --- |
| 1 or 2 | Almost surely asymptotically linear with a positive random coefficient | Full condensation almost surely |
| 3 | Asymptotically linear in expectation | Full condensation with positive probability. On its complement every fixed share vanishes and the maximum is polynomially sublinear |
| Every fixed integer at least 4 | Polynomially sublinear almost surely and in expectation | All shares vanish almost surely |

In the full condensation case $A_n$ is polynomially sublinear. In the other case a positive fraction have received later edges. At three draws the proof leaves open whether the latter event has positive probability. Every neighbourhood in $\ell^1$ of a prescribed probability vector on birth labels has positive probability under the three-draw limiting law. This includes vectors concentrated on a single prescribed label.

For three draws this proposes a resolution of the linear expectation challenge in the [earlier draft](../round4-proof-finder/q6-m3/DRAFT.md). A weighted sum over vertices, edges and paths of length two on a selected forest bounds its growth. Capping two counts separately handles unbounded states. Two additional costs control the remaining parent edges and the same-step interactions of the draws.

For four or more draws the proof runs in the other direction. While the fraction active is small, one can select vertices that grow fast enough to make that state unsustainable. A single certificate handles every fixed $b\ge4$ using only an interval of possible incident rates. An estimate on long runs and an argument with many starts give a polynomial bound on the chance of a small active fraction. A separate contraction then controls the maximum degree.

## Verification

This is an unrefereed AI-assisted mathematical draft for independent human review (not Lean-checked). Independent source-host replay of the verification suite and PDF build is run separately and not claimed here. Run from the repository root with Python 3.10+ and a C++17 compiler supporting signed 128-bit integers. The PDF build uses pdfLaTeX. (Note: `threshold/small.py` and `threshold/lower.cpp` print `m` for the draw count denoted $b$ in the manuscript.)

~~~sh
bash round5-multi/run.sh
bash round5-multi/build.sh
~~~

* **Three draws.** The [numerical search](candidate.cpp) emits a temporary 39 MiB table. The [exact checker](verify.cpp) tests 20,161 site rows, 3,460,590 edge rows and 1,082,160 two-edge rows, plus sign, symmetry and monotonicity conditions. It assumes no numerical convergence. The required drift margin is 1/500 per active vertex. [Further checks](check.py) exercise rejection paths and re-evaluate the generator on finite forests and the loss identity on small multigraphs.
* **One and two draws.** A [site table](threshold/small.py) uses 8,384 rows per case and rational arithmetic.
* **Four or more draws.** The [integer construction and verifier](threshold/lower.cpp) check 2,068 site and 1,025,684 edge inequalities. The coefficient used in the lower drift estimate is 201/200, with an additional 1/200 per live vertex. The [direct checks](threshold/probe.py) include boundary events, retirements and corrupted tables. See the [arithmetic appendix](threshold/arithmetic.tex).

The computations certify the stated local inequalities. The reduction to the tables and the probability arguments are mathematical proofs in the manuscript. The second command rebuilds the PDF in the ignored build directory.
