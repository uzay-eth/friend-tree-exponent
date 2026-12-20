# Lean 4 formalization of the fixed-length parity theorem

[WalkParity.lean](WalkParity.lean) starts with the finite probability model from the [Round 4 eleven-step challenge](../../round4-proof-finder/q8-k11/Challenge.lean). [WalkPath.lean](WalkPath.lean) builds an infinite path law and proves almost sure results under it. The namespace FriendTreeQ8Odd11 preserves the challenge's names. The length is a natural-number variable throughout the main results.

## Scope

Start with a single edge and always use the same length $k$. At each step sample a fresh uniform vertex and run a simple random walk for exactly $k$ steps, then attach a leaf to the endpoint. In the code $n$ counts attachments, so the population is $N=n+2$. The input consists of the successive parents, indexed from zero. The history law uses rational probabilities obtained by summing all walk transitions and multiplying conditional birth probabilities.

| Theorem | Assertion |
| --- | --- |
| law_correct | The explicit measure on infinite parent sequences has the required probability for every finite history. The construction subdivides the half-open unit interval. |
| walk_parity, ae_parity | On almost every path the largest degree divided by $N$ has a limit. It is positive exactly at odd lengths. On the same path the leaf fraction tends to one exactly at odd lengths. |
| ae_odd_unit_mass | At odd lengths normalized excess degrees converge in $\ell^1$ to nonnegative shares summing to one. Each normalized degree tends to its share, and the largest share is positive and attained. |
| ae_odd_core_power, odd_walk_core_bound | At odd lengths the core is $O(N^{1-\delta})$ almost surely and in expectation for some deterministic $\delta>0$. |
| ae_even_max_power, even_walk_power_bound | At $k=2m$ the largest degree is $O(N^{1-3^{-m}/12})$ almost surely and its expectation is at most $11N^{1-3^{-m}/12}$. |
| ae_even_leaf_upper, ae_leaf_lower, even_walk_leaf_bound | Almost sure lower limit at least $1/2$ for every length. At even lengths the upper limit is at most $\sqrt3-1$ and the mean number is at most $(\sqrt3-1)N+1$. |
| linear_hub_iff_odd, leaf_density_iff_odd, odd_walk_linear_hub, odd_walk_11_linear_hub | Corresponding statements for expectations, including the original eleven-step challenge with its exact statement. |

The [manuscript](../parity.pdf) treats broader assumptions. This formalization excludes the variable-length law, arbitrary seeds, the positive polynomial lower bound at even lengths, rare-step constants, distance results and the separate mixed model. The numerical $7/20$ upper bound in the different Round 4 two-step challenge is also outside these statements.

## Replay

The [toolchain](lean-toolchain) pins Lean 4.35.0. The [Lake manifest](lake-manifest.json) pins Mathlib revision 56a005855ea17e0b0958f73ec801ae140b0a1679 and its dependencies. From the repository root, with the pinned toolchain and Lake available, run

~~~sh
cd round5-parity/lean
lake exe cache get
lake build
lake env python3 -IBu audit.py --kernels
~~~

The cache fetch needs network access on first setup. [audit.py](audit.py) uses Python's standard library. It checks the SHA-256 of the old challenge, compares the model prefix and the eleven-step theorem statement byte for byte, and compiles both source files again in a temporary directory. It rejects proof shortcuts and unexpected compiler diagnostics. The fifteen named theorems must report exactly the axioms propext, Classical.choice and Quot.sound.

A plain run also invokes leanchecker on both modules. With the kernels option the audit exports the named theorems and their dependencies, then passes that export to leanchecker, leanchecker-paranoid, lean4lean, nanoda_bin, con-leche and con-ron. This requires those binaries plus leanexport from the pinned Lean distribution. The export is temporary. This is a direct kernel replay. The separate sandboxed proof-finder comparator was unavailable on the development host because bubblewrap could not set up its loopback interface. No comparator verdict is claimed, and independent source-host replay of this Lean build and audit is run separately and not claimed here.

## Ideas in the formal argument

For $k=2m+1$, fix a centre and put $r_i$ equal to the number of vertices in its $i$th branch at even distance from the centre. Write $M_i$ for the final mass on odd-distance vertices of that branch, starting with one unit at every vertex. Three identities or inequalities suffice:

$$
 M_i\ge r_i-m,\qquad 2^m M_i\ge r_i,\qquad \sum_i M_i=1+\sum_i r_i.
$$

With $R=1+2^m$, $D=2R^{m+1}$ and $h=\min(r,m+1)$, take $w(r)=Dh-(R^h-1)$. The finite proof gives

$$
 [w(r_i+1)-w(r_i)]M_i
 \le w(r_i)-\mathbf{1}_{r_i>0}+D(M_i-r_i).
$$

Summing bounds the drift of $X=\sum_i w(r_i)$. A positive part of $d-(m+1)(X+D)-1$ gives a growing score for a hub. A second small score on bounded degrees and a count along core edges give a strict drift bound on the total remaining defect. Nonnegative supermartingales on the path space then control the core and the tails of the limiting shares.

At even lengths use $B=d+\frac12 3^{-m}(d-l)+3$ with $l$ the number of leaf neighbours. The drift of $\sum_v B_v^2+30N$ gives the explicit exponent. For leaves the even walk factors into two halves. Reversibility and a sum of squares give the lower bound on the probability of hitting a leaf.
