# Round 4 checkpoint: proof-finder campaign (10 December 2026)

**Status: progress checkpoint, not a release.** Nothing here has been verified in Lean.
The two Q8 proofs were written and first refereed by Claude Mythos 5.2. An independent review by a
different model family (Gemini 4 Neon) then rated both CORRECT; see `REVIEW-NEON.md` in each folder.
There has been no human review yet. Treat these as reviewed candidates, not published theorems.

We ran the open rows of [`round3/README.md`](../round3/README.md) through
[NousResearch/proof-finder](https://github.com/NousResearch/proof-finder). Each row was locked
as a Lean 4 `Challenge.lean` statement (Lean 4.35.0, Mathlib v4.35.0). Each run went through
research rounds with an automated referee. Runs were stopped after 3–8 rounds.
The final `lake comparator` gate never ran because the host had no `bwrap` sandbox.

## Summary

| Round 3 question | Prior status (Round 3) | Result in this checkpoint | Review status | Open step |
|---|---|---|---|---|
| **Q8, odd k = 11** | Linear hubs proved for k ≤ 9. At k = 11 only an obstruction for depth-3 local-stock potentials. | **Candidate proof** that `E[maxDeg(T_n)] ≥ c·n` for the 11-step walk tree. The hub potential is the branch chain's own value function, certified by an exact finite computation (1901 branch classes, ≤ 254 vertices). | Same-family referee: approved. **Cross-family review (Gemini 4 Neon): CORRECT.** Every step re-derived, the certificate re-implemented at vertex level, 8/8 planted defects rejected. | Human review. Lean formalization (5 of 15 lemmas done, not exported). |
| **Q8, even k = 2** | Unconditional bounds `[3751/15000, 49/125]`. A 7/20 upper draft had an unfinished replay. | **Candidate proof** that `E[maxDeg(T_N)] ≤ C·N^(7/20+ε)`. Additive hub tilt, depth-1 certificate R50, constant multiplier −21/4. The 5-variable inequality (R*) is proved in exact arithmetic by a 32-box Bernstein certificate. | Same-family referee: *needs_revision* (Lean only). **Cross-family review (Gemini 4 Neon): CORRECT.** Every section re-derived, all 15 polynomials re-expanded independently, 10/10 planted defects rejected. | Human review. Lean formalization. The relative margin is under 1%. |
| **Q1, γ-positivity of the original A_n(q)** | Real-rooted and γ-positive for n ≤ 12 (exact Sturm). | **No counterexample through population 18.** Every coefficient of A_n(q) is strictly positive for n = 3..18 (exact rationals). All roots are real numerically. A reduction of the conjecture to two "switch" inequalities is drafted. | Exact enumeration replayed. | Prove Conjecture G (see `q1-gamma/REDUCTION-DRAFT.md`) or push the enumeration past n = 19. |
| **Q7, p = 5/6** | Open; `0 ≤ β(5/6) < 1/1000`. | **Incomplete** argument for β(5/6) = 0. A rigorous bracket covers ages s ≤ 400. Larger ages reduce to one asymptotic claim, C′(s) ≤ 1.07. | Draft only. | Steps O1–O3 in `q7-five-sixths/DRAFT-bridge-B2.md`. |
| **Q6, m = 3 (B-multi)** | Hub phase open. | **Numerical only.** A site + pair + triple potential gives ρ(1) ≈ 0.997 < 1 (margin 0.25%). It fails at m = 3.1. | Draft only. | Tail lemmas and exact arithmetic. |

## Caveats you must read

* **Quantifiers.** The k = 11 statement is about the *expected* maximum degree. Lemma 3 gets it from a
  positive-probability event: the tree is a star at a fixed size s0, and the hub then keeps a linear share.
  This is weaker than the almost-sure unit hub mass Round 3 proved for k ≤ 9.
  Likewise the k = 2 bound is on `E[maxDeg]`.
* **Statements are ours.** Each `Challenge.lean` is our own formalization of the Round 3 question in
  expectation form. Check the statement before trusting a proof of it.
* **Review depth.** The cross-family review is one reviewer from one other model family. It re-derived the
  analytic steps and re-implemented the certificates. There has been no human or Lean check yet.
* **Known nits (from the Neon review, not affecting the results).** `q8-k11/check_certificate.py` prints the
  denominator of certificate C as `2^60`; the reduced value is over `2^56` (the manuscript is right). The
  `q8-k2` manuscript says `i` is never subdivided, but one box, `(c=3, j=2)`, is subdivided in `i`.
* Section and manuscript numbers inside the files (e.g. "manuscripts 3 and 9", "attempt 76") refer to
  internal drafts of the campaign that are not exported.

## Replay

Python 3.10+. No dependencies except `sympy` for the γ enumeration. Run each check from its own folder:

```bash
(cd q8-k11 && python3 -B check_certificate.py)    # ~2 s; prints Ubar(B0) < 1 for certificates A, B, C
(cd q8-k2  && python3 -B check_bernstein.py)      # ~2 s; last line "ALL True max bits manuscript checker 67"
(cd q1-gamma && python3 -B enumerate_A_n.py)      # ~2 min; A_n(q) for populations 2..18, needs sympy
(cd q8-k11 && python3 -B review_k11.py)           # Neon's independent checks + planted defects
(cd q8-k2  && python3 -B review_k2.py)            # Neon's independent checks + planted defects
```

The committed `*-output.txt` files are the outputs of these commands on the checkpoint tree.

## Files

* `q8-k11/` — `MANUSCRIPT.md` (proof + referee report), `check_certificate.py`, `certificate-output.txt`, `Challenge.lean`, `REVIEW-NEON.md`, `review_k11.py`
* `q8-k2/` — `MANUSCRIPT.md` (proof + referee report), `check_bernstein.py`, `bernstein-output.txt`, `Challenge.lean`, `REVIEW-NEON.md`, `review_k2.py`
* `q1-gamma/` — `enumerate_A_n.py`, `enumerate-output.txt`, `REDUCTION-DRAFT.md`, `Challenge.lean`
* `q7-five-sixths/` — `DRAFT-main.md`, `DRAFT-bridge-B2.md`
* `q6-m3/` — `DRAFT.md`
