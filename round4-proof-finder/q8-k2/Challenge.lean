
import Mathlib

open scoped BigOperators

namespace FriendTree

/-- An attachment history from the single edge `{0, 1}` to a tree of size `n + 2`:
vertex `k + 2` attaches to parent `p k : Fin (k + 2)`. -/
abbrev ParentVec (n : ℕ) := (k : Fin n) → Fin (k.val + 2)

/-- Restrict a history of length `n + 1` to its length-`n` prefix. -/
def initVec {n : ℕ} (t : ParentVec (n + 1)) : ParentVec n :=
  fun k => t ⟨k.val, Nat.lt_trans k.isLt (Nat.lt_succ_self n)⟩

/-- Parent chosen at the last step `n`. -/
def lastParent {n : ℕ} (t : ParentVec (n + 1)) : Fin (n + 2) :=
  t ⟨n, Nat.lt_succ_self n⟩

/-- Adjacency predicate on vertices `Fin (n + 2)` of the tree determined by `t`. -/
def adj {n : ℕ} (t : ParentVec n) (u v : Fin (n + 2)) : Bool :=
  (u.val == 0 && v.val == 1) ||
  (u.val == 1 && v.val == 0) ||
  decide (∃ k : Fin n,
    (u.val = k.val + 2 ∧ v.val = (t k).val) ∨
    (v.val = k.val + 2 ∧ u.val = (t k).val))

/-- Degree of vertex `v` in the tree `t`. -/
def deg {n : ℕ} (t : ParentVec n) (v : Fin (n + 2)) : ℕ :=
  ((Finset.univ : Finset (Fin (n + 2))).filter (fun u => adj t v u)).card

/-- Number of non-leaf (core) vertices (`deg ≥ 2`) in `t`. -/
def coreCount {n : ℕ} (t : ParentVec n) : ℕ :=
  ((Finset.univ : Finset (Fin (n + 2))).filter (fun v => 2 ≤ deg t v)).card

/-- Maximum degree of `t`. -/
def maxDeg {n : ℕ} (t : ParentVec n) : ℕ :=
  (Finset.univ : Finset (Fin (n + 2))).sup (deg t)

/-- Original random friend tree one-step attachment weight at vertex `u`:
pick a uniform vertex `v`, then a uniform neighbor of `v`. -/
noncomputable def stepWeight {n : ℕ} (t : ParentVec n) (u : Fin (n + 2)) : ℚ :=
  (1 / ((n + 2 : ℕ) : ℚ)) *
    ∑ v : Fin (n + 2), if adj t u v then (1 : ℚ) / (deg t v : ℚ) else 0

/-- Exact rational probability of an attachment history `t : ParentVec n`
in the original random friend tree started from the single edge `T₂`. -/
noncomputable def prob : ∀ {n : ℕ}, ParentVec n → ℚ
  | 0, _ => 1
  | _ + 1, t => prob (initVec t) * stepWeight (initVec t) (lastParent t)

/-- Exact expectation of `f` under the law of `T_{n+2}`. -/
noncomputable def expect (n : ℕ) (f : ParentVec n → ℚ) : ℚ :=
  ∑ t : ParentVec n, prob t * f t

end FriendTree

namespace FriendTreeQ8Even2

open FriendTree

/-- `k`-step simple random walk transition probability `P_t^k(v, u)` on tree `t`. -/
noncomputable def walkProb {n : ℕ} (t : ParentVec n) : ℕ → Fin (n + 2) → Fin (n + 2) → ℚ
  | 0, v, u => if v = u then 1 else 0
  | k + 1, v, u =>
      ∑ w : Fin (n + 2),
        if adj t w u then walkProb t k v w / (deg t w : ℚ) else 0

/-- `k`-step random-walk attachment weight at vertex `u` from a uniform start. -/
noncomputable def walkWeight (k : ℕ) {n : ℕ} (t : ParentVec n) (u : Fin (n + 2)) : ℚ :=
  (1 / ((n + 2 : ℕ) : ℚ)) * ∑ v : Fin (n + 2), walkProb t k v u

/-- Exact rational history probability for the `k`-step walk friend tree from edge `T₂`. -/
noncomputable def walkTreeProb (k : ℕ) : ∀ {n : ℕ}, ParentVec n → ℚ
  | 0, _ => 1
  | _ + 1, t => walkTreeProb k (initVec t) * walkWeight k (initVec t) (lastParent t)

/-- Expected maximum degree at tree size `n + 2` for walk length `k`. -/
noncomputable def expectMaxDeg (k n : ℕ) : ℚ :=
  ∑ t : ParentVec n, walkTreeProb k t * (maxDeg t : ℚ)

/-- Q8 open problem for even walk length `k = 2`:
certify the `7/20` upper bound on the expected maximum degree growth exponent
of the 2-step random-walk attachment tree (or disprove `7/20`). -/
theorem even_walk_2_upper_seven_twentieths :
    ∀ ε : ℝ, 0 < ε → ∃ C : ℝ, 0 < C ∧
      ∀ n : ℕ, (expectMaxDeg 2 n : ℝ) ≤ C * ((n + 2 : ℝ) ^ ((7 : ℝ) / 20 + ε)) := by
  sorry

end FriendTreeQ8Even2
