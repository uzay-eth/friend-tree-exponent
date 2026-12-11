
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

namespace FriendTreeGamma

open FriendTree

/-- Bipartition sign `σ_v ∈ {+1, -1}` of vertex `v` in `t : ParentVec n`,
with `σ_0 = 1`, `σ_1 = -1`, and `σ_{k+2} = -σ_{t k}`. -/
def bipartSignAux {n : ℕ} (t : ParentVec n) (m : ℕ) (hk : m < n + 2) : ℤ :=
  match m, hk with
  | 0, _ => 1
  | 1, _ => -1
  | k + 2, hk =>
      - bipartSignAux t (t ⟨k, by omega⟩).val (Nat.lt_trans (t ⟨k, by omega⟩).isLt hk)
termination_by m
decreasing_by
  exact (t ⟨k, by omega⟩).isLt

def bipartSign {n : ℕ} (t : ParentVec n) (v : Fin (n + 2)) : ℤ :=
  bipartSignAux t v.val v.isLt

/-- Bipartite product martingale polynomial
`P_z(T) = ∏_v ∏_{j=1}^{d_v - 1} (j + σ_v z) / j`. -/
noncomputable def Pz {n : ℕ} (t : ParentVec n) : Polynomial ℚ :=
  ∏ v : Fin (n + 2),
    ∏ j ∈ Finset.Ico 1 (deg t v),
      (1 +
        Polynomial.C ((bipartSign t v : ℚ) / (j : ℚ)) * Polynomial.X)

/-- Expected weighted core polynomial `a_{n+2}(z) = E[P_z(T_{n+2}) C(T_{n+2})]`. -/
noncomputable def anZ (n : ℕ) : Polynomial ℚ :=
  ∑ t : ParentVec n, Polynomial.C (prob t * (coreCount t : ℚ)) * Pz t

/-- Long's γ-positivity conjecture for the original random friend tree:
for every `n ≥ 1` (tree size `n + 2 ≥ 3`), writing `a_{n+2}(z) = A_{n+2}(1 - z^2)`,
every coefficient of `A_{n+2}(q)` is nonnegative. -/
theorem original_friend_tree_gamma_positive :
    ∀ n : ℕ, 1 ≤ n →
      ∃ A : Polynomial ℚ,
        (∀ j : ℕ, 0 ≤ A.coeff j) ∧
        anZ n = A.comp (1 - Polynomial.X ^ 2) := by
  sorry

end FriendTreeGamma
