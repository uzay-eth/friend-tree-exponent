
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

namespace FriendTreeQ8Odd11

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

/-!
# A linear expected maximum exactly at odd walk lengths

The definitions above and the statement of `odd_walk_11_linear_hub`
come from Round 4. The proof below uses no finite certificate.
For length 2m+1 it measures the number of even nonroot vertices per branch,
puts a capped score on each count, then uses the drift of a positive part.
A quadratic moment argument
with a leaf correction deals with all even lengths. The final sections
give the corresponding dichotomy for the expected leaf fraction.
-/

open Finset
noncomputable section
variable {n : ℕ}

/-! ## Histories, edges, and the branches at any center -/

abbrev V (n : ℕ) := Fin (n + 2)

def extend (t : ParentVec n) (x : V n) : ParentVec (n+1) := fun k =>
  if h : k.val < n then t ⟨k.val, h⟩
  else ⟨x.val, by have := x.isLt; omega⟩

@[simp] lemma init_extend (t : ParentVec n) (x : V n) :
    initVec (extend t x) = t := by
  funext k
  simp [initVec, extend, k.isLt]

@[simp] lemma last_extend (t : ParentVec n) (x : V n) :
    lastParent (extend t x) = x := by
  ext
  simp [lastParent, extend]

def splitHist (n : ℕ) : ParentVec (n+1) ≃ ParentVec n × V n where
  toFun t := (initVec t, lastParent t)
  invFun p := extend p.1 p.2
  left_inv t := by
    funext k
    unfold extend
    dsimp
    split
    · rfl
    · have hk : k = ⟨n, Nat.lt_succ_self n⟩ := Fin.ext (by dsimp; omega)
      subst k
      rfl
  right_inv p := by simp

lemma sum_hist (f : ParentVec (n+1) → ℚ) :
    ∑ t, f t = ∑ t : ParentVec n, ∑ x : V n, f (extend t x) := by
  rw [← Fintype.sum_prod_type' (fun t x => f (extend t x))]
  exact (Equiv.sum_comp (splitHist n).symm f).symm

def parent (t : ParentVec n) (j : ℕ) : ℕ :=
  if h : 2 ≤ j ∧ j < n+2 then (t ⟨j-2, by omega⟩).val else 0

lemma parent_lt (t : ParentVec n) {j : ℕ} (hj : j ≠ 0) : parent t j < j := by
  unfold parent
  split
  · rename_i h
    have := (t ⟨j-2, by omega⟩).isLt
    dsimp at this
    omega
  · omega

@[simp] lemma parent_idx (t : ParentVec n) (k : Fin n) :
    parent t (k.val+2) = (t k).val := by
  have hk := k.isLt
  simp [parent, hk]
  congr 2

lemma adj_iff (t : ParentVec n) (u v : V n) :
    adj t u v = true ↔
    (u.val ≠ 0 ∧ parent t u.val = v.val) ∨
    (v.val ≠ 0 ∧ parent t v.val = u.val) := by
  simp only [adj, Bool.or_eq_true, Bool.and_eq_true, beq_iff_eq, decide_eq_true_eq]
  constructor
  · rintro ((⟨h1,h2⟩|⟨h1,h2⟩)|⟨k,⟨h1,h2⟩|⟨h1,h2⟩⟩)
    · right; simp [h1, h2, parent]
    · left; simp [h1, h2, parent]
    · left; simp [h1, h2]
    · right; simp [h1, h2]
  · rintro (⟨h1,h2⟩|⟨h1,h2⟩)
    · by_cases h : u.val = 1
      · left; right; exact ⟨h, by simpa [parent, h] using h2.symm⟩
      · right
        refine ⟨⟨u.val-2, by omega⟩, Or.inl ⟨by dsimp; omega, ?_⟩⟩
        rw [← h2, parent, dite_eq_left (by omega)]
    · by_cases h : v.val = 1
      · left; left; exact ⟨by simpa [parent, h] using h2.symm, h⟩
      · right
        refine ⟨⟨v.val-2, by omega⟩, Or.inr ⟨by dsimp; omega, ?_⟩⟩
        rw [← h2, parent, dite_eq_left (by omega)]

lemma adj_comm (t : ParentVec n) (u v : V n) : adj t u v = adj t v u := by
  apply Bool.eq_iff_iff.mpr
  rw [adj_iff, adj_iff, or_comm]

lemma deg_pos (t : ParentVec n) (u : V n) : 0 < deg t u := by
  apply Finset.card_pos.mpr
  by_cases hu : u.val = 0
  · exact ⟨⟨1, by omega⟩, mem_filter.mpr ⟨mem_univ _, by simp [adj, hu]⟩⟩
  · refine ⟨⟨parent t u.val, lt_trans (parent_lt t hu) u.isLt⟩,
      mem_filter.mpr ⟨mem_univ _, (adj_iff ..).mpr (Or.inl ⟨hu, rfl⟩)⟩⟩

lemma degQ_pos (t : ParentVec n) (u : V n) : (0 : ℚ) < deg t u := by
  exact_mod_cast deg_pos t u

lemma one_le_deg (t : ParentVec n) (u : V n) : (1 : ℚ) ≤ deg t u := by
  exact_mod_cast (show 1 ≤ deg t u from deg_pos ..)

/-- A bipartite coloring by parity of distance to the initial vertex. -/
def color (p : ℕ → ℕ) (j : ℕ) : Bool :=
  if _h : p j < j then !color p (p j) else false
termination_by j

/-- Branch at a chosen center o. The side containing the parent of o
gets its parent's label. The value at o itself is immaterial. -/
def route (p : ℕ → ℕ) (o j : ℕ) : ℕ :=
  if _h : o < j ∧ p j < j then
    if p j = o then j else route p o (p j)
  else p o
termination_by j

lemma route_bound (t : ParentVec n) (o : V n) {j : ℕ} (hj : j < n+2) :
    route (parent t) o.val j < n+2 := by
  induction j using Nat.strong_induction_on with
  | h j ih =>
    rw [route]
    split
    · rename_i h
      split
      · exact hj
      · exact ih _ h.2 (lt_trans h.2 hj)
    · by_cases h : o.val = 0
      · simp [parent, h]
      · exact lt_trans (parent_lt t h) o.isLt

def oddV (t : ParentVec n) (o u : V n) :=
  decide (color (parent t) u.val ≠ color (parent t) o.val)

def branch (t : ParentVec n) (o u : V n) : V n :=
  ⟨route (parent t) o.val u.val, route_bound t o u.isLt⟩

@[simp] lemma odd_self (t : ParentVec n) (o : V n) : oddV t o o = false := by
  simp [oddV]

lemma color_edge (t : ParentVec n) {u v : V n} (h : adj t u v) :
    color (parent t) u.val = !color (parent t) v.val := by
  rcases (adj_iff ..).mp h with ⟨h1,h2⟩|⟨h1,h2⟩
  · rw [color.eq_def _ u.val, dite_eq_left (parent_lt t h1), h2]
  · rw [color.eq_def _ v.val, dite_eq_left (parent_lt t h1), h2, Bool.not_not]

lemma adj_odd (t : ParentVec n) (o : V n) {u v : V n} (h : adj t u v) :
    oddV t o u = !oddV t o v := by
  unfold oddV
  rw [color_edge t h]
  cases color (parent t) o.val <;> cases color (parent t) v.val <;> decide

lemma route_parent (t : ParentVec n) {o u v : V n} (_hu : u ≠ o)
    (hu0 : u.val ≠ 0) (hp : parent t u.val = v.val) :
    branch t o u = (if v = o then u else branch t o v) := by
  have hl := parent_lt t hu0
  by_cases ho : o.val < u.val
  · apply Fin.ext
    simp only [branch]
    rw [route.eq_def _ _ u.val, dite_eq_left ⟨ho,hl⟩, hp]
    by_cases h : v = o
    · simp [h]
    · simp [h, show v.val ≠ o.val from fun hv => h (Fin.ext hv)]
  · have hv : v.val < o.val := by omega
    rw [ite_eq_right (show v ≠ o from fun h => hv.ne (congrArg Fin.val h))]
    apply Fin.ext
    simp only [branch]
    rw [route.eq_def _ _ u.val, dite_eq_right (by omega), route.eq_def _ _ v.val,
      dite_eq_right (by omega)]

lemma adj_branch (t : ParentVec n) {o u v : V n} (h : adj t u v)
    (hu : u ≠ o) (hv : v ≠ o) : branch t o u = branch t o v := by
  rcases (adj_iff ..).mp h with ⟨h1,h2⟩|⟨h1,h2⟩
  · simpa [hv] using route_parent t hu h1 h2
  · simpa [hu] using (route_parent t hv h1 h2).symm

lemma root_edge (t : ParentVec n) {o u : V n} (h : adj t u o) :
    oddV t o u = true ∧ branch t o u = u := by
  have he : oddV t o u = true := by rw [adj_odd t o h, odd_self]; rfl
  have hu : u ≠ o := by rintro rfl; simp at he
  refine ⟨he, ?_⟩
  rcases (adj_iff ..).mp h with ⟨h1,h2⟩|⟨h1,h2⟩
  · simpa using route_parent t hu h1 h2
  · have hl := parent_lt t h1
    apply Fin.ext
    simp only [branch]
    rw [route, dite_eq_right (by omega), h2]

/-- Number of even vertices other than the center in branch i.
Non-neighbors of the root serve as unused indices. -/
def stock (t : ParentVec n) (o i : V n) : ℕ :=
  ∑ u : V n, if u ≠ o ∧ oddV t o u = false ∧ branch t o u = i then 1 else 0

lemma parent_old (t : ParentVec n) (x : V n) {j : ℕ} (hj : j < n+2) :
    parent (extend t x) j = parent t j := by
  by_cases h : 2 ≤ j
  · have h' : j < n+1+2 := by omega
    have h'' : j - 2 < n := by omega
    simp [parent, h, h', hj, extend, h'']
  · simp [parent, h]

lemma parent_new (t : ParentVec n) (x : V n) :
    parent (extend t x) (n+2) = x.val := by
  have h := parent_idx (extend t x) (Fin.last n)
  simpa only [Fin.val_last, show extend t x (Fin.last n) = x from last_extend t x] using h

lemma color_old (t : ParentVec n) (x : V n) {j : ℕ} (hj : j < n+2) :
    color (parent (extend t x)) j = color (parent t) j := by
  induction j using Nat.strong_induction_on with
  | h j ih =>
    rw [color, color.eq_def (parent t) j, parent_old t x hj]
    split
    · rename_i h
      rw [ih _ h (lt_trans h hj)]
    · rfl

lemma route_old (t : ParentVec n) (x o : V n) {j : ℕ} (hj : j < n+2) :
    route (parent (extend t x)) o.val j = route (parent t) o.val j := by
  induction j using Nat.strong_induction_on with
  | h j ih =>
    rw [route, route.eq_def (parent t) o.val j, parent_old t x hj, parent_old t x o.isLt]
    split
    · rename_i h
      rw [ih _ h.2 (lt_trans h.2 hj)]
    · rfl

@[simp] lemma odd_old (t : ParentVec n) (x o u : V n) :
    oddV (extend t x) o.castSucc u.castSucc = oddV t o u := by
  unfold oddV
  simp only [Fin.val_castSucc, color_old t x u.isLt, color_old t x o.isLt]

@[simp] lemma branch_old (t : ParentVec n) (x o u : V n) :
    branch (extend t x) o.castSucc u.castSucc = (branch t o u).castSucc := by
  apply Fin.ext
  simp only [branch, Fin.val_castSucc, route_old t x o u.isLt]

@[simp] lemma adj_old (t : ParentVec n) (x u v : V n) :
    adj (extend t x) u.castSucc v.castSucc = adj t u v := by
  apply Bool.eq_iff_iff.mpr
  simp only [adj_iff, Fin.val_castSucc, parent_old t x u.isLt, parent_old t x v.isLt]

lemma adj_new (t : ParentVec n) (x u : V n) :
    adj (extend t x) u.castSucc (Fin.last (n+2)) = true ↔ x = u := by
  simp only [adj_iff, Fin.val_castSucc, Fin.val_last, parent_old t x u.isLt, parent_new]
  have h : ¬(u.val ≠ 0 ∧ parent t u.val = n+2) := by
    rintro ⟨hu, he⟩
    have := parent_lt t hu
    omega
  rw [or_iff_right h, and_iff_right (by omega)]
  exact Fin.ext_iff.symm

lemma deg_sum (t : ParentVec n) (u : V n) :
    deg t u = ∑ v : V n, if adj t u v then 1 else 0 := by
  simp [deg]

lemma deg_extend (t : ParentVec n) (x u : V n) :
    deg (extend t x) u.castSucc = deg t u + (if x = u then 1 else 0) := by
  rw [deg_sum, Fin.sum_univ_castSucc, deg_sum]
  simp [adj_new]

lemma new_mark (t : ParentVec n) (x o : V n) :
    oddV (extend t x) o.castSucc (Fin.last (n+2)) = !oddV t o x ∧
    branch (extend t x) o.castSucc (Fin.last (n+2)) =
      if x = o then Fin.last (n+2) else (branch t o x).castSucc := by
  have h := (adj_new t x x).mpr rfl
  rw [adj_comm] at h
  constructor
  · rw [adj_odd _ _ h, odd_old]
  · have h₁ := route_parent (extend t x) (o := o.castSucc) (u := Fin.last (n+2))
      (v := x.castSucc) (Fin.castSucc_ne_last o |>.symm) (by simp) (parent_new t x)
    simpa using h₁

lemma stock_extend (t : ParentVec n) (o x i : V n) :
    stock (extend t x) o.castSucc i.castSucc = stock t o i +
      (if oddV t o x = true ∧ branch t o x = i then 1 else 0) := by
  rw [stock, Fin.sum_univ_castSucc, stock]
  rw [(new_mark t x o).1, (new_mark t x o).2]
  by_cases hx : x = o
  · simp [hx]
  · simp [hx, (Fin.castSucc_ne_last o).symm]

lemma stock_last (t : ParentVec n) (o x : V n) :
    stock (extend t x) o.castSucc (Fin.last (n+2)) = 0 := by
  rw [stock, Fin.sum_univ_castSucc, (new_mark t x o).1, (new_mark t x o).2]
  by_cases hx : x = o <;> simp [hx]

lemma stock_pos_of_neighbor (t : ParentVec n) {o u i : V n} (hi : adj t i o)
    (hu : u ≠ o) (he : adj t i u) : 0 < stock t o i := by
  have h1 := root_edge t hi
  have h2 := adj_odd t o he
  have hi0 : i ≠ o := by
    intro h
    simp [h] at h1
  have hb : branch t o u = i := (adj_branch t he hi0 hu).symm.trans h1.2
  have ho : oddV t o u = false := by simpa [h1.1] using h2.symm
  unfold stock
  apply lt_of_lt_of_le _ (Finset.single_le_sum (f := fun v =>
    if v ≠ o ∧ oddV t o v = false ∧ branch t o v = i then 1 else 0)
    (fun _ _ => Nat.zero_le _) (mem_univ u))
  simp [hu, ho, hb]

/-! ## Unnormalized mass after a walk from a uniform start -/

def z (t : ParentVec n) (k : ℕ) (u : V n) : ℚ := ∑ v : V n, walkProb t k v u
def out (t : ParentVec n) (k : ℕ) (u : V n) : ℚ := z t k u / deg t u

@[simp] lemma z_zero (t : ParentVec n) (u : V n) : z t 0 u = 1 := by
  simp [z, walkProb]

lemma z_succ (t : ParentVec n) (k : ℕ) (u : V n) :
    z t (k+1) u = ∑ v : V n, if adj t v u then out t k v else 0 := by
  simp only [z, walkProb, out]
  rw [sum_comm]
  refine sum_congr rfl fun v _ => ?_
  by_cases h : adj t v u <;> simp [h, div_eq_mul_inv, sum_mul]

lemma z_nonneg (t : ParentVec n) (k : ℕ) (u : V n) : 0 ≤ z t k u := by
  induction k generalizing u with
  | zero => simp
  | succ k ih =>
    rw [z_succ]
    exact sum_nonneg fun v _ =>
      by split; exact div_nonneg (ih v) (degQ_pos t v).le; exact le_rfl

lemma out_nonneg (t : ParentVec n) (k : ℕ) (u : V n) : 0 ≤ out t k u :=
  div_nonneg (z_nonneg t k u) (degQ_pos t u).le

lemma out_mul (t : ParentVec n) (k : ℕ) (u : V n) :
    out t k u * (deg t u : ℚ) = z t k u := div_mul_cancel₀ _ (degQ_pos ..).ne'

lemma sum_edges (t : ParentVec n) (u : V n) (c : ℚ) :
    (∑ v : V n, if adj t u v then c else 0) = (deg t u : ℚ) * c := by
  rw [← sum_filter, sum_const, nsmul_eq_mul]; rfl

lemma z_le_deg (t : ParentVec n) (k : ℕ) (u : V n) : z t k u ≤ deg t u := by
  induction k generalizing u with
  | zero => rw [z_zero]; exact one_le_deg ..
  | succ k ih =>
    rw [z_succ]
    calc
      _ ≤ ∑ v : V n, if adj t u v then (1 : ℚ) else 0 := by
        refine sum_le_sum fun v _ => ?_
        rw [adj_comm t u v]
        split
        · exact (div_le_one (degQ_pos t v)).mpr (ih v)
        · exact le_rfl
      _ = _ := by rw [sum_edges, mul_one]

lemma out_le (t : ParentVec n) (k : ℕ) (u : V n) : out t k u ≤ 1 :=
  (div_le_one (degQ_pos t u)).mpr (z_le_deg t k u)

lemma z_from (t : ParentVec n) (k : ℕ) {u v : V n} (h : adj t u v) :
    out t k u ≤ z t (k+1) v := by
  rw [z_succ]
  have hh := single_le_sum (f := fun w => if adj t w v then out t k w else 0)
    (fun w _ => by split; exact out_nonneg t k w; exact le_rfl) (mem_univ u)
  simpa [h] using hh

lemma test_flow (t : ParentVec n) (k : ℕ) (f : V n → ℚ) :
    ∑ v, z t (k+1) v * f v =
      ∑ u, out t k u * ∑ v, if adj t u v then f v else 0 := by
  simp only [z_succ, sum_mul, mul_sum, ite_mul, mul_ite, zero_mul, mul_zero]
  rw [sum_comm]

lemma z_total (t : ParentVec n) (k : ℕ) :
    ∑ u, z t k u = (n : ℚ) + 2 := by
  induction k with
  | zero => simp [V]
  | succ k ih =>
    have h := test_flow t k (fun _ => 1)
    simp only [mul_one, sum_edges, out_mul] at h
    exact h.trans ih

lemma weight_nonneg (t : ParentVec n) (k : ℕ) (u : V n) : 0 ≤ walkWeight k t u :=
  mul_nonneg (by positivity) (z_nonneg t k u)

lemma z_weight (t : ParentVec n) (k : ℕ) (u : V n) :
    ((n : ℚ) + 2) * walkWeight k t u = z t k u := by
  unfold walkWeight z
  push_cast
  rw [← mul_assoc, mul_one_div_cancel (by positivity), one_mul]

lemma weight_sum (t : ParentVec n) (k : ℕ) : ∑ u, walkWeight k t u = 1 := by
  apply mul_left_cancel₀ (show (n : ℚ)+2 ≠ 0 by positivity)
  rw [mul_sum, mul_one]
  simp only [z_weight, z_total]

lemma zero_stock_edges (t : ParentVec n) {o i : V n} (h : adj t i o) (hs : stock t o i = 0)
    (u : V n) : adj t i u = true ↔ u = o := by
  refine ⟨fun he => ?_, by rintro rfl; exact h⟩
  by_contra hu
  exact (ne_of_gt (stock_pos_of_neighbor t h hu he)) hs

lemma leaf_degree (t : ParentVec n) {o i : V n} (h : adj t i o) (hs : stock t o i = 0) :
    deg t i = 1 := by
  simp [deg_sum, zero_stock_edges t h hs]

lemma leaf_mass (t : ParentVec n) (k : ℕ) {o i : V n} (h : adj t i o) (hd : deg t i = 1) :
    z t (k+1) i = out t k o := by
  have h1 : ((univ : Finset (V n)).filter (fun u => adj t i u)).card = 1 := hd
  have h2 : ((univ : Finset (V n)).filter (fun u => adj t i u)) = {o} :=
    Finset.eq_singleton_iff_unique_mem.mpr ⟨mem_filter.mpr ⟨mem_univ _, h⟩, by
      intro b hb
      obtain ⟨y, hy⟩ := Finset.card_eq_one.mp h1
      have hh : (o : V n) ∈ univ.filter (fun u => adj t i u) := mem_filter.mpr ⟨mem_univ _, h⟩
      rw [hy, mem_singleton] at hh hb
      exact hb.trans hh.symm⟩
  rw [z_succ]
  simp_rw [fun v => adj_comm t v i]
  rw [← sum_filter, h2, sum_singleton]

def charge (r : ℕ) : ℚ := if r = 0 then 0 else 1
def occupied (t : ParentVec n) (o : V n) : ℚ := ∑ i, charge (stock t o i)

lemma root_first (t : ParentVec n) (o : V n) : (deg t o : ℚ) - occupied t o ≤ z t 1 o := by
  rw [z_succ, ← mul_one (deg t o : ℚ), ← sum_edges, occupied, ← sum_sub_distrib]
  refine sum_le_sum fun i _ => ?_
  rw [adj_comm t o i]
  by_cases h : adj t i o
  · by_cases hs : stock t o i = 0
    · simp [h, hs, charge, out, leaf_degree t h hs]
    · simpa [h, charge, hs] using out_nonneg t 0 i
  · simp [h, charge]; split <;> norm_num

lemma root_pair (t : ParentVec n) (o : V n) (k : ℕ) :
    z t k o - occupied t o ≤ z t (k+2) o := by
  rw [z_succ, ← out_mul t k o, mul_comm, ← sum_edges, occupied, ← sum_sub_distrib]
  refine sum_le_sum fun i _ => ?_
  rw [adj_comm t o i]
  by_cases h : adj t i o
  · by_cases hs : stock t o i = 0
    · have hd := leaf_degree t h hs
      simp only [h, ite_true, hs, charge, sub_zero]
      unfold out
      rw [leaf_mass t k h hd, hd, Nat.cast_one, div_one]; exact le_rfl
    · simp only [h, ite_true, charge, hs, ite_false]
      exact le_trans (sub_nonpos.mpr (out_le ..)) (out_nonneg ..)
  · simp [h, charge]; split <;> norm_num

lemma root_odd (t : ParentVec n) (o : V n) (m : ℕ) :
    (deg t o : ℚ) - (m+1 : ℚ) * occupied t o ≤ z t (2*m+1) o := by
  induction m with
  | zero => simpa using root_first t o
  | succ m ih =>
    rw [show 2 * (m+1) + 1 = 2*m+1+2 by omega]
    push_cast
    linarith [root_pair t o (2*m+1)]

/-! ## Branch balances

E counts mass on the even vertices of a branch, excluding the center. O counts
mass on the odd vertices. The only boundary edge is incident to the center.
-/

def evenTag (t : ParentVec n) (o : V n) (i v : V n) : ℚ :=
  if v ≠ o ∧ oddV t o v = false ∧ branch t o v = i then 1 else 0
def oddTag (t : ParentVec n) (o : V n) (i v : V n) : ℚ :=
  if oddV t o v = true ∧ branch t o v = i then 1 else 0

def E (t : ParentVec n) (o : V n) (k : ℕ) (i : V n) : ℚ := ∑ v, z t k v * evenTag t o i v
def O (t : ParentVec n) (o : V n) (k : ℕ) (i : V n) : ℚ := ∑ v, z t k v * oddTag t o i v

lemma E_zero (t : ParentVec n) (o : V n) (i : V n) : E t o 0 i = stock t o i := by
  simp [E, evenTag, stock]

lemma O_nonneg (t : ParentVec n) (o : V n) (k : ℕ) (i : V n) : 0 ≤ O t o k i := by
  exact sum_nonneg fun u _ => mul_nonneg (z_nonneg t k u) (by unfold oddTag; split <;> norm_num)

lemma O_edge (t : ParentVec n) (o : V n) {i : V n} (h : adj t i o) (k : ℕ) :
    z t k i ≤ O t o k i := by
  have hi := root_edge t h
  have he := single_le_sum (f := fun v => z t k v * oddTag t o i v)
    (fun v _ => mul_nonneg (z_nonneg t k v) (by unfold oddTag; split <;> norm_num)) (mem_univ i)
  simpa [O, oddTag, hi.1, hi.2] using he

lemma oddTag_sum (t : ParentVec n) (o : V n) (u i : V n) :
    (∑ v, if adj t u v then oddTag t o i v else 0) =
      deg t u * evenTag t o i u + (if u = o then (if adj t i o then 1 else 0) else 0) := by
  by_cases hu : u = o
  · subst u
    simp only [evenTag, ne_eq, not_true_eq_false, false_and, ite_false, mul_zero, zero_add,
      ite_true]
    rw [sum_eq_single i]
    · rw [adj_comm t o i]
      by_cases h : adj t i o
      · simp [oddTag, h, (root_edge t h).1, (root_edge t h).2]
      · simp [h]
    · intro b _ hb
      rw [adj_comm t o b]
      by_cases h : adj t b o
      · simp [h, oddTag, (root_edge t h).2, hb]
      · simp [h]
    · simp
  · rw [ite_eq_right hu, add_zero, ← sum_edges]
    refine sum_congr rfl fun v _ => ?_
    split
    · rename_i h
      have ho := adj_odd t o h
      by_cases hv : v = o
      · subst v
        simp [oddTag, evenTag, ho]
      · simp [oddTag, evenTag, hu, ho, adj_branch t h hu hv]
    · rfl

lemma evenTag_sum (t : ParentVec n) (o : V n) (u i : V n) :
    (∑ v, if adj t u v then evenTag t o i v else 0) =
      deg t u * oddTag t o i u - (if u = i then (if adj t i o then 1 else 0) else 0) := by
  rw [← sum_edges]
  let c : ℚ := if u = i then (if adj t i o then 1 else 0) else 0
  have hc : (∑ v : V n, if v = o then c else 0) = c := by simp
  change _ = _ - c
  rw [← hc, ← sum_sub_distrib]
  refine sum_congr rfl fun v _ => ?_
  by_cases hv : v = o
  · subst v
    by_cases h : adj t u o
    · by_cases hui : u = i
      · subst i
        simp [c, h, evenTag, oddTag, (root_edge t h).1, (root_edge t h).2]
      · simp [c, h, hui, evenTag, oddTag, (root_edge t h).2]
    · by_cases hui : u = i
      · subst i; simp [h, c]
      · simp [h, c, hui]
  · rw [ite_eq_right hv, sub_zero]
    split
    · rename_i h
      have ho := adj_odd t o h
      by_cases hu : u = o
      · subst u
        rw [adj_comm] at h
        simp [evenTag, oddTag, (root_edge t h).1]
      · simp [evenTag, oddTag, hv, ho, adj_branch t h hu hv]
    · rfl

lemma O_eq (t : ParentVec n) (o : V n) (k : ℕ) (i : V n) :
    O t o (k+1) i = E t o k i + (if adj t i o then out t k o else 0) := by
  rw [O, test_flow]
  simp only [oddTag_sum, mul_add, ← mul_assoc, out_mul, sum_add_distrib, mul_ite, mul_zero,
    mul_one, sum_ite_eq', mem_univ, ite_true]
  rfl

lemma E_eq (t : ParentVec n) (o : V n) (k : ℕ) (i : V n) :
    E t o (k+1) i = O t o k i - (if adj t i o then out t k i else 0) := by
  rw [E, test_flow]
  simp only [evenTag_sum, mul_sub, ← mul_assoc, out_mul, sum_sub_distrib, mul_ite, mul_zero,
    mul_one, sum_ite_eq', mem_univ, ite_true]
  rfl

lemma O_ge (t : ParentVec n) (o : V n) (k : ℕ) (i : V n) :
    E t o k i ≤ O t o (k+1) i := by
  rw [O_eq]
  exact le_add_of_nonneg_right (by split; exact out_nonneg ..; exact le_rfl)

lemma E_drop (t : ParentVec n) (o : V n) (k : ℕ) (i : V n) :
    E t o k i - 1 ≤ E t o (k+2) i := by
  rw [E_eq]
  exact sub_le_sub (O_ge ..) (by split; exact out_le ..; norm_num)

lemma E_half (t : ParentVec n) (o : V n) (k : ℕ) (i : V n) :
    E t o k i ≤ 2 * E t o (k+2) i := by
  have h₁ := O_ge t o k i
  have h₂ := O_nonneg t o (k+1) i
  rw [E_eq]
  split
  · rename_i h
    by_cases hd : deg t i = 1
    · rw [O_eq, ite_eq_left h, out.eq_def t (k+1) i, leaf_mass t k h hd, hd, Nat.cast_one, div_one]
      have he : 0 ≤ E t o k i := sum_nonneg fun v _ => mul_nonneg (z_nonneg ..)
        (by unfold evenTag; split <;> norm_num)
      linarith
    · have ht : (2 : ℚ) ≤ deg t i := by
        have hp := deg_pos t i
        exact_mod_cast (show 2 ≤ deg t i by omega)
      have hg := mul_le_mul_of_nonneg_left ht (out_nonneg t (k+1) i)
      rw [out_mul] at hg
      linarith [O_edge t o h (k+1)]
  · linarith

lemma odd_mass (t : ParentVec n) (o : V n) (m : ℕ) (i : V n) :
    (stock t o i : ℚ) - m ≤ O t o (2*m+1) i ∧
      (stock t o i : ℚ) ≤ 2^m * O t o (2*m+1) i := by
  have he : (stock t o i : ℚ) - m ≤ E t o (2*m) i ∧
      (stock t o i : ℚ) ≤ 2^m * E t o (2*m) i := by
    induction m with
    | zero => simp [E_zero]
    | succ m ih =>
      rw [show 2 * (m+1) = 2*m+2 by omega, pow_succ, mul_assoc, Nat.cast_succ]
      constructor
      · linarith [ih.1, E_drop t o (2*m) i]
      · exact ih.2.trans (mul_le_mul_of_nonneg_left (E_half ..) (by positivity))
  exact ⟨he.1.trans (O_ge ..), he.2.trans (mul_le_mul_of_nonneg_left (O_ge ..) (by positivity))⟩

lemma sum_O (t : ParentVec n) (o : V n) (k : ℕ) :
    ∑ i, O t o (k+1) i = ∑ i, E t o k i + z t k o := by
  simp only [O_eq, sum_add_distrib]
  congr 1
  simp_rw [fun i => adj_comm t i o]
  rw [sum_edges, mul_comm, out_mul]

lemma sum_E (t : ParentVec n) (o : V n) (k : ℕ) :
    ∑ i, E t o (k+1) i = ∑ i, O t o k i - z t (k+1) o := by
  simp only [E_eq, sum_sub_distrib, z_succ]

lemma sum_odd_mass (t : ParentVec n) (o : V n) (m : ℕ) :
    ∑ i, O t o (2*m+1) i = ∑ i, (stock t o i : ℚ) + 1 := by
  induction m with
  | zero => simp [sum_O, E_zero]
  | succ m ih =>
    rw [show 2*(m+1)+1 = (2*m+1+1)+1 by omega, sum_O, sum_E, sub_add_cancel, ih]

/-! ## A capped score with geometric slope deficits

These constants are intentionally generous. The choice makes all scalar
inequalities exact over the rationals, for an arbitrary natural number m.
-/

def base (m : ℕ) : ℚ := 1 + 2^m
def budget (m : ℕ) : ℚ := 2 * base m ^ (m+1)

def cost (m r : ℕ) : ℚ :=
  budget m * (min r (m+1) : ℕ) - (base m ^ min r (m+1) - 1)
def slope (m r : ℕ) : ℚ := cost m (r+1) - cost m r

lemma base_ge (m : ℕ) : 1 ≤ base m := le_add_of_nonneg_right (by positivity)
lemma base_pos (m : ℕ) : 0 < base m := lt_of_lt_of_le zero_lt_one (base_ge m)
lemma budget_pos (m : ℕ) : 0 < budget m :=
  mul_pos (by norm_num) (pow_pos (base_pos m) _)

@[simp] lemma cost_zero (m : ℕ) : cost m 0 = 0 := by simp [cost]

lemma cost_nonneg (m r : ℕ) : 0 ≤ cost m r := by
  by_cases hr : r = 0
  · simp [hr]
  have hm : (1 : ℚ) ≤ (min r (m+1) : ℕ) := by
    exact_mod_cast (show 1 ≤ min r (m+1) by omega)
  have hp := pow_le_pow_right₀ (base_ge m) (Nat.min_le_right r (m+1))
  have hb := mul_le_mul_of_nonneg_left hm (budget_pos m).le
  unfold cost budget at *
  linarith [pow_pos (base_pos m) (m+1)]

lemma cost_small (m r : ℕ) (hr : r ≤ m) :
    slope m r = budget m - 2^m * base m ^ r := by
  unfold slope cost
  rw [min_eq_left (by omega : r+1 ≤ m+1), min_eq_left (by omega : r ≤ m+1),
    pow_succ, Nat.cast_succ]
  unfold base
  ring

lemma score_ineq (m r : ℕ) (q : ℚ)
    (h₁ : (r : ℚ) - m ≤ q) (h₂ : (r : ℚ) ≤ 2^m * q) :
    slope m r * q ≤ cost m r - charge r + budget m * (q - r) := by
  by_cases hr : r ≤ m
  · rw [cost_small m r hr, cost, min_eq_left (by omega : r ≤ m+1)]
    have hp := pow_pos (base_pos m) r
    have hu := mul_le_mul_of_nonneg_right h₂ hp.le
    by_cases h : r = 0
    · subst r
      simp [charge] at *
      linarith [mul_nonneg (show (0 : ℚ) ≤ 2^m by positivity) h₂]
    · have h₃ : (1 : ℚ) ≤ r := by exact_mod_cast (show 1 ≤ r by omega)
      rw [charge, ite_eq_right h]
      linarith [mul_le_mul_of_nonneg_right h₃ hp.le]
  · unfold slope cost
    rw [min_eq_right (by omega : m+1 ≤ r+1), min_eq_right (by omega : m+1 ≤ r),
      sub_self, zero_mul, Nat.cast_succ, charge, ite_eq_right (by omega : r ≠ 0)]
    have hh := mul_le_mul_of_nonneg_left h₁ (budget_pos m).le
    unfold budget at *
    linarith [pow_pos (base_pos m) (m+1)]

def X (t : ParentVec n) (o : V n) (m : ℕ) : ℚ := ∑ i, cost m (stock t o i)

lemma X_nonneg (t : ParentVec n) (o : V n) (m : ℕ) : 0 ≤ X t o m :=
  sum_nonneg fun _ _ => cost_nonneg ..

lemma X_extend (t : ParentVec n) (o : V n) (m : ℕ) (x : V n) :
    X (extend t x) o.castSucc m - X t o m = ∑ i, slope m (stock t o i) * oddTag t o i x := by
  rw [X, Fin.sum_univ_castSucc, stock_last, cost_zero, add_zero, X, ← sum_sub_distrib]
  refine sum_congr rfl fun i _ => ?_
  rw [stock_extend]
  by_cases h : oddV t o x = true ∧ branch t o x = i <;> simp [h, slope, oddTag]

lemma X_drift (t : ParentVec n) (o : V n) (m : ℕ) :
    (∑ x, z t (2*m+1) x * (X (extend t x) o.castSucc m - X t o m)) ≤ X t o m - occupied t o + budget m := by
  calc
    _ = ∑ i, slope m (stock t o i) * O t o (2*m+1) i := by
      simp only [X_extend, O, mul_sum]
      rw [sum_comm]
      refine sum_congr rfl fun i _ => sum_congr rfl fun x _ => ?_
      ring
    _ ≤ ∑ i, (cost m (stock t o i) - charge (stock t o i) +
        budget m * (O t o (2*m+1) i - stock t o i)) := by
      refine sum_le_sum fun i _ => ?_
      exact score_ineq m _ _ (odd_mass t o m i).1 (odd_mass t o m i).2
    _ = _ := by
      rw [sum_add_distrib, sum_sub_distrib, ← mul_sum, sum_sub_distrib, sum_odd_mass,
        add_sub_cancel_left, mul_one]
      rfl

/-! ## A lower bound on the maximum and its drift -/

def raw (t : ParentVec n) (o : V n) (m : ℕ) : ℚ :=
  deg t o - (m+1 : ℚ) * (X t o m + budget m) - 1

def hub (t : ParentVec n) (o : V n) (m : ℕ) : ℚ := max (raw t o m) 0

lemma hub_nonneg (t : ParentVec n) (o : V n) (m : ℕ) : 0 ≤ hub t o m := le_max_right ..

lemma hub_le_max (t : ParentVec n) (o : V n) (m : ℕ) : hub t o m ≤ maxDeg t := by
  have h : (deg t o : ℚ) ≤ maxDeg t := by
    exact_mod_cast (show deg t o ≤ maxDeg t from Finset.le_sup (f := deg t) (mem_univ o))
  unfold hub raw
  apply max_le
  · apply le_trans (sub_le_self _ (by norm_num : (0:ℚ) ≤ 1))
    exact le_trans (sub_le_self _ (mul_nonneg (by positivity)
      (add_nonneg (X_nonneg ..) (budget_pos m).le))) h
  · exact (degQ_pos t o).le.trans h

lemma raw_step (t : ParentVec n) (o : V n) (m : ℕ) (x : V n) :
    raw (extend t x) o.castSucc m - raw t o m = (if x = o then 1 else 0) -
      (m+1 : ℚ) * (X (extend t x) o.castSucc m - X t o m) := by
  unfold raw
  rw [deg_extend]
  split <;> push_cast <;> ring

lemma raw_drift (t : ParentVec n) (o : V n) (m : ℕ) :
    raw t o m + 1 ≤ ∑ x, z t (2*m+1) x * (raw (extend t x) o.castSucc m - raw t o m) := by
  have hb := mul_le_mul_of_nonneg_left (X_drift t o m) (show 0 ≤ (m+1 : ℚ) by positivity)
  conv_rhs =>
    arg 2
    ext x
    rw [raw_step, mul_sub, mul_left_comm (z t (2*m+1) x) ((m:ℚ)+1)]
  rw [sum_sub_distrib, ← mul_sum]
  simp only [mul_ite, mul_one, mul_zero, sum_ite_eq', mem_univ, ite_true]
  unfold raw
  linarith [root_odd t o m]

lemma rich_drift (t : ParentVec n) (o : V n) (m : ℕ) (h : 0 ≤ raw t o m) :
    ((n : ℚ)+3) * hub t o m + 1 ≤ ∑ x, z t (2*m+1) x * hub (extend t x) o.castSucc m := by
  rw [hub, max_eq_left h]
  have h₀ := raw_drift t o m
  simp only [mul_sub, sum_sub_distrib, ← sum_mul, z_total] at h₀
  calc
    _ ≤ ∑ x, z t (2*m+1) x * raw (extend t x) o.castSucc m := by linarith
    _ ≤ _ := sum_le_sum fun _ _ => mul_le_mul_of_nonneg_left (le_max_left ..) (z_nonneg ..)

lemma hub_drift (t : ParentVec n) (o : V n) (m : ℕ) :
    ((n : ℚ)+3) * hub t o m ≤ ∑ x, z t (2*m+1) x * hub (extend t x) o.castSucc m := by
  by_cases h : raw t o m ≤ 0
  · rw [hub, max_eq_right h, mul_zero]
    exact sum_nonneg fun _ _ => mul_nonneg (z_nonneg ..) (hub_nonneg ..)
  · linarith [rich_drift t o m (le_of_not_ge h)]

lemma hub_weighted (t : ParentVec n) (o : V n) (m : ℕ) :
    ((n : ℚ)+3) * hub t o m ≤ ((n : ℚ)+2) *
      ∑ x, walkWeight (2*m+1) t x * hub (extend t x) o.castSucc m := by
  rw [mul_sum]
  simp only [← mul_assoc, z_weight]
  exact hub_drift t o m

/-! ## From a star of positive probability to all sizes -/

def star : (n : ℕ) → ParentVec n
  | 0 => fun k => Fin.elim0 k
  | n+1 => extend (star n) 0

lemma deg_star (n : ℕ) : deg (star n) 0 = n + 1 := by
  induction n with
  | zero =>
    rw [deg_sum, Fin.sum_univ_two]
    simp [adj]
  | succ n ih => simpa [star, ih] using deg_extend (star n) 0 0

lemma stock_star (n : ℕ) (i : V n) : stock (star n) 0 i = 0 := by
  induction n with
  | zero =>
    rw [stock, Fin.sum_univ_two]
    have h : adj (star 0) 1 0 := by simp [adj]
    simp [(root_edge _ h).1]
  | succ n ih =>
    refine Fin.lastCases ?_ (fun j => ?_) i
    · exact stock_last (star n) 0 0
    · simpa [star, ih] using stock_extend (star n) 0 0 j

lemma star_raw (m n : ℕ) :
    raw (star n) 0 m = n + 1 - ((m : ℚ)+1) * budget m - 1 := by
  simp [raw, X, stock_star, deg_star]

lemma prob_nonneg (k : ℕ) (t : ParentVec n) : 0 ≤ walkTreeProb k t := by
  induction n with
  | zero => simp [walkTreeProb]
  | succ n ih =>
    rw [walkTreeProb]
    exact mul_nonneg (ih _) (weight_nonneg ..)

lemma star_prob (m n : ℕ) : 0 < walkTreeProb (2*m+1) (star n) := by
  induction n with
  | zero => simp [walkTreeProb]
  | succ n ih =>
    rw [star, walkTreeProb, init_extend, last_extend]
    apply mul_pos ih
    have h := root_odd (star n) 0 m
    simp [occupied, stock_star, charge] at h
    have hh : 0 < z (star n) (2*m+1) 0 := lt_of_lt_of_le (degQ_pos ..) h
    exact mul_pos (by positivity) hh

lemma prob_total (k n : ℕ) : ∑ t : ParentVec n, walkTreeProb k t = 1 := by
  induction n with
  | zero =>
    have h : (univ : Finset (ParentVec 0)) = {star 0} := by
      ext t
      simp only [mem_univ, mem_singleton, true_iff]
      funext i
      exact Fin.elim0 i
    rw [h, sum_singleton, walkTreeProb]
  | succ n ih =>
    rw [sum_hist]
    simp only [walkTreeProb, init_extend, last_extend, ← mul_sum, weight_sum, mul_one, ih]

lemma expect_one_le (k n : ℕ) : 1 ≤ expectMaxDeg k n := by
  unfold expectMaxDeg
  rw [← prob_total k n]
  refine sum_le_sum fun t _ => ?_
  apply le_mul_of_one_le_right (prob_nonneg ..)
  exact (one_le_deg t 0).trans (by
    exact_mod_cast (show deg t 0 ≤ maxDeg t from Finset.le_sup (f := deg t) (mem_univ 0)))

def meanHub (m n : ℕ) : ℚ :=
  ∑ t : ParentVec n, walkTreeProb (2*m+1) t * hub t 0 m

lemma mean_le (m n : ℕ) : meanHub m n ≤ expectMaxDeg (2*m+1) n :=
  sum_le_sum fun t _ => mul_le_mul_of_nonneg_left (hub_le_max t 0 m) (prob_nonneg ..)

lemma mean_growth (m n : ℕ) :
    ((n : ℚ)+3) * meanHub m n ≤ ((n : ℚ)+2) * meanHub m (n+1) := by
  rw [meanHub, meanHub, sum_hist, mul_sum, mul_sum]
  refine sum_le_sum fun t _ => ?_
  simp only [walkTreeProb, init_extend, last_extend, mul_assoc, ← mul_sum]
  rw [mul_left_comm, mul_left_comm ((n:ℚ)+2)]
  exact mul_le_mul_of_nonneg_left (hub_weighted t 0 m) (prob_nonneg ..)

lemma mean_positive (m : ℕ) : ∃ N, 0 < meanHub m N := by
  obtain ⟨N,hN⟩ := exists_nat_gt (((m : ℚ)+1) * budget m)
  have h : 0 < hub (star N) 0 m := by
    apply lt_of_lt_of_le _ (le_max_left ..)
    rw [star_raw]; linarith
  refine ⟨N, lt_of_lt_of_le (mul_pos (star_prob m N) h) ?_⟩
  exact single_le_sum (f := fun t => walkTreeProb (2*m+1) t * hub t 0 m)
    (fun _ _ => mul_nonneg (prob_nonneg ..) (hub_nonneg ..)) (mem_univ (star N))

lemma linear_rat (m : ℕ) : ∃ c : ℚ, 0 < c ∧ ∀ n : ℕ,
    c * ((n : ℚ)+2) ≤ expectMaxDeg (2*m+1) n := by
  obtain ⟨N,hN⟩ := mean_positive m
  let c : ℚ := min 1 (meanHub m N) / ((N : ℚ)+2)
  have hc : 0 < c := div_pos (lt_min zero_lt_one hN) (by positivity)
  have hmin : c * ((N : ℚ)+2) = min 1 (meanHub m N) :=
    div_mul_cancel₀ _ (by positivity)
  refine ⟨c, hc, fun n => ?_⟩
  rcases le_total n N with h | h
  · calc
      _ ≤ c * ((N : ℚ)+2) :=
        mul_le_mul_of_nonneg_left (add_le_add_left (by exact_mod_cast h) _) hc.le
      _ ≤ 1 := by rw [hmin]; exact min_le_left ..
      _ ≤ _ := expect_one_le ..
  · apply le_trans _ (mean_le m n)
    induction n, h using Nat.le_induction with
    | base => rw [hmin]; exact min_le_right ..
    | succ n hn ih =>
      apply le_of_mul_le_mul_left _ (show (0:ℚ) < n+2 by positivity)
      calc
        _ = ((n : ℚ)+3) * (c * (n+2)) := by push_cast; ring
        _ ≤ ((n : ℚ)+3) * meanHub m n :=
          mul_le_mul_of_nonneg_left ih (by positivity)
        _ ≤ _ := mean_growth m n

/-- For each fixed odd walk length, the expected maximum degree is linear. -/
theorem odd_walk_linear_hub (m : ℕ) :
    ∃ c : ℝ, 0 < c ∧ ∀ n : ℕ, c * (n + 2 : ℝ) ≤ (expectMaxDeg (2*m+1) n : ℝ) := by
  obtain ⟨c,hc,h⟩ := linear_rat m
  refine ⟨c, by exact_mod_cast hc, fun n => ?_⟩
  exact_mod_cast h n

/-- The original Round 4 challenge. -/
theorem odd_walk_11_linear_hub :
    ∃ c : ℝ, 0 < c ∧ ∀ n : ℕ, c * (n + 2 : ℝ) ≤ (expectMaxDeg 11 n : ℝ) := by
  exact odd_walk_linear_hub 5

/-! ## Even walks and leaf excursions -/

lemma no_loop (t : ParentVec n) (u : V n) : adj t u u ≠ true := by
  intro h
  have hh := adj_odd t u h
  simp at hh

lemma adj_to_new (t : ParentVec n) (x u : V n) :
    adj (extend t x) (Fin.last (n+2)) u.castSucc = true ↔ x = u := by
  rw [adj_comm, adj_new]

@[simp] lemma new_deg (t : ParentVec n) (x : V n) :
    deg (extend t x) (Fin.last (n+2)) = 1 := by
  rw [deg_sum, Fin.sum_univ_castSucc]
  simp [no_loop, adj_to_new]

lemma sum_deg_q (t : ParentVec n) : ∑ u, (deg t u : ℚ) = 2*(n+1) := by
  induction n with
  | zero =>
    rw [Fin.sum_univ_two, deg_sum, deg_sum, Fin.sum_univ_two, Fin.sum_univ_two]
    norm_num [adj]
  | succ n ih =>
    obtain ⟨⟨t,x⟩, rfl⟩ := (splitHist n).symm.surjective t
    change ∑ u, (deg (extend t x) u : ℚ) = _
    rw [Fin.sum_univ_castSucc, new_deg]
    simp [deg_extend, sum_add_distrib, ih]
    ring

def leafEdge (t : ParentVec n) (u v : V n) : ℚ :=
  if adj t u v ∧ deg t v = 1 then 1 else 0
def leaves (t : ParentVec n) (u : V n) : ℚ := ∑ v, leafEdge t u v

lemma leaf_bounds (t : ParentVec n) (u v : V n) :
    0 ≤ leafEdge t u v ∧ leafEdge t u v ≤ 1 := by
  unfold leafEdge
  split <;> norm_num

lemma leaves_nonneg (t : ParentVec n) (u : V n) : 0 ≤ leaves t u :=
  sum_nonneg fun _ _ => (leaf_bounds ..).1

lemma leaves_le (t : ParentVec n) (u : V n) : leaves t u ≤ deg t u := by
  rw [← mul_one (deg t u : ℚ), ← sum_edges]
  refine sum_le_sum fun v _ => ?_
  unfold leafEdge
  split
  · rename_i h
    simp [h.1]
  · split <;> norm_num

lemma leaf_flow (t : ParentVec n) (k : ℕ) {u v : V n} (h : adj t u v)
    (hd : deg t v = 1) : out t (k+1) v = out t k u := by
  rw [out, leaf_mass t k (o := u) (by rw [adj_comm]; exact h) hd,
    hd, Nat.cast_one, div_one]

lemma leaf_excursion (t : ParentVec n) (k : ℕ) (u : V n) :
    leaves t u * (1 - out t k u) ≤ (deg t u : ℚ) - z t (k+2) u := by
  rw [le_sub_iff_add_le, leaves, sum_mul, z_succ, ← sum_add_distrib,
    ← mul_one (deg t u : ℚ), ← sum_edges]
  refine sum_le_sum fun v _ => ?_
  rw [adj_comm t v u]
  by_cases h : adj t u v
  · by_cases hd : deg t v = 1
    · simp [leafEdge, h, hd, leaf_flow t k h hd]
    · simpa [leafEdge, h, hd] using out_le t (k+1) v
  · simp [leafEdge, h]

lemma even_deficit (t : ParentVec n) (m : ℕ) (u : V n)
    (h : (deg t u : ℚ) ≤ 3 * leaves t u) :
    (1/3 : ℚ)^m * ((deg t u : ℚ) - 1) ≤ (deg t u : ℚ) - z t (2*m) u := by
  induction m with
  | zero => simp
  | succ m ih =>
    rw [show 2*(m+1) = 2*m+2 by omega, pow_succ]
    apply le_trans _ (leaf_excursion t (2*m) u)
    have he := mul_le_mul_of_nonneg_right h (sub_nonneg.mpr (out_le t (2*m) u))
    have hh := out_mul t (2*m) u
    linarith

lemma leaf_loss (t : ParentVec n) (k : ℕ) (u : V n) :
    (∑ v, z t k v * leafEdge t u v) ≤ leaves t u := by
  refine sum_le_sum fun v _ => ?_
  unfold leafEdge
  split
  · rename_i h
    simpa [h.2] using z_le_deg t k v
  · simp

lemma leaves_extend (t : ParentVec n) (x u : V n) :
    leaves (extend t x) u.castSucc = leaves t u - leafEdge t u x +
      (if x = u then 1 else 0) := by
  have h (v : V n) :
      leafEdge (extend t x) u.castSucc v.castSucc =
        leafEdge t u v - (if x = v then leafEdge t u v else 0) := by
    by_cases h : x = v
    · have hp := deg_pos t v
      simp [leafEdge, deg_extend, h, Nat.ne_of_gt hp]
    · simp [leafEdge, deg_extend, h]
  rw [leaves, Fin.sum_univ_castSucc]
  simp only [h, sum_sub_distrib, sum_ite_eq, mem_univ, ite_true]
  unfold leaves leafEdge
  simp [adj_new]

/-! ## A quadratic bound at even lengths -/

def tilt (m : ℕ) : ℚ := (1/3 : ℚ)^m / 2
def expo (m : ℕ) : ℚ := 1 - tilt m / 6
def buffer (t : ParentVec n) (m : ℕ) (u : V n) : ℚ :=
  deg t u + tilt m * ((deg t u : ℚ) - leaves t u) + 3

lemma tilt_bounds (m : ℕ) : 0 < tilt m ∧ tilt m ≤ 1/2 := by
  have hh : (1/3 : ℚ)^m ≤ 1 := pow_le_one₀ (by norm_num : (0:ℚ) ≤ 1/3) (by norm_num)
  unfold tilt
  exact ⟨by positivity, by linarith⟩

lemma expo_bounds (m : ℕ) : 11/12 ≤ expo m ∧ expo m < 1 := by
  obtain ⟨h1,h2⟩ := tilt_bounds m
  unfold expo
  constructor <;> linarith

lemma buffer_ge (t : ParentVec n) (m : ℕ) (u : V n) :
    (deg t u : ℚ) + 3 ≤ buffer t m u := by
  unfold buffer
  linarith [mul_nonneg (tilt_bounds m).1.le (sub_nonneg.mpr (leaves_le t u))]

lemma buffer_pos (t : ParentVec n) (m : ℕ) (u : V n) : 0 < buffer t m u :=
  lt_of_lt_of_le (by positivity) (buffer_ge t m u)

lemma buffer_le (t : ParentVec n) (m : ℕ) (u : V n) :
    buffer t m u ≤ (3/2 : ℚ) * deg t u + 3 := by
  have hh := mul_le_mul_of_nonneg_right (tilt_bounds m).2 (sub_nonneg.mpr (leaves_le t u))
  unfold buffer
  linarith [leaves_nonneg t u]

lemma buffer_increment (t : ParentVec n) (m : ℕ) (u x : V n) :
    buffer (extend t x) m u.castSucc - buffer t m u =
      (if x = u then 1 else 0) + tilt m * leafEdge t u x := by
  unfold buffer
  rw [leaves_extend, deg_extend]
  by_cases h : x = u <;> simp only [h, ite_true, ite_false, Nat.cast_add, Nat.cast_one,
    Nat.cast_zero] <;> ring

lemma buffer_incr_bounds (t : ParentVec n) (m : ℕ) (u x : V n) :
    0 ≤ buffer (extend t x) m u.castSucc - buffer t m u ∧
    buffer (extend t x) m u.castSucc - buffer t m u ≤ 2 := by
  have h₀ := mul_nonneg (tilt_bounds m).1.le (leaf_bounds t u x).1
  have h₁ := mul_le_mul_of_nonneg_left (leaf_bounds t u x).2 (tilt_bounds m).1.le
  rw [buffer_increment]
  split <;> constructor <;> linarith [(tilt_bounds m).2]

lemma buffer_rate (t : ParentVec n) (m : ℕ) (u : V n) :
    z t (2*m) u + tilt m * leaves t u ≤ expo m * (buffer t m u - 3) + 1 := by
  obtain ⟨hb, hB⟩ := tilt_bounds m
  have hl := leaves_nonneg t u
  have h₀ := buffer_le t m u
  have h₁ := mul_le_mul_of_nonneg_left h₀ hb.le
  unfold expo
  have he : buffer t m u - 3 =
      (deg t u : ℚ) + tilt m * ((deg t u : ℚ) - leaves t u) := by unfold buffer; ring
  by_cases h : (deg t u : ℚ) ≤ 3 * leaves t u
  · have h₂ := even_deficit t m u h
    rw [show (1/3:ℚ)^m = 2 * tilt m by unfold tilt; ring] at h₂
    linarith [mul_le_mul_of_nonneg_left (leaves_le t u) hb.le,
      mul_nonneg hb.le (degQ_pos t u).le]
  · have h₂ := mul_le_mul_of_nonneg_left (le_of_not_ge h) hb.le
    linarith [mul_nonneg hb.le hl, z_le_deg t (2*m) u]

lemma buffer_drift (t : ParentVec n) (m : ℕ) (u : V n) :
    (∑ x, z t (2*m) x * (buffer (extend t x) m u.castSucc - buffer t m u))
      ≤ expo m * (buffer t m u - 3) + 1 := by
  simp only [buffer_increment, mul_add, mul_ite, mul_one, mul_zero, sum_add_distrib,
    sum_ite_eq', mem_univ, ite_true]
  simp_rw [mul_left_comm (z t (2*m) _) (tilt m)]
  rw [← mul_sum]
  apply le_trans _ (buffer_rate t m u)
  exact add_le_add le_rfl (mul_le_mul_of_nonneg_left (leaf_loss ..) (tilt_bounds m).1.le)

lemma square_drift (t : ParentVec n) (m : ℕ) (u : V n) :
    (∑ x, z t (2*m) x *
      (buffer (extend t x) m u.castSucc ^ 2 - buffer t m u ^ 2))
      ≤ 2 * expo m * buffer t m u ^ 2 := by
  have h := buffer_pos t m u
  calc
    _ ≤ 2 * (buffer t m u + 1) *
        ∑ x, z t (2*m) x * (buffer (extend t x) m u.castSucc - buffer t m u) := by
      rw [mul_sum]
      refine sum_le_sum fun x _ => ?_
      rw [mul_left_comm (2 * _) (z t (2*m) x)]
      apply mul_le_mul_of_nonneg_left _ (z_nonneg ..)
      obtain ⟨h₁,h₂⟩ := buffer_incr_bounds t m u x
      nlinarith
    _ ≤ 2 * (buffer t m u + 1) * (expo m * (buffer t m u - 3) + 1) :=
      mul_le_mul_of_nonneg_left (buffer_drift ..) (by positivity)
    _ ≤ _ := by
      have h₁ := (expo_bounds m).1
      linarith [mul_le_mul_of_nonneg_right h₁ h.le]

def totalSq (t : ParentVec n) (m : ℕ) : ℚ :=
  (∑ u, buffer t m u ^ 2) + 30 * (n+2 : ℚ)
def meanSq (m n : ℕ) : ℚ := ∑ t : ParentVec n, walkTreeProb (2*m) t * totalSq t m

lemma max_sq_le (t : ParentVec n) (m : ℕ) :
    (maxDeg t : ℚ)^2 ≤ totalSq t m := by
  obtain ⟨u, _, he⟩ := Finset.exists_mem_eq_sup (univ : Finset (V n))
    univ_nonempty (deg t)
  unfold maxDeg totalSq
  rw [he]
  apply le_add_of_le_of_nonneg _ (by positivity)
  apply le_trans _ (single_le_sum (f := fun v => buffer t m v ^ 2)
    (fun _ _ => sq_nonneg _) (mem_univ u))
  have hh := buffer_ge t m u
  exact pow_le_pow_left₀ (by positivity) (by linarith) 2

lemma mean_sq_bound (m n : ℕ) : expectMaxDeg (2*m) n ^ 2 ≤ meanSq m n := by
  let a := expectMaxDeg (2*m) n
  have hh : (∑ t : ParentVec n, walkTreeProb (2*m) t *
      (2*a*maxDeg t - a^2)) ≤ meanSq m n := by
    refine sum_le_sum fun t _ => mul_le_mul_of_nonneg_left ?_ (prob_nonneg ..)
    exact le_trans (by nlinarith [sq_nonneg (a - maxDeg t)]) (max_sq_le t m)
  simp only [mul_sub, mul_left_comm (walkTreeProb (2*m) _) (2*a), sum_sub_distrib,
    ← mul_sum, ← sum_mul, prob_total, one_mul] at hh
  change 2*a*a-a^2 ≤ _ at hh
  change a^2 ≤ _
  linarith

lemma totalSq_diff (t : ParentVec n) (m : ℕ) (x : V n) :
    totalSq (extend t x) m - totalSq t m =
      (∑ u : V n, (buffer (extend t x) m u.castSucc ^ 2 - buffer t m u ^ 2)) +
        (buffer (extend t x) m (Fin.last (n+2)) ^ 2 + 30) := by
  rw [totalSq, totalSq, Fin.sum_univ_castSucc, sum_sub_distrib, Nat.cast_succ]
  ring

lemma newborn (t : ParentVec n) (m : ℕ) (x : V n) :
    buffer (extend t x) m (Fin.last (n+2)) ^ 2 + 30 ≤ 55 := by
  have hh := buffer_le (extend t x) m (Fin.last (n+2))
  rw [new_deg, Nat.cast_one] at hh
  have hp := buffer_pos (extend t x) m (Fin.last (n+2))
  nlinarith

lemma totalSq_drift (t : ParentVec n) (m : ℕ) :
    (∑ x, z t (2*m) x * (totalSq (extend t x) m - totalSq t m)) ≤
      2 * expo m * totalSq t m := by
  simp only [totalSq_diff, mul_add, mul_sum, sum_add_distrib]
  rw [sum_comm, totalSq, mul_add, mul_sum]
  apply add_le_add
  · exact sum_le_sum fun u _ => square_drift t m u
  · rw [← sum_add_distrib]
    calc
      _ ≤ ∑ x, z t (2*m) x * 55 := by
        refine sum_le_sum fun x _ => ?_
        rw [← mul_add]
        exact mul_le_mul_of_nonneg_left (newborn t m x) (z_nonneg ..)
      _ = ((n : ℚ)+2) * 55 := by rw [← sum_mul, z_total]
      _ ≤ _ := by
        have hh := mul_le_mul_of_nonneg_right (expo_bounds m).1
          (show (0:ℚ) ≤ n+2 by positivity)
        linarith

lemma totalSq_weighted (t : ParentVec n) (m : ℕ) :
    ((n : ℚ)+2) * (∑ x, walkWeight (2*m) t x * totalSq (extend t x) m) ≤
      ((n : ℚ)+2 + 2 * expo m) * totalSq t m := by
  have hh := totalSq_drift t m
  simp only [mul_sub, sum_sub_distrib, ← sum_mul, z_total] at hh
  rw [mul_sum]
  simp only [← mul_assoc, z_weight]
  linarith

lemma meanSq_step (m n : ℕ) :
    ((n : ℚ)+2) * meanSq m (n+1) ≤ ((n : ℚ)+2 + 2 * expo m) * meanSq m n := by
  rw [meanSq, meanSq, sum_hist, mul_sum, mul_sum]
  refine sum_le_sum fun t _ => ?_
  simp only [walkTreeProb, init_extend, last_extend, mul_assoc, ← mul_sum]
  rw [mul_left_comm, mul_left_comm ((n:ℚ)+2 + 2*expo m)]
  exact mul_le_mul_of_nonneg_left (totalSq_weighted t m) (prob_nonneg ..)

lemma meanSq_init (m : ℕ) : meanSq m 0 ≤ 110 := by
  have h : (univ : Finset (ParentVec 0)) = {star 0} := by
    ext t
    simp only [mem_univ, mem_singleton, true_iff]
    funext i
    exact Fin.elim0 i
  rw [meanSq, h, sum_singleton, walkTreeProb, one_mul, totalSq, Fin.sum_univ_two]
  have hb (u : V 0) : buffer (star 0) m u ^ 2 ≤ 25 := by
    have hd : deg (star 0) u = 1 := by
      refine Fin.cases ?_ (fun i => ?_) u
      · exact deg_star 0
      · have hi : i = 0 := Subsingleton.elim ..
        subst i
        rw [deg_sum, Fin.sum_univ_two]
        simp [adj]
    have hh := buffer_le (star 0) m u
    rw [hd, Nat.cast_one] at hh
    nlinarith [buffer_pos (star 0) m u]
  push_cast
  linarith [hb 0, hb 1]

lemma bernoulli_step {p x : ℝ} (hp : 1 ≤ p) (hx : 0 < x) :
    (x + p) * x ^ p ≤ x * (x+1) ^ p := by
  have hh := one_add_mul_self_le_rpow_one_add
    (show -1 ≤ 1/x from le_trans (by norm_num : (-1:ℝ) ≤ 0) (by positivity)) hp
  calc
    _ = x * ((1 + p * (1/x)) * x ^ p) := by field_simp
    _ ≤ x * ((1 + 1/x) ^ p * x ^ p) :=
      mul_le_mul_of_nonneg_left (mul_le_mul_of_nonneg_right hh (by positivity)) hx.le
    _ = _ := by
      rw [← Real.mul_rpow (by positivity) hx.le]
      rw [show (1 + 1/x) * x = x+1 by field_simp]

lemma expo_real (m : ℕ) : 11/12 ≤ (expo m : ℝ) ∧ (expo m : ℝ) < 1 := by
  constructor
  · have h : ((11/12 : ℚ) : ℝ) ≤ (expo m : ℝ) := by exact_mod_cast (expo_bounds m).1
    push_cast at h
    exact h
  · exact_mod_cast (expo_bounds m).2

lemma meanSq_growth (m n : ℕ) :
    (meanSq m n : ℝ) ≤ 110 * ((n+2 : ℝ) ^ (2 * (expo m : ℝ))) := by
  have hp : 1 ≤ 2 * (expo m : ℝ) := by linarith [(expo_real m).1]
  induction n with
  | zero =>
    have hh : (meanSq m 0 : ℝ) ≤ 110 := by exact_mod_cast meanSq_init m
    apply hh.trans
    exact le_mul_of_one_le_right (by norm_num) (Real.one_le_rpow (by norm_num) (by linarith))
  | succ n ih =>
    have hh : ((n : ℝ)+2) * (meanSq m (n+1) : ℝ) ≤
        ((n : ℝ)+2+2*(expo m : ℝ)) * (meanSq m n : ℝ) := by exact_mod_cast meanSq_step m n
    apply le_of_mul_le_mul_left _ (show 0 < (n : ℝ) + 2 by positivity)
    apply hh.trans
    apply le_trans (mul_le_mul_of_nonneg_left ih (by linarith [Nat.cast_nonneg (α := ℝ) n]))
    rw [Nat.cast_succ, show (n : ℝ)+1+2 = (n:ℝ)+2+1 by ring]
    linarith [bernoulli_step hp (show (0:ℝ) < n+2 by positivity)]

/-- An explicit upper bound strictly below linear order at every even length. -/
theorem even_walk_power_bound (m n : ℕ) :
    (expectMaxDeg (2*m) n : ℝ) ≤ 11 * ((n+2 : ℝ) ^ (1-(1/3 : ℝ)^m/12)) := by
  have h : (expectMaxDeg (2*m) n : ℝ) ^ 2 ≤ (meanSq m n : ℝ) := by
    exact_mod_cast mean_sq_bound m n
  have hh := h.trans (meanSq_growth m n)
  have hx : (expo m : ℝ) = 1 - (1/3 : ℝ)^m/12 := by
    unfold expo tilt
    push_cast
    ring
  rw [two_mul (expo m : ℝ), Real.rpow_add (by positivity), hx] at hh
  have hp : 0 < (n+2 : ℝ) ^ (1-(1/3 : ℝ)^m/12) := by positivity
  nlinarith [sq_pos_of_pos hp]

/-- Exactly the odd lengths have a linear lower bound in expectation. -/
theorem linear_hub_iff_odd (k : ℕ) :
    (∃ c : ℝ, 0 < c ∧ ∀ n : ℕ, c * (n + 2 : ℝ) ≤ (expectMaxDeg k n : ℝ)) ↔ Odd k := by
  constructor
  · rintro ⟨c,hc,h⟩
    by_contra hk
    obtain ⟨m,hm⟩ := Nat.not_odd_iff_even.mp hk
    rw [← two_mul] at hm
    subst k
    let a := (1/3 : ℝ)^m / 12
    have ha : 0 < a := by unfold a; positivity
    obtain ⟨n, hn⟩ := exists_nat_gt ((11/c) ^ a⁻¹)
    have h₀ : (11/c) < ((n : ℝ)+2)^a := by
      have hh := Real.rpow_lt_rpow (by positivity : (0:ℝ) ≤ (11/c)^a⁻¹)
        (show (11/c)^a⁻¹ < (n:ℝ)+2 by linarith) ha
      rwa [Real.rpow_inv_rpow (by positivity) ha.ne'] at hh
    have hh := (h n).trans (even_walk_power_bound m n)
    change c * ((n:ℝ)+2) ≤ 11 * ((n:ℝ)+2)^(1-a) at hh
    rw [Real.rpow_sub (by positivity), Real.rpow_one, ← mul_div_assoc,
      le_div_iff₀ (by positivity)] at hh
    have hl := mul_lt_mul_of_pos_left ((div_lt_iff₀ hc).mp h₀)
      (show (0:ℝ) < n+2 by positivity)
    linarith
  · rintro ⟨m, rfl⟩
    exact odd_walk_linear_hub m

/-! ## Leaf mass at even lengths

We move a vector of initial masses by one step. The resulting operator is
self-adjoint for the inner product with weights 1/d. At an even length the
leaf-to-leaf contribution is therefore a sum of squares.
-/

def move (t : ParentVec n) (f : V n → ℚ) (v : V n) : ℚ :=
  ∑ u, if adj t u v then f u / deg t u else 0

def pair (t : ParentVec n) (f g : V n → ℚ) : ℚ :=
  ∑ u, f u / deg t u * g u

def onLeaf (t : ParentVec n) (u : V n) : ℚ := if deg t u = 1 then 1 else 0
def leafCount (t : ParentVec n) : ℚ := ∑ u, onLeaf t u

def fromLeaves (t : ParentVec n) : ℕ → V n → ℚ
  | 0 => onLeaf t
  | k+1 => move t (fromLeaves t k)

lemma pair_move (t : ParentVec n) (f g : V n → ℚ) :
    pair t (move t f) g = pair t f (move t g) := by
  simp only [pair, move, div_eq_mul_inv, sum_mul, mul_sum]
  rw [sum_comm]
  refine sum_congr rfl fun u _ => sum_congr rfl fun v _ => ?_
  rw [adj_comm t u v]
  split <;> ring

lemma move_preserves (t : ParentVec n) (f : V n → ℚ) :
    ∑ v, move t f v = ∑ u, f u := by
  unfold move
  rw [sum_comm]
  refine sum_congr rfl fun u _ => ?_
  rw [sum_edges, mul_div_cancel₀ _ (degQ_pos ..).ne']

lemma mass_from_leaves (t : ParentVec n) (k : ℕ) :
    ∑ u, fromLeaves t k u = leafCount t := by
  induction k with
  | zero => rfl
  | succ k ih => rw [fromLeaves, move_preserves, ih]

lemma from_leaves_le (t : ParentVec n) (k : ℕ) (u : V n) :
    fromLeaves t k u ≤ z t k u := by
  induction k generalizing u with
  | zero =>
    rw [fromLeaves, z_zero, onLeaf]
    split <;> norm_num
  | succ k ih =>
    rw [fromLeaves, move, z_succ]
    refine sum_le_sum fun v _ => ?_
    split
    · exact div_le_div_of_nonneg_right (ih v) (degQ_pos ..).le
    · exact le_rfl

lemma pair_shift (t : ParentVec n) (k j : ℕ) :
    pair t (fromLeaves t (k+j)) (onLeaf t) =
      pair t (fromLeaves t k) (fromLeaves t j) := by
  induction j generalizing k with
  | zero => rfl
  | succ j ih =>
    rw [show k+(j+1) = (k+1)+j by omega, ih, fromLeaves, pair_move]
    rfl

def promotions (t : ParentVec n) (k : ℕ) : ℚ := ∑ u, z t k u * onLeaf t u

lemma leaf_energy (t : ParentVec n) (m : ℕ) :
    pair t (fromLeaves t m) (fromLeaves t m) ≤ promotions t (2*m) := by
  rw [← pair_shift, two_mul]
  refine sum_le_sum fun u _ => ?_
  by_cases h : deg t u = 1
  · simpa [onLeaf, h] using from_leaves_le t (m+m) u
  · simp [onLeaf, h]

lemma complete_square (f d a : ℝ) (hd : 0 < d) :
    a*f - a^2/4*d ≤ f/d*f := by
  rw [div_mul_eq_mul_div f, le_div_iff₀ hd]
  nlinarith [sq_nonneg (2*f - a*d)]

lemma promotions_lower (t : ParentVec n) (m : ℕ) (a : ℝ) :
    a * (leafCount t : ℝ) - a^2/2*((n:ℝ)+1) ≤ (promotions t (2*m) : ℝ) := by
  have h : (pair t (fromLeaves t m) (fromLeaves t m) : ℝ) ≤ (promotions t (2*m) : ℝ) :=
    by exact_mod_cast leaf_energy t m
  apply le_trans _ h
  rw [← mass_from_leaves t m]
  have hD : ∑ v, (deg t v : ℝ) = 2*((n:ℝ)+1) := by
    have hh := congrArg (fun x : ℚ => (x:ℝ)) (sum_deg_q t)
    push_cast at hh
    exact hh
  rw [show a^2/2*((n:ℝ)+1) = a^2/4 * ∑ v, (deg t v : ℝ) by rw [hD]; ring, pair]
  push_cast
  rw [mul_sum, mul_sum, ← sum_sub_distrib]
  exact sum_le_sum fun v _ => complete_square _ _ _ (by exact_mod_cast deg_pos t v)

lemma leaf_plus_core (t : ParentVec n) :
    leafCount t + coreCount t = ((n:ℚ)+2) := by
  have hc : (coreCount t : ℚ) = ∑ u, if 2 ≤ deg t u then (1 : ℚ) else 0 := by
    simp [coreCount]
  rw [hc, leafCount, ← sum_add_distrib]
  calc
    _ = ∑ _ : V n, (1 : ℚ) := by
      refine sum_congr rfl fun u _ => ?_
      have hp := deg_pos t u
      by_cases h : deg t u = 1
      · simp [onLeaf, h]
      · have hh : 2 ≤ deg t u := by omega
        simp [onLeaf, h, hh]
    _ = _ := by simp [V]

lemma leaf_step (t : ParentVec n) (x : V n) :
    leafCount (extend t x) = leafCount t - onLeaf t x + 1 := by
  have h (u : V n) : onLeaf (extend t x) u.castSucc =
      onLeaf t u - (if x = u then onLeaf t u else 0) := by
    by_cases h : x = u
    · have hp := deg_pos t u
      simp [onLeaf, deg_extend, h, Nat.ne_of_gt hp]
    · simp [onLeaf, deg_extend, h]
  rw [leafCount, Fin.sum_univ_castSucc]
  simp only [h, sum_sub_distrib, sum_ite_eq, mem_univ, ite_true]
  simp [leafCount, onLeaf]

lemma leaf_drift (t : ParentVec n) (k : ℕ) :
    (∑ x, z t k x * leafCount (extend t x)) =
      ((n:ℚ)+2) * (leafCount t + 1) - promotions t k := by
  simp only [leaf_step, mul_add, mul_sub, sum_add_distrib, sum_sub_distrib,
    ← sum_mul, z_total, promotions]
  ring

def mean (k : ℕ) (f : ParentVec n → ℚ) : ℚ :=
  ∑ t : ParentVec n, walkTreeProb k t * f t

lemma mean_step (k : ℕ) (f : ParentVec (n+1) → ℚ) :
    ((n:ℚ)+2) * mean k f = mean k (fun t : ParentVec n => ∑ x, z t k x * f (extend t x)) := by
  rw [mean, sum_hist, mul_sum, mean]
  refine sum_congr rfl fun t _ => ?_
  rw [mul_sum, mul_sum]
  refine sum_congr rfl fun x _ => ?_
  rw [walkTreeProb, init_extend, last_extend, mul_assoc (walkTreeProb _ _), mul_left_comm,
    ← mul_assoc ((n:ℚ)+2), z_weight]

lemma mean_affine (k : ℕ) (f g : ParentVec n → ℚ) (a b : ℝ)
    (h : ∀ t, (f t : ℝ) ≤ a * (g t : ℝ) + b) :
    (mean k f : ℝ) ≤ a * (mean k g : ℝ) + b := by
  have hp : ∑ t : ParentVec n, (walkTreeProb k t : ℝ) = 1 := by
    exact_mod_cast prob_total k n
  calc
    _ ≤ ∑ t, (walkTreeProb k t : ℝ) * (a * (g t : ℝ) + b) := by
      unfold mean
      push_cast
      exact sum_le_sum fun t _ =>
        mul_le_mul_of_nonneg_left (h t) (by exact_mod_cast prob_nonneg k t)
    _ = _ := by
      unfold mean
      push_cast
      simp only [mul_add, sum_add_distrib, ← sum_mul, hp, one_mul]
      simp_rw [mul_left_comm (walkTreeProb k _ : ℝ) a]
      rw [← mul_sum]

/-- Exact expected number of leaves in the edge-seeded model. -/
def expectLeaves (k n : ℕ) : ℚ := mean k (leafCount (n:=n))

lemma even_leaf_step (m n : ℕ) (a : ℝ) :
    ((n:ℝ)+2) * (expectLeaves (2*m) (n+1) : ℝ) ≤
      ((n:ℝ)+2-a) * (expectLeaves (2*m) n : ℝ) + (((n:ℝ)+2) + a^2/2*((n:ℝ)+1)) := by
  have he := congrArg (fun x : ℚ => (x:ℝ))
    (mean_step (2*m) (leafCount (n:=n+1)))
  rw [Rat.cast_mul, Rat.cast_add, Rat.cast_natCast, Rat.cast_ofNat] at he
  unfold expectLeaves
  rw [he]
  apply mean_affine
  intro t
  rw [leaf_drift]
  push_cast
  linarith [promotions_lower t m a]

/-- A finite-size upper bound on the expected number of leaves, uniform in m. -/
theorem even_walk_leaf_bound (m n : ℕ) :
    (expectLeaves (2*m) n : ℝ) ≤ (Real.sqrt 3 - 1) * ((n : ℝ)+2) + 1 := by
  let a := Real.sqrt 3 - 1
  have ha : a + a^2/2 = 1 := by
    unfold a
    nlinarith [Real.sq_sqrt (by norm_num : (0:ℝ) ≤ 3)]
  have h₁ : 1/2 ≤ a := by
    unfold a
    nlinarith [Real.sq_sqrt (by norm_num : (0:ℝ) ≤ 3), Real.sqrt_nonneg 3]
  have h₂ : a ≤ 1 := by nlinarith [sq_nonneg a]
  change (expectLeaves (2*m) n : ℝ) ≤ a * ((n:ℝ)+2) + 1
  induction n with
  | zero =>
    have h : (expectLeaves (2*m) 0 : ℝ) ≤ 2 := by
      have h₀ := mean_affine (n:=0) (2*m) leafCount leafCount 0 2
        (by
          intro t
          have ht := leaf_plus_core t
          have hy : leafCount t ≤ 2 := by
            rw [Nat.cast_zero, zero_add] at ht
            linarith [Nat.cast_nonneg (α:=ℚ) (coreCount t)]
          simpa using (show (leafCount t : ℝ) ≤ 2 by exact_mod_cast hy))
      simpa [expectLeaves] using h₀
    push_cast
    linarith
  | succ n ih =>
    apply le_of_mul_le_mul_left _ (show 0 < (n:ℝ)+2 by positivity)
    apply le_trans (even_leaf_step m n a)
    have hh := mul_le_mul_of_nonneg_left ih
      (show 0 ≤ (n:ℝ)+2-a by linarith [Nat.cast_nonneg (α:=ℝ) n])
    rw [Nat.cast_succ]
    linarith [congrArg (fun x : ℝ => x * (n:ℝ)) ha]

/-! ## The size of the core

It remains to prove an upper bound at odd lengths. We work at every
possible center o. The stock charge at o counts exactly those neighbors
of o that are not leaves.
-/

lemma connected (t : ParentVec n) (P : V n → Prop) (o : V n) (h : P o)
    (step : ∀ u v, adj t u v → P u → P v) : ∀ v, P v := by
  have h0 (j : ℕ) (hj : j < n+2) : P ⟨j,hj⟩ ↔ P 0 := by
    induction j using Nat.strong_induction_on with
    | h j ih =>
      by_cases hj0 : j = 0
      · subst j; rfl
      have hp := parent_lt t hj0
      let p : V n := ⟨parent t j, lt_trans hp hj⟩
      have he : adj t ⟨j,hj⟩ p := (adj_iff ..).mpr (Or.inl ⟨hj0,rfl⟩)
      rw [← ih _ hp (lt_trans hp hj)]
      exact ⟨step _ _ he, step p _ (by rw [adj_comm]; exact he)⟩
  exact fun v => (h0 v.val v.isLt).mpr ((h0 o.val o.isLt).mp h)

lemma only_neighbor (t : ParentVec n) {u v w : V n} (hv : adj t u v)
    (hw : adj t u w) (hd : deg t u = 1) : v = w := by
  have hc : ((univ : Finset (V n)).filter (fun b => adj t u b)).card = 1 := hd
  obtain ⟨y, hy⟩ := Finset.card_eq_one.mp hc
  have h₁ : v ∈ univ.filter (fun b => adj t u b) := mem_filter.mpr ⟨mem_univ _, hv⟩
  have h₂ : w ∈ univ.filter (fun b => adj t u b) := mem_filter.mpr ⟨mem_univ _, hw⟩
  rw [hy, mem_singleton] at h₁ h₂
  exact h₁.trans h₂.symm

lemma branch_support (t : ParentVec n) (o v : V n) :
    v = o ∨ (adj t (branch t o v) o ∧
      (v = branch t o v ∨ 2 ≤ deg t (branch t o v))) := by
  refine connected t (fun u => u = o ∨ (adj t (branch t o u) o ∧
      (u = branch t o u ∨ 2 ≤ deg t (branch t o u)))) o (Or.inl rfl) ?_ v
  intro u w he hp
  by_cases hw : w = o
  · exact Or.inl hw
  right
  rcases hp with rfl | ⟨ha,hb⟩
  · rw [adj_comm] at he
    rw [(root_edge t he).2]
    exact ⟨he, Or.inl rfl⟩
  by_cases hu : u = o
  · subst u
    rw [adj_comm] at he
    rw [(root_edge t he).2]
    exact ⟨he, Or.inl rfl⟩
  rw [← adj_branch t he hu hw]
  refine ⟨ha, Or.inr ?_⟩
  rcases hb with h | h
  · rw [← h] at ha ⊢
    have h₀ := deg_pos t u
    have hn : deg t u ≠ 1 := fun hd => hw (only_neighbor t he ha hd)
    omega
  · exact h

lemma stock_support (t : ParentVec n) (o i : V n) (hs : stock t o i ≠ 0) :
    adj t i o ∧ 2 ≤ deg t i := by
  by_contra hn
  apply hs
  refine sum_eq_zero fun v _ => ?_
  split
  · rename_i h
    obtain ⟨ha,hb⟩ := (branch_support t o v).resolve_left h.1
    rw [h.2.2] at ha hb
    rcases hb with rfl|hd
    · simp [(root_edge t ha).1] at h
    · exact (hn ⟨ha,hd⟩).elim
  · rfl

def inner (t : ParentVec n) (o : V n) : ℚ := (deg t o : ℚ) - leaves t o
def core (t : ParentVec n) (o : V n) : ℚ := if 2 ≤ deg t o then 1 else 0

lemma core_sum (t : ParentVec n) : ∑ o, core t o = (coreCount t : ℚ) := by
  simp [coreCount, core]

lemma inner_nonneg (t : ParentVec n) (o : V n) : 0 ≤ inner t o :=
  sub_nonneg.mpr (leaves_le ..)

lemma inner_le (t : ParentVec n) (o : V n) : inner t o ≤ deg t o :=
  sub_le_self _ (leaves_nonneg ..)

lemma inner_step (t : ParentVec n) (o x : V n) :
    inner (extend t x) o.castSucc = inner t o + leafEdge t o x := by
  rw [inner, deg_extend, leaves_extend, inner]
  split <;> push_cast <;> ring

lemma inner_sum (t : ParentVec n) (o : V n) :
    ∑ i, (if adj t o i then core t i else 0) = inner t o := by
  rw [inner, ← mul_one (deg t o : ℚ), ← sum_edges, leaves, ← sum_sub_distrib]
  refine sum_congr rfl fun i _ => ?_
  have hp := deg_pos t i
  by_cases h : deg t i = 1
  · simp [h, core, leafEdge]
  · have hh : 2 ≤ deg t i := by omega
    simp [h, hh, core, leafEdge]

lemma occupied_eq (t : ParentVec n) (o : V n) : occupied t o = inner t o := by
  rw [← inner_sum, occupied]
  refine sum_congr rfl fun i _ => ?_
  rw [adj_comm t o i]
  by_cases hs : stock t o i = 0
  · by_cases h : adj t i o
    · simp [charge, hs, h, core, leaf_degree t h hs]
    · simp [charge, hs, h]
  · have h := stock_support t o i hs
    simp [charge, hs, core, h.1, h.2]

def cap (m : ℕ) : ℚ := budget m * (m+1 : ℚ)
lemma cap_pos (m : ℕ) : 0 < cap m := mul_pos (budget_pos m) (by positivity)

lemma cost_cap (m r : ℕ) : cost m r ≤ cap m * charge r := by
  by_cases h : r = 0
  · simp [h, charge]
  rw [charge, ite_eq_right h, mul_one, cost, cap]
  apply le_trans (sub_le_self _ (sub_nonneg.mpr (one_le_pow₀ (base_ge m))))
  apply mul_le_mul_of_nonneg_left _ (budget_pos m).le
  exact_mod_cast Nat.min_le_right r (m+1)

lemma X_cap (t : ParentVec n) (o : V n) (m : ℕ) :
    X t o m ≤ cap m * inner t o := by
  rw [← occupied_eq, occupied, mul_sum]
  exact sum_le_sum fun _ _ => cost_cap ..

lemma leaf_no_leaf (t : ParentVec n) (hn : 0 < n) {u v : V n}
    (h : adj t u v) (hu : deg t u = 1) : deg t v ≠ 1 := by
  intro hv
  have hall (w : V n) : w = u ∨ w = v := by
    refine connected t (fun w => w = u ∨ w = v) u (Or.inl rfl) ?_ w
    rintro a b he (rfl|rfl)
    · exact Or.inr (only_neighbor t he h hu)
    · exact Or.inl (only_neighbor t he (by rw [adj_comm]; exact h) hv)
  have hh : (univ : Finset (V n)) ⊆ {u,v} := by
    intro w _
    simpa using hall w
  have hc := card_le_card hh
  have hc' := card_insert_le u ({v} : Finset (V n))
  simp only [card_univ, V, Fintype.card_fin, card_singleton] at hc hc'
  omega

lemma leaves_sum (t : ParentVec n) : ∑ o, leaves t o = leafCount t := by
  unfold leaves leafEdge leafCount onLeaf
  rw [sum_comm]
  refine sum_congr rfl fun u _ => ?_
  simp_rw [fun v => adj_comm t v u]
  by_cases h : deg t u = 1
  · simp only [h, and_true, ite_true, sum_edges, Nat.cast_one, mul_one]
  · simp [h]

lemma core_inner_sum (t : ParentVec n) (hn : 0 < n) :
    ∑ o, core t o * inner t o = 2 * (coreCount t : ℚ) - 2 := by
  have he (o : V n) : core t o * inner t o = (deg t o : ℚ) - leaves t o - onLeaf t o := by
    by_cases hd : deg t o = 1
    · have hl : leaves t o = 0 := by
        refine sum_eq_zero fun i _ => ?_
        unfold leafEdge
        split
        · rename_i h
          exact (leaf_no_leaf t hn h.1 hd h.2).elim
        · rfl
      simp [core, hd, hl, onLeaf]
    · have hp := deg_pos t o
      have hh : 2 ≤ deg t o := by omega
      simp [hd, hh, inner, onLeaf, core]
  simp only [he, sum_sub_distrib, sum_deg_q, leaves_sum]
  change 2*((n:ℚ)+1) - leafCount t - leafCount t = _
  linarith [leaf_plus_core t]

lemma one_le_core (t : ParentVec n) (hn : 0 < n) : (1:ℚ) ≤ coreCount t := by
  have hh : (0:ℚ) ≤ ∑ o, core t o * inner t o :=
    sum_nonneg fun o _ => mul_nonneg (by unfold core; split <;> norm_num) (inner_nonneg ..)
  rw [core_inner_sum t hn] at hh
  linarith

/-- A directed credit along an edge between two non-leaves. -/
def ticket (t : ParentVec n) (Q : ℕ) (o u : V n) : ℚ :=
  if deg t o ≤ Q ∧ adj t o u then core t o * core t u else 0

def transfer (t : ParentVec n) (Q : ℕ) (o : V n) : ℚ :=
  ∑ u, (ticket t Q o u - ticket t Q u o)

lemma transfer_sum (t : ParentVec n) (Q : ℕ) :
    ∑ o, transfer t Q o = 0 := by
  simp only [transfer, sum_sub_distrib]
  rw [sum_comm, sub_self]

lemma core_nonneg (t : ParentVec n) (o : V n) : 0 ≤ core t o := by
  unfold core; split <;> norm_num

lemma transfer_lower (t : ParentVec n) (Q : ℕ) (o : V n) :
    -(core t o * inner t o) ≤ transfer t Q o := by
  rw [← inner_sum, mul_sum, ← sum_neg_distrib]
  refine sum_le_sum fun u _ => ?_
  have h : 0 ≤ core t o * core t u := mul_nonneg (core_nonneg ..) (core_nonneg ..)
  unfold ticket
  rw [adj_comm t u o, mul_comm (core t u)]
  by_cases he : adj t o u
  · simp only [he, and_true, ite_true]; split_ifs <;> linarith
  · simp [he]

lemma transfer_low (t : ParentVec n) (Q : ℕ) (o : V n)
    (h : deg t o ≤ Q) (hc : 2 ≤ deg t o)
    (hn : ¬ ∃ u, adj t o u ∧ deg t u ≤ Q) :
    (deg t o : ℚ) = inner t o ∧ transfer t Q o = inner t o := by
  have hu (v : V n) (he : adj t o v) : ¬deg t v ≤ Q := fun hv => hn ⟨v,he,hv⟩
  have heq : (deg t o : ℚ) = inner t o := by
    rw [← mul_one (deg t o : ℚ), ← sum_edges, ← inner_sum]
    refine sum_congr rfl fun v _ => ?_
    split
    · rename_i he
      have hh := hu v he
      simp [core, show 2 ≤ deg t v by omega]
    · rfl
  refine ⟨heq, ?_⟩
  rw [transfer, ← inner_sum]
  refine sum_congr rfl fun v _ => ?_
  rw [ticket, ticket, adj_comm t v o]
  by_cases he : adj t o v
  · simp [he, hu v he, h, core, hc]
  · simp [he]

/-! ## A small bonus on low-degree vertices

Q separates high from low degrees. J is the degree at which a vertex
with at most Q non-leaf neighbors is guaranteed a positive hub drift.
-/

def threshold (m : ℕ) (w : ℚ) : ℚ :=
  (m+1 : ℚ) * (cap m * w + budget m) + 1

structure Scale (m : ℕ) where
  Q : ℕ
  J : ℕ
  Qmin : 8 ≤ Q
  Jmin : Q ≤ J
  Qbig : threshold m 8 ≤ Q
  Jbig : threshold m Q ≤ J

lemma scale_exists (m : ℕ) : Nonempty (Scale m) := by
  obtain ⟨Q,hQ⟩ := exists_nat_gt (max 8 (threshold m 8))
  obtain ⟨J,hJ⟩ := exists_nat_gt (max (Q : ℚ) (threshold m Q))
  refine ⟨⟨Q,J,?_,?_,(le_max_right ..).trans hQ.le,(le_max_right ..).trans hJ.le⟩⟩
  · have h : (8:ℚ) ≤ Q := (le_max_left ..).trans hQ.le
    exact_mod_cast h
  · have h : (Q:ℚ) ≤ J := (le_max_left ..).trans hJ.le
    exact_mod_cast h

lemma threshold_rich (t : ParentVec n) (o : V n) (m : ℕ) (w : ℚ)
    (hi : inner t o ≤ w) (hd : threshold m w ≤ deg t o) : 0 ≤ raw t o m := by
  have hh := mul_le_mul_of_nonneg_left hi (cap_pos m).le
  have he := mul_le_mul_of_nonneg_left ((X_cap t o m).trans hh)
    (show 0 ≤ (m+1:ℚ) by positivity)
  unfold raw
  unfold threshold at hd
  linarith

variable {m : ℕ}

def active (s : Scale m) (t : ParentVec n) (o : V n) : Prop :=
  2 ≤ deg t o ∧ deg t o ≤ s.J ∧ inner t o ≤ s.Q ∧ ∃ y, adj t o y ∧ deg t y ≤ s.Q

def jump (s : Scale m) : ℚ := (s.J : ℚ)^(2*m+1)
def factor (s : Scale m) : ℚ := 1 + (2*s.J+2 : ℚ) * jump s
def epsilon (s : Scale m) : ℚ := 1 / ((6*s.J+2 : ℚ) * factor s ^ s.J)

open scoped Classical in
def bonus (s : Scale m) (t : ParentVec n) (o : V n) : ℚ :=
  if active s t o then epsilon s * factor s ^ deg t o else 0

def good (s : Scale m) (t : ParentVec n) (o : V n) : ℚ := hub t o m + bonus s t o

lemma J_pos (s : Scale m) : (0 : ℚ) < s.J := by
  exact_mod_cast (show 0 < s.J by have := s.Qmin; have := s.Jmin; omega)

lemma jump_pos (s : Scale m) : 0 < jump s := pow_pos (J_pos s) _

lemma factor_ge (s : Scale m) : 1 ≤ factor s := by
  unfold factor
  exact le_add_of_nonneg_right (mul_nonneg (by positivity) (jump_pos s).le)

lemma factor_pos (s : Scale m) : 0 < factor s := zero_lt_one.trans_le (factor_ge s)

lemma epsilon_pos (s : Scale m) : 0 < epsilon s :=
  div_pos zero_lt_one (mul_pos (by positivity) (pow_pos (factor_pos s) _))

lemma epsilon_le (s : Scale m) : epsilon s ≤ 1/2 := by
  have he := one_le_pow₀ (n:=s.J) (factor_ge s)
  have hh := mul_le_mul_of_nonneg_left he (show (0:ℚ) ≤ 6*s.J+2 by positivity)
  unfold epsilon
  exact one_div_le_one_div_of_le (by norm_num) (by linarith [J_pos s])

lemma bonus_nonneg (s : Scale m) (t : ParentVec n) (o : V n) : 0 ≤ bonus s t o := by
  unfold bonus
  split
  · exact (mul_pos (epsilon_pos s) (pow_pos (factor_pos s) _)).le
  · exact le_rfl

lemma bonus_lower (s : Scale m) (t : ParentVec n) (o : V n) (ha : active s t o) :
    epsilon s ≤ bonus s t o := by
  rw [bonus, ite_eq_left ha]
  exact le_mul_of_one_le_right (epsilon_pos s).le (one_le_pow₀ (factor_ge s))

lemma bonus_upper (s : Scale m) (t : ParentVec n) (o : V n) :
    (6*s.J+2 : ℚ) * bonus s t o ≤ 1 := by
  unfold bonus
  split
  · rename_i ha
    have hh := pow_le_pow_right₀ (factor_ge s) ha.2.1
    calc
      _ ≤ (6*s.J+2 : ℚ) * (epsilon s * factor s ^ s.J) :=
        mul_le_mul_of_nonneg_left (mul_le_mul_of_nonneg_left hh (epsilon_pos s).le) (by positivity)
      _ = 1 := by
        have h := factor_pos s
        unfold epsilon
        field_simp
  · simp

lemma bonus_le_half (s : Scale m) (t : ParentVec n) (o : V n) : bonus s t o ≤ 1/2 := by
  linarith [bonus_upper s t o, mul_nonneg (J_pos s).le (bonus_nonneg s t o)]

lemma alternating (t : ParentVec n) (u v : V n) (h : adj t u v) (J k : ℕ)
    (hu : deg t u ≤ J) (hv : deg t v ≤ J) :
    1 ≤ z t k u * (J : ℚ)^k := by
  induction k generalizing u v with
  | zero => simp
  | succ k ih =>
    have he := ih v u (by rw [adj_comm]; exact h) hv hu
    have h₀ := z_from t k (u := v) (v := u) (by rw [adj_comm]; exact h)
    have h₁ : z t k v ≤ z t (k+1) u * J := by
      rw [← out_mul t k v]
      exact mul_le_mul h₀ (by exact_mod_cast hv) (degQ_pos ..).le (z_nonneg ..)
    rw [pow_succ, mul_comm ((J:ℚ)^k), ← mul_assoc]
    exact he.trans (mul_le_mul_of_nonneg_right h₁ (by positivity))

/-- The hub term has spare drift at rich vertices. The bonus supplies
spare drift until a vertex with a low-degree neighbor can become rich. -/
def gain (t : ParentVec n) (k : ℕ) (v : ℚ) (next : V n → ℚ) : ℚ :=
  (∑ x, z t k x * next x) - ((n : ℚ)+3) * v

def bonusGain (s : Scale m) (t : ParentVec n) (o : V n) : ℚ :=
  gain t (2*m+1) (bonus s t o) (fun x => bonus s (extend t x) o.castSucc)

def goodGain (s : Scale m) (t : ParentVec n) (o : V n) : ℚ :=
  gain t (2*m+1) (good s t o) (fun x => good s (extend t x) o.castSucc)

lemma good_gain_eq (s : Scale m) (t : ParentVec n) (o : V n) :
    goodGain s t o = bonusGain s t o +
      ((∑ x, z t (2*m+1) x * hub (extend t x) o.castSucc m) - ((n:ℚ)+3) * hub t o m) := by
  unfold goodGain bonusGain gain good
  simp only [mul_add, sum_add_distrib]
  ring

lemma bonus_self (s : Scale m) (t : ParentVec n) (o : V n) (ha : active s t o)
    (hd : deg t o < s.J) :
    bonus s (extend t o) o.castSucc = bonus s t o * factor s := by
  obtain ⟨y,he,hy⟩ := ha.2.2.2
  have hne : o ≠ y := by rintro rfl; exact no_loop t _ he
  have h : active s (extend t o) o.castSucc := by
    refine ⟨?_, ?_, ?_, y.castSucc, ?_, ?_⟩
    · rw [deg_extend]; exact le_trans ha.1 (Nat.le_add_right ..)
    · simp [deg_extend, hd]
    · simpa [inner_step, leafEdge, no_loop] using ha.2.2.1
    · simpa using he
    · simpa [deg_extend, hne] using hy
  rw [bonus, ite_eq_left h, bonus, ite_eq_left ha, deg_extend, ite_eq_left rfl, pow_succ, mul_assoc]

lemma bonus_stable (s : Scale m) (t : ParentVec n) (o y x : V n) (ha : active s t o)
    (he : adj t o y) (hy : deg t y ≤ s.Q)
    (hx : x ≠ o) (hxy : x ≠ y) (hl : leafEdge t o x = 0) :
    bonus s (extend t x) o.castSucc = bonus s t o := by
  have h : active s (extend t x) o.castSucc := by
    refine ⟨?_, ?_, ?_, y.castSucc, ?_, ?_⟩
    · simpa [deg_extend, hx] using ha.1
    · simpa [deg_extend, hx] using ha.2.1
    · simpa [inner_step, hl] using ha.2.2.1
    · simpa using he
    · simpa [deg_extend, hxy] using hy
  rw [bonus, ite_eq_left h, bonus, ite_eq_left ha]
  simp [deg_extend, hx]

lemma bonus_pointwise (s : Scale m) (t : ParentVec n) (o y x : V n) (ha : active s t o)
    (he : adj t o y) (hy : deg t y ≤ s.Q) (g : ℚ)
    (hg : g = -1 ∨ (g = factor s - 1 ∧ deg t o < s.J)) :
    bonus s t o * (1 + (if x = o then g else 0) - leafEdge t o x -
      (if x = y then 1 else 0)) ≤ bonus s (extend t x) o.castSucc := by
  have hb := bonus_nonneg s t o
  have h₀ := bonus_nonneg s (extend t x) o.castSucc
  have hl := (leaf_bounds t o x).1
  by_cases hx : x = o
  · subst x
    have hne : o ≠ y := by rintro rfl; exact no_loop t _ he
    simp only [ite_true, ite_eq_right hne, sub_zero]
    rcases hg with rfl | ⟨rfl,hd⟩
    · exact le_trans (mul_nonpos_of_nonneg_of_nonpos hb (by linarith)) h₀
    · rw [bonus_self s t o ha hd]
      exact mul_le_mul_of_nonneg_left (by linarith) hb
  rw [ite_eq_right hx, add_zero]
  by_cases hxy : x = y
  · rw [ite_eq_left hxy]
    exact le_trans (mul_nonpos_of_nonneg_of_nonpos hb (by linarith)) h₀
  rw [ite_eq_right hxy, sub_zero]
  by_cases h : leafEdge t o x = 0
  · rw [bonus_stable s t o y x ha he hy hx hxy h, h]; simp
  · have h₁ : leafEdge t o x = 1 := by
      unfold leafEdge at h ⊢
      split
      · rfl
      · rename_i hn
        exact (h (ite_eq_right hn)).elim
    rw [h₁, sub_self, mul_zero]; exact h₀

lemma bonus_estimate (s : Scale m) (t : ParentVec n) (o : V n) (ha : active s t o)
    (g : ℚ) (hg : g = -1 ∨ (g = factor s - 1 ∧ deg t o < s.J)) :
    bonus s t o * (z t (2*m+1) o * g - 2*s.J - 1) ≤ bonusGain s t o := by
  obtain ⟨y,he,hy⟩ := ha.2.2.2
  have hh := sum_le_sum (s := univ) fun x _ =>
    mul_le_mul_of_nonneg_left (bonus_pointwise s t o y x ha he hy g hg) (z_nonneg t (2*m+1) x)
  simp_rw [mul_left_comm (z t (2*m+1) _) (bonus s t o)] at hh
  rw [← mul_sum] at hh
  simp only [mul_sub, mul_add, mul_ite, mul_zero, mul_one, sum_sub_distrib, sum_add_distrib,
    sum_ite_eq', mem_univ, ite_true, z_total] at hh
  have h₁ : (∑ v, z t (2*m+1) v * leafEdge t o v) ≤ (s.J:ℚ) :=
    (leaf_loss ..).trans ((leaves_le ..).trans (by exact_mod_cast ha.2.1))
  have h₂ : z t (2*m+1) y ≤ (s.J:ℚ) := (z_le_deg ..).trans (by exact_mod_cast hy.trans s.Jmin)
  rw [bonusGain, gain, le_sub_iff_add_le]
  apply le_trans _ hh
  linarith [mul_le_mul_of_nonneg_left h₁ (bonus_nonneg s t o),
    mul_le_mul_of_nonneg_left h₂ (bonus_nonneg s t o)]

lemma bonus_low (s : Scale m) (t : ParentVec n) (o : V n) (ha : active s t o)
    (hd : deg t o < s.J) : epsilon s ≤ bonusGain s t o := by
  obtain ⟨y,he,hy⟩ := ha.2.2.2
  have h : 1 ≤ z t (2*m+1) o * jump s := alternating t o y he s.J _ hd.le (hy.trans s.Jmin)
  apply le_trans (bonus_lower s t o ha)
  apply le_trans _ (bonus_estimate s t o ha (factor s - 1) (Or.inr ⟨rfl,hd⟩))
  apply le_mul_of_one_le_right (bonus_nonneg ..)
  unfold factor
  linarith [mul_le_mul_of_nonneg_left h (show (0:ℚ) ≤ 2*s.J+2 by positivity)]

lemma bonus_floor (s : Scale m) (t : ParentVec n) (o : V n) : -1/2 ≤ bonusGain s t o := by
  by_cases ha : active s t o
  · have hz : z t (2*m+1) o ≤ (s.J:ℚ) :=
      (z_le_deg ..).trans (by exact_mod_cast ha.2.1)
    apply le_trans _ (bonus_estimate s t o ha (-1) (Or.inl rfl))
    linarith [bonus_upper s t o, mul_le_mul_of_nonneg_left hz (bonus_nonneg s t o)]
  · unfold bonusGain gain
    have h0 : bonus s t o = 0 := by rw [bonus, ite_eq_right ha]
    rw [h0, mul_zero, sub_zero]
    exact le_trans (by norm_num : (-1:ℚ)/2 ≤ 0) (sum_nonneg fun x _ =>
      mul_nonneg (z_nonneg ..) (bonus_nonneg ..))

lemma gain_rich (s : Scale m) (t : ParentVec n) (o : V n) (h : 0 ≤ raw t o m) :
    epsilon s ≤ goodGain s t o := by
  rw [good_gain_eq]
  linarith [rich_drift t o m h, bonus_floor s t o, epsilon_le s]

lemma gain_active (s : Scale m) (t : ParentVec n) (o : V n) (h : active s t o) :
    epsilon s ≤ goodGain s t o := by
  by_cases hd : deg t o < s.J
  · rw [good_gain_eq]
    linarith [bonus_low s t o h hd, hub_drift t o m]
  · have hj : (s.J : ℚ) ≤ deg t o := by exact_mod_cast le_of_not_gt hd
    exact gain_rich s t o (threshold_rich t o m s.Q h.2.2.1 (s.Jbig.trans hj))

lemma gain_nonneg (s : Scale m) (t : ParentVec n) (o : V n) :
    0 ≤ goodGain s t o := by
  by_cases h : active s t o
  · exact (epsilon_pos s).le.trans (gain_active s t o h)
  · have h₀ : bonus s t o = 0 := by rw [bonus, ite_eq_right h]
    have hb : 0 ≤ bonusGain s t o := by
      rw [bonusGain, gain, h₀, mul_zero, sub_zero]
      exact sum_nonneg fun x _ => mul_nonneg (z_nonneg ..) (bonus_nonneg ..)
    rw [good_gain_eq]
    linarith [hub_drift t o m]

/-- Low vertices without a low neighbor get an edge credit. High vertices
with fewer than eight non-leaf neighbors already have positive hub drift. -/
lemma cover (s : Scale m) (t : ParentVec n) (o : V n) :
    8 * epsilon s * core t o ≤ 8 * goodGain s t o +
      epsilon s * (3 * (core t o * inner t o) + 2 * transfer t s.Q o) := by
  have ht := transfer_lower t s.Q o
  have hn := mul_nonneg (core_nonneg t o) (inner_nonneg t o)
  have h₀ := gain_nonneg s t o
  have h₁ : 0 ≤ 3 * (core t o * inner t o) + 2 * transfer t s.Q o := by linarith
  have h₂ := mul_nonneg (epsilon_pos s).le h₁
  by_cases hc : 2 ≤ deg t o
  · have he : core t o = 1 := by simp [core,hc]
    rw [he, mul_one, one_mul]
    rw [he, one_mul] at ht
    by_cases hr : 0 ≤ raw t o m
    · linarith [gain_rich s t o hr, show core t o = 1 from he,
        mul_nonneg (epsilon_pos s).le (show 0 ≤ 3 * inner t o + 2 * transfer t s.Q o by
          simpa [he] using h₁)]
    by_cases hl : deg t o ≤ s.Q
    · by_cases hy : ∃ y, adj t o y ∧ deg t y ≤ s.Q
      · have ha : active s t o := ⟨hc, hl.trans s.Jmin,
          (inner_le t o).trans (by exact_mod_cast hl), hy⟩
        rw [he, one_mul] at h₂
        linarith [gain_active s t o ha]
      · obtain ⟨hd,ht'⟩ := transfer_low t s.Q o hl hc hy
        have hi : (2:ℚ) ≤ inner t o := by rw [← hd]; exact_mod_cast hc
        have hh : 8 ≤ 3 * inner t o + 2 * transfer t s.Q o := by linarith
        linarith [mul_le_mul_of_nonneg_left hh (epsilon_pos s).le]
    · have hd : (s.Q : ℚ) ≤ deg t o := by exact_mod_cast le_of_not_ge hl
      have hi : 8 ≤ inner t o := by
        by_contra! h
        exact hr (threshold_rich t o m 8 h.le (s.Qbig.trans hd))
      have hh : 8 ≤ 3 * inner t o + 2 * transfer t s.Q o := by linarith
      linarith [mul_le_mul_of_nonneg_left hh (epsilon_pos s).le]
  · have he : core t o = 0 := by simp [core,hc]
    rw [he, mul_zero, zero_mul]
    rw [he, zero_mul] at h₂
    linarith

lemma sum_gain (s : Scale m) (t : ParentVec n) (hn : 0 < n) :
    epsilon s / 4 * (coreCount t : ℚ) ≤ ∑ o, goodGain s t o := by
  have h := sum_le_sum (s := univ) fun o _ => cover s t o
  simp only [← mul_sum, sum_add_distrib, core_sum, core_inner_sum t hn,
    transfer_sum, mul_zero, add_zero] at h
  linarith [epsilon_pos s]

lemma budget_ge (m : ℕ) : 2 ≤ budget m := by
  unfold budget
  exact le_mul_of_one_le_right (by norm_num) (one_le_pow₀ (base_ge m))

lemma raw_le (t : ParentVec n) (o : V n) (m : ℕ) :
    raw t o m ≤ (deg t o : ℚ) - 3 := by
  have h : 2 ≤ X t o m + budget m := by linarith [X_nonneg t o m, budget_ge m]
  have h₁ := mul_le_mul_of_nonneg_left h (show (0:ℚ) ≤ m+1 by positivity)
  unfold raw
  linarith [Nat.cast_nonneg (α:=ℚ) m]

lemma good_leaf (s : Scale m) (t : ParentVec n) (o : V n) (hd : deg t o = 1) :
    good s t o = 0 := by
  have hr := raw_le t o m
  rw [hd, Nat.cast_one] at hr
  have hna : ¬active s t o := by simp [active,hd]
  rw [good, hub, max_eq_right (by linarith), bonus, ite_eq_right hna, zero_add]

lemma good_gap (s : Scale m) (t : ParentVec n) (o : V n) :
    core t o / 2 ≤ (deg t o : ℚ) - 1 - good s t o := by
  by_cases hc : 2 ≤ deg t o
  · have hd : (2:ℚ) ≤ deg t o := by exact_mod_cast hc
    have hh : hub t o m ≤ (deg t o : ℚ) - 2 :=
      max_le (by linarith [raw_le t o m]) (by linarith)
    rw [core, ite_eq_left hc, good]
    linarith [bonus_le_half s t o]
  · have h := deg_pos t o
    have hd : deg t o = 1 := by omega
    rw [core, ite_eq_right hc, good_leaf s t o hd, hd]
    norm_num

lemma loss_bound (s : Scale m) (t : ParentVec n) (o : V n) :
    (deg t o : ℚ) - 1 - good s t o ≤
    ((m:ℚ)+1) * (cap m * (core t o * inner t o) + budget m * core t o) := by
  by_cases hc : 2 ≤ deg t o
  · have hh := mul_le_mul_of_nonneg_left (X_cap t o m) (show (0:ℚ) ≤ m+1 by positivity)
    have h : raw t o m ≤ hub t o m := le_max_left ..
    unfold raw at h
    rw [core, ite_eq_left hc, one_mul, mul_one, good]
    linarith [bonus_nonneg s t o]
  · have hp := deg_pos t o
    have hd : deg t o = 1 := by omega
    rw [core, ite_eq_right hc, good_leaf s t o hd, hd]
    norm_num

/-! ## A power saving for the expected core at odd lengths -/

def defect (s : Scale m) (t : ParentVec n) : ℚ := (n:ℚ)+2 - ∑ o, good s t o

def coeff (m : ℕ) : ℚ := 2 + ((m:ℚ)+1) * (cap m * 2 + budget m)
def delta (s : Scale m) : ℚ := (epsilon s / 4) / coeff m

lemma coeff_ge (m : ℕ) : 2 ≤ coeff m := by
  unfold coeff
  have := cap_pos m
  have := budget_pos m
  exact le_add_of_nonneg_right (by positivity)

lemma delta_bounds (s : Scale m) : 0 < delta s ∧ delta s < 1 := by
  have hc : 0 < coeff m := by linarith [coeff_ge m]
  unfold delta
  exact ⟨div_pos (div_pos (epsilon_pos s) (by norm_num)) hc, (div_lt_one hc).mpr
    (by linarith [epsilon_le s, coeff_ge m])⟩

lemma defect_eq (s : Scale m) (t : ParentVec n) :
    defect s t = 2 + ∑ o, ((deg t o : ℚ) - 1 - good s t o) := by
  unfold defect
  rw [sum_sub_distrib, sum_sub_distrib, sum_deg_q]
  simp [V]
  ring

lemma defect_lower (s : Scale m) (t : ParentVec n) : (coreCount t : ℚ) ≤ 2 * defect s t := by
  have h := sum_le_sum (s := univ) fun o _ => good_gap s t o
  simp only [div_eq_mul_inv, ← sum_mul, core_sum] at h
  rw [defect_eq]
  linarith

lemma defect_size (s : Scale m) (t : ParentVec n) : defect s t ≤ (n:ℚ)+2 := by
  exact sub_le_self _ (sum_nonneg fun o _ => add_nonneg (hub_nonneg ..) (bonus_nonneg ..))

lemma defect_upper (s : Scale m) (t : ParentVec n) (hn : 0 < n) :
    defect s t ≤ coeff m * coreCount t := by
  have hh := sum_le_sum (s := univ) fun o _ => loss_bound s t o
  rw [← mul_sum, sum_add_distrib, ← mul_sum, ← mul_sum, core_sum, core_inner_sum t hn] at hh
  rw [defect_eq, coeff]
  linarith [one_le_core t hn, mul_nonneg (show (0:ℚ) ≤ m+1 by positivity) (cap_pos m).le]

lemma defect_gain (s : Scale m) (t : ParentVec n) (hn : 0 < n) :
    delta s * defect s t ≤ ∑ o, goodGain s t o := by
  apply le_trans _ (sum_gain s t hn)
  apply le_trans (mul_le_mul_of_nonneg_left (defect_upper s t hn) (delta_bounds s).1.le)
  rw [← mul_assoc, delta, div_mul_cancel₀ _ (show coeff m ≠ 0 by linarith [coeff_ge m])]

lemma defect_step (s : Scale m) (t : ParentVec n) (x : V n) :
    defect s (extend t x) = ((n:ℚ)+3) - ∑ o : V n, good s (extend t x) o.castSucc := by
  rw [defect, Fin.sum_univ_castSucc, good_leaf _ _ _ (new_deg t x), add_zero, Nat.cast_succ]
  ring

lemma defect_drift (s : Scale m) (t : ParentVec n) (hn : 0 < n) :
    (∑ x, z t (2*m+1) x * defect s (extend t x)) ≤ ((n:ℚ)+3-delta s) * defect s t := by
  have h := defect_gain s t hn
  simp only [goodGain, gain, sum_sub_distrib, ← mul_sum] at h
  simp only [defect_step, mul_sub, sum_sub_distrib, ← sum_mul, z_total, mul_sum]
  rw [sum_comm]
  unfold defect at *
  linarith

def meanDefect (s : Scale m) (n : ℕ) : ℚ := mean (2*m+1) (defect s (n:=n))

lemma mean_defect_bound (s : Scale m) (n : ℕ) : meanDefect s n ≤ (n:ℚ)+2 := by
  unfold meanDefect mean
  calc
    _ ≤ ∑ t : ParentVec n, walkTreeProb (2*m+1) t * ((n:ℚ)+2) :=
      sum_le_sum fun _ _ => mul_le_mul_of_nonneg_left (defect_size ..) (prob_nonneg ..)
    _ = _ := by rw [← sum_mul, prob_total, one_mul]

lemma mean_defect_step (s : Scale m) (n : ℕ) (hn : 0 < n) :
    ((n:ℚ)+2) * meanDefect s (n+1) ≤ ((n:ℚ)+3-delta s) * meanDefect s n := by
  rw [meanDefect, mean_step, meanDefect, mean, mean, mul_sum]
  refine sum_le_sum fun t _ => ?_
  rw [mul_left_comm]
  exact mul_le_mul_of_nonneg_left (defect_drift s t hn) (prob_nonneg ..)

/-- The expected number of non-leaves, using the original definition of coreCount. -/
def expectCore (k n : ℕ) : ℚ := mean k (fun t : ParentVec n => (coreCount t : ℚ))

lemma expect_core_bound (s : Scale m) (n : ℕ) :
    expectCore (2*m+1) n ≤ 2 * meanDefect s n := by
  rw [expectCore, meanDefect, mean, mean, mul_sum]
  refine sum_le_sum fun t _ => ?_
  rw [mul_left_comm]
  exact mul_le_mul_of_nonneg_left (defect_lower ..) (prob_nonneg ..)

lemma expect_leaf_core (k n : ℕ) :
    expectLeaves k n + expectCore k n = (n:ℚ)+2 := by
  rw [expectLeaves, expectCore, mean, mean, ← sum_add_distrib]
  simp only [← mul_add, leaf_plus_core, ← sum_mul, prob_total, one_mul]

lemma concave_step {x d : ℝ} (hx : 1 ≤ x) (hd : 0 < d) (hd' : d < 1) :
    (x+1-d) * x^(1-d/2) ≤ x * (x+1)^(1-d/2) := by
  have xp : 0 < x := by linarith
  have h1 : 0 ≤ x+1-d := by linarith
  have h := rpow_one_add_le_one_add_mul_self
    (show -1 ≤ 1/x from le_trans (by norm_num : (-1:ℝ) ≤ 0) (by positivity))
    (show 0 ≤ d/2 by linarith) (by linarith)
  have he : (x+1-d) * (1+1/x)^(d/2) ≤ x+1 := by
    apply le_trans (mul_le_mul_of_nonneg_left h h1)
    field_simp
    nlinarith
  rw [show 1+1/x = (x+1)/x by field_simp, Real.div_rpow (by positivity) xp.le,
    ← mul_div_assoc, div_le_iff₀ (by positivity)] at he
  rw [Real.rpow_sub xp, Real.rpow_sub (by positivity), Real.rpow_one, Real.rpow_one,
    ← mul_div_assoc, ← mul_div_assoc, div_le_div_iff₀ (by positivity) (by positivity)]
  linarith [mul_le_mul_of_nonneg_left he xp.le]

lemma mean_defect_power {m : ℕ} (s : Scale m) (n : ℕ) :
    (meanDefect s n : ℝ) ≤ 3 * ((n : ℝ)+2) ^ (1 - (delta s : ℝ)/2) := by
  have h₁ : 0 < (delta s : ℝ) := by exact_mod_cast (delta_bounds s).1
  have h₂ : (delta s : ℝ) < 1 := by exact_mod_cast (delta_bounds s).2
  have hbase (j : ℕ) (hj : j ≤ 1) :
      (meanDefect s j : ℝ) ≤ 3 * ((j : ℝ)+2) ^ (1 - (delta s : ℝ)/2) := by
    have ht : (meanDefect s j : ℝ) ≤ (j:ℝ)+2 := by exact_mod_cast mean_defect_bound s j
    have hl : (j:ℝ) ≤ 1 := by exact_mod_cast hj
    have hr := Real.one_le_rpow (show 1 ≤ (j:ℝ)+2 by linarith [Nat.cast_nonneg (α:=ℝ) j])
      (show 0 ≤ 1 - (delta s : ℝ)/2 by linarith)
    linarith
  induction n with
  | zero => exact hbase _ (by norm_num)
  | succ n ih =>
    by_cases hn : 0 < n
    · have hx : 1 ≤ (n:ℝ)+2 := by linarith [Nat.cast_nonneg (α:=ℝ) n]
      have hs : ((n:ℝ)+2) * (meanDefect s (n+1) : ℝ) ≤
          ((n:ℝ)+3-(delta s : ℝ)) * (meanDefect s n : ℝ) := by
        exact_mod_cast mean_defect_step s n hn
      apply le_of_mul_le_mul_left _ (show (0:ℝ)<n+2 by positivity)
      apply hs.trans
      apply le_trans (mul_le_mul_of_nonneg_left ih (by linarith))
      rw [Nat.cast_succ, show (n:ℝ)+1+2 = (n:ℝ)+2+1 by ring]
      linarith [concave_step hx h₁ h₂]
    · exact hbase _ (by omega)

/-- At every odd length, a power saving on the expected number of non-leaves. -/
theorem odd_walk_core_bound (m : ℕ) :
    ∃ δ : ℝ, 0 < δ ∧ δ < 1 ∧ ∀ n : ℕ,
      (expectCore (2*m+1) n : ℝ) ≤ 6 * ((n : ℝ)+2) ^ (1 - δ) := by
  obtain ⟨s⟩ := scale_exists m
  have h₁ : 0 < (delta s : ℝ) := by exact_mod_cast (delta_bounds s).1
  have h₂ : (delta s : ℝ) < 1 := by exact_mod_cast (delta_bounds s).2
  refine ⟨(delta s : ℝ)/2, by linarith, by linarith, fun n => ?_⟩
  have hh : (expectCore (2*m+1) n : ℝ) ≤ 2 * (meanDefect s n : ℝ) := by
    exact_mod_cast expect_core_bound s n
  linarith [mean_defect_power s n]

open Filter Topology

lemma size_at_top : Tendsto (fun n : ℕ => (n:ℝ)+2) atTop atTop :=
  tendsto_atTop_mono (fun n => le_add_of_nonneg_right (by norm_num : (0:ℝ) ≤ 2))
    tendsto_natCast_atTop_atTop

lemma core_ratio (m : ℕ) :
    Tendsto (fun n : ℕ => (expectCore (2*m+1) n : ℝ) / (n+2 : ℝ)) atTop (𝓝 0) := by
  obtain ⟨d,hd,_,hh⟩ := odd_walk_core_bound m
  have ht := ((tendsto_rpow_neg_atTop hd).comp size_at_top).const_mul 6
  rw [mul_zero] at ht
  refine tendsto_of_tendsto_of_tendsto_of_le_of_le tendsto_const_nhds ht ?_ ?_
  · intro n
    apply div_nonneg _ (by positivity)
    have h₀ : 0 ≤ expectCore (2*m+1) n :=
      sum_nonneg fun t _ => mul_nonneg (prob_nonneg ..) (Nat.cast_nonneg ..)
    exact Rat.cast_nonneg.mpr h₀
  · intro n
    change _ ≤ 6 * ((n:ℝ)+2)^(-d)
    rw [div_le_iff₀ (by positivity)]
    apply (hh n).trans
    rw [sub_eq_neg_add, Real.rpow_add (by positivity), Real.rpow_one, mul_assoc]

lemma leaf_ratio (m : ℕ) :
    Tendsto (fun n : ℕ => (expectLeaves (2*m+1) n : ℝ) / (n+2 : ℝ)) atTop (𝓝 1) := by
  have h := (core_ratio m).const_sub 1
  rw [sub_zero] at h
  apply h.congr'
  apply Eventually.of_forall
  intro n
  have hh : (expectLeaves (2*m+1) n : ℝ) + (expectCore (2*m+1) n : ℝ) = (n:ℝ)+2 := by
    exact_mod_cast expect_leaf_core (2*m+1) n
  dsimp
  field_simp
  linarith

/-- The expected leaf fraction tends to one exactly at the odd lengths. -/
theorem leaf_density_iff_odd (k : ℕ) :
    Tendsto (fun n : ℕ => (expectLeaves k n : ℝ) / (n+2 : ℝ)) atTop (𝓝 1) ↔ Odd k := by
  constructor
  · intro h
    by_contra hk
    obtain ⟨m,hm⟩ := Nat.not_odd_iff_even.mp hk
    rw [← two_mul] at hm
    subst k
    have hh := h.eventually_const_lt (by norm_num : (7:ℝ)/8 < 1)
    obtain ⟨n,hn,hv⟩ := (hh.and (eventually_ge_atTop 8)).exists
    rw [lt_div_iff₀ (by positivity)] at hn
    have hs : Real.sqrt 3 - 1 ≤ 3/4 := by
      nlinarith [Real.sq_sqrt (by norm_num : (0:ℝ) ≤ 3)]
    have hv' : (8:ℝ) ≤ n := by exact_mod_cast hv
    linarith [even_walk_leaf_bound m n, mul_le_mul_of_nonneg_right hs
      (show 0 ≤ (n:ℝ)+2 by positivity)]
  · rintro ⟨m,rfl⟩
    exact leaf_ratio m

#print axioms odd_walk_linear_hub
#print axioms odd_walk_11_linear_hub
#print axioms even_walk_power_bound
#print axioms linear_hub_iff_odd
#print axioms even_walk_leaf_bound
#print axioms odd_walk_core_bound
#print axioms leaf_density_iff_odd

end
end FriendTreeQ8Odd11
