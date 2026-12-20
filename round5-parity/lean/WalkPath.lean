import WalkParity

/-!
# Almost-sure parity laws for random walk attachment

The probability space is constructed here using only the exact history
probabilities of WalkParity. See `walk_parity` for the two classifications
and `ae_odd_unit_mass` for convergence of the whole degree profile.
-/

open scoped BigOperators ENNReal Topology
open Finset FriendTree MeasureTheory Filter

namespace FriendTreeQ8Odd11
noncomputable section
variable {n : ℕ}

/-! ## The infinite growth process

A path specifies each new parent in order. Its law is specified on every
finite cylinder. We construct such a probability measure explicitly by
successively subdividing [0,1) into half-open intervals.
-/

abbrev Path := (n : ℕ) → V n
def hist (n : ℕ) (ω : Path) : ParentVec n := fun j => ω j.val

@[simp] lemma hist_init (n : ℕ) (ω : Path) :
    initVec (hist (n+1) ω) = hist n ω := rfl

lemma hist_measurable (n : ℕ) : Measurable (hist n) :=
  Measurable.of_eval fun j => measurable_pi_apply j.val

def IsWalkLaw (k : ℕ) (μ : Measure Path) : Prop :=
  ∀ (n : ℕ) (t : ParentVec n), μ.real {ω | hist n ω = t} = (walkTreeProb k t : ℝ)

def lower {j : ℕ} (w : Fin j → ℝ) (x : Fin j) : ℝ :=
  ∑ y, if y < x then w y else 0
def cell {j : ℕ} (w : Fin j → ℝ) (x : Fin j) : Set ℝ :=
  Set.Ico (lower w x) (lower w x + w x)

lemma cell_order {j : ℕ} (w : Fin j → ℝ) (hw : ∀ x, 0 ≤ w x) {x y : Fin j}
    (h : x < y) : lower w x + w x ≤ lower w y := by
  have he : ∑ z, (if z = x then w z else 0) = w x := by simp
  unfold lower
  rw [← he, ← sum_add_distrib]
  refine sum_le_sum fun z _ => ?_
  rcases lt_trichotomy z x with hz | rfl | hz
  · simp [hz, hz.ne, hz.trans h]
  · simp [h]
  · simp only [not_lt.mpr hz.le, hz.ne', ite_false]
    split <;> simp [hw z]

lemma cell_sub {j : ℕ} (w : Fin j → ℝ) (hw : ∀ x, 0 ≤ w x) (x : Fin j) :
    cell w x ⊆ Set.Ico 0 (∑ z, w z) := by
  refine Set.Ico_subset_Ico (sum_nonneg fun i _ => ?_) ?_
  · split; exact hw i; exact le_rfl
  · have he : ∑ z, (if z = x then w z else 0) = w x := by simp
    unfold lower
    rw [← he, ← sum_add_distrib]
    refine sum_le_sum fun z _ => ?_
    by_cases h : z = x
    · subst z; simp
    · rw [ite_eq_right h, add_zero]
      split; exact le_rfl; exact hw z

lemma cell_exists {j : ℕ} (w : Fin j → ℝ) {u : ℝ}
    (hu : u ∈ Set.Ico 0 (∑ z, w z)) : ∃ x, u ∈ cell w x := by
  induction j with
  | zero => simp at hu
  | succ j ih =>
    rw [Fin.sum_univ_castSucc] at hu
    by_cases h : u < ∑ z : Fin j, w z.castSucc
    · obtain ⟨x,hx⟩ := ih (fun z => w z.castSucc) ⟨hu.1,h⟩
      have he : lower w x.castSucc = lower (fun z => w z.castSucc) x := by
        rw [lower, Fin.sum_univ_castSucc, lower]
        simp [not_lt.mpr (Fin.le_last _)]
      exact ⟨x.castSucc, by simpa only [cell, he] using hx⟩
    · have he : lower w (Fin.last j) = ∑ z : Fin j, w z.castSucc := by
        rw [lower, Fin.sum_univ_castSucc]
        simp
      refine ⟨Fin.last j, ?_⟩
      rw [cell, he]
      exact ⟨le_of_not_gt h, hu.2⟩

lemma cell_unique {j : ℕ} (w : Fin j → ℝ) (hw : ∀ x, 0 ≤ w x) {x y : Fin j}
    {u : ℝ} (hx : u ∈ cell w x) (hy : u ∈ cell w y) : x = y := by
  rcases lt_trichotomy x y with h | h | h
  · exact (not_lt.mpr ((cell_order w hw h).trans hy.1) hx.2).elim
  · exact h
  · exact (not_lt.mpr ((cell_order w hw h).trans hx.1) hy.2).elim

def widths (k : ℕ) (t : ParentVec n) (x : V n) : ℝ := (walkTreeProb k (extend t x) : ℝ)

lemma widths_nonneg (k : ℕ) (t : ParentVec n) (x : V n) : 0 ≤ widths k t x :=
  Rat.cast_nonneg.mpr (prob_nonneg ..)

lemma sum_widths (k : ℕ) (t : ParentVec n) :
    ∑ x, widths k t x = (walkTreeProb k t : ℝ) := by
  unfold widths
  norm_cast
  simp only [walkTreeProb, init_extend, last_extend, ← mul_sum, weight_sum, mul_one]

def offset (k : ℕ) : ∀ {n : ℕ}, ParentVec n → ℝ
  | 0, _ => 0
  | _+1, t => offset k (initVec t) + lower (widths k (initVec t)) (lastParent t)

def interval (k : ℕ) (t : ParentVec n) : Set ℝ :=
  Set.Ico (offset k t) (offset k t + (walkTreeProb k t : ℝ))

lemma cell_shift (k : ℕ) (t : ParentVec n) (x : V n) (u : ℝ) :
    u ∈ interval k (extend t x) ↔ u - offset k t ∈ cell (widths k t) x := by
  rw [interval, cell, offset, init_extend, last_extend, Set.mem_Ico, Set.mem_Ico, widths]
  constructor <;> rintro ⟨h₀,h₁⟩ <;> constructor <;> linarith

lemma interval_init (k : ℕ) (t : ParentVec (n+1)) :
    interval k t ⊆ interval k (initVec t) := by
  obtain ⟨⟨p,x⟩,rfl⟩ := (splitHist n).symm.surjective t
  change interval k (extend p x) ⊆ interval k (initVec (extend p x))
  rw [init_extend]
  intro u hu
  have h := cell_sub _ (widths_nonneg k p) x ((cell_shift k p x u).mp hu)
  rw [sum_widths, Set.mem_Ico] at h
  rw [interval, Set.mem_Ico]
  constructor <;> linarith [h.1,h.2]

lemma interval_sub (k : ℕ) (t : ParentVec n) : interval k t ⊆ Set.Ico 0 1 := by
  induction n with
  | zero => simp [interval, offset, walkTreeProb]
  | succ n ih => exact (interval_init k t).trans (ih _)

lemma interval_exists (k n : ℕ) {u : ℝ} (h : u ∈ Set.Ico 0 1) :
    ∃ t : ParentVec n, u ∈ interval k t := by
  induction n with
  | zero => exact ⟨star 0, by simpa [interval, offset, walkTreeProb] using h⟩
  | succ n ih =>
    obtain ⟨t,ht⟩ := ih
    have hh : u - offset k t ∈ Set.Ico 0 (∑ x, widths k t x) := by
      rw [sum_widths, Set.mem_Ico]
      rw [interval, Set.mem_Ico] at ht
      constructor <;> linarith [ht.1,ht.2]
    obtain ⟨x,hx⟩ := cell_exists _ hh
    exact ⟨extend t x, (cell_shift ..).mpr hx⟩

lemma interval_unique (k : ℕ) {u : ℝ} {t p : ParentVec n}
    (ht : u ∈ interval k t) (hp : u ∈ interval k p) : t = p := by
  induction n with
  | zero => funext i; exact Fin.elim0 i
  | succ n ih =>
    obtain ⟨⟨t,x⟩,rfl⟩ := (splitHist n).symm.surjective t
    obtain ⟨⟨p,y⟩,rfl⟩ := (splitHist n).symm.surjective p
    change u ∈ interval k (extend t x) at ht
    change u ∈ interval k (extend p y) at hp
    have he := ih (interval_init _ _ ht) (interval_init _ _ hp)
    rw [init_extend, init_extend] at he
    subst p
    have hx := cell_unique _ (widths_nonneg k t) ((cell_shift ..).mp ht) ((cell_shift ..).mp hp)
    subst y
    rfl

open scoped Classical in
def readHist (k n : ℕ) (u : ℝ) : ParentVec n :=
  if h : u ∈ Set.Ico 0 1 then (interval_exists k n h).choose else star n

lemma read_mem (k n : ℕ) {u : ℝ} (hu : u ∈ Set.Ico 0 1) : u ∈ interval k (readHist k n u) := by
  rw [readHist, dite_eq_left hu]
  exact (interval_exists k n hu).choose_spec

lemma read_init (k n : ℕ) (u : ℝ) : initVec (readHist k (n+1) u) = readHist k n u := by
  by_cases hu : u ∈ Set.Ico 0 1
  · exact interval_unique k (interval_init k _ (read_mem k (n+1) hu)) (read_mem k n hu)
  · simp [readHist, hu, star]

lemma read_fiber (k : ℕ) (t : ParentVec n) :
    {u | readHist k n u = t} ∩ Set.Ico 0 1 = interval k t := by
  ext u
  refine ⟨?_, fun h => ⟨interval_unique k (read_mem k n (interval_sub k t h)) h,
    interval_sub k t h⟩⟩
  rintro ⟨he,hu⟩
  exact (show readHist k n u = t from he) ▸ read_mem k n hu

lemma read_measurable (k n : ℕ) : Measurable (readHist k n) := by
  classical
  intro s _
  have he : readHist k n ⁻¹' s =
      (⋃ t ∈ s, interval k t) ∪ (if star n ∈ s then (Set.Ico 0 1)ᶜ else ∅) := by
    ext u
    simp only [Set.mem_preimage, Set.mem_union, Set.mem_iUnion]
    by_cases hu : u ∈ Set.Ico (0:ℝ) 1
    · have h₀ : u ∉ (if star n ∈ s then (Set.Ico (0:ℝ) 1)ᶜ else ∅) := by
        split <;> simp [hu]
      rw [or_iff_left h₀]
      exact ⟨fun h => ⟨_,h,read_mem k n hu⟩, fun ⟨t,ht,h⟩ =>
        (interval_unique k (read_mem k n hu) h).symm ▸ ht⟩
    · have h₀ (t : ParentVec n) : u ∉ interval k t := fun h => hu (interval_sub k t h)
      rw [readHist, dite_eq_right hu]
      split <;> simp_all
  rw [he]
  refine MeasurableSet.union (MeasurableSet.iUnion fun t =>
    MeasurableSet.iUnion fun _ => measurableSet_Ico) ?_
  split
  · exact measurableSet_Ico.compl
  · exact MeasurableSet.empty

section
def pathOf (k : ℕ) (u : ℝ) : Path := fun j => lastParent (readHist k (j+1) u)

lemma path_measurable (k : ℕ) : Measurable (pathOf k) :=
  Measurable.of_eval fun j =>
    (measurable_of_countable lastParent).comp (read_measurable k (j+1))

lemma hist_path (k n : ℕ) (u : ℝ) : hist n (pathOf k u) = readHist k n u := by
  induction n with
  | zero => funext i; exact Fin.elim0 i
  | succ n ih =>
    apply (splitHist n).injective
    change (initVec (hist (n+1) _), lastParent (hist (n+1) _)) =
      (initVec (readHist k (n+1) u), lastParent (readHist k (n+1) u))
    rw [hist_init, ih, read_init]
    rfl

def walkLaw (k : ℕ) : Measure Path :=
  (volume.restrict (Set.Ico (0:ℝ) 1)).map (pathOf k)

instance walkLaw_probability (k : ℕ) : IsProbabilityMeasure (walkLaw k) where
  measure_univ := by
    rw [walkLaw, Measure.map_apply (path_measurable k) MeasurableSet.univ]
    simp [Real.volume_Ico]

theorem law_correct (k : ℕ) : IsWalkLaw k (walkLaw k) := by
  intro n t
  have hs : MeasurableSet {ω | hist n ω = t} :=
    (hist_measurable n) (measurableSet_singleton t)
  rw [measureReal_def, walkLaw, Measure.map_apply (path_measurable k) hs,
    Measure.restrict_apply ((path_measurable k) hs)]
  have he : pathOf k ⁻¹' {ω | hist n ω = t} = {u | readHist k n u = t} := by
    ext u
    simp [hist_path]
  rw [he, read_fiber, interval, Real.volume_Ico, add_sub_cancel_left,
    ENNReal.toReal_ofReal (Rat.cast_nonneg.mpr (prob_nonneg ..))]

/-! ## From the finite drift inequalities to supermartingales -/

def past : Filtration ℕ (inferInstance : MeasurableSpace Path) where
  seq n := MeasurableSpace.comap (hist n) inferInstance
  mono' := by
    apply monotone_nat_of_le_succ
    intro n s hs
    obtain ⟨S,hS,rfl⟩ := MeasurableSpace.measurableSet_comap.mp hs
    exact MeasurableSpace.measurableSet_comap.mpr
      ⟨initVec ⁻¹' S, measurable_of_countable initVec hS, rfl⟩
  le' n s hs := by
    obtain ⟨S,hS,rfl⟩ := MeasurableSpace.measurableSet_comap.mp hs
    exact hist_measurable n hS

lemma obs_measurable (f : ParentVec n → ℝ) :
    Measurable[past n] (fun ω => f (hist n ω)) :=
  (measurable_of_countable f).comp (Measurable.of_comap_le le_rfl)

lemma obs_integrable (μ : Measure Path) [IsProbabilityMeasure μ] (f : ParentVec n → ℝ) :
    Integrable (fun ω => f (hist n ω)) μ := by
  have h : Integrable f (μ.map (hist n)) := Integrable.of_finite
  exact h.comp_measurable (hist_measurable n)

variable {k : ℕ} {μ : Measure Path} [IsProbabilityMeasure μ]

lemma integral_obs (hμ : IsWalkLaw k μ) (f : ParentVec n → ℝ) :
    (∫ ω, f (hist n ω) ∂μ) = ∑ t, (walkTreeProb k t : ℝ) * f t := by
  rw [← integral_map (hist_measurable n).aemeasurable (measurable_of_countable f).aestronglyMeasurable,
    integral_fintype (Integrable.of_finite)]
  refine sum_congr rfl fun t _ => ?_
  have he : (μ.map (hist n)).real {t} = (walkTreeProb k t : ℝ) := by
    rw [measureReal_def, Measure.map_apply (hist_measurable n) (measurableSet_singleton t)]
    exact hμ n t
  rw [he, smul_eq_mul]

lemma set_integral_obs (hμ : IsWalkLaw k μ) (f : ParentVec n → ℝ)
    (S : Set (ParentVec n)) (hS : MeasurableSet S) : ∫ ω in hist n ⁻¹' S, f (hist n ω) ∂μ =
      ∑ t, (walkTreeProb k t : ℝ) * S.indicator f t := by
  rw [← integral_indicator (hist_measurable n hS)]
  exact integral_obs hμ (S.indicator f)

end

section
variable {k : ℕ} {μ : Measure Path} [IsProbabilityMeasure μ]

abbrev Score := (n : ℕ) → ParentVec n → ℝ
def DriftBound (k : ℕ) (f : Score) : Prop :=
  ∀ n (t : ParentVec n), (∑ x, (z t k x : ℝ) * f (n+1) (extend t x)) ≤ ((n:ℝ)+2) * f n t

lemma drift_prob {f : Score} (h : DriftBound k f) (t : ParentVec n) :
    (∑ x, (walkWeight k t x : ℝ) * f (n+1) (extend t x)) ≤ f n t := by
  apply le_of_mul_le_mul_left _ (show (0:ℝ) < n+2 by positivity)
  rw [mul_sum]
  have he (x : V n) : ((n:ℝ)+2) * (walkWeight k t x : ℝ) = (z t k x : ℝ) := by
    exact_mod_cast z_weight t k x
  simp only [← mul_assoc, he]
  exact h n t

lemma sum_hist_real (f : ParentVec (n+1) → ℝ) :
    ∑ t, f t = ∑ t : ParentVec n, ∑ x : V n, f (extend t x) := by
  rw [← Fintype.sum_prod_type' (fun t x => f (extend t x))]
  exact (Equiv.sum_comp (splitHist n).symm f).symm

lemma drift_super (hμ : IsWalkLaw k μ) {f : Score} (h : DriftBound k f) :
    Supermartingale (fun n ω => f n (hist n ω)) past μ := by
  apply supermartingale_of_setIntegral_succ_le (fun n => (obs_measurable (f n)).stronglyMeasurable)
    (fun n => obs_integrable μ (f n))
  intro n s hs
  obtain ⟨S,hS,rfl⟩ := MeasurableSpace.measurableSet_comap.mp hs
  rw [set_integral_obs hμ (f n) S hS]
  change (∫ ω in hist (n+1) ⁻¹' (initVec ⁻¹' S), f (n+1) (hist (n+1) ω) ∂μ) ≤ _
  rw [set_integral_obs hμ (f (n+1)) _ (measurable_of_countable initVec hS), sum_hist_real]
  refine sum_le_sum fun t _ => ?_
  by_cases ht : t ∈ S
  · simp only [Set.indicator, Set.mem_preimage, init_extend, ht, ite_true, walkTreeProb,
      last_extend, Rat.cast_mul, mul_assoc, ← mul_sum]
    exact mul_le_mul_of_nonneg_left (drift_prob h t) (Rat.cast_nonneg.mpr (prob_nonneg ..))
  · simp [Set.indicator, ht]

lemma drift_converges (hμ : IsWalkLaw k μ) {f : Score} (h : DriftBound k f)
    (hn : ∀ n t, 0 ≤ f n t) :
    ∀ᵐ ω ∂μ, ∃ c : ℝ, Tendsto (fun n => f n (hist n ω)) atTop (𝓝 c) := by
  have hs := drift_super hμ h
  have hb (n : ℕ) : eLpNorm (-(fun i ω => f i (hist i ω)) n) 1 μ ≤
      ENNReal.ofReal (∫ ω, f 0 (hist 0 ω) ∂μ) := by
    have hh := hs.setIntegral_le (Nat.zero_le n) MeasurableSet.univ
    simp only [setIntegral_univ] at hh
    rw [eLpNorm_neg, eLpNorm_one_eq_lintegral_enorm (hs.integrable n).aestronglyMeasurable]
    apply le_trans _ (ENNReal.ofReal_le_ofReal hh)
    rw [ofReal_integral_eq_lintegral_ofReal (hs.integrable n)
      (Eventually.of_forall fun _ => hn _ _)]
    exact le_of_eq (lintegral_congr fun ω => Real.enorm_of_nonneg (hn n (hist n ω)))
  have he := hs.neg.exists_ae_tendsto_of_bdd hb
  filter_upwards [he] with ω hω
  obtain ⟨c,hc⟩ := hω
  exact ⟨-c, by simpa using hc.neg⟩

end

section
variable {k : ℕ} {μ : Measure Path} [IsProbabilityMeasure μ]

lemma real_total (t : ParentVec n) (k : ℕ) : ∑ x, (z t k x : ℝ) = (n:ℝ)+2 := by
  exact_mod_cast z_total t k

lemma cast_drift (t : ParentVec n) (k : ℕ) (f : V n → ℚ) (a b : ℚ)
    (h : ∑ x, z t k x * f x ≤ a*b) :
    ∑ x, (z t k x : ℝ) * (f x : ℝ) ≤ (a : ℝ) * (b : ℝ) := by
  exact_mod_cast h

lemma normalize_drift (t : ParentVec n) (k : ℕ) (f : V n → ℝ) {a b c d : ℝ}
    (ha : (∑ x, (z t k x : ℝ) * f x) ≤ a*b) (hb : 0 ≤ b)
    (hc : 0 < c) (hd : 0 < d) (he : a*c ≤ ((n:ℝ)+2)*d) :
    (∑ x, (z t k x : ℝ) * (f x / d)) ≤ ((n:ℝ)+2) * (b / c) := by
  simp only [← mul_div_assoc, ← Finset.sum_div]
  rw [div_le_div_iff₀ hd hc]
  linarith [mul_le_mul_of_nonneg_right ha hc.le, mul_le_mul_of_nonneg_right he hb]

def sqProcess (m : ℕ) : Score := fun n t =>
  (totalSq t m : ℝ) / ((n:ℝ)+2) ^ (2 * (expo m : ℝ))

lemma total_sq_pos (t : ParentVec n) (m : ℕ) : 0 ≤ (totalSq t m : ℝ) :=
  Rat.cast_nonneg.mpr (le_trans (sq_nonneg _) (max_sq_le ..))

lemma sq_process_drift (m : ℕ) : DriftBound (2*m) (sqProcess m) := by
  intro n t
  have h₀ := totalSq_drift t m
  simp only [mul_sub, sum_sub_distrib, ← sum_mul, z_total] at h₀
  have hh : (∑ x, z t (2*m) x * totalSq (extend t x) m) ≤
      ((n:ℚ)+2+2*expo m) * totalSq t m := by linarith
  have he := cast_drift t (2*m) (fun x => totalSq (extend t x) m) _ _ hh
  push_cast at he
  apply normalize_drift _ _ _ he (total_sq_pos t m) (by positivity) (by positivity)
  rw [Nat.cast_succ, show (n:ℝ)+1+2 = (n:ℝ)+2+1 by ring]
  exact bernoulli_step (by linarith [(expo_real m).1]) (by positivity)

def defectProcess {m : ℕ} (s : Scale m) : Score := fun n t =>
  if n = 0 then 3 else (defect s t : ℝ) / ((n:ℝ)+2) ^ (1 - (delta s : ℝ)/2)

lemma defect_pos {m : ℕ} (s : Scale m) (t : ParentVec n) : 0 ≤ (defect s t : ℝ) := by
  apply Rat.cast_nonneg.mpr
  linarith [defect_lower s t, Nat.cast_nonneg (α:=ℚ) (coreCount t)]

lemma real_delta {m : ℕ} (s : Scale m) : 0 < (delta s : ℝ) ∧ (delta s : ℝ) < 1 := by
  exact_mod_cast delta_bounds s

lemma defect_process_drift {m : ℕ} (s : Scale m) :
    DriftBound (2*m+1) (defectProcess s) := by
  intro n t
  simp only [defectProcess, Nat.succ_ne_zero, ite_false]
  by_cases hn : n = 0
  · subst n
    rw [ite_eq_left rfl, ← real_total t (2*m+1), sum_mul]
    refine sum_le_sum fun x _ => mul_le_mul_of_nonneg_left ?_ (Rat.cast_nonneg.mpr (z_nonneg ..))
    rw [div_le_iff₀ (by positivity)]
    have hh : (defect s (extend t x) : ℝ) ≤ ((0+1:ℕ):ℝ)+2 := by exact_mod_cast defect_size s (extend t x)
    have h₁ := Real.one_le_rpow (by norm_num : 1 ≤ ((0+1:ℕ):ℝ)+2)
      (show 0 ≤ 1 - (delta s : ℝ)/2 by linarith [(real_delta s).2])
    norm_num at hh h₁ ⊢
    linarith
  rw [ite_eq_right hn]
  have hh := cast_drift t (2*m+1) (fun x => defect s (extend t x)) _ _
    (defect_drift s t (Nat.pos_of_ne_zero hn))
  push_cast at hh
  apply normalize_drift _ _ _ hh (defect_pos s t) (by positivity) (by positivity)
  rw [Nat.cast_succ, show (n:ℝ)+1+2 = (n:ℝ)+2+1 by ring, show (n:ℝ)+3 = (n:ℝ)+2+1 by ring]
  exact concave_step (by linarith [Nat.cast_nonneg (α:=ℝ) n]) (real_delta s).1 (real_delta s).2

def maximum (n : ℕ) (ω : Path) : ℝ := maxDeg (hist n ω)
def nonleaves (n : ℕ) (ω : Path) : ℝ := coreCount (hist n ω)
def leafNumber (n : ℕ) (ω : Path) : ℝ := leafCount (hist n ω)

/-- A uniform power bound over all sufficiently large times at even lengths. -/
theorem ae_even_max_power (m : ℕ) (hμ : IsWalkLaw (2*m) μ) :
    ∀ᵐ ω ∂μ, ∃ C : ℝ, 0 < C ∧ ∀ᶠ n : ℕ in atTop,
      maximum n ω ≤ C * ((n:ℝ)+2)^(1-(1/3:ℝ)^m/12) := by
  have hn (n : ℕ) (t : ParentVec n) : 0 ≤ sqProcess m n t :=
    div_nonneg (total_sq_pos ..) (by positivity)
  filter_upwards [drift_converges hμ (sq_process_drift m) hn] with ω hω
  obtain ⟨c,hc⟩ := hω
  have hp : 0 ≤ c := ge_of_tendsto hc (Eventually.of_forall fun _ => hn _ _)
  refine ⟨c+1, by linarith, ?_⟩
  filter_upwards [hc.eventually_lt_const (show c < c+1 by linarith)] with n hh
  have hx : (expo m : ℝ) = 1 - (1/3 : ℝ)^m/12 := by
    unfold expo tilt
    push_cast
    ring
  rw [← hx]
  rw [sqProcess, div_lt_iff₀ (by positivity), two_mul (expo m : ℝ),
    Real.rpow_add (by positivity)] at hh
  have hl : maximum n ω ^ 2 ≤ (totalSq (hist n ω) m : ℝ) := by
    unfold maximum
    exact_mod_cast max_sq_le (hist n ω) m
  have hpow := Real.rpow_pos_of_pos (show (0:ℝ) < n+2 by positivity) (expo m : ℝ)
  have hu : c+1 ≤ (c+1)^2 := by nlinarith
  have hv := mul_le_mul_of_nonneg_right hu (mul_self_nonneg (((n:ℝ)+2)^(expo m : ℝ)))
  have hw : 0 ≤ (c+1) * ((n:ℝ)+2)^(expo m : ℝ) := by positivity
  nlinarith [hl.trans hh.le]

/-- At odd lengths the core has polynomially sublinear size almost surely. -/
theorem ae_odd_core_power (m : ℕ) (hμ : IsWalkLaw (2*m+1) μ) :
    ∃ d : ℝ, 0 < d ∧ d < 1 ∧ ∀ᵐ ω ∂μ, ∃ C : ℝ, 0 < C ∧
      ∀ᶠ n : ℕ in atTop, nonleaves n ω ≤ C * ((n:ℝ)+2)^(1-d) := by
  obtain ⟨s⟩ := scale_exists m
  have hn (n : ℕ) (t : ParentVec n) : 0 ≤ defectProcess s n t := by
    unfold defectProcess
    split
    · norm_num
    · exact div_nonneg (defect_pos ..) (by positivity)
  refine ⟨(delta s : ℝ)/2, by linarith [(real_delta s).1], by linarith [(real_delta s).2], ?_⟩
  filter_upwards [drift_converges hμ (defect_process_drift s) hn] with ω hω
  obtain ⟨c,hc⟩ := hω
  have hp : 0 ≤ c := ge_of_tendsto hc (Eventually.of_forall fun _ => hn _ _)
  refine ⟨2*(c+1), by linarith, ?_⟩
  filter_upwards [hc.eventually_lt_const (show c < c+1 by linarith), eventually_gt_atTop 0]
    with n hh h₀
  rw [defectProcess, ite_eq_right h₀.ne', div_lt_iff₀ (by positivity)] at hh
  have he : nonleaves n ω ≤ 2 * (defect s (hist n ω) : ℝ) := by
    unfold nonleaves
    exact_mod_cast defect_lower s (hist n ω)
  linarith

end

section
variable {k : ℕ} {μ : Measure Path} [IsProbabilityMeasure μ]

lemma power_ratio_zero {u : ℕ → ℝ} (hn : ∀ n, 0 ≤ u n) {d : ℝ} (hd : 0 < d) {C : ℝ}
    (h : ∀ᶠ n : ℕ in atTop, u n ≤ C * ((n:ℝ)+2)^(1-d)) :
    Tendsto (fun n : ℕ => u n / ((n:ℝ)+2)) atTop (𝓝 0) := by
  have ht := ((tendsto_rpow_neg_atTop hd).comp size_at_top).const_mul C
  rw [mul_zero] at ht
  apply tendsto_of_tendsto_of_tendsto_of_le_of_le' tendsto_const_nhds ht
  · exact Eventually.of_forall fun n => div_nonneg (hn n) (by positivity)
  · filter_upwards [h] with n hh
    change _ ≤ C * ((n:ℝ)+2)^(-d)
    rw [div_le_iff₀ (by positivity)]
    apply hh.trans
    rw [sub_eq_neg_add, Real.rpow_add (by positivity), Real.rpow_one, mul_assoc]

theorem ae_even_max_zero (m : ℕ) (hμ : IsWalkLaw (2*m) μ) :
    ∀ᵐ ω ∂μ, Tendsto (fun n => maximum n ω / ((n:ℝ)+2)) atTop (𝓝 0) := by
  filter_upwards [ae_even_max_power m hμ] with ω hω
  obtain ⟨C,_,hC⟩ := hω
  exact power_ratio_zero (fun n => Nat.cast_nonneg _) (by positivity) hC

theorem ae_odd_core_zero (m : ℕ) (hμ : IsWalkLaw (2*m+1) μ) :
    ∀ᵐ ω ∂μ, Tendsto (fun n => nonleaves n ω / ((n:ℝ)+2)) atTop (𝓝 0) := by
  obtain ⟨d,hd,_,h⟩ := ae_odd_core_power m hμ
  filter_upwards [h] with ω hω
  obtain ⟨C,_,hC⟩ := hω
  exact power_ratio_zero (fun n => Nat.cast_nonneg _) hd hC

lemma leaf_core_total (n : ℕ) (ω : Path) : leafNumber n ω + nonleaves n ω = (n:ℝ)+2 := by
  unfold leafNumber nonleaves
  exact_mod_cast leaf_plus_core (hist n ω)

theorem ae_odd_leaf_one (m : ℕ) (hμ : IsWalkLaw (2*m+1) μ) :
    ∀ᵐ ω ∂μ, Tendsto (fun n => leafNumber n ω / ((n:ℝ)+2)) atTop (𝓝 1) := by
  filter_upwards [ae_odd_core_zero m hμ] with ω hω
  have h := hω.const_sub 1
  rw [sub_zero] at h
  apply h.congr'
  apply Eventually.of_forall
  intro n
  dsimp
  field_simp
  linarith [leaf_core_total n ω]

/-! ## Almost-sure bounds on the leaf fraction -/

lemma pos_square_step (x y : ℝ) (hl : -1 ≤ y) (hu : y ≤ 1) :
    max (x+y) 0 ^ 2 ≤ max x 0 ^ 2 + 2 * max x 0 * y + 1 := by
  have hy : y^2 ≤ 1 := by nlinarith
  rcases le_total x 0 with h|h
  · rw [max_eq_right h]
    rcases le_total (x+y) 0 with h'|h'
    · rw [max_eq_right h']; norm_num
    · rw [max_eq_left h']; nlinarith
  · rw [max_eq_left h]
    rcases le_total (x+y) 0 with h'|h'
    · rw [max_eq_right h']; nlinarith [sq_nonneg (x+y)]
    · rw [max_eq_left h']; nlinarith

def squareProcess (f : Score) : Score := fun n t =>
  (max (f n t) 0 ^ 2 + 2 * ((n:ℝ)+2)) / ((n:ℝ)+2) ^ (3/2 : ℝ)

lemma square_process_drift {f : Score}
    (hy : ∀ n (t : ParentVec n) x,
      -1 ≤ f (n+1) (extend t x) - f n t ∧ f (n+1) (extend t x) - f n t ≤ 1)
    (hf : ∀ n (t : ParentVec n), 0 < f n t →
      (∑ x, (z t k x : ℝ) * (f (n+1) (extend t x) - f n t)) ≤ 0) :
    DriftBound k (squareProcess f) := by
  intro n t
  let b := max (f n t) 0
  let y (x : V n) := f (n+1) (extend t x) - f n t
  have hd : 2*b * (∑ x, (z t k x : ℝ) * y x) ≤ 0 := by
    by_cases h : 0 < f n t
    · exact mul_nonpos_of_nonneg_of_nonpos (mul_nonneg (by norm_num) (le_max_right ..)) (hf n t h)
    · simp [b, max_eq_right (le_of_not_gt h)]
  have h₁ :
      (∑ x, (z t k x : ℝ) * (max (f (n+1) (extend t x)) 0 ^ 2 + 2 * (((n+1:ℕ):ℝ)+2))) ≤
      ((n : ℝ)+2+3/2) * (b^2 + 2 * ((n:ℝ)+2)) := by
    calc
      _ ≤ ∑ x, (z t k x : ℝ) *
          (b^2 + 2*b*y x + (1 + 2 * (((n+1:ℕ):ℝ)+2))) := by
        refine sum_le_sum fun x _ => mul_le_mul_of_nonneg_left ?_
          (Rat.cast_nonneg.mpr (z_nonneg ..))
        have hh := pos_square_step (f n t) (y x) (hy n t x).1 (hy n t x).2
        rw [show f n t + y x = f (n+1) (extend t x) by unfold y; ring] at hh
        unfold b
        linarith
      _ ≤ _ := by
        simp only [mul_add, sum_add_distrib, ← sum_mul, real_total, Nat.cast_succ]
        simp_rw [mul_left_comm (z t k _ : ℝ) (2*b)]
        rw [← mul_sum]
        linarith [sq_nonneg b]
  apply normalize_drift _ _ _ h₁ (by positivity) (by positivity) (by positivity)
  rw [Nat.cast_succ, show (n:ℝ)+1+2 = (n:ℝ)+2+1 by ring]
  exact bernoulli_step (by norm_num) (by positivity)

lemma square_process_limit (hμ : IsWalkLaw k μ) {f : Score}
    (hd : DriftBound k (squareProcess f)) :
    ∀ᵐ ω ∂μ, Tendsto (fun n : ℕ => max (f n (hist n ω)) 0 / ((n:ℝ)+2)) atTop (𝓝 0) := by
  have hn (n : ℕ) (t : ParentVec n) : 0 ≤ squareProcess f n t := by
    unfold squareProcess
    positivity
  filter_upwards [drift_converges hμ hd hn] with ω hω
  obtain ⟨c,hc⟩ := hω
  have hp : 0 ≤ c := ge_of_tendsto hc (Eventually.of_forall fun _ => hn _ _)
  apply power_ratio_zero (fun _ => le_max_right ..) (show (0:ℝ) < 1/4 by norm_num)
    (C:=c+1)
  filter_upwards [hc.eventually_lt_const (show c < c+1 by linarith)] with n hh
  rw [squareProcess, div_lt_iff₀ (by positivity),
    show (3:ℝ)/2 = (1-1/4)+(1-1/4) by ring, Real.rpow_add (by positivity)] at hh
  have hu : c+1 ≤ (c+1)^2 := by nlinarith
  have hv := mul_le_mul_of_nonneg_right hu (mul_self_nonneg (((n:ℝ)+2)^(1-1/4:ℝ)))
  have hw : 0 ≤ (c+1) * ((n:ℝ)+2)^(1-1/4:ℝ) := by positivity
  nlinarith [Nat.cast_nonneg (α:=ℝ) n]

end

section
variable {k : ℕ} {μ : Measure Path} [IsProbabilityMeasure μ]

def leafError (b a : ℝ) : Score := fun n t => b * ((leafCount t : ℝ) - a*((n:ℝ)+2))

lemma leaf_error_diff (b a : ℝ) (t : ParentVec n) (x : V n) :
    leafError b a (n+1) (extend t x) - leafError b a n t =
      b * (1 - a - (onLeaf t x : ℝ)) := by
  unfold leafError
  rw [leaf_step]
  push_cast
  ring

lemma leaf_error_bounds {b a : ℝ} (hb : b = 1 ∨ b = -1) (ha : 0 ≤ a) (ha' : a ≤ 1)
    (n : ℕ) (t : ParentVec n) (x : V n) :
    -1 ≤ leafError b a (n+1) (extend t x) - leafError b a n t ∧
    leafError b a (n+1) (extend t x) - leafError b a n t ≤ 1 := by
  rw [leaf_error_diff]
  unfold onLeaf
  rcases hb with rfl|rfl <;> split <;> push_cast <;> constructor <;> linarith

lemma leaf_error_drift (b a : ℝ) (t : ParentVec n) (k : ℕ) :
    (∑ x, (z t k x : ℝ) * (leafError b a (n+1) (extend t x) - leafError b a n t)) =
      b * (((n:ℝ)+2)*(1-a) - (promotions t k : ℝ)) := by
  simp_rw [leaf_error_diff, mul_left_comm (z t k _ : ℝ) b]
  rw [← mul_sum]
  simp only [mul_sub, sum_sub_distrib, ← sum_mul, real_total, promotions, Rat.cast_sum,
    Rat.cast_mul]

lemma promotions_upper (t : ParentVec n) (k : ℕ) :
    (promotions t k : ℝ) ≤ (leafCount t : ℝ) := by
  apply Rat.cast_le.mpr
  refine sum_le_sum fun x _ => ?_
  by_cases h : deg t x = 1
  · simpa [onLeaf,h] using z_le_deg t k x
  · simp [onLeaf,h]

lemma leaf_error_upper (m : ℕ) :
    DriftBound (2*m) (squareProcess (leafError 1 (Real.sqrt 3 - 1))) := by
  let a := Real.sqrt 3 - 1
  have ha : 0 < a := by
    unfold a
    nlinarith [Real.sq_sqrt (by norm_num : (0:ℝ) ≤ 3), Real.sqrt_nonneg 3]
  have he : a + a^2/2 = 1 := by
    unfold a
    nlinarith [Real.sq_sqrt (by norm_num : (0:ℝ) ≤ 3)]
  have h₀ : a ≤ 1 := by linarith [sq_nonneg a]
  apply square_process_drift (leaf_error_bounds (Or.inl rfl) ha.le h₀)
  intro n t ht
  rw [leaf_error_drift]
  change 0 < 1 * ((leafCount t : ℝ) - a * ((n:ℝ)+2)) at ht
  rw [one_mul] at ht
  linarith [promotions_lower t m a, mul_pos ha ht, congrArg (fun x : ℝ => x * (n:ℝ)) he,
    sq_nonneg a]

lemma leaf_error_lower (k : ℕ) :
    DriftBound k (squareProcess (leafError (-1) (1/2))) := by
  apply square_process_drift (leaf_error_bounds (Or.inr rfl) (by norm_num) (by norm_num))
  intro n t ht
  rw [leaf_error_drift]
  unfold leafError at ht
  linarith [promotions_upper t k]

theorem ae_even_leaf_upper (m : ℕ) (hμ : IsWalkLaw (2*m) μ) :
    ∀ᵐ ω ∂μ, ∀ ε : ℝ, 0 < ε → ∀ᶠ n : ℕ in atTop,
      leafNumber n ω / ((n:ℝ)+2) < Real.sqrt 3 - 1 + ε := by
  filter_upwards [square_process_limit hμ (leaf_error_upper m)] with ω hω
  intro ε hε
  filter_upwards [hω.eventually_lt_const hε] with n hn
  rw [div_lt_iff₀ (by positivity)] at hn ⊢
  have hh := lt_of_le_of_lt (le_max_left ..) hn
  unfold leafNumber
  unfold leafError at hh
  linarith

theorem ae_leaf_lower (hμ : IsWalkLaw k μ) :
    ∀ᵐ ω ∂μ, ∀ ε : ℝ, 0 < ε → ∀ᶠ n : ℕ in atTop,
      1/2 - ε < leafNumber n ω / ((n:ℝ)+2) := by
  filter_upwards [square_process_limit hμ (leaf_error_lower k)] with ω hω
  intro ε hε
  filter_upwards [hω.eventually_lt_const hε] with n hn
  rw [div_lt_iff₀ (by positivity)] at hn
  rw [lt_div_iff₀ (by positivity)]
  have hh := lt_of_le_of_lt (le_max_left ..) hn
  unfold leafNumber
  unfold leafError at hh
  linarith

theorem ae_leaf_density_iff_odd (hμ : IsWalkLaw k μ) :
    ∀ᵐ ω ∂μ, Tendsto (fun n => leafNumber n ω / ((n:ℝ)+2)) atTop (𝓝 1) ↔ Odd k := by
  rcases Nat.even_or_odd k with ⟨m,hm⟩|⟨m,rfl⟩
  · rw [← two_mul] at hm
    subst k
    filter_upwards [ae_even_leaf_upper m hμ] with ω hω
    rw [iff_false_intro (by rw [Nat.odd_iff]; omega : ¬ Odd (2*m)), iff_false]
    intro h
    have hs : Real.sqrt 3 - 1 ≤ 3/4 := by
      nlinarith [Real.sq_sqrt (by norm_num : (0:ℝ) ≤ 3)]
    obtain ⟨n,hn,hv⟩ := ((hω (1/8) (by norm_num)).and
      (h.eventually_const_lt (by norm_num : (7:ℝ)/8 < 1))).exists
    linarith
  · filter_upwards [ae_odd_leaf_one m hμ] with ω hω
    exact iff_of_true hω ⟨m,rfl⟩

end

section
variable {m : ℕ} {μ : Measure Path} [IsProbabilityMeasure μ]

/-! ## Conservation of the limiting degree shares -/

/-- Pad scores by zero before birth. -/
def padded (n : ℕ) (f : V n → ℚ) (i : ℕ) : ℚ :=
  if h : i < n+2 then f ⟨i,h⟩ else 0

lemma padded_nonneg (f : V n → ℚ) (hf : ∀ x, 0 ≤ f x) (i : ℕ) : 0 ≤ padded n f i := by
  unfold padded
  split
  · exact hf _
  · exact le_rfl

lemma padded_sum (f : V n → ℚ) :
    ∑ i ∈ range (n+2), padded n f i = ∑ x, f x := by
  rw [← Fin.sum_univ_eq_sum_range]
  exact sum_congr rfl fun i _ => by simp [padded, i.isLt]

lemma padded_le (f : V n → ℚ) (hf : ∀ x, 0 ≤ f x) (N : ℕ) :
    ∑ i ∈ range N, padded n f i ≤ ∑ x, f x := by
  rw [← padded_sum]
  rcases le_total N (n+2) with h|h
  · exact sum_le_sum_of_subset_of_nonneg (range_mono h) (fun i _ _ => padded_nonneg f hf i)
  · apply le_of_eq
    symm
    refine sum_subset (range_mono h) fun i _ hi => ?_
    simp only [mem_range] at hi
    exact dite_eq_right hi

def goodAt (s : Scale m) (t : ParentVec n) (i : ℕ) : ℚ := padded n (good s t) i
def share (s : Scale m) (i : ℕ) : Score := fun n t =>
  (goodAt s t i : ℝ) / ((n:ℝ)+2)

lemma good_nonneg (s : Scale m) (t : ParentVec n) (o : V n) : 0 ≤ good s t o :=
  add_nonneg (hub_nonneg ..) (bonus_nonneg ..)

lemma good_sum_le (s : Scale m) (t : ParentVec n) :
    ∑ o, good s t o ≤ (n:ℚ)+2 := by
  have h := defect_lower s t
  unfold defect at h
  linarith [Nat.cast_nonneg (α:=ℚ) (coreCount t)]

lemma share_nonneg (s : Scale m) (i : ℕ) (t : ParentVec n) : 0 ≤ share s i n t :=
  div_nonneg (Rat.cast_nonneg.mpr (padded_nonneg _ (good_nonneg s t) i)) (by positivity)

lemma share_drift (s : Scale m) (t : ParentVec n) (i : ℕ) :
    ((n:ℝ)+2) * share s i n t ≤
      (∑ x, (z t (2*m+1) x : ℝ) * share s i (n+1) (extend t x)) := by
  by_cases h : i < n+2
  · let o : V n := ⟨i,h⟩
    have ha := gain_nonneg s t o
    unfold goodGain gain at ha
    have hh : ((n:ℝ)+3) * (good s t o : ℝ) ≤
        ∑ x, (z t (2*m+1) x : ℝ) * (good s (extend t x) o.castSucc : ℝ) := by
      exact_mod_cast sub_nonneg.mp ha
    have he : i < n+1+2 := by omega
    simp only [share, goodAt, padded, dite_eq_left h, dite_eq_left he,
      ← mul_div_assoc, ← Finset.sum_div, Nat.cast_succ]
    rw [mul_div_cancel_left₀ _ (by positivity), le_div_iff₀ (by positivity)]
    rw [mul_comm, show (n:ℝ)+1+2 = (n:ℝ)+3 by ring]
    exact hh
  · have he : share s i n t = 0 := by simp [share,goodAt,padded,h]
    rw [he,mul_zero]
    exact sum_nonneg fun x _ =>
      mul_nonneg (Rat.cast_nonneg.mpr (z_nonneg ..)) (share_nonneg ..)

def remainder (s : Scale m) (M : ℕ) : Score := fun n t =>
  1 - ∑ i ∈ range M, share s i n t

lemma rem_bounds (s : Scale m) (M : ℕ) (t : ParentVec n) :
    0 ≤ remainder s M n t ∧ remainder s M n t ≤ 1 := by
  constructor
  · unfold remainder share
    rw [← Finset.sum_div, sub_nonneg, div_le_one (by positivity)]
    have he := (padded_le _ (good_nonneg s t) M).trans (good_sum_le s t)
    unfold goodAt
    exact_mod_cast he
  · exact sub_le_self _ (sum_nonneg fun _ _ => share_nonneg ..)

lemma rem_drift (s : Scale m) (M : ℕ) : DriftBound (2*m+1) (remainder s M) := by
  intro n t
  simp only [remainder, mul_sub, mul_one, sum_sub_distrib, real_total, mul_sum]
  rw [sum_comm]
  exact sub_le_sub le_rfl (sum_le_sum fun i _ => share_drift s t i)

lemma rem_initial (s : Scale m) (n : ℕ) (t : ParentVec n) :
    remainder s (n+2) n t = (defect s t : ℝ) / ((n:ℝ)+2) := by
  unfold remainder share goodAt defect
  rw [← Finset.sum_div, ← Rat.cast_sum, padded_sum]
  push_cast
  field_simp

lemma rem_decreasing (s : Scale m) (t : ParentVec n) :
    Antitone (fun M => remainder s M n t) := by
  intro i j h
  exact sub_le_sub le_rfl (sum_le_sum_of_subset_of_nonneg (range_mono h)
    (fun _ _ _ => share_nonneg ..))

lemma rem_ae (s : Scale m) (hμ : IsWalkLaw (2*m+1) μ) :
    ∀ᵐ ω ∂μ, ∀ M : ℕ, ∃ c, Tendsto (fun n => remainder s M n (hist n ω)) atTop (𝓝 c) :=
  ae_all_iff.mpr fun M => drift_converges hμ (rem_drift s M) (fun _ _ => (rem_bounds ..).1)

end

section
variable {m : ℕ} {μ : Measure Path} [IsProbabilityMeasure μ]

def tailLimit (s : Scale m) (M : ℕ) (ω : Path) : ℝ :=
  liminf (fun n => remainder s M n (hist n ω)) atTop

lemma tail_measurable (s : Scale m) (M : ℕ) : Measurable (tailLimit s M) :=
  Measurable.liminf fun n => (measurable_of_countable (remainder s M n)).comp (hist_measurable n)

lemma tail_converges (s : Scale m) (hμ : IsWalkLaw (2*m+1) μ) :
    ∀ᵐ ω ∂μ, ∀ M, Tendsto (fun n => remainder s M n (hist n ω))
      atTop (𝓝 (tailLimit s M ω)) := by
  filter_upwards [rem_ae s hμ] with ω hω
  intro M
  obtain ⟨c,hc⟩ := hω M
  rw [tailLimit, hc.liminf_eq]
  exact hc

lemma tail_bounds (s : Scale m) (hμ : IsWalkLaw (2*m+1) μ) :
    ∀ᵐ ω ∂μ, (∀ M, 0 ≤ tailLimit s M ω ∧ tailLimit s M ω ≤ 1) ∧
      Antitone (fun M => tailLimit s M ω) := by
  filter_upwards [tail_converges s hμ] with ω hω
  constructor
  · intro M
    exact ⟨ge_of_tendsto (hω M) (Eventually.of_forall fun n => (rem_bounds ..).1),
      le_of_tendsto (hω M) (Eventually.of_forall fun n => (rem_bounds ..).2)⟩
  · intro i j hij
    exact le_of_tendsto_of_tendsto (hω j) (hω i)
      (Eventually.of_forall fun n => rem_decreasing s (hist n ω) hij)

lemma tail_integral (s : Scale m) (hμ : IsWalkLaw (2*m+1) μ) (M : ℕ) :
    ∫ ω, tailLimit s (M+2) ω ∂μ ≤ (meanDefect s M : ℝ) / ((M:ℝ)+2) := by
  have hs := drift_super hμ (rem_drift s (M+2))
  have he : Tendsto (fun n => ∫ ω, remainder s (M+2) n (hist n ω) ∂μ)
      atTop (𝓝 (∫ ω, tailLimit s (M+2) ω ∂μ)) := by
    refine tendsto_integral_of_dominated_convergence (fun _ => 1)
      (fun n => (hs.integrable n).aestronglyMeasurable) (integrable_const _) ?_ ?_
    · intro n
      filter_upwards with ω
      obtain ⟨ha,hb⟩ := rem_bounds s (M+2) (hist n ω)
      simpa [Real.norm_eq_abs, abs_of_nonneg ha] using hb
    · filter_upwards [tail_converges s hμ] with ω hω
      exact hω _
  apply le_of_tendsto he
  filter_upwards [eventually_ge_atTop M] with n hn
  have hh := hs.setIntegral_le hn MeasurableSet.univ
  simp only [setIntegral_univ] at hh
  apply hh.trans
  rw [integral_obs hμ]
  unfold meanDefect mean
  simp only [rem_initial, ← mul_div_assoc, ← Finset.sum_div, Rat.cast_sum, Rat.cast_mul]
  exact le_rfl

/-- No limiting mass escapes to arbitrarily late labels. -/
lemma tail_vanishes (s : Scale m) (hμ : IsWalkLaw (2*m+1) μ) :
    ∀ᵐ ω ∂μ, Tendsto (fun M => tailLimit s M ω) atTop (𝓝 0) := by
  let r (ω : Path) := ⨅ M, tailLimit s M ω
  have hr : Measurable r := Measurable.iInf (fun M => tail_measurable s M)
  have h₀ : 0 ≤ᵐ[μ] r := by
    filter_upwards [tail_bounds s hμ] with ω hω
    exact le_ciInf fun i => (hω.1 i).1
  have hrle (M : ℕ) : r ≤ᵐ[μ] tailLimit s M := by
    filter_upwards [tail_bounds s hμ] with ω hω
    exact ciInf_le ⟨0, by rintro _ ⟨j,rfl⟩; exact (hω.1 j).1⟩ M
  have hri : Integrable r μ := by
    apply (integrable_const (1:ℝ)).mono' hr.aestronglyMeasurable
    filter_upwards [h₀, hrle 0, tail_bounds s hμ] with ω h hh hω
    rw [Real.norm_eq_abs, abs_of_nonneg h]
    exact hh.trans (hω.1 0).2
  have he : Tendsto (fun n : ℕ => (meanDefect s n : ℝ) / ((n:ℝ)+2)) atTop (𝓝 0) := by
    have hnn (n : ℕ) : 0 ≤ (meanDefect s n : ℝ) := by
      apply Rat.cast_nonneg.mpr
      exact sum_nonneg fun t _ =>
        mul_nonneg (prob_nonneg ..) (Rat.cast_nonneg (K:=ℝ) |>.mp (defect_pos s t))
    exact power_ratio_zero hnn (show 0 < (delta s : ℝ)/2 by linarith [(real_delta s).1])
      (Eventually.of_forall (mean_defect_power s))
  have hInt : ∫ ω, r ω ∂μ = 0 := by
    apply le_antisymm _ (integral_nonneg_of_ae h₀)
    apply ge_of_tendsto he
    filter_upwards with M
    apply le_trans _ (tail_integral s hμ M)
    apply integral_mono_ae hri _ (hrle (M+2))
    apply (integrable_const (1:ℝ)).mono' (tail_measurable ..).aestronglyMeasurable
    filter_upwards [tail_bounds s hμ] with ω hω
    rw [Real.norm_eq_abs, abs_of_nonneg (hω.1 _).1]
    exact (hω.1 _).2
  have hz := (integral_eq_zero_iff_of_nonneg_ae h₀ hri).mp hInt
  filter_upwards [hz, tail_bounds s hμ] with ω hw hω
  change r ω = 0 at hw
  rw [← hw]
  exact tendsto_atTop_ciInf hω.2 ⟨0, by rintro _ ⟨j,rfl⟩; exact (hω.1 j).1⟩

end

section
variable {m : ℕ} {μ : Measure Path} [IsProbabilityMeasure μ]

/-- Degree minus the one edge present at birth, divided by population.
Labels not born yet have zero excess. -/
def excess (n : ℕ) (ω : Path) (i : ℕ) : ℝ :=
  (padded n (fun o => (deg (hist n ω) o : ℚ) - 1) i : ℝ) / ((n:ℝ)+2)

lemma excess_at (ω : Path) (u : V n) :
    excess n ω u.val = ((deg (hist n ω) u : ℝ) - 1) / ((n:ℝ)+2) := by
  simp [excess, padded, u.isLt]

lemma excess_nonneg (n : ℕ) (ω : Path) (i : ℕ) : 0 ≤ excess n ω i :=
  div_nonneg (Rat.cast_nonneg.mpr (padded_nonneg _ (fun _ => sub_nonneg.mpr (one_le_deg ..)) _))
    (by positivity)

lemma share_le (s : Scale m) (n : ℕ) (ω : Path) (i : ℕ) :
    share s i n (hist n ω) ≤ excess n ω i := by
  unfold share goodAt excess padded
  apply div_le_div_of_nonneg_right _ (by positivity)
  apply Rat.cast_le.mpr
  split
  · rename_i h
    let o : V n := ⟨i,h⟩
    exact sub_nonneg.mp (le_trans (div_nonneg (core_nonneg _ o) (by norm_num)) (good_gap s _ o))
  · exact le_rfl

lemma excess_sum (n : ℕ) (ω : Path) :
    HasSum (excess n ω) ((n:ℝ) / ((n:ℝ)+2)) := by
  have h : ∀ i ∉ range (n+2), excess n ω i = 0 := by
    intro i hi
    simp only [mem_range] at hi
    simp [excess,padded,hi]
  have he : ∑ i ∈ range (n+2), excess n ω i = (n:ℝ) / ((n:ℝ)+2) := by
    unfold excess
    rw [← Finset.sum_div, ← Rat.cast_sum, padded_sum, sum_sub_distrib, sum_deg_q]
    simp [V]
    ring
  rw [← he]
  exact hasSum_sum_of_ne_finset_zero h

lemma difference_tsum {p q : ℕ → ℝ} {a : ℝ}
    (hp : HasSum p a) (hq : HasSum q 1) (hp' : ∀ i, 0 ≤ p i) (hq' : ∀ i, 0 ≤ q i) :
    Summable (fun i => |p i - q i|) ∧
    ∑' i, |p i - q i| = a + 1 - 2 * ∑' i, min (p i) (q i) := by
  have hs : Summable (fun i => min (p i) (q i)) :=
    Summable.of_nonneg_of_le (fun i => le_min (hp' i) (hq' i))
      (fun i => min_le_left ..) hp.summable
  have he (i : ℕ) : |p i - q i| = p i + q i - 2 * min (p i) (q i) := by
    rcases le_total (p i) (q i) with h | h
    · rw [min_eq_left h, abs_of_nonpos (sub_nonpos.mpr h)]; ring
    · rw [min_eq_right h, abs_of_nonneg (sub_nonneg.mpr h)]; ring
  simp_rw [he]
  have ht := (hp.add hq).sub (hs.hasSum.mul_left 2)
  exact ⟨ht.summable, ht.tsum_eq⟩

lemma excess_tends (s : Scale m) (ω : Path) {Z : ℕ → ℝ}
    (hZ : HasSum Z 1) (h₀ : ∀ i, 0 ≤ Z i)
    (h : ∀ i, Tendsto (fun n => share s i n (hist n ω)) atTop (𝓝 (Z i))) :
    Tendsto (fun n => ∑' i, |excess n ω i - Z i|) atTop (𝓝 0) := by
  have hl := (hasSum_iff_tendsto_nat_of_nonneg h₀ 1).mp hZ
  refine tendsto_order.mpr ⟨fun a ha => ?_, fun b hb => ?_⟩
  · exact Eventually.of_forall fun n => lt_of_lt_of_le ha (tsum_nonneg fun _ => abs_nonneg _)
  obtain ⟨M,hM⟩ := (hl.eventually_const_lt (show 1-b/2 < 1 by linarith)).exists
  have hf : Tendsto (fun n => ∑ i ∈ range M, min (share s i n (hist n ω)) (Z i))
      atTop (𝓝 (∑ i ∈ range M, Z i)) := by
    apply tendsto_finsetSum
    intro i _
    simpa using (h i).min (tendsto_const_nhds (x:=Z i))
  filter_upwards [hf.eventually_const_lt hM] with n hn
  have hs : Summable (fun i => min (excess n ω i) (Z i)) :=
    Summable.of_nonneg_of_le (fun i => le_min (excess_nonneg ..) (h₀ i))
      (fun i => min_le_right ..) hZ.summable
  have he : (∑ i ∈ range M, min (share s i n (hist n ω)) (Z i)) ≤
      ∑' i, min (excess n ω i) (Z i) :=
    (sum_le_sum (fun i _ => min_le_min (share_le s n ω i) le_rfl)).trans
      (hs.sum_le_tsum (range M) (fun i _ => le_min (excess_nonneg ..) (h₀ i)))
  rw [(difference_tsum (excess_sum n ω) hZ (excess_nonneg n ω) h₀).2]
  have ht : (n:ℝ)/((n:ℝ)+2) ≤ 1 := (div_le_one (by positivity)).mpr (by linarith)
  linarith

end

section
variable {m : ℕ} {μ : Measure Path} [IsProbabilityMeasure μ]

lemma positive_largest {Z : ℕ → ℝ} (h₀ : ∀ i, 0 ≤ Z i) (hZ : HasSum Z 1) :
    ∃ j : ℕ, 0 < Z j ∧ ∀ i, Z i ≤ Z j := by
  obtain ⟨i,hi⟩ : ∃ i, 0 < Z i := by
    by_contra! h
    have he : Z = fun _ => 0 := funext (fun i => le_antisymm (h i) (h₀ i))
    have hh := hZ.tsum_eq
    simp [he] at hh
  obtain ⟨M,hM⟩ := eventually_atTop.1 (hZ.summable.tendsto_atTop_zero.eventually_lt_const hi)
  have hiM : i ∈ range M := mem_range.mpr (lt_of_not_ge fun h => (hM i h).false)
  obtain ⟨j,_,hj⟩ := exists_max_image (range M) Z ⟨i,hiM⟩
  refine ⟨j, hi.trans_le (hj i hiM), fun k => ?_⟩
  rcases lt_or_ge k M with h|h
  · exact hj k (mem_range.mpr h)
  · exact (hM k h).le.trans (hj i hiM)

/-- The ordinary degree fraction, with absent labels again assigned zero. -/
def degreeShare (n : ℕ) (ω : Path) (i : ℕ) : ℝ :=
  if h : i < n+2 then (deg (hist n ω) ⟨i,h⟩ : ℝ) / ((n:ℝ)+2) else 0

lemma degree_excess (ω : Path) (i n : ℕ) :
    excess n ω i ≤ degreeShare n ω i ∧
    degreeShare n ω i ≤ excess n ω i + ((n:ℝ)+2)⁻¹ := by
  by_cases h : i < n+2
  · simp only [degreeShare, excess, padded, dite_eq_left h, Rat.cast_sub,
      Rat.cast_natCast, Rat.cast_one, sub_div, one_div]
    constructor <;> linarith [show (0:ℝ) ≤ ((n:ℝ)+2)⁻¹ by positivity]
  · simp [degreeShare, excess, padded, h]
    positivity

lemma degree_le_max (ω : Path) (i n : ℕ) :
    degreeShare n ω i ≤ maximum n ω / ((n:ℝ)+2) := by
  unfold degreeShare maximum
  split
  · rename_i h
    apply div_le_div_of_nonneg_right _ (by positivity)
    exact_mod_cast Finset.le_sup (f := deg (hist n ω)) (mem_univ (⟨i,h⟩ : V n))
  · positivity

lemma max_is_degree (ω : Path) (n : ℕ) :
    ∃ i : ℕ, maximum n ω / ((n:ℝ)+2) = degreeShare n ω i := by
  obtain ⟨u,_,he⟩ := Finset.exists_mem_eq_sup (univ : Finset (V n)) univ_nonempty (deg (hist n ω))
  exact ⟨u.val, by simp [maximum, degreeShare, u.isLt, maxDeg, he]⟩

lemma coordinate_and_max {Z : ℕ → ℝ} (h₀ : ∀ i, 0 ≤ Z i) (hZ : HasSum Z 1)
    (ω : Path) (h : Tendsto (fun n => ∑' i, |excess n ω i - Z i|) atTop (𝓝 0)) :
    (∀ i, Tendsto (fun n => degreeShare n ω i) atTop (𝓝 (Z i))) ∧
      ∃ j, 0 < Z j ∧ (∀ i, Z i ≤ Z j) ∧
        Tendsto (fun n => maximum n ω / ((n:ℝ)+2)) atTop (𝓝 (Z j)) := by
  let err (n : ℕ) : ℝ := (∑' i, |excess n ω i - Z i|) + ((n:ℝ)+2)⁻¹
  have herr : Tendsto err atTop (𝓝 0) := by
    simpa using h.add (tendsto_inv_atTop_zero.comp size_at_top)
  have he (n i : ℕ) : |degreeShare n ω i - Z i| ≤ err n := by
    have hh := (difference_tsum (excess_sum n ω) hZ (excess_nonneg n ω) h₀).1
    have hu := hh.le_tsum i (fun _ _ => abs_nonneg _)
    obtain ⟨hl,hr⟩ := abs_le.mp hu
    obtain ⟨h₁,h₂⟩ := degree_excess ω i n
    unfold err
    rw [abs_le]
    constructor <;> linarith [show (0:ℝ) ≤ ((n:ℝ)+2)⁻¹ by positivity]
  constructor
  · intro i
    rw [tendsto_iff_dist_tendsto_zero]
    exact tendsto_of_tendsto_of_tendsto_of_le_of_le tendsto_const_nhds herr
      (fun _ => dist_nonneg) (fun n => by rw [Real.dist_eq]; exact he n i)
  obtain ⟨j,hj,hmax⟩ := positive_largest h₀ hZ
  refine ⟨j,hj,hmax,?_⟩
  rw [tendsto_iff_dist_tendsto_zero]
  apply tendsto_of_tendsto_of_tendsto_of_le_of_le tendsto_const_nhds herr (fun _ => dist_nonneg)
  intro n
  dsimp only
  rw [Real.dist_eq, abs_le]
  obtain ⟨i,hi⟩ := max_is_degree ω n
  constructor
  · linarith [(abs_le.mp (he n j)).1, degree_le_max ω j n]
  · linarith [(abs_le.mp (he n i)).2, hmax i]

/-- On almost every odd-length path the entire sequence of normalized
excess degrees converges in ℓ¹. In particular the maximum has a strictly
positive limiting share attained at a finite label. -/
theorem ae_odd_unit_mass (m : ℕ) (hμ : IsWalkLaw (2*m+1) μ) :
    ∀ᵐ ω ∂μ, ∃ Z : ℕ → ℝ, (∀ i, 0 ≤ Z i) ∧ HasSum Z 1 ∧
      Tendsto (fun n => ∑' i, |excess n ω i - Z i|) atTop (𝓝 0) ∧
      (∀ i, Tendsto (fun n => degreeShare n ω i) atTop (𝓝 (Z i))) ∧
      ∃ j, 0 < Z j ∧ (∀ i, Z i ≤ Z j) ∧
        Tendsto (fun n => maximum n ω / ((n:ℝ)+2)) atTop (𝓝 (Z j)) := by
  obtain ⟨s⟩ := scale_exists m
  filter_upwards [tail_converges s hμ, tail_vanishes s hμ, tail_bounds s hμ] with ω hω hv hb
  let r (M : ℕ) := tailLimit s M ω
  let Z (i : ℕ) := r i - r (i+1)
  have h₀ (i : ℕ) : 0 ≤ Z i := sub_nonneg.mpr (hb.2 (Nat.le_succ i))
  have hr : r 0 = 1 := by
    apply tendsto_nhds_unique (hω 0)
    simp [remainder]
  have hZ : HasSum Z 1 := by
    apply (hasSum_iff_tendsto_nat_of_nonneg h₀ 1).mpr
    unfold Z
    simp_rw [sum_range_sub', hr]
    simpa using hv.const_sub 1
  have hh (i : ℕ) : Tendsto (fun n => share s i n (hist n ω)) atTop (𝓝 (Z i)) := by
    apply ((hω i).sub (hω (i+1))).congr'
    exact Eventually.of_forall fun n => by simp [remainder, sum_range_succ]
  have hl := excess_tends s ω hZ h₀ hh
  exact ⟨Z,h₀,hZ,hl,coordinate_and_max h₀ hZ ω hl⟩

end

section
variable {k : ℕ} {μ : Measure Path} [IsProbabilityMeasure μ]

/-- Both qualitative classifications on the very same trajectory.
The maximum degree divided by the population has a limit at every length.
This limit is strictly positive exactly when the length is odd.
The leaf fraction tends to 1 exactly when the length is odd. -/
theorem ae_parity (hμ : IsWalkLaw k μ) :
    ∀ᵐ ω ∂μ, ∃ a : ℝ, 0 ≤ a ∧
      Tendsto (fun n => maximum n ω / ((n:ℝ)+2)) atTop (𝓝 a) ∧
      (0 < a ↔ Odd k) ∧
      (Tendsto (fun n => leafNumber n ω / ((n:ℝ)+2)) atTop (𝓝 1) ↔ Odd k) := by
  rcases Nat.even_or_odd k with ⟨m,hm⟩|⟨m,rfl⟩
  · rw [← two_mul] at hm
    subst k
    filter_upwards [ae_even_max_zero m hμ, ae_leaf_density_iff_odd hμ] with ω hω hl
    exact ⟨0,le_rfl,hω,iff_of_false (lt_irrefl _) (by rw [Nat.odd_iff]; omega),hl⟩
  · filter_upwards [ae_odd_unit_mass m hμ, ae_leaf_density_iff_odd hμ] with ω hω hl
    obtain ⟨Z,_,_,_,_,j,hj,_,hc⟩ := hω
    exact ⟨Z j,hj.le,hc,iff_of_true hj ⟨m,rfl⟩,hl⟩

/-- The explicit probability measure from the interval construction
satisfies the exact finite history law and the two conclusions. -/
theorem walk_parity (k : ℕ) :
    IsProbabilityMeasure (walkLaw k) ∧ IsWalkLaw k (walkLaw k) ∧
    ∀ᵐ ω ∂walkLaw k, ∃ a : ℝ, 0 ≤ a ∧
      Tendsto (fun n => maximum n ω / ((n:ℝ)+2)) atTop (𝓝 a) ∧
      (0 < a ↔ Odd k) ∧
      (Tendsto (fun n => leafNumber n ω / ((n:ℝ)+2)) atTop (𝓝 1) ↔ Odd k) :=
  ⟨inferInstance, law_correct k, ae_parity (law_correct k)⟩

#print axioms law_correct
#print axioms ae_even_max_power
#print axioms ae_odd_core_power
#print axioms ae_even_leaf_upper
#print axioms ae_leaf_lower
#print axioms ae_odd_unit_mass
#print axioms ae_parity
#print axioms walk_parity

end

end
end FriendTreeQ8Odd11
