module

public import Mathlib
public import PadeTaylor.Atlas.Scale
public import PadeTaylor.Geometry.Cover

/-!
# Ownership by least depth

`src/geometry/index.jl` answers "which chart owns `z`" with the member of least depth, ties
going to the member that was inserted first. Here: that this is a function
(`existsUnique_isOwner`), that it is locally constant away from the bisectors
(`eventually_owner_eq`), that for discs a bisector is a circle of Apollonius or a line
(`bisector_eq_sphere`, `bisector_eq_line`) of measure zero (`volume_bisector`), and that
owners contain what they own (`owner_mem_iff`).
-/

open Set Metric Topology MeasureTheory

@[expose] public noncomputable section

namespace PadeTaylor.Geometry

section Abstract

variable {ι X : Type*} [LinearOrder ι]

/-- `i` owns `x`: its depth is least, and it comes first among the members of equal depth. -/
def IsOwner (d : ι → X → ℝ) (x : X) (i : ι) : Prop :=
  ∀ j, d i x < d j x ∨ (d i x = d j x ∧ i ≤ j)

/-- **Ownership is well defined**: a nonempty finite family has exactly one owner at every
point. -/
theorem existsUnique_isOwner [Finite ι] [Nonempty ι] (d : ι → X → ℝ) (x : X) :
    ∃! i, IsOwner d x i := by
  obtain ⟨i, hi⟩ := Finite.exists_min fun i => toLex (d i x, i)
  have key : ∀ j, d i x < d j x ∨ (d i x = d j x ∧ i ≤ j) := fun j => by
    simpa [Prod.Lex.le_iff] using hi j
  refine ⟨i, key, fun j hj => ?_⟩
  rcases key j with h | ⟨h, h'⟩ <;> rcases hj i with g | ⟨g, g'⟩
  · exact absurd h (not_lt.2 g.le)
  · exact absurd h (by rw [g]; exact lt_irrefl _)
  · exact absurd g (by rw [h]; exact lt_irrefl _)
  · exact le_antisymm g' h'

variable [TopologicalSpace X]

/-- **Ownership is locally constant** at every point where no other member ties with the
owner. -/
theorem eventually_owner_eq [Finite ι] {d : ι → X → ℝ} (hd : ∀ i, Continuous (d i)) {x : X}
    {i : ι} (hi : IsOwner d x i) (hne : ∀ j, j ≠ i → d j x ≠ d i x) :
    ∀ᶠ y in 𝓝 x, IsOwner d y i := by
  have h : ∀ j, ∀ᶠ y in 𝓝 x, d i y < d j y ∨ (d i y = d j y ∧ i ≤ j) := by
    intro j
    by_cases hj : j = i
    · subst hj; exact Filter.Eventually.of_forall fun y => Or.inr ⟨rfl, le_rfl⟩
    · have hlt : d i x < d j x := (hi j).resolve_right fun h => hne j hj h.1.symm
      exact ((hd i).continuousAt.eventually_lt (hd j).continuousAt hlt).mono fun y hy => Or.inl hy
  exact Filter.eventually_all.2 h

end Abstract

section Discs

theorem depth_eq (c : ℂ) (R : ℝ) (z : ℂ) : depth c R z = ‖z - c‖ / R := by
  rw [depth, dist_eq_norm]

theorem continuous_depth (c : ℂ) (R : ℝ) : Continuous (depth c R) := by
  unfold depth; fun_prop

theorem depth_lt_one_iff {c z : ℂ} {R : ℝ} (hR : 0 < R) :
    depth c R z < 1 ↔ z ∈ ball c R :=
  (mem_disc_iff hR).symm

/-- The owner an atlas of disc charts reads from (`depthOwner`) is the owner of this file, so
the index of `src/geometry/index.jl` answers the question the atlas asks. -/
theorem depthOwner_eq_iff {E ι : Type} [Finite ι] [LinearOrder ι] {P : Rule Plane E}
    {a : ι → Piece P} {c : ι → ℂ} {r : ι → ℝ} (hr : ∀ i, 0 < r i)
    (ha : ∀ i, (a i).dom = disc (c i) (r i)) (x : support a) (i : ι) :
    (depthOwner (fun z i => depth (c i) (r i) z) a x).val = i ↔
      IsOwner (fun i => depth (c i) (r i)) x.val i := by
  set d : Plane → ι → ℝ := fun z i => depth (c i) (r i) z with hd
  have mem : ∀ j, x.val ∈ (a j).dom ↔ d x.val j < 1 := fun j => by
    rw [ha j]; exact mem_disc_iff (hr j)
  have key : IsOwner (fun i => depth (c i) (r i)) x.val (depthOwner d a x).val := fun j => by
    by_cases hj : x.val ∈ (a j).dom
    · obtain ⟨h, h'⟩ := depthOwner_spec d x hj
      exact h.lt_or_eq.imp id fun e => ⟨e, h' e⟩
    · exact .inl (((mem _).1 (depthOwner d a x).property).trans_le (not_lt.1 fun h => hj ((mem j).2 h)))
  have : Nonempty ι := ⟨i⟩
  exact ⟨fun h => h ▸ key, fun h => (existsUnique_isOwner _ _).unique key h⟩

variable {ι : Type*} [LinearOrder ι] {c : ι → ℂ} {r : ι → ℝ}

/-- **The owner of a covered point contains it**, and a point whose owner does not contain it
is not covered. -/
theorem owner_mem_iff (hr : ∀ i, 0 < r i) {z : ℂ} {i : ι}
    (hi : IsOwner (fun i => depth (c i) (r i)) z i) :
    z ∈ ball (c i) (r i) ↔ z ∈ cover c r := by
  constructor
  · intro h; exact mem_cover.2 ⟨i, h⟩
  · intro h
    obtain ⟨j, hj⟩ := mem_cover.1 h
    rw [← depth_lt_one_iff (hr j)] at hj
    rw [← depth_lt_one_iff (hr i)]
    rcases hi j with h | ⟨h, -⟩
    · exact h.trans hj
    · exact h.trans_lt hj

/-- Where two discs have equal depth. -/
def bisector (c₁ : ℂ) (R₁ : ℝ) (c₂ : ℂ) (R₂ : ℝ) : Set ℂ :=
  {z | depth c₁ R₁ z = depth c₂ R₂ z}

theorem mem_bisector_iff {c₁ c₂ z : ℂ} {R₁ R₂ : ℝ} (h₁ : 0 < R₁) (h₂ : 0 < R₂) :
    z ∈ bisector c₁ R₁ c₂ R₂ ↔
      R₂ ^ 2 * Complex.normSq (z - c₁) = R₁ ^ 2 * Complex.normSq (z - c₂) := by
  rw [bisector, mem_ofPred_eq, depth_eq, depth_eq, div_eq_div_iff h₁.ne' h₂.ne',
    Complex.normSq_eq_norm_sq, Complex.normSq_eq_norm_sq,
    ← pow_left_inj₀ (by positivity) (by positivity) two_ne_zero, mul_pow, mul_pow]
  constructor <;> intro h <;> linarith

/-- **Apollonius.** For different radii the bisector is a circle. -/
theorem bisector_eq_sphere {c₁ c₂ : ℂ} {R₁ R₂ : ℝ} (h₁ : 0 < R₁) (h₂ : 0 < R₂) (hR : R₁ ≠ R₂) :
    bisector c₁ R₁ c₂ R₂ =
      sphere ((((R₂ ^ 2 : ℝ) : ℂ) * c₁ - ((R₁ ^ 2 : ℝ) : ℂ) * c₂) / ((R₂ ^ 2 - R₁ ^ 2 : ℝ) : ℂ))
        (R₁ * R₂ * ‖c₁ - c₂‖ / |R₂ ^ 2 - R₁ ^ 2|) := by
  have hk : R₂ ^ 2 - R₁ ^ 2 ≠ 0 := by
    intro h
    exact hR ((pow_left_inj₀ h₁.le h₂.le two_ne_zero).1 (by linarith))
  set k := R₂ ^ 2 - R₁ ^ 2 with hkd
  ext z
  rw [mem_bisector_iff h₁ h₂, mem_sphere, dist_eq_norm,
    ← pow_left_inj₀ (norm_nonneg _) (by positivity) two_ne_zero, div_pow, sq_abs, mul_pow, mul_pow,
    ← Complex.normSq_eq_norm_sq, ← Complex.normSq_eq_norm_sq, eq_div_iff (pow_ne_zero 2 hk)]
  have hkc : (k : ℂ) ≠ 0 := by exact_mod_cast hk
  have e : Complex.normSq (z - (((R₂ ^ 2 : ℝ) : ℂ) * c₁ - ((R₁ ^ 2 : ℝ) : ℂ) * c₂) / (k : ℂ)) * k ^ 2
      = Complex.normSq (k * z - (((R₂ ^ 2 : ℝ) : ℂ) * c₁ - ((R₁ ^ 2 : ℝ) : ℂ) * c₂)) := by
    have : (k : ℂ) * z - (((R₂ ^ 2 : ℝ) : ℂ) * c₁ - ((R₁ ^ 2 : ℝ) : ℂ) * c₂)
        = k * (z - (((R₂ ^ 2 : ℝ) : ℂ) * c₁ - ((R₁ ^ 2 : ℝ) : ℂ) * c₂) / (k : ℂ)) := by
      field_simp
    rw [this, Complex.normSq_mul, Complex.normSq_ofReal]; ring
  rw [e]
  have e2 : Complex.normSq (k * z - (((R₂ ^ 2 : ℝ) : ℂ) * c₁ - ((R₁ ^ 2 : ℝ) : ℂ) * c₂))
      - R₁ ^ 2 * R₂ ^ 2 * Complex.normSq (c₁ - c₂)
      = k * (R₂ ^ 2 * Complex.normSq (z - c₁) - R₁ ^ 2 * Complex.normSq (z - c₂)) := by
    simp only [Complex.normSq_apply, Complex.sub_re, Complex.sub_im, Complex.mul_re,
      Complex.mul_im, Complex.ofReal_re, Complex.ofReal_im, hkd]
    ring
  constructor
  · intro h; rw [sub_eq_zero.2 h, mul_zero] at e2; linarith
  · intro h
    rw [h, sub_self] at e2
    have := (mul_eq_zero.1 e2.symm).resolve_left hk
    linarith

/-- For equal radii the bisector is the perpendicular bisector of the centres. -/
theorem bisector_eq_line {c₁ c₂ : ℂ} {R : ℝ} (h : 0 < R) :
    bisector c₁ R c₂ R = {z | ‖z - c₁‖ = ‖z - c₂‖} := by
  ext z
  simp only [bisector, depth_eq, mem_ofPred_eq]
  rw [div_left_inj₀ h.ne']

/-- **Bisectors are null sets**: two different discs tie only on a set of measure zero. -/
theorem volume_bisector {c₁ c₂ : ℂ} {R₁ R₂ : ℝ} (h₁ : 0 < R₁) (h₂ : 0 < R₂)
    (hne : (c₁, R₁) ≠ (c₂, R₂)) : volume (bisector c₁ R₁ c₂ R₂) = 0 := by
  by_cases hR : R₁ = R₂
  · subst hR
    have hc : c₁ ≠ c₂ := fun h => hne (by rw [h])
    rw [bisector_eq_line h₁]
    have : {z : ℂ | ‖z - c₁‖ = ‖z - c₂‖} = (AffineSubspace.perpBisector c₁ c₂ : Set ℂ) := by
      ext z
      rw [SetLike.mem_coe, AffineSubspace.mem_perpBisector_iff_dist_eq, dist_eq_norm, dist_eq_norm,
        mem_ofPred_eq]
    rw [this]
    refine Measure.addHaar_affineSubspace _ _ ?_
    intro htop
    have : c₁ ∈ AffineSubspace.perpBisector c₁ c₂ := by rw [htop]; trivial
    rw [AffineSubspace.mem_perpBisector_iff_dist_eq, dist_self] at this
    exact hc (dist_eq_zero.1 this.symm)
  · rw [bisector_eq_sphere h₁ h₂ hR]
    exact Measure.addHaar_sphere _ _ _

/-- Off a null set, ownership in a finite family of pairwise different discs is locally
constant. -/
theorem ae_owner_locally_constant [Finite ι] [Nonempty ι] (hr : ∀ i, 0 < r i)
    (hinj : Function.Injective fun i => (c i, r i)) :
    ∀ᵐ z : ℂ, ∃ i, ∀ᶠ y in 𝓝 z, IsOwner (fun i => depth (c i) (r i)) y i := by
  have h : ∀ᵐ z : ℂ, ∀ i j, i ≠ j → z ∉ bisector (c i) (r i) (c j) (r j) := by
    have : Countable ι := Finite.to_countable
    refine ae_all_iff.2 fun i => ae_all_iff.2 fun j => ?_
    by_cases hij : i = j
    · simp [hij]
    · filter_upwards [compl_mem_ae_iff.2 (volume_bisector (hr i) (hr j)
        (fun h => hij (hinj h)))] with z hz _ using hz
  filter_upwards [h] with z hz
  obtain ⟨i, hi, -⟩ := existsUnique_isOwner (fun i => depth (c i) (r i)) z
  exact ⟨i, eventually_owner_eq (fun i => continuous_depth _ _) hi fun j hj h' => hz j i hj h'⟩

end Discs

end PadeTaylor.Geometry

end
