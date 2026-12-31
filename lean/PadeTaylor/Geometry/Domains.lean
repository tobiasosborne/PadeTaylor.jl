module

public import Mathlib
public import PadeTaylor.Geometry.Target

/-!
# The domains of the package as targets

For each domain of `src/geometry/domains.jl`: its set, the inequalities the code evaluates
(`mem_…_iff`), and the proof that the corners, boundary pieces and probes the code uses
satisfy the hypotheses of the cover test (`…Target`).
-/

open Set Metric Topology
open scoped ComplexConjugate

@[expose] public noncomputable section

namespace PadeTaylor.Geometry

/-- `cross u z = Im (ū z)`, positive when `z` is to the left of `u`. -/
def cross (u z : ℂ) : ℝ := u.re * z.im - u.im * z.re

/-- `inner u z = Re (ū z)`. -/
def idot (u z : ℂ) : ℝ := u.re * z.re + u.im * z.im

@[fun_prop] theorem continuous_cross_right (u : ℂ) : Continuous (cross u) := by
  unfold cross; fun_prop
@[fun_prop] theorem continuous_cross_left (u : ℂ) : Continuous fun z => cross z u := by
  unfold cross; fun_prop
@[fun_prop] theorem continuous_idot (u : ℂ) : Continuous (idot u) := by
  unfold idot; fun_prop

/-- A point of the frontier has no open neighbourhood inside the set. -/
theorem not_mem_frontier_of_isOpen {T O : Set ℂ} (hO : IsOpen O) (hOT : O ⊆ T) {x : ℂ}
    (hx : x ∈ O) : x ∉ frontier T := fun h =>
  h.2 (interior_maximal hOT hO hx)

/-! ### Segment and point -/

/-- The segment `[a, b]`; a single point when `a = b`. -/
def segmentTarget (a b : ℂ) : Target :=
  Target.ofPieces (segment ℝ a b) (isCompact_segment a b).isClosed
    (convex_segment a b).isPreconnected {a, b}
    (by rintro x (rfl | rfl); exacts [left_mem_segment ℝ _ _, right_mem_segment ℝ _ _])
    ⟨a, by simp⟩ [(a, b)] [] (by simp) (by simp)
    (by simpa using (isCompact_segment a b).isClosed.frontier_subset)
where
  isCompact_segment (a b : ℂ) : IsCompact (segment ℝ a b) := by
    rw [segment_eq_image_lineMap]
    exact isCompact_Icc.image AffineMap.lineMap_continuous

/-- Segments are thin: `Target.covered_iff_thin` and `Target.gain_iff_thin` apply. -/
theorem segmentTarget_thin (a b p : ℂ) (ρ : ℝ) :
    sphere p ρ ∩ (segmentTarget a b).carrier ⊆ (segmentTarget a b).ends p ρ := by
  rintro x ⟨h1, h2⟩
  exact ⟨h1, Or.inl ⟨(a, b), by simp, h2⟩⟩

/-! ### Disc -/

/-- The closed disc. -/
def discTarget (a : ℂ) (R : ℝ) (hR : 0 < R) : Target :=
  Target.ofPieces (closedBall a R) isClosed_closedBall (convex_closedBall a R).isPreconnected
    {a + (R : ℂ)} (by rintro x rfl; simp [abs_of_pos hR]) ⟨_, rfl⟩ [] [⟨a, R, sphere a R⟩]
    (by simp)
    (by
      simp only [List.mem_singleton, forall_eq]
      refine ⟨hR, isClosed_sphere, subset_rfl, sphere_subset_closedBall, ?_⟩
      rintro x ⟨-, hx⟩
      simp at hx)
    (by simp [frontier_closedBall a hR.ne'])

/-! ### Box -/

/-- The closed box `[x₀, x₁] × [y₀, y₁]`. -/
def boxSet (x₀ x₁ y₀ y₁ : ℝ) : Set ℂ := {z | (x₀ ≤ z.re ∧ z.re ≤ x₁) ∧ y₀ ≤ z.im ∧ z.im ≤ y₁}

theorem isClosed_boxSet (x₀ x₁ y₀ y₁ : ℝ) : IsClosed (boxSet x₀ x₁ y₀ y₁) :=
  ((isClosed_le continuous_const Complex.continuous_re).inter
    (isClosed_le Complex.continuous_re continuous_const)).inter
    ((isClosed_le continuous_const Complex.continuous_im).inter
      (isClosed_le Complex.continuous_im continuous_const))

theorem convex_boxSet (x₀ x₁ y₀ y₁ : ℝ) : Convex ℝ (boxSet x₀ x₁ y₀ y₁) := by
  intro z hz w hw a b ha hb hab
  simp only [boxSet, mem_ofPred_eq, Complex.add_re, Complex.add_im, Complex.real_smul,
    Complex.mul_re, Complex.mul_im, Complex.ofReal_re, Complex.ofReal_im] at *
  obtain rfl : b = 1 - a := by linarith
  refine ⟨⟨?_, ?_⟩, ?_, ?_⟩ <;> nlinarith

set_option linter.unusedSimpArgs false in
theorem mem_segment_vertical {x y₀ y₁ : ℝ} (hy : y₀ < y₁) {z : ℂ} (h1 : z.re = x)
    (h2 : y₀ ≤ z.im) (h3 : z.im ≤ y₁) : z ∈ segment ℝ (⟨x, y₀⟩ : ℂ) ⟨x, y₁⟩ := by
  refine mem_segment_iff.2 ⟨(z.im - y₀) / (y₁ - y₀), ⟨by
    apply div_nonneg <;> linarith, by rw [div_le_one (by linarith)]; linarith⟩, ?_⟩
  have : y₁ - y₀ ≠ 0 := by linarith
  apply Complex.ext
  · simp only [Complex.add_re, Complex.add_im, Complex.mul_re, Complex.mul_im, Complex.sub_re,
      Complex.sub_im, Complex.ofReal_re, Complex.ofReal_im]
    rw [h1]; ring
  · simp only [Complex.add_re, Complex.add_im, Complex.mul_re, Complex.mul_im, Complex.sub_re,
      Complex.sub_im, Complex.ofReal_re, Complex.ofReal_im]
    field_simp; ring

set_option linter.unusedSimpArgs false in
theorem mem_segment_horizontal {x₀ x₁ y : ℝ} (hx : x₀ < x₁) {z : ℂ} (h1 : z.im = y)
    (h2 : x₀ ≤ z.re) (h3 : z.re ≤ x₁) : z ∈ segment ℝ (⟨x₀, y⟩ : ℂ) ⟨x₁, y⟩ := by
  refine mem_segment_iff.2 ⟨(z.re - x₀) / (x₁ - x₀), ⟨by
    apply div_nonneg <;> linarith, by rw [div_le_one (by linarith)]; linarith⟩, ?_⟩
  have : x₁ - x₀ ≠ 0 := by linarith
  apply Complex.ext
  · simp only [Complex.add_re, Complex.add_im, Complex.mul_re, Complex.mul_im, Complex.sub_re,
      Complex.sub_im, Complex.ofReal_re, Complex.ofReal_im]
    field_simp; ring
  · simp only [Complex.add_re, Complex.add_im, Complex.mul_re, Complex.mul_im, Complex.sub_re,
      Complex.sub_im, Complex.ofReal_re, Complex.ofReal_im]
    rw [h1]; ring

/-- The box, with its four corners and four sides. -/
def boxTarget (x₀ x₁ y₀ y₁ : ℝ) (hx : x₀ < x₁) (hy : y₀ < y₁) : Target :=
  Target.ofPieces (boxSet x₀ x₁ y₀ y₁) (isClosed_boxSet _ _ _ _)
    (convex_boxSet _ _ _ _).isPreconnected
    {⟨x₀, y₀⟩, ⟨x₁, y₀⟩, ⟨x₁, y₁⟩, ⟨x₀, y₁⟩}
    (by rintro z (rfl | rfl | rfl | rfl) <;> simp [boxSet, hx.le, hy.le])
    ⟨⟨x₀, y₀⟩, by simp⟩
    [(⟨x₀, y₀⟩, ⟨x₁, y₀⟩), (⟨x₁, y₀⟩, ⟨x₁, y₁⟩), (⟨x₀, y₁⟩, ⟨x₁, y₁⟩), (⟨x₀, y₀⟩, ⟨x₀, y₁⟩)] []
    (by
      have hc := convex_boxSet x₀ x₁ y₀ y₁
      simp only [List.mem_cons, List.not_mem_nil, or_false]
      rintro s (rfl | rfl | rfl | rfl) <;> refine hc.segment_subset ?_ ?_ <;>
        simp [boxSet, hx.le, hy.le])
    (by simp)
    (by
      intro z hz
      have hzT := (isClosed_boxSet _ _ _ _).frontier_subset hz
      obtain ⟨⟨h1, h2⟩, h3, h4⟩ := hzT
      simp only [List.mem_cons, List.not_mem_nil, or_false, iUnion_iUnion_eq_or_left,
        iUnion_iUnion_eq_left, iUnion_of_empty, iUnion_empty, union_empty, Set.mem_union]
      by_contra hcon
      simp only [not_or] at hcon
      obtain ⟨c1, c2, c3, c4⟩ := hcon
      have s1 : z.im ≠ y₀ := fun h => c1 (mem_segment_horizontal hx h h1 h2)
      have s2 : z.re ≠ x₁ := fun h => c2 (mem_segment_vertical hy h h3 h4)
      have s3 : z.im ≠ y₁ := fun h => c3 (mem_segment_horizontal hx h h1 h2)
      have s4 : z.re ≠ x₀ := fun h => c4 (mem_segment_vertical hy h h3 h4)
      refine not_mem_frontier_of_isOpen (O := {z : ℂ | (x₀ < z.re ∧ z.re < x₁) ∧
        y₀ < z.im ∧ z.im < y₁}) ?_ ?_ ?_ hz
      · exact ((isOpen_lt continuous_const Complex.continuous_re).inter
          (isOpen_lt Complex.continuous_re continuous_const)).inter
          ((isOpen_lt continuous_const Complex.continuous_im).inter
            (isOpen_lt Complex.continuous_im continuous_const))
      · rintro w ⟨⟨w1, w2⟩, w3, w4⟩; exact ⟨⟨w1.le, w2.le⟩, w3.le, w4.le⟩
      · exact ⟨⟨lt_of_le_of_ne h1 s4.symm, lt_of_le_of_ne h2 s2⟩,
          lt_of_le_of_ne h3 s1.symm, lt_of_le_of_ne h4 s3⟩)

/-! ### Stadium: the closed neighbourhood of a segment -/

/-- Points within `w` of the segment `[a, b]`. -/
def stadiumSet (a b : ℂ) (w : ℝ) : Set ℂ := {z | dist z (nearSeg a b z) ≤ w}

theorem mem_stadiumSet_iff_exists {a b z : ℂ} {w : ℝ} :
    z ∈ stadiumSet a b w ↔ ∃ q ∈ segment ℝ a b, dist z q ≤ w := by
  constructor
  · intro h; exact ⟨_, nearSeg_mem a b z, h⟩
  · rintro ⟨q, hq, h⟩
    have := dist_nearSeg_le (p := z) hq
    rw [dist_comm, dist_comm q] at this
    exact this.trans h

theorem stadiumSet_eq_cthickening (a b : ℂ) {w : ℝ} (hw : 0 ≤ w) :
    stadiumSet a b w = cthickening w (segment ℝ a b) := by
  rw [(segmentTarget.isCompact_segment a b).cthickening_eq_biUnion_closedBall hw]
  ext z; simp [mem_stadiumSet_iff_exists]

theorem normSq_sub_foot (a b z : ℂ) :
    Complex.normSq (b - a) * Complex.normSq (z - a) =
      idot (b - a) (z - a) ^ 2 + cross (b - a) (z - a) ^ 2 := by
  simp only [Complex.normSq_apply, idot, cross]; ring

/-- Membership in a stadium by cases: behind `a`, beyond `b`, or beside
the segment. Only rational operations and squared width enter. -/
theorem mem_stadiumSet_iff {a b z : ℂ} {w : ℝ} (hw : 0 ≤ w) (hab : a ≠ b) :
    z ∈ stadiumSet a b w ↔
      if idot (b - a) (z - a) ≤ 0 then Complex.normSq (z - a) ≤ w ^ 2
      else if Complex.normSq (b - a) ≤ idot (b - a) (z - a) then Complex.normSq (z - b) ≤ w ^ 2
      else cross (b - a) (z - a) ^ 2 ≤ w ^ 2 * Complex.normSq (b - a) := by
  have hU : 0 < Complex.normSq (b - a) := Complex.normSq_pos.2 (sub_ne_zero.2 hab.symm)
  have hdot : ((z - a) * conj (b - a)).re = idot (b - a) (z - a) := by simp [idot]; ring
  have hd : ∀ q : ℂ, dist z q ≤ w ↔ Complex.normSq (z - q) ≤ w ^ 2 := by
    intro q
    rw [dist_eq_norm, Complex.normSq_eq_norm_sq, pow_le_pow_iff_left₀ (norm_nonneg _) hw two_ne_zero]
  show dist z (nearSeg a b z) ≤ w ↔ _
  rw [hd, nearSeg, segParam, hdot]
  set U := Complex.normSq (b - a) with hUdef
  set s := idot (b - a) (z - a) with hs
  split_ifs with h1 h2
  · have : s / U ≤ 0 := div_nonpos_of_nonpos_of_nonneg h1 hU.le
    rw [min_eq_right (this.trans zero_le_one), max_eq_left this]; simp
  · have : 1 ≤ s / U := by rwa [one_le_div hU]
    rw [min_eq_left this, max_eq_right zero_le_one]; simp
  · push Not at h1 h2
    have h3 : 0 ≤ s / U := (div_pos h1 hU).le
    have h4 : s / U ≤ 1 := by rw [div_le_one hU]; exact h2.le
    rw [min_eq_right h4, max_eq_right h3]
    have key : U * Complex.normSq (z - (a + ((s / U : ℝ) : ℂ) * (b - a))) = cross (b - a) (z - a) ^ 2 := by
      have e1 : Complex.normSq (z - (a + ((s / U : ℝ) : ℂ) * (b - a)))
          = Complex.normSq (z - a) - 2 * (s / U) * s + (s / U) ^ 2 * U := by
        rw [hs, hUdef]
        generalize idot (b - a) (z - a) / Complex.normSq (b - a) = τ
        simp only [Complex.normSq_apply, idot, Complex.sub_re, Complex.sub_im, Complex.add_re,
          Complex.add_im, Complex.mul_re, Complex.mul_im, Complex.ofReal_re, Complex.ofReal_im]
        ring
      have e2 := normSq_sub_foot a b z
      rw [← hUdef, ← hs] at e2
      rw [e1]; field_simp; linarith
    rw [← key]
    constructor <;> intro h <;> nlinarith

/-- **Membership in a stadium**, in the form the code evaluates: in the closed disc around one
end, or beside the segment and within `w` of its line. The cases overlap, so a sign that is
not known does not matter as long as another case is certain. -/
theorem mem_stadiumSet_iff_union {a b z : ℂ} {w : ℝ} (hw : 0 ≤ w) (hab : a ≠ b) :
    z ∈ stadiumSet a b w ↔ Complex.normSq (z - a) ≤ w ^ 2 ∨ Complex.normSq (z - b) ≤ w ^ 2 ∨
      (0 ≤ idot (b - a) (z - a) ∧ idot (b - a) (z - b) ≤ 0 ∧
        cross (b - a) (z - a) ^ 2 ≤ w ^ 2 * Complex.normSq (b - a)) := by
  have hU : 0 < Complex.normSq (b - a) := Complex.normSq_pos.2 (sub_ne_zero.2 hab.symm)
  have hs : idot (b - a) (z - b) = idot (b - a) (z - a) - Complex.normSq (b - a) := by
    simp only [idot, Complex.normSq_apply, Complex.sub_re, Complex.sub_im]; ring
  have ha := normSq_sub_foot a b z
  have hb : Complex.normSq (b - a) * Complex.normSq (z - b) =
      idot (b - a) (z - b) ^ 2 + cross (b - a) (z - a) ^ 2 := by
    simp only [idot, cross, Complex.normSq_apply, Complex.sub_re, Complex.sub_im]; ring
  have hd : ∀ q : ℂ, Complex.normSq (z - q) ≤ w ^ 2 → dist z q ≤ w := fun q h => by
    rw [Complex.normSq_eq_norm_sq] at h
    rw [dist_eq_norm]
    exact (pow_le_pow_iff_left₀ (norm_nonneg _) hw two_ne_zero).1 h
  constructor
  · intro h
    rw [mem_stadiumSet_iff hw hab] at h
    split_ifs at h with h1 h2
    · exact Or.inl h
    · exact Or.inr (Or.inl h)
    · push Not at h1 h2
      exact Or.inr (Or.inr ⟨h1.le, by linarith, h⟩)
  · rintro (h | h | ⟨h1, h2, h3⟩)
    · exact mem_stadiumSet_iff_exists.2 ⟨a, left_mem_segment ℝ _ _, hd a h⟩
    · exact mem_stadiumSet_iff_exists.2 ⟨b, right_mem_segment ℝ _ _, hd b h⟩
    · rw [mem_stadiumSet_iff hw hab]
      split_ifs with h4 h5
      · have h0 : idot (b - a) (z - a) = 0 := le_antisymm h4 h1
        rw [h0] at ha
        nlinarith
      · have h0 : idot (b - a) (z - b) = 0 := le_antisymm h2 (by linarith)
        rw [h0] at hb
        nlinarith
      · exact h3

/-- The left normal of `[a, b]` with length `w`. -/
def normal (a b : ℂ) (w : ℝ) : ℂ := w * (dir (b - a) * Complex.I)

theorem isClosed_halfcircle (a u : ℂ) (w : ℝ) (P : ℝ → Prop) (hP : IsClosed {t | P t}) :
    IsClosed {z ∈ sphere a w | P (idot u (z - a))} :=
  isClosed_sphere.inter (hP.preimage (by fun_prop : Continuous fun z => idot u (z - a)))

/-- A point at distance `w` from `a` in a direction orthogonal to `b - a` is a corner. -/
theorem eq_corner {a b e z : ℂ} {w : ℝ} (hab : a ≠ b) (hz : z ∈ sphere e w)
    (h0 : idot (b - a) (z - e) = 0) : z = e + normal a b w ∨ z = e - normal a b w := by
  have hd : b - a ≠ 0 := sub_ne_zero.2 hab.symm
  have hn : (‖b - a‖ : ℝ) ≠ 0 := norm_ne_zero_iff.2 hd
  set u := dir (b - a) with hu
  have hu1 : u.re ^ 2 + u.im ^ 2 = 1 := by
    have := Complex.normSq_eq_norm_sq u
    rw [norm_dir, Complex.normSq_apply] at this; nlinarith
  have hbu : b - a = ‖b - a‖ * u := (norm_mul_dir _).symm
  have h1 : u.re * (z - e).re + u.im * (z - e).im = 0 := by
    have : ‖b - a‖ * (u.re * (z - e).re + u.im * (z - e).im) = 0 := by
      rw [← h0]; conv_rhs => rw [hbu]
      simp [idot]; ring
    exact (mul_eq_zero.1 this).resolve_left hn
  set v := z - e with hv
  have hvn : v.re ^ 2 + v.im ^ 2 = w ^ 2 := by
    have h2 : ‖v‖ = w := by simpa [dist_eq_norm] using hz
    have := Complex.normSq_eq_norm_sq v
    rw [h2, Complex.normSq_apply] at this; nlinarith
  -- the component of `v` along `i u`
  set k := u.re * v.im - u.im * v.re with hk
  have hk2 : k ^ 2 = w ^ 2 := by
    have : k ^ 2 + (u.re * v.re + u.im * v.im) ^ 2
        = (u.re ^ 2 + u.im ^ 2) * (v.re ^ 2 + v.im ^ 2) := by rw [hk]; ring
    rw [h1, hu1, hvn] at this; linarith
  have hvk : v = k * (u * Complex.I) := by
    apply Complex.ext
    · simp; rw [hk]; linear_combination -(v.re) * hu1 + u.re * h1
    · simp; rw [hk]; linear_combination -(v.im) * hu1 + u.im * h1
  have hz' : z = e + v := by rw [hv]; ring
  rcases sq_eq_sq_iff_eq_or_eq_neg.1 hk2 with h | h
  · left; rw [hz', hvk, h, normal]
  · right; rw [hz', hvk, h, normal]; push_cast; ring

/-- The closed neighbourhood of radius `w` of a segment: two half circles, two sides. -/
def stadiumTarget (a b : ℂ) (w : ℝ) (hw : 0 < w) (hab : a ≠ b) : Target :=
  Target.ofPieces (stadiumSet a b w)
    (by rw [stadiumSet_eq_cthickening a b hw.le]; exact isClosed_cthickening)
    (by rw [stadiumSet_eq_cthickening a b hw.le]
        exact ((convex_segment a b).cthickening w).isPreconnected)
    {a + normal a b w, a - normal a b w, b + normal a b w, b - normal a b w}
    (by
      have hn : ‖normal a b w‖ = w := by simp [normal, norm_dir, abs_of_pos hw]
      rintro z (rfl | rfl | rfl | rfl)
      · exact mem_stadiumSet_iff_exists.2 ⟨a, left_mem_segment ℝ _ _, by simp [hn]⟩
      · exact mem_stadiumSet_iff_exists.2 ⟨a, left_mem_segment ℝ _ _, by simp [hn]⟩
      · exact mem_stadiumSet_iff_exists.2 ⟨b, right_mem_segment ℝ _ _, by simp [hn]⟩
      · exact mem_stadiumSet_iff_exists.2 ⟨b, right_mem_segment ℝ _ _, by simp [hn]⟩)
    ⟨_, Or.inl rfl⟩
    [(a + normal a b w, b + normal a b w), (a - normal a b w, b - normal a b w)]
    [⟨a, w, {z ∈ sphere a w | idot (b - a) (z - a) ≤ 0}⟩,
      ⟨b, w, {z ∈ sphere b w | 0 ≤ idot (b - a) (z - b)}⟩]
    (by
      have hn : ‖normal a b w‖ = w := by simp [normal, norm_dir, abs_of_pos hw]
      simp only [List.mem_cons, List.not_mem_nil, or_false]
      rintro s (rfl | rfl) z hz <;> obtain ⟨t, ht, rfl⟩ := mem_segment_iff.1 hz <;>
        refine mem_stadiumSet_iff_exists.2 ⟨a + t * (b - a), mem_segment_iff.2 ⟨t, ht, rfl⟩, ?_⟩ <;>
        rw [dist_eq_norm] <;> refine le_of_eq (Eq.trans ?_ hn)
      · congr 1; ring
      · rw [← norm_neg]; congr 1; ring)
    (by
      simp only [List.mem_cons, List.not_mem_nil, or_false]
      rintro A (rfl | rfl)
      · refine ⟨hw, isClosed_halfcircle a (b - a) w (· ≤ 0) isClosed_Iic, fun z hz => hz.1, ?_, ?_⟩
        · rintro z ⟨hz, -⟩
          exact mem_stadiumSet_iff_exists.2 ⟨a, left_mem_segment ℝ _ _, (mem_sphere.1 hz).le⟩
        · rintro z ⟨⟨hzs, -, hz⟩, hzc⟩
          have h0 : (0 : ℝ) ≤ idot (b - a) (z - a) := by
            have hcl : IsClosed {z : ℂ | 0 ≤ idot (b - a) (z - a)} :=
              isClosed_le continuous_const (by fun_prop)
            refine closure_minimal ?_ hcl hzc
            rintro y ⟨hy, hy'⟩
            by_contra h
            exact hy' ⟨hy, (not_le.1 h).le⟩
          rcases eq_corner hab hzs (le_antisymm hz h0) with h | h <;> simp [h]
      · refine ⟨hw, isClosed_halfcircle b (b - a) w (0 ≤ ·) isClosed_Ici, fun z hz => hz.1, ?_, ?_⟩
        · rintro z ⟨hz, -⟩
          exact mem_stadiumSet_iff_exists.2 ⟨b, right_mem_segment ℝ _ _, (mem_sphere.1 hz).le⟩
        · rintro z ⟨⟨hzs, -, hz⟩, hzc⟩
          have h0 : idot (b - a) (z - b) ≤ (0 : ℝ) := by
            have hcl : IsClosed {z : ℂ | idot (b - a) (z - b) ≤ 0} :=
              isClosed_le (by fun_prop) continuous_const
            refine closure_minimal ?_ hcl hzc
            rintro y ⟨hy, hy'⟩
            by_contra h
            exact hy' ⟨hy, (not_le.1 h).le⟩
          rcases eq_corner hab hzs (le_antisymm h0 hz) with h | h <;> simp [h])
    (by
      intro z hz
      have hzT : z ∈ stadiumSet a b w := by
        have hcl : IsClosed (stadiumSet a b w) := by
          rw [stadiumSet_eq_cthickening a b hw.le]; exact isClosed_cthickening
        exact hcl.frontier_subset hz
      have hd : dist z (nearSeg a b z) = w := by
        refine le_antisymm hzT ?_
        by_contra hlt
        push Not at hlt
        refine not_mem_frontier_of_isOpen (isOpen_ball (x := nearSeg a b z) (ε := w)) ?_ hlt hz
        intro y hy
        exact mem_stadiumSet_iff_exists.2 ⟨_, nearSeg_mem a b z, (mem_ball.1 hy).le⟩
      have hU : 0 < Complex.normSq (b - a) := Complex.normSq_pos.2 (sub_ne_zero.2 hab.symm)
      have hdot : ((z - a) * conj (b - a)).re = idot (b - a) (z - a) := by simp [idot]; ring
      simp only [List.mem_cons, List.not_mem_nil, or_false, iUnion_iUnion_eq_or_left,
        iUnion_iUnion_eq_left, Set.mem_union]
      have hseg : segParam a b z = max 0 (min 1 (idot (b - a) (z - a) / Complex.normSq (b - a))) := by
        rw [segParam, hdot]
      rcases le_or_gt (idot (b - a) (z - a)) 0 with h | h
      · have : idot (b - a) (z - a) / Complex.normSq (b - a) ≤ 0 :=
          div_nonpos_of_nonpos_of_nonneg h hU.le
        rw [min_eq_right (this.trans zero_le_one), max_eq_left this] at hseg
        rw [nearSeg, hseg] at hd
        exact Or.inr (Or.inl ⟨by simpa [dist_eq_norm] using hd, h⟩)
      · rcases le_or_gt (Complex.normSq (b - a)) (idot (b - a) (z - a)) with h' | h'
        · have : 1 ≤ idot (b - a) (z - a) / Complex.normSq (b - a) := by rwa [one_le_div hU]
          rw [min_eq_left this, max_eq_right zero_le_one] at hseg
          rw [nearSeg, hseg] at hd
          refine Or.inr (Or.inr ⟨by simpa [dist_eq_norm] using hd, ?_⟩)
          have : idot (b - a) (z - b) = idot (b - a) (z - a) - Complex.normSq (b - a) := by
            simp only [idot, Complex.normSq_apply, Complex.sub_re, Complex.sub_im]; ring
          rw [this]; linarith
        · set τ := idot (b - a) (z - a) / Complex.normSq (b - a) with hτ
          have h3 : 0 ≤ τ := (div_pos h hU).le
          have h4 : τ ≤ 1 := by rw [hτ, div_le_one hU]; exact h'.le
          rw [min_eq_right h4, max_eq_right h3] at hseg
          have h0 : idot (b - a) (z - nearSeg a b z) = 0 := by
            have : idot (b - a) (z - nearSeg a b z)
                = idot (b - a) (z - a) - τ * Complex.normSq (b - a) := by
              rw [nearSeg, hseg]
              simp only [idot, Complex.normSq_apply, Complex.sub_re, Complex.sub_im,
                Complex.add_re, Complex.add_im, Complex.mul_re, Complex.mul_im,
                Complex.ofReal_re, Complex.ofReal_im]
              ring
            rw [this, hτ]; field_simp; ring
          have hc := eq_corner hab (mem_sphere.2 hd) h0
          rw [nearSeg, hseg] at hc
          left
          rcases hc with hc | hc
          · left; exact mem_segment_iff.2 ⟨τ, ⟨h3, h4⟩, by rw [hc]; ring⟩
          · right; exact mem_segment_iff.2 ⟨τ, ⟨h3, h4⟩, by rw [hc]; ring⟩)

end PadeTaylor.Geometry

end
