module

public import Mathlib
public import PadeTaylor.Geometry.Covariance

/-!
# The cover test is finite

`Target.covered_iff` reduces a cover to the points of `Target.coverTests`. Here: there are
finitely many of them, for every kind of target. Two different circles meet in at most two
points, a circle and a segment in at most two, and a circle and an ellipse in the
roots of `circleQuartic`, the polynomial solved in `src/geometry/quartic.jl`, and at most one
vertex.
-/

open Set Metric Topology Polynomial
open scoped ComplexConjugate

@[expose] public noncomputable section

namespace PadeTaylor.Geometry

theorem finite_of_two {S : Set ℂ} {u v : ℂ} (h : ∀ z ∈ S, z = u ∨ z = v) : S.Finite :=
  (Set.toFinite {u, v}).subset h

theorem finite_sphere_inter_sphere {a b : ℂ} {r₁ r₂ : ℝ} (h₁ : 0 ≤ r₁) (h₂ : 0 ≤ r₂)
    (h : sphere a r₁ ≠ sphere b r₂) : (sphere a r₁ ∩ sphere b r₂).Finite := by
  by_cases hab : a = b
  · subst hab
    convert finite_empty
    ext z
    simp only [mem_inter_iff, mem_sphere, mem_empty_iff_false, iff_false, not_and]
    intro h3 h4
    exact h (by rw [← h3, ← h4])
  · exact finite_of_two fun z hz => ((mem_sphere_inter_sphere_iff h₁ h₂ hab).1 hz).2

theorem finite_sphere_inter_segment {a p q : ℂ} {ρ : ℝ} (hρ : 0 ≤ ρ) (hpq : p ≠ q) :
    (sphere a ρ ∩ segment ℝ p q).Finite := by
  have hu : q - p ≠ 0 := sub_ne_zero.2 hpq.symm
  set k := (conj (p - a) * (q - p)).im with hk
  have hfin : {w : ℂ | w ∈ sphere (0 : ℂ) ρ ∧ (conj w * (q - p)).im = k}.Finite :=
    finite_of_two fun w hw => ((mem_sphere_inter_line_iff hρ hu).1 hw).2
  refine (hfin.image fun w => w + a).subset ?_
  rintro z ⟨hz, hs⟩
  refine ⟨z - a, ⟨by simpa [dist_eq_norm] using hz, ?_⟩, by simp⟩
  rw [segment_eq_image'] at hs
  obtain ⟨t, -, rfl⟩ := hs
  rw [hk]
  simp only [Complex.real_smul, map_sub, map_add, map_mul, Complex.conj_ofReal, Complex.mul_im,
    Complex.sub_re, Complex.sub_im, Complex.add_re, Complex.add_im, Complex.mul_re,
    Complex.conj_re, Complex.conj_im, Complex.ofReal_re, Complex.ofReal_im]
  ring

/-- **Finitely many tests.** If a target has finitely many marks and every circle enters or
leaves it at finitely many points, a family of discs has finitely many test points. -/
theorem Target.coverTests_finite {ι : Type*} [Finite ι] (T : Target) {c : ι → ℂ} {r : ι → ℝ}
    (hr : ∀ i, 0 < r i) (hm : T.marks.Finite) (he : ∀ i, (T.ends (c i) (r i)).Finite) :
    (T.coverTests c r).Finite := by
  refine ((hm.union (finite_iUnion fun i => finite_singleton _)).union
    (finite_iUnion he)).union ?_
  exact finite_iUnion fun i => finite_iUnion fun j => finite_iUnion fun h =>
    finite_sphere_inter_sphere (hr i).le (hr j).le h

/-- A target bounded by proper segments and arcs is entered and left at finitely many points. -/
theorem Target.ofPieces_ends_finite {carrier : Set ℂ} {hcl : IsClosed carrier}
    {hpre : IsPreconnected carrier} {marks : Set ℂ} {hmarks : marks ⊆ carrier}
    {hne : marks.Nonempty} {segs : List (ℂ × ℂ)} {arcs : List Arc}
    {hseg : ∀ s ∈ segs, segment ℝ s.1 s.2 ⊆ carrier}
    {harc : ∀ A ∈ arcs, 0 < A.ρ ∧ IsClosed A.γ ∧ A.γ ⊆ sphere A.a A.ρ ∧ A.γ ⊆ carrier ∧
      arcEnds A.γ A.a A.ρ ⊆ marks}
    {hfr : frontier carrier ⊆ (⋃ s ∈ segs, segment ℝ s.1 s.2) ∪ ⋃ A ∈ arcs, A.γ}
    (hproper : ∀ s ∈ segs, s.1 ≠ s.2) (a : ℂ) {ρ : ℝ} (hρ : 0 < ρ) :
    ((Target.ofPieces carrier hcl hpre marks hmarks hne segs arcs hseg harc hfr).ends a ρ).Finite := by
  have h1 : (⋃ s ∈ {s | s ∈ segs}, sphere a ρ ∩ segment ℝ s.1 s.2).Finite :=
    (List.finite_toSet segs).biUnion fun s hs => finite_sphere_inter_segment hρ.le (hproper s hs)
  have h2 : (⋃ A ∈ {A | A ∈ arcs}, ⋃ _ : sphere a ρ ≠ sphere A.a A.ρ,
      sphere a ρ ∩ sphere A.a A.ρ).Finite :=
    (List.finite_toSet arcs).biUnion fun A hA => finite_iUnion fun h =>
      finite_sphere_inter_sphere hρ.le (harc A hA).1.le h
  refine (h1.union h2).subset ?_
  rintro x ⟨hx, ⟨s, hs, hxs⟩ | ⟨A, hA, hne', hxA⟩⟩
  · exact Or.inl (mem_biUnion (show s ∈ {s | s ∈ segs} from hs) ⟨hx, hxs⟩)
  · refine Or.inr (mem_biUnion (show A ∈ {A | A ∈ arcs} from hA) ?_)
    exact mem_iUnion.2 ⟨hne'.symm, hx, (harc A hA).2.2.1 hxA⟩

/-! ### Circle and ellipse -/

/-- The quartic whose real roots are the parameters `s` at which the ellipse with half axes
`A` and `B` meets the circle with centre `(x, y)` and radius `R`. -/
def circleQuartic (A B x y R : ℝ) : ℝ[X] :=
  (C A * (1 - X ^ 2) - C x * (1 + X ^ 2)) ^ 2 + (C (2 * B) * X - C y * (1 + X ^ 2)) ^ 2 -
    C (R ^ 2) * (1 + X ^ 2) ^ 2

theorem eval_circleQuartic (A B x y R s : ℝ) : (circleQuartic A B x y R).eval s =
    (A * (1 - s ^ 2) - x * (1 + s ^ 2)) ^ 2 + (2 * B * s - y * (1 + s ^ 2)) ^ 2 -
      R ^ 2 * (1 + s ^ 2) ^ 2 := by
  simp [circleQuartic]

/-- A proper ellipse is no circle, so the quartic is not zero. -/
theorem circleQuartic_ne_zero {A B : ℝ} (hA : 0 < A) (hB : 0 < B) (hAB : B < A) (x y R : ℝ) :
    circleQuartic A B x y R ≠ 0 := by
  intro h
  have e : ∀ s, (A * (1 - s ^ 2) - x * (1 + s ^ 2)) ^ 2 + (2 * B * s - y * (1 + s ^ 2)) ^ 2 -
      R ^ 2 * (1 + s ^ 2) ^ 2 = 0 := fun s => by
    rw [← eval_circleQuartic, h, eval_zero]
  have e0 := e 0
  have e1 := e 1
  have e2 := e (-1)
  have e3 := e 2
  have e4 := e (-2)
  have hy : y = 0 := by
    have : B * y = 0 := by nlinarith
    exact (mul_eq_zero.1 this).resolve_left hB.ne'
  subst hy
  nlinarith [mul_pos hA hB, mul_pos (sub_pos.2 hAB) (add_pos hA hB)]

theorem finite_sphere_inter_frontier_ellipse {a b c : ℂ} {ρ R : ℝ} (hρ : 1 < ρ) (hab : a ≠ b) :
    (sphere c R ∩ frontier (ellipseSet a b ρ)).Finite := by
  have h0 : 0 < ρ := by linarith
  have hh : (b - a) / 2 ≠ 0 := div_ne_zero (sub_ne_zero.2 hab.symm) two_ne_zero
  set h := (b - a) / 2 with hhd
  set A := (ρ + ρ⁻¹) / 2 with hA
  set B := (ρ - ρ⁻¹) / 2 with hB
  have hi : ρ⁻¹ < 1 := inv_lt_one_of_one_lt₀ hρ
  have hi0 : 0 < ρ⁻¹ := inv_pos.2 h0
  set w₀ := (c - (a + b) / 2) / h with hw
  set P := circleQuartic A B w₀.re w₀.im (R / ‖h‖) with hP
  have hP0 : P ≠ 0 := circleQuartic_ne_zero (by positivity) (by rw [hB]; linarith)
    (by rw [hA, hB]; linarith) _ _ _
  let z : ℝ → ℂ := fun s => (a + b) / 2 + ((A * ((1 - s ^ 2) / (1 + s ^ 2)) : ℝ) +
      (B * (2 * s / (1 + s ^ 2)) : ℝ) * Complex.I) * h
  refine ((finite_singleton (ellipseVertex a b ρ (-1))).union
    ((Polynomial.finite_setOfPred_isRoot hP0).image z)).subset ?_
  rintro p ⟨hp, hpf⟩
  by_cases hv : p = ellipseVertex a b ρ (-1)
  · exact Or.inl hv
  obtain ⟨s, hs⟩ := ellipse_param hρ hab hpf hv
  refine Or.inr ⟨s, ?_, hs.symm⟩
  have hs1 : (0 : ℝ) < 1 + s ^ 2 := by positivity
  -- the distance from the centre in the coordinates of the ellipse
  have hc : c = (a + b) / 2 + w₀ * h := by rw [hw]; field_simp; ring
  have hd : p - c = (((A * ((1 - s ^ 2) / (1 + s ^ 2)) : ℝ) +
      (B * (2 * s / (1 + s ^ 2)) : ℝ) * Complex.I) - w₀) * h := by
    rw [hs, hc]; ring
  have hn : ‖((A * ((1 - s ^ 2) / (1 + s ^ 2)) : ℝ) +
      (B * (2 * s / (1 + s ^ 2)) : ℝ) * Complex.I) - w₀‖ = R / ‖h‖ := by
    rw [eq_div_iff (norm_ne_zero_iff.2 hh), ← norm_mul, ← hd, ← dist_eq_norm]
    exact hp
  have hsq := congrArg (· ^ 2) hn
  simp only [← Complex.normSq_eq_norm_sq, Complex.normSq_apply, Complex.sub_re, Complex.sub_im,
    Complex.add_re, Complex.add_im, Complex.mul_re, Complex.mul_im, Complex.ofReal_re,
    Complex.ofReal_im, Complex.I_re, Complex.I_im] at hsq
  show P.eval s = 0
  rw [hP, eval_circleQuartic]
  field_simp at hsq ⊢
  linear_combination hsq

end PadeTaylor.Geometry

end
