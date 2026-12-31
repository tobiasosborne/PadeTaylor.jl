module

public import PadeTaylor.Approximants.MontessusDenominator
import all PadeTaylor.Approximants.Pade  -- unfold First in the eventual reduction proof

/-!
# De Montessus' geometric convergence theorem in cleared form

The bounds hold simultaneously for **all** Frobenius pairs of a given index.
They imply convergence for any choice of representatives, even if the earlier
entries are defective. All sufficiently late entries are reduced, so their
denominator roots are genuine poles.
-/

@[expose] public section
noncomputable section

open Polynomial Filter Metric
open scoped Topology

namespace PadeTaylor.Approximants.Pade.Montessus.Cleared

variable {f g : ℂ → ℂ} {n : ℕ} {D : ℂ[X]} {r s R : ℝ} {K : Set ℂ}

/-- All sufficiently late Frobenius pairs have full denominator degree, no
defect at the centre, and coprime numerator and denominator. -/
theorem reduced (h : Cleared f g D n R) :
    ∀ᶠ m : ℕ in atTop, ∀ {p q : ℂ[X]}, Pair (jet f 0) m n p q →
      q.natDegree = n ∧ q.coeff 0 ≠ 0 ∧ IsCoprime p q := by
  obtain ⟨_, _, hc⟩ := h.away_bound (K := {0}) isCompact_singleton (by simpa using h.regular)
  filter_upwards [h.full_degree, hc] with m hd ha
  intro p q hp
  have hn : q.coeff 0 ≠ 0 := by
    rw [coeff_zero_eq_eval_zero]
    exact (ha hp 0 rfl).1
  have hf : First (jet f 0) m n q := fun a b hb ↦ (hd hp).1.le.trans (hd hb).1.ge
  exact ⟨(hd hp).1, hn,
    (strip hp hf (d := 0) (a := p) (b := q) (by simp) (by simp) hn).1⟩

/-- De Montessus' geometric rate on compact sets. For any compact set
contained in the closed disc of radius `r` and disjoint from the poles,
every `r < s < R` gives a uniform bound `C (r/s)^m` on all late entries.
There is no requirement that the poles themselves lie within radius `s`. -/
theorem geometric (h : Cleared f g D n R) (hK : IsCompact K)
    (hD : ∀ z ∈ K, D.eval z ≠ 0) (hr : 0 ≤ r) (hKr : ∀ z ∈ K, ‖z‖ ≤ r)
    (hrs : r < s) (hs : s < R) :
    ∃ C : ℝ, 0 ≤ C ∧ ∀ᶠ m : ℕ in atTop, ∀ {p q : ℂ[X]}, Pair (jet f 0) m n p q →
      ∀ z ∈ K, q.eval z ≠ 0 ∧ ‖f z - p.eval z / q.eval z‖ ≤ C * (r / s) ^ m := by
  obtain ⟨c, hc, hmin⟩ := min_denominator hK hD
  obtain ⟨B, hB, hq⟩ := h.away_bound hK hD
  obtain ⟨A, hA, he⟩ := h.residual_bound hr hrs hs
  have hs0 := hr.trans_lt hrs
  refine ⟨A * B / c, by positivity, ?_⟩
  filter_upwards [hq] with m hm
  intro p q hp z hz
  obtain ⟨hn, hnorm⟩ := hm hp z hz
  have hdiv : g z = D.eval z * f z := h.eq z (by
    simpa [mem_ball] using (hKr z hz).trans_lt (hrs.trans hs)) (hD z hz)
  have hid : (f z - p.eval z / q.eval z) * D.eval z * q.eval z =
      (q.eval * g - D.eval * p.eval) z := by
    rw [Pi.sub_apply, Pi.mul_apply, Pi.mul_apply, hdiv]
    field_simp
  refine ⟨hn, ?_⟩
  rw [div_mul_eq_mul_div, le_div_iff₀ hc]
  apply le_of_mul_le_mul_right _ (norm_pos_iff.mpr hn)
  calc
    _ ≤ ‖f z - p.eval z / q.eval z‖ * ‖D.eval z‖ * ‖q.eval z‖ := by
      exact mul_le_mul_of_nonneg_right
        (mul_le_mul_of_nonneg_left (hmin z hz) (norm_nonneg _)) (norm_nonneg _)
    _ = ‖(q.eval * g - D.eval * p.eval) z‖ := by rw [← norm_mul, ← norm_mul, hid]
    _ ≤ A * (r / s) ^ m * ‖coeffs n q‖ := he hp z (hKr z hz)
    _ ≤ A * (r / s) ^ m * (B * ‖q.eval z‖) :=
      mul_le_mul_of_nonneg_left hnorm (by positivity)
    _ = _ := by ring

/-- Every choice of entries of the row converges uniformly on compact
subsets of the disc avoiding the roots of the exact denominator. -/
theorem uniform (h : Cleared f g D n R) {p q : ℕ → ℂ[X]}
    (hp : ∀ m, Pair (jet f 0) m n (p m) (q m)) (hK : IsCompact K)
    (hKR : K ⊆ ball (0 : ℂ) R) (hD : ∀ z ∈ K, D.eval z ≠ 0) :
    TendstoUniformlyOn (fun m z ↦ (p m).eval z / (q m).eval z) f atTop K := by
  obtain ⟨r, hr, hrR, hKr⟩ := compact_radius h.pos hK
    (fun z hz ↦ by simpa [mem_ball] using hKR hz)
  obtain ⟨s, hrs, hs⟩ := exists_between hrR
  obtain ⟨C, _, hc⟩ := h.geometric hK hD hr.le (fun z hz ↦ (hKr z hz).le) hrs hs
  refine Metric.tendstoUniformlyOn_iff.mpr fun ε hε ↦ ?_
  filter_upwards [hc, (geometric_zero hr.le hrs C).eventually (gt_mem_nhds hε)] with m hm hlt
  intro z hz
  rw [dist_eq_norm]
  exact (hm (hp m) z hz).2.trans_lt hlt

end PadeTaylor.Approximants.Pade.Montessus.Cleared
