module

public import PadeTaylor.Approximants.MontessusResidual

/-!
# Padé denominators converge geometrically to the pole polynomial

For every Frobenius pair in the row, the denominator eventually has the
full degree. Scaling it to be monic gives geometric convergence, uniformly in
the choice of pair. In particular denominators have no zeros on a prescribed
compact set away from the poles once the numerator degree is large enough.
-/

@[expose] public section
noncomputable section

open Polynomial Filter Metric
open scoped Topology

namespace PadeTaylor.Approximants.Pade.Montessus

variable {f g : ℂ → ℂ} {n : ℕ} {D q : ℂ[X]} {r s R : ℝ} {K : Set ℂ}

theorem compact_radius (hR : 0 < R) (hK : IsCompact K) (hr : ∀ a ∈ K, ‖a‖ < R) :
    ∃ r : ℝ, 0 < r ∧ r < R ∧ ∀ a ∈ K, ‖a‖ < r := by
  obtain ⟨z, hz, hmax⟩ :=
    (hK.insert (0 : ℂ)).exists_isMaxOn (Set.insert_nonempty _ _) continuous_norm.continuousOn
  have hzR : ‖z‖ < R := by
    rcases hz with h | h
    · simpa [h] using hR
    · exact hr z h
  obtain ⟨r, hrz, hrR⟩ := exists_between hzR
  exact ⟨r, (norm_nonneg _).trans_lt hrz, hrR, fun a ha ↦
    (show ‖a‖ ≤ ‖z‖ from hmax (Set.mem_insert_of_mem _ ha)).trans_lt hrz⟩

theorem geometric_zero (hr : 0 ≤ r) (hrs : r < s) (C : ℝ) :
    Tendsto (fun m : ℕ ↦ C * (r / s) ^ m) atTop (𝓝 0) := by
  have hs := hr.trans_lt hrs
  simpa using (tendsto_pow_atTop_nhds_zero_of_lt_one (div_nonneg hr hs.le)
    ((div_lt_one hs).mpr hrs)).const_mul C

/-- Monic normalisation at the prescribed denominator degree. -/
def monicPart (n : ℕ) (q : ℂ[X]) : ℂ[X] := (q.coeff n)⁻¹ • q

theorem monicPart_degree (hq : q.natDegree = n) (hn : q ≠ 0) :
    (monicPart n q).Monic ∧ (monicPart n q).natDegree = n := by
  have hn' : q.coeff n ≠ 0 := by rw [← hq, coeff_natDegree]; exact leadingCoeff_ne_zero.mpr hn
  have he : (monicPart n q).coeff n = 1 := by
    rw [monicPart, AddMonoidAlgebra.coeff_smul_apply, smul_eq_mul, inv_mul_cancel₀ hn']
  have hd : (monicPart n q).natDegree = n :=
    natDegree_eq_of_le_of_coeff_ne_zero ((natDegree_smul_le _ _).trans hq.le)
      (by rw [he]; exact one_ne_zero)
  exact ⟨by rw [Monic, ← coeff_natDegree, hd, he], hd⟩

namespace Cleared

theorem pole_radius (h : Cleared f g D n R) :
    ∃ r : ℝ, 0 < r ∧ r < R ∧ ∀ a ∈ D.roots, ‖a‖ < r := by
  simpa only [Finset.mem_coe, Multiset.mem_toFinset] using
    compact_radius h.pos D.roots.toFinset.finite_toSet.isCompact (by simpa using h.poles)

/-- The leading coefficient eventually controls the entire coefficient norm,
uniformly over all Frobenius pairs. In particular the degree is eventually `n`. -/
theorem full_degree (h : Cleared f g D n R) :
    ∀ᶠ m : ℕ in atTop, ∀ {p q : ℂ[X]}, Pair (jet f 0) m n p q →
      q.natDegree = n ∧ ‖coeffs n q‖ ≤ 2 * ‖coeffs n D‖ * ‖q.coeff n‖ := by
  obtain ⟨r, hr, hrR, ha⟩ := h.pole_radius
  obtain ⟨s, hrs, hs⟩ := exists_between hrR
  obtain ⟨C, _, hC⟩ := h.relative_bound hr.le ha hrs hs
  filter_upwards [(geometric_zero hr.le hrs C).eventually
    (gt_mem_nhds (show (0 : ℝ) < 1 / 2 by norm_num))] with m hm
  intro p q hp
  have hq : 0 < ‖coeffs n q‖ := norm_pos_iff.mpr (coeffs_ne_zero hp.right hp.ne)
  have he := (hC hp).trans (mul_le_mul_of_nonneg_right hm.le hq.le)
  rw [map_sub, map_smul] at he
  have hb := (norm_sub_norm_le (coeffs n q) (q.coeff n • coeffs n D)).trans he
  rw [norm_smul] at hb
  have hle : ‖coeffs n q‖ ≤ 2 * ‖coeffs n D‖ * ‖q.coeff n‖ := by linarith
  refine ⟨natDegree_eq_of_le_of_coeff_ne_zero hp.right (fun hn ↦ ?_), hle⟩
  rw [hn, norm_zero, mul_zero] at hle
  exact hq.not_ge hle

/-- De Montessus' geometric denominator estimate. Any `r` strictly enclosing
the poles and any `s` between `r` and the radius of meromorphy give rate `r/s`. -/
theorem denominator_bound (h : Cleared f g D n R) (hr : 0 ≤ r)
    (ha : ∀ a ∈ D.roots, ‖a‖ < r) (hrs : r < s) (hs : s < R) :
    ∃ C : ℝ, 0 ≤ C ∧ ∀ᶠ m : ℕ in atTop, ∀ {p q : ℂ[X]}, Pair (jet f 0) m n p q →
      q.natDegree = n ∧ ‖coeffs n (monicPart n q - D)‖ ≤ C * (r / s) ^ m := by
  obtain ⟨A, hA, H⟩ := h.relative_bound hr ha hrs hs
  have hs0 := hr.trans_lt hrs
  refine ⟨A * (2 * ‖coeffs n D‖), by positivity, ?_⟩
  filter_upwards [h.full_degree] with m hm
  intro p q hp
  obtain ⟨hd, hle⟩ := hm hp
  have hn : q.coeff n ≠ 0 := by rw [← hd, coeff_natDegree]; exact leadingCoeff_ne_zero.mpr hp.ne
  have he : monicPart n q - D = (q.coeff n)⁻¹ • (q - q.coeff n • D) := by
    rw [monicPart, smul_sub, inv_smul_smul₀ hn]
  refine ⟨hd, ?_⟩
  rw [he, map_smul, norm_smul, norm_inv, inv_mul_le_iff₀ (norm_pos_iff.mpr hn)]
  calc
    _ ≤ A * (r / s) ^ m * ‖coeffs n q‖ := H hp
    _ ≤ A * (r / s) ^ m * (2 * ‖coeffs n D‖ * ‖q.coeff n‖) :=
      mul_le_mul_of_nonneg_left hle (by positivity)
    _ = _ := by ring

/-- The monic denominator coefficients converge to the coefficients of the
pole polynomial, uniformly in the choice of a Padé pair. -/
theorem denominator_close (h : Cleared f g D n R) {ε : ℝ} (hε : 0 < ε) :
    ∀ᶠ m : ℕ in atTop, ∀ {p q : ℂ[X]}, Pair (jet f 0) m n p q →
      q.natDegree = n ∧ ‖coeffs n (monicPart n q - D)‖ < ε := by
  obtain ⟨r, hr, hrR, ha⟩ := h.pole_radius
  obtain ⟨s, hrs, hs⟩ := exists_between hrR
  obtain ⟨C, _, hC⟩ := h.denominator_bound hr.le ha hrs hs
  filter_upwards [hC, (geometric_zero hr.le hrs C).eventually (gt_mem_nhds hε)] with m hm hlt
  exact fun hp ↦ ⟨(hm hp).1, (hm hp).2.trans_lt hlt⟩

theorem min_denominator (hK : IsCompact K) (hD : ∀ z ∈ K, D.eval z ≠ 0) :
    ∃ c : ℝ, 0 < c ∧ ∀ z ∈ K, c ≤ ‖D.eval z‖ := by
  rcases K.eq_empty_or_nonempty with h | h
  · exact ⟨1, one_pos, by simp [h]⟩
  obtain ⟨z, hz, hmin⟩ := hK.exists_isMinOn h D.continuous.norm.continuousOn
  exact ⟨_, norm_pos_iff.mpr (hD z hz), fun _ hw ↦ hmin hw⟩

/-- On every compact set avoiding the zeros of `D`, the denominator is
eventually nonzero and its value controls its entire coefficient norm. -/
theorem away_bound (h : Cleared f g D n R) (hK : IsCompact K)
    (hD : ∀ z ∈ K, D.eval z ≠ 0) :
    ∃ B : ℝ, 0 ≤ B ∧ ∀ᶠ m : ℕ in atTop, ∀ {p q : ℂ[X]}, Pair (jet f 0) m n p q →
      ∀ z ∈ K, q.eval z ≠ 0 ∧ ‖coeffs n q‖ ≤ B * ‖q.eval z‖ := by
  obtain ⟨c, hc, hmin⟩ := min_denominator hK hD
  obtain ⟨T, hT⟩ := hK.exists_bound_of_continuousOn continuous_id.continuousOn
  let L := ∑ i ∈ Finset.range (n + 1), max T 0 ^ i
  have hL : 0 ≤ L := Finset.sum_nonneg fun _ _ ↦ by positivity
  have hε : 0 < c / 2 / (L + 1) := by positivity
  refine ⟨2 * ‖coeffs n D‖ / (c / 2), by positivity, ?_⟩
  filter_upwards [h.full_degree, h.denominator_close hε] with m hm ht
  intro p q hp z hz
  obtain ⟨hd, hle⟩ := hm hp
  have hn : q.coeff n ≠ 0 := by rw [← hd, coeff_natDegree]; exact leadingCoeff_ne_zero.mpr hp.ne
  have hdeg : (monicPart n q - D).natDegree ≤ n :=
    (natDegree_sub_le _ _).trans (max_le (monicPart_degree hd hp.ne).2.le h.degree.le)
  have he : ‖(monicPart n q).eval z - D.eval z‖ ≤ c / 2 := by
    rw [← eval_sub]
    calc
      _ ≤ ‖coeffs n (monicPart n q - D)‖ * L :=
        eval_le hdeg ((hT z hz).trans (le_max_left _ _))
      _ ≤ c / 2 / (L + 1) * (L + 1) :=
        mul_le_mul (ht hp).2.le (by linarith) hL hε.le
      _ = _ := div_mul_cancel₀ _ (by positivity)
  have hlo : c / 2 ≤ ‖(monicPart n q).eval z‖ := by
    have := norm_sub_norm_le (D.eval z) ((monicPart n q).eval z)
    rw [norm_sub_rev] at this
    linarith [hmin z hz]
  rw [monicPart, eval_smul, norm_smul, norm_inv, le_inv_mul_iff₀ (norm_pos_iff.mpr hn)] at hlo
  have hh : 0 < c / 2 := by positivity
  refine ⟨norm_pos_iff.mp ((mul_pos (norm_pos_iff.mpr hn) hh).trans_le hlo), hle.trans ?_⟩
  rw [div_mul_eq_mul_div, le_div_iff₀ hh, mul_assoc]
  exact mul_le_mul_of_nonneg_left hlo (by positivity)

end Cleared
end PadeTaylor.Approximants.Pade.Montessus
