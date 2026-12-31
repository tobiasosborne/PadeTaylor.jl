module

public import PadeTaylor.Painleve.TauDensity

/-!
# Constructing τ on a disc containing poles

Remove one polar term at a time. Each becomes a power of a linear factor of τ. The remaining
regular density is integrated on the whole disc, so there is no contour or logarithm to choose.
-/

@[expose] public section
noncomputable section
open Filter Metric Set
open scoped Topology

namespace PadeTaylor.Painleve

variable {u : ℂ → ℂ} {a b z : ℂ} {n m : ℕ} {r : ℝ}

theorem HasLogPole.meromorphicAt (hp : HasLogPole u n m a) : MeromorphicAt u a := by
  obtain ⟨g, hg, he⟩ := hp
  have hl : MeromorphicAt (logPolarPart n m a) a := by
    unfold logPolarPart
    fun_prop
  exact (hl.add hg.meromorphicAt).congr he.symm

/-- Subtract the single prescribed polar term and fill in its removable singularity. -/
theorem HasLogPole.remove (hp : HasLogPole u n m a) :
    ∃ v : ℂ → ℂ, AnalyticAt ℂ v a ∧ ∀ z ≠ a, v z = u z - logPolarPart n m a z := by
  classical
  obtain ⟨g, hg, he⟩ := hp
  let v : ℂ → ℂ := fun z ↦ if z = a then g a else u z - logPolarPart n m a z
  refine ⟨v, hg.congr ?_, fun _ hz ↦ ite_eq_right hz⟩
  filter_upwards [eventually_nhdsWithin_iff.mp he] with z hz
  by_cases h : z = a
  · simp [v, h]
  · simp [v, h, hz h]

private theorem log_factor (m : ℕ) (a c : ℂ) (hc : c ≠ 0) :
    ∀ n z, iteratedDeriv n (logDeriv fun w : ℂ ↦ c * (w - a) ^ m) z =
      logPolarPart n m a z := by
  have h : (logDeriv fun w : ℂ ↦ c * (w - a) ^ m) =
      logDeriv (fun w : ℂ ↦ (w - a) ^ m) :=
    funext fun w ↦ logDeriv_const_mul w c hc
  intro n z
  rw [h, logPolarPart_eq_logDeriv]

/-- Given the nonanalytic points in a disc and their full principal parts, realize the
density as a logarithmic derivative. The prescribed multiplicities are the exact vanishing
orders. The lower logarithmic jet at the centre is arbitrary. -/
theorem exists_tau_finite (n : ℕ) (ord : ℂ → ℕ) (hr : 0 < r)
    (s : Finset ℂ) (hb : b ∉ s) (ha : ∀ z ∈ ball b r, z ∉ s → AnalyticAt ℂ u z)
    (hp : ∀ z ∈ s, HasLogPole u n (ord z) z) (init : ℕ → ℂ) :
    ∃ f : ℂ → ℂ, AnalyticOnNhd ℂ f (ball b r) ∧ f b = 1 ∧
      (∀ j < n, iteratedDeriv j (logDeriv f) b = init j) ∧
      (∀ z ∈ ball b r, z ∉ s → f z ≠ 0 ∧ iteratedDeriv n (logDeriv f) z = u z) ∧
      ∀ z ∈ ball b r, z ∈ s → analyticOrderAt f z = ord z := by
  classical
  induction s using Finset.induction_on generalizing u init with
  | empty =>
    obtain ⟨f, hf, hf₀, hn, he, hi⟩ := exists_tau_of_analyticOnNhd n init hr
      (show AnalyticOnNhd ℂ u (ball b r) from fun z hz ↦ ha z hz (by simp))
    exact ⟨f, hf, hf₀, hi, fun z hz _ ↦ ⟨hn z, he hz⟩, by simp⟩
  | @insert a s has ih =>
    obtain ⟨v, hv, hve⟩ := (hp a (Finset.mem_insert_self _ _)).remove
    have hve' {z : ℂ} (h : z ≠ a) : v =ᶠ[𝓝 z] u - logPolarPart n (ord a) a :=
      (eventually_ne_nhds h).mono fun w hw ↦ hve w hw
    have hvreg (z) (hz : z ∈ ball b r) (hs : z ∉ s) : AnalyticAt ℂ v z := by
      obtain rfl | h := eq_or_ne z a
      · exact hv
      · exact ((ha z hz (by simp [hs, h])).sub (logPolarPart_analytic _ _ h)).congr (hve' h).symm
    have hvpole (z) (hz : z ∈ s) : HasLogPole v n (ord z) z := by
      have h : z ≠ a := by rintro rfl; contradiction
      obtain ⟨g, hg, he⟩ := hp z (Finset.mem_insert_of_mem hz)
      refine ⟨g - logPolarPart n (ord a) a, hg.sub (logPolarPart_analytic _ _ h), ?_⟩
      filter_upwards [he, nhdsWithin_le_nhds (hve' h)] with w hw hw'
      simp only [hw', Pi.sub_apply, hw, add_sub_assoc]
    have hba : b ≠ a := fun e ↦ hb (Finset.mem_insert.mpr (.inl e))
    have hbs : b ∉ s := fun h ↦ hb (Finset.mem_insert_of_mem h)
    obtain ⟨f, hf, hf₀, hi, hreg, hpole⟩ := ih hbs hvreg hvpole
      (fun j ↦ init j - logPolarPart j (ord a) a b)
    let c := ((b - a) ^ ord a)⁻¹
    have hc : c ≠ 0 := inv_ne_zero (pow_ne_zero _ (sub_ne_zero.mpr hba))
    let p : ℂ → ℂ := fun w ↦ c * (w - a) ^ ord a
    have hpa (z : ℂ) : AnalyticAt ℂ p z :=
      analyticAt_const.mul ((analyticAt_id.sub analyticAt_const).pow _)
    have hpn {z : ℂ} (h : z ≠ a) : p z ≠ 0 :=
      mul_ne_zero hc (pow_ne_zero _ (sub_ne_zero.mpr h))
    have hmul (j : ℕ) (z : ℂ) (hz : z ∈ ball b r) (hza : z ≠ a) (hs : z ∉ s) :
        iteratedDeriv j (logDeriv (p * f)) z =
          logPolarPart j (ord a) a z + iteratedDeriv j (logDeriv f) z := by
      rw [iterated_logDeriv_mul j (hpa z) (hf z hz) (hpn hza) (hreg z hz hs).1,
        log_factor (ord a) a c hc j z]
    refine ⟨p * f, fun z hz ↦ (hpa z).mul (hf z hz), ?_, ?_, ?_, ?_⟩
    · rw [Pi.mul_apply, hf₀, mul_one]
      exact inv_mul_cancel₀ (pow_ne_zero _ (sub_ne_zero.mpr hba))
    · intro j hj
      rw [hmul j b (mem_ball_self hr) hba hbs, hi j hj, add_sub_cancel]
    · intro z hz hs
      rw [Finset.mem_insert, not_or] at hs
      refine ⟨mul_ne_zero (hpn hs.1) (hreg z hz hs.2).1, ?_⟩
      rw [hmul n z hz hs.1 hs.2, (hreg z hz hs.2).2, hve z hs.1, add_sub_cancel]
    · intro z hz hs
      rw [analyticOrderAt_mul (hpa z) (hf z hz)]
      rcases Finset.mem_insert.mp hs with rfl | h
      · rw [((hf _ hz).analyticOrderAt_eq_zero.mpr (hreg _ hz has).1), add_zero]
        apply (hpa _).analyticOrderAt_eq_natCast.mpr
        exact ⟨fun _ ↦ c, analyticAt_const, hc, Eventually.of_forall fun _ ↦ mul_comm _ _⟩
      · have hza : z ≠ a := by rintro rfl; contradiction
        rw [(hpa z).analyticOrderAt_eq_zero.mpr (hpn hza), zero_add, hpole z hz h]

end PadeTaylor.Painleve
