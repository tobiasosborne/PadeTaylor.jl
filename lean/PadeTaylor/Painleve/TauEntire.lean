module

public import PadeTaylor.Painleve.TauDiscs

/-!
# Entire τ functions from prescribed principal parts

Local polar information is sufficient. There is no global bound on the number, spacing or
growth of the poles. On every bounded disc only finitely many have to be removed. The same
normalization at the centre makes all these disc constructions agree.
-/

@[expose] public section
noncomputable section
open Filter Metric Set
open scoped Topology

namespace PadeTaylor.Painleve

variable {u E : ℂ → ℂ} {b : ℂ} {r : ℝ} {κ : ℂ}

private theorem exists_tau_ball (n : ℕ) (ord : ℂ → ℕ) (hb : AnalyticAt ℂ u b)
    (hp : ∀ a, ¬ AnalyticAt ℂ u a → HasLogPole u n (ord a) a)
    (init : ℕ → ℂ) (hr : 0 < r) :
    ∃ f : ℂ → ℂ, AnalyticOnNhd ℂ f (ball b r) ∧ f b = 1 ∧
      (∀ j < n, iteratedDeriv j (logDeriv f) b = init j) ∧
      (∀ z ∈ ball b r, AnalyticAt ℂ u z → f z ≠ 0 ∧ iteratedDeriv n (logDeriv f) z = u z) ∧
      ∀ z ∈ ball b r, ¬ AnalyticAt ℂ u z → analyticOrderAt f z = ord z := by
  classical
  have hm : MeromorphicOn u (closedBall b r) := by
    intro a _
    by_cases h : AnalyticAt ℂ u a
    · exact h.meromorphicAt
    · exact (hp a h).meromorphicAt
  have hfin : (closedBall b r \ {z | AnalyticAt ℂ u z}).Finite :=
    (isCompact_closedBall b r).finite_sdiff_of_mem_codiscreteWithin
      (MeromorphicOn.eventually_codiscreteWithin_analyticAt _ hm)
  let s := hfin.toFinset
  have hs {z} : z ∈ s ↔ z ∈ closedBall b r ∧ ¬ AnalyticAt ℂ u z := hfin.mem_toFinset
  have hbs : b ∉ s := fun ha ↦ (hs.mp ha).2 hb
  have hreg (z) (hz : z ∈ ball b r) (ha : z ∉ s) : AnalyticAt ℂ u z :=
    by_contra fun h ↦ ha (hs.mpr ⟨ball_subset_closedBall hz, h⟩)
  obtain ⟨f, hf, hf₀, hi, he, ho⟩ := exists_tau_finite n ord hr s hbs hreg
    (fun z hz ↦ hp z (hs.mp hz).2) init
  exact ⟨f, hf, hf₀, hi, fun z hz ha ↦ he z hz (fun h ↦ (hs.mp h).2 ha),
    fun z hz ha ↦ ho z hz (hs.mpr ⟨ball_subset_closedBall hz, ha⟩)⟩

/-- If every singularity has the polar part of the height-`n+1` logarithmic derivative
of a zero of prescribed order, there is a unique entire τ realizing the density,
with τ(b) = 1 and any prescribed lower logarithmic jet at the regular point b.
Its zeros have exactly the prescribed orders and it has no other zeros. -/
theorem existsUnique_tau_normalized (n : ℕ) (ord : ℂ → ℕ) (hb : AnalyticAt ℂ u b)
    (hp : ∀ a, ¬ AnalyticAt ℂ u a → HasLogPole u n (ord a) a) (init : ℕ → ℂ) :
    ∃! f : ℂ → ℂ, Differentiable ℂ f ∧ f b = 1 ∧
      (∀ j < n, iteratedDeriv j (logDeriv f) b = init j) ∧
      (∀ z, AnalyticAt ℂ u z → f z ≠ 0 ∧ iteratedDeriv n (logDeriv f) z = u z) ∧
      ∀ z, ¬ AnalyticAt ℂ u z → analyticOrderAt f z = ord z := by
  classical
  choose f ha h₀ hi he ho using fun r : {r : ℝ // 0 < r} ↦
    exists_tau_ball n ord hb hp init r.property
  let R (z : ℂ) : {r : ℝ // 0 < r} := ⟨dist z b + 1, by positivity⟩
  have hR (z : ℂ) : z ∈ ball b (R z).val := by simp [R, mem_ball]
  let F (z : ℂ) := f (R z) z
  have agrees (r : {r : ℝ // 0 < r}) : EqOn F (f r) (ball b r.val) := by
    intro z hz
    have hc := ((convex_ball b (R z).val).inter (convex_ball b r.val)).isPreconnected
    have hbr : b ∈ ball b (R z).val ∩ ball b r.val :=
      ⟨mem_ball_self (R z).property, mem_ball_self r.property⟩
    refine tau_eqOn_of_density (n := n) hc hbr
      ((ha (R z)).mono inter_subset_left) ((ha r).mono inter_subset_right)
      (by simp [h₀]) ((h₀ _).trans (h₀ _).symm)
      (fun j hj ↦ (hi _ j hj).trans (hi _ j hj).symm) ?_ ⟨hR z, hz⟩
    filter_upwards [isOpen_ball.mem_nhds hbr.1, isOpen_ball.mem_nhds hbr.2,
      hb.eventually_analyticAt] with w hw hw' hwA
    exact (he _ w hw hwA).2.trans (he _ w hw' hwA).2.symm
  have near (z : ℂ) : F =ᶠ[𝓝 z] f (R z) :=
    (isOpen_ball.eventually_mem (hR z)).mono fun _ hz ↦ agrees _ hz
  have hF (z : ℂ) : AnalyticAt ℂ F z := (ha (R z) z (hR z)).congr (near z).symm
  have hF₀ : F b = 1 := h₀ _
  have hFi (j : ℕ) (hj : j < n) : iteratedDeriv j (logDeriv F) b = init j :=
    ((logDeriv_congr_nhds (near b)).iteratedDeriv_eq j).trans (hi _ j hj)
  have hFe (z : ℂ) (hz : AnalyticAt ℂ u z) :
      F z ≠ 0 ∧ iteratedDeriv n (logDeriv F) z = u z :=
    ⟨(he (R z) z (hR z) hz).1, ((logDeriv_congr_nhds (near z)).iteratedDeriv_eq n).trans
      (he (R z) z (hR z) hz).2⟩
  refine ⟨F, ⟨fun z ↦ (hF z).differentiableAt, hF₀, hFi, hFe, fun z hz ↦
    (analyticOrderAt_congr (near z)).trans (ho (R z) z (hR z) hz)⟩, ?_⟩
  rintro g ⟨hg, hg₀, hgi, hge, _⟩
  have germ : iteratedDeriv n (logDeriv g) =ᶠ[𝓝 b] iteratedDeriv n (logDeriv F) :=
    hb.eventually_analyticAt.mono fun z hz ↦ (hge z hz).2.trans (hFe z hz).2.symm
  exact funext fun z ↦ tau_eqOn_of_density isPreconnected_univ (mem_univ b)
    (fun w _ ↦ hg.analyticAt w) (fun w _ ↦ hF w) (hge b hb).1 (hg₀.trans hF₀.symm)
    (fun j hj ↦ (hgi j hj).trans (hFi j hj).symm) germ (mem_univ z)

/-- Entire τ for `LogDensity(Val(n+1), κ, E)`. At a pole of multiplicity parameter m
the only polar term must be κ m (-1)ⁿ n! / (z-a)^(n+1). The prescribed function E can
be any entire function. The normalization is exactly that of the local kernel. -/
theorem exists_logDensity_tau (n : ℕ) (ord : ℂ → ℕ) (hκ : κ ≠ 0) (hE : Differentiable ℂ E)
    (hb : AnalyticAt ℂ u b)
    (hp : ∀ a, ¬ AnalyticAt ℂ u a → ∃ g : ℂ → ℂ, AnalyticAt ℂ g a ∧
      u =ᶠ[𝓝[≠] a] fun z ↦ κ * logPolarPart n (ord a) a z + g z) :
    ∃! f : ℂ → ℂ, Differentiable ℂ f ∧ f b = 1 ∧
      (∀ j < n, iteratedDeriv j (logDeriv f) b = 0) ∧
      (∀ z, AnalyticAt ℂ u z → f z ≠ 0 ∧ u z = κ * iteratedDeriv n (logDeriv f) z + E z) ∧
      ∀ z, ¬ AnalyticAt ℂ u z → analyticOrderAt f z = ord z := by
  let v : ℂ → ℂ := fun z ↦ (u z - E z) / κ
  have h₁ (z) : AnalyticAt ℂ u z → AnalyticAt ℂ v z :=
    fun h ↦ (h.sub (hE.analyticAt z)).div analyticAt_const hκ
  have h₂ (z) (h : AnalyticAt ℂ v z) : AnalyticAt ℂ u z := by
    have he : u = fun w ↦ κ * v w + E w := by
      funext w
      simp [v, mul_div_cancel₀ _ hκ]
    rw [he]
    exact (analyticAt_const.mul h).add (hE.analyticAt z)
  have hv (a) (ha : ¬ AnalyticAt ℂ v a) : HasLogPole v n (ord a) a := by
    obtain ⟨g, hg, he⟩ := hp a (mt (h₁ a) ha)
    refine ⟨fun z ↦ (g z - E z) / κ, (hg.sub (hE.analyticAt a)).div analyticAt_const hκ, ?_⟩
    filter_upwards [he] with z hz
    simp [v, hz, add_sub_assoc, add_div, mul_div_cancel_left₀ _ hκ]
  obtain ⟨f, ⟨hf, hf₀, hi, he, ho⟩, huniq⟩ :=
    existsUnique_tau_normalized n ord (h₁ b hb) hv (fun _ ↦ 0)
  refine ⟨f, ⟨hf, hf₀, hi, ?_, fun z hz ↦ ho z (mt (h₂ z) hz)⟩, ?_⟩
  · intro z hz
    obtain ⟨hn, h⟩ := he z (h₁ z hz)
    exact ⟨hn, by rw [h]; simp [v, mul_div_cancel₀ _ hκ]⟩
  · rintro g ⟨hg, hg₀, hgi, hge, hgo⟩
    refine huniq g ⟨hg, hg₀, hgi, ?_, fun z hz ↦ hgo z (mt (h₁ z) hz)⟩
    intro z hz
    obtain ⟨hn, h⟩ := hge z (h₂ z hz)
    exact ⟨hn, by simp [v, h, mul_div_cancel_left₀ _ hκ]⟩

end PadeTaylor.Painleve
