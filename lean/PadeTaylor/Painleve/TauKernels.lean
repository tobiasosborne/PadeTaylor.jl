module

public import PadeTaylor.Painleve.TauEntire
public import PadeTaylor.Charts.Meromorphic

/-!
# Simple and double pole kernels

The fixed-residue kernel and the unit double-pole kernel are the height-one and height-two
instances of the entire logarithmic density construction. For the latter the normalized
meromorphic section is exactly the image under the package's τ morphism, poles included.
-/

@[expose] public section
noncomputable section
open Filter Set TopologicalSpace
open scoped Topology

namespace PadeTaylor.Painleve

variable {u : ℂ → ℂ} {b κ : ℂ}

/-- For simple poles of one fixed nonzero residue κ, there is a unique entire τ
with τ(b) = 1, simple zeros at all the poles, no other zeros and u = κ τ′/τ elsewhere. -/
theorem exists_simplePole_tau (hκ : κ ≠ 0) (hb : AnalyticAt ℂ u b)
    (hp : ∀ a, ¬ AnalyticAt ℂ u a → ∃ g : ℂ → ℂ, AnalyticAt ℂ g a ∧
      u =ᶠ[𝓝[≠] a] fun z ↦ κ / (z - a) + g z) :
    ∃! f : ℂ → ℂ, Differentiable ℂ f ∧ f b = 1 ∧
      (∀ z, AnalyticAt ℂ u z → f z ≠ 0 ∧ u z = κ * logDeriv f z) ∧
      ∀ a, ¬ AnalyticAt ℂ u a → analyticOrderAt f a = 1 := by
  have he := exists_logDensity_tau 0 (fun _ ↦ 1) hκ
    (differentiable_const (𝕜 := ℂ) (0 : ℂ)) hb (by
      intro a ha
      simpa [logPolarPart, div_eq_mul_inv] using hp a ha)
  simpa using he

/-- For unit double poles with zero residue, there is a unique entire τ normalized by
τ(b) = 1 and τ′(b) = 0. Its zeros are simple and precisely the poles, and at every regular
point the solution is the branch-free negative second logarithmic derivative of τ. -/
theorem exists_doublePole_tau (hb : AnalyticAt ℂ u b)
    (hp : ∀ a, ¬ AnalyticAt ℂ u a → ∃ g : ℂ → ℂ, AnalyticAt ℂ g a ∧
      u =ᶠ[𝓝[≠] a] fun z ↦ 1 / (z - a) ^ 2 + g z) :
    ∃! f : ℂ → ℂ, Differentiable ℂ f ∧ f b = 1 ∧ deriv f b = 0 ∧
      (∀ z, AnalyticAt ℂ u z → f z ≠ 0 ∧ u z = tau f z) ∧
      ∀ a, ¬ AnalyticAt ℂ u a → analyticOrderAt f a = 1 := by
  have he := exists_logDensity_tau 1 (fun _ ↦ 1) (show (-1 : ℂ) ≠ 0 by simp)
    (differentiable_const (𝕜 := ℂ) (0 : ℂ)) hb (by
      intro a ha
      simpa [logPolarPart, neg_div] using hp a ha)
  refine (existsUnique_congr ?_).mp he
  intro f
  refine and_congr_right fun _ ↦ and_congr_right fun h ↦ ?_
  simp [tau, logDeriv, iteratedDeriv_succ, h]

theorem tauMero_germ {U : Opens Plane} (t : Sec (hol ℂ) U) (hb : b ∈ U)
    (hn : rep t.val b ≠ 0) :
    rep (mapSec tauMero t).val =ᶠ[𝓝 b] tau (rep t.val) := by
  filter_upwards [U.isOpen.mem_nhds hb, (analytic t b hb).continuousAt.eventually_ne hn]
    with z hz hne
  rw [rep_eq _ hz] at hne ⊢
  exact tauMero_apply t ⟨z, hz⟩ hne

/-- On a connected open, two normalized τ sections with the same meromorphic image agree,
even when the open contains zeros of τ. -/
theorem tauMero_inj_normalized {U : Opens Plane} (hc : IsPreconnected (U : Set ℂ)) (hb : b ∈ U)
    {s t : Sec (hol ℂ) U}
    (hs : rep s.val b = 1) (ht : rep t.val b = 1)
    (hd : deriv (rep s.val) b = deriv (rep t.val) b)
    (h : mapSec tauMero s = mapSec tauMero t) : s = t := by
  have he := tauMero_germ s hb (by simp [hs])
  rw [h] at he
  have hτ := he.symm.trans (tauMero_germ t hb (by simp [ht]))
  have hi : ∀ j < 1, iteratedDeriv j (logDeriv (rep s.val)) b =
      iteratedDeriv j (logDeriv (rep t.val)) b := by
    intro j hj
    rw [Nat.lt_one_iff.mp hj]
    simp [logDeriv, hd, hs, ht]
  have h₁ : iteratedDeriv 1 (logDeriv (rep s.val)) =ᶠ[𝓝 b]
      iteratedDeriv 1 (logDeriv (rep t.val)) := by
    simpa [tau, logDeriv, iteratedDeriv_succ] using hτ.neg
  have eq := tau_eqOn_of_density hc hb (analytic s) (analytic t) (by simp [hs])
    (hs.trans ht.symm) hi h₁
  refine Subtype.ext (funext fun z ↦ ?_)
  exact ((rep_eq s.val z.property).symm.trans (eq z.property)).trans (rep_eq t.val z.property)

/-- A global meromorphic section with only unit, residue-free double poles is exactly the
image under `tauMero` of a unique normalized global holomorphic section. This equality is
in the meromorphic sheaf itself, including the values in normal form at the poles. -/
theorem exists_doublePole_tau_section (s : Sec (mero ℂ) ⊤)
    (hb : AnalyticAt ℂ (rep s.val) b)
    (hp : ∀ a, ¬ AnalyticAt ℂ (rep s.val) a → ∃ g : ℂ → ℂ, AnalyticAt ℂ g a ∧
      rep s.val =ᶠ[𝓝[≠] a] fun z ↦ 1 / (z - a) ^ 2 + g z) :
    ∃! t : Sec (hol ℂ) ⊤, rep t.val b = 1 ∧ deriv (rep t.val) b = 0 ∧ mapSec tauMero t = s := by
  obtain ⟨f, ⟨hf, hf₀, hf₁, hreg, _⟩, _⟩ := exists_doublePole_tau hb hp
  let t : Sec (hol ℂ) ⊤ := ofAnalytic f (fun z _ ↦ hf.analyticAt z)
  have ht : rep t.val = f := funext fun z ↦ rep_eq _ (show z ∈ (⊤ : Opens Plane) from trivial)
  have ht₀ : rep t.val b = 1 := by rw [ht, hf₀]
  have ht₁ : deriv (rep t.val) b = 0 := by rw [ht, hf₁]
  have hτ : mapSec tauMero t = s := by
    have hg := tauMero_germ t (b := b) trivial (ht₀ ▸ one_ne_zero)
    rw [ht] at hg
    have he := hg.trans (show tau f =ᶠ[𝓝 b] rep s.val from
      hb.eventually_analyticAt.mono fun z hz ↦ (hreg z hz).2.symm)
    have h := HasIdentity.eqOn (mapSec tauMero t) s isPreconnected_univ
      (fun _ _ ↦ trivial) (fun _ _ ↦ trivial) (mem_univ b) he
    refine Subtype.ext (funext fun z ↦ ?_)
    exact ((rep_eq _ z.property).symm.trans (h (mem_univ z.val))).trans (rep_eq _ z.property)
  refine ⟨t, ⟨ht₀, ht₁, hτ⟩, ?_⟩
  rintro t' ⟨h₀, h₁, he⟩
  exact tauMero_inj_normalized isPreconnected_univ trivial h₀ ht₀ (h₁.trans ht₁.symm)
    (he.trans hτ.symm)

end PadeTaylor.Painleve
