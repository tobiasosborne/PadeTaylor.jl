module

public import PadeTaylor.Charts.AnalyticMaps

/-!
# Open complex bases

`holOn` works directly on a domain such as the punctured plane. Test `pullback` between
domains using `domain_pullback`, precomposing both the value and the numerical error.
`domain_rigidity` uses connectedness in the actual base, with all removed points excluded.
-/

@[expose] public section

open CategoryTheory TopCat TopologicalSpace Filter
open scoped Topology
noncomputable section

namespace PadeTaylor

abbrev Domain (D : Opens Plane) := TopCat.of D

def punctured (z : ℂ) : Opens Plane := ⟨{z}ᶜ, isOpen_compl_singleton⟩

variable {D T : Opens Plane} {E : Type} [NormedAddCommGroup E] [NormedSpace ℂ E]

theorem ambient_eventually {x : D} {p : ℂ → Prop} :
    (∀ᶠ z in 𝓝 x.val, p z) ↔ ∀ᶠ y : D in 𝓝 x, p y := by
  have he : Filter.map (fun y : D ↦ y.val) (𝓝 x) = 𝓝 x.val :=
    (map_nhds_subtypeVal x).trans (D.isOpen.nhdsWithin_eq x.property)
  rw [← he, eventually_map]

/-- View any germ condition in the local coordinate on an open complex base. -/
def domainRule (D : Opens Plane) (p : ℂ → (ℂ → E) → Prop)
    (congr : ∀ x f g, f =ᶠ[𝓝 x] g → p x f → p x g) : Rule (Domain D) E :=
  onGerms (fun x f ↦ p x.val (rep (U := D) f)) fun x _ _ h hp ↦ by
    refine congr x.val _ _ ?_ hp
    apply ambient_eventually.mpr
    filter_upwards [h] with y hy
    simpa only [rep_eq _ y.property]

def holOn (D : Opens Plane) (E : Type) [NormedAddCommGroup E] [NormedSpace ℂ E] :
    Rule (Domain D) E :=
  domainRule D (fun z f ↦ AnalyticAt ℂ f z) fun _ _ _ h hf ↦ hf.congr h

def solutionOn (Q : Rule (Domain D) E) : Rule (Domain D) E := (holOn D E).and Q

def coordinate (φ : Domain D ⟶ Domain T) : ℂ → ℂ :=
  rep (U := D) (fun x ↦ (φ x).val)

theorem domain_pullback (E : Type) [NormedAddCommGroup E] [NormedSpace ℂ E]
    {φ : Domain D ⟶ Domain T} (hφ : ∀ x : D, AnalyticAt ℂ (coordinate φ) x.val) :
    Transports φ (holOn T E) (holOn D E) := by
  intro U s x
  have h : AnalyticAt ℂ (rep (U := T) (rep s.val)) (φ x).val := s.property ⟨φ x, x.property⟩
  have hc := h.comp_of_eq (hφ x) (rep_eq _ x.val.property)
  refine hc.congr (Filter.EventuallyEq.symm ?_)
  apply ambient_eventually.mpr
  filter_upwards [((Opens.map φ).obj U).isOpen.mem_nhds x.property] with y hy
  simp only [coordinate, Function.comp_apply, rep_eq _ y.property, rep_eq _ (φ y).property,
    rep_eq _ (show φ y ∈ U from hy), rep_eq (U := (Opens.map φ).obj U) _ hy]

class IsHolOn (D : Opens Plane) (P : Rule (Domain D) E) : Prop where
  holomorphic : ∀ {U : Opens (Domain D)} (s : Sec P U), (holOn D E).pred s.val

instance : IsHolOn D (holOn D E) := ⟨fun s ↦ s.property⟩
instance (Q : Rule (Domain D) E) : IsHolOn D (solutionOn Q) := ⟨fun s ↦ s.property.1⟩

theorem domain_rigidity {P : Rule (Domain D) E} [IsHolOn D P]
    {U V : Opens (Domain D)} {s : Sec P U} {t : Sec P V}
    (hc : IsPreconnected (↑U ∩ ↑V : Set (Domain D))) {x : D}
    {hu : x ∈ U} {hv : x ∈ V} (he : germ s x hu = germ t x hv) : Matches s t := by
  let L : Set ℂ := (fun z : D ↦ z.val) '' (↑U ∩ ↑V : Set (Domain D))
  have hs : AnalyticOnNhd ℂ (rep (U := D) (rep s.val)) L := by
    rintro _ ⟨y, hy, rfl⟩
    exact IsHolOn.holomorphic s ⟨y, hy.1⟩
  have ht : AnalyticOnNhd ℂ (rep (U := D) (rep t.val)) L := by
    rintro _ ⟨y, hy, rfl⟩
    exact IsHolOn.holomorphic t ⟨y, hy.2⟩
  have hn : rep (U := D) (rep s.val) =ᶠ[𝓝 x.val] rep (U := D) (rep t.val) := by
    apply ambient_eventually.mpr
    filter_upwards [germ_eventuallyEq he] with y hy
    simpa only [rep_eq _ y.property]
  have e := hs.eqOn_of_preconnected_of_eventuallyEq ht
    (hc.image _ continuous_subtypeVal.continuousOn)
    ⟨x, ⟨hu, hv⟩, rfl⟩ hn
  intro y hy hz
  simpa only [rep_eq _ y.property, rep_eq _ hy, rep_eq _ hz] using
    e (show y.val ∈ L from ⟨y, ⟨hy, hz⟩, rfl⟩)

end PadeTaylor
