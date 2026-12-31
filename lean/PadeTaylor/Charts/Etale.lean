module

public import PadeTaylor.Charts.Rigidity
public import Mathlib.Topology.Sheaves.EtaleSpace

/-!
# Charts in the étalé space

A chart lifts to its graph of germs, an open embedding (`lift_openEmbedding`).
For `nerve`, `sheets_intersect` characterises intersection: equal germs at the same base point,
not merely equal values. The numerical defect bound can disprove a proposed match, not prove one.
-/

@[expose] public section

open CategoryTheory TopologicalSpace TopCat Opposite Filter
open scoped Topology
noncomputable section

namespace PadeTaylor

variable {X : TopCat.{0}} {E : Type} {P : Rule X E} {U V : Opens X}

abbrev Etale (P : Rule X E) := (sections P).EtaleSpace

def liftGerm (s : Sec P U) (x : U) : Etale P := ⟨x, germ s x x.property⟩

def sheet (s : Sec P U) : Set (Etale P) := {g | ∃ h, g.germ = germ s g.base h}

theorem sheet_open (s : Sec P U) : IsOpen (sheet s) :=
  isOpen_iff_mem_nhds.mpr fun g ⟨h, e⟩ ↦ g.eventually_nhds h s e.symm

theorem range_lift (s : Sec P U) : Set.range (liftGerm s) = sheet s := by
  ext g
  constructor
  · rintro ⟨x, rfl⟩
    exact ⟨x.property, rfl⟩
  · rcases g with ⟨x, g⟩
    rintro ⟨hx, e⟩
    change x ∈ U at hx
    change g = germ s x hx at e
    subst g
    exact ⟨⟨x, hx⟩, rfl⟩

theorem lift_continuous (s : Sec P U) : Continuous (liftGerm s) := by
  apply continuous_generateFrom_iff.mpr
  rintro _ ⟨V, t, rfl⟩
  apply isOpen_iff_mem_nhds.mpr
  rintro x ⟨hx, e⟩
  change Sec P V at t
  change x.val ∈ V at hx
  change germ s x x.property = germ t x hx at e
  obtain ⟨W, hw, i, j, he⟩ := (sections P).germ_eq x x.property hx s t e
  have hn : ∀ᶠ y : U in 𝓝 x, y.val ∈ W :=
    (continuous_subtypeVal.continuousAt (x := x)).eventually (W.isOpen.eventually_mem hw)
  filter_upwards [hn] with y hy
  change ∃ h : y.val ∈ V, germ s y y.property = germ t y h
  exact ⟨j.le hy, ((sections P).germ_res_apply i y hy s).symm.trans
    ((congrArg (fun u : Sec P W ↦ germ u y hy) he).trans
      ((sections P).germ_res_apply j y hy t))⟩

theorem lift_openEmbedding (s : Sec P U) : Topology.IsOpenEmbedding (liftGerm s) := by
  refine ⟨Topology.IsEmbedding.of_comp (lift_continuous s)
    (Presheaf.EtaleSpace.continuous_base (sections P)) Topology.IsEmbedding.subtypeVal, ?_⟩
  rw [range_lift]
  exact sheet_open s

theorem sheets_intersect (s : Sec P U) (t : Sec P V) :
    (sheet s ∩ sheet t).Nonempty ↔
      ∃ (x : X) (hu : x ∈ U) (hv : x ∈ V), germ s x hu = germ t x hv := by
  constructor
  · rintro ⟨g, ⟨hu, he⟩, hv, hf⟩
    exact ⟨g.base, hu, hv, he.symm.trans hf⟩
  · rintro ⟨x, hu, hv, h⟩
    exact ⟨liftGerm s ⟨x, hu⟩, ⟨hu, rfl⟩, hv, h⟩

end PadeTaylor
