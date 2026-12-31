module

public import PadeTaylor.Atlas.Gluing

/-!
# Čech defects, comparison and common support

`defect_zero_iff`, `defect_cocycle` and `Atlas.compare_zero_iff` are the basic laws. The chosen
sign is first minus second. The defects live in the additive ambient functions even when the
solution sheaf is nonlinear. For numerical charts the zero test becomes the sum-of-profiles bound.
Agreement on common support need not be transitive. It is transitive under the witness condition
of `Atlas.equivalent_trans`, or on a fixed support (`Atlas.same_cover`).
-/

@[expose] public section

open TopCat TopologicalSpace
noncomputable section

namespace PadeTaylor

variable {X : TopCat.{0}} {E : Type} {P : Rule X E} {U V W : Opens X}
  {ι κ ν : Type*}

section Defect
variable [AddCommGroup E]

def defect (s : Sec P U) (t : Sec P V) (x : (U ⊓ V : Opens X)) : E :=
  s.val ⟨x, x.property.1⟩ - t.val ⟨x, x.property.2⟩

theorem defect_zero_iff (s : Sec P U) (t : Sec P V) :
    defect s t = 0 ↔ Matches s t := by
  constructor
  · intro h x hu hv
    exact sub_eq_zero.mp (congrFun h ⟨x, hu, hv⟩)
  · intro h
    exact funext fun x ↦ sub_eq_zero.mpr (h x x.property.1 x.property.2)

theorem cech_zero_iff (a : ι → Piece P) :
    (∀ i j, defect (a i).sec (a j).sec = 0) ↔
      (sections P).IsCompatible (fun i ↦ (a i).dom) (fun i ↦ (a i).sec) := by
  simp only [← matching_iff_compatible, Matching, defect_zero_iff]

theorem defect_cocycle (s : Sec P U) (t : Sec P V) (u : Sec P W)
    (x : X) (hu : x ∈ U) (hv : x ∈ V) (hw : x ∈ W) :
    defect s t ⟨x, hu, hv⟩ + defect t u ⟨x, hv, hw⟩ = defect s u ⟨x, hu, hw⟩ :=
  sub_add_sub_cancel _ _ _

end Defect

namespace Atlas

variable (A : Atlas P ι) (B : Atlas P κ) (C : Atlas P ν)

def Equivalent : Prop := Matches A.glue B.glue

def compare [AddCommGroup E] := defect A.glue B.glue

theorem compare_zero_iff [AddCommGroup E] : A.compare B = 0 ↔ A.Equivalent B :=
  defect_zero_iff _ _

theorem equivalent_iff :
    A.Equivalent B ↔ ∀ i j, Matches (A.pieces i).sec (B.pieces j).sec := by
  constructor
  · intro h i j x hi hj
    exact (A.glue_apply i x hi).symm.trans ((h x _ _).trans (B.glue_apply j x hj))
  · intro h x hx hy
    obtain ⟨i, hi⟩ := mem_support.mp hx
    obtain ⟨j, hj⟩ := mem_support.mp hy
    exact (A.glue_apply i x hi).trans ((h i j x hi hj).trans (B.glue_apply j x hj).symm)

theorem same_cover (h : A.cover = B.cover) :
    A.Equivalent B ↔ A.glue = restrict h.le B.glue := by
  constructor
  · exact fun he ↦ Subtype.ext (funext fun x ↦ he x x.property (h.le x.property))
  · intro he x hx hy
    exact congrFun (congrArg Subtype.val he) ⟨x, hx⟩

theorem equivalent_refl : A.Equivalent A := fun _ _ _ ↦ rfl

theorem Equivalent.symm {A : Atlas P ι} {B : Atlas P κ} (h : A.Equivalent B) :
    B.Equivalent A := Matches.symm h

/-- Transitivity without analytic assumptions when the middle atlas covers the comparison. -/
theorem trans_of_le (h : A.Equivalent B) (k : B.Equivalent C) (hl : A.cover ⊓ C.cover ≤ B.cover) :
    A.Equivalent C := fun x hx hz ↦
  (h x hx (hl ⟨hx, hz⟩)).trans (k x (hl ⟨hx, hz⟩) hz)

theorem fixed_equivalence (U : Opens X) :
    Equivalence (fun a b : {a : Atlas P ι // a.cover = U} ↦ a.val.Equivalent b.val) :=
  ⟨fun _ ↦ equivalent_refl _, fun h ↦ h.symm, fun {a b _} h k ↦
    trans_of_le _ _ _ h k (inf_le_left.trans (a.property.trans b.property.symm).le)⟩

section Analytic

variable [Zero E] {Q : Rule Plane E} [HasIdentity Q]
  {A : Atlas Q ι} {B : Atlas Q κ} {C : Atlas Q ν}

/-- It suffices that the middle support hit every component of the outer overlap. -/
theorem equivalent_trans (h : A.Equivalent B) (k : B.Equivalent C)
    (hits : ∀ x ∈ (↑A.cover ∩ ↑C.cover : Set ℂ),
      ∃ y ∈ connectedComponentIn (↑A.cover ∩ ↑C.cover : Set ℂ) x, y ∈ B.cover) :
    A.Equivalent C := by
  apply matches_iff_components.mpr
  intro x hx
  obtain ⟨y, hy, hb⟩ := hits x hx
  have hm := connectedComponentIn_subset _ _ hy
  exact ⟨y, hy, hm.1, hm.2, (Matches.germ_eq h hm.1 hb).trans (Matches.germ_eq k hb hm.2)⟩

theorem trans_of_connected (h : A.Equivalent B) (k : B.Equivalent C)
    (hc : IsPreconnected (↑A.cover ∩ ↑C.cover : Set ℂ)) {z : ℂ}
    (ha : z ∈ A.cover) (hb : z ∈ B.cover) (hd : z ∈ C.cover) :
    A.Equivalent C :=
  rigidity hc ((Matches.germ_eq h ha hb).trans (Matches.germ_eq k hb hd))

end Analytic
end Atlas
end PadeTaylor
