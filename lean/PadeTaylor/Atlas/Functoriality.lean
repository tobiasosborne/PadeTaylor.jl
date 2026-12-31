module

public import PadeTaylor.Atlas.Gluing
public import PadeTaylor.Charts.Functoriality

/-!
# Acting on a presentation

Transforming a glued solution gives the same result as transforming each chart and gluing:
`map_glue`, `pullback_glue` and `restrict_cover_glue` are exact. For numerical charts the profile
is transported by pullback, unchanged by restriction, and bounded through `Numerical.map` or
`cauchy_error` for maps.
-/

@[expose] public section

open CategoryTheory TopologicalSpace TopCat Opposite
noncomputable section

namespace PadeTaylor.Atlas

variable {X Y : TopCat.{0}} {E B : Type} {P : Rule X E} {Q : Rule Y B} {ι : Type*}
variable (A : Atlas P ι) {H : Opens X ⥤ Opens Y} (α : Action P Q H)

theorem act_piece (i : ι) :
    restrict (H.monotone (le_support A.pieces i)) (act α A.glue) =
      act α (A.pieces i).sec := by
  rw [← act_restrict α (le_support A.pieces i), A.restrict_glue]

/-- Every image piece is a restriction of a common section. No preservation of
intersections by the functor on opens is needed. -/
def transform : Atlas Q ι where
  pieces i := (induced α).obj (A.pieces i)
  matching := by
    intro i j
    change Matches (act α (A.pieces i).sec) (act α (A.pieces j).sec)
    rw [← A.act_piece α i, ← A.act_piece α j]
    exact fun _ _ _ ↦ rfl

theorem transform_le : (A.transform α).cover ≤ H.obj A.cover :=
  iSup_le fun i ↦ H.monotone (le_support A.pieces i)

theorem transform_glue :
    (A.transform α).glue = restrict (A.transform_le α) (act α A.glue) :=
  ((A.transform α).glue_unique _ (fun i ↦ A.act_piece α i)).symm

def map {R : Rule X B} (Φ : sections P ⟶ sections R) : Atlas R ι :=
  A.transform (mapNat Φ)

theorem map_glue {R : Rule X B} (Φ : sections P ⟶ sections R) :
    (A.map Φ).glue = mapSec Φ A.glue := A.transform_glue (mapNat Φ)

def pullback {R : Rule Y E} {φ : Y ⟶ X} (h : Transports φ P R) : Atlas R ι :=
  A.transform (pullAction h)

theorem pullback_cover {R : Rule Y E} {φ : Y ⟶ X} (h : Transports φ P R) :
    (A.pullback h).cover = (Opens.map φ).obj A.cover :=
  (Opens.map_iSup φ (fun i ↦ (A.pieces i).dom)).symm

theorem pullback_glue {R : Rule Y E} {φ : Y ⟶ X} (h : Transports φ P R) :
    (A.pullback h).glue = restrict (A.pullback_cover h).le (PadeTaylor.pullback h A.glue) :=
  A.transform_glue (pullAction h)

def cutTo (W : Opens X) : Atlas P ι := A.transform (restrictNat P W)

theorem cutTo_cover (W : Opens X) : (A.cutTo W).cover = A.cover ⊓ W := by
  refine le_antisymm (A.transform_le (restrictNat P W)) ?_
  intro x hx
  obtain ⟨i, hi⟩ := mem_support.mp (show x ∈ A.cover from hx.1)
  exact mem_support.mpr ⟨i, hi, hx.2⟩

theorem restrict_cover_glue (W : Opens X) :
    (A.cutTo W).glue = restrict ((A.cutTo_cover W).le.trans inf_le_left) A.glue :=
  A.transform_glue (restrictNat P W)

end PadeTaylor.Atlas
