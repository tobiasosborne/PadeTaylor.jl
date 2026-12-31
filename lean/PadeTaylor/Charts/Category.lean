module

public import PadeTaylor.Charts.Sheaf
public import Mathlib.CategoryTheory.Elements

/-!
# Charts over the base

`chart_hom_iff` specifies the arrow that `restrict` returns: an inclusion of domains with
equality of the restricted functions. A numerical restriction keeps the original profile. A
connected chart is a special case of a piece. The latter also accommodates empty or disconnected
preimages.
-/

@[expose] public section

open CategoryTheory TopologicalSpace TopCat Opposite
noncomputable section

namespace PadeTaylor

variable {X : TopCat.{0}} {E : Type} {P : Rule X E} {U V : Opens X}

/-- The opposite compensates for the variance of the presheaf. -/
abbrev Piece (P : Rule X E) := (sections P).Elementsᵒᵖ

def piece (s : Sec P U) : Piece P := op ((sections P).elementsMk (op U) s)

abbrev Piece.dom (a : Piece P) : Opens X := a.unop.obj.unop
abbrev Piece.sec (a : Piece P) : Sec P a.dom := a.unop.val

def connected (P : Rule X E) : ObjectProperty (Piece P) :=
  fun a ↦ IsConnected (a.dom : Set X)

abbrev Chart (P : Rule X E) := (connected P).FullSubcategory

def chart (s : Sec P U) (h : IsConnected (U : Set X)) : Chart P := ⟨piece s, h⟩

def forgetChart (P : Rule X E) : Chart P ⥤ Opens X :=
  (connected P).ι ⋙ (Functor.Elements.π (sections P)).leftOp

theorem piece_hom_iff (a b : Piece P) :
    Nonempty (a ⟶ b) ↔ ∃ h : a.dom ≤ b.dom, restrict h b.sec = a.sec := by
  constructor
  · rintro ⟨f⟩
    exact ⟨f.unop.hom.unop.le, f.unop.map_val⟩
  · rintro ⟨h, e⟩
    exact ⟨(Functor.Elements.homMk (homOfLE h).op e).op⟩

theorem chart_hom_iff (a b : Chart P) :
    Nonempty (a ⟶ b) ↔ ∃ h : a.obj.dom ≤ b.obj.dom, restrict h b.obj.sec = a.obj.sec :=
  (Iff.intro (fun ⟨f⟩ ↦ ⟨f.hom⟩) (fun ⟨f⟩ ↦ ⟨ObjectProperty.homMk f⟩)).trans
    (piece_hom_iff a.obj b.obj)

theorem pieceThin (a b : Piece P) : Subsingleton (a ⟶ b) := by
  constructor
  intro f g
  have e : f.unop = g.unop := Functor.Elements.Hom.ext (Subsingleton.elim _ _)
  exact congrArg Quiver.Hom.op e

theorem chartThin (a b : Chart P) : Subsingleton (a ⟶ b) := by
  constructor
  exact fun f g ↦ ObjectProperty.hom_ext (connected P) ((pieceThin _ _).elim f.hom g.hom)

instance pieceIsThin {Y : Type} [TopologicalSpace Y] (P : Rule (TopCat.of Y) E) :
    Quiver.IsThin (Piece P) := pieceThin
instance chartIsThin {Y : Type} [TopologicalSpace Y] (P : Rule (TopCat.of Y) E) :
    Quiver.IsThin (Chart P) := chartThin

/-- Agreement on every point of the intersection, vacuous for disjoint domains. -/
def Matches (s : Sec P U) (t : Sec P V) : Prop :=
  ∀ (x : X) (hx : x ∈ U) (hy : x ∈ V), s.val ⟨x, hx⟩ = t.val ⟨x, hy⟩

theorem Matches.symm {s : Sec P U} {t : Sec P V} (h : Matches s t) : Matches t s :=
  fun x hy hx ↦ (h x hx hy).symm

theorem matches_iff (s : Sec P U) (t : Sec P V) :
    Matches s t ↔ restrict (V := U ⊓ V) inf_le_left s = restrict inf_le_right t :=
  ⟨fun h ↦ Subtype.ext (funext fun x ↦ h x x.property.1 x.property.2),
    fun h x hx hy ↦ congrFun (congrArg Subtype.val h) ⟨x, hx, hy⟩⟩

theorem matches_iff_rep [Zero E] (s : Sec P U) (t : Sec P V) :
    Matches s t ↔ Set.EqOn (rep s.val) (rep t.val) (↑U ∩ ↑V : Set X) := by
  constructor
  · intro h x hx
    rw [rep_eq _ hx.1, rep_eq _ hx.2, h]
  · intro h x hx hy
    simpa only [rep_eq _ hx, rep_eq _ hy] using h (show x ∈ (↑U ∩ ↑V : Set X) from ⟨hx, hy⟩)

end PadeTaylor
