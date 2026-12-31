module

public import PadeTaylor.Charts.Category

/-!
# Functorial calculus on pieces and charts

`restrictFunctor`, `mapFunctor` and `pullbackFunctor` act on the category of elements.
The laws are `act_restrict`, `map_comp`, `pullback_comp` and the identity laws on sections.
The error of a sampled value is the profile transported along the base map, or the operator's
bound.
`onCharts` restricts the source to charts with connected output domain.
-/

@[expose] public section

open CategoryTheory TopologicalSpace TopCat Opposite
noncomputable section

namespace PadeTaylor

variable {X Y Z : TopCat.{0}} {E B D : Type} {P : Rule X E} {Q : Rule Y B}

abbrev Action (P : Rule X E) (Q : Rule Y B) (H : Opens X ⥤ Opens Y) :=
  sections P ⟶ H.op ⋙ sections Q

variable {H : Opens X ⥤ Opens Y}

/-- A natural operation covering a functor on opens. -/
def act (α : Action P Q H) {U : Opens X} (s : Sec P U) : Sec Q (H.obj U) :=
  α.app (op U) s

theorem act_restrict (α : Action P Q H) {U V : Opens X} (h : V ≤ U) (s : Sec P U) :
    act α (restrict h s) = restrict (H.monotone h) (act α s) :=
  α.naturality_apply (homOfLE h).op s

def induced (α : Action P Q H) : Piece P ⥤ Piece Q :=
  (α.mapElements ⋙ Functor.Elements.precomp H.op (sections Q)).op

theorem induced_obj (α : Action P Q H) (a : Piece P) :
    (induced α).obj a = piece (act α a.sec) := rfl

/-- Intersections and preimages can both disconnect a chart. -/
def admissible (P : Rule X E) (H : Opens X ⥤ Opens Y) : ObjectProperty (Chart P) :=
  fun a ↦ IsConnected (H.obj a.obj.dom : Set Y)

def onCharts (α : Action P Q H) : (admissible P H).FullSubcategory ⥤ Chart Q :=
  (connected Q).lift ((admissible P H).ι ⋙ (connected P).ι ⋙ induced α) (fun a ↦ a.property)

def onAllCharts (α : Action P Q H)
    (h : ∀ U : Opens X, IsConnected (U : Set X) → IsConnected (H.obj U : Set Y)) :
    Chart P ⥤ Chart Q :=
  (connected Q).lift ((connected P).ι ⋙ induced α) (fun a ↦ h _ a.property)

def cut (W : Opens X) : Opens X ⥤ Opens X :=
  (show Opens X →o Opens X from ⟨fun U ↦ U ⊓ W, fun _ _ h ↦ inf_le_inf_right _ h⟩).toFunctor

def restrictNat (P : Rule X E) (W : Opens X) : Action P P (cut W) where
  app U := ↾fun s ↦ restrict (V := U.unop ⊓ W) inf_le_left s
  naturality _ _ _ := rfl

def restrictFunctor (P : Rule X E) (W : Opens X) := induced (restrictNat P W)

def restrictionArrow (P : Rule X E) (W : Opens X) : restrictFunctor P W ⟶ 𝟭 _ where
  app a := (Functor.Elements.homMk (a.dom.infLELeft W).op rfl).op
  naturality _ _ _ := Subsingleton.elim _ _

/-- Two successive cuts are canonically the cut to their intersection. -/
def restrict_comp (P : Rule X E) (V W : Opens X) :
    restrictFunctor P V ⋙ restrictFunctor P W ≅ restrictFunctor P (V ⊓ W) :=
  NatIso.ofComponents (fun a ↦ iso_of_both_ways
    (Functor.Elements.homMk (homOfLE (inf_assoc a.dom V W).le).op rfl).op
    (Functor.Elements.homMk (homOfLE (inf_assoc a.dom V W).ge).op rfl).op)


section Map

variable {R : Rule X B} {S : Rule X D}

abbrev mapNat (Φ : sections P ⟶ sections R) : Action P R (𝟭 _) := Φ

def mapFunctor (Φ : sections P ⟶ sections R) : Chart P ⥤ Chart R :=
  onAllCharts (mapNat Φ) fun _ h ↦ h

def mapSec (Φ : sections P ⟶ sections R) {U : Opens X} (s : Sec P U) : Sec R U :=
  act (mapNat Φ) s

theorem map_restrict (Φ : sections P ⟶ sections R) {U V : Opens X} (h : V ≤ U)
    (s : Sec P U) : mapSec Φ (restrict h s) = restrict h (mapSec Φ s) :=
  act_restrict (mapNat Φ) h s

theorem map_comp (Φ : sections P ⟶ sections R) (Ψ : sections R ⟶ sections S) :
    mapFunctor (Φ ≫ Ψ) = mapFunctor Φ ⋙ mapFunctor Ψ := by
  exact CategoryTheory.Functor.ext (fun _ ↦ rfl)

theorem map_id (P : Rule X E) : mapFunctor (𝟙 (sections P)) = 𝟭 _ := by
  exact CategoryTheory.Functor.ext (fun _ ↦ rfl)

end Map

section Pullback
variable {R : Rule Y E} {S : Rule Z E} {φ : Y ⟶ X} {ψ : Z ⟶ Y}

/-- Only the equation-specific transport condition. Naturality is automatic. -/
def Transports (φ : Y ⟶ X) (P : Rule X E) (R : Rule Y E) : Prop :=
  ∀ (U : Opens X) (s : Sec P U),
    R.pred (fun y : (Opens.map φ).obj U ↦ s.val ⟨φ y, y.property⟩)

def pullback (h : Transports φ P R) {U : Opens X} (s : Sec P U) :
    Sec R ((Opens.map φ).obj U) := ⟨_, h U s⟩

/-- The direct-image presentation of a morphism over a base map. -/
def pullbackNat (h : Transports φ P R) :
    sections P ⟶ (Presheaf.pushforward (Type 0) φ).obj (sections R) where
  app _ := ↾fun s ↦ pullback h s
  naturality _ _ _ := rfl

abbrev pullAction (h : Transports φ P R) : Action P R (Opens.map φ) := pullbackNat h

def pullbackFunctor (h : Transports φ P R) := induced (pullAction h)

theorem pullback_restrict (h : Transports φ P R) {U V : Opens X} (i : V ≤ U) (s : Sec P U) :
    pullback h (restrict i s) = restrict ((Opens.map φ).monotone i) (pullback h s) :=
  act_restrict (pullAction h) i s

theorem Transports.comp (h : Transports φ P R) (k : Transports ψ R S) :
    Transports (ψ ≫ φ) P S := fun _ s ↦ k _ (pullback h s)

theorem Transports.id (P : Rule X E) : Transports (𝟙 X) P P := fun _ s ↦ s.property

theorem pullback_comp (h : Transports φ P R) (k : Transports ψ R S) :
    pullbackFunctor (h.comp k) = pullbackFunctor h ⋙ pullbackFunctor k := by
  exact CategoryTheory.Functor.ext (fun _ ↦ rfl)

theorem pullback_id (P : Rule X E) : pullbackFunctor (Transports.id P) = 𝟭 _ := by
  exact CategoryTheory.Functor.ext (fun _ ↦ rfl)

end Pullback
end PadeTaylor
