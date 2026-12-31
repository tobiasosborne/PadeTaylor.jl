module

public import Mathlib.Topology.Sheaves.LocalPredicate
public import Mathlib.Analysis.Complex.CauchyIntegral
public import Mathlib.Analysis.Calculus.IteratedDeriv.Lemmas

/-!
# Local problems and restriction

`restrict` is the presheaf map. Test `restrict_self`, `restrict_restrict`, and evaluation on
the smaller domain against the original. For numerical charts keep the same profile there
(`Numerical.restrict`). The order-`d` state uses raw derivatives indexed from 0, not coefficients.
-/

@[expose] public section

open CategoryTheory TopologicalSpace TopCat Opposite Filter
open scoped Topology
noncomputable section

namespace PadeTaylor

abbrev Plane := TopCat.of ℂ
abbrev Rule (X : TopCat.{0}) (E : Type) := LocalPredicate (fun _ : X ↦ E)

variable {X : TopCat.{0}} {E : Type} {P : Rule X E} {U V W : Opens X}

abbrev sections (P : Rule X E) : Presheaf (Type 0) X := (subsheafToTypes P).obj

/-- The actual fibres of the presheaf, with the function subtype visible to elaboration. -/
abbrev Sec (P : Rule X E) (U : Opens X) := { f : U → E // P.pred f }

def restrict (h : V ≤ U) (s : Sec P U) : Sec P V :=
  (sections P).map (homOfLE h).op s

@[simp] theorem restrict_apply (h : V ≤ U) (s : Sec P U) (x : V) :
    (restrict h s).val x = s.val ⟨x, h x.property⟩ := rfl

@[simp] theorem restrict_self (s : Sec P U) : restrict le_rfl s = s := rfl

theorem restrict_restrict (h : V ≤ U) (k : W ≤ V) (s : Sec P U) :
    restrict k (restrict h s) = restrict (k.trans h) s := rfl

/-- A representative on the ambient space for use with Mathlib's calculus API.
All propositions about derivatives below are invariant under changing it off the open. -/
def rep [Zero E] (f : U → E) (x : X) : E := by
  classical
  exact if h : x ∈ U then f ⟨x, h⟩ else 0

@[simp] theorem rep_eq [Zero E] (f : U → E) {x : X} (hx : x ∈ U) :
    rep f x = f ⟨x, hx⟩ := by simp [rep, hx]

theorem rep_res [Zero E] (i : V ⟶ U) (f : U → E) (x : V) :
    rep (fun y : V ↦ f (i y)) =ᶠ[𝓝 x.val] rep f := by
  filter_upwards [V.isOpen.mem_nhds x.property] with y hy
  rw [rep_eq _ hy, rep_eq _ (i.le hy)]
  rfl

theorem rep_of [Zero E] (f : X → E) {x : X} (hx : x ∈ U) :
    rep (fun y : U ↦ f y) =ᶠ[𝓝 x] f := by
  filter_upwards [U.isOpen.mem_nhds hx] with y hy using rep_eq _ hy

/-- Any predicate of a point and a representative invariant under equality of germs. -/
def onGerms [Zero E] (p : X → (X → E) → Prop)
    (congr : ∀ x f g, f =ᶠ[𝓝 x] g → p x f → p x g) : Rule X E where
  pred {U} f := ∀ x : U, p x (rep f)
  res i f hf x := congr _ _ _ (rep_res i f x).symm (hf (i x))
  locality f h x := by
    obtain ⟨V, hx, i, hi⟩ := h x
    exact congr _ _ _ (rep_res i f ⟨x, hx⟩) (hi ⟨x, hx⟩)

section Complex
variable (E : Type) [NormedAddCommGroup E] [NormedSpace ℂ E]

def hol : Rule Plane E :=
  onGerms (fun x f ↦ AnalyticAt ℂ f x) fun _ _ _ h hf ↦ hf.congr h

variable {E}

/-- A problem can impose any local condition in addition to holomorphy. -/
def solution (P : Rule Plane E) : Rule Plane E := (hol E).and P

def solutionSheaf (P : Rule Plane E) : Sheaf (Type 0) Plane :=
  subsheafToTypes (solution P)

def inclusion (P : Rule Plane E) : sections (solution P) ⟶ sections (hol E) where
  app _ := ↾fun s ↦ ⟨s.val, s.property.1⟩
  naturality _ _ _ := rfl

theorem inclusion_injective (P : Rule Plane E) (U : Opens Plane) :
    Function.Injective ((inclusion P).app (op U)) :=
  fun _ _ h ↦ Subtype.ext (congrArg (fun s : Sec (hol E) U ↦ s.val) h)

instance inclusion_mono (P : Rule Plane E) : Mono (inclusion P) :=
  (NatTrans.mono_iff_mono_app _).mpr fun U ↦
    (CategoryTheory.mono_iff_injective _).mpr (inclusion_injective P U.unop)

variable {D : Opens Plane}

theorem analytic (s : Sec (hol E) D) : AnalyticOnNhd ℂ (rep s.val) (D : Set ℂ) :=
  fun _ hx ↦ s.property ⟨_, hx⟩

theorem solution_analytic {Q : Rule Plane E} (s : Sec (solution Q) D) :
    AnalyticOnNhd ℂ (rep s.val) (D : Set ℂ) :=
  analytic ((inclusion Q).app _ s)

/-- Construct a holomorphic section from an ambient representative. -/
def ofAnalytic (f : ℂ → E) (hf : AnalyticOnNhd ℂ f (D : Set ℂ)) : Sec (hol E) D :=
  ⟨fun z ↦ f z, fun z ↦ (hf z z.property).congr (rep_of f z.property).symm⟩

def state (d : ℕ) (u : ℂ → E) (z : ℂ) : Fin d → E :=
  fun i ↦ iteratedDeriv i.val u z

/-- Scalar higher-order equations and vector-valued equations with the same order. -/
def ode (d : ℕ) (F : ℂ × (Fin d → E) → E) : Rule Plane E :=
  onGerms (fun z u ↦ iteratedDeriv d u z = F (z, state d u z)) (by
    intro z f g h hf
    have hs : state d f z = state d g z := funext fun i ↦ h.iteratedDeriv_eq i.val
    rwa [← h.iteratedDeriv_eq d, ← hs])

def system (F : ℂ × E → E) : Rule Plane E :=
  onGerms (fun z u ↦ deriv u z = F (z, u z)) (by
    intro z f g h hf
    rwa [← h.deriv_eq, ← h.eq_of_nhds])

def algebraic (R : ℂ → E → ℂ) : Rule Plane E :=
  onGerms (fun z u ↦ R z (u z) = 0) fun _ _ _ h hf ↦ by rwa [← h.eq_of_nhds]

def nonvanishing : Rule Plane ℂ :=
  onGerms (fun z u ↦ u z ≠ 0) fun _ _ _ h hf ↦ by rwa [← h.eq_of_nhds]

end Complex
end PadeTaylor
