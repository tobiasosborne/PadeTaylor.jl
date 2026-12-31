module

public import PadeTaylor.Charts.Functoriality
public import PadeTaylor.Charts.Rigidity
public import Mathlib.Analysis.Calculus.Deriv.CompMul

/-!
# Analytic instances of `map` and `pullback`

`differentiate` and `tauMap` agree with analytic derivatives, the latter through `tau_identity`
away from zeros. `scale_covariance` is stated in raw derivatives (`affine_deriv`), and
`exp_pullback` carries the chain factor. The pullback profile is precomposed exactly.
Differentiation needs a neighbourhood bound (`cauchy_error`).
-/

@[expose] public section

open CategoryTheory TopologicalSpace TopCat Opposite Filter
open scoped Topology
noncomputable section

namespace PadeTaylor

variable {E B : Type} [NormedAddCommGroup E] [NormedSpace ℂ E]
  [NormedAddCommGroup B] [NormedSpace ℂ B]

/-- Every natural transformation here is also a morphism in Mathlib's full
subcategory of sheaves. -/
def sheafMap {P : Rule Plane E} {Q : Rule Plane B} (Φ : sections P ⟶ sections Q) :
    subsheafToTypes P ⟶ subsheafToTypes Q := ObjectProperty.homMk Φ

/-- Operators on representatives descend when their value depends only on the germ. -/
def analyticOperator (P : Rule Plane E) (D : (ℂ → E) → ℂ → B)
    (locality : ∀ {f g : ℂ → E} {x}, f =ᶠ[𝓝 x] g → D f x = D g x)
    (ha : ∀ {U : Opens Plane} (s : Sec P U), AnalyticOnNhd ℂ (D (rep s.val)) (U : Set ℂ)) :
    sections P ⟶ sections (hol B) where
  app _ := ↾fun s ↦ ofAnalytic _ (ha s)
  naturality _ _ i := by
    refine ConcreteCategory.hom_ext _ _ fun s ↦ Subtype.ext (funext fun x ↦ ?_)
    exact locality (rep_res i.unop s.val x)

def differentiate [CompleteSpace E] : sections (hol E) ⟶ sections (hol E) :=
  analyticOperator (hol E) deriv (fun h ↦ h.deriv_eq) fun s x hx ↦ (analytic s x hx).deriv

/-- The branch-free negative derivative of the logarithmic derivative. -/
def tau (u : ℂ → ℂ) : ℂ → ℂ := -deriv (deriv u / u)

def tauMap : sections (solution nonvanishing) ⟶ sections (hol ℂ) :=
  analyticOperator (solution nonvanishing) tau
    (fun h ↦ congrArg Neg.neg (h.deriv.div h).deriv_eq) fun s z hz ↦
      let h := solution_analytic s z hz
      (h.deriv.div h (s.property.2 ⟨z, hz⟩)).deriv.neg

theorem tau_identity {u : ℂ → ℂ} {z : ℂ} (ha : AnalyticAt ℂ u z) (hu : u z ≠ 0) :
    tau u z * u z ^ 2 = deriv u z ^ 2 - u z * deriv (deriv u) z := by
  have eq := (ha.deriv.differentiableAt.hasDerivAt.div ha.differentiableAt.hasDerivAt hu).deriv
  rw [tau, Pi.neg_apply, eq, neg_mul, div_mul_cancel₀ _ (pow_ne_zero _ hu)]
  ring

variable {φ : Plane ⟶ Plane}

omit [NormedSpace ℂ E] in
theorem pullback_rep {P : Rule Plane E} {U : Opens Plane} (s : Sec P U)
    (x : (Opens.map φ).obj U) :
    rep (fun y : (Opens.map φ).obj U ↦ s.val ⟨φ y, y.property⟩) =ᶠ[𝓝 x.val] rep s.val ∘ φ := by
  filter_upwards [((Opens.map φ).obj U).isOpen.mem_nhds x.property] with y hy
  exact (rep_eq (U := (Opens.map φ).obj U) _ hy).trans
    (rep_eq s.val (show φ y ∈ U from hy)).symm

theorem hol_pullback (E : Type) [NormedAddCommGroup E] [NormedSpace ℂ E]
    (hφ : ∀ z, AnalyticAt ℂ φ z) : Transports φ (hol E) (hol E) := by
  intro U s x
  exact ((analytic s _ x.property).comp (hφ x)).congr (pullback_rep s x).symm

/-- Pull back a system into the reparametrised system. -/
theorem system_pullback (F : ℂ × E → E) {dφ : ℂ → ℂ}
    (hφ : ∀ z, AnalyticAt ℂ φ z) (hd : ∀ z, HasDerivAt φ (dφ z) z) :
    Transports φ (solution (system F))
      (solution (system fun p ↦ dφ p.1 • F (φ p.1, p.2))) := by
  intro U s
  refine ⟨hol_pullback E hφ U ((inclusion _).app _ s), ?_⟩
  intro x
  have he := pullback_rep s x
  have hf := (solution_analytic s (φ x) x.property).differentiableAt.hasDerivAt.congr_deriv
    (s.property.2 ⟨φ x, x.property⟩)
  exact he.deriv_eq.trans (((hf.scomp x.val (hd x)).deriv).trans
    (congrArg (fun y ↦ dφ x • F (φ x, y)) he.eq_of_nhds.symm))

def exponential : Plane ⟶ Plane := TopCat.ofHom ⟨Complex.exp, Complex.continuous_exp⟩

theorem exp_pullback (F : ℂ × E → E) :
    Transports exponential (solution (system F))
      (solution (system fun p ↦ Complex.exp p.1 • F (Complex.exp p.1, p.2))) :=
  system_pullback F (φ := exponential) (dφ := Complex.exp)
    (fun _ ↦ analyticAt_cexp) Complex.hasDerivAt_exp

def affine (a b : ℂ) : Plane ⟶ Plane :=
  TopCat.ofHom ⟨fun z ↦ a * z + b, by fun_prop⟩

theorem affine_analytic (a b z : ℂ) : AnalyticAt ℂ (affine a b) z :=
  (analyticAt_const.mul analyticAt_id).add analyticAt_const

theorem affine_deriv (u : ℂ → E) (a b : ℂ) (d : ℕ) :
    iteratedDeriv d (u ∘ affine a b) = (a ^ d) • (iteratedDeriv d u ∘ affine a b) := by
  induction d with
  | zero => simp
  | succ n ih =>
    rw [iteratedDeriv_succ, ih, iteratedDeriv_succ]
    funext z
    rw [deriv_const_smul_field, Pi.smul_apply, pow_succ, mul_smul]
    have eq := deriv_comp_mul_left a (fun x ↦ iteratedDeriv n u (x + b)) z
    rw [deriv_comp_add_const] at eq
    exact congrArg (fun y ↦ a ^ n • y) eq

def scaled {d : ℕ} (a b : ℂ) (F : ℂ × (Fin d → E) → E) (p : ℂ × (Fin d → E)) : E :=
  a ^ d • F (a * p.1 + b, fun i ↦ (a ^ i.val)⁻¹ • p.2 i)

theorem scaled_id {d : ℕ} (F : ℂ × (Fin d → E) → E) : scaled 1 0 F = F := by
  funext p
  simp [scaled]

/-- Rescaling twice is rescaling once, so scaling by `a⁻¹` afterwards restores the problem. -/
theorem scaled_scaled {d : ℕ} (F : ℂ × (Fin d → E) → E) (a b c e : ℂ) :
    scaled c e (scaled a b F) = scaled (a * c) (a * e + b) F := by
  funext p
  simp only [scaled, smul_smul, mul_pow, mul_inv, mul_comm (c ^ d)]
  congr 3
  ring

/-- The covariance computation at one point. Recover the old state by undoing each derivative's
own power of the nonzero scale, then multiply the right hand side by the top power. -/
theorem scaled_eq {d : ℕ} {F : ℂ × (Fin d → E) → E} {a : ℂ} (ha : a ≠ 0) (b : ℂ) {u f : ℂ → E}
    {x : ℂ} (he : f =ᶠ[𝓝 x] u ∘ affine a b)
    (hu : iteratedDeriv d u (affine a b x) = F (affine a b x, state d u (affine a b x))) :
    iteratedDeriv d f x = scaled a b F (x, state d f x) := by
  have hd (n : ℕ) : iteratedDeriv n f x = a ^ n • iteratedDeriv n u (affine a b x) := by
    rw [he.iteratedDeriv_eq n, affine_deriv]
    rfl
  have hs : (fun i : Fin d ↦ (a ^ i.val)⁻¹ • state d f x i) = state d u (affine a b x) := by
    funext i
    simp only [state, hd, inv_smul_smul₀ (pow_ne_zero _ ha)]
  rw [hd, scaled, hs]
  exact congrArg (fun y ↦ a ^ d • y) hu

/-- Covariance for any order. -/
theorem scale_covariance {d : ℕ} (F : ℂ × (Fin d → E) → E) {a : ℂ} (ha : a ≠ 0) (b : ℂ) :
    Transports (affine a b) (solution (ode d F)) (solution (ode d (scaled a b F))) := by
  intro U s
  refine ⟨hol_pullback E (φ := affine a b) (affine_analytic a b) U ((inclusion _).app _ s), ?_⟩
  exact fun x ↦ scaled_eq ha b (pullback_rep s x) (s.property.2 ⟨affine a b x, x.property⟩)

/-- Agreement with minus the second derivative of *any* local analytic logarithm. -/
theorem tau_log {u ℓ : ℂ → ℂ} {z : ℂ} (h : u =ᶠ[𝓝 z] Complex.exp ∘ ℓ)
    (hℓ : AnalyticAt ℂ ℓ z) : tau u z = -deriv (deriv ℓ) z := by
  have eq : deriv u / u =ᶠ[𝓝 z] deriv ℓ := by
    refine (h.deriv.div h).trans ?_
    filter_upwards [hℓ.eventually_analyticAt] with w hw
    change deriv (fun x ↦ Complex.exp (ℓ x)) w / Complex.exp (ℓ w) = _
    rw [hw.differentiableAt.hasDerivAt.cexp.deriv, mul_div_cancel_left₀ _ (Complex.exp_ne_zero _)]
  exact congrArg Neg.neg eq.deriv_eq

end PadeTaylor
