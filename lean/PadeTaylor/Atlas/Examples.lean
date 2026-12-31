module

public import PadeTaylor.Atlas.Functoriality
public import PadeTaylor.Atlas.Merge
public import PadeTaylor.Atlas.Nerve
public import PadeTaylor.Atlas.Thickening
public import PadeTaylor.Charts.Domains
public import PadeTaylor.Charts.ODE

/-!
# Concrete examples

Glue the solution of u′ = u on two different discs. Read from both, differentiate, rescale,
pull back along exp, compare and merge. Known constant biases give numerical charts with known
errors. A second-order equation exercises the full initial state. `LogBranches` has the
counterexamples.
-/

@[expose] public section

open CategoryTheory TopCat TopologicalSpace Complex Metric
open scoped NNReal
noncomputable section

namespace PadeTaylor.Examples

def growth (p : ℂ × ℂ) := p.2
abbrev Growth := solution (system growth)

def expSec (U : Opens Plane) : Sec Growth U :=
  ⟨fun z ↦ exp z, (ofAnalytic (D := U) exp fun _ _ ↦ analyticAt_cexp).property, fun z ↦ by
    have e := rep_of exp z.property
    exact e.deriv_eq.trans (((congrFun Complex.deriv_exp z.val)).trans e.eq_of_nhds.symm)⟩

def centre (i : Bool) : ℂ := if i then 1 else 0
def D (i : Bool) := disc (centre i) 2

theorem zero_mem (i : Bool) : (0 : ℂ) ∈ D i := by
  change dist (0 : ℂ) (centre i) < 2
  cases i <;> norm_num [centre]

theorem connected_D (i : Bool) : IsConnected (D i : Set ℂ) :=
  ⟨⟨_, zero_mem i⟩, (convex_ball _ _).isPreconnected⟩

def expChart (i : Bool) := chart (expSec (D i)) (connected_D i)

theorem same_state (i j : Bool) : Matches (expSec (D i)) (expSec (D j)) :=
  system_rigidity _ _ ((convex_ball _ _).inter (convex_ball _ _)).isPreconnected
    (zero_mem i) (zero_mem j) analyticAt_snd rfl

def two : Atlas Growth Bool := Atlas.ofCharts expChart same_state

example (i j : Bool) : Matches (expSec (D i)) (expSec (D j)) :=
  disc_rigidity ((same_state i j).germ_eq (zero_mem i) (zero_mem j))

example (i : Bool) : Nonempty (expChart i ⟶ chart (expSec ⊤)
    (show IsConnected (Set.univ : Set ℂ) from isConnected_univ)) :=
  (chart_hom_iff _ _).mpr ⟨le_top, rfl⟩

example : two.glue = expSec two.cover := (two.glue_unique _ fun _ ↦ rfl).symm

example : (nerve two.pieces).Adj false true :=
  ⟨by decide, ⟨0, zero_mem false, zero_mem true⟩, same_state _ _⟩

example : Set.InjOn (projection Growth) (lifted two.pieces) :=
  (matching_iff_injective _).mp two.matching

example (x : two.cover) : read (leastOwner (fun (z : ℂ) i ↦ dist z (centre i)) two.pieces) x =
    exp x := by
  rw [two.read_glue, ← two.glue_unique (expSec two.cover) (fun _ ↦ rfl)]
  rfl

def biased (b : ℂ) (i : Bool) : Numerical ℂ (two.pieces i).dom where
  approx z := exp z + b
  err _ := ‖b‖
  nonneg _ := norm_nonneg _

theorem honest (b : ℂ) (i : Bool) : Thickens (biased b i) (two.pieces i).sec := by
  intro x
  change ‖exp x + b - exp x‖ ≤ ‖b‖
  simp

example (b c : ℂ) (x : ℂ) (h : x ∈ D false) (k : x ∈ D true) :
    ‖exp x + b - (exp x + c)‖ ≤ ‖b‖ + ‖c‖ :=
  overlap_bound (honest b false) (honest c true) (same_state false true) x h k

example (b : ℂ) (o : Owner two.pieces) (x : two.cover) :
    ‖exp x + b - two.glue.val x‖ ≤ ‖b‖ :=
  read_bound two (biased b) (honest b) o x

def oneDisc (i : Bool) := Atlas.single (expChart i).obj

theorem compatible : (oneDisc false).Equivalent (oneDisc true) :=
  (Atlas.equivalent_iff _ _).mpr fun _ _ ↦ same_state _ _

example : (oneDisc false).compare (oneDisc true) = 0 :=
  (Atlas.compare_zero_iff _ _).mpr compatible

example : ((oneDisc false).merge (oneDisc true) compatible).graph = two.graph := by
  ext p
  rw [Atlas.graph_merge]
  constructor
  · rintro (⟨_, hx, e⟩ | ⟨_, hx, e⟩)
    · exact ⟨false, hx, e⟩
    · exact ⟨true, hx, e⟩
  · rintro ⟨_ | _, hx, e⟩
    · exact Or.inl ⟨(), hx, e⟩
    · exact Or.inr ⟨(), hx, e⟩

example (z : two.cover) :
    ((two.map (inclusion (system growth) ≫ differentiate)).glue).val z = exp z := by
  rw [Atlas.map_glue, ← two.glue_unique (expSec two.cover) (fun _ ↦ rfl)]
  exact (rep_of exp z.property).deriv_eq.trans (congrFun Complex.deriv_exp z.val)

example : (two.pullback (exp_pullback growth)).glue =
    restrict (two.pullback_cover (exp_pullback growth)).le
      (pullback (exp_pullback growth) two.glue) := two.pullback_glue _

def expUnit (U : Opens Plane) : Sec (solution nonvanishing) U :=
  ⟨fun z ↦ exp z, (ofAnalytic (D := U) exp fun _ _ ↦ analyticAt_cexp).property,
    fun z ↦ by simpa only [rep_eq _ z.property] using exp_ne_zero z.val⟩

example {U : Opens Plane} (z : U) : (mapSec tauMap (expUnit U)).val z = 0 := by
  have he := rep_of exp z.property
  change -deriv (deriv (rep (U := U) (fun y ↦ exp y)) / rep (U := U) (fun y ↦ exp y)) z.val = 0
  rw [(he.deriv.div he).deriv_eq, Complex.deriv_exp]
  have h : exp / exp = fun _ ↦ (1 : ℂ) := funext fun _ ↦ div_self (exp_ne_zero _)
  rw [h, deriv_const', neg_zero]

/-- The order-two example has a nonzero first derivative and a nonzero second derivative. -/
def rhs (p : ℂ × (Fin 2 → ℂ)) : ℂ := p.2 0

def secondOrder (U : Opens Plane) : Sec (solution (ode 2 rhs)) U :=
  ⟨fun z ↦ exp z, (ofAnalytic (D := U) exp fun _ _ ↦ analyticAt_cexp).property, fun z ↦ by
    have he := rep_of exp z.property
    exact (he.iteratedDeriv_eq 2).trans (by
      simp only [iteratedDeriv_eq_iterate, Function.iterate_succ_apply, Function.iterate_zero_apply,
        Complex.deriv_exp]
      exact (he.iteratedDeriv_eq 0).symm)⟩

example : Matches (secondOrder (D false)) (secondOrder (D true)) := by
  refine ode_rigidity (by decide) _ _ ((convex_ball _ _).inter (convex_ball _ _)).isPreconnected
    (zero_mem false) (zero_mem true) ?_ ?_
  · exact ((ContinuousLinearMap.proj (R := ℂ) (φ := fun _ : Fin 2 ↦ ℂ) 0).analyticAt _).comp
      analyticAt_snd
  · funext i
    exact ((rep_of exp (zero_mem false)).iteratedDeriv_eq i.val).trans
      ((rep_of exp (zero_mem true)).iteratedDeriv_eq i.val).symm

example : Sec (solution (ode 2 (scaled 2 1 rhs))) ((Opens.map (affine 2 1)).obj (D false)) :=
  pullback (scale_covariance rhs (by norm_num : (2 : ℂ) ≠ 0) 1) (secondOrder (D false))

example : TopCat.Sheaf (Type 0) (Domain (punctured 0)) :=
  subsheafToTypes (holOn (punctured 0) ℂ)

example (γ : C(unitInterval, D true)) :
    projection Growth ∘ continueIn (expSec (D true)) γ = Subtype.val ∘ γ :=
  continueIn_lifts _ γ

/-- A nonconstant lift over the whole plane, so every path of any homotopy lifts. -/
def expLift : C(ℂ, Etale Growth) :=
  ⟨fun z ↦ liftGerm (expSec ⊤) ⟨z, True.intro⟩,
    (lift_continuous _).comp (continuous_id.subtype_mk fun _ ↦ True.intro)⟩

open unitInterval in
example {a b : C(I, ℂ)} (H : a.HomotopyRel b {0, 1}) :
    expLift (H (1, 1)) = expLift (H (0, 1)) := by
  let Γ : I → C(I, Etale Growth) := fun t ↦
    expLift.comp ⟨fun u ↦ H (t, u), H.continuous.comp (continuous_const.prodMk continuous_id)⟩
  refine monodromy Growth H Γ (fun _ _ ↦ rfl) ?_
  intro t
  exact congrArg expLift ((H.eq_fst t (.inl rfl)).trans (H.eq_fst 0 (.inl rfl)).symm)

example : Matches (expSec (D true)) (expSec (D false)) :=
  (matches_iff_components).mpr fun x hx ↦
    ⟨x, mem_connectedComponentIn hx, hx.1, hx.2, (same_state _ _).germ_eq hx.1 hx.2⟩

example : Sec (hol (ℂ × ℂ)) (D true) :=
  ofAnalytic (fun z ↦ (exp z, z)) fun _ _ ↦ analyticAt_cexp.prod analyticAt_id

/-- Dijkstra on a directed two-vertex graph with one edge of cost r ↦ 2r + 1. -/
def arc (i j : Bool) : Prop := i = false ∧ j = true
def charge (_ _ : Bool) (r : ℕ) := 2 * r + 1
def label (i : Bool) : ℕ := if i then 3 else 1

theorem feasible (i : Bool) : label i ∈ costs arc charge false 1 i := by
  cases i
  · exact Relation.ReflTransGen.refl
  · exact Relation.ReflTransGen.single ⟨⟨rfl, rfl⟩, rfl⟩

theorem least (i : Bool) : IsLeast (costs arc charge false 1 i) (label i) :=
  optimal_of_relaxed (edge := arc) (cost := charge) (label := label)
    (fun _ _ _ _ _ h ↦ by unfold charge; omega) le_rfl
    (by rintro _ _ ⟨rfl, rfl⟩; exact le_rfl) feasible i

example : IsLeast (costs arc charge false 1 true) (label true) := by
  refine dijkstra_settle (label := label)
    (fun _ _ _ _ _ h ↦ by unfold charge; omega) (fun _ _ _ _ ↦ by unfold charge; omega)
    {false} rfl (fun i _ ↦ least i) ?_ true (by simp) ?_ (feasible true)
  · rintro _ _ _ _ ⟨rfl, rfl⟩
    exact le_rfl
  · rintro (_ | _) h
    · exact (h rfl).elim
    · exact le_rfl

example : Quiver.IsThin (Chart Growth) := inferInstance

abbrev Crossing := solution (algebraic (fun x y : ℂ ↦ y ^ 2 - x ^ 2))

def negativeRoot : Sec Crossing ⊤ :=
  ⟨fun z ↦ -z.val, (ofAnalytic (D := ⊤) (-id) fun _ _ ↦ analyticAt_id.neg).property, fun z ↦ by
    change rep (X := Plane) (U := ⊤) (fun y ↦ -y.val) z ^ 2 - z.val ^ 2 = 0
    rw [rep_eq _ z.property, neg_sq, sub_self]⟩

def positiveRoot : Sec Crossing ⊤ :=
  ⟨fun z ↦ z.val, (ofAnalytic (D := ⊤) id fun _ _ ↦ analyticAt_id).property, fun z ↦ by
    change rep (X := Plane) (U := ⊤) (fun y ↦ y.val) z ^ 2 - z.val ^ 2 = 0
    rw [rep_eq _ z.property, sub_self]⟩

/-- At a multiple root, even a common exact value does not determine the germ. -/
theorem root_not_germ :
    negativeRoot.val ⟨0, True.intro⟩ = positiveRoot.val ⟨0, True.intro⟩ ∧
    germ negativeRoot 0 True.intro ≠ germ positiveRoot 0 True.intro := by
  refine ⟨neg_zero, fun e ↦ ?_⟩
  have hc : IsPreconnected ((Set.univ : Set ℂ) ∩ Set.univ) := by
    rw [Set.inter_self]
    exact isPreconnected_univ
  have he : -(1 : ℂ) = 1 := rigidity hc e 1 True.intro True.intro
  norm_num at he

end PadeTaylor.Examples
