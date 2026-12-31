module

public import PadeTaylor.Charts.AnalyticMaps
public import PadeTaylor.Charts.ODE
public import Mathlib.Analysis.Meromorphic.NormalForm

/-!
# Charts that contain poles

The natural disc of a Padé chart contains poles of the solution, where a section of
`solution` cannot live. `mero` is the sheaf of meromorphic functions in normal form (the value
at a pole is 0 and removable singularities are removed), so equal germs still mean equal
functions. It satisfies `HasIdentity`, so `matches_iff_components`, `Atlas.extendChecked`,
`disc_matching`, the nerve and continuation hold for charts with poles.

For `glue!`: two charts are determined to agree by the full state at one **regular** point of
the overlap (`meroODE_rigidity`); a pole carries no such information. A numerical chart may
report any value at a pole, so its error bound holds there only if the profile is large.
-/

@[expose] public section

open CategoryTheory TopologicalSpace TopCat Opposite Filter
open scoped Topology
noncomputable section

namespace PadeTaylor

variable {E : Type} [NormedAddCommGroup E] [NormedSpace ℂ E] {U V : Opens Plane}

/-- Meromorphic functions, normalised so that a function is determined by its germs. -/
def mero (E : Type) [NormedAddCommGroup E] [NormedSpace ℂ E] : Rule Plane E :=
  onGerms (fun z f ↦ MeromorphicNFAt f z) fun _ _ _ h hf ↦ (meromorphicNFAt_congr h).mp hf

def meroSolution (P : Rule Plane E) : Rule Plane E := (mero E).and P

class IsMero (P : Rule Plane E) : Prop where
  meromorphicOn : ∀ {U : Opens Plane} (s : Sec P U), MeromorphicNFOn (rep s.val) (U : Set ℂ)

instance : IsMero (mero E) := ⟨fun s _ hz ↦ s.property ⟨_, hz⟩⟩
instance (P : Rule Plane E) : IsMero (meroSolution P) := ⟨fun s _ hz ↦ s.property.1 ⟨_, hz⟩⟩

/-- The identity theorem across poles: the order of the difference is infinite at one point of
a connected set exactly when it is infinite at all of them. -/
instance (P : Rule Plane E) [IsMero P] : HasIdentity P := by
  refine ⟨fun s t L hL hU hV z hz he x hx ↦ ?_⟩
  have hs (y) (hy : y ∈ L) := IsMero.meromorphicOn s (hU hy)
  have ht (y) (hy : y ∈ L) := IsMero.meromorphicOn t (hV hy)
  have hd : MeromorphicOn (rep s.val - rep t.val) L := fun y hy ↦
    (hs y hy).meromorphicAt.sub (ht y hy).meromorphicAt
  have top : meromorphicOrderAt (rep s.val - rep t.val) x = ⊤ := by
    refine hd.meromorphicOrderAt_eq_top_of_isPreconnected hL hz hx ?_
    refine meromorphicOrderAt_eq_top_iff.mpr ?_
    filter_upwards [he.filter_mono nhdsWithin_le_nhds] with w hw
    exact sub_eq_zero.mpr hw
  refine (((hs x hx).eventuallyEq_nhdsNE_iff_eventuallyEq_nhds (ht x hx)).mp ?_).eq_of_nhds
  filter_upwards [meromorphicOrderAt_eq_top_iff.mp top] with w hw
  exact sub_eq_zero.mp hw

/-- The equation away from the poles: at each point, on a punctured neighbourhood. -/
def meroODE (d : ℕ) (F : ℂ × (Fin d → E) → E) : Rule Plane E :=
  onGerms (fun z u ↦ ∀ᶠ w in 𝓝[≠] z, iteratedDeriv d u w = F (w, state d u w)) (by
    intro z f g h hf
    filter_upwards [hf, h.eventuallyEq_nhds.filter_mono nhdsWithin_le_nhds] with w hw he
    have hs : state d f w = state d g w := funext fun i ↦ he.iteratedDeriv_eq i.val
    rwa [← he.iteratedDeriv_eq d, ← hs])

/-- Every holomorphic solution is a meromorphic one, compatibly with restriction. -/
def meroInclusion (d : ℕ) (F : ℂ × (Fin d → E) → E) :
    sections (solution (ode d F)) ⟶ sections (meroSolution (meroODE d F)) where
  app U := ↾fun s ↦ ⟨s.val, fun z ↦ (s.property.1 z).meromorphicNFAt, fun z ↦ by
    filter_upwards [mem_nhdsWithin_of_mem_nhds (U.unop.isOpen.mem_nhds z.property)] with w hw
    exact s.property.2 ⟨w, hw⟩⟩
  naturality _ _ _ := rfl

/-- Scale covariance for charts with poles. -/
theorem mero_scale_covariance {d : ℕ} (F : ℂ × (Fin d → E) → E) {a : ℂ} (ha : a ≠ 0) (b : ℂ) :
    Transports (affine a b) (meroSolution (meroODE d F))
      (meroSolution (meroODE d (scaled a b F))) := by
  intro U s
  refine ⟨fun x ↦ ?_, fun x ↦ ?_⟩
  · exact (meromorphicNFAt_congr (pullback_rep s x)).mpr
      ((s.property.1 ⟨affine a b x, x.property⟩).comp_analyticAt (affine_analytic a b x))
  · have hp : Tendsto (affine a b) (𝓝[≠] x.val) (𝓝[≠] affine a b x) := by
      refine tendsto_nhdsWithin_of_tendsto_nhds_of_eventually_within _
        ((affine_analytic a b x).continuousAt.tendsto.mono_left nhdsWithin_le_nhds) ?_
      filter_upwards [self_mem_nhdsWithin] with w hw h
      exact hw (mul_left_cancel₀ ha (add_right_cancel h))
    filter_upwards [hp.eventually (s.property.2 ⟨affine a b x, x.property⟩),
      (pullback_rep s x).eventuallyEq_nhds.filter_mono nhdsWithin_le_nhds] with w hw he
    exact scaled_eq ha b he hw

variable [CompleteSpace E] {d : ℕ} {F : ℂ × (Fin d → E) → E} {z : ℂ}

theorem state_continuousAt {u : ℂ → E} (hu : AnalyticAt ℂ u z) (n : ℕ) :
    ContinuousAt (iteratedDeriv n u) z := by
  rw [iteratedDeriv_eq_iterate]
  exact (hu.iterated_deriv n).continuousAt

/-- Near a regular point a meromorphic solution is a holomorphic one, at the point itself too. -/
theorem exists_regular (s : Sec (meroSolution (meroODE d F)) U) (hz : z ∈ U)
    (ha : AnalyticAt ℂ (rep s.val) z) (hF : AnalyticAt ℂ F (z, state d (rep s.val) z)) :
    ∃ (W : Opens Plane) (h : W ≤ U), z ∈ W ∧
      (solution (ode d F)).pred (restrict h s).val := by
  have hc : ContinuousAt (fun w ↦ F (w, state d (rep s.val) w)) z :=
    ContinuousAt.comp (f := fun w ↦ (w, state d (rep s.val) w)) hF.continuousAt
      (continuousAt_id.prodMk (continuousAt_pi.mpr fun i ↦ state_continuousAt ha i.val))
  have eq := ((state_continuousAt ha d).eventuallyEq_nhds_iff_eventuallyEq_nhdsNE hc).mp
    (s.property.2 ⟨z, hz⟩)
  obtain ⟨S, hS, ho, hx⟩ := eventually_nhds_iff.mp
    (eq.and (ha.eventually_analyticAt.and (U.isOpen.eventually_mem hz)))
  have h : (⟨S, ho⟩ : Opens Plane) ≤ U := fun w hw ↦ (hS w hw).2.2
  refine ⟨⟨S, ho⟩, h, hx, fun w ↦ ?_, fun w ↦ ?_⟩
  · exact (hS w w.property).2.1.congr (rep_res (homOfLE h) s.val w).symm
  · have he := rep_res (homOfLE h) s.val w
    refine (he.iteratedDeriv_eq d).trans ((hS w w.property).1.trans ?_)
    exact congrArg (fun p ↦ F (w, p)) (funext fun i ↦ (he.iteratedDeriv_eq i.val).symm)

/-- The matching criterion for `glue!` when the discs contain poles. The common state is
compared at one regular point, and the overlap need only be connected with its poles included. -/
theorem meroODE_rigidity (hd : 0 < d) (s : Sec (meroSolution (meroODE d F)) U)
    (t : Sec (meroSolution (meroODE d F)) V) (hc : IsPreconnected (↑U ∩ ↑V : Set ℂ))
    (hu : z ∈ U) (hv : z ∈ V) (hs : AnalyticAt ℂ (rep s.val) z) (ht : AnalyticAt ℂ (rep t.val) z)
    (hF : AnalyticAt ℂ F (z, state d (rep s.val) z))
    (h : state d (rep s.val) z = state d (rep t.val) z) : Matches s t := by
  obtain ⟨A, hA, za, pa⟩ := exists_regular s hu hs hF
  obtain ⟨B, hB, zb, pb⟩ := exists_regular t hv ht (h ▸ hF)
  obtain ⟨r, hr, hb⟩ := Metric.isOpen_iff.mp (A.isOpen.inter B.isOpen) z ⟨za, zb⟩
  let W := disc z r
  have zw : z ∈ W := Metric.mem_ball_self hr
  let a : Sec (solution (ode d F)) W :=
    restrict (P := solution (ode d F)) (fun _ hw ↦ (hb hw).1) ⟨_, pa⟩
  let b : Sec (solution (ode d F)) W :=
    restrict (P := solution (ode d F)) (fun _ hw ↦ (hb hw).2) ⟨_, pb⟩
  have ea : rep a.val =ᶠ[𝓝 z] rep s.val :=
    rep_res (homOfLE (show W ≤ U from fun _ hw ↦ hA (hb hw).1)) s.val ⟨z, zw⟩
  have eb : rep b.val =ᶠ[𝓝 z] rep t.val :=
    rep_res (homOfLE (show W ≤ V from fun _ hw ↦ hB (hb hw).2)) t.val ⟨z, zw⟩
  have sa : state d (rep a.val) z = state d (rep s.val) z :=
    funext fun i ↦ ea.iteratedDeriv_eq i.val
  have sb : state d (rep b.val) z = state d (rep t.val) z :=
    funext fun i ↦ eb.iteratedDeriv_eq i.val
  have hab : Matches a b := ode_rigidity hd a b
    ((convex_ball z r).inter (convex_ball z r)).isPreconnected zw zw (sa ▸ hF)
    (sa.trans (h.trans sb.symm))
  refine rigidity_near hc hu hv (ea.symm.trans (EventuallyEq.trans ?_ eb))
  filter_upwards [W.isOpen.mem_nhds zw] with w hw
  exact (matches_iff_rep a b).mp hab ⟨hw, hw⟩

theorem meroODE_disc_rigidity (hd : 0 < d) {a b : ℂ} {r q : ℝ}
    (s : Sec (meroSolution (meroODE d F)) (disc a r))
    (t : Sec (meroSolution (meroODE d F)) (disc b q)) (hu : z ∈ disc a r) (hv : z ∈ disc b q)
    (hs : AnalyticAt ℂ (rep s.val) z) (ht : AnalyticAt ℂ (rep t.val) z)
    (hF : AnalyticAt ℂ F (z, state d (rep s.val) z))
    (h : state d (rep s.val) z = state d (rep t.val) z) : Matches s t :=
  meroODE_rigidity hd s t ((convex_ball _ _).inter (convex_ball _ _)).isPreconnected
    hu hv hs ht hF h

/-- The τ map on all of a chart, zeros of `τ` included: `u = −(log τ)″` has a pole there.
`tauMap` covers only charts without zeros. -/
def tauMero : sections (hol ℂ) ⟶ sections (mero ℂ) where
  app U := ↾fun s ↦ ⟨fun z ↦ toMeromorphicNFAt (tau (rep s.val)) z z, fun z ↦ by
    have hm : MeromorphicOn (tau (rep s.val)) (U.unop : Set ℂ) := fun w hw ↦
      have h := (analytic s w hw).meromorphicAt
      (h.deriv.div h).deriv.neg
    refine (meromorphicNFOn_toMeromorphicNFOn (tau (rep s.val)) (U.unop : Set ℂ) z.property
      |> (meromorphicNFAt_congr ?_).mp)
    filter_upwards [U.unop.isOpen.mem_nhds z.property] with w hw
    exact (toMeromorphicNFOn_eq_toMeromorphicNFAt hm hw).trans (rep_eq (U := U.unop)
      (fun z ↦ toMeromorphicNFAt (tau (rep s.val)) z z) hw).symm⟩
  naturality U V i := by
    refine ConcreteCategory.hom_ext _ _ fun (s : Sec (hol ℂ) U.unop) ↦
      Subtype.ext (funext fun (x : V.unop) ↦ ?_)
    have h := rep_res i.unop s.val x
    have e : tau (rep (restrict i.unop.le s).val) =ᶠ[𝓝 x.val] tau (rep s.val) :=
      (h.deriv.div h).deriv.neg
    exact (toMeromorphicNFAt_eventuallyEq_nhds_congr
      (e.filter_mono nhdsWithin_le_nhds)).eq_of_nhds

theorem tauMero_apply {U : Opens Plane} (s : Sec (hol ℂ) U) (z : U) (h : s.val z ≠ 0) :
    (mapSec tauMero s).val z = tau (rep s.val) z := by
  have ha := analytic s z z.property
  have hz : rep s.val z.val ≠ 0 := by rwa [rep_eq _ z.property]
  have hn : MeromorphicNFAt (tau (rep s.val)) z.val :=
    (ha.deriv.div ha hz).deriv.neg.meromorphicNFAt
  exact congrFun (toMeromorphicNFAt_eq_self.mpr hn) z.val

end PadeTaylor
