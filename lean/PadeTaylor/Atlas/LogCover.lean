module

public import PadeTaylor.Atlas.LogBranches
public import Mathlib.Analysis.Complex.CoveringMap

/-!
# A nontrivial continuation oracle

An exactly known case for `nerve` and continuation: the space of logarithm germs is homeomorphic
to ℂ.
Projection to the punctured plane is a covering. A positive circuit about zero changes
every lifted logarithm by 2πi (`one_turn`). A numerical measurement of that increment carries
the errors of both endpoints. When they are small, the values before and after one circuit differ
by more than their sum, so the two charts are not on one sheet.
-/

@[expose] public section

open CategoryTheory TopCat TopologicalSpace Complex Filter
open scoped Topology
noncomputable section

namespace PadeTaylor

theorem germValue_continuous {E : Type} [NormedAddCommGroup E] [NormedSpace ℂ E]
    (P : Rule Plane E) [IsHol P] : Continuous (germValue (P := P)) := by
  refine continuous_iff_continuousAt.mpr fun g ↦ ?_
  obtain ⟨U, hx, s, hs⟩ := (sections P).exists_germ_eq g.germ
  change Sec P U at s
  have hc := (IsHol.analyticOn s g.base hx).continuousAt
  refine (hc.comp (projection_localHomeomorph P).continuous.continuousAt).congr ?_
  filter_upwards [g.eventually_nhds hx s hs] with h hh
  obtain ⟨hm, he⟩ := hh
  exact (rep_eq s.val hm).trans ((stalkToFiber_germ P U h.base hm s).symm.trans
    (congrArg (fun u ↦ stalkToFiber P h.base u) he.symm))

namespace LogBranches

theorem exp_value (g : Etale logs) : exp (germValue g) = g.base := by
  obtain ⟨U, h, s, he⟩ := (sections logs).exists_germ_eq g.germ
  change Sec logs U at s
  have eq : germValue g = s.val ⟨g.base, h⟩ :=
    (congrArg (fun u ↦ stalkToFiber logs g.base u) he.symm).trans
      (stalkToFiber_germ logs U g.base h s)
  rw [eq, ← rep_eq s.val h]
  exact sub_eq_zero.mp (s.property.2 ⟨g.base, h⟩)

theorem local_exp : IsLocalHomeomorph exp :=
  (isOpen_compl_singleton (X := ℂ) (x := 0)).isOpenEmbedding_subtypeVal.isLocalHomeomorph.comp
    isCoveringMap_exp.isLocalHomeomorph

theorem value_injective : Function.Injective (germValue (P := logs)) := by
  intro a b h
  have e := (exp_value a).symm.trans ((congrArg exp h).trans (exp_value b))
  rcases a with ⟨x, a⟩
  rcases b with ⟨y, b⟩
  change x = y at e
  subst y
  obtain ⟨U, hx, s, hs⟩ := (sections logs).exists_germ_eq a
  obtain ⟨V, hy, t, ht⟩ := (sections logs).exists_germ_eq b
  change Sec logs U at s
  change Sec logs V at t
  have he : rep s.val x = rep t.val x := by
    rw [rep_eq _ hx, rep_eq _ hy, ← stalkToFiber_germ logs U x hx s,
      ← stalkToFiber_germ logs V x hy t, hs, ht]
    exact h
  obtain ⟨W, ho, hw, hi⟩ := local_exp.isLocallyInjective (rep s.val x)
  have hc := (IsHol.analyticOn s x hx).continuousAt
  have hd := (IsHol.analyticOn t x hy).continuousAt
  have eq : rep s.val =ᶠ[𝓝 x] rep t.val := by
    filter_upwards [hc.eventually (ho.eventually_mem hw),
      hd.eventually (ho.eventually_mem (he ▸ hw)), U.isOpen.mem_nhds hx,
      V.isOpen.mem_nhds hy] with z h₁ h₂ hu hv
    exact hi h₁ h₂ ((sub_eq_zero.mp (s.property.2 ⟨z, hu⟩)).trans
      (sub_eq_zero.mp (t.property.2 ⟨z, hv⟩)).symm)
  exact congrArg (fun u ↦ Presheaf.EtaleSpace.mk (F := sections logs) x u)
    (hs.symm.trans ((germ_of_eventuallyEq hx hy eq).trans ht))

/-- The branch centred at exp w whose value there is w, with a rotated slit. -/
def rotated (w : ℂ) : Opens Plane :=
  ⟨{z : ℂ | z / exp w ∈ slitPlane}, isOpen_slitPlane.preimage (by fun_prop)⟩

def branch (w : ℂ) : Sec logs (rotated w) := by
  let f := fun z ↦ log (z / exp w) + w
  have ha : AnalyticOnNhd ℂ f (rotated w : Set ℂ) := fun z hz ↦
    ((analyticAt_id.div analyticAt_const (exp_ne_zero w)).clog hz).add analyticAt_const
  refine ⟨fun z ↦ f z, (ofAnalytic _ ha).property, fun z ↦ ?_⟩
  change exp (rep (U := rotated w) (fun y ↦ f y) z) - z.val = 0
  have hn : z.val / exp w ≠ 0 := slitPlane_ne_zero z.property
  rw [rep_eq _ z.property]
  simp only [f, exp_add, exp_log hn, div_mul_cancel₀ _ (exp_ne_zero _), sub_self]

theorem value_surjective : Function.Surjective (germValue (P := logs)) := by
  intro w
  have hx : exp w ∈ rotated w := by
    change exp w / exp w ∈ slitPlane
    simp [exp_ne_zero, mem_slitPlane_iff]
  refine ⟨liftGerm (branch w) ⟨exp w, hx⟩, ?_⟩
  rw [germValue_lift]
  change log (exp w / exp w) + w = w
  simp [exp_ne_zero]

/-- Evaluation identifies the actual space of germs with the exponential cover. -/
def logSpace : Etale logs ≃ₜ ℂ := by
  have hc := germValue_continuous logs
  have he : IsLocalHomeomorph (exp ∘ germValue (P := logs)) := by
    rw [show exp ∘ germValue (P := logs) = projection logs from funext exp_value]
    exact projection_localHomeomorph _
  exact (Equiv.ofBijective _ ⟨value_injective, value_surjective⟩).toHomeomorphOfContinuousOpen
    hc (he.of_comp local_exp hc).isOpenMap

abbrev Base := Domain (punctured 0)

def over : Etale logs → Base := fun g ↦ ⟨exp (logSpace g), exp_ne_zero _⟩

theorem over_eq (g : Etale logs) : (over g).val = g.base := exp_value g

theorem log_cover : IsCoveringMap over := isCoveringMap_exp.comp_homeomorph logSpace

def transport : FundamentalGroupoid Base ⥤ Type := log_cover.monodromyFunctor

/-- Lift the circle by a vertical segment in logarithm coordinates. -/
def turnLift (g : Etale logs) : C(unitInterval, Etale logs) :=
  ⟨fun t ↦ logSpace.symm (logSpace g + (t.val : ℂ) * (2 * Real.pi * I)), by fun_prop⟩

theorem turn_value (g : Etale logs) (t : unitInterval) :
    logSpace (turnLift g t) = logSpace g + (t.val : ℂ) * (2 * Real.pi * I) :=
  logSpace.apply_symm_apply _

theorem turn_start (g : Etale logs) : turnLift g 0 = g := by
  apply logSpace.injective
  simp [turn_value]

theorem turn_end (g : Etale logs) : over (turnLift g 1) = over g := by
  apply Subtype.ext
  change exp (logSpace (turnLift g 1)) = exp (logSpace g)
  simp [turn_value, exp_periodic _]

def circuit (g : Etale logs) : Path (over g) (over g) :=
  ⟨⟨over ∘ turnLift g, log_cover.continuous.comp (turnLift g).continuous⟩,
    congrArg over (turn_start g), turn_end g⟩

theorem circuit_eq (g : Etale logs) (t : unitInterval) :
    (circuit g t).val = (over g).val * exp ((t.val : ℂ) * (2 * Real.pi * I)) := by
  change exp (logSpace (turnLift g t)) = exp (logSpace g) * _
  rw [turn_value, exp_add]

def afterTurn (g : Etale logs) : Etale logs :=
  (log_cover.monodromy (.mk (circuit g)) ⟨g, rfl⟩).val

theorem one_turn (g : Etale logs) :
    germValue (afterTurn g) = germValue g + 2 * Real.pi * I := by
  have he : afterTurn g = turnLift g 1 :=
    log_cover.monodromy_eq_apply_one (γ := circuit g) (e := ⟨g, rfl⟩) rfl (turn_start g)
  change logSpace (afterTurn g) = logSpace g + _
  simp [he, turn_value]

theorem changes_germ (g : Etale logs) : afterTurn g ≠ g := by
  intro h
  have e := one_turn g
  rw [h] at e
  exact two_pi_I_ne_zero (add_left_cancel (e.symm.trans (add_zero _).symm))

end LogBranches
end PadeTaylor
