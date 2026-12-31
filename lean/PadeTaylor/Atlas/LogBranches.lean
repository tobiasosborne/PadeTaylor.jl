module

public import PadeTaylor.Atlas.Nerve
public import PadeTaylor.Atlas.Defect
public import PadeTaylor.Charts.AnalyticMaps
public import Mathlib.Analysis.Complex.Convex
public import Mathlib.Analysis.SpecialFunctions.Complex.Analytic

/-!
# Counterexamples for `glue!`, `compare`, `nerve` and `pullback`

The two branches of log agree above the axis and disagree below it.
See `disconnected_overlap`, `not_transitive`, `connected_nerve_failure` and
`disconnected_preimage`. Numerically, the disagreement on the lower overlap is detected only when
it exceeds the sum of both errors. Reachability in the graph does not imply equality of sheets.
-/

@[expose] public section

open CategoryTheory TopCat TopologicalSpace Complex Set
noncomputable section

namespace PadeTaylor.LogBranches

def slit : Opens Plane := ⟨slitPlane, isOpen_slitPlane⟩
def opposite : Opens Plane := ⟨{z : ℂ | -z ∈ slitPlane}, isOpen_slitPlane.preimage continuous_neg⟩
def upper : Opens Plane := ⟨{z : ℂ | 0 < z.im}, isOpen_lt continuous_const continuous_im⟩
def lower : Opens Plane := ⟨{z : ℂ | z.im < 0}, isOpen_lt continuous_im continuous_const⟩
def east : Opens Plane := ⟨{z : ℂ | 0 < z.re}, isOpen_lt continuous_const continuous_re⟩
def west : Opens Plane := ⟨{z : ℂ | z.re < 0}, isOpen_lt continuous_re continuous_const⟩

/-- Both branches live in the same sheaf, cut out by exp y = z. -/
def logs := solution (algebraic fun z y ↦ exp y - z)
instance : IsHol logs := by unfold logs; infer_instance

def first : Sec logs slit :=
  ⟨fun z ↦ log z, (ofAnalytic (D := slit) log fun _ hz ↦ analyticAt_clog hz).property,
    fun z ↦ by
      change exp (rep (fun w : slit ↦ log w) z) - z.val = 0
      rw [rep_eq _ z.property, exp_log (slitPlane_ne_zero z.property), sub_self]⟩

def other (z : ℂ) := log (-z) + Real.pi * I

def second : Sec logs opposite :=
  ⟨fun z ↦ other z, (ofAnalytic (D := opposite) other fun z hz ↦
    (analyticAt_id.neg.clog hz).add analyticAt_const).property,
    fun z ↦ by
      change exp (rep (fun w : opposite ↦ other w) z) - z.val = 0
      rw [rep_eq _ z.property, other, exp_add, exp_pi_mul_I,
        exp_log (slitPlane_ne_zero (show -z.val ∈ slitPlane from z.property))]
      ring⟩

theorem above {z : ℂ} (hz : 0 < z.im) : log z = other z := by
  have hn : (-z).arg < 0 := arg_neg_iff.mpr (by simpa)
  have he := log_mul (show -z ≠ 0 by
    intro h
    simp [neg_eq_zero.mp h] at hz) (show (-1 : ℂ) ≠ 0 by simp)
    (by rw [arg_neg_one]; exact ⟨by linarith [neg_pi_lt_arg (-z), Real.pi_pos], by linarith⟩)
  simpa [log_neg_one, other] using he

theorem below {z : ℂ} (hz : z.im < 0) : log z ≠ other z := by
  intro he
  have h := congrArg Complex.im he
  simp only [other, add_im, log_im, mul_I_im, ofReal_re] at h
  have hl := arg_neg_iff.mpr hz
  have hr := arg_nonneg_iff.mpr (show 0 ≤ (-z).im by simpa using hz.le)
  linarith [Real.pi_pos]

theorem upper_slit : upper ≤ slit :=
  fun _ hz ↦ mem_slitPlane_iff.mpr (.inr (ne_of_gt hz))

theorem upper_opposite : upper ≤ opposite := by
  intro z hz
  exact mem_slitPlane_iff.mpr (.inr (by simpa using (ne_of_gt (show 0 < z.im from hz))))

theorem lower_opposite : lower ≤ opposite := by
  intro z hz
  exact mem_slitPlane_iff.mpr (.inr (by simpa using (ne_of_lt (show z.im < 0 from hz))))

def middle := restrict upper_slit first

theorem upper_match : Matches middle second := fun _ h _ ↦ above h

theorem mismatch : ¬ Matches first second :=
  fun h ↦ below (z := -I) (by simp) (h (-I)
    (show -I ∈ slitPlane by simp [mem_slitPlane_iff])
    (lower_opposite (show (-I : ℂ).im < 0 by simp)))

theorem slit_connected : IsConnected (slit : Set ℂ) :=
  (starConvex_one_slitPlane.isPathConnected (by simp [mem_slitPlane_iff])).isConnected

theorem opposite_connected : IsConnected (opposite : Set ℂ) := by
  have e : (opposite : Set ℂ) = Neg.neg '' (slit : Set ℂ) := by
    ext z
    constructor
    · exact fun hz ↦ ⟨-z, hz, neg_neg z⟩
    · rintro ⟨w, hw, rfl⟩
      change - - w ∈ slitPlane
      rwa [neg_neg]
  rw [e]
  exact slit_connected.image _ continuous_neg.continuousOn

/-- Even connected individual charts can share a germ and fail to match. -/
theorem disconnected_overlap :
    IsConnected (slit : Set ℂ) ∧ IsConnected (opposite : Set ℂ) ∧
    (∃ h k, germ first I h = germ second I k) ∧
    ¬ IsPreconnected (↑slit ∩ ↑opposite : Set ℂ) ∧ ¬ Matches first second := by
  have hu : I ∈ upper := show 0 < I.im by simp
  have he : germ first I (upper_slit hu) = germ second I (upper_opposite hu) :=
    ((sections logs).germ_res_apply (homOfLE upper_slit) I hu first).symm.trans
      (upper_match.germ_eq hu (upper_opposite hu))
  exact ⟨slit_connected, opposite_connected, ⟨_, _, he⟩, fun hc ↦ mismatch (rigidity hc he),
    mismatch⟩

theorem not_transitive :
    ¬ (∀ a b c : Atlas logs Unit, a.Equivalent b → b.Equivalent c → a.Equivalent c) := by
  intro h
  let A := Atlas.single (piece first)
  let B := Atlas.single (piece middle)
  let C := Atlas.single (piece second)
  have ab := (A.equivalent_iff B).mpr fun _ _ _ _ _ ↦ rfl
  have bc := (B.equivalent_iff C).mpr fun _ _ ↦ upper_match
  exact mismatch ((A.equivalent_iff C).mp (h A B C ab bc) () ())

inductive Side | right | top | left | bottom deriving DecidableEq
open Side

def family : Side → Piece logs
  | right => piece (restrict (V := east) (fun _ hz ↦ mem_slitPlane_iff.mpr (.inl hz)) first)
  | top => piece middle
  | left => piece (restrict (V := west) (fun z hz ↦
      mem_slitPlane_iff.mpr (.inl (show 0 < (-z).re by
        simpa using (show z.re < 0 from hz)))) second)
  | bottom => piece (restrict lower_opposite second)

theorem convex_dom (i : Side) : Convex ℝ ((family i).dom : Set ℂ) := by
  cases i
  · exact convex_halfSpace_re_gt _
  · exact convex_halfSpace_im_gt _
  · exact convex_halfSpace_re_lt _
  · exact convex_halfSpace_im_lt _

theorem connected_graph : (nerve family).Connected := by
  have rt : (nerve family).Adj right top :=
    ⟨by decide, ⟨1 + I, show 0 < (1 + I).re by simp, show 0 < (1 + I).im by simp⟩,
      fun _ _ _ ↦ rfl⟩
  have tl : (nerve family).Adj top left :=
    ⟨by decide, ⟨-1 + I, show 0 < (-1 + I).im by simp, show (-1 + I).re < 0 by simp⟩,
      fun _ h _ ↦ above h⟩
  have lb : (nerve family).Adj left bottom :=
    ⟨by decide, ⟨-1 - I, show (-1 - I).re < 0 by simp, show (-1 - I).im < 0 by simp⟩,
      fun _ _ _ ↦ rfl⟩
  refine ((nerve family).connected_iff_exists_forall_reachable).mpr ⟨top, ?_⟩
  rintro (_ | _ | _ | _)
  · exact rt.reachable.symm
  · exact .rfl
  · exact tl.reachable
  · exact tl.reachable.trans lb.reachable

theorem connected_nerve_failure :
    (nerve family).Connected ∧
    (∀ i j, IsPreconnected (↑(family i).dom ∩ ↑(family j).dom : Set ℂ)) ∧
    ¬ Matching family := by
  refine ⟨connected_graph, fun i j ↦ ((convex_dom i).inter (convex_dom j)).isPreconnected, ?_⟩
  intro h
  exact below (z := 1 - I) (by simp) (h right bottom (1 - I)
    (show 0 < (1 - I).re by simp) (show (1 - I).im < 0 by simp))

def square : Plane ⟶ Plane := TopCat.ofHom ⟨fun z ↦ z * z, by fun_prop⟩

theorem disconnected_preimage :
    (∀ z, AnalyticAt ℂ square z) ∧ IsConnected (east : Set ℂ) ∧
    ¬ IsPreconnected ((Opens.map square).obj east : Set ℂ) := by
  refine ⟨fun _ ↦ analyticAt_id.mul analyticAt_id,
    ⟨⟨1, show 0 < (1 : ℂ).re by simp⟩, (convex_halfSpace_re_gt 0).isPreconnected⟩, ?_⟩
  intro hc
  obtain ⟨z, hz, he⟩ := hc.intermediate_value
    (a := -1) (b := 1) (show 0 < ((-1 : ℂ) * -1).re by simp)
    (show 0 < ((1 : ℂ) * 1).re by simp) continuous_re.continuousOn
    (show (0 : ℝ) ∈ Icc (-1 : ℂ).re (1 : ℂ).re by simp)
  change 0 < (z * z).re at hz
  rw [mul_re, he] at hz
  nlinarith [sq_nonneg z.im]

theorem no_glue :
    ¬ ∃ s : Sec logs (support family),
      ∀ i, restrict (le_support family i) s = (family i).sec :=
  fun h ↦ connected_nerve_failure.2.2 ((matching_iff_glue family).mpr h)

end PadeTaylor.LogBranches
