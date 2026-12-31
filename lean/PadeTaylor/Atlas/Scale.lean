module

public import PadeTaylor.Atlas.Functoriality
public import PadeTaylor.Atlas.Ownership
public import PadeTaylor.Charts.AnalyticMaps

/-!
# Discs, depth and components under a change of coordinate

Julia's `pullback` along `z ↦ az + b` maps a disc chart to a disc chart: `affine_disc` gives its
centre and scale, `depth_affine` says depth is unchanged and `depthOwner_pullback` that every
point keeps its owner. Along other maps the preimage of a disc can be disconnected
(`LogBranches.disconnected_preimage`, `exp_disconnects`), so a pulled-back chart is
`pullbackChart`, the piece on the connected component of a chosen point.
-/

@[expose] public section

open CategoryTheory TopologicalSpace TopCat Opposite Metric
noncomputable section

namespace PadeTaylor

/-- Distance to the centre in units of the scale. The owner of a point has the least depth. -/
def depth (c : ℂ) (r : ℝ) (z : ℂ) : ℝ := dist z c / r

theorem mem_disc_iff {c z : ℂ} {r : ℝ} (hr : 0 < r) : z ∈ disc c r ↔ depth c r z < 1 := by
  rw [depth, div_lt_one hr]
  exact Iff.rfl

theorem dist_affine {a : ℂ} (ha : a ≠ 0) (b c z : ℂ) :
    dist (a * z + b) c = ‖a‖ * dist z ((c - b) / a) := by
  rw [dist_eq_norm, dist_eq_norm, ← norm_mul, mul_sub, mul_div_cancel₀ _ ha]
  congr 1
  ring

theorem depth_affine {a : ℂ} (ha : a ≠ 0) (b c : ℂ) (r : ℝ) (z : ℂ) :
    depth ((c - b) / a) (r / ‖a‖) z = depth c r (a * z + b) := by
  rw [depth, depth, dist_affine ha, div_div_eq_mul_div, mul_comm]

/-- The preimage of a disc under a rescaling is the disc with rescaled centre and radius. -/
theorem affine_disc {a : ℂ} (ha : a ≠ 0) (b c : ℂ) (r : ℝ) :
    (Opens.map (affine a b)).obj (disc c r) = disc ((c - b) / a) (r / ‖a‖) := by
  ext z
  change dist (a * z + b) c < r ↔ dist z ((c - b) / a) < r / ‖a‖
  rw [dist_affine ha, lt_div_iff₀' (norm_pos_iff.mpr ha)]

variable {X Y : TopCat.{0}} {E : Type} {P : Rule X E} {R : Rule Y E} {φ : Y ⟶ X}

/-- Reading a pulled-back atlas uses the same chart as reading the original at the image point.
With `depth_affine` this is the scale covariance of ownership, ties included. -/
theorem depthOwner_pullback {ι : Type*} [Finite ι] [LinearOrder ι] (A : Atlas P ι)
    (h : Transports φ P R) (depth : X → ι → ℝ) (y : (A.pullback h).cover)
    (hy : φ y.val ∈ A.cover) :
    (depthOwner (fun y i ↦ depth (φ y) i) (A.pullback h).pieces y).val =
      (depthOwner depth A.pieces ⟨φ y.val, hy⟩).val :=
  leastOwner_unique (fun (y : Y) i ↦ toLex (depth (φ y) i, i)) y
    (fun _ _ e ↦ congrArg (fun p ↦ (ofLex p).2) e) _
    (depthOwner depth A.pieces ⟨φ y.val, hy⟩).property
    (fun j hj ↦ leastOwner_min (fun x i ↦ toLex (depth x i, i)) (a := A.pieces)
      ⟨φ y.val, hy⟩ (j := j) hj)

/-- The connected chart cut out of a piece by the component of a point. -/
def componentChart [LocallyConnectedSpace X] (a : Piece P) {x : X} (hx : x ∈ a.dom) : Chart P :=
  chart (U := ⟨connectedComponentIn (a.dom : Set X) x, a.dom.isOpen.connectedComponentIn⟩)
    (restrict (connectedComponentIn_subset (a.dom : Set X) x) a.sec)
    ⟨⟨x, mem_connectedComponentIn hx⟩, isPreconnected_connectedComponentIn⟩

theorem componentChart_hom [LocallyConnectedSpace X] (a : Piece P) {x : X} (hx : x ∈ a.dom) :
    Nonempty ((componentChart a hx).obj ⟶ a) :=
  (piece_hom_iff _ _).mpr ⟨connectedComponentIn_subset (a.dom : Set X) x, rfl⟩

/-- Pull a connected chart back to the component of a chosen point of its preimage. -/
def pullbackChart [LocallyConnectedSpace Y] (h : Transports φ P R) (a : Chart P) {y : Y}
    (hy : φ y ∈ a.obj.dom) : Chart R :=
  componentChart ((pullbackFunctor h).obj a.obj) (x := y) hy

/-- A disc away from the branch point has one preimage under `exp` on every sheet. -/
theorem exp_disconnects :
    ¬ IsPreconnected ((Opens.map exponential).obj (disc 1 (1 / 2)) : Set ℂ) := by
  intro hc
  have mem {z : ℂ} (h : Complex.exp z = 1) :
      z ∈ ((Opens.map exponential).obj (disc 1 (1 / 2)) : Set ℂ) := by
    change dist (Complex.exp z) 1 < 1 / 2
    rw [h, dist_self]
    norm_num
  obtain ⟨z, hz, he⟩ := hc.intermediate_value (mem Complex.exp_zero) (mem Complex.exp_two_pi_mul_I)
    Complex.continuous_im.continuousOn (show Real.pi ∈ Set.Icc _ _ by
      constructor <;> simp <;> linarith [Real.pi_pos])
  change dist (Complex.exp z) 1 < 1 / 2 at hz
  have hr := (Complex.abs_re_le_norm (Complex.exp z - 1)).trans_lt (dist_eq_norm _ (1 : ℂ) ▸ hz)
  rw [Complex.sub_re, Complex.exp_re, he, Real.cos_pi, Complex.one_re, abs_lt] at hr
  linarith [Real.exp_pos z.re]

end PadeTaylor
