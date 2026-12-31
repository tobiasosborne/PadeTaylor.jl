module

public import PadeTaylor.Atlas.Gluing
public import Mathlib.Order.Prod.Lex.Basic
public import Mathlib.Data.Set.Finite.Lemmas

/-!
# Ownership and reading

`leastOwner_min` is stated for lexicographic (depth, stable index) keys. By `Atlas.read_glue`
and `matching_iff_read_independent` every possible owner gives the same exact value. An
approximate read is within the chosen owner's profile of the glued solution (`read_bound`), so
two owners differ by at most the sum of theirs.
-/

@[expose] public section

open TopCat TopologicalSpace
noncomputable section

namespace PadeTaylor

variable {X : TopCat.{0}} {E : Type} {P : Rule X E} {ι : Type*} {a : ι → Piece P}

abbrev Owner (a : ι → Piece P) := ∀ x : support a, {i // x.val ∈ (a i).dom}

def read (o : Owner a) (x : support a) : E := (a (o x).val).sec.val ⟨x, (o x).property⟩

theorem Atlas.read_glue (A : Atlas P ι) (o : Owner A.pieces) (x : A.cover) :
    read o x = A.glue.val x := (A.glue_apply _ _ (o x).property).symm

/-- Extend any legal decision at one point to a global choice of owners. -/
theorem exists_owner_at (x : support a) (i : ι) (hi : x.val ∈ (a i).dom) :
    ∃ o : Owner a, o x = ⟨i, hi⟩ := by
  classical
  let o : Owner a := fun y ↦ ⟨_, (mem_support.mp y.property).choose_spec⟩
  refine ⟨fun y ↦ if h : y = x then ⟨i, h.symm ▸ hi⟩ else o y, ?_⟩
  simp

theorem matching_iff_read_independent :
    Matching a ↔ ∀ o p : Owner a, read o = read p := by
  constructor
  · intro h o p
    funext x
    exact h _ _ x (o x).property (p x).property
  · intro h i j x hi hj
    let y : support a := ⟨x, le_support a i hi⟩
    obtain ⟨o, ho⟩ := exists_owner_at y i hi
    obtain ⟨p, hp⟩ := exists_owner_at y j hj
    have e := congrFun (h o p) y
    let eval := fun k : {i // y.val ∈ (a i).dom} ↦ (a k.val).sec.val ⟨y, k.property⟩
    exact (congrArg eval ho.symm).trans (e.trans (congrArg eval hp))

section Minimum

variable [Finite ι] {K : Type*} [LinearOrder K] (key : X → ι → K)

theorem exists_min_owner (a : ι → Piece P) (x : support a) :
    ∃ i, x.val ∈ (a i).dom ∧ ∀ j, x.val ∈ (a j).dom → key x i ≤ key x j :=
  Set.exists_min_image {i | x.val ∈ (a i).dom} (key x) (Set.toFinite _) (mem_support.mp x.property)

def leastOwner (a : ι → Piece P) : Owner a :=
  fun x ↦ ⟨(exists_min_owner key a x).choose, (exists_min_owner key a x).choose_spec.1⟩

theorem leastOwner_min (x : support a) {j : ι} (hj : x.val ∈ (a j).dom) :
    key x (leastOwner key a x).val ≤ key x j :=
  (exists_min_owner key a x).choose_spec.2 j hj

theorem leastOwner_unique (x : support a) (hk : Function.Injective (key x.val))
    (i : ι) (hi : x.val ∈ (a i).dom)
    (h : ∀ j, x.val ∈ (a j).dom → key x i ≤ key x j) :
    (leastOwner key a x).val = i :=
  hk (le_antisymm (leastOwner_min key x hi) (h _ (leastOwner key a x).property))

end Minimum

section Depth
variable [Finite ι] [LinearOrder ι] (depth : X → ι → ℝ)

/-- The chart index breaks ties, including exact ties caused by coincident centres. -/
def depthOwner (a : ι → Piece P) : Owner a :=
  leastOwner (fun x i ↦ toLex (depth x i, i)) a

theorem depthOwner_spec (x : support a) {j : ι} (hj : x.val ∈ (a j).dom) :
    depth x (depthOwner depth a x).val ≤ depth x j ∧
      (depth x (depthOwner depth a x).val = depth x j → (depthOwner depth a x).val ≤ j) :=
  Prod.Lex.toLex_le_toLex'.mp (leastOwner_min (fun z i ↦ toLex (depth z i, i)) x hj)

end Depth
end PadeTaylor
