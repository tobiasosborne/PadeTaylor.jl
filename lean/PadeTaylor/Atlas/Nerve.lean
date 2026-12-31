module

public import PadeTaylor.Atlas.Gluing
public import PadeTaylor.Charts.Continuation
public import Mathlib.Combinatorics.SimpleGraph.Connectivity.Connected

/-!
# Glue graph and descent to the base

`nerve` is the graph (one-skeleton) on distinct indices. Test `nerve_iff_sheet` on
connected overlaps, and `component_glue` when projection is single-valued.
`matching_iff_injective` is the exact criterion. An approximate defect beyond the
sum of profiles rules out an edge with honest profiles, never creates one.
-/

@[expose] public section

open CategoryTheory TopCat TopologicalSpace
noncomputable section

namespace PadeTaylor

variable {X : TopCat.{0}} {E : Type} {P : Rule X E} {ι : Type*}

def nerve (a : ι → Piece P) : SimpleGraph ι where
  Adj i j := i ≠ j ∧ (↑(a i).dom ∩ ↑(a j).dom : Set X).Nonempty ∧
    Matches (a i).sec (a j).sec
  symm := ⟨fun _ _ ⟨ne, ⟨x, hi, hj⟩, h⟩ ↦ ⟨ne.symm, ⟨x, hj, hi⟩, h.symm⟩⟩
  loopless := ⟨fun _ h ↦ h.1 rfl⟩

theorem nerve_iff_sheet [NormedAddCommGroup E] [NormedSpace ℂ E] {Q : Rule Plane E}
    [IsHol Q] (a : ι → Piece Q) (i j : ι)
    (hc : IsPreconnected (↑(a i).dom ∩ ↑(a j).dom : Set ℂ)) :
    (nerve a).Adj i j ↔ i ≠ j ∧ (sheet (a i).sec ∩ sheet (a j).sec).Nonempty := by
  rw [sheets_intersect]
  constructor
  · rintro ⟨ne, ⟨x, hi, hj⟩, h⟩
    exact ⟨ne, x, hi, hj, h.germ_eq hi hj⟩
  · rintro ⟨ne, x, hi, hj, he⟩
    exact ⟨ne, ⟨x, hi, hj⟩, rigidity hc he⟩

def lifted (a : ι → Piece P) : Set (Etale P) := ⋃ i, sheet (a i).sec

theorem lifted_open (a : ι → Piece P) : IsOpen (lifted a) := isOpen_iUnion fun _ ↦ sheet_open _

theorem Atlas.lifted_glue (A : Atlas P ι) : lifted A.pieces = sheet A.glue := by
  ext g
  have he (i : ι) (hi : g.base ∈ (A.pieces i).dom) :
      germ (A.pieces i).sec g.base hi =
        germ A.glue g.base (le_support A.pieces i hi) := by
    rw [← A.restrict_glue i]
    exact (sections P).germ_res_apply (homOfLE (le_support A.pieces i)) _ hi A.glue
  constructor
  · intro hg
    obtain ⟨i, hi, h⟩ := Set.mem_iUnion.mp hg
    exact ⟨_, h.trans (he i hi)⟩
  · rintro ⟨hx, h⟩
    obtain ⟨i, hi⟩ := mem_support.mp hx
    exact Set.mem_iUnion.mpr ⟨i, hi, h.trans (he i hi).symm⟩

def germValue (g : Etale P) : E := stalkToFiber P g.base g.germ

theorem germValue_lift {U : Opens X} (s : Sec P U) (x : U) :
    germValue (liftGerm s x) = s.val x := stalkToFiber_germ P U x x.property s

theorem matching_iff_injective (a : ι → Piece P) :
    Matching a ↔ Set.InjOn (projection P) (lifted a) := by
  constructor
  · intro h
    let A : Atlas P ι := ⟨a, h⟩
    change Set.InjOn _ (lifted A.pieces)
    rw [A.lifted_glue, ← range_lift]
    rintro _ ⟨x, rfl⟩ _ ⟨y, rfl⟩ e
    exact congrArg (liftGerm A.glue) (Subtype.ext e)
  · intro h i j x hi hj
    have e : liftGerm (a i).sec ⟨x, hi⟩ = liftGerm (a j).sec ⟨x, hj⟩ :=
      h (Set.mem_iUnion.mpr ⟨i, hi, rfl⟩) (Set.mem_iUnion.mpr ⟨j, hj, rfl⟩) rfl
    rw [← germValue_lift, ← germValue_lift, e]

def component (a : ι → Piece P) (i : ι) (j : {j // (nerve a).Reachable i j}) : Piece P :=
  a j.val

/-- Connected graph components descend exactly when their lifted union has no two
distinct germs above one base point. No convexity assumption is needed for this criterion. -/
theorem component_glue (a : ι → Piece P) (i : ι)
    (h : Set.InjOn (projection P) (lifted (component a i))) :
    ∃! s : Sec P (support (component a i)),
      ∀ j, restrict (le_support (component a i) j) s = (component a i j).sec :=
  (Atlas.mk _ ((matching_iff_injective _).mpr h)).existsUnique_glue

/-- A combinatorial sufficient condition: at each base point one can move
between its owners along edges without leaving the subgraph above that point. -/
theorem matching_of_fibre_paths (a : ι → Piece P)
    (paths : ∀ x : X, ∀ i j, x ∈ (a i).dom → x ∈ (a j).dom →
      Relation.ReflTransGen (fun k l ↦ (nerve a).Adj k l ∧ x ∈ (a k).dom ∧ x ∈ (a l).dom) i j) :
    Matching a := by
  intro i j x hi hj
  have path := paths x i j hi hj
  induction path with
  | refl => rfl
  | tail _ step ih => exact (ih step.2.1).trans (step.1.2.2 x step.2.1 step.2.2)

/-- Connectivity of an open cover can be read from its intersection graph.
This is the part of the nerve principle that needs no higher simplices. -/
theorem connected_intersection_graph {T : Type*} [TopologicalSpace T] (G : SimpleGraph ι)
    (U : ι → Set T) (ho : ∀ i, IsOpen (U i)) (hc : ∀ i, IsConnected (U i))
    (hadj : ∀ i j, G.Adj i j ↔ i ≠ j ∧ (U i ∩ U j).Nonempty) :
    G.Connected ↔ IsConnected (⋃ i, U i) := by
  constructor
  · intro h
    let _ := h.nonempty
    refine IsConnected.iUnion_of_reflTransGen hc fun i j ↦ ?_
    have p := (SimpleGraph.reachable_iff_reflTransGen _ _).mp (h i j)
    exact Relation.ReflTransGen.mono (fun k l e ↦ ((hadj k l).mp e).2) i j p
  · intro h
    obtain ⟨i, _⟩ := Set.nonempty_iUnion.mp h.nonempty
    refine G.connected_iff_exists_forall_reachable.mpr ⟨i, fun j ↦ ?_⟩
    have chain := h.isPreconnected.transGen_of_iUnion ho i j (hc i).nonempty (hc j).nonempty
    have step {k l} (e : (U k ∩ U l).Nonempty) : G.Reachable k l := by
      by_cases he : k = l
      · subst l
        exact .rfl
      · exact ((hadj k l).mpr ⟨he, e⟩).reachable
    induction chain with
    | single e => exact step e
    | tail _ e ih => exact ih.trans (step e)

/-- An atlas really is one connected chart precisely for connected presentations. -/
theorem nerve_connected_iff (A : ChartAtlas P ι) :
    (nerve A.val.pieces).Connected ↔ IsConnected (A.val.cover : Set X) := by
  rw [Atlas.cover, support, Opens.coe_iSup]
  exact connected_intersection_graph _ _ (fun i ↦ (A.val.pieces i).dom.isOpen) A.property
    (fun i j ↦ ⟨fun h ↦ ⟨h.1, h.2.1⟩, fun h ↦ ⟨h.1, h.2, A.val.matching i j⟩⟩)

/-- Before descent, the graph detects connectivity in the space of germs. -/
theorem nerve_connected_lifted [NormedAddCommGroup E] [NormedSpace ℂ E] {Q : Rule Plane E}
    [IsHol Q] (a : ι → Piece Q) (hc : ∀ i, connected Q (a i))
    (hi : ∀ i j, IsPreconnected (↑(a i).dom ∩ ↑(a j).dom : Set ℂ)) :
    (nerve a).Connected ↔ IsConnected (lifted a) := by
  refine connected_intersection_graph _ (fun i ↦ sheet (a i).sec) (fun _ ↦ sheet_open _)
    (fun i ↦ ?_) (fun i j ↦ nerve_iff_sheet a i j (hi i j))
  rw [← range_lift]
  let _ : ConnectedSpace (a i).dom := isConnected_iff_connectedSpace.mp (hc i)
  exact isConnected_range (lift_continuous _)

end PadeTaylor
