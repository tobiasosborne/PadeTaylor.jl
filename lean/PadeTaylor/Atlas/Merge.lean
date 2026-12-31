module

public import PadeTaylor.Atlas.Defect

/-!
# Merge of compatible presentations

`merge` keeps both sets of indices. `merge_assoc`, `merge_comm` and `merge_idem` are equalities
of covers and glued values (`graph_eq_iff`), not of index order or owner identity. Approximate
values agree up to the sum of the two selected profiles.
-/

@[expose] public section

open TopCat TopologicalSpace
noncomputable section

namespace PadeTaylor.Atlas

variable {X : TopCat.{0}} {E : Type} {P : Rule X E} {ι κ ν : Type*}
  (A : Atlas P ι) (B : Atlas P κ) (C : Atlas P ν)

def merge (h : A.Equivalent B) : Atlas P (ι ⊕ κ) where
  pieces := Sum.elim A.pieces B.pieces
  matching := by
    rintro (i | i) (j | j)
    · exact A.matching i j
    · exact (A.equivalent_iff B).mp h i j
    · exact ((A.equivalent_iff B).mp h j i).symm
    · exact B.matching i j

theorem merge_left (h : A.Equivalent B) (ha : A.Equivalent C) (hb : B.Equivalent C) :
    (A.merge B h).Equivalent C := by
  apply (equivalent_iff _ _).mpr
  rintro (i | i) j
  · exact (A.equivalent_iff C).mp ha i j
  · exact (B.equivalent_iff C).mp hb i j

theorem merge_right (h : B.Equivalent C) (ha : A.Equivalent B) (hb : A.Equivalent C) :
    A.Equivalent (B.merge C h) :=
  (merge_left B C A h ha.symm hb.symm).symm

/-- Extensional graph of the partial solution, independent of presentation. -/
def graph : Set (X × E) :=
  {p | ∃ i, ∃ hx : p.1 ∈ (A.pieces i).dom, (A.pieces i).sec.val ⟨p.1, hx⟩ = p.2}

theorem mem_graph {x : X} {v : E} :
    (x, v) ∈ A.graph ↔ ∃ hx : x ∈ A.cover, A.glue.val ⟨x, hx⟩ = v := by
  constructor
  · rintro ⟨i, hi, he⟩
    exact ⟨_, (A.glue_apply i x hi).trans he⟩
  · rintro ⟨hx, he⟩
    obtain ⟨i, hi⟩ := mem_support.mp hx
    exact ⟨i, hi, (A.glue_apply i x hi).symm.trans he⟩

theorem graph_eq_iff : A.graph = B.graph ↔ A.cover = B.cover ∧ A.Equivalent B := by
  constructor
  · intro h
    have move {a : Atlas P ι} {b : Atlas P κ} (e : a.graph = b.graph)
        (x : X) (hx : x ∈ a.cover) :
        ∃ hy : x ∈ b.cover, b.glue.val ⟨x, hy⟩ = a.glue.val ⟨x, hx⟩ :=
      b.mem_graph.mp (e ▸ a.mem_graph.mpr ⟨hx, rfl⟩)
    refine ⟨le_antisymm (fun x hx ↦ (move h x hx).choose) ?_,
      fun x hx _ ↦ (move h x hx).choose_spec.symm⟩
    intro x hx
    have hb := (B.mem_graph (v := B.glue.val ⟨x, hx⟩)).mpr ⟨hx, rfl⟩
    rw [← h] at hb
    exact (A.mem_graph.mp hb).choose
  · rintro ⟨h, e⟩
    ext ⟨x, v⟩
    rw [mem_graph, mem_graph]
    exact ⟨fun ⟨hx, hv⟩ ↦ ⟨h.le hx, (e x hx _).symm.trans hv⟩,
      fun ⟨hx, hv⟩ ↦ ⟨h.ge hx, (e x _ hx).trans hv⟩⟩

theorem graph_merge (h : A.Equivalent B) : (A.merge B h).graph = A.graph ∪ B.graph := by
  ext p
  constructor
  · rintro ⟨i | j, hi, he⟩
    · exact Or.inl ⟨i, hi, he⟩
    · exact Or.inr ⟨j, hi, he⟩
  · rintro (⟨i, hi, he⟩ | ⟨j, hj, he⟩)
    · exact ⟨.inl i, hi, he⟩
    · exact ⟨.inr j, hj, he⟩

theorem merge_assoc (ab : A.Equivalent B) (bc : B.Equivalent C) (ac : A.Equivalent C) :
    ((A.merge B ab).merge C (merge_left A B C ab ac bc)).graph =
      (A.merge (B.merge C bc) (merge_right A B C bc ab ac)).graph := by
  simp only [graph_merge, Set.union_assoc]

theorem merge_comm (h : A.Equivalent B) : (A.merge B h).graph = (B.merge A h.symm).graph := by
  rw [graph_merge, graph_merge, Set.union_comm]

theorem merge_idem : (A.merge A A.equivalent_refl).graph = A.graph := by
  rw [graph_merge, Set.union_self]

end PadeTaylor.Atlas
