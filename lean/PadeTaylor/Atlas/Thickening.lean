module

public import PadeTaylor.Atlas.Ownership
public import Mathlib.Tactic.FinCases
public import PadeTaylor.Charts.Thickening

/-!
# Numerical reading and lineage

`read_bound` bounds a numerical read against the exact glue by the selected profile.
`lineage_bound` bounds the error along a lineage, when the local residuals include rounding.
For least inherited error, `optimal_of_relaxed` certifies final labels for isotone costs.
`dijkstra_settle` certifies a greedy extract-min only under the extra nondecrease hypothesis.
-/

@[expose] public section

open TopCat TopologicalSpace Relation
open scoped NNReal
noncomputable section

namespace PadeTaylor

theorem read_bound {X : TopCat.{0}} {E : Type} [NormedAddCommGroup E] {P : Rule X E}
    {ι : Type*} (A : Atlas P ι) (a : ∀ i, Numerical E (A.pieces i).dom)
    (h : ∀ i, Thickens (a i) (A.pieces i).sec) (o : Owner A.pieces) (x : A.cover) :
    ‖(a (o x).val).approx ⟨x, (o x).property⟩ - A.glue.val x‖ ≤
      (a (o x).val).err ⟨x, (o x).property⟩ := by
  rw [← A.read_glue o x]
  exact h _ _

/-- The state error after any number of steps. The local term includes evaluation error. -/
theorem lineage_bound {actual budget : ℕ → ℝ} (L e : ℕ → ℝ≥0) (h₀ : actual 0 ≤ budget 0)
    (step : ∀ n, actual (n + 1) ≤ L n * actual n + e n)
    (update : ∀ n, budget (n + 1) = L n * budget n + e n) (n : ℕ) :
    actual n ≤ budget n := by
  induction n with
  | zero => exact h₀
  | succ n ih =>
    rw [update]
    exact (step n).trans (add_le_add_left (mul_le_mul_of_nonneg_left ih (L n).coe_nonneg) _)

/-- The same bound for the germs of a lineage. The exact states follow the flow, and each
computed germ is within `e n` of the flow of its computed parent. The Lipschitz bound must hold
on a set containing both states, not only at the computed one. -/
theorem lineage_error {E : Type} [NormedAddCommGroup E] {flow : ℕ → E → E} {T : ℕ → Set E}
    {L e : ℕ → ℝ≥0} {budget : ℕ → ℝ} {computed exact : ℕ → E}
    (lip : ∀ n, LipschitzOnWith (L n) (flow n) (T n))
    (hc : ∀ n, computed n ∈ T n) (he : ∀ n, exact n ∈ T n)
    (h₀ : ‖computed 0 - exact 0‖ ≤ budget 0) (follows : ∀ n, exact (n + 1) = flow n (exact n))
    (step : ∀ n, ‖computed (n + 1) - flow n (computed n)‖ ≤ e n)
    (update : ∀ n, budget (n + 1) = L n * budget n + e n) (n : ℕ) :
    ‖computed n - exact n‖ ≤ budget n :=
  lineage_bound (actual := fun n ↦ ‖computed n - exact n‖) L e h₀
    (fun n ↦ by rw [follows]; exact child_error (lip n) (hc n) (he n) le_rfl (step n)) update n

section Paths

variable {V R : Type*} [LinearOrder R] {edge : V → V → Prop} {cost : V → V → R → R}
  {root : V} {seed : R} {label : V → R}

/-- A directed lineage in the graph with the accumulated cost recorded at each vertex. -/
def Step (edge : V → V → Prop) (cost : V → V → R → R) (p q : V × R) : Prop :=
  edge p.1 q.1 ∧ q.2 = cost p.1 q.1 p.2

def costs (edge : V → V → Prop) (cost : V → V → R → R) (root : V) (seed : R)
    (v : V) : Set R := {r | ReflTransGen (Step edge cost) (root, seed) (v, r)}

/-- A feasible tree with no improving edge has globally optimal inherited errors.
This applies to contracting affine updates too. -/
theorem optimal_of_relaxed (iso : ∀ u v, edge u v → Monotone (cost u v))
    (start : label root ≤ seed)
    (relaxed : ∀ u v, edge u v → label v ≤ cost u v (label u))
    (feasible : ∀ v, label v ∈ costs edge cost root seed v) (v : V) :
    IsLeast (costs edge cost root seed v) (label v) := by
  refine ⟨feasible v, ?_⟩
  have lower {p : V × R} (h : ReflTransGen (Step edge cost) (root, seed) p) :
      label p.1 ≤ p.2 := by
    induction h with
    | refl => exact start
    | @tail a b _ step ih =>
      rw [step.2]
      exact (relaxed _ _ step.1).trans (iso _ _ step.1 ih)
  exact fun _ hp ↦ lower hp

/-- A Dijkstra extraction. `next` is a feasible relaxed candidate with least tentative
cost outside the settled region. The proof follows an arbitrary rival path across the cut. -/
theorem dijkstra_settle (iso : ∀ u v, edge u v → Monotone (cost u v))
    (grows : ∀ u v, edge u v → ∀ r, r ≤ cost u v r) (S : Set V) (start : root ∈ S)
    (settled : ∀ v ∈ S, IsLeast (costs edge cost root seed v) (label v))
    (relaxed : ∀ u ∈ S, ∀ v ∉ S, edge u v → label v ≤ cost u v (label u))
    (next : V) (fresh : next ∉ S) (least : ∀ v ∉ S, label next ≤ label v)
    (feasible : label next ∈ costs edge cost root seed next) :
    IsLeast (costs edge cost root seed next) (label next) := by
  refine ⟨feasible, ?_⟩
  have cut {p : V × R} (h : ReflTransGen (Step edge cost) (root, seed) p)
      (hp : p.1 ∉ S) : label next ≤ p.2 := by
    induction h with
    | refl => exact (hp start).elim
    | @tail a b path step ih =>
      rw [step.2]
      by_cases ha : a.1 ∈ S
      · exact (least b.1 hp).trans ((relaxed a.1 ha b.1 hp step.1).trans
          (iso _ _ step.1 ((settled a.1 ha).2 path)))
      · exact (ih ha).trans (grows _ _ step.1 _)
  exact fun _ hp ↦ cut hp fresh

end Paths
namespace Contracting

/-- Tentative costs from 0 are 2 at vertex 1 and 3 at vertex 2. Passing through
vertex 2 instead costs 1 at vertex 1. Every edge cost is monotone. -/
def edge (u v : Fin 3) : Prop := (u = 0 ∧ v ≠ 0) ∨ (u = 2 ∧ v = 1)

def price (u v : Fin 3) (_ : ℕ) : ℕ := if u = 2 then 1 else if v = 1 then 2 else 3

def tentative (v : Fin 3) : ℕ := if v = 0 then 0 else price 0 v 0

theorem isotone_insufficient :
    (∀ u v, edge u v → Monotone (price u v)) ∧
    (∀ v, edge 0 v → tentative v = price 0 v 0) ∧
    (∀ v ≠ 0, tentative 1 ≤ tentative v) ∧
    tentative 1 ∈ costs edge price 0 0 1 ∧
    ¬ IsLeast (costs edge price 0 0 1) (tentative 1) := by
  refine ⟨fun _ _ _ _ _ _ ↦ le_rfl, ?_, ?_, ?_, ?_⟩
  · intro v
    fin_cases v <;> simp [tentative, edge]
  · intro v
    fin_cases v <;> simp [tentative, price]
  · exact ReflTransGen.single ⟨Or.inl ⟨rfl, by decide⟩, rfl⟩
  · have path : ReflTransGen (Step edge price) (0, 0) (2, 3) :=
      ReflTransGen.single ⟨Or.inl ⟨rfl, by decide⟩, rfl⟩
    have cheap : 1 ∈ costs edge price 0 0 1 :=
      path.tail ⟨Or.inr ⟨rfl, rfl⟩, rfl⟩
    exact fun h ↦ (show ¬ tentative 1 ≤ 1 by decide) (h.2 cheap)

end Contracting
end PadeTaylor
