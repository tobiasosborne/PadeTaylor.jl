module

public import PadeTaylor.Approximants.MontessusRate
public import Mathlib.Analysis.Polynomial.CauchyBound
public import Mathlib.Data.List.OfFn

/-!
# Continuity of the entire multiset of poles

We match all the roots at once, counting multiplicity. On a bounded set
of root tuples, compactness upgrades the local alternative "close to an
enumeration of the exact roots, or separated at some evaluation point" to
a uniform coefficient threshold. Cauchy's bound keeps the tuples bounded.
-/

@[expose] public section
noncomputable section

open Polynomial Filter Metric
open scoped Topology NNReal

namespace PadeTaylor.Approximants.Pade.Montessus

variable {f g : ℂ → ℂ} {n : ℕ} {D q : ℂ[X]} {ε R : ℝ}

/-- The monic polynomial with precisely the given roots, including repetitions. -/
def polePolynomial (s : Multiset ℂ) : ℂ[X] := (s.map fun a ↦ X - C a).prod

@[simp] theorem roots_polePolynomial (s : Multiset ℂ) : (polePolynomial s).roots = s :=
  roots_multiset_prod_X_sub_C s

@[simp] theorem degree_polePolynomial (s : Multiset ℂ) : (polePolynomial s).natDegree = s.card :=
  natDegree_multiset_prod_X_sub_C_eq_card s

theorem monic_polePolynomial (s : Multiset ℂ) : (polePolynomial s).Monic :=
  monic_multisetProd_X_sub_C s

theorem polePolynomial_roots (hq : q.Monic) : polePolynomial q.roots = q :=
  ((IsAlgClosed.splits q).eq_prod_roots_of_monic hq).symm

/-- Forget the ordering of a tuple, retaining all repeated entries. -/
def listing (x : Fin n → ℂ) : Multiset ℂ := Finset.univ.val.map x

@[simp] theorem card_listing (x : Fin n → ℂ) : (listing x).card = n := by
  rw [listing, Multiset.card_map, ← Finset.card_def, Finset.card_univ, Fintype.card_fin]

@[simp] theorem mem_listing {x : Fin n → ℂ} {a : ℂ} : a ∈ listing x ↔ ∃ i, x i = a := by
  rw [listing, Multiset.mem_map]
  simp

theorem exists_listing {s : Multiset ℂ} (hs : s.card = n) :
    ∃ x : Fin n → ℂ, listing x = s := by
  rw [← hs, ← Multiset.length_toList]
  exact ⟨s.toList.get, by rw [listing, Fin.univ_val_map, List.ofFn_get, Multiset.coe_toList]⟩

theorem eval_polePolynomial_listing (x : Fin n → ℂ) (z : ℂ) :
    (polePolynomial (listing x)).eval z = ∏ i, (z - x i) := by
  rw [polePolynomial, eval_multiset_prod, listing, Multiset.map_map, Multiset.map_map]
  simp only [Function.comp_def, eval_sub, eval_X, eval_C]
  rfl

/-- A matching of multisets of cardinality `n` with every displacement less
than `ε`. Repeated poles must have just as many approximating roots. -/
def MatchRoots (n : ℕ) (ε : ℝ) (s t : Multiset ℂ) : Prop :=
  ∃ x y : Fin n → ℂ, listing x = s ∧ listing y = t ∧ ∀ i, ‖x i - y i‖ < ε

private theorem matching_on_compact (hd : D.natDegree = n) (hε : 0 < ε)
    {K : Set (Fin n → ℂ)} (hK : IsCompact K) :
    ∃ δ : ℝ, 0 < δ ∧ ∀ v ∈ K, ‖coeffs n (polePolynomial (listing v) - D)‖ < δ →
      MatchRoots n ε (listing v) D.roots := by
  apply hK.induction_on (p := fun S ↦
    ∃ δ : ℝ, 0 < δ ∧ ∀ v ∈ S, ‖coeffs n (polePolynomial (listing v) - D)‖ < δ →
      MatchRoots n ε (listing v) D.roots)
  · exact ⟨1, one_pos, by simp⟩
  · rintro _ _ hs ⟨δ, hδ, he⟩
    exact ⟨δ, hδ, fun v hv ↦ he v (hs hv)⟩
  · rintro _ _ ⟨δ, hδ, he⟩ ⟨τ, hτ, ht⟩
    refine ⟨min δ τ, lt_min hδ hτ, fun v hv hv' ↦ ?_⟩
    rcases hv with hv | hv
    · exact he v hv (lt_min_iff.mp hv').1
    · exact ht v hv (lt_min_iff.mp hv').2
  intro x _
  by_cases hx : polePolynomial (listing x) = D
  · have hx' : listing x = D.roots := by rw [← hx, roots_polePolynomial]
    refine ⟨ball x ε, mem_nhdsWithin_of_mem_nhds (ball_mem_nhds x hε), 1, one_pos,
      fun v hv _ ↦ ⟨v, x, rfl, hx', fun i ↦ ?_⟩⟩
    exact (norm_le_pi_norm (v - x) i).trans_lt (mem_ball_iff_norm.mp hv)
  obtain ⟨z, hz⟩ := not_forall.mp (mt Polynomial.funext hx)
  let H := fun v : Fin n → ℂ ↦ ‖(polePolynomial (listing v)).eval z - D.eval z‖
  have hc : Continuous H := by
    unfold H
    simp only [eval_polePolynomial_listing]
    fun_prop
  have hp : 0 < H x := norm_pos_iff.mpr (sub_ne_zero.mpr hz)
  let L := ∑ i ∈ Finset.range (n + 1), ‖z‖ ^ i
  have hL : 0 ≤ L := Finset.sum_nonneg fun _ _ ↦ by positivity
  refine ⟨{v | H x / 2 < H v}, mem_nhdsWithin_of_mem_nhds
    (hc.continuousAt.eventually (lt_mem_nhds (half_lt_self hp))), H x / 2 / (L + 1),
    by positivity, fun v hv hδ ↦ ?_⟩
  have hdeg : (polePolynomial (listing v) - D).natDegree ≤ n :=
    (natDegree_sub_le _ _).trans (max_le (by simp) hd.le)
  have he : H v ≤ H x / 2 := by
    unfold H
    rw [← eval_sub]
    calc
      _ ≤ ‖coeffs n (polePolynomial (listing v) - D)‖ * L := eval_le hdeg le_rfl
      _ ≤ H x / 2 / (L + 1) * (L + 1) :=
        mul_le_mul hδ.le (by linarith) hL (by positivity)
      _ = _ := div_mul_cancel₀ _ (by positivity)
  exact (not_lt.mpr he hv).elim
