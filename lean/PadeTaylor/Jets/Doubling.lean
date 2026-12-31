module

public import PadeTaylor.Series.Recurrences

/-!
# The doubling iteration for opaque right-hand sides

For a right-hand side that cannot be traced, `jet!` runs Newton's method on
whole series. The right-hand side is evaluated on dual numbers over truncated
series, which gives `F(y)` and its Jacobian `J` along `y`. One step solves the
linear equation `δ' = J δ + (F(y) - y')` by its own coefficient recurrence and
replaces `y` by `y + δ`. If `y` has `m` correct coefficients, `y + δ` has
`2m + 1`.

The step only uses that `F` has a second-order Taylor expansion along `y`
(`SecondOrder`), which is what "analytic" gives and what dual numbers rely on.
The closure lemmas at the end show that the property is inherited by the
operations a right-hand side is made of.
-/

@[expose] public section

open Finset PowerSeries

namespace PadeTaylor.Jets

variable {K : Type*} [Field K] {N : ℕ}

/-- `F(y + e) = F(y) + J e` up to twice the order of `e`, for every `e` that
vanishes to order `m`. -/
def SecondOrder (F : (Fin N → K⟦X⟧) → K⟦X⟧) (y : Fin N → K⟦X⟧) (J : Fin N → K⟦X⟧) (m : ℕ) :
    Prop :=
  ∀ e : Fin N → K⟦X⟧, (∀ i, X ^ m ∣ e i) →
    X ^ (2 * m) ∣ F (y + e) - F y - ∑ j, J j * e j

section Step
variable [CharZero K]

/-- A series whose derivative vanishes to order `n` and whose constant term is
zero vanishes to order `n + 1`. -/
theorem X_pow_succ_dvd {f : K⟦X⟧} {n : ℕ} (h : X ^ n ∣ d⁄dX f) (h0 : coeff 0 f = 0) :
    X ^ (n + 1) ∣ f := by
  rw [X_pow_dvd_iff] at h ⊢
  intro k hk
  cases k with
  | zero => exact h0
  | succ k =>
    have h1 := h k (by omega)
    rw [coeff_derivative] at h1
    exact (mul_eq_zero.1 h1).resolve_right (by exact_mod_cast Nat.succ_ne_zero k)

/-- A linear system with a right-hand side that vanishes to order `n` and zero
initial value has a solution that vanishes to order `n + 1`. -/
theorem linear_order {J : Fin N → Fin N → K⟦X⟧} {w r : Fin N → K⟦X⟧} {n : ℕ}
    (hw : ∀ i, d⁄dX (w i) = ∑ j, J i j * w j + r i) (hr : ∀ i, X ^ n ∣ r i)
    (h0 : ∀ i, coeff 0 (w i) = 0) : ∀ i, X ^ (n + 1) ∣ w i := by
  have : ∀ k, k ≤ n + 1 → ∀ i, X ^ k ∣ w i := by
    intro k
    induction k with
    | zero => intro _ i; simp
    | succ k ih =>
      intro hk i
      refine X_pow_succ_dvd ?_ (h0 i)
      rw [hw i]
      exact dvd_add (dvd_sum fun j _ => Dvd.dvd.mul_left (ih (by omega) j) _)
        ((pow_dvd_pow X (by omega)).trans (hr i))
  exact this (n + 1) le_rfl

/-- The coefficient recurrence of the truncated solve. If
`(k+1) δ_{k+1} = ∑_j ∑_{l ≤ k} J_{j,l} δ_{j,k-l} + r_k` for `k < n`, then `δ` solves
`δ' = J δ + r` up to order `n`. -/
theorem linear_recurrence {J δ : Fin N → K⟦X⟧} {f r : K⟦X⟧} {n : ℕ}
    (h : ∀ k < n, coeff (k + 1) f
      = (∑ j, ∑ l ∈ range (k + 1), coeff l (J j) * coeff (k - l) (δ j) + coeff k r) / (k + 1)) :
    X ^ n ∣ d⁄dX f - (∑ j, J j * δ j + r) := by
  rw [X_pow_dvd_iff]
  intro k hk
  have hk' : (k : K) + 1 ≠ 0 := by exact_mod_cast Nat.succ_ne_zero k
  rw [map_sub, coeff_derivative, h k hk, div_mul_cancel₀ _ hk', map_add, map_sum, sub_eq_zero]
  congr 1
  exact sum_congr rfl fun j _ => (Series.coeff_mul_range _ _ _).symm

/-- **One step of `newton_step`**, solved to `n ≤ 2m` orders. `u` solves
`u' = F(u)`. The iterate `y` agrees with `u` in its first `m` coefficients
(`m ≥ 1`), and `δ` solves the linearised equation in its first `n` orders (which
is all the truncated solve provides). Then `y + δ` agrees with `u` in its first
`n + 1` coefficients. The last step of the iteration has `n < 2m`. -/
theorem newton_partial {F : Fin N → (Fin N → K⟦X⟧) → K⟦X⟧} {u y δ : Fin N → K⟦X⟧}
    {J : Fin N → Fin N → K⟦X⟧} {m n : ℕ} (hm : 1 ≤ m) (hn : n ≤ 2 * m)
    (hu : ∀ i, d⁄dX (u i) = F i u) (hJ : ∀ i, SecondOrder (F i) y (J i) m)
    (hy : ∀ i, X ^ m ∣ u i - y i)
    (hδ : ∀ i, X ^ n ∣ d⁄dX (δ i) - (∑ j, J i j * δ j + (F i y - d⁄dX (y i))))
    (hδ0 : ∀ i, coeff 0 (δ i) = 0) :
    ∀ i, X ^ (n + 1) ∣ u i - (y i + δ i) := by
  have huy : u = y + (u - y) := by ext1 i; simp
  refine linear_order (w := fun i => u i - (y i + δ i)) (J := J)
    (r := fun i => (F i u - F i y - ∑ j, J i j * (u j - y j))
      - (d⁄dX (δ i) - (∑ j, J i j * δ j + (F i y - d⁄dX (y i))))) (fun i => ?_) (fun i => ?_)
    (fun i => ?_)
  · have h1 : ∑ j, J i j * (u j - (y j + δ j))
        = ∑ j, J i j * (u j - y j) - ∑ j, J i j * δ j := by
      rw [← sum_sub_distrib]; exact sum_congr rfl fun j _ => by ring
    simp only [map_sub, map_add]
    rw [h1, hu i]; ring
  · refine dvd_sub ((pow_dvd_pow X hn).trans ?_) (hδ i)
    have := hJ i (u - y) (by simpa using hy)
    rwa [← huy] at this
  · have h1 := (X_pow_dvd_iff.1 (hy i)) 0 hm
    rw [map_sub] at h1
    rw [map_sub, map_add, hδ0 i, add_zero, h1]

/-- **Doubling.** A step solved to all `2m` orders gives `2m + 1` coefficients. -/
theorem newton_doubling {F : Fin N → (Fin N → K⟦X⟧) → K⟦X⟧} {u y δ : Fin N → K⟦X⟧}
    {J : Fin N → Fin N → K⟦X⟧} {m : ℕ} (hm : 1 ≤ m)
    (hu : ∀ i, d⁄dX (u i) = F i u) (hJ : ∀ i, SecondOrder (F i) y (J i) m)
    (hy : ∀ i, X ^ m ∣ u i - y i)
    (hδ : ∀ i, X ^ (2 * m) ∣ d⁄dX (δ i) - (∑ j, J i j * δ j + (F i y - d⁄dX (y i))))
    (hδ0 : ∀ i, coeff 0 (δ i) = 0) :
    ∀ i, X ^ (2 * m + 1) ∣ u i - (y i + δ i) :=
  newton_partial hm le_rfl hu hJ hy hδ hδ0

/-- The number of correct coefficients after `s` steps from the initial value. -/
theorem doubling_count (s : ℕ) : (fun m => 2 * m + 1)^[s] 1 = 2 ^ (s + 1) - 1 := by
  induction s with
  | zero => rfl
  | succ s ih =>
    rw [Function.iterate_succ_apply', ih]
    have : 1 ≤ 2 ^ (s + 1) := Nat.one_le_two_pow
    rw [pow_succ 2 (s + 1)]; omega

end Step

section Closure
variable {F G : (Fin N → K⟦X⟧) → K⟦X⟧} {y J L : Fin N → K⟦X⟧} {m : ℕ}

theorem SecondOrder.const (c : K⟦X⟧) : SecondOrder (fun _ => c) y 0 m := by
  intro e _; simp

theorem SecondOrder.proj (i : Fin N) : SecondOrder (fun u => u i) y (Pi.single i 1) m := by
  intro e _
  simp [Pi.single_apply]

theorem SecondOrder.add (hF : SecondOrder F y J m) (hG : SecondOrder G y L m) :
    SecondOrder (fun u => F u + G u) y (J + L) m := by
  intro e he
  have := dvd_add (hF e he) (hG e he)
  convert this using 1
  simp only [Pi.add_apply, add_mul, sum_add_distrib]; ring

/-- First-order smallness, the consequence used in the product rule. -/
theorem SecondOrder.first (hF : SecondOrder F y J m) {e : Fin N → K⟦X⟧}
    (he : ∀ i, X ^ m ∣ e i) : X ^ m ∣ F (y + e) - F y := by
  have h1 := (pow_dvd_pow (X : K⟦X⟧) (show m ≤ 2 * m by omega)).trans (hF e he)
  have h2 : X ^ m ∣ ∑ j, J j * e j := dvd_sum fun j _ => Dvd.dvd.mul_left (he j) _
  have := dvd_add h1 h2
  convert this using 1; ring

/-- The dual-number product rule. -/
theorem SecondOrder.mul (hF : SecondOrder F y J m) (hG : SecondOrder G y L m) :
    SecondOrder (fun u => F u * G u) y (fun j => F y * L j + J j * G y) m := by
  intro e he
  have h1 : X ^ (2 * m) ∣ (F (y + e) - F y) * (G (y + e) - G y) := by
    rw [two_mul, pow_add]; exact mul_dvd_mul (hF.first he) (hG.first he)
  have h2 := dvd_add (dvd_add h1 (Dvd.dvd.mul_left (hG e he) (F y)))
    (Dvd.dvd.mul_left (hF e he) (G y))
  convert h2 using 1
  have : ∑ j, (F y * L j + J j * G y) * e j
      = F y * ∑ j, L j * e j + G y * ∑ j, J j * e j := by
    rw [mul_sum, mul_sum, ← sum_add_distrib]; exact sum_congr rfl fun j _ => by ring
  rw [this]; ring

/-- The dual-number quotient rule, for a reciprocal. -/
theorem SecondOrder.inv (hF : SecondOrder F y J m) (hm : 1 ≤ m)
    (h0 : constantCoeff (F y) ≠ 0) :
    SecondOrder (fun u => (F u)⁻¹) y (fun j => -((F y)⁻¹ ^ 2 * J j)) m := by
  intro e he
  have hd := hF.first he
  have h0' : constantCoeff (F (y + e)) ≠ 0 := by
    have := (X_pow_dvd_iff.1 hd) 0 hm
    rw [map_sub, sub_eq_zero] at this
    simpa using (by simpa using this : constantCoeff (F (y + e)) = constantCoeff (F y)) ▸ h0
  have e1 : F y * (F y)⁻¹ = 1 := PowerSeries.mul_inv_cancel _ h0
  have e2 : F (y + e) * (F (y + e))⁻¹ = 1 := PowerSeries.mul_inv_cancel _ h0'
  set a := F y
  set b := F (y + e)
  have hs : ∑ j, -(a⁻¹ ^ 2 * J j) * e j = -(a⁻¹ ^ 2) * ∑ j, J j * e j := by
    rw [mul_sum]; exact sum_congr rfl fun j _ => by ring
  have h1 : X ^ (2 * m) ∣ (b - a) * (b - a) := by
    rw [two_mul, pow_add]; exact mul_dvd_mul hd hd
  have h2 := dvd_add (Dvd.dvd.mul_left h1 (a⁻¹ ^ 2 * b⁻¹)) (Dvd.dvd.mul_left (hF e he) (-(a⁻¹ ^ 2)))
  convert h2 using 1
  rw [hs]
  linear_combination (2 * a * a⁻¹ ^ 2 - a⁻¹ ^ 2 * b) * e2 + (a⁻¹ - b⁻¹ * (a * a⁻¹ + 1)) * e1

end Closure

end PadeTaylor.Jets
