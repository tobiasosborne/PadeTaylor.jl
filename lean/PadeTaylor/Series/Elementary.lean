module

public import Mathlib.Algebra.Algebra.Rat
public import PadeTaylor.Series.Recurrences
public import Mathlib.RingTheory.PowerSeries.Exp
public import Mathlib.RingTheory.PowerSeries.Log
public import Mathlib.RingTheory.PowerSeries.WellKnown

/-!
# The recurrences compute the elementary functions

`Recurrences.lean` turns each recurrence into a differential or algebraic
equation. Here the solutions of those equations are identified with Mathlib's
power series `exp`, `sin`, `cos` and `log`. The leading coefficient is whatever
the caller supplies (`e₀ = exp a₀` in floating point, `1` in exact arithmetic),
so every statement is about `a - a₀` and carries the leading value as a factor.
-/

@[expose] public section

open Finset PowerSeries

namespace PadeTaylor.Series

variable {K : Type*} [Field K] [CharZero K]

/-- `a` without its constant term: what may be substituted into a series. -/
noncomputable def tail (a : K⟦X⟧) : K⟦X⟧ := a - C (coeff 0 a)

omit [CharZero K] in
theorem hasSubst_tail (a : K⟦X⟧) : HasSubst (tail a) :=
  HasSubst.of_constantCoeff_zero' (by simp [tail])

omit [CharZero K] in
theorem derivative_tail (a : K⟦X⟧) : d⁄dX (tail a) = d⁄dX a := by simp [tail]

omit [CharZero K] in
/-- Substituting a series without constant term keeps the constant term. -/
theorem constantCoeff_subst_tail (f a : K⟦X⟧) :
    constantCoeff (f.subst (tail a) : K⟦X⟧) = constantCoeff f := by
  have h0 : MvPowerSeries.constantCoeff (tail a : K⟦X⟧) = 0 := by
    rw [← constantCoeff_eq]; simp [tail]
  rw [constantCoeff_eq, constantCoeff_subst_of_constantCoeff_zero h0]; rfl

/-- A power series with derivative zero is its constant term. -/
theorem eq_C_of_derivative_eq_zero {f : K⟦X⟧} (h : d⁄dX f = 0) : f = C (coeff 0 f) :=
  derivative.ext (by simp [h]) (by simp)

section Exp

/-- `exp (a - a₀)`. -/
noncomputable def expTail (a : K⟦X⟧) : K⟦X⟧ := (exp K).subst (tail a)

theorem derivative_expTail (a : K⟦X⟧) : d⁄dX (expTail a) = expTail a * d⁄dX a := by
  rw [expTail, derivative_subst (hasSubst_tail a), derivative_exp, derivative_tail]

theorem coeff_zero_expTail (a : K⟦X⟧) : coeff 0 (expTail a) = 1 := by
  rw [expTail, coeff_zero_eq_constantCoeff_apply, constantCoeff_subst_tail, constantCoeff_exp]

theorem expTail_ne_zero (a : K⟦X⟧) : expTail a ≠ 0 := fun h => by
  have := coeff_zero_expTail a; simp [h] at this

/-- The equation `x' = x a'` has exactly one solution for each leading value. -/
theorem exp_unique {x a : K⟦X⟧} (h : d⁄dX x = x * d⁄dX a) :
    x = C (coeff 0 x) * expTail a := by
  have h0 : constantCoeff (expTail a) ≠ 0 := by
    have := coeff_zero_expTail a; simp at this; simp [this]
  have hE : expTail a * (expTail a)⁻¹ = 1 := PowerSeries.mul_inv_cancel _ h0
  have hd : d⁄dX (x * (expTail a)⁻¹) = 0 := by
    rw [Derivation.leibniz, derivative_inv', derivative_expTail, h]
    simp only [smul_eq_mul]
    linear_combination (-(x * d⁄dX a * (expTail a)⁻¹)) * hE
  have h1 := eq_C_of_derivative_eq_zero hd
  have h2 : coeff 0 (x * (expTail a)⁻¹) = coeff 0 x := by
    have := coeff_zero_expTail a; simp at this; simp [this]
  rw [h2] at h1
  rw [← h1]; linear_combination (-x) * hE

/-- A homogeneous linear equation with leading value zero has only the zero solution. -/
theorem eq_zero_of_linear {D g : K⟦X⟧} (h : d⁄dX D = D * g) (h0 : coeff 0 D = 0) : D = 0 := by
  let G : K⟦X⟧ := mk fun k => if k = 0 then 0 else coeff (k - 1) g / k
  have hG : d⁄dX G = g := by
    ext k
    have hk : ((k : K) + 1) ≠ 0 := by exact_mod_cast Nat.succ_ne_zero k
    rw [coeff_derivative, coeff_mk]; simp; field_simp
  rw [← hG] at h
  rw [exp_unique h, h0, map_zero, zero_mul]

/-- `expcoeff`: the chain recurrence with `y = x` is `e₀ · exp (a - a₀)`. -/
theorem exp_recurrence {x a θ : K⟦X⟧} {e₀ : K} (hθ : θ = X * d⁄dX a)
    (h : ∀ k, coeff k x = if k = 0 then e₀
      else 1 * (∑ j ∈ range k, coeff (j + 1) θ * coeff (k - 1 - j) x) / k) :
    x = C e₀ * expTail a := by
  obtain ⟨h1, h2⟩ := (chain_iff hθ).2 h
  have := exp_unique (x := x) (a := a) (by simpa using h1)
  rwa [h2] at this

end Exp

section Trig

theorem derivative_sin : d⁄dX (sin K) = cos K := by
  ext n
  rw [coeff_derivative, sin, cos, coeff_mk, coeff_mk]
  have hn : ((n : K) + 1) ≠ 0 := by exact_mod_cast Nat.succ_ne_zero n
  rcases Nat.even_or_odd n with h | h
  · rw [ite_eq_right (by simpa [Nat.even_add_one] using h), ite_eq_left h, Nat.factorial_succ,
      show (n + 1) / 2 = n / 2 by obtain ⟨m, rfl⟩ := h; omega]
    have : ((n.factorial : ℕ) : K) ≠ 0 := by exact_mod_cast n.factorial_ne_zero
    simp; field_simp
  · rw [ite_eq_left (by simpa [Nat.even_add_one] using h), ite_eq_right (by simpa using h)]; simp

theorem derivative_cos : d⁄dX (cos K) = -sin K := by
  ext n
  rw [coeff_derivative, map_neg, sin, cos, coeff_mk, coeff_mk]
  have hn : ((n : K) + 1) ≠ 0 := by exact_mod_cast Nat.succ_ne_zero n
  rcases Nat.even_or_odd n with h | h
  · rw [ite_eq_right (by simpa [Nat.even_add_one] using h), ite_eq_left h]; simp
  · rw [ite_eq_left (by simpa [Nat.even_add_one] using h), ite_eq_right (by simpa using h),
      Nat.factorial_succ, show (n + 1) / 2 = n / 2 + 1 by obtain ⟨m, rfl⟩ := h; omega]
    have : ((n.factorial : ℕ) : K) ≠ 0 := by exact_mod_cast n.factorial_ne_zero
    simp [pow_succ]; field_simp

/-- `sin (a - a₀)` and `cos (a - a₀)`. -/
noncomputable def sinTail (a : K⟦X⟧) : K⟦X⟧ := (sin K).subst (tail a)
/-- See `sinTail`. -/
noncomputable def cosTail (a : K⟦X⟧) : K⟦X⟧ := (cos K).subst (tail a)

theorem derivative_sinTail (a : K⟦X⟧) : d⁄dX (sinTail a) = cosTail a * d⁄dX a := by
  rw [sinTail, derivative_subst (hasSubst_tail a), derivative_sin, derivative_tail, cosTail]

theorem derivative_cosTail (a : K⟦X⟧) : d⁄dX (cosTail a) = -(sinTail a * d⁄dX a) := by
  rw [cosTail, derivative_subst (hasSubst_tail a), derivative_cos, derivative_tail, sinTail,
    ← coe_substAlgHom (hasSubst_tail a), map_neg, neg_mul]

theorem coeff_zero_sinTail (a : K⟦X⟧) : coeff 0 (sinTail a) = 0 := by
  rw [sinTail, coeff_zero_eq_constantCoeff_apply, constantCoeff_subst_tail]
  simp [sin, ← coeff_zero_eq_constantCoeff_apply]

theorem coeff_zero_cosTail (a : K⟦X⟧) : coeff 0 (cosTail a) = 1 := by
  rw [cosTail, coeff_zero_eq_constantCoeff_apply, constantCoeff_subst_tail]
  simp [cos, ← coeff_zero_eq_constantCoeff_apply]

/-- The coupled system `s' = c a'`, `c' = -s a'` is the rotation of its leading
values by `a - a₀`: the addition theorem, read as a uniqueness statement. -/
theorem sincos_unique {s c a : K⟦X⟧} (hs : d⁄dX s = c * d⁄dX a) (hc : d⁄dX c = -(s * d⁄dX a)) :
    s = C (coeff 0 s) * cosTail a + C (coeff 0 c) * sinTail a ∧
    c = C (coeff 0 c) * cosTail a - C (coeff 0 s) * sinTail a := by
  have hS := derivative_sinTail a
  have hC := derivative_cosTail a
  have e1 := eq_C_of_derivative_eq_zero
    (f := sinTail a * sinTail a + cosTail a * cosTail a) (by
      simp only [map_add, Derivation.leibniz, smul_eq_mul, hS, hC]; ring)
  have e2 := eq_C_of_derivative_eq_zero (f := s * cosTail a - c * sinTail a) (by
      simp only [map_sub, Derivation.leibniz, smul_eq_mul, hS, hC, hs, hc]; ring)
  have e3 := eq_C_of_derivative_eq_zero (f := s * sinTail a + c * cosTail a) (by
      simp only [map_add, Derivation.leibniz, smul_eq_mul, hS, hC, hs, hc]; ring)
  have z1 := coeff_zero_sinTail a
  have z2 := coeff_zero_cosTail a
  simp only [coeff_zero_eq_constantCoeff_apply, map_add, map_sub, map_mul] at *
  rw [z1, z2] at e1 e2 e3
  simp only [mul_zero, mul_one, zero_add, sub_zero, map_one, map_zero] at e1 e2 e3
  constructor
  · rw [← e2, ← e3]; linear_combination (-s) * e1
  · rw [← e2, ← e3]; linear_combination (-c) * e1

/-- `sincoscoeffs`: the coupled recurrence, with the leading values supplied. -/
theorem sincos_recurrence {s c a θ : K⟦X⟧} {s₀ c₀ : K} (hθ : θ = X * d⁄dX a)
    (hs : ∀ k, coeff k s = if k = 0 then s₀
      else 1 * (∑ j ∈ range k, coeff (j + 1) θ * coeff (k - 1 - j) c) / k)
    (hc : ∀ k, coeff k c = if k = 0 then c₀
      else -1 * (∑ j ∈ range k, coeff (j + 1) θ * coeff (k - 1 - j) s) / k) :
    s = C s₀ * cosTail a + C c₀ * sinTail a ∧ c = C c₀ * cosTail a - C s₀ * sinTail a := by
  obtain ⟨h1, h2⟩ := (chain_iff hθ).2 hs
  obtain ⟨h3, h4⟩ := (chain_iff hθ).2 hc
  have := sincos_unique (s := s) (c := c) (a := a) (by simpa using h1) (by simpa using h3)
  rwa [h2, h4] at this

/-- `sinhcoshcoeffs`: the same kernel with both signs positive, in terms of `exp (±(a - a₀))`. -/
theorem sinhcosh_unique {s c a : K⟦X⟧} (hs : d⁄dX s = c * d⁄dX a) (hc : d⁄dX c = s * d⁄dX a) :
    c + s = C (coeff 0 c + coeff 0 s) * expTail a ∧
    c - s = C (coeff 0 c - coeff 0 s) * expTail (-a) := by
  constructor
  · have := exp_unique (x := c + s) (a := a) (by rw [map_add, hs, hc]; ring)
    rwa [map_add (coeff 0)] at this
  · have := exp_unique (x := c - s) (a := -a) (by rw [map_sub, map_neg, hs, hc]; ring)
    rwa [map_sub (coeff 0)] at this

/-- `tan` (chain kernel with `y = 1 + t²`): `t · cos = sin`. -/
theorem tan_unique {t s c a : K⟦X⟧} (ht : d⁄dX t = (1 + t * t) * d⁄dX a)
    (hs : d⁄dX s = c * d⁄dX a) (hc : d⁄dX c = -(s * d⁄dX a))
    (h0 : coeff 0 t * coeff 0 c = coeff 0 s) : t * c = s := by
  have : t * c - s = 0 := by
    refine eq_zero_of_linear (g := t * d⁄dX a) ?_ ?_
    · simp only [map_sub, Derivation.leibniz, smul_eq_mul, ht, hs, hc]; ring
    · simp only [coeff_zero_eq_constantCoeff_apply, map_sub, map_mul] at *; rw [h0, sub_self]
  exact sub_eq_zero.1 this

/-- `tanh` (chain kernel with `y = 1 - t²`): `t · cosh = sinh`. -/
theorem tanh_unique {t s c a : K⟦X⟧} (ht : d⁄dX t = (1 - t * t) * d⁄dX a)
    (hs : d⁄dX s = c * d⁄dX a) (hc : d⁄dX c = s * d⁄dX a)
    (h0 : coeff 0 t * coeff 0 c = coeff 0 s) : t * c = s := by
  have : t * c - s = 0 := by
    refine eq_zero_of_linear (g := -(t * d⁄dX a)) ?_ ?_
    · simp only [map_sub, Derivation.leibniz, smul_eq_mul, ht, hs, hc]; ring
    · simp only [coeff_zero_eq_constantCoeff_apply, map_sub, map_mul] at *; rw [h0, sub_self]
  exact sub_eq_zero.1 this

/-- `atan`: integrating `a' / (1 + a²)` gives an `x` with `tan x = a`. -/
theorem atan_spec {x a t : K⟦X⟧} (hx : (1 + a * a) * d⁄dX x = d⁄dX a)
    (ht : d⁄dX t = (1 + t * t) * d⁄dX x) (h0 : coeff 0 t = coeff 0 a) : t = a := by
  refine sub_eq_zero.1 (eq_zero_of_linear (g := (t + a) * d⁄dX x) ?_ (by simp [map_sub, h0]))
  rw [map_sub, ht, ← hx]; ring

/-- `asin`: integrating `a' / w` with `w² = 1 - a²` gives an `x` with `sin x = a`
and `cos x = w`, provided that this holds for the constant terms. The principal
root need not be `cos x₀` on the branch cuts, so `branch_sign` compares the two. -/
theorem asin_spec {x a w : K⟦X⟧} (hw : w * w = 1 - a * a) (hw0 : w ≠ 0)
    (hx : w * d⁄dX x = d⁄dX a) :
    a = C (coeff 0 a) * cosTail x + C (coeff 0 w) * sinTail x ∧
    w = C (coeff 0 w) * cosTail x - C (coeff 0 a) * sinTail x := by
  refine sincos_unique hx.symm ?_
  have h := congrArg (fun f : K⟦X⟧ => d⁄dX f) hw
  simp only [map_sub, Derivation.leibniz, smul_eq_mul, derivative_one, ← hx] at h
  have h2 : (2 * w) * (d⁄dX w + a * d⁄dX x) = 0 := by linear_combination h
  have h20 : (2 : K⟦X⟧) ≠ 0 := by
    rw [← map_ofNat (C (R := K)) 2]
    exact (map_ne_zero_iff _ C_injective).2 two_ne_zero
  have h3 : (2 * w : K⟦X⟧) ≠ 0 := mul_ne_zero h20 hw0
  linear_combination (mul_eq_zero.1 h2).resolve_left h3

end Trig

section Log

/-- `a` divided by its leading coefficient. -/
noncomputable def unitPart (a : K⟦X⟧) : K⟦X⟧ := C (coeff 0 a)⁻¹ * a

theorem derivative_logOf_mul {f : K⟦X⟧} (hf : coeff 0 f = 1) :
    d⁄dX (logOf f) * f = d⁄dX f := by
  have hs : HasSubst (f - 1) := HasSubst.of_constantCoeff_zero' (by simpa using sub_eq_zero.2 hf)
  have h := congrArg (PowerSeries.subst (f - 1)) (derivative_log_mul_one_add_X (A := K))
  rw [← coe_substAlgHom hs, map_mul, map_add, map_one, substAlgHom_X hs] at h
  rw [logOf_eq, derivative_subst hs, map_sub, derivative_one, sub_zero, ← coe_substAlgHom hs]
  linear_combination (d⁄dX f) * h

/-- `logcoeff`: any `l` with `a l' = a'` is `l₀ + log (a / a₀)`. -/
theorem log_unique {l a : K⟦X⟧} (ha : coeff 0 a ≠ 0) (h : a * d⁄dX l = d⁄dX a) :
    l = C (coeff 0 l) + logOf (unitPart a) := by
  have hu : coeff 0 (unitPart a) = 1 := by simpa [unitPart] using inv_mul_cancel₀ (by simpa using ha)
  have ha0 : a ≠ 0 := fun h => ha (by simp [h])
  refine derivative.ext (mul_left_cancel₀ ha0 ?_) ?_
  · have h1 := derivative_logOf_mul hu
    have hc : (C (coeff 0 a) : K⟦X⟧) * C (coeff 0 a)⁻¹ = 1 := by
      rw [← map_mul, mul_inv_cancel₀ ha, map_one]
    have h2 : d⁄dX (unitPart a) = C (coeff 0 a)⁻¹ * d⁄dX a := by simp [unitPart, Derivation.leibniz]
    rw [h2, unitPart] at h1
    rw [h, map_add, derivative_C, zero_add, unitPart]
    linear_combination (d⁄dX (logOf (C (coeff 0 a)⁻¹ * a)) * a - d⁄dX a) * hc
      - C (coeff 0 a) * h1
  · have := constantCoeff_logOf (A := K) (f := unitPart a) (by simpa using hu)
    simp [this]

/-- `logcoeff` as run: the quotient `d = θa / a` by the division recurrence, then
`l_k = d_k / k`. -/
theorem log_recurrence {l d a θ : K⟦X⟧} {l₀ : K} (ha : coeff 0 a ≠ 0) (hθ : θ = X * d⁄dX a)
    (hd : ∀ k, coeff k d
      = (coeff k θ - ∑ j ∈ range k, coeff (j + 1) a * coeff (k - 1 - j) d) / coeff 0 a)
    (hl : ∀ k, coeff k l = if k = 0 then l₀ else 1 * coeff k d / k) :
    l = C l₀ + logOf (unitPart a) := by
  have h1 := (div_iff ha).2 hd
  have hd0 : coeff 0 d = 0 := by have := hd 0; simpa [hθ] using this
  obtain ⟨h2, h3⟩ := (integ_iff hd0).2 hl
  have h4 : a * d⁄dX l = d⁄dX a := by
    apply mul_left_cancel₀ (X_ne_zero (R := K))
    rw [map_one, one_mul] at h2
    rw [← hθ, ← h1, ← h2]; ring
  have := log_unique ha h4
  rwa [h3] at this

end Log

section Power

/-- `powcoeff`: Miller's recurrence with exponent `r : K` computes
`p₀ · exp (r log (a / a₀))`. -/
theorem miller_recurrence {p a : K⟦X⟧} {r p₀ : K} (ha : coeff 0 a ≠ 0)
    (h : ∀ k, coeff k p = if k = 0 then p₀
        else (∑ j ∈ range k, ((r + 1) * ((j + 1 : ℕ) : K) - k)
          * coeff (j + 1) a * coeff (k - 1 - j) p) / (k * coeff 0 a)) :
    p = C p₀ * expTail (C r * logOf (unitPart a)) := by
  obtain ⟨h1, h2⟩ := (miller_iff ha).2 h
  have ha0 : a ≠ 0 := fun h => ha (by simp [h])
  -- a logarithm of `a`, only to use `log_unique` backwards
  have hu : coeff 0 (unitPart a) = 1 := by simpa [unitPart] using inv_mul_cancel₀ (by simpa using ha)
  have hL : a * d⁄dX (logOf (unitPart a)) = d⁄dX a := by
    have hc : (C (coeff 0 a) : K⟦X⟧) * C (coeff 0 a)⁻¹ = 1 := by
      rw [← map_mul, mul_inv_cancel₀ ha, map_one]
    have h1 := derivative_logOf_mul hu
    have h2 : d⁄dX (unitPart a) = C (coeff 0 a)⁻¹ * d⁄dX a := by simp [unitPart, Derivation.leibniz]
    rw [h2, unitPart] at h1
    rw [unitPart]
    linear_combination (d⁄dX a - d⁄dX (logOf (C (coeff 0 a)⁻¹ * a)) * a) * hc
      + C (coeff 0 a) * h1
  have := exp_unique (x := p) (a := C r * logOf (unitPart a)) (by
    apply mul_left_cancel₀ ha0
    simp only [Derivation.leibniz, smul_eq_mul, derivative_C]
    rw [h1, ← hL]; ring)
  rwa [h2] at this

/-- Uniqueness for Miller's equation, the form used to recognise a power. -/
theorem miller_unique {p q a : K⟦X⟧} {r : K} (ha : coeff 0 a ≠ 0)
    (hp : a * d⁄dX p = C r * (d⁄dX a * p)) (hq : a * d⁄dX q = C r * (d⁄dX a * q))
    (h0 : coeff 0 p = coeff 0 q) : p = q := by
  have h1 := (miller_iff ha).1 ⟨hp, rfl⟩
  have h2 := (miller_iff ha).1 ⟨hq, rfl⟩
  rw [miller_recurrence ha h1, miller_recurrence ha h2, h0]

/-- With an exponent `r = m / q` and `p₀^q = a₀^m`, Miller's recurrence computes
a `q`-th root of `a^m`. This is what makes `(1 + x)^(p//q)` exact in `ℚ`. -/
theorem miller_rational {p a : K⟦X⟧} {r : K} {m q : ℕ} (ha : coeff 0 a ≠ 0)
    (hr : (q : K) * r = m) (hp : a * d⁄dX p = C r * (d⁄dX a * p))
    (h0 : coeff 0 p ^ q = coeff 0 a ^ m) : p ^ q = a ^ m := by
  refine miller_unique (r := (m : K)) ha ?_ ?_ ?_
  · rw [Derivation.leibniz_pow, ← hr]
    rcases q with _ | q
    · simp
    · simp only [Nat.succ_sub_one, smul_eq_mul, nsmul_eq_mul, map_mul, map_natCast]
      rw [pow_succ]; linear_combination ((q + 1 : ℕ) : K⟦X⟧) * p ^ q * hp
  · rw [Derivation.leibniz_pow]
    rcases m with _ | m
    · simp
    · simp only [Nat.succ_sub_one, smul_eq_mul, nsmul_eq_mul, map_natCast]; rw [pow_succ]; ring
  · simp only [coeff_zero_eq_constantCoeff_apply, map_pow] at *; exact h0

/-- With exponent `-1` it is the reciprocal. -/
theorem miller_neg_one {p a : K⟦X⟧}
    (hp : a * d⁄dX p = C (-1) * (d⁄dX a * p)) (h0 : coeff 0 p * coeff 0 a = 1) : p * a = 1 := by
  have h : d⁄dX (p * a) = 0 := by
    rw [Derivation.leibniz]; simp only [smul_eq_mul, map_neg, map_one] at *
    linear_combination hp
  rw [eq_C_of_derivative_eq_zero h, coeff_mul_range]; simpa using congrArg (C (R := K)) h0

end Power

end PadeTaylor.Series
