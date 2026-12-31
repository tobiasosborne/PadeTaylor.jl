module

public import PadeTaylor.Series.Recurrences

/-!
# Jets from a tape

A tape is a list of elementary operations. Node `i` reads nodes `< i` at order
`k` and any node at orders `< k`. The equation is `U_c⁽ᵈ⁾ = γ_c · out_c` for each
component `c`. `Tape.table` is the double loop of `jet!`: for `k = 0, 1, …`, for
`i = 0, 1, …`, one coefficient. The theorems say that the table is a solution
in formal power series and that there is no other.

The weights `δ`, `σ`, `ω`, `γ`, `w` make one model serve three purposes: the
equation in the variable `z`, the equation in the scaled parameter
`t = (z - c)/R`, and the equation after every node has been divided by a power
of two (`Scaling.lean`).
-/

@[expose] public section

open Finset PowerSeries

namespace PadeTaylor.Jets

/-- An elementary operation. `m` is the number of nodes, `N` of components,
`d` the order of the equation. `φ` is the function applied to the leading
coefficient. -/
inductive Op (K : Type*) (m N d : ℕ) where
  /-- `p + q t`: the independent variable. -/
  | var (p q : K)
  /-- `δ · U_c⁽ʲ⁾`. -/
  | state (c : Fin N) (j : Fin d) (δ : K)
  /-- `w₀ + ∑ w_a x_a`. -/
  | lin (w₀ : K) (s : Finset (Fin m)) (w : Fin m → K)
  | mul (a b : Fin m)
  | sqr (a : Fin m)
  /-- `x_a / x_b`. -/
  | div (a b : Fin m)
  /-- `1 / x_b`. -/
  | inv (b : Fin m)
  /-- `t · x_a'`. -/
  | theta (a : Fin m)
  /-- `t x' = σ x_e x_y` with `x₀ = φ (x_a)₀`; `e` is a `theta` node. Reads `y` at
  lower orders only, so `y` may come later on the tape, or be the node itself. -/
  | chain (φ : K → K) (σ : K) (a e y : Fin m)
  /-- `t x' = σ x_e` with `x₀ = φ (x_a)₀`. -/
  | integ (φ : K → K) (σ : K) (a e : Fin m)
  /-- `x = x_a ^ r`, with `x₀ = φ (x_a)₀`. -/
  | pow (φ : K → K) (r : K) (a : Fin m)
  /-- `x² = ω x_a`, with `x₀ = φ (x_a)₀`. -/
  | sqrt (φ : K → K) (ω : K) (a : Fin m)

/-- Operands that are read at the current order. -/
def Op.now {K : Type*} {m N d : ℕ} : Op K m N d → Finset (Fin m)
  | .var _ _ | .state _ _ _ => ∅
  | .lin _ s _ => s
  | .mul a b | .div a b => {a, b}
  | .sqr a | .inv a | .theta a | .pow _ _ a | .sqrt _ _ a => {a}
  | .chain _ _ a e _ | .integ _ _ a e => {a, e}

/-- Structural reason for node `e` to vanish at order `0`: it is `t x'`, or a
quotient with such a numerator. The tracer builds the operand `e` of `chain` and
`integ` only in these two ways. -/
def VanishesAtZero {K : Type*} {m N d : ℕ} (op : Fin m → Op K m N d) (e : Fin m) : Prop :=
  (∃ a, op e = .theta a) ∨ ∃ a' b a, op e = .div a' b ∧ op a' = .theta a

/-- The operand `e` of `chain` and `integ`. -/
def Op.logDeriv {K : Type*} {m N d : ℕ} : Op K m N d → Finset (Fin m)
  | .chain _ _ _ e _ | .integ _ _ _ e => {e}
  | _ => ∅

/-- A tape for `U_c⁽ᵈ⁾ = γ_c · out_c`, `c < N`. -/
structure Tape (K : Type*) (m N d : ℕ) where
  op : Fin m → Op K m N d
  out : Fin N → Fin m
  γ : Fin N → K
  /-- Operands read at the current order precede the node. -/
  wf : ∀ i, ∀ a ∈ (op i).now, a < i
  logDeriv : ∀ i, ∀ e ∈ (op i).logDeriv, VanishesAtZero op e

variable {K : Type*} [Field K] {m N d : ℕ}

section Semantics

/-- What node `i` means, as an equation between formal power series. -/
def Op.Holds (U : Fin N → K⟦X⟧) (x : Fin m → K⟦X⟧) (i : Fin m) : Op K m N d → Prop
  | .var p q => x i = C p + C q * X
  | .state c j δ => x i = C δ * (d⁄dX)^[j] (U c)
  | .lin w₀ s w => x i = C w₀ + ∑ a ∈ s, C (w a) * x a
  | .mul a b => x i = x a * x b
  | .sqr a => x i = x a * x a
  | .div a b => x i * x b = x a
  | .inv b => x i * x b = 1
  | .theta a => x i = X * d⁄dX (x a)
  | .chain φ σ a e y =>
      X * d⁄dX (x i) = C σ * (x e * x y) ∧ coeff 0 (x i) = φ (coeff 0 (x a))
  | .integ φ σ a e => X * d⁄dX (x i) = C σ * x e ∧ coeff 0 (x i) = φ (coeff 0 (x a))
  | .pow φ r a =>
      x a * d⁄dX (x i) = C r * (d⁄dX (x a) * x i) ∧ coeff 0 (x i) = φ (coeff 0 (x a))
  | .sqrt φ ω a => x i * x i = C ω * x a ∧ coeff 0 (x i) = φ (coeff 0 (x a))

/-- The germ is regular for node `i`: the node divides by something nonzero, and
the leading values are consistent. `jet!` checks this at order `0` and throws
`SingularGerm` when it fails. `v` holds the order-0 values. -/
def Op.Regular (v : Fin m → K) : Op K m N d → Prop
  | .var _ _ | .state _ _ _ | .lin _ _ _ | .mul _ _ | .sqr _ | .theta _
  | .chain _ _ _ _ _ | .integ _ _ _ _ => True
  | .div _ b | .inv b => v b ≠ 0
  | .pow _ _ a => v a ≠ 0
  | .sqrt φ ω a => φ (v a) ≠ 0 ∧ φ (v a) * φ (v a) = ω * v a

/-- `(U, x)` solves the initial value problem given by the tape: every node
means what it says, the equation holds, and the first `d` coefficients of `U`
are the given ones. -/
structure Tape.Solves (T : Tape K m N d) (u₀ : Fin N → Fin d → K)
    (U : Fin N → K⟦X⟧) (x : Fin m → K⟦X⟧) : Prop where
  node : ∀ i, (T.op i).Holds U x i
  ode : ∀ c, (d⁄dX)^[d] (U c) = C (T.γ c) * x (T.out c)
  init : ∀ c (j : Fin d), coeff j (U c) = u₀ c j

end Semantics

section Recurrence

/-- Coefficient `n` of component `c`, given the node table: the initial data
below `d`, then `U_{k+d} = γ x_k / ((k+1)⋯(k+d))`. -/
def Tape.stateCoeff (T : Tape K m N d) (u₀ : Fin N → Fin d → K) (x : ℕ → Fin m → K)
    (c : Fin N) (n : ℕ) : K :=
  if h : n < d then u₀ c ⟨n, h⟩
  else T.γ c * x (n - d) (T.out c) / ((n - d + 1).ascFactorial d : ℕ)

/-- One step of the inner loop: coefficient `k` of node `i` from the table. -/
def Tape.step (T : Tape K m N d) (u₀ : Fin N → Fin d → K) (x : ℕ → Fin m → K)
    (k : ℕ) (i : Fin m) : K :=
  match T.op i with
  | .var p q => if k = 0 then p else if k = 1 then q else 0
  | .state c j δ => δ * (((k + 1).ascFactorial j : ℕ) * T.stateCoeff u₀ x c (k + j))
  | .lin w₀ s w => (if k = 0 then w₀ else 0) + ∑ a ∈ s, w a * x k a
  | .mul a b => ∑ j ∈ range (k + 1), x j a * x (k - j) b
  | .sqr a => 2 * ∑ j ∈ range ((k + 1) / 2), x j a * x (k - j) a
      + if Even k then x (k / 2) a * x (k / 2) a else 0
  | .div a b => (x k a - ∑ j ∈ range k, x (j + 1) b * x (k - 1 - j) i) / x 0 b
  | .inv b => if k = 0 then (x 0 b)⁻¹
      else -(∑ j ∈ range k, x (j + 1) b * x (k - 1 - j) i) / x 0 b
  | .theta a => k * x k a
  | .chain φ σ a e y => if k = 0 then φ (x 0 a)
      else σ * (∑ j ∈ range k, x (j + 1) e * x (k - 1 - j) y) / k
  | .integ φ σ a e => if k = 0 then φ (x 0 a) else σ * x k e / k
  | .pow φ r a => if k = 0 then φ (x 0 a)
      else (∑ j ∈ range k, ((r + 1) * ((j + 1 : ℕ) : K) - k) * x (j + 1) a * x (k - 1 - j) i)
        / (k * x 0 a)
  | .sqrt φ ω a => if k = 0 then φ (x 0 a)
      else (ω * x k a - (2 * ∑ j ∈ range ((k - 1) / 2), x (j + 1) i * x (k - 1 - j) i
          + if Even k then x (k / 2) i * x (k / 2) i else 0)) / (2 * x 0 i)

/-- `(k', i')` is computed before `(k, i)`. -/
def Before (p q : ℕ × ℕ) : Prop := p.1 < q.1 ∨ p.1 = q.1 ∧ p.2 < q.2

/-- **Causality.** The step for coefficient `k` of node `i` reads only entries
computed before it. In particular `U_{k+d}` depends only on `U_0, …, U_{k+d-1}`. -/
theorem Tape.step_congr (T : Tape K m N d) (u₀ : Fin N → Fin d → K) {x y : ℕ → Fin m → K}
    {k : ℕ} {i : Fin m}
    (h : ∀ k' (i' : Fin m), Before (k', i') (k, i) → x k' i' = y k' i') :
    T.step u₀ x k i = T.step u₀ y k i := by
  have lt : ∀ {k'} (i' : Fin m), k' < k → x k' i' = y k' i' := fun i' hk => h _ _ (Or.inl hk)
  have now : ∀ a ∈ (T.op i).now, ∀ k', k' ≤ k → x k' a = y k' a := fun a ha k' hk => by
    rcases hk.lt_or_eq with hk | rfl
    · exact lt a hk
    · exact h _ _ (Or.inr ⟨rfl, T.wf i a ha⟩)
  unfold Tape.step
  cases hop : T.op i with
  | var p q => rfl
  | state c j δ =>
    simp only [Tape.stateCoeff]
    split
    · rfl
    · rw [lt]; have := j.2; omega
  | lin w₀ s w =>
    simp only
    congr 1
    exact sum_congr rfl fun a ha => by rw [now a (by rw [hop]; exact ha) k le_rfl]
  | mul a b =>
    refine sum_congr rfl fun j hj => ?_
    have := mem_range.1 hj
    rw [now a (by simp [hop, Op.now]) j (by omega), now b (by simp [hop, Op.now]) (k - j) (by omega)]
  | sqr a =>
    have ha := now a (by simp [hop, Op.now])
    simp only
    rw [ha (k / 2) (by omega)]
    congr 2
    refine sum_congr rfl fun j hj => ?_
    have := mem_range.1 hj
    rw [ha j (by omega), ha (k - j) (by omega)]
  | div a b =>
    simp only
    rw [now a (by simp [hop, Op.now]) k le_rfl, now b (by simp [hop, Op.now]) 0 (by omega)]
    congr 2
    refine sum_congr rfl fun j hj => ?_
    have := mem_range.1 hj
    rw [now b (by simp [hop, Op.now]) (j + 1) (by omega), lt i (by omega)]
  | inv b =>
    simp only
    rw [now b (by simp [hop, Op.now]) 0 (by omega)]
    congr 3
    refine sum_congr rfl fun j hj => ?_
    have := mem_range.1 hj
    rw [now b (by simp [hop, Op.now]) (j + 1) (by omega), lt i (by omega)]
  | theta a => simp only; rw [now a (by simp [hop, Op.now]) k le_rfl]
  | chain φ σ a e y =>
    simp only
    rw [now a (by simp [hop, Op.now]) 0 (by omega)]
    congr 3
    refine sum_congr rfl fun j hj => ?_
    have := mem_range.1 hj
    rw [now e (by simp [hop, Op.now]) (j + 1) (by omega), lt y (by omega)]
  | integ φ σ a e =>
    simp only
    rw [now a (by simp [hop, Op.now]) 0 (by omega), now e (by simp [hop, Op.now]) k le_rfl]
  | pow φ r a =>
    simp only
    rw [now a (by simp [hop, Op.now]) 0 (by omega)]
    congr 2
    refine sum_congr rfl fun j hj => ?_
    have := mem_range.1 hj
    rw [now a (by simp [hop, Op.now]) (j + 1) (by omega), lt i (by omega)]
  | sqrt φ ω a =>
    simp only
    rcases Nat.eq_zero_or_pos k with rfl | hk
    · simp [now a (by simp [hop, Op.now]) 0 le_rfl]
    · rw [ite_eq_right hk.ne', ite_eq_right hk.ne', now a (by simp [hop, Op.now]) k le_rfl,
        lt i hk, lt i (show k / 2 < k by omega)]
      congr 4
      refine sum_congr rfl fun j hj => ?_
      have := mem_range.1 hj
      rw [lt i (by omega), lt i (by omega)]

theorem before_wf : WellFounded Before := by
  have h : WellFounded (Prod.Lex (· < ·) (· < ·) : ℕ × ℕ → ℕ × ℕ → Prop) :=
    WellFounded.prod_lex wellFounded_lt wellFounded_lt
  refine Subrelation.wf (fun {p q} hpq => ?_) h
  rcases p with ⟨a, b⟩; rcases q with ⟨a', b'⟩
  rcases hpq with h | ⟨h1, h2⟩
  · exact Prod.Lex.left _ _ h
  · simp only at h1 h2; subst h1; exact Prod.Lex.right _ h2

open Classical in
/-- The double loop of `jet!`, as a function of `(k, i)`. -/
noncomputable def Tape.table (T : Tape K m N d) (u₀ : Fin N → Fin d → K) :
    ℕ → Fin m → K := fun k i =>
  before_wf.fix (C := fun _ => K) (fun p ih =>
    if hp : p.2 < m then
      T.step u₀ (fun k' i' => if h : Before (k', i') p then ih (k', i') h else 0) p.1 ⟨p.2, hp⟩
    else 0) (k, i)

/-- The table is filled by the step: every entry is the recurrence applied to
the entries computed before it. -/
theorem Tape.table_eq (T : Tape K m N d) (u₀ : Fin N → Fin d → K) (k : ℕ) (i : Fin m) :
    T.table u₀ k i = T.step u₀ (T.table u₀) k i := by
  conv_lhs => rw [Tape.table, WellFounded.fix_eq]
  simp only [Fin.is_lt, dite_true, Fin.eta]
  exact T.step_congr u₀ fun k' i' h => by simp [h, Tape.table]

/-- Any table that satisfies the recurrence is the computed one. -/
theorem Tape.table_unique (T : Tape K m N d) (u₀ : Fin N → Fin d → K) {x : ℕ → Fin m → K}
    (h : ∀ k i, x k i = T.step u₀ x k i) : x = T.table u₀ := by
  have : ∀ p : ℕ × ℕ, ∀ hp : p.2 < m, x p.1 ⟨p.2, hp⟩ = T.table u₀ p.1 ⟨p.2, hp⟩ := by
    intro p
    induction p using before_wf.induction with
    | _ p ih =>
      intro hp
      rw [h, T.table_eq]
      exact T.step_congr u₀ fun k' i' hb => ih (k', i') hb i'.2
  funext k i; exact this (k, i) i.2

end Recurrence

section Correctness
variable [CharZero K]

/-- The jet: coefficient `n` of component `c`. -/
noncomputable def Tape.jet (T : Tape K m N d) (u₀ : Fin N → Fin d → K) (c : Fin N) : K⟦X⟧ :=
  PowerSeries.mk (T.stateCoeff u₀ (T.table u₀) c)

theorem ascFactorial_cast_ne_zero (n j : ℕ) : (((n + 1).ascFactorial j : ℕ) : K) ≠ 0 := by
  exact_mod_cast (Nat.ascFactorial_pos n j).ne'

theorem coeff_iterate (f : K⟦X⟧) (n j : ℕ) :
    coeff n ((d⁄dX)^[j] f) = ((n + 1).ascFactorial j : ℕ) * coeff (n + j) f := by
  induction j generalizing n with
  | zero => simp
  | succ j ih =>
    rw [Function.iterate_succ_apply', coeff_derivative, ih, Nat.ascFactorial_succ,
      show n + 1 + j = n + (j + 1) by ring]
    have h : (n + 1) * (n + 1 + 1).ascFactorial j = (n + 1).ascFactorial j * (n + 1 + j) := by
      rw [Nat.succ_ascFactorial]; ring
    have h' : ((n : K) + 1) * ((n + 1 + 1).ascFactorial j : ℕ)
        = ((n + 1).ascFactorial j : ℕ) * (n + 1 + j) := by exact_mod_cast h
    push_cast at h' ⊢
    linear_combination (coeff (n + (j + 1)) f) * h'

/-- The equation and the initial data determine the state coefficients from the
node table, and conversely. -/
theorem state_iff (T : Tape K m N d) (u₀ : Fin N → Fin d → K) (U : Fin N → K⟦X⟧)
    (x : Fin m → K⟦X⟧) :
    ((∀ c, (d⁄dX)^[d] (U c) = C (T.γ c) * x (T.out c)) ∧
      ∀ c (j : Fin d), coeff j (U c) = u₀ c j) ↔
    ∀ c n, coeff n (U c) = T.stateCoeff u₀ (fun k i => coeff k (x i)) c n := by
  constructor
  · rintro ⟨h1, h2⟩ c n
    unfold Tape.stateCoeff
    split
    · next h => exact h2 c ⟨n, h⟩
    · next h =>
      obtain ⟨k, rfl⟩ := Nat.exists_eq_add_of_le' (not_lt.1 h)
      have := congrArg (coeff k) (h1 c)
      rw [coeff_iterate, coeff_C_mul] at this
      rw [Nat.add_sub_cancel, eq_div_iff (ascFactorial_cast_ne_zero k d), ← this, mul_comm]
  · intro h
    refine ⟨fun c => PowerSeries.ext fun k => ?_, fun c j => ?_⟩
    · rw [coeff_iterate, h c (k + d), Tape.stateCoeff, dite_eq_right_of_eq_false (by simp),
        Nat.add_sub_cancel, coeff_C_mul]
      have := ascFactorial_cast_ne_zero (K := K) k d
      field_simp
    · rw [h c j, Tape.stateCoeff, dite_eq_left_of_eq_true (by simp)]

/-- `integ` with the product `e y` as its integrand. -/
theorem chain_iff' {x y e : K⟦X⟧} {σ x₀ : K} (he : coeff 0 e = 0) :
    (X * d⁄dX x = C σ * (e * y) ∧ coeff 0 x = x₀) ↔
      ∀ k, coeff k x = if k = 0 then x₀
        else σ * (∑ j ∈ range k, coeff (j + 1) e * coeff (k - 1 - j) y) / k := by
  rw [Series.integ_iff (by rw [Series.coeff_mul_peel, he]; simp)]
  refine forall_congr' fun k => ?_
  rw [Series.coeff_mul_peel, he, zero_mul, zero_add]

/-- Node by node: the equation between series is the recurrence for all `k`. -/
theorem holds_iff_step (T : Tape K m N d) (u₀ : Fin N → Fin d → K) {U : Fin N → K⟦X⟧}
    {x : Fin m → K⟦X⟧} (i : Fin m)
    (hU : ∀ c n, coeff n (U c) = T.stateCoeff u₀ (fun k i => coeff k (x i)) c n)
    (hreg : (T.op i).Regular fun j => coeff 0 (x j))
    (hlead : ∀ e ∈ (T.op i).logDeriv, coeff 0 (x e) = 0) :
    (T.op i).Holds U x i ↔ ∀ k, coeff k (x i) = T.step u₀ (fun k i => coeff k (x i)) k i := by
  unfold Tape.step
  cases hop : T.op i with
  | var p q =>
    simp only [Op.Holds, PowerSeries.ext_iff]
    refine forall_congr' fun k => ?_
    rcases k with _ | _ | k <;> simp [coeff_C]
  | state c j δ =>
    simp only [Op.Holds, PowerSeries.ext_iff]
    refine forall_congr' fun k => ?_
    rw [coeff_C_mul, coeff_iterate, hU]
  | lin w₀ s w =>
    simp only [Op.Holds, PowerSeries.ext_iff]
    refine forall_congr' fun k => ?_
    simp [coeff_C, map_sum]
  | mul a b =>
    simp only [Op.Holds, PowerSeries.ext_iff]
    refine forall_congr' fun k => ?_
    rw [Series.coeff_mul_range]
  | sqr a =>
    simp only [Op.Holds, PowerSeries.ext_iff]
    refine forall_congr' fun k => ?_
    rw [Series.coeff_sq_range]
  | div a b =>
    rw [hop] at hreg
    exact Series.div_iff hreg
  | inv b =>
    rw [hop] at hreg
    exact Series.inv_iff hreg
  | theta a =>
    simp only [Op.Holds, PowerSeries.ext_iff]
    refine forall_congr' fun k => ?_
    rw [Series.coeff_theta]
  | chain φ σ a e y => exact chain_iff' (hlead e (by simp [hop, Op.logDeriv]))
  | integ φ σ a e => exact Series.integ_iff (hlead e (by simp [hop, Op.logDeriv]))
  | pow φ r a =>
    rw [hop] at hreg
    exact Series.miller_iff hreg
  | sqrt φ ω a =>
    rw [hop] at hreg
    exact Series.sqrt_iff hreg.1 hreg.2

/-- The germ is regular: at order `0` no node divides by zero. -/
def Tape.Regular (T : Tape K m N d) (u₀ : Fin N → Fin d → K) : Prop :=
  ∀ i, (T.op i).Regular (T.table u₀ 0)

theorem table_logDeriv (T : Tape K m N d) (u₀ : Fin N → Fin d → K) (i : Fin m) :
    ∀ e ∈ (T.op i).logDeriv, T.table u₀ 0 e = 0 := by
  have hθ : ∀ e a, T.op e = .theta a → T.table u₀ 0 e = 0 := fun e a h => by
    rw [T.table_eq, Tape.step, h]; simp
  intro e he
  rcases T.logDeriv i e he with ⟨a, h⟩ | ⟨a', b, a, h, h'⟩
  · exact hθ e a h
  · rw [T.table_eq, Tape.step, h]; simp [hθ a' a h']

omit [CharZero K] in
theorem solution_logDeriv (T : Tape K m N d) {u₀ : Fin N → Fin d → K} {U : Fin N → K⟦X⟧}
    {x : Fin m → K⟦X⟧} (h : T.Solves u₀ U x)
    (hreg : ∀ i : Fin m, (T.op i).Regular fun j => coeff 0 (x j)) (i : Fin m) :
    ∀ e ∈ (T.op i).logDeriv, coeff 0 (x e) = 0 := by
  have hθ : ∀ e a, T.op e = .theta a → coeff 0 (x e) = 0 := fun e a h' => by
    have := h.node e; rw [h', Op.Holds] at this; rw [this]; simp
  intro e he
  rcases T.logDeriv i e he with ⟨a, h1⟩ | ⟨a', b, a, h1, h2⟩
  · exact hθ e a h1
  · have h3 := h.node e
    have h4 := hreg e
    rw [h1] at h3 h4
    have h5 := congrArg (coeff 0) h3
    rw [Series.coeff_mul_range, hθ a' a h2] at h5
    simp only [zero_add, range_one, sum_singleton, Nat.sub_zero] at h5
    exact (mul_eq_zero.1 h5).resolve_right h4

/-- **Existence.** At a regular germ the computed table is a solution in formal
power series: `jet!` returns the Taylor coefficients of a solution. -/
theorem Tape.jet_solves (T : Tape K m N d) (u₀ : Fin N → Fin d → K) (h : T.Regular u₀) :
    T.Solves u₀ (T.jet u₀) fun i => PowerSeries.mk fun k => T.table u₀ k i := by
  have hU : ∀ c n, coeff n (T.jet u₀ c) = T.stateCoeff u₀
      (fun k i => coeff k ((fun i => PowerSeries.mk fun k => T.table u₀ k i) i)) c n := by
    intro c n; simp [Tape.jet]
  obtain ⟨h1, h2⟩ := (state_iff T u₀ _ _).2 hU
  refine ⟨fun i => ?_, h1, h2⟩
  rw [holds_iff_step T u₀ i hU (by simpa using h i)
    (fun e he => by simpa using table_logDeriv T u₀ i e he)]
  intro k
  simp only [coeff_mk]
  exact T.table_eq u₀ k i

/-- **Uniqueness.** Every solution in formal power series with these initial
data is the computed one, node by node. No regularity of the candidate is
assumed: it follows from regularity of the germ. -/
theorem Tape.solves_unique (T : Tape K m N d) (u₀ : Fin N → Fin d → K) (h : T.Regular u₀)
    {U : Fin N → K⟦X⟧} {x : Fin m → K⟦X⟧} (hs : T.Solves u₀ U x) :
    U = T.jet u₀ ∧ ∀ i k, coeff k (x i) = T.table u₀ k i := by
  have hU := (state_iff T u₀ U x).1 ⟨hs.ode, hs.init⟩
  -- order 0 by induction along the tape: this gives regularity of the candidate
  have h0 : ∀ i, coeff 0 (x i) = T.table u₀ 0 i ∧ (T.op i).Regular fun j => coeff 0 (x j) := by
    intro i
    induction i using WellFoundedLT.induction with
    | _ i ih =>
      have hnow : ∀ a ∈ (T.op i).now, coeff 0 (x a) = T.table u₀ 0 a :=
        fun a ha => (ih a (T.wf i a ha)).1
      have hr : (T.op i).Regular fun j => coeff 0 (x j) := by
        have := h i
        cases hop : T.op i <;> rw [hop] at this hnow <;>
          simp_all [Op.Regular, Op.now]
      refine ⟨?_, hr⟩
      have hl : ∀ e ∈ (T.op i).logDeriv, coeff 0 (x e) = 0 := fun e he => by
        have hen : e ∈ (T.op i).now := by
          cases hop : T.op i <;> rw [hop] at he <;> simp_all [Op.logDeriv, Op.now]
        rw [hnow e hen]; exact table_logDeriv T u₀ i e he
      rw [(holds_iff_step T u₀ i hU hr hl).1 (hs.node i) 0, T.table_eq]
      refine T.step_congr u₀ fun k' i' hb => ?_
      rcases hb with hb | ⟨hk, hi⟩
      · exact absurd hb (Nat.not_lt_zero _)
      · simp only at hk; subst hk; exact (ih i' hi).1
  have hx : (fun k i => coeff k (x i)) = T.table u₀ :=
    T.table_unique u₀ fun k i => (holds_iff_step T u₀ i hU (h0 i).2
      (solution_logDeriv T hs (fun i => (h0 i).2) i)).1 (hs.node i) k
  refine ⟨funext fun c => PowerSeries.ext fun n => ?_, fun i k => congrFun (congrFun hx k) i⟩
  rw [hU, hx]; simp [Tape.jet]

/-- Existence and uniqueness of the jet in one statement. -/
theorem Tape.existsUnique (T : Tape K m N d) (u₀ : Fin N → Fin d → K) (h : T.Regular u₀) :
    ∃! U : Fin N → K⟦X⟧, ∃ x, T.Solves u₀ U x :=
  ⟨T.jet u₀, ⟨_, T.jet_solves u₀ h⟩, fun _ ⟨_, hs⟩ => (T.solves_unique u₀ h hs).1⟩

end Correctness

end PadeTaylor.Jets
