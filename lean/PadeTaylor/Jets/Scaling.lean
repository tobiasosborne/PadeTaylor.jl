module

public import Mathlib.Algebra.BigOperators.Field
public import PadeTaylor.Jets.Tape
public import Mathlib.RingTheory.PowerSeries.Derivative

/-!
# Scale covariance of the jet

`jet!` never computes in the variable `z`. It works in the scaled parameter
`t = (z - c)/R`, and stores node `i` divided by a power of two `s i` and
component `c` divided by `μ c`. `Tape.inUnits` is the tape it runs. The main
theorem says that its table is the exact image of the unscaled one, entry by
entry: `R^k x_{k,i} / s_i`. Scale covariance follows, because pulling the
equation back along `z ↦ λ z` and multiplying the scale by `λ` gives *the same
tape* (`inVariable_covariant`), hence bit for bit the same computation.
-/

@[expose] public section

open Finset PowerSeries

namespace PadeTaylor.Jets

variable {K : Type*} [Field K] {m N d : ℕ}

/-- Node `i` in units of `s i`, the variable in units of `R⁻¹`, component `c` in
units of `μ c`. -/
def Op.inUnits (R : K) (s : Fin m → K) (μ : Fin N → K) (i : Fin m) : Op K m N d → Op K m N d
  | .var p q => .var (p / s i) (q * R / s i)
  | .state c j δ => .state c j (δ * μ c / (R ^ (j : ℕ) * s i))
  | .lin w₀ S w => .lin (w₀ / s i) S fun a => w a * s a / s i
  | .mul a b => .mul a b
  | .sqr a => .sqr a
  | .div a b => .div a b
  | .inv b => .inv b
  | .theta a => .theta a
  | .chain φ σ a e y => .chain (fun v => φ (s a * v) / s i) (σ * s e * s y / s i) a e y
  | .integ φ σ a e => .integ (fun v => φ (s a * v) / s i) (σ * s e / s i) a e
  | .pow φ r a => .pow (fun v => φ (s a * v) / s i) r a
  | .sqrt φ ω a => .sqrt (fun v => φ (s a * v) / s i) (ω * s a / (s i * s i)) a

/-- Units are free except for the nodes that have no weight of their own. -/
def Op.UnitsOK (s : Fin m → K) (i : Fin m) : Op K m N d → Prop
  | .mul a b => s i = s a * s b
  | .sqr a => s i = s a * s a
  | .div a b => s i = s a / s b
  | .inv b => s i = (s b)⁻¹
  | .theta a => s i = s a
  | _ => True

/-- The tape that `jet!` runs. -/
def Tape.inUnits (T : Tape K m N d) (R : K) (s : Fin m → K) (μ : Fin N → K) : Tape K m N d where
  op i := (T.op i).inUnits R s μ i
  out := T.out
  γ c := T.γ c * R ^ d * s (T.out c) / μ c
  wf i a ha := T.wf i a (by cases h : T.op i <;> rw [h] at ha <;> exact ha)
  logDeriv i e he := by
    have := T.logDeriv i e (by cases h : T.op i <;> rw [h] at he <;> exact he)
    rcases this with ⟨a, h⟩ | ⟨a', b, a, h, h'⟩
    · exact Or.inl ⟨a, by simp only [h]; rfl⟩
    · exact Or.inr ⟨a', b, a, by simp only [h]; rfl, by simp only [h']; rfl⟩

/-- The initial data in the same units: `R^j u_j / μ`. -/
def initInUnits (R : K) (μ : Fin N → K) (u₀ : Fin N → Fin d → K) : Fin N → Fin d → K :=
  fun c j => R ^ (j : ℕ) * u₀ c j / μ c

private theorem conv_units {R sa sb : K} {k : ℕ} {f g : ℕ → K} {n : ℕ} (e : ℕ → ℕ) (e' : ℕ → ℕ)
    (h : ∀ j ∈ range n, e j + e' j = k) :
    ∑ j ∈ range n, R ^ e j * f j / sa * (R ^ e' j * g j / sb)
      = R ^ k / (sa * sb) * ∑ j ∈ range n, f j * g j := by
  rw [mul_sum]
  refine sum_congr rfl fun j hj => ?_
  rw [← h j hj, pow_add]; ring

/-- **The normalised computation is exact.** Entry `(k, i)` of the table of
`T.inUnits R s μ` is `R^k / s_i` times entry `(k, i)` of the table of `T`. -/
theorem Tape.table_inUnits (T : Tape K m N d) (u₀ : Fin N → Fin d → K) {R : K} (hR : R ≠ 0)
    {s : Fin m → K} (hs : ∀ i, s i ≠ 0) {μ : Fin N → K} (hμ : ∀ c, μ c ≠ 0)
    (hu : ∀ i, (T.op i).UnitsOK s i) (k : ℕ) (i : Fin m) :
    (T.inUnits R s μ).table (initInUnits R μ u₀) k i = R ^ k * T.table u₀ k i / s i := by
  have hU : ∀ c n, (T.inUnits R s μ).stateCoeff (initInUnits R μ u₀)
      (fun k i => R ^ k * T.table u₀ k i / s i) c n
        = R ^ n * T.stateCoeff u₀ (T.table u₀) c n / μ c := by
    intro c n
    unfold Tape.stateCoeff
    split
    · rfl
    · next h =>
      obtain ⟨k, rfl⟩ := Nat.exists_eq_add_of_le' (not_lt.1 h)
      have h1 := hs (T.out c); have h2 := hμ c
      simp only [Tape.inUnits, Nat.add_sub_cancel]
      rw [pow_add]; field_simp
  refine (congrFun (congrFun (Tape.table_unique _ _ (x := fun k i =>
    R ^ k * T.table u₀ k i / s i) ?_) k) i).symm
  intro k i
  have hsi := hs i
  have hok := hu i
  rw [T.table_eq u₀ k i]
  unfold Tape.step
  simp only [hU]
  cases hop : T.op i with
  | var p q =>
    simp only [Tape.inUnits, hop, Op.inUnits]
    rcases k with _ | _ | k
    · simp
    · simp; ring
    · simp
  | state c j δ =>
    simp only [Tape.inUnits, hop, Op.inUnits]
    have := hμ c
    rw [pow_add]; field_simp
  | lin w₀ S w =>
    simp only [Tape.inUnits, hop, Op.inUnits]
    rw [mul_add, add_div, mul_sum, sum_div]
    congr 1
    · rcases k with _ | k <;> simp
    · refine sum_congr rfl fun a _ => ?_
      have := hs a; field_simp
  | mul a b =>
    rw [hop, Op.UnitsOK] at hok
    simp only [Tape.inUnits, hop, Op.inUnits]
    rw [conv_units (k := k) (fun j => j) (fun j => k - j)
      (fun j hj => by have := mem_range.1 hj; omega), hok]; ring
  | sqr a =>
    rw [hop, Op.UnitsOK] at hok
    simp only [Tape.inUnits, hop, Op.inUnits]
    rw [conv_units (k := k) (fun j => j) (fun j => k - j)
      (fun j hj => by have := mem_range.1 hj; omega), hok]
    split
    · next h =>
      obtain ⟨n, rfl⟩ := h
      rw [show (n + n) / 2 = n by omega, pow_add]; ring
    · ring
  | div a b =>
    rw [hop, Op.UnitsOK] at hok
    simp only [Tape.inUnits, hop, Op.inUnits]
    rw [conv_units (k := k) (fun j => j + 1) (fun j => k - 1 - j)
      (fun j hj => by have := mem_range.1 hj; omega), hok]
    have := hs a; have := hs b
    by_cases h0 : T.table u₀ 0 b = 0
    · simp [h0]
    · field_simp
  | inv b =>
    rw [hop, Op.UnitsOK] at hok
    simp only [Tape.inUnits, hop, Op.inUnits]
    have := hs b
    rcases Nat.eq_zero_or_pos k with rfl | hk
    · simp [hok, div_eq_mul_inv, mul_comm]
    · rw [ite_eq_right hk.ne', ite_eq_right hk.ne',
        conv_units (k := k) (fun j => j + 1) (fun j => k - 1 - j)
        (fun j hj => by have := mem_range.1 hj; omega), hok]
      by_cases h0 : T.table u₀ 0 b = 0
      · simp [h0]
      · field_simp
  | theta a =>
    rw [hop, Op.UnitsOK] at hok
    simp only [Tape.inUnits, hop, Op.inUnits, hok]; ring
  | chain φ σ a e y =>
    simp only [Tape.inUnits, hop, Op.inUnits]
    have := hs a; have := hs e; have := hs y
    rcases Nat.eq_zero_or_pos k with rfl | hk
    · have h1 : ∀ v : K, s a * (v / s a) = v := fun v => by field_simp
      simp [h1]
    · rw [ite_eq_right hk.ne', ite_eq_right hk.ne',
        conv_units (k := k) (fun j => j + 1) (fun j => k - 1 - j)
        (fun j hj => by have := mem_range.1 hj; omega)]
      field_simp
  | integ φ σ a e =>
    simp only [Tape.inUnits, hop, Op.inUnits]
    have := hs a; have := hs e
    rcases Nat.eq_zero_or_pos k with rfl | hk
    · have h1 : ∀ v : K, s a * (v / s a) = v := fun v => by field_simp
      simp [h1]
    · rw [ite_eq_right hk.ne', ite_eq_right hk.ne']; field_simp
  | pow φ r a =>
    simp only [Tape.inUnits, hop, Op.inUnits]
    have := hs a
    rcases Nat.eq_zero_or_pos k with rfl | hk
    · have h1 : ∀ v : K, s a * (v / s a) = v := fun v => by field_simp
      simp [h1]
    · rw [ite_eq_right hk.ne', ite_eq_right hk.ne']
      have : ∑ j ∈ range k, ((r + 1) * ((j + 1 : ℕ) : K) - k)
            * (R ^ (j + 1) * T.table u₀ (j + 1) a / s a)
            * (R ^ (k - 1 - j) * T.table u₀ (k - 1 - j) i / s i)
          = R ^ k / (s a * s i) * ∑ j ∈ range k, ((r + 1) * ((j + 1 : ℕ) : K) - k)
            * T.table u₀ (j + 1) a * T.table u₀ (k - 1 - j) i := by
        rw [mul_sum]
        refine sum_congr rfl fun j hj => ?_
        have hj := mem_range.1 hj
        rw [show R ^ k = R ^ (j + 1) * R ^ (k - 1 - j) by rw [← pow_add]; congr 1; omega]
        ring
      rw [this]
      by_cases h0 : T.table u₀ 0 a = 0
      · simp [h0]
      · by_cases hk0 : (k : K) = 0
        · simp [hk0]
        · field_simp
  | sqrt φ ω a =>
    simp only [Tape.inUnits, hop, Op.inUnits]
    have := hs a
    rcases Nat.eq_zero_or_pos k with rfl | hk
    · have h1 : ∀ v : K, s a * (v / s a) = v := fun v => by field_simp
      simp [h1]
    · rw [ite_eq_right hk.ne', ite_eq_right hk.ne',
        conv_units (k := k) (fun j => j + 1) (fun j => k - 1 - j)
        (fun j hj => by have := mem_range.1 hj; omega)]
      have h1 : (if Even k then R ^ (k / 2) * T.table u₀ (k / 2) i / s i
            * (R ^ (k / 2) * T.table u₀ (k / 2) i / s i) else 0)
          = R ^ k / (s i * s i) * if Even k then T.table u₀ (k / 2) i * T.table u₀ (k / 2) i
            else 0 := by
        split
        · next h =>
          obtain ⟨n, rfl⟩ := h
          rw [show (n + n) / 2 = n by omega, pow_add]; ring
        · ring
      rw [h1]
      by_cases h0 : T.table u₀ 0 i = 0
      · simp [h0]
      · by_cases h2 : (2 : K) = 0
        · simp [h2]
        · field_simp

/-- What `jet!` returns after multiplying the units back: `R^n / μ` times the
unscaled coefficient. -/
theorem Tape.jet_inUnits (T : Tape K m N d) (u₀ : Fin N → Fin d → K) {R : K} (hR : R ≠ 0)
    {s : Fin m → K} (hs : ∀ i, s i ≠ 0) {μ : Fin N → K} (hμ : ∀ c, μ c ≠ 0)
    (hu : ∀ i, (T.op i).UnitsOK s i) (c : Fin N) :
    C (μ c) * (T.inUnits R s μ).jet (initInUnits R μ u₀) c = rescale R (T.jet u₀ c) := by
  ext n
  have hx : (T.inUnits R s μ).table (initInUnits R μ u₀)
      = fun k i => R ^ k * T.table u₀ k i / s i := by
    funext k i; exact T.table_inUnits u₀ hR hs hμ hu k i
  rw [coeff_C_mul, coeff_rescale, Tape.jet, Tape.jet, coeff_mk, coeff_mk, hx]
  unfold Tape.stateCoeff
  have h2 := hμ c
  split
  · simp only [initInUnits]; field_simp
  · next h =>
    obtain ⟨k, rfl⟩ := Nat.exists_eq_add_of_le' (not_lt.1 h)
    have h1 := hs (T.out c)
    simp only [Tape.inUnits, Nat.add_sub_cancel]
    rw [pow_add]; field_simp

/-- The equation in the variable `t`, where the old variable is `R t`. -/
def Tape.inVariable (T : Tape K m N d) (R : K) : Tape K m N d :=
  T.inUnits R (fun _ => 1) (fun _ => 1)

/-- The initial data of the rescaled equation: `R^j u_j`. -/
def initInVariable (R : K) (u₀ : Fin N → Fin d → K) : Fin N → Fin d → K :=
  fun c j => R ^ (j : ℕ) * u₀ c j

/-- The jet in the scaled parameter `t` is the jet in `z - c` composed with
`z - c = R t`: `U_n = R^n u_n`. -/
theorem Tape.jet_inVariable (T : Tape K m N d) (u₀ : Fin N → Fin d → K) {R : K} (hR : R ≠ 0)
    (c : Fin N) :
    (T.inVariable R).jet (initInVariable R u₀) c = rescale R (T.jet u₀ c) := by
  have h := T.jet_inUnits u₀ hR (s := fun _ => 1) (μ := fun _ => 1) (by simp) (by simp)
    (fun i => by cases T.op i <;> simp [Op.UnitsOK]) c
  rw [map_one, one_mul] at h
  rw [← h]
  congr 1
  funext c j; simp [initInUnits, initInVariable]

/-- **Scale covariance.** Pull the equation back along `z = z'/λ` and multiply
the scale by `λ`: the result is the same tape. So the two jets come from the
same computation, not merely from equivalent ones. -/
theorem Tape.inVariable_covariant (T : Tape K m N d) {l R : K} (hl : l ≠ 0) (hR : R ≠ 0) :
    (T.inVariable l⁻¹).inVariable (l * R) = T.inVariable R := by
  have hop : ∀ i, ((T.op i).inUnits l⁻¹ (fun _ => 1) (fun _ : Fin N => 1) i).inUnits (l * R)
      (fun _ => 1) (fun _ => 1) i = (T.op i).inUnits R (fun _ => 1) (fun _ => 1) i := by
    intro i
    cases T.op i with
    | var p q => simp only [Op.inUnits, div_one]; congr 1; field_simp
    | state c j δ =>
      simp only [Op.inUnits, mul_one]; congr 1
      rw [mul_pow, inv_pow]; field_simp
    | _ => simp [Op.inUnits]
  unfold Tape.inVariable
  simp only [Tape.inUnits, Tape.mk.injEq, true_and]
  refine ⟨funext hop, ?_⟩
  funext c
  rw [mul_pow, inv_pow]; field_simp

/-- The initial data agree as well: the pulled back data are `λ^{-j} u_j`. -/
theorem initInVariable_covariant (u₀ : Fin N → Fin d → K) {l : K} (hl : l ≠ 0) (R : K) :
    initInVariable (l * R) (initInVariable l⁻¹ u₀) = initInVariable R u₀ := by
  funext c j
  simp only [initInVariable]
  rw [mul_pow, inv_pow]; field_simp

end PadeTaylor.Jets
