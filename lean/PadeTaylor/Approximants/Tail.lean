module

public import Mathlib.Analysis.SpecialFunctions.Pow.Real
public import Mathlib.Analysis.SpecificLimits.Basic
public import Mathlib.Tactic.Linarith
public import Mathlib.Tactic.FieldSimp

/-!
The tail rule of the kernels. The innovations `v k` of a jet have an envelope `2 ^ e k` with `e`
concave. The line through two levels `y i` and `y j` on either side of the centre of the window
lies above all levels of the window. If one innovation right of the centre touches the envelope,
the line lies above every later one, and the missing terms sum to at most a geometric series.
-/

namespace PadeTaylor.Approximants.Tail

/-- Slopes of `e` do not increase. -/
public def Concave (e : ℕ → ℝ) : Prop :=
  ∀ a b c : ℕ, a < b → b < c → (e c - e b) * (b - a : ℝ) ≤ (e b - e a) * (c - b : ℝ)

/-- The line through the levels at `i` and `j`. -/
public noncomputable def line (y : ℕ → ℝ) (i j k : ℕ) : ℝ :=
  y j + (y j - y i) / (j - i : ℝ) * (k - j : ℝ)

/-- The line above the window bounds the envelope at every order after a contact `c`. Of the
window only the contact itself has to lie below the line. -/
public theorem envelope_le_line {e y : ℕ → ℝ} (he : Concave e) {i j c k : ℕ} (hij : i < j)
    (hi : y i ≤ e i) (hic : i < c) (touch : y c = e c) (above : y c ≤ line y i j c)
    (hk : c < k) : e k ≤ line y i j k := by
  have h := he i c k hic hk
  have hij' : (0 : ℝ) < j - i := sub_pos.mpr (Nat.cast_lt.mpr hij)
  have hic' : (0 : ℝ) < c - i := sub_pos.mpr (Nat.cast_lt.mpr hic)
  have hck' : (0 : ℝ) < k - c := sub_pos.mpr (Nat.cast_lt.mpr hk)
  set β := (y j - y i) / (j - i : ℝ) with hβ
  have hi' : y i = y j + β * (i - j : ℝ) := by
    rw [hβ]; field_simp; ring
  have hc : e c ≤ y j + β * (c - j : ℝ) := by rw [← touch]; exact above
  have rise : e c - e i ≤ β * (c - i : ℝ) := by linarith
  have step : (e k - e c) * (c - i : ℝ) ≤ β * (k - c : ℝ) * (c - i : ℝ) := by
    calc (e k - e c) * (c - i : ℝ) ≤ (e c - e i) * (k - c : ℝ) := h
      _ ≤ β * (c - i : ℝ) * (k - c : ℝ) := mul_le_mul_of_nonneg_right rise hck'.le
      _ = β * (k - c : ℝ) * (c - i : ℝ) := by ring
  have last := le_of_mul_le_mul_right step hic'
  change e k ≤ y j + β * (k - j : ℝ)
  linarith

/-- The forecast `A` at the first missing order `N + 1` and the rate `ρ` of the line bound the
tail of the series at every depth `r` with `ρ r < 1`, as `errorprofile` evaluates it. -/
public theorem tail_le {v e y : ℕ → ℝ} (he : Concave e) {i j c N : ℕ} (hij : i < j)
    (hi : y i ≤ e i) (hic : i < c) (hcN : c ≤ N) (touch : y c = e c)
    (above : y c ≤ line y i j c) (hv : ∀ k, |v k| ≤ (2 : ℝ) ^ e k) {A ρ r : ℝ}
    (hA : A = (2 : ℝ) ^ line y i j (N + 1)) (hρ : ρ = (2 : ℝ) ^ ((y j - y i) / (j - i : ℝ)))
    (hr : 0 ≤ r) (small : ρ * r < 1) :
    Summable (fun l ↦ |v (N + 1 + l)| * r ^ (N + 1 + l)) ∧
      ∑' l, |v (N + 1 + l)| * r ^ (N + 1 + l) ≤ A * r ^ (N + 1) / (1 - ρ * r) := by
  have hρ0 : 0 ≤ ρ := hρ ▸ Real.rpow_nonneg (by norm_num) _
  have term (l : ℕ) : |v (N + 1 + l)| * r ^ (N + 1 + l) ≤ A * r ^ (N + 1) * (ρ * r) ^ l := by
    have h1 : |v (N + 1 + l)| ≤ A * ρ ^ l := by
      calc |v (N + 1 + l)| ≤ (2 : ℝ) ^ e (N + 1 + l) := hv _
        _ ≤ (2 : ℝ) ^ line y i j (N + 1 + l) :=
          Real.rpow_le_rpow_of_exponent_le (by norm_num)
            (envelope_le_line he hij hi hic touch above (by omega))
        _ = A * ρ ^ l := by
          rw [hA, hρ, ← Real.rpow_natCast, ← Real.rpow_mul (by norm_num),
            ← Real.rpow_add (by norm_num)]
          congr 1
          simp only [line]
          push_cast
          ring
    calc |v (N + 1 + l)| * r ^ (N + 1 + l) ≤ A * ρ ^ l * r ^ (N + 1 + l) :=
          mul_le_mul_of_nonneg_right h1 (pow_nonneg hr _)
      _ = A * r ^ (N + 1) * (ρ * r) ^ l := by rw [pow_add, mul_pow]; ring
  have geometric := (hasSum_geometric_of_lt_one (mul_nonneg hρ0 hr) small).mul_left
    (A * r ^ (N + 1))
  have summable : Summable (fun l ↦ |v (N + 1 + l)| * r ^ (N + 1 + l)) :=
    Summable.of_nonneg_of_le (fun l ↦ mul_nonneg (abs_nonneg _) (pow_nonneg hr _)) term
      geometric.summable
  refine ⟨summable, ?_⟩
  rw [div_eq_mul_inv, ← geometric.tsum_eq]
  exact summable.tsum_le_tsum term geometric.summable

end PadeTaylor.Approximants.Tail
