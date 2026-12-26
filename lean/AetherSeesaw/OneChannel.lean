import Mathlib

/-!
# The one-channel neutrino / hidden-fermion system

This file checks the mathematics of the sections "Effective Hamiltonian",
"Exact one-channel solution at all energies", the splitting and portal formulas of
"Three flavours", and "Beta decay: an exact sum rule" of the paper.

**Physics inputs (not derived here).** The Lagrangian and the field equations are assumptions.
For one channel of momentum `p` they say that `(ν, S)` evolves with the real symmetric matrix
`H = [[p, m], [m, (1+δ)p]]`, where `m` is the portal energy `m'` of the paper and `δ` is the
speed excess of the hidden fermion `S`. The matter potential `V` is zero except in
`effective_hamiltonian_with_potential`. Everything below is mathematics about `H`.
No statement here says that the theory describes nature.

Units: `ħ = c = 1`. The letter `m` never denotes a mass.
-/

namespace AetherSeesaw

noncomputable section

open Real Filter Topology

/-! ## Definitions -/

/-- Half of the branch splitting, `R = √(δ²p²/4 + m²)`. -/
def halfGap (δ p m : ℝ) : ℝ := √(δ ^ 2 * p ^ 2 / 4 + m ^ 2)

/-- The neutrino branch `E₋(p) = (1+δ/2)p - √(δ²p²/4 + m²)`, Eq. (exact). -/
def Eminus (δ p m : ℝ) : ℝ := (1 + δ / 2) * p - √(δ ^ 2 * p ^ 2 / 4 + m ^ 2)

/-- The second branch `E₊(p) = (1+δ/2)p + √(δ²p²/4 + m²)`, Eq. (exact). -/
def Eplus (δ p m : ℝ) : ℝ := (1 + δ / 2) * p + √(δ ^ 2 * p ^ 2 / 4 + m ^ 2)

/-- The one-channel Hamiltonian without matter, Eq. (H6), in the basis `(ν, S)`. -/
def H (δ p m : ℝ) : Matrix (Fin 2) (Fin 2) ℝ := !![p, m; m, (1 + δ) * p]

/-- The effective mass-squared `M² = -2m²/δ`, Eq. (Heff). -/
def Msq (δ m : ℝ) : ℝ := -(2 / δ) * m ^ 2

lemma Eminus_eq (δ p m : ℝ) : Eminus δ p m = (1 + δ / 2) * p - halfGap δ p m := rfl
lemma Eplus_eq (δ p m : ℝ) : Eplus δ p m = (1 + δ / 2) * p + halfGap δ p m := rfl

lemma halfGap_sq (δ p m : ℝ) : halfGap δ p m ^ 2 = δ ^ 2 * p ^ 2 / 4 + m ^ 2 :=
  Real.sq_sqrt (by positivity)

lemma halfGap_nonneg (δ p m : ℝ) : 0 ≤ halfGap δ p m := Real.sqrt_nonneg _

lemma halfGap_pos (δ p : ℝ) {m : ℝ} (hm : m ≠ 0) : 0 < halfGap δ p m :=
  Real.sqrt_pos.2 (by positivity)

lemma abs_le_halfGap (δ p m : ℝ) : |m| ≤ halfGap δ p m :=
  Real.abs_le_sqrt (by nlinarith [sq_nonneg (δ * p)])

lemma abs_detuning_le_halfGap (δ p m : ℝ) : |δ * p / 2| ≤ halfGap δ p m :=
  Real.abs_le_sqrt (by nlinarith [sq_nonneg m])

/-! ## Exact dispersion relation -/

/-- The dispersion polynomial factorises over the two branches. -/
theorem dispersion_factor (δ p m E : ℝ) :
    (E - p) * (E - (1 + δ) * p) - m ^ 2 = (E - Eminus δ p m) * (E - Eplus δ p m) := by
  rw [Eminus_eq, Eplus_eq]
  linear_combination halfGap_sq δ p m

/-- **Exact one-channel solution**, Eq. (exact): `(E-p)(E-(1+δ)p) = m²` holds exactly when `E`
is `E₋(p)` or `E₊(p)`. No restriction on `δ, p, m`. -/
theorem dispersion_iff (δ p m E : ℝ) :
    (E - p) * (E - (1 + δ) * p) = m ^ 2 ↔ E = Eminus δ p m ∨ E = Eplus δ p m := by
  rw [← sub_eq_zero, dispersion_factor, mul_eq_zero, sub_eq_zero, sub_eq_zero]

/-- The characteristic polynomial of `H` is `(X - E₋)(X - E₊)`. -/
theorem charpoly_H (δ p m : ℝ) :
    (H δ p m).charpoly = (Polynomial.X - Polynomial.C (Eminus δ p m)) *
      (Polynomial.X - Polynomial.C (Eplus δ p m)) := by
  have h1 : Eminus δ p m + Eplus δ p m = p + (1 + δ) * p := by
    rw [Eminus_eq, Eplus_eq]; ring
  have h2 : Eminus δ p m * Eplus δ p m = p * ((1 + δ) * p) - m * m := by
    rw [Eminus_eq, Eplus_eq]; linear_combination -halfGap_sq δ p m
  rw [Matrix.charpoly_fin_two, H, Matrix.trace_fin_two_of, Matrix.det_fin_two_of, ← h1, ← h2]
  simp only [Polynomial.C_add, Polynomial.C_mul]
  ring

/-- **The eigenvalues of `H` are exactly `E₋` and `E₊`** (Eq. (H6) with `V = 0`). -/
theorem spectrum_H (δ p m : ℝ) :
    spectrum ℝ (H δ p m) = {Eminus δ p m, Eplus δ p m} := by
  ext E
  rw [Matrix.mem_spectrum_iff_isRoot_charpoly, charpoly_H, Polynomial.IsRoot.def]
  simp [sub_eq_zero]

/-- Explicit eigenvectors: if `E` solves the dispersion relation, `(m, E - p)` satisfies
`H v = E v`. It is non-zero when `m ≠ 0`. -/
theorem H_mulVec_eigenvector {δ p m E : ℝ} (h : (E - p) * (E - (1 + δ) * p) = m ^ 2) :
    (H δ p m).mulVec ![m, E - p] = E • ![m, E - p] := by
  ext i
  fin_cases i
  · simp [H, Matrix.mulVec, dotProduct, Fin.sum_univ_two]; ring
  · simp [H, Matrix.mulVec, dotProduct, Fin.sum_univ_two]; linear_combination -h

/-- The two branches are at least `2|m|` apart (used in the relic-neutrino section). -/
theorem branch_splitting_ge (δ p m : ℝ) : 2 * |m| ≤ Eplus δ p m - Eminus δ p m := by
  rw [Eminus_eq, Eplus_eq]; linarith [abs_le_halfGap δ p m]

/-! ## High momentum: the effective Hamiltonian -/

/-- Core estimate: for detuning `x > 0`, `x/2 - √(x²/4+m²)` equals `-m²/x` up to an error
between `0` and `m⁴/x³`. -/
lemma detuned_branch_bound {x : ℝ} (hx : 0 < x) (m : ℝ) :
    0 ≤ x / 2 - √(x ^ 2 / 4 + m ^ 2) + m ^ 2 / x ∧
      x / 2 - √(x ^ 2 / 4 + m ^ 2) + m ^ 2 / x ≤ m ^ 4 / x ^ 3 := by
  set R := √(x ^ 2 / 4 + m ^ 2) with hR
  have hR2 : R ^ 2 = x ^ 2 / 4 + m ^ 2 := Real.sq_sqrt (by positivity)
  have hRx : x / 2 ≤ R := Real.le_sqrt_of_sq_le (by nlinarith [sq_nonneg m])
  have hm2 : m ^ 2 = (R - x / 2) * (R + x / 2) := by linear_combination -hR2
  have key : x / 2 - R + m ^ 2 / x = (R - x / 2) ^ 2 / x := by
    rw [hm2]; field_simp; ring
  rw [key]
  refine ⟨by positivity, ?_⟩
  have e : m ^ 4 / x ^ 3 = (R - x / 2) ^ 2 * (R + x / 2) ^ 2 / x ^ 3 := by
    rw [show m ^ 4 = (m ^ 2) ^ 2 by ring, hm2]; ring
  rw [e, div_le_div_iff₀ hx (by positivity)]
  have h1 : x ^ 2 ≤ (R + x / 2) ^ 2 := by nlinarith
  nlinarith [mul_le_mul_of_nonneg_left h1 (by positivity : 0 ≤ (R - x / 2) ^ 2 * x)]

/-- **Effective Hamiltonian with a two-sided error bound**, Eq. (Heff) with `V = 0`:
for `δ, p > 0`, `E₋ = p - m²/(δp)` up to an error between `0` and `m⁴/(δp)³`. -/
theorem Eminus_high_momentum {δ p : ℝ} (hδ : 0 < δ) (hp : 0 < p) (m : ℝ) :
    0 ≤ Eminus δ p m - (p - m ^ 2 / (δ * p)) ∧
      Eminus δ p m - (p - m ^ 2 / (δ * p)) ≤ m ^ 4 / (δ * p) ^ 3 := by
  have h := detuned_branch_bound (mul_pos hδ hp) m
  have e : Eminus δ p m - (p - m ^ 2 / (δ * p)) =
      δ * p / 2 - √((δ * p) ^ 2 / 4 + m ^ 2) + m ^ 2 / (δ * p) := by
    rw [Eminus, mul_pow]; ring
  rwa [e]

/-- The error relative to the `1/p` term is at most `θ² = m²/(δp)²`, as claimed in Eq. (theta). -/
theorem Eminus_relative_error {δ p : ℝ} (hδ : 0 < δ) (hp : 0 < p) (m : ℝ) :
    |Eminus δ p m - (p - m ^ 2 / (δ * p))| ≤ (m ^ 2 / (δ * p) ^ 2) * (m ^ 2 / (δ * p)) := by
  have h := Eminus_high_momentum hδ hp m
  rw [abs_of_nonneg h.1]
  refine h.2.trans (le_of_eq ?_)
  field_simp

/-- **Effective Hamiltonian including a constant potential** `V < δp`, Eq. (Heff). The equation
`(E-p-V)(E-(1+δ)p) = m²` has a solution within `m⁴/(δp-V)³ + m²|V|/(δp(δp-V))` of
`p + V - m²/(δp)`: the corrections are of relative size `θ²` and `V/(δp)`, as in the paper. -/
theorem effective_hamiltonian_with_potential {δ p V : ℝ} (hx : 0 < δ * p) (hV : V < δ * p)
    (m : ℝ) :
    ∃ E : ℝ, (E - p - V) * (E - (1 + δ) * p) = m ^ 2 ∧
      |E - (p + V - m ^ 2 / (δ * p))| ≤
        m ^ 4 / (δ * p - V) ^ 3 + m ^ 2 * |V| / (δ * p * (δ * p - V)) := by
  have hy : 0 < δ * p - V := by linarith
  set y := δ * p - V with hydef
  have hR2 : √(y ^ 2 / 4 + m ^ 2) ^ 2 = y ^ 2 / 4 + m ^ 2 := Real.sq_sqrt (by positivity)
  obtain ⟨h0, h1⟩ := detuned_branch_bound hy m
  refine ⟨p + V + (y / 2 - √(y ^ 2 / 4 + m ^ 2)), ?_, ?_⟩
  · have : δ * p = y + V := by rw [hydef]; ring
    linear_combination hR2 - (y / 2 - √(y ^ 2 / 4 + m ^ 2)) * this
  · have e : p + V + (y / 2 - √(y ^ 2 / 4 + m ^ 2)) - (p + V - m ^ 2 / (δ * p)) =
        (y / 2 - √(y ^ 2 / 4 + m ^ 2) + m ^ 2 / y) - m ^ 2 * V / (δ * p * y) := by
      have : m ^ 2 / y - m ^ 2 / (δ * p) = m ^ 2 * V / (δ * p * y) := by
        rw [div_sub_div _ _ hy.ne' hx.ne', mul_comm (δ * p) y]
        congr 1; rw [hydef]; ring
      linear_combination -this
    rw [e]
    refine (abs_sub _ _).trans (add_le_add ?_ (le_of_eq ?_))
    · rwa [abs_of_nonneg h0]
    · rw [abs_div, abs_mul, abs_of_nonneg (sq_nonneg m), abs_of_pos (mul_pos hx hy)]

/-- **The `1/p` law.** For `δ > 0`, `p (E₋(p) - p) → -m²/δ` as `p → ∞`. -/
theorem Eminus_inverse_p_law {δ : ℝ} (hδ : 0 < δ) (m : ℝ) :
    Tendsto (fun p => p * (Eminus δ p m - p)) atTop (𝓝 (-(m ^ 2 / δ))) := by
  have hz : Tendsto (fun p : ℝ => m ^ 4 / δ ^ 3 / p ^ 2) atTop (𝓝 0) :=
    tendsto_const_nhds.div_atTop (tendsto_pow_atTop two_ne_zero)
  have hup : Tendsto (fun p : ℝ => -(m ^ 2 / δ) + m ^ 4 / δ ^ 3 / p ^ 2) atTop
      (𝓝 (-(m ^ 2 / δ))) := by simpa using hz.const_add (-(m ^ 2 / δ))
  refine tendsto_of_tendsto_of_tendsto_of_le_of_le' tendsto_const_nhds hup ?_ ?_
  · filter_upwards [eventually_gt_atTop 0] with p hp
    have h := mul_nonneg hp.le (Eminus_high_momentum hδ hp m).1
    have e : p * (m ^ 2 / (δ * p)) = m ^ 2 / δ := by field_simp
    linarith [e]
  · filter_upwards [eventually_gt_atTop 0] with p hp
    have h := mul_le_mul_of_nonneg_left (Eminus_high_momentum hδ hp m).2 hp.le
    have e : p * (m ^ 2 / (δ * p)) = m ^ 2 / δ := by field_simp
    have e' : p * (m ^ 4 / (δ * p) ^ 3) = m ^ 4 / δ ^ 3 / p ^ 2 := by field_simp
    linarith [e, e']

/-- The corresponding law for a true mass-squared `M2` (of either sign):
`p (√(p² + M2) - p) → M2/2`. -/
theorem massive_inverse_p_law (M2 : ℝ) :
    Tendsto (fun p => p * (√(p ^ 2 + M2) - p)) atTop (𝓝 (M2 / 2)) := by
  have hz : Tendsto (fun p : ℝ => M2 / p ^ 2) atTop (𝓝 0) :=
    tendsto_const_nhds.div_atTop (tendsto_pow_atTop two_ne_zero)
  have hs : Tendsto (fun p : ℝ => √(1 + M2 / p ^ 2) + 1) atTop (𝓝 2) := by
    have := ((Real.continuous_sqrt.tendsto _).comp (hz.const_add 1)).add_const 1
    simpa [Function.comp_def, one_add_one_eq_two] using this
  refine ((tendsto_const_nhds (x := M2)).div hs two_ne_zero).congr' ?_
  filter_upwards [eventually_gt_atTop 0, hz.eventually (lt_mem_nhds (show (-1 : ℝ) < 0 by norm_num))]
    with p hp hlt
  have hR : √(1 + M2 / p ^ 2) ^ 2 = 1 + M2 / p ^ 2 := Real.sq_sqrt (by linarith)
  have e : √(p ^ 2 + M2) = p * √(1 + M2 / p ^ 2) := by
    rw [← Real.sqrt_sq hp.le, ← Real.sqrt_mul (sq_nonneg _), Real.sqrt_sq hp.le]
    congr 1; field_simp
  have hpos : 0 < √(1 + M2 / p ^ 2) + 1 := by positivity
  have hM : M2 = p ^ 2 * (√(1 + M2 / p ^ 2) ^ 2 - 1) := by rw [hR]; field_simp; ring
  rw [e, Pi.div_apply, div_eq_iff hpos.ne']
  linear_combination hM

/-- **Same `1/p` law as a mass-squared `M² = -2m²/δ`**, Eq. (Heff): the difference between
`E₋(p)` and `√(p² + M²)` vanishes faster than `1/p`. -/
theorem Eminus_matches_massive {δ : ℝ} (hδ : 0 < δ) (m : ℝ) :
    Tendsto (fun p => p * (Eminus δ p m - √(p ^ 2 + Msq δ m))) atTop (𝓝 0) := by
  have h := (Eminus_inverse_p_law hδ m).sub (massive_inverse_p_law (Msq δ m))
  have e : -(m ^ 2 / δ) - Msq δ m / 2 = 0 := by rw [Msq]; ring
  rw [e] at h
  exact h.congr fun p => by ring

/-- For `δ > 0` the effective mass-squared is never positive. -/
theorem Msq_nonpos {δ : ℝ} (hδ : 0 < δ) (m : ℝ) : Msq δ m ≤ 0 := by
  have : 0 ≤ 2 / δ * m ^ 2 := by positivity
  rw [Msq]; linarith

/-- The two expressions for the crossover scale agree, Eq. (pstar): `m/δ = √(|M²|/(2δ))`. -/
theorem pstar_eq {δ m : ℝ} (hδ : 0 < δ) (hm : 0 ≤ m) : m / δ = √(|Msq δ m| / (2 * δ)) := by
  have e : |Msq δ m| / (2 * δ) = (m / δ) ^ 2 := by
    rw [abs_of_nonpos (Msq_nonpos hδ m), Msq]; field_simp
  rw [e, Real.sqrt_sq (by positivity)]

/-! ## Low momentum, sign and ordering of the neutrino branch -/

/-- With no detuning, `δ = 0`, the neutrino branch is exactly `p - |m|`. This is the form
`e(q) = q - m'` used for `δ → 0` in the section on the stability of the preferred frame. -/
theorem Eminus_zero_detuning (p m : ℝ) : Eminus 0 p m = p - |m| := by
  rw [Eminus, show (0 : ℝ) ^ 2 * p ^ 2 / 4 + m ^ 2 = m ^ 2 by ring, Real.sqrt_sq_eq_abs]
  ring

/-- At fixed momentum the neutrino branch tends to `p - |m|` as `δ → 0`. -/
theorem Eminus_tendsto_zero_detuning (p m : ℝ) :
    Tendsto (fun δ => Eminus δ p m) (𝓝 0) (𝓝 (p - |m|)) := by
  have h : Continuous fun δ => Eminus δ p m := by unfold Eminus; fun_prop
  simpa only [Eminus_zero_detuning] using h.tendsto 0

/-- **Low-momentum regime** (table after Eq. (pstar)): for `m > 0`, `E₋ = (1+δ/2)p - m` up to an
error between `0` and `δ²p²/(8m)`, for every `δ` and `p`. -/
theorem Eminus_low_momentum (δ p : ℝ) {m : ℝ} (hm : 0 < m) :
    0 ≤ ((1 + δ / 2) * p - m) - Eminus δ p m ∧
      ((1 + δ / 2) * p - m) - Eminus δ p m ≤ δ ^ 2 * p ^ 2 / (8 * m) := by
  have h1 := (le_abs_self m).trans (abs_le_halfGap δ p m)
  have h2 := halfGap_sq δ p m
  rw [Eminus_eq]
  refine ⟨by linarith, ?_⟩
  rw [le_div_iff₀ (by positivity)]
  nlinarith

/-- **Fermi momentum**: for `δ > -1`, `p ≥ 0`, `m > 0`, the neutrino branch has negative energy
exactly when `p < p_F = m/√(1+δ)`. -/
theorem Eminus_neg_iff {δ p m : ℝ} (hδ : -1 < δ) (hp : 0 ≤ p) (hm : 0 < m) :
    Eminus δ p m < 0 ↔ p < m / √(1 + δ) := by
  have hc : 0 < 1 + δ := by linarith
  have h0 : 0 ≤ (1 + δ / 2) * p := mul_nonneg (by linarith) hp
  rw [lt_div_iff₀ (Real.sqrt_pos.2 hc), Eminus, sub_neg, Real.lt_sqrt h0,
    ← abs_of_nonneg (mul_nonneg hp (Real.sqrt_nonneg (1 + δ))), ← abs_of_pos hm, ← sq_lt_sq,
    mul_pow, mul_pow p, Real.sq_sqrt hc.le, sq_abs]
  constructor <;> intro h <;> nlinarith

/-- The negative energies never go below `-m`: for `δ ≥ -1`, `p ≥ 0`, `m ≥ 0`, `-m ≤ E₋(p)`. -/
theorem neg_le_Eminus {δ p m : ℝ} (hδ : -1 ≤ δ) (hp : 0 ≤ p) (hm : 0 ≤ m) :
    -m ≤ Eminus δ p m := by
  have : √(δ ^ 2 * p ^ 2 / 4 + m ^ 2) ≤ (1 + δ / 2) * p + m := by
    have h1 : 0 ≤ (1 + δ / 2) * p := mul_nonneg (by linarith) hp
    refine Real.sqrt_le_iff.2 ⟨by linarith, ?_⟩
    nlinarith [mul_nonneg h1 hm, mul_nonneg (by linarith : 0 ≤ 1 + δ) (sq_nonneg p)]
  rw [Eminus]; linarith

/-- The neutrino branch never lies above the light cone: `E₋(p) ≤ p` for all `δ, p, m`. -/
theorem Eminus_le (δ p m : ℝ) : Eminus δ p m ≤ p := by
  rw [Eminus_eq]
  linarith [(le_abs_self _).trans (abs_detuning_le_halfGap δ p m)]

/-- Equality `E₋(p) = p` holds exactly when the portal vanishes. This needs `δp ≥ 0`. -/
theorem Eminus_eq_iff {δ p m : ℝ} (h : 0 ≤ δ * p) : Eminus δ p m = p ↔ m = 0 := by
  have h2 := halfGap_sq δ p m
  constructor
  · intro he
    have hR : halfGap δ p m = δ * p / 2 := by rw [Eminus_eq] at he; linarith
    rw [hR] at h2
    exact pow_eq_zero_iff two_ne_zero |>.1 (by linarith : m ^ 2 = 0)
  · rintro rfl
    have : halfGap δ p 0 = δ * p / 2 := by
      rw [halfGap, show δ ^ 2 * p ^ 2 / 4 + (0 : ℝ) ^ 2 = (δ * p / 2) ^ 2 by ring,
        Real.sqrt_sq (by linarith)]
    rw [Eminus_eq, this]; ring

/-- The condition `δp ≥ 0` in `Eminus_eq_iff` is needed: for `δ = -1, p = 1, m = 0` the lower
branch is the hidden fermion, not the neutrino. -/
example : Eminus (-1) 1 0 ≠ 1 := by
  rw [Eminus, show ((-1 : ℝ) ^ 2 * 1 ^ 2 / 4 + 0 ^ 2) = (1 / 2) ^ 2 by norm_num,
    Real.sqrt_sq (by norm_num)]
  norm_num

/-! ## Exact survival probability -/

/-- The time-evolution matrix `exp(-i L H)`, with Mathlib's matrix exponential. -/
def evolution (δ p m L : ℝ) : Matrix (Fin 2) (Fin 2) ℂ :=
  NormedSpace.exp ((-(Complex.I * L)) • (H δ p m).map Complex.ofReal)

/-- The `ν → ν` amplitude is the spectral sum
`cos²θ e^{-iE₋L} + sin²θ e^{-iE₊L}` with `cos 2θ = δp/(2R)`. -/
theorem evolution_nu_nu (δ p L : ℝ) {m : ℝ} (hm : m ≠ 0) :
    evolution δ p m L 0 0 =
      ((1 + δ * p / (2 * halfGap δ p m)) / 2 : ℝ) * Complex.exp (-(Complex.I * L) * Eminus δ p m) +
      ((1 - δ * p / (2 * halfGap δ p m)) / 2 : ℝ) *
        Complex.exp (-(Complex.I * L) * Eplus δ p m) := by
  have hR := halfGap_pos δ p hm
  set R := halfGap δ p m with hRdef
  have hR2 : R ^ 2 = δ ^ 2 * p ^ 2 / 4 + m ^ 2 := halfGap_sq δ p m
  have hRc : (R : ℂ) ≠ 0 := by exact_mod_cast hR.ne'
  have hmc : (m : ℂ) ≠ 0 := by exact_mod_cast hm
  have hR2c : (R : ℂ) ^ 2 = δ ^ 2 * p ^ 2 / 4 + m ^ 2 := by exact_mod_cast hR2
  have hEm : (Eminus δ p m : ℂ) = (1 + δ / 2) * p - R := by rw [Eminus_eq]; push_cast; ring
  have hEp : (Eplus δ p m : ℂ) = (1 + δ / 2) * p + R := by rw [Eplus_eq]; push_cast; ring
  set k : ℂ := -(Complex.I * L)
  let W : Matrix (Fin 2) (Fin 2) ℂ := !![(m : ℂ), m; δ * p / 2 - R, δ * p / 2 + R]
  have hdet : W.det = 2 * m * R := by simp [W, Matrix.det_fin_two_of]; ring
  have hU : IsUnit W := by
    rw [Matrix.isUnit_iff_isUnit_det, hdet]
    exact (mul_ne_zero (mul_ne_zero two_ne_zero hmc) hRc).isUnit
  have hUd : IsUnit W.det := (Matrix.isUnit_iff_isUnit_det _).1 hU
  have hAW : (k • (H δ p m).map Complex.ofReal) * W =
      W * Matrix.diagonal ![k * Eminus δ p m, k * Eplus δ p m] := by
    rw [hEm, hEp]
    ext i j
    fin_cases i <;> fin_cases j <;>
      simp [W, H, Matrix.mul_apply, Fin.sum_univ_two, Matrix.diagonal]
    · ring
    · ring
    · linear_combination -k * hR2c
    · linear_combination -k * hR2c
  have hA : k • (H δ p m).map Complex.ofReal =
      W * Matrix.diagonal ![k * Eminus δ p m, k * Eplus δ p m] * W⁻¹ := by
    rw [← hAW, Matrix.mul_assoc, Matrix.mul_nonsing_inv _ hUd, Matrix.mul_one]
  have hexp : evolution δ p m L * W = W * Matrix.diagonal
      ![Complex.exp (k * Eminus δ p m), Complex.exp (k * Eplus δ p m)] := by
    rw [evolution, hA, Matrix.exp_conj _ _ hU, Matrix.exp_diagonal, Matrix.mul_assoc,
      Matrix.nonsing_inv_mul _ hUd, Matrix.mul_one]
    congr 2
    ext i
    fin_cases i <;> simp [Pi.coe_exp, Complex.exp_eq_exp_ℂ]
  have h0 := congrFun (congrFun hexp 0) 0
  have h1 := congrFun (congrFun hexp 0) 1
  simp [W, Matrix.mul_apply, Fin.sum_univ_two, Matrix.diagonal] at h0 h1
  push_cast
  have h2 : (2 * m * R : ℂ) ≠ 0 := mul_ne_zero (mul_ne_zero two_ne_zero hmc) hRc
  refine mul_left_cancel₀ h2 ?_
  field_simp
  refine mul_left_cancel₀ hmc ?_
  linear_combination 2 * (δ * p / 2 + R) * h0 - 2 * (δ * p / 2 - R) * h1

/-- **Exact one-channel survival probability at any energy**:
`|⟨ν| exp(-iHL) |ν⟩|² = 1 - 4m²/(δ²p²+4m²) · sin²((L/2)√(δ²p²+4m²))`.
The amplitude is the `(ν,ν)` entry of the matrix exponential. No restriction on the parameters
(at `p = m = 0` Lean's `0/0 = 0` gives the correct value `1`). -/
theorem survival_probability (δ p m L : ℝ) :
    ‖evolution δ p m L 0 0‖ ^ 2 =
      1 - 4 * m ^ 2 / (δ ^ 2 * p ^ 2 + 4 * m ^ 2) *
        Real.sin (L / 2 * √(δ ^ 2 * p ^ 2 + 4 * m ^ 2)) ^ 2 := by
  rcases eq_or_ne m 0 with rfl | hm
  · have hd : (-(Complex.I * L)) • (H δ p 0).map Complex.ofReal =
        Matrix.diagonal ![-(Complex.I * L) * p, -(Complex.I * L) * ((1 + δ) * p)] := by
      ext i j
      fin_cases i <;> fin_cases j <;> simp [H, Matrix.diagonal]
    have h : evolution δ p 0 L 0 0 = Complex.exp ((-(L * p) : ℝ) * Complex.I) := by
      rw [evolution, hd, Matrix.exp_diagonal, Matrix.diagonal_apply_eq, Pi.coe_exp,
        Complex.exp_eq_exp_ℂ]
      congr 1
      push_cast
      simp
      ring
    rw [h, Complex.norm_exp_ofReal_mul_I]
    simp
  · have hR := halfGap_pos δ p hm
    have hR2 := halfGap_sq δ p m
    have hs : √(δ ^ 2 * p ^ 2 + 4 * m ^ 2) = 2 * halfGap δ p m := by
      rw [show δ ^ 2 * p ^ 2 + 4 * m ^ 2 = (2 * halfGap δ p m) ^ 2 by
        rw [mul_pow, hR2]; ring, Real.sqrt_sq (by linarith)]
    have hden : δ ^ 2 * p ^ 2 + 4 * m ^ 2 = 4 * halfGap δ p m ^ 2 := by rw [hR2]; ring
    have hEm := Eminus_eq δ p m
    have hEp := Eplus_eq δ p m
    rw [hs, hden, evolution_nu_nu δ p L hm]
    set R := halfGap δ p m
    set a := δ * p / (2 * R) with ha
    have ha2 : 4 * m ^ 2 / (4 * R ^ 2) = 1 - a ^ 2 := by
      rw [ha]; field_simp; linear_combination -4 * hR2
    set f := L * ((1 + δ / 2) * p)
    set g := L * R with hg
    have e1 : Complex.exp (-(Complex.I * L) * Eminus δ p m) =
        Complex.exp ((g - f : ℝ) * Complex.I) := by
      rw [hEm]; congr 1; simp only [f, g]; push_cast; ring
    have e2 : Complex.exp (-(Complex.I * L) * Eplus δ p m) =
        Complex.exp ((-g - f : ℝ) * Complex.I) := by
      rw [hEp]; congr 1; simp only [f, g]; push_cast; ring
    rw [e1, e2, ha2, show L / 2 * (2 * R) = g by rw [hg]; ring, ← Complex.normSq_eq_norm_sq,
      Complex.normSq_apply]
    simp only [Complex.add_re, Complex.add_im, Complex.re_ofReal_mul, Complex.im_ofReal_mul,
      Complex.exp_ofReal_mul_I_re, Complex.exp_ofReal_mul_I_im]
    have c1 : Real.cos (g - f) = Real.cos g * Real.cos f + Real.sin g * Real.sin f :=
      Real.cos_sub g f
    have c2 : Real.sin (g - f) = Real.sin g * Real.cos f - Real.cos g * Real.sin f :=
      Real.sin_sub g f
    have c3 : Real.cos (-g - f) = Real.cos g * Real.cos f - Real.sin g * Real.sin f := by
      rw [Real.cos_sub, Real.cos_neg, Real.sin_neg]; ring
    have c4 : Real.sin (-g - f) = -Real.sin g * Real.cos f - Real.cos g * Real.sin f := by
      rw [Real.sin_sub, Real.cos_neg, Real.sin_neg]
    rw [c1, c2, c3, c4]
    have hf := Real.sin_sq_add_cos_sq f
    have hg1 := Real.sin_sq_add_cos_sq g
    linear_combination (Real.cos g ^ 2 + a ^ 2 * Real.sin g ^ 2) * hf + hg1

/-- **Low-energy phase** (table after Eq. (pstar)): at `p = 0` the survival probability is
`cos²(mL)`, i.e. maximal mixing with the energy-independent phase `2mL`. -/
theorem survival_probability_zero_momentum (δ L : ℝ) {m : ℝ} (hm : 0 < m) :
    ‖evolution δ 0 m L 0 0‖ ^ 2 = Real.cos (m * L) ^ 2 := by
  rw [survival_probability, show δ ^ 2 * 0 ^ 2 + 4 * m ^ 2 = (2 * m) ^ 2 by ring,
    Real.sqrt_sq (by linarith), show L / 2 * (2 * m) = m * L by ring, Real.cos_sq',
    show 4 * m ^ 2 / (2 * m) ^ 2 = 1 by field_simp; norm_num, one_mul]

/-! ## Splittings and the portal couplings -/

/-- **Splitting formula**, Eq. (split): `M_i² - M_j² = (2/δ)(m_j² - m_i²)`. -/
theorem splitting (δ mi mj : ℝ) : Msq δ mi - Msq δ mj = 2 / δ * (mj ^ 2 - mi ^ 2) := by
  rw [Msq, Msq]; ring

/-- The ordering is inverted: for `δ > 0` the more weakly coupled channel has the larger `M²`. -/
theorem Msq_lt_iff {δ mi mj : ℝ} (hδ : 0 < δ) : Msq δ mi < Msq δ mj ↔ mj ^ 2 < mi ^ 2 := by
  rw [← sub_neg, splitting, ← sub_neg (a := mj ^ 2)]
  have h2 : 0 < 2 / δ := by positivity
  exact ⟨fun h => neg_of_mul_neg_right h h2.le, fun h => mul_neg_of_pos_of_neg h2 h⟩

/-- The leading-order energy difference of two channels is the standard `Δm²/(2p)`. -/
theorem effective_energy_difference (δ p mi mj : ℝ) :
    (p - mi ^ 2 / (δ * p)) - (p - mj ^ 2 / (δ * p)) = (Msq δ mi - Msq δ mj) / (2 * p) := by
  rw [Msq, Msq]; ring

/-- `Δm²_max` for normal ordering, Eq. (portal). -/
def dmaxNormal (D21 D31 : ℝ) : Fin 3 → ℝ := ![D31, D31 - D21, 0]

/-- `Δm²_max` for inverted ordering, Eq. (portal). -/
def dmaxInverted (D21 D31 : ℝ) : Fin 3 → ℝ := ![D21, 0, |D31| + D21]

/-- The portal energies `m'_i = √((δ/2)(μ₀² + Δm²_max,i))`, Eq. (portal); `mu2` is `μ₀²`. -/
def portal (δ mu2 : ℝ) (d : Fin 3 → ℝ) (i : Fin 3) : ℝ := √(δ / 2 * (mu2 + d i))

/-- **Normal ordering**: if `δ > 0`, `μ₀² ≥ 0`, `0 ≤ Δm²₂₁ ≤ Δm²₃₁`, the portal choice is real
(the square root is of a non-negative number) and reproduces both given splittings. -/
theorem portal_normal {δ mu2 D21 D31 : ℝ} (hδ : 0 < δ) (hmu : 0 ≤ mu2) (h21 : 0 ≤ D21)
    (h31 : D21 ≤ D31) :
    let m := portal δ mu2 (dmaxNormal D21 D31)
    (∀ i, m i ^ 2 = δ / 2 * (mu2 + dmaxNormal D21 D31 i)) ∧
      Msq δ (m 1) - Msq δ (m 0) = D21 ∧ Msq δ (m 2) - Msq δ (m 0) = D31 := by
  intro m
  have hsq : ∀ i, m i ^ 2 = δ / 2 * (mu2 + dmaxNormal D21 D31 i) := by
    intro i
    refine Real.sq_sqrt (mul_nonneg (by positivity) ?_)
    fin_cases i <;> simp [dmaxNormal] <;> linarith
  refine ⟨hsq, ?_, ?_⟩ <;> rw [splitting, hsq, hsq] <;> simp [dmaxNormal] <;> field_simp <;> ring

/-- The hypotheses hold for the paper's inputs: `δ = 1/100`, `Δm²₂₁ = 7.388e-5 eV²`,
`Δm²₃₁ = 2.509e-3 eV²`, and `μ₀² = 1/10 eV²` as in benchmark B. -/
example : let m := portal (1 / 100) (1 / 10) (dmaxNormal 7.388e-5 2.509e-3)
    Msq (1 / 100) (m 1) - Msq (1 / 100) (m 0) = 7.388e-5 ∧
      Msq (1 / 100) (m 2) - Msq (1 / 100) (m 0) = 2.509e-3 :=
  (portal_normal (by norm_num) (by norm_num) (by norm_num) (by norm_num)).2

/-- **Inverted ordering**: if `δ > 0`, `μ₀² ≥ 0`, `Δm²₂₁ ≥ 0` and `Δm²₃₁ ≤ 0`, the portal choice
is real and reproduces both given splittings, including the sign of `Δm²₃₁`. -/
theorem portal_inverted {δ mu2 D21 D31 : ℝ} (hδ : 0 < δ) (hmu : 0 ≤ mu2) (h21 : 0 ≤ D21)
    (h31 : D31 ≤ 0) :
    let m := portal δ mu2 (dmaxInverted D21 D31)
    (∀ i, m i ^ 2 = δ / 2 * (mu2 + dmaxInverted D21 D31 i)) ∧
      Msq δ (m 1) - Msq δ (m 0) = D21 ∧ Msq δ (m 2) - Msq δ (m 0) = D31 := by
  intro m
  have hsq : ∀ i, m i ^ 2 = δ / 2 * (mu2 + dmaxInverted D21 D31 i) := by
    intro i
    refine Real.sq_sqrt (mul_nonneg (by positivity) ?_)
    fin_cases i <;> simp [dmaxInverted] <;> positivity
  refine ⟨hsq, ?_, ?_⟩ <;> rw [splitting, hsq, hsq] <;>
    simp [dmaxInverted, abs_of_nonpos h31] <;> field_simp <;> ring

/-- **The portal is the general solution**: any couplings with the splittings of a pattern `d`
that vanishes at some index `k` have the form `m_i² = (δ/2)(μ₀² + d_i)` with `μ₀² ≥ 0`. Both
patterns above qualify (`k = 2` for normal, `k = 1` for inverted ordering). -/
theorem portal_unique {δ : ℝ} (hδ : 0 < δ) (d m : Fin 3 → ℝ) (k : Fin 3) (hk : d k = 0)
    (h : ∀ i j, Msq δ (m i) - Msq δ (m j) = d j - d i) :
    ∃ mu2, 0 ≤ mu2 ∧ ∀ i, m i ^ 2 = δ / 2 * (mu2 + d i) := by
  refine ⟨2 / δ * m k ^ 2, by positivity, fun i => ?_⟩
  have := h i k
  rw [splitting, hk] at this
  field_simp at this ⊢
  linarith

/-- With `μ₀² = 0` one channel decouples in either ordering, so two `S` fields suffice. -/
theorem portal_zero_offset (δ D21 D31 : ℝ) :
    portal δ 0 (dmaxNormal D21 D31) 2 = 0 ∧ portal δ 0 (dmaxInverted D21 D31) 1 = 0 := by
  simp [portal, dmaxNormal, dmaxInverted]

/-! ## Beta decay: the exact density of states

Here `c = 1 + δ > 0`. -/

/-- The square root of the discriminant, `S = √(E²δ² + 4(1+δ)m²) = c (p₂ - p₁)`. -/
def rootDisc (δ m E : ℝ) : ℝ := √(E ^ 2 * δ ^ 2 + 4 * (1 + δ) * m ^ 2)

/-- The smaller root `p₁` of `D(p) = (E-p)(E-cp) - m²`. -/
def pOne (δ m E : ℝ) : ℝ := (E * (2 + δ) - rootDisc δ m E) / (2 * (1 + δ))

/-- The larger root `p₂` of `D(p) = (E-p)(E-cp) - m²`. -/
def pTwo (δ m E : ℝ) : ℝ := (E * (2 + δ) + rootDisc δ m E) / (2 * (1 + δ))

/-- The derivative `D'(p) = 2cp - E(1+c)` of the dispersion polynomial in `p`. -/
def Dprime (δ E p : ℝ) : ℝ := 2 * (1 + δ) * p - E * (2 + δ)

/-- `Dprime` really is the `p`-derivative of `D(p) = (E-p)(E-(1+δ)p) - m²`. -/
theorem hasDerivAt_dispersion (δ m E p : ℝ) :
    HasDerivAt (fun p => (E - p) * (E - (1 + δ) * p) - m ^ 2) (Dprime δ E p) p := by
  have h1 : HasDerivAt (fun p : ℝ => E - p) (-1) p := (hasDerivAt_id p).const_sub E
  have h2 : HasDerivAt (fun p : ℝ => E - (1 + δ) * p) (-((1 + δ) * 1)) p :=
    ((hasDerivAt_id p).const_mul (1 + δ)).const_sub E
  convert (h1.mul h2).sub_const (m ^ 2) using 1
  rw [Dprime]; ring

section Roots

variable {δ m : ℝ}

lemma rootDisc_sq (hδ : -1 < δ) (m E : ℝ) :
    rootDisc δ m E ^ 2 = E ^ 2 * δ ^ 2 + 4 * (1 + δ) * m ^ 2 := by
  have : 0 < 1 + δ := by linarith
  exact Real.sq_sqrt (by positivity)

lemma rootDisc_pos (hδ : -1 < δ) (hm : 0 < m) (E : ℝ) : 0 < rootDisc δ m E := by
  have : 0 < 1 + δ := by linarith
  exact Real.sqrt_pos.2 (by positivity)

lemma abs_lt_rootDisc (hδ : -1 < δ) (hm : 0 < m) (E : ℝ) : |E * δ| < rootDisc δ m E := by
  have : 0 < 1 + δ := by linarith
  refine Real.lt_sqrt_of_sq_lt ?_
  rw [sq_abs, mul_pow]
  have : 0 < 4 * (1 + δ) * m ^ 2 := by positivity
  linarith

/-- The dispersion polynomial factorises over `p₁` and `p₂`. -/
theorem dispersion_factor_p (hδ : -1 < δ) (m E p : ℝ) :
    (E - p) * (E - (1 + δ) * p) - m ^ 2 = (1 + δ) * (p - pOne δ m E) * (p - pTwo δ m E) := by
  have hc : (1 + δ) ≠ 0 := by linarith
  rw [pOne, pTwo]
  field_simp
  linear_combination rootDisc_sq hδ m E

/-- **Existence, uniqueness and ordering of the two roots**: for `δ > -1`, `m > 0` and every
real `E`, the solutions `p` of `(E-p)(E-cp) = m²` are exactly `p₁ < p₂`. -/
theorem momentum_roots (hδ : -1 < δ) (hm : 0 < m) (E : ℝ) :
    (∀ p, (E - p) * (E - (1 + δ) * p) = m ^ 2 ↔ p = pOne δ m E ∨ p = pTwo δ m E) ∧
      pOne δ m E < pTwo δ m E := by
  have hc : 0 < 1 + δ := by linarith
  constructor
  · intro p
    rw [← sub_eq_zero, dispersion_factor_p hδ, mul_eq_zero, mul_eq_zero, sub_eq_zero, sub_eq_zero]
    simp [hc.ne']
  · rw [pOne, pTwo]
    have := rootDisc_pos hδ hm E
    gcongr
    linarith

/-- Sum, product and `D'` at the roots, as listed before Eq. (dos). -/
theorem root_relations (hδ : -1 < δ) (m E : ℝ) :
    pOne δ m E + pTwo δ m E = E * (1 + (1 + δ)) / (1 + δ) ∧
    pOne δ m E * pTwo δ m E = (E ^ 2 - m ^ 2) / (1 + δ) ∧
    Dprime δ E (pTwo δ m E) = (1 + δ) * (pTwo δ m E - pOne δ m E) ∧
    Dprime δ E (pOne δ m E) = -((1 + δ) * (pTwo δ m E - pOne δ m E)) := by
  have hc : (1 + δ) ≠ 0 := by linarith
  refine ⟨?_, ?_, ?_, ?_⟩
  · rw [pOne, pTwo]; field_simp; ring
  · rw [pOne, pTwo]; field_simp; linear_combination -rootDisc_sq hδ m E
  · rw [Dprime, pOne, pTwo]; field_simp; ring
  · rw [Dprime, pOne, pTwo]; field_simp; ring

/-- `D'(p₂) = S` and `D'(p₁) = -S`. -/
lemma Dprime_roots (hδ : -1 < δ) (m E : ℝ) :
    Dprime δ E (pTwo δ m E) = rootDisc δ m E ∧ Dprime δ E (pOne δ m E) = -rootDisc δ m E := by
  have hc : (1 + δ) ≠ 0 := by linarith
  constructor
  · rw [Dprime, pTwo]; field_simp; ring
  · rw [Dprime, pOne]; field_simp; ring

/-- **The signs used in the paper**: `E - c p₁ > 0` and `E - c p₂ < 0`, for every real `E`. -/
theorem root_signs (hδ : -1 < δ) (hm : 0 < m) (E : ℝ) :
    0 < E - (1 + δ) * pOne δ m E ∧ E - (1 + δ) * pTwo δ m E < 0 := by
  have hc : (1 + δ) ≠ 0 := by linarith
  have h := abs_lt.1 (abs_lt_rootDisc hδ hm E)
  have e1 : (1 + δ) * pOne δ m E = (E * (2 + δ) - rootDisc δ m E) / 2 := by
    rw [pOne]; field_simp
  have e2 : (1 + δ) * pTwo δ m E = (E * (2 + δ) + rootDisc δ m E) / 2 := by
    rw [pTwo]; field_simp
  rw [e1, e2]
  constructor <;> linarith [h.1, h.2]

/-- **Both roots are physical momenta exactly above threshold**: `p₁ > 0 ↔ E > m`. -/
theorem pOne_pos_iff (hδ : -1 < δ) (hm : 0 < m) (E : ℝ) : 0 < pOne δ m E ↔ m < E := by
  have hc : 0 < 1 + δ := by linarith
  have h2 : 0 < 2 + δ := by linarith
  have hS := rootDisc_sq hδ m E
  have hS0 := rootDisc_pos hδ hm E
  rw [pOne, div_pos_iff_of_pos_right (by positivity), sub_pos]
  have key : (E * (2 + δ)) ^ 2 - rootDisc δ m E ^ 2 = 4 * (1 + δ) * (E ^ 2 - m ^ 2) := by
    rw [hS]; ring
  constructor
  · intro h
    have hE : 0 < E := by
      by_contra h'
      push Not at h'
      nlinarith
    have : 0 < 4 * (1 + δ) * (E ^ 2 - m ^ 2) := by rw [← key]; nlinarith
    have : 0 < E ^ 2 - m ^ 2 := pos_of_mul_pos_right this (by positivity)
    nlinarith
  · intro h
    have hE : 0 < E * (2 + δ) := mul_pos (by linarith) h2
    have : 0 < 4 * (1 + δ) * (E ^ 2 - m ^ 2) := mul_pos (by positivity) (by nlinarith)
    exact lt_of_pow_lt_pow_left₀ 2 hE.le (by linarith)

/-- Below threshold, `|E| < m`, the roots have opposite signs: `p₁ < 0 < p₂`. -/
theorem roots_below_threshold (hδ : -1 < δ) (hm : 0 < m) {E : ℝ} (hE : |E| < m) :
    pOne δ m E < 0 ∧ 0 < pTwo δ m E := by
  have hc : 0 < 1 + δ := by linarith
  have hprod := (root_relations hδ m E).2.1
  have hlt := (momentum_roots hδ hm E).2
  have hneg : pOne δ m E * pTwo δ m E < 0 := by
    rw [hprod]
    refine div_neg_of_neg_of_pos ?_ hc
    have := sq_lt_sq' (abs_lt.1 hE).1 (abs_lt.1 hE).2
    linarith
  rcases mul_neg_iff.1 hneg with h | h
  · linarith [h.1, h.2]
  · exact h

/-- The algebraic core of Eq. (dos): `p₁²(E-cp₁) - p₂²(E-cp₂) = S (E² + m²/c)`. -/
lemma sum_rule_core (hδ : -1 < δ) (m E : ℝ) :
    pOne δ m E ^ 2 * (E - (1 + δ) * pOne δ m E) - pTwo δ m E ^ 2 * (E - (1 + δ) * pTwo δ m E) =
      rootDisc δ m E * (E ^ 2 + m ^ 2 / (1 + δ)) := by
  have hc : (1 + δ) ≠ 0 := by linarith
  rw [pOne, pTwo]
  field_simp
  linear_combination 2 * rootDisc δ m E * rootDisc_sq hδ m E

/-- **Exact density-of-states sum rule**, Eq. (dos): with the two roots `p₁ < p₂`,
`p₁²|(E-cp₁)/D'(p₁)| + p₂²|(E-cp₂)/D'(p₂)| = E² + m²/(1+δ)` with no higher-order correction.
The algebraic identity holds for every real `E`; it is the density of states on `0 ≤ p < ∞` only
for `E > m`, where both roots are positive (`pOne_pos_iff`, `hasDerivAt_stateCount`). -/
theorem beta_density_of_states (hδ : -1 < δ) (hm : 0 < m) (E : ℝ) :
    pOne δ m E ^ 2 * |(E - (1 + δ) * pOne δ m E) / Dprime δ E (pOne δ m E)| +
      pTwo δ m E ^ 2 * |(E - (1 + δ) * pTwo δ m E) / Dprime δ E (pTwo δ m E)| =
      E ^ 2 + m ^ 2 / (1 + δ) := by
  have hS := rootDisc_pos hδ hm E
  obtain ⟨h1, h2⟩ := root_signs hδ hm E
  obtain ⟨d2, d1⟩ := Dprime_roots hδ m E
  rw [d1, d2, abs_div, abs_div, abs_neg, abs_of_pos hS, abs_of_pos h1, abs_of_neg h2,
    ← mul_div_assoc, ← mul_div_assoc, ← add_div, div_eq_iff hS.ne']
  linear_combination sum_rule_core hδ m E

/-! ### Where the two terms come from

The paper starts from `ρ(E) = ∫₀^∞ p² dp Σ_± cos²θ_± δ(E - E_±(p))`. To avoid the delta function
we count states: `stateCount E` is the `ν`-weighted number of states with `E_±(p) ≤ E`, and
`ρ(E)` is its derivative. -/

/-- The `ν` fraction `cos²θ` of an eigenvector of `H` with energy `E`; see `nuWeight_spec`. -/
def nuWeight (δ m p E : ℝ) : ℝ :=
  (E - (1 + δ) * p) ^ 2 / ((E - (1 + δ) * p) ^ 2 + m ^ 2)

/-- `nuWeight` is the squared `ν` component of every normalised eigenvector. -/
theorem nuWeight_spec {p E : ℝ} (hm : 0 < m) {v : Fin 2 → ℝ} (hv : v ≠ 0)
    (h : (H δ p m).mulVec v = E • v) :
    v 0 ^ 2 / (v 0 ^ 2 + v 1 ^ 2) = nuWeight δ m p E := by
  have h1 := congrFun h 1
  simp [H, Matrix.mulVec, dotProduct, Fin.sum_univ_two] at h1
  have h0 : v 0 = (E - (1 + δ) * p) * v 1 / m := by
    field_simp; linarith
  have hv1 : v 1 ≠ 0 := by
    intro hz
    refine hv (funext fun i => ?_)
    fin_cases i
    · simp [h0, hz]
    · simp [hz]
  rw [nuWeight, h0]
  field_simp

/-- The `ν` fractions of the two branches are `(1 ± δp/(2R))/2`. -/
lemma nuWeight_branches (hm : 0 < m) (δ p : ℝ) :
    nuWeight δ m p (Eminus δ p m) = (1 + δ * p / (2 * halfGap δ p m)) / 2 ∧
      nuWeight δ m p (Eplus δ p m) = (1 - δ * p / (2 * halfGap δ p m)) / 2 := by
  have hR := halfGap_pos δ p hm.ne'
  have hR2 := halfGap_sq δ p m
  have hd : ∀ x : ℝ, x ^ 2 + m ^ 2 ≠ 0 := fun x => by positivity
  constructor
  · rw [nuWeight, div_eq_iff (hd _), Eminus_eq]
    field_simp
    linear_combination (8 * halfGap δ p m + 4 * δ * p) * hR2
  · rw [nuWeight, div_eq_iff (hd _), Eplus_eq]
    field_simp
    linear_combination (8 * halfGap δ p m - 4 * δ * p) * hR2

/-- **Mixing angle**, Eq. (exact): with `tan 2θ = 2m/(δp)`, the neutrino branch has `ν` fraction
`cos²θ` and the other branch `sin²θ`. -/
theorem mixing_angle {p : ℝ} (hm : 0 < m) (hx : 0 < δ * p) :
    let θ := Real.arctan (2 * m / (δ * p)) / 2
    Real.tan (2 * θ) = 2 * m / (δ * p) ∧
      nuWeight δ m p (Eminus δ p m) = Real.cos θ ^ 2 ∧
      nuWeight δ m p (Eplus δ p m) = Real.sin θ ^ 2 := by
  intro θ
  have h2 : 2 * θ = Real.arctan (2 * m / (δ * p)) := by simp only [θ]; ring
  have hR := halfGap_pos δ p hm.ne'
  have hδ0 : δ ≠ 0 := left_ne_zero_of_mul hx.ne'
  have hp0 : p ≠ 0 := right_ne_zero_of_mul hx.ne'
  have hs : √(1 + (2 * m / (δ * p)) ^ 2) = 2 * halfGap δ p m / (δ * p) := by
    rw [show 1 + (2 * m / (δ * p)) ^ 2 = (2 * halfGap δ p m / (δ * p)) ^ 2 by
      rw [div_pow, div_pow, mul_pow 2 (halfGap δ p m), halfGap_sq]; field_simp; ring,
      Real.sqrt_sq (by positivity)]
  have hc : Real.cos (2 * θ) = δ * p / (2 * halfGap δ p m) := by
    rw [h2, Real.cos_arctan, hs, one_div_div]
  obtain ⟨w1, w2⟩ := nuWeight_branches hm δ p
  refine ⟨by rw [h2, Real.tan_arctan], ?_, ?_⟩
  · rw [w1, ← hc, Real.cos_two_mul]; ring
  · rw [w2, ← hc, Real.cos_two_mul, Real.sin_sq]; ring

/-- On the dispersion curve, `cos²θ · ((E-p)+(E-cp)) = E - cp`. -/
lemma nuWeight_mul {p E : ℝ} (hm : 0 < m) (h : (E - p) * (E - (1 + δ) * p) = m ^ 2) :
    nuWeight δ m p E * (2 * E - (2 + δ) * p) = E - (1 + δ) * p := by
  have hd : (E - (1 + δ) * p) ^ 2 + m ^ 2 ≠ 0 := by positivity
  rw [nuWeight, div_mul_eq_mul_div, div_eq_iff hd, ← h]
  ring

lemma halfGap_sub_le (δ p q m : ℝ) : halfGap δ p m - halfGap δ q m ≤ |δ / 2| * |p - q| := by
  rw [← abs_mul, sub_le_iff_le_add]
  refine Real.sqrt_le_iff.2 ⟨by have := halfGap_nonneg δ q m; positivity, ?_⟩
  have h1 := abs_detuning_le_halfGap δ q m
  have h2 := halfGap_sq δ q m
  have h3 : δ * q / 2 * (δ / 2 * (p - q)) ≤ halfGap δ q m * |δ / 2 * (p - q)| := by
    refine (le_abs_self _).trans ?_
    rw [abs_mul]
    exact mul_le_mul_of_nonneg_right h1 (abs_nonneg _)
  rw [add_sq, sq_abs, h2]
  nlinarith

/-- Both branches rise strictly with momentum when `δ > -1`. -/
theorem branches_strictMono (hδ : -1 < δ) (m : ℝ) :
    StrictMono (fun p => Eminus δ p m) ∧ StrictMono (fun p => Eplus δ p m) := by
  have hlt : |δ / 2| < 1 + δ / 2 := abs_lt.2 ⟨by linarith, by linarith⟩
  constructor <;> intro q p hqp <;> have hpq : 0 < p - q := sub_pos.2 hqp
  · have h := halfGap_sub_le δ p q m
    rw [abs_of_pos hpq] at h
    have := mul_lt_mul_of_pos_right hlt hpq
    simp only [Eminus_eq]
    linarith
  · have h := halfGap_sub_le δ q p m
    rw [abs_sub_comm, abs_of_pos hpq] at h
    have := mul_lt_mul_of_pos_right hlt hpq
    simp only [Eplus_eq]
    linarith

/-- The root `p₂` lies on the neutrino branch and `p₁` on the other branch. -/
theorem branch_of_roots (hδ : -1 < δ) (hm : 0 < m) (E : ℝ) :
    Eminus δ (pTwo δ m E) m = E ∧ Eplus δ (pOne δ m E) m = E := by
  obtain ⟨h1, h2⟩ := root_signs hδ hm E
  have hr := (momentum_roots hδ hm E).1
  constructor
  · rcases (dispersion_iff δ _ m E).1 ((hr (pTwo δ m E)).2 (Or.inr rfl)) with h | h
    · exact h.symm
    · have := (le_abs_self _).trans (abs_detuning_le_halfGap δ (pTwo δ m E) m)
      rw [Eplus_eq] at h
      linarith
  · rcases (dispersion_iff δ _ m E).1 ((hr (pOne δ m E)).2 (Or.inl rfl)) with h | h
    · have := (neg_le_abs _).trans (abs_detuning_le_halfGap δ (pOne δ m E) m)
      rw [Eminus_eq] at h
      linarith
    · exact h.symm

/-- **Meaning of the negative root below threshold**: for `0 < E < m` the momentum `P = -p₁` is
positive, lies inside the Fermi pocket `P < p_F`, and the neutrino branch there has energy exactly
`-E`. So this root is a pocket state of energy `-E`, as the paper says. That a filled pocket then
contributes the second term of Eq. (dos) is physics and is not proved here. -/
theorem pocket_state_below_threshold (hδ : -1 < δ) (hm : 0 < m) {E : ℝ} (hE0 : 0 < E)
    (hE : E < m) :
    0 < -pOne δ m E ∧ -pOne δ m E < m / √(1 + δ) ∧ Eminus δ (-pOne δ m E) m = -E := by
  have h1 := (roots_below_threshold hδ hm (abs_lt.2 ⟨by linarith, hE⟩)).1
  have h2 : Eminus δ (-pOne δ m E) m = -E := by
    have h := (branch_of_roots hδ hm E).2
    rw [Eplus] at h
    rw [Eminus, neg_sq]
    linarith
  exact ⟨by linarith, (Eminus_neg_iff hδ (by linarith) hm).1 (by linarith), h2⟩

/-- The `ν`-weighted number of states (per unit phase-space normalisation) with energy at most
`E`, summed over both branches: `Σ_± ∫_{p ≥ 0, E_±(p) ≤ E} cos²θ_± p² dp`. -/
def stateCount (δ m E : ℝ) : ℝ :=
  (∫ p in {p : ℝ | 0 ≤ p ∧ Eminus δ p m ≤ E}, p ^ 2 * nuWeight δ m p (Eminus δ p m)) +
    ∫ p in {p : ℝ | 0 ≤ p ∧ Eplus δ p m ≤ E}, p ^ 2 * nuWeight δ m p (Eplus δ p m)

lemma stateCount_eq (hδ : -1 < δ) (hm : 0 < m) {E : ℝ} (hE : m < E) :
    stateCount δ m E =
      (∫ p in (0 : ℝ)..pTwo δ m E, p ^ 2 * nuWeight δ m p (Eminus δ p m)) +
        ∫ p in (0 : ℝ)..pOne δ m E, p ^ 2 * nuWeight δ m p (Eplus δ p m) := by
  have h1 := (pOne_pos_iff hδ hm E).2 hE
  have h2 := h1.trans (momentum_roots hδ hm E).2
  obtain ⟨b2, b1⟩ := branch_of_roots hδ hm E
  obtain ⟨mm, mp⟩ := branches_strictMono hδ m
  have s2 : {p : ℝ | 0 ≤ p ∧ Eminus δ p m ≤ E} = Set.Icc 0 (pTwo δ m E) := by
    ext p
    have := mm.le_iff_le (a := p) (b := pTwo δ m E)
    simp only [b2] at this
    simp [this]
  have s1 : {p : ℝ | 0 ≤ p ∧ Eplus δ p m ≤ E} = Set.Icc 0 (pOne δ m E) := by
    ext p
    have := mp.le_iff_le (a := p) (b := pOne δ m E)
    simp only [b1] at this
    simp [this]
  rw [stateCount, s1, s2, MeasureTheory.integral_Icc_eq_integral_Ioc,
    MeasureTheory.integral_Icc_eq_integral_Ioc, intervalIntegral.integral_of_le h2.le,
    intervalIntegral.integral_of_le h1.le]

lemma hasDerivAt_roots (hδ : -1 < δ) (hm : 0 < m) (E : ℝ) :
    HasDerivAt (pTwo δ m) (-(2 * E - (2 + δ) * pTwo δ m E) / rootDisc δ m E) E ∧
      HasDerivAt (pOne δ m) ((2 * E - (2 + δ) * pOne δ m E) / rootDisc δ m E) E := by
  have hc : (1 + δ) ≠ 0 := by linarith
  have hS := rootDisc_pos hδ hm E
  have hS2 := rootDisc_sq hδ m E
  have hpos : E ^ 2 * δ ^ 2 + 4 * (1 + δ) * m ^ 2 ≠ 0 := by rw [← hS2]; positivity
  have h0 : HasDerivAt (fun E : ℝ => E ^ 2 * δ ^ 2 + 4 * (1 + δ) * m ^ 2) (2 * E * δ ^ 2) E := by
    simpa using ((hasDerivAt_pow 2 E).mul_const (δ ^ 2)).add_const (4 * (1 + δ) * m ^ 2)
  have hd : HasDerivAt (rootDisc δ m) (2 * E * δ ^ 2 / (2 * rootDisc δ m E)) E := h0.sqrt hpos
  have hl : HasDerivAt (fun E : ℝ => E * (2 + δ)) (2 + δ) E := by
    simpa using (hasDerivAt_id E).mul_const (2 + δ)
  constructor
  · refine ((hl.add hd).div_const (2 * (1 + δ))).congr_deriv ?_
    rw [pTwo]; field_simp; ring
  · refine ((hl.sub hd).div_const (2 * (1 + δ))).congr_deriv ?_
    rw [pOne]; field_simp; ring

/-- **The density of states by counting states**: for `δ > -1`, `m > 0`, `E > m`, the
derivative of the `ν`-weighted number of states is exactly `E² + m²/(1+δ)`. This is Eq. (dos)
including the step from the momentum integral to the sum over roots. -/
theorem hasDerivAt_stateCount (hδ : -1 < δ) (hm : 0 < m) {E : ℝ} (hE : m < E) :
    HasDerivAt (stateCount δ m) (E ^ 2 + m ^ 2 / (1 + δ)) E := by
  have hS := rootDisc_pos hδ hm E
  have hR : Continuous fun p => √(δ ^ 2 * p ^ 2 / 4 + m ^ 2) := by fun_prop
  have hw : ∀ e : ℝ → ℝ, Continuous e → Continuous fun p => p ^ 2 * nuWeight δ m p (e p) := by
    intro e he
    have h1 : Continuous fun p => (e p - (1 + δ) * p) ^ 2 := by fun_prop
    have h2 : Continuous fun p => (e p - (1 + δ) * p) ^ 2 + m ^ 2 := by fun_prop
    exact (continuous_pow 2).mul (h1.div h2 fun p =>
      ne_of_gt (by positivity : 0 < (e p - (1 + δ) * p) ^ 2 + m ^ 2))
  have c2 := hw (fun p => Eminus δ p m) (by unfold Eminus; fun_prop)
  have c1 := hw (fun p => Eplus δ p m) (by unfold Eplus; fun_prop)
  obtain ⟨d2, d1⟩ := hasDerivAt_roots hδ hm E
  have i2 := (c2.integral_hasStrictDerivAt 0 (pTwo δ m E)).hasDerivAt.comp E d2
  have i1 := (c1.integral_hasStrictDerivAt 0 (pOne δ m E)).hasDerivAt.comp E d1
  have hsum := i2.add i1
  obtain ⟨b2, b1⟩ := branch_of_roots hδ hm E
  have hr := (momentum_roots hδ hm E).1
  have w2 := nuWeight_mul hm ((hr (pTwo δ m E)).2 (Or.inr rfl))
  have w1 := nuWeight_mul hm ((hr (pOne δ m E)).2 (Or.inl rfl))
  simp only [b2, b1] at hsum
  have hval : pTwo δ m E ^ 2 * nuWeight δ m (pTwo δ m E) E *
        (-(2 * E - (2 + δ) * pTwo δ m E) / rootDisc δ m E) +
      pOne δ m E ^ 2 * nuWeight δ m (pOne δ m E) E *
        ((2 * E - (2 + δ) * pOne δ m E) / rootDisc δ m E) = E ^ 2 + m ^ 2 / (1 + δ) := by
    rw [← mul_div_assoc, ← mul_div_assoc, ← add_div, div_eq_iff hS.ne']
    linear_combination sum_rule_core hδ m E - pTwo δ m E ^ 2 * w2 + pOne δ m E ^ 2 * w1
  rw [hval] at hsum
  refine hsum.congr_of_eventuallyEq ?_
  filter_upwards [lt_mem_nhds hE] with x hx
  simpa using stateCount_eq hδ hm hx

end Roots

/-! ### Translation into an effective mass-squared -/

/-- **Channel sum**, Eq. (mbeta): with weights `w_i = |U_ei|²` summing to one, the density of
states is `E² - m_β²/2` with `m_β² = -(2/(1+δ)) Σ w_i m_i² = (δ/(1+δ)) Σ w_i M_i² ≤ 0`. -/
theorem beta_effective_mass {ι : Type*} [Fintype ι] {δ : ℝ} (hδ : 0 < δ) (w m : ι → ℝ)
    (hw : ∀ i, 0 ≤ w i) (hw1 : ∑ i, w i = 1) (E : ℝ) :
    let mb2 := -(2 / (1 + δ)) * ∑ i, w i * m i ^ 2
    ∑ i, w i * (E ^ 2 + m i ^ 2 / (1 + δ)) = E ^ 2 - mb2 / 2 ∧
      mb2 = δ / (1 + δ) * ∑ i, w i * Msq δ (m i) ∧ mb2 ≤ 0 := by
  intro mb2
  have hc : 0 < 1 + δ := by linarith
  refine ⟨?_, ?_, ?_⟩
  · have : ∑ i, w i * (E ^ 2 + m i ^ 2 / (1 + δ)) =
        (∑ i, w i) * E ^ 2 + (∑ i, w i * m i ^ 2) / (1 + δ) := by
      rw [Finset.sum_mul, Finset.sum_div, ← Finset.sum_add_distrib]
      exact Finset.sum_congr rfl fun i _ => by ring
    rw [this, hw1]; simp only [mb2]; ring
  · simp only [mb2, Msq, Finset.mul_sum]
    exact Finset.sum_congr rfl fun i _ => by field_simp
  · have : 0 ≤ 2 / (1 + δ) * ∑ i, w i * m i ^ 2 :=
      mul_nonneg (by positivity) (Finset.sum_nonneg fun i _ => mul_nonneg (hw i) (sq_nonneg _))
    simp only [mb2]; linarith

/-- The comparison used in the paper: for a real mass-squared `M2` the spectrum factor
`E √(E² - M2)` approaches `E² - M2/2` at large `E`. (An asymptotic statement, not an identity.) -/
theorem massive_spectrum_factor (M2 : ℝ) :
    Tendsto (fun E => E * √(E ^ 2 - M2) - (E ^ 2 - M2 / 2)) atTop (𝓝 0) := by
  have h := (massive_inverse_p_law (-M2)).add_const (M2 / 2)
  rw [show -M2 / 2 + M2 / 2 = 0 by ring] at h
  exact h.congr fun E => by rw [← sub_eq_add_neg]; ring

end

end AetherSeesaw
