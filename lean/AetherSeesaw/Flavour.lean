import Mathlib

/-!
# Flavour structure of the aether seesaw

This file formalises the matrix algebra of the sections "Equation of motion", "The same result as
coherent forward scattering", "Effective Hamiltonian" and "Three flavours" of the paper.

There are `n` active flavours and `k` hidden states, coupled by a complex `k × n` matrix `m` (the
paper's `m'`). `δ` is the kinetic detuning, `p` the momentum, `V` the matter potential.

What is input and what is proved:

* The equations of motion (eq:eom1, eq:eom2) are INPUT. They are not derived here from the
  Lagrangian, and nothing here says that nature obeys them. Everything after them is proved.
* `Heff` is an approximation. Exact statements about `Heff` (such as `prob_eq_massive`) are exact
  statements about that approximation. `exact_vs_effective` bounds its energy error for `V = 0`.
* `Hmass` is the usual ultrarelativistic Hamiltonian `p + V + M²/(2p)` of ordinary massive
  neutrinos, not `√(p² + M²)`.
* Division by zero is zero in Lean. Physically `p > 0` and `δ ≠ 0`; theorems that do not list
  these hypotheses also hold, without physical content, when they fail.
-/

open Matrix Complex
open scoped ComplexOrder

namespace AetherSeesaw
namespace Flavour

set_option linter.unusedSectionVars false

variable {n k : Type*} [Fintype n] [Fintype k] [DecidableEq n] [DecidableEq k]

/-! ### Equation of motion (sec:deriv, eq:eom1 to eq:H6) -/

/-- The Hamiltonian of eq:H6: `[[p + V, m†], [m, (1 + δ) p]]` on active plus hidden states. -/
def blockH (δ p : ℝ) (V : Matrix n n ℂ) (m : Matrix k n ℂ) : Matrix (n ⊕ k) (n ⊕ k) ℂ :=
  fromBlocks ((p : ℂ) • 1 + V) mᴴ m (((1 + (δ : ℂ)) * p) • 1)

/-- The forward self-energy of eq:sigma: `Σ(E, p) = m† m / (E - (1 + δ) p)`. -/
noncomputable def selfEnergy (δ p : ℝ) (m : Matrix k n ℂ) (E : ℂ) : Matrix n n ℂ :=
  (E - (1 + (δ : ℂ)) * p)⁻¹ • (mᴴ * m)

/-- The inverse propagator of eq:G: `E - p - V - Σ(E, p)`. -/
noncomputable def activeOp (δ p : ℝ) (V : Matrix n n ℂ) (m : Matrix k n ℂ) (E : ℂ) :
    Matrix n n ℂ :=
  E • 1 - (p : ℂ) • 1 - V - selfEnergy δ p m E

/-- The block Hamiltonian is Hermitian when `V` is, so its energies are real. -/
theorem blockH_isHermitian (δ p : ℝ) {V : Matrix n n ℂ} (hV : V.IsHermitian)
    (m : Matrix k n ℂ) : (blockH δ p V m).IsHermitian := by
  unfold blockH
  refine IsHermitian.fromBlocks ?_ (by simp) ?_
  · refine IsHermitian.add ?_ hV
    simp [IsHermitian, conjTranspose_smul]
  · simp [IsHermitian, conjTranspose_smul]

/-- The eigenvalue equation of eq:H6 is the pair of equations of motion for negative helicity,
eq:eom1 and eq:eom2 with `σ·p → -p`. -/
theorem blockH_eigen_iff_eom (δ p : ℝ) (V : Matrix n n ℂ) (m : Matrix k n ℂ) (E : ℂ)
    (ν : n → ℂ) (S : k → ℂ) :
    blockH δ p V m *ᵥ Sum.elim ν S = E • Sum.elim ν S ↔
      (E - p) • ν = V *ᵥ ν + mᴴ *ᵥ S ∧ (E - (1 + (δ : ℂ)) * p) • S = m *ᵥ ν := by
  unfold blockH
  rw [fromBlocks_mulVec]
  constructor
  · intro h
    constructor
    · ext i
      have := congrFun h (Sum.inl i)
      simp [add_mulVec, smul_mulVec] at this ⊢
      linear_combination -this
    · ext i
      have := congrFun h (Sum.inr i)
      simp [smul_mulVec] at this ⊢
      linear_combination -this
  · rintro ⟨h1, h2⟩
    ext (i | i)
    · have := congrFun h1 i
      simp [add_mulVec, smul_mulVec] at this ⊢
      linear_combination -this
    · have := congrFun h2 i
      simp [smul_mulVec] at this ⊢
      linear_combination -this

/-- **Elimination of the hidden states** (eq:sigma, eq:G). For `E ≠ (1 + δ) p`, the pair `(ν, S)`
solves eq:H6 if and only if `S = (E - (1 + δ) p)⁻¹ m ν` and `[E - p - V - Σ(E, p)] ν = 0`. -/
theorem elimination_iff (δ p : ℝ) (V : Matrix n n ℂ) (m : Matrix k n ℂ) (E : ℂ)
    (hE : E ≠ (1 + (δ : ℂ)) * p) (ν : n → ℂ) (S : k → ℂ) :
    blockH δ p V m *ᵥ Sum.elim ν S = E • Sum.elim ν S ↔
      S = (E - (1 + (δ : ℂ)) * p)⁻¹ • (m *ᵥ ν) ∧ activeOp δ p V m E *ᵥ ν = 0 := by
  have hD : E - (1 + (δ : ℂ)) * p ≠ 0 := sub_ne_zero.mpr hE
  rw [blockH_eigen_iff_eom]
  have h2 : (E - (1 + (δ : ℂ)) * p) • S = m *ᵥ ν ↔
      S = (E - (1 + (δ : ℂ)) * p)⁻¹ • (m *ᵥ ν) := (eq_inv_smul_iff₀ hD).symm
  rw [h2, and_comm]
  refine and_congr_right fun hS => ?_
  have key : activeOp δ p V m E *ᵥ ν = (E - p) • ν - (V *ᵥ ν + mᴴ *ᵥ S) := by
    rw [hS, mulVec_smul, mulVec_mulVec]
    simp only [activeOp, selfEnergy, sub_mulVec, smul_mulVec, one_mulVec, sub_smul]
    abel
  rw [key, sub_eq_zero]

/-- **Determinant form of the elimination.** For `E ≠ (1 + δ) p`,
`det (E - H) = (E - (1 + δ) p)^k · det [E - p - V - Σ(E, p)]`. -/
theorem det_elimination (δ p : ℝ) (V : Matrix n n ℂ) (m : Matrix k n ℂ) (E : ℂ)
    (hE : E ≠ (1 + (δ : ℂ)) * p) :
    (E • 1 - blockH δ p V m).det =
      (E - (1 + (δ : ℂ)) * p) ^ Fintype.card k * (activeOp δ p V m E).det := by
  have hD : E - (1 + (δ : ℂ)) * p ≠ 0 := sub_ne_zero.mpr hE
  have hb : E • 1 - blockH δ p V m =
      fromBlocks (E • 1 - (p : ℂ) • 1 - V) (-mᴴ) (-m) ((E - (1 + (δ : ℂ)) * p) • 1) := by
    rw [blockH, ← fromBlocks_one, fromBlocks_smul, sub_eq_add_neg, fromBlocks_neg,
      fromBlocks_add]
    congr 1
    · abel
    · simp
    · simp
    · rw [sub_smul, sub_eq_add_neg]
  let : Invertible ((E - (1 + (δ : ℂ)) * p) • (1 : Matrix k k ℂ)) :=
    ⟨(E - (1 + (δ : ℂ)) * p)⁻¹ • 1, by simp [smul_smul, hD], by simp [smul_smul, hD]⟩
  have hinv : ⅟((E - (1 + (δ : ℂ)) * p) • (1 : Matrix k k ℂ)) =
    (E - (1 + (δ : ℂ)) * p)⁻¹ • 1 := rfl
  rw [hb, det_fromBlocks₂₂, hinv, det_smul, det_one, mul_one]
  congr 2
  simp [activeOp, selfEnergy]

/-- The excluded energy `E = (1 + δ) p`, for `V = 0` and `δ p ≠ 0`: the solutions are exactly the
purely hidden states with `m† S = 0`. The elimination of `S` in the paper does not see them. -/
theorem threshold_states (δ p : ℝ) (m : Matrix k n ℂ) (hδp : δ * p ≠ 0)
    (ν : n → ℂ) (S : k → ℂ) :
    blockH δ p 0 m *ᵥ Sum.elim ν S = ((1 + (δ : ℂ)) * p) • Sum.elim ν S ↔
      ν = 0 ∧ mᴴ *ᵥ S = 0 := by
  have hx : (δ : ℂ) * p ≠ 0 := by exact_mod_cast hδp
  rw [blockH_eigen_iff_eom]
  simp only [sub_self, zero_smul, zero_mulVec, zero_add]
  constructor
  · rintro ⟨h1, h2⟩
    have h3 : mᴴ *ᵥ S = 0 := by
      have h4 : m *ᵥ (mᴴ *ᵥ S) = 0 := by rw [← h1, mulVec_smul, ← h2, smul_zero]
      have h5 : (mᴴᴴ * mᴴ) *ᵥ S = 0 := by
        rw [conjTranspose_conjTranspose, ← mulVec_mulVec, h4]
      exact (conjTranspose_mul_self_mulVec_eq_zero mᴴ S).mp h5
    refine ⟨?_, h3⟩
    rw [h3] at h1
    refine (smul_eq_zero.mp h1).resolve_left ?_
    intro h; apply hx; linear_combination h
  · rintro ⟨rfl, h⟩
    simp [h]

/-- With more hidden states than flavours, such decoupled hidden states always exist. So the
hypothesis `E ≠ (1 + δ) p` in `elimination_iff` cannot be dropped. -/
theorem decoupled_hidden_states (δ p : ℝ) (m : Matrix k n ℂ)
    (hcard : Fintype.card n < Fintype.card k) :
    ∃ S : k → ℂ, S ≠ 0 ∧ mᴴ *ᵥ S = 0 ∧
      blockH δ p 0 m *ᵥ Sum.elim (0 : n → ℂ) S =
        ((1 + (δ : ℂ)) * p) • Sum.elim (0 : n → ℂ) S := by
  have hker : ∃ S : k → ℂ, S ≠ 0 ∧ mᴴ *ᵥ S = 0 := by
    have h := LinearMap.ker_ne_bot_of_finrank_lt (f := mᴴ.mulVecLin) (by simpa using hcard)
    obtain ⟨S, hS, h0⟩ := Submodule.exists_mem_ne_zero_of_ne_bot h
    exact ⟨S, h0, by simpa using hS⟩
  obtain ⟨S, h0, hS⟩ := hker
  exact ⟨S, h0, hS, (blockH_eigen_iff_eom _ _ _ _ _ _ _).mpr (by simp [hS])⟩

/-! ### Coherent forward scattering (eq:sigma, eq:G) -/

/-- The Dyson equation `G = G₀ + G₀ Σ G` behind eq:G. It holds whenever both inverses exist, with
no smallness assumption. -/
theorem activeOp_dyson (δ p : ℝ) (V : Matrix n n ℂ) (m : Matrix k n ℂ) (E : ℂ)
    (h0 : IsUnit (E • 1 - (p : ℂ) • 1 - V)) (h : IsUnit (activeOp δ p V m E)) :
    (activeOp δ p V m E)⁻¹ = (E • 1 - (p : ℂ) • 1 - V)⁻¹ +
      (E • 1 - (p : ℂ) • 1 - V)⁻¹ * selfEnergy δ p m E * (activeOp δ p V m E)⁻¹ := by
  set A := E • 1 - (p : ℂ) • 1 - V
  have hA := (isUnit_iff_isUnit_det A).mp h0
  have hB := (isUnit_iff_isUnit_det _).mp h
  have hs : selfEnergy δ p m E = A - activeOp δ p V m E := by simp [activeOp, A]
  rw [hs, mul_sub, sub_mul, nonsing_inv_mul _ hA, mul_assoc, mul_nonsing_inv _ hB]
  simp

/-- Eq:G is the active-active block of the full resolvent `(E - H)⁻¹`: forward scattering and
elimination of `S` agree. -/
theorem resolvent_active_block (δ p : ℝ) (V : Matrix n n ℂ) (m : Matrix k n ℂ) (E : ℂ)
    (hE : E ≠ (1 + (δ : ℂ)) * p) (h : IsUnit (activeOp δ p V m E)) :
    ((E • 1 - blockH δ p V m)⁻¹).toBlocks₁₁ = (activeOp δ p V m E)⁻¹ := by
  have hdet : IsUnit (E • 1 - blockH δ p V m).det := by
    rw [det_elimination δ p V m E hE]
    exact ((sub_ne_zero.mpr hE).isUnit.pow _).mul ((isUnit_iff_isUnit_det _).mp h)
  set R := (E • 1 - blockH δ p V m)⁻¹ with hR
  have hmul : (E • 1 - blockH δ p V m) * R = 1 := mul_nonsing_inv _ hdet
  have hact : activeOp δ p V m E * R.toBlocks₁₁ = 1 := by
    ext a b
    -- column `b` of the resolvent solves the sourced equations of motion
    have hD : E - (1 + (δ : ℂ)) * p ≠ 0 := sub_ne_zero.mpr hE
    have hb : (E • 1 - blockH δ p V m) =
      fromBlocks (E • 1 - (p : ℂ) • 1 - V) (-mᴴ) (-m) ((E - (1 + (δ : ℂ)) * p) • 1) := by
      rw [blockH, ← fromBlocks_one, fromBlocks_smul, sub_eq_add_neg, fromBlocks_neg,
        fromBlocks_add]
      congr 1
      · abel
      · simp
      · simp
      · rw [sub_smul, sub_eq_add_neg]
    rw [hb, ← fromBlocks_toBlocks R, fromBlocks_multiply, ← fromBlocks_one,
      fromBlocks_inj] at hmul
    obtain ⟨h11, -, h21, -⟩ := hmul
    have h21' : R.toBlocks₂₁ = (E - (1 + (δ : ℂ)) * p)⁻¹ • (m * R.toBlocks₁₁) := by
      rw [eq_inv_smul_iff₀ hD]
      rw [Matrix.neg_mul, Matrix.smul_mul, Matrix.one_mul] at h21
      exact (neg_add_eq_zero.mp h21).symm
    rw [h21'] at h11
    rw [← h11]
    simp only [activeOp, selfEnergy, Matrix.sub_mul, Matrix.smul_mul, Matrix.mul_smul,
      Matrix.neg_mul, Matrix.mul_assoc]
    rw [smul_neg, ← sub_eq_add_neg]
  exact (inv_eq_right_inv hact).symm

section Series
attribute [local instance] Matrix.linftyOpNormedRing Matrix.linftyOpNormedAlgebra

/-- **The geometric series** `G₀ + G₀ Σ G₀ + ⋯` converges to `[E - p - V - Σ]⁻¹` (eq:G). The paper
does not state the condition used here: `‖G₀ Σ‖ < 1` in the maximum-row-sum norm. -/
theorem forward_scattering_series (δ p : ℝ) (V : Matrix n n ℂ) (m : Matrix k n ℂ) (E : ℂ)
    (h0 : IsUnit (E • 1 - (p : ℂ) • 1 - V))
    (hsmall : ‖(E • 1 - (p : ℂ) • 1 - V)⁻¹ * selfEnergy δ p m E‖ < 1) :
    HasSum (fun j : ℕ => ((E • 1 - (p : ℂ) • 1 - V)⁻¹ * selfEnergy δ p m E) ^ j *
      (E • 1 - (p : ℂ) • 1 - V)⁻¹) (activeOp δ p V m E)⁻¹ := by
  set A := E • 1 - (p : ℂ) • 1 - V with hAdef
  set X := A⁻¹ * selfEnergy δ p m E with hX
  have hA := (isUnit_iff_isUnit_det A).mp h0
  have hsum : Summable (fun j : ℕ => X ^ j) := summable_geometric_of_norm_lt_one hsmall
  have hgeo : (∑' j : ℕ, X ^ j) * (1 - X) = 1 := geom_series_mul_neg X hsmall
  have hfac : activeOp δ p V m E = A * (1 - X) := by
    rw [mul_sub, mul_one, hX, ← mul_assoc, mul_nonsing_inv _ hA, one_mul]
    rfl
  have hinv : (activeOp δ p V m E)⁻¹ = (∑' j : ℕ, X ^ j) * A⁻¹ := by
    refine inv_eq_left_inv ?_
    rw [hfac, mul_assoc, ← mul_assoc A⁻¹, nonsing_inv_mul _ hA, one_mul, hgeo]
  rw [hinv]
  exact hsum.hasSum.mul_right A⁻¹

/-- The smallness condition of `forward_scattering_series` fails at every energy of a propagating
state with an active component (where `G₀` exists). There eq:G must be read as the solution of the
Dyson equation (or as an analytic continuation), not as a convergent sum. -/
theorem series_fails_on_shell (δ p : ℝ) (V : Matrix n n ℂ) (m : Matrix k n ℂ) (E : ℂ)
    (h0 : IsUnit (E • 1 - (p : ℂ) • 1 - V)) {ν : n → ℂ} (hν : ν ≠ 0)
    (hshell : activeOp δ p V m E *ᵥ ν = 0) :
    1 ≤ ‖(E • 1 - (p : ℂ) • 1 - V)⁻¹ * selfEnergy δ p m E‖ := by
  by_contra hlt
  set A := E • 1 - (p : ℂ) • 1 - V with hAdef
  have hA := (isUnit_iff_isUnit_det A).mp h0
  have hgeo := geom_series_mul_neg (A⁻¹ * selfEnergy δ p m E) (not_le.mp hlt)
  have hfac : A⁻¹ * activeOp δ p V m E = 1 - A⁻¹ * selfEnergy δ p m E := by
    rw [activeOp, ← hAdef, mul_sub, nonsing_inv_mul _ hA]
  apply hν
  rw [← one_mulVec ν, ← hgeo, ← hfac, ← mulVec_mulVec, ← mulVec_mulVec, hshell]
  simp

/-- The hypotheses of `forward_scattering_series` can be met with a nonzero coupling. -/
example : ∃ (δ p : ℝ) (m : Matrix (Fin 1) (Fin 1) ℂ) (E : ℂ), m ≠ 0 ∧
    IsUnit (E • 1 - (p : ℂ) • 1 - (0 : Matrix (Fin 1) (Fin 1) ℂ)) ∧
    ‖(E • 1 - (p : ℂ) • 1 - (0 : Matrix (Fin 1) (Fin 1) ℂ))⁻¹ * selfEnergy δ p m E‖ < 1 := by
  have hA : ((0 : ℂ) • 1 - ((1 : ℝ) : ℂ) • 1 - (0 : Matrix (Fin 1) (Fin 1) ℂ)) = -1 := by simp
  refine ⟨1, 1, 1, 0, one_ne_zero, ?_, ?_⟩
  · rw [hA]; exact isUnit_one.neg
  · have hinv : (-1 : Matrix (Fin 1) (Fin 1) ℂ)⁻¹ = -1 := inv_eq_right_inv (by simp)
    have hX : (-1 : Matrix (Fin 1) (Fin 1) ℂ) * selfEnergy 1 1 (1 : Matrix (Fin 1) (Fin 1) ℂ) 0 =
        (1 / 2 : ℂ) • 1 := by
      simp only [selfEnergy, conjTranspose_one, Matrix.mul_smul, Matrix.mul_one,
        smul_neg, ← neg_smul]
      congr 1; norm_num
    rw [hA, hinv, hX, norm_smul, norm_one]
    norm_num

end Series

/-! ### Reduction of the two-component equations to one helicity -/

/-- The matrix `σ·P` for a momentum vector `P`. -/
def sigmaDot (P : Fin 3 → ℝ) : Matrix (Fin 2) (Fin 2) ℂ :=
  !![(P 2 : ℂ), P 0 - P 1 * I; P 0 + P 1 * I, -(P 2 : ℂ)]

/-- For every momentum vector of length `|p|` there is a spinor with `σ·P χ = -p χ`. -/
theorem exists_negative_helicity (P : Fin 3 → ℝ) (p : ℝ)
    (hp : p ^ 2 = P 0 ^ 2 + P 1 ^ 2 + P 2 ^ 2) :
    ∃ χ : Fin 2 → ℂ, χ ≠ 0 ∧ sigmaDot P *ᵥ χ = (-p : ℂ) • χ := by
  have hdet : (sigmaDot P + (p : ℂ) • 1).det = 0 := by
    have hp' : (p : ℂ) ^ 2 = P 0 ^ 2 + P 1 ^ 2 + P 2 ^ 2 := by exact_mod_cast hp
    simp [sigmaDot, det_fin_two]
    linear_combination hp' + (P 1 : ℂ) ^ 2 * I_sq
  obtain ⟨χ, hχ, h⟩ := exists_mulVec_eq_zero_iff.mpr hdet
  refine ⟨χ, hχ, ?_⟩
  rw [add_mulVec, smul_mulVec, one_mulVec] at h
  rw [neg_smul]
  exact eq_neg_of_add_eq_zero_left h

/-- A matrix acting on flavour commutes with a constant spinor factor. -/
theorem mulVec_mul_const {ι κ : Type*} [Fintype κ] (A : Matrix ι κ ℂ) (w : κ → ℂ) (c : ℂ)
    (a : ι) : (A *ᵥ fun b => w b * c) a = (A *ᵥ w) a * c := by
  simp [mulVec, dotProduct, Finset.sum_mul, mul_assoc]

/-- **Helicity reduction.** Two-component plane waves `ν_a χ`, `S_i χ` with `σ·P χ = -p χ` solve
eq:eom1 and eq:eom2 if and only if `(ν, S)` solves the block equation eq:H6. -/
theorem spinor_eom_iff_block (δ p : ℝ) (P : Fin 3 → ℝ) (V : Matrix n n ℂ) (m : Matrix k n ℂ)
    (E : ℂ) (χ : Fin 2 → ℂ) (hχ : χ ≠ 0) (hel : sigmaDot P *ᵥ χ = (-p : ℂ) • χ)
    (ν : n → ℂ) (S : k → ℂ) :
    ((∀ a s, E * (ν a * χ s) + (sigmaDot P *ᵥ fun s' => ν a * χ s') s =
          (V *ᵥ fun b => ν b * χ s) a + (mᴴ *ᵥ fun i => S i * χ s) a) ∧
      (∀ i s, E * (S i * χ s) + (1 + (δ : ℂ)) * (sigmaDot P *ᵥ fun s' => S i * χ s') s =
          (m *ᵥ fun b => ν b * χ s) i)) ↔
      blockH δ p V m *ᵥ Sum.elim ν S = E • Sum.elim ν S := by
  obtain ⟨s₀, hs₀⟩ := Function.ne_iff.mp hχ
  have hsig : ∀ (c : ℂ) s, (sigmaDot P *ᵥ fun s' => c * χ s') s = -p * (c * χ s) := by
    intro c s
    have h1 : (fun s' => c * χ s') = c • χ := rfl
    rw [h1, mulVec_smul, hel]
    simp; ring
  simp only [hsig, mulVec_mul_const]
  rw [blockH_eigen_iff_eom]
  constructor
  · rintro ⟨h1, h2⟩
    constructor
    · ext a
      apply mul_right_cancel₀ hs₀
      have := h1 a s₀
      simp only [Pi.smul_apply, Pi.add_apply, smul_eq_mul]
      linear_combination this
    · ext i
      apply mul_right_cancel₀ hs₀
      have := h2 i s₀
      simp only [Pi.smul_apply, smul_eq_mul]
      linear_combination this
  · rintro ⟨h1, h2⟩
    constructor
    · intro a s
      have := congrFun h1 a
      simp only [Pi.smul_apply, Pi.add_apply, smul_eq_mul] at this
      linear_combination χ s * this
    · intro i s
      have := congrFun h2 i
      simp only [Pi.smul_apply, smul_eq_mul] at this
      linear_combination χ s * this

namespace OneChannel

/-- The lower (neutrino) branch of eq:exact. -/
noncomputable def Eminus (δ p mu : ℝ) : ℝ := (1 + δ / 2) * p - √(δ ^ 2 * p ^ 2 / 4 + mu ^ 2)

/-- The upper (hidden) branch of eq:exact. -/
noncomputable def Eplus (δ p mu : ℝ) : ℝ := (1 + δ / 2) * p + √(δ ^ 2 * p ^ 2 / 4 + mu ^ 2)

/-- The one-channel equation `(E - p)(E - (1 + δ) p) = μ²` has exactly the two roots of eq:exact. -/
theorem channel_iff (δ p mu E : ℝ) :
    (E - p) * (E - (1 + δ) * p) = mu ^ 2 ↔ E = Eminus δ p mu ∨ E = Eplus δ p mu := by
  have hs : √(δ ^ 2 * p ^ 2 / 4 + mu ^ 2) ^ 2 = δ ^ 2 * p ^ 2 / 4 + mu ^ 2 :=
    Real.sq_sqrt (by positivity)
  have key : (E - p) * (E - (1 + δ) * p) - mu ^ 2 = (E - Eminus δ p mu) * (E - Eplus δ p mu) := by
    unfold Eminus Eplus
    linear_combination hs
  rw [← sub_eq_zero, key, mul_eq_zero, sub_eq_zero, sub_eq_zero]

/-- An uncoupled flavour state keeps `E = p`. -/
theorem Eminus_zero {δ p : ℝ} (h : 0 ≤ δ * p) : Eminus δ p 0 = p := by
  have : δ ^ 2 * p ^ 2 / 4 + 0 ^ 2 = (δ * p / 2) ^ 2 := by ring
  rw [Eminus, this, Real.sqrt_sq (by linarith)]
  ring

/-- Without coupling the upper branch is the free hidden energy. -/
theorem Eplus_zero {δ p : ℝ} (h : 0 ≤ δ * p) : Eplus δ p 0 = (1 + δ) * p := by
  have : δ ^ 2 * p ^ 2 / 4 + 0 ^ 2 = (δ * p / 2) ^ 2 := by ring
  rw [Eplus, this, Real.sqrt_sq (by linarith)]
  ring

/-- The lower branch never sits at the excluded energy if `δ p > 0` or `μ ≠ 0`. -/
theorem Eminus_ne {δ p mu : ℝ} (h : 0 < δ * p ∨ mu ≠ 0) : Eminus δ p mu ≠ (1 + δ) * p := by
  intro he
  have hs : √(δ ^ 2 * p ^ 2 / 4 + mu ^ 2) = -(δ * p / 2) := by unfold Eminus at he; linarith
  have h0 := Real.sqrt_nonneg (δ ^ 2 * p ^ 2 / 4 + mu ^ 2)
  rcases h with h | h
  · linarith
  · have h2 : √(δ ^ 2 * p ^ 2 / 4 + mu ^ 2) ^ 2 = δ ^ 2 * p ^ 2 / 4 + mu ^ 2 :=
      Real.sq_sqrt (by positivity)
    rw [hs] at h2
    have : 0 < mu ^ 2 := by positivity
    nlinarith

/-- The upper branch does not sit at the excluded energy if `μ ≠ 0`. -/
theorem Eplus_ne {δ p mu : ℝ} (h : mu ≠ 0) : Eplus δ p mu ≠ (1 + δ) * p := by
  intro he
  have hs : √(δ ^ 2 * p ^ 2 / 4 + mu ^ 2) = δ * p / 2 := by unfold Eplus at he; linarith
  have h2 : √(δ ^ 2 * p ^ 2 / 4 + mu ^ 2) ^ 2 = δ ^ 2 * p ^ 2 / 4 + mu ^ 2 :=
    Real.sq_sqrt (by positivity)
  rw [hs] at h2
  have : 0 < mu ^ 2 := by positivity
  nlinarith

/-- **Error of the `1/p` law in one channel.** For `δ p > 0` the exact energy lies above
`p - μ²/(δ p)` by at most `μ⁴/(δ p)³`. -/
theorem Eminus_bounds {δ p : ℝ} (mu : ℝ) (h : 0 < δ * p) :
    0 ≤ Eminus δ p mu - (p - mu ^ 2 / (δ * p)) ∧
      Eminus δ p mu - (p - mu ^ 2 / (δ * p)) ≤ mu ^ 4 / (δ * p) ^ 3 := by
  have hE : Eminus δ p mu = p + (δ * p) / 2 - √((δ * p) ^ 2 / 4 + mu ^ 2) := by
    unfold Eminus; rw [mul_pow]; ring
  rw [hE]
  generalize δ * p = x at h ⊢
  have h1 : √(x ^ 2 / 4 + mu ^ 2) ≤ x / 2 + mu ^ 2 / x := by
    rw [Real.sqrt_le_left (by positivity)]
    have : (x / 2 + mu ^ 2 / x) ^ 2 = x ^ 2 / 4 + mu ^ 2 + (mu ^ 2 / x) ^ 2 := by
      field_simp; ring
    rw [this]; nlinarith [sq_nonneg (mu ^ 2 / x)]
  have h2 : x / 2 ≤ √(x ^ 2 / 4 + mu ^ 2) :=
    Real.le_sqrt_of_sq_le (by nlinarith [sq_nonneg mu])
  have h3 : √(x ^ 2 / 4 + mu ^ 2) ^ 2 = x ^ 2 / 4 + mu ^ 2 := Real.sq_sqrt (by positivity)
  refine ⟨by linarith, ?_⟩
  set s := √(x ^ 2 / 4 + mu ^ 2)
  set d := x / 2 + mu ^ 2 / x - s with hd
  have hd0 : 0 ≤ d := by linarith
  have h4 : d * (x / 2 + mu ^ 2 / x + s) = mu ^ 4 / x ^ 2 := by
    have : d * (x / 2 + mu ^ 2 / x + s) = (x / 2 + mu ^ 2 / x) ^ 2 - s ^ 2 := by rw [hd]; ring
    rw [this, h3]; field_simp; ring
  have h5 : 0 ≤ mu ^ 2 / x := by positivity
  have h6 : d * x ≤ mu ^ 4 / x ^ 2 := by
    rw [← h4]; exact mul_le_mul_of_nonneg_left (by linarith) hd0
  have h7 : mu ^ 4 / x ^ 3 = mu ^ 4 / x ^ 2 / x := by field_simp
  have h8 : p + x / 2 - s - (p - mu ^ 2 / x) = d := by rw [hd]; ring
  rw [h8, h7, le_div_iff₀ h]
  exact h6

end OneChannel

open OneChannel

/-! ### Exact eigenstates without matter -/

/-- If `m† m u = μ² u` and `E` solves the one-channel equation with `E ≠ (1 + δ) p`, then
`(u, (E - (1 + δ) p)⁻¹ m u)` is an exact eigenvector of the full Hamiltonian (`V = 0`). -/
theorem exact_eigenvector (δ p E mu : ℝ) (m : Matrix k n ℂ) (u : n → ℂ)
    (hu : (mᴴ * m) *ᵥ u = ((mu : ℂ) ^ 2) • u)
    (hE : (E - p) * (E - (1 + δ) * p) = mu ^ 2) (hne : E ≠ (1 + δ) * p) :
    blockH δ p 0 m *ᵥ Sum.elim u (((E : ℂ) - (1 + (δ : ℂ)) * p)⁻¹ • (m *ᵥ u)) =
      (E : ℂ) • Sum.elim u (((E : ℂ) - (1 + (δ : ℂ)) * p)⁻¹ • (m *ᵥ u)) := by
  have hne' : (E : ℂ) ≠ (1 + (δ : ℂ)) * p := by exact_mod_cast hne
  have hD := sub_ne_zero.mpr hne'
  rw [elimination_iff δ p 0 m E hne']
  refine ⟨rfl, ?_⟩
  have hE' : ((E : ℂ) - p) * (E - (1 + (δ : ℂ)) * p) = (mu : ℂ) ^ 2 := by exact_mod_cast hE
  simp only [activeOp, selfEnergy, sub_mulVec, smul_mulVec, one_mulVec, sub_zero, hu]
  rw [← hE', smul_smul, mul_comm ((E : ℂ) - p), inv_mul_cancel_left₀ hD, sub_smul, sub_self]

/-- The exact eigenvector on the neutrino branch. The case `μ = 0` is included if `δ p > 0`. -/
theorem exact_eigenvector_Eminus (δ p mu : ℝ) (m : Matrix k n ℂ) (u : n → ℂ)
    (hu : (mᴴ * m) *ᵥ u = ((mu : ℂ) ^ 2) • u) (h : 0 < δ * p ∨ mu ≠ 0) :
    blockH δ p 0 m *ᵥ
        Sum.elim u (((Eminus δ p mu : ℂ) - (1 + (δ : ℂ)) * p)⁻¹ • (m *ᵥ u)) =
      (Eminus δ p mu : ℂ) •
        Sum.elim u (((Eminus δ p mu : ℂ) - (1 + (δ : ℂ)) * p)⁻¹ • (m *ᵥ u)) :=
  exact_eigenvector δ p _ mu m u hu ((channel_iff δ p mu _).mpr (Or.inl rfl)) (Eminus_ne h)

/-- The exact eigenvector on the hidden branch. Here `μ ≠ 0` is needed; see
`uncoupled_no_upper_partner`. -/
theorem exact_eigenvector_Eplus (δ p mu : ℝ) (m : Matrix k n ℂ) (u : n → ℂ)
    (hu : (mᴴ * m) *ᵥ u = ((mu : ℂ) ^ 2) • u) (h : mu ≠ 0) :
    blockH δ p 0 m *ᵥ
        Sum.elim u (((Eplus δ p mu : ℂ) - (1 + (δ : ℂ)) * p)⁻¹ • (m *ᵥ u)) =
      (Eplus δ p mu : ℂ) •
        Sum.elim u (((Eplus δ p mu : ℂ) - (1 + (δ : ℂ)) * p)⁻¹ • (m *ᵥ u)) :=
  exact_eigenvector δ p _ mu m u hu ((channel_iff δ p mu _).mpr (Or.inr rfl)) (Eplus_ne h)

/-- The case `μ = 0`: the state has no hidden component and energy exactly `p`, for all `δ`, `p`. -/
theorem uncoupled_eigenvector (δ p : ℝ) (m : Matrix k n ℂ) (u : n → ℂ)
    (hu : (mᴴ * m) *ᵥ u = 0) :
    m *ᵥ u = 0 ∧ blockH δ p 0 m *ᵥ Sum.elim u 0 = (p : ℂ) • Sum.elim u 0 := by
  have h := (conjTranspose_mul_self_mulVec_eq_zero m u).mp hu
  refine ⟨h, (blockH_eigen_iff_eom _ _ _ _ _ _ _).mpr ?_⟩
  simp [h]

/-- For `μ = 0` no state on the upper branch has an active component, so an uncoupled flavour
state has one energy and not two. -/
theorem uncoupled_no_upper_partner {δ p : ℝ} (hδp : 0 < δ * p) (m : Matrix k n ℂ) {u : n → ℂ}
    (hu0 : u ≠ 0) (S : k → ℂ) :
    blockH δ p 0 m *ᵥ Sum.elim u S ≠ (Eplus δ p 0 : ℂ) • Sum.elim u S := by
  intro h
  rw [Eplus_zero hδp.le] at h
  push_cast at h
  exact hu0 ((threshold_states δ p m hδp.ne' u S).mp h).1

/-- The columns of a diagonalising unitary matrix are eigenvectors. -/
theorem diag_column (M : Matrix n n ℂ) {U : Matrix n n ℂ} (hU : U ∈ unitaryGroup n ℂ) (d : n → ℂ)
    (hM : M = U * diagonal d * Uᴴ) (i : n) :
    M *ᵥ (fun a => U a i) = d i • (fun a => U a i) := by
  have hUU : Uᴴ * U = 1 := mem_unitaryGroup_iff'.mp hU
  have h : M * U = U * diagonal d := by
    rw [hM, Matrix.mul_assoc, hUU, Matrix.mul_one]
  ext a
  have := congrFun (congrFun h a) i
  rw [mul_diagonal] at this
  simp only [Pi.smul_apply, smul_eq_mul]
  rw [mul_comm, ← this]
  rfl

/-- The spectral theorem in the form `M = U diag(λ) U†`. -/
theorem hermitian_diagonalisation {M : Matrix n n ℂ} (hM : M.IsHermitian) :
    ∃ U ∈ unitaryGroup n ℂ, M = U * diagonal (fun i => (hM.eigenvalues i : ℂ)) * Uᴴ := by
  refine ⟨hM.eigenvectorUnitary, hM.eigenvectorUnitary.2, ?_⟩
  conv_lhs => rw [hM.spectral_theorem]
  rfl

/-- `m† m = U diag(μ_i²) U†` with `U` unitary and `μ_i ≥ 0`, for every coupling matrix. -/
theorem coupling_diagonalisation (m : Matrix k n ℂ) :
    ∃ U ∈ unitaryGroup n ℂ, ∃ mu : n → ℝ, (∀ i, 0 ≤ mu i) ∧
      mᴴ * m = U * diagonal (fun i => (mu i : ℂ) ^ 2) * Uᴴ := by
  have hP := posSemidef_conjTranspose_mul_self m
  obtain ⟨U, hU, h⟩ := hermitian_diagonalisation hP.1
  refine ⟨U, hU, fun i => √(hP.1.eigenvalues i), fun i => Real.sqrt_nonneg _, ?_⟩
  conv_lhs => rw [h]
  congr 3
  ext i
  rw [← ofReal_pow, Real.sq_sqrt (hP.eigenvalues_nonneg i)]

/-- **The flavour mixing is the same at every momentum** (sec:exact). One unitary `U` diagonalises
`m† m`, and for all `δ`, `p` with `δ p > 0` every column of that same `U` is the active part of an
exact eigenstate at `E₋(μ_i)`, and also at `E₊(μ_i)` if `μ_i ≠ 0`. No matter potential. -/
theorem mixing_independent_of_momentum (m : Matrix k n ℂ) :
    ∃ U ∈ unitaryGroup n ℂ, ∃ mu : n → ℝ, (∀ i, 0 ≤ mu i) ∧
      mᴴ * m = U * diagonal (fun i => (mu i : ℂ) ^ 2) * Uᴴ ∧
      ∀ (δ p : ℝ), 0 < δ * p → ∀ i : n,
        (∃ S : k → ℂ, blockH δ p 0 m *ᵥ Sum.elim (fun a => U a i) S =
          (Eminus δ p (mu i) : ℂ) • Sum.elim (fun a => U a i) S) ∧
        (mu i ≠ 0 → ∃ S : k → ℂ, blockH δ p 0 m *ᵥ Sum.elim (fun a => U a i) S =
          (Eplus δ p (mu i) : ℂ) • Sum.elim (fun a => U a i) S) := by
  obtain ⟨U, hU, mu, hmu, h⟩ := coupling_diagonalisation m
  refine ⟨U, hU, mu, hmu, h, fun δ p hδp i => ?_⟩
  have hu := diag_column _ hU _ h i
  exact ⟨⟨_, exact_eigenvector_Eminus δ p (mu i) m _ hu (Or.inl hδp)⟩,
    fun hi => ⟨_, exact_eigenvector_Eplus δ p (mu i) m _ hu hi⟩⟩

/-! ### The complete exact spectrum without matter -/

/-- The determinant of `U diag(d) U†`. -/
theorem det_unitary_conj {U : Matrix n n ℂ} (hU : U ∈ unitaryGroup n ℂ) (d : n → ℂ) :
    (U * diagonal d * Uᴴ).det = ∏ i, d i := by
  have hUU : Uᴴ * U = 1 := mem_unitaryGroup_iff'.mp hU
  rw [det_mul, mul_comm, ← det_mul, ← Matrix.mul_assoc, hUU, Matrix.one_mul, det_diagonal]

/-- The characteristic determinant of the full Hamiltonian factorises into the channels of eq:exact. -/
theorem char_det (δ p : ℝ) (m : Matrix k n ℂ) {U : Matrix n n ℂ} (hU : U ∈ unitaryGroup n ℂ)
    (mu : n → ℝ) (hm : mᴴ * m = U * diagonal (fun i => (mu i : ℂ) ^ 2) * Uᴴ) (E : ℂ)
    (hE : E ≠ (1 + (δ : ℂ)) * p) :
    (E - (1 + (δ : ℂ)) * p) ^ Fintype.card n * (E • 1 - blockH δ p 0 m).det =
      (E - (1 + (δ : ℂ)) * p) ^ Fintype.card k *
        ∏ i, ((E - p) * (E - (1 + (δ : ℂ)) * p) - (mu i : ℂ) ^ 2) := by
  have hD := sub_ne_zero.mpr hE
  have hUU : U * Uᴴ = 1 := mem_unitaryGroup_iff.mp hU
  rw [det_elimination δ p 0 m E hE, mul_left_comm]
  congr 1
  rw [← det_smul]
  have : (E - (1 + (δ : ℂ)) * p) • activeOp δ p 0 m E = U * diagonal
      (fun i => (E - p) * (E - (1 + (δ : ℂ)) * p) - (mu i : ℂ) ^ 2) * Uᴴ := by
    have hd : diagonal (fun i => (E - p) * (E - (1 + (δ : ℂ)) * p) - (mu i : ℂ) ^ 2) =
        ((E - p) * (E - (1 + (δ : ℂ)) * p)) • (1 : Matrix n n ℂ) -
          diagonal (fun i => (mu i : ℂ) ^ 2) := by
      rw [smul_one_eq_diagonal, diagonal_sub]
    rw [hd, Matrix.mul_sub, Matrix.sub_mul, ← hm, Matrix.mul_smul, Matrix.mul_one,
      Matrix.smul_mul, hUU]
    simp only [activeOp, selfEnergy, sub_zero, smul_sub, smul_smul, mul_inv_cancel₀ hD, one_smul]
    rw [← sub_smul]
    congr 2
    ring
  rw [this, det_unitary_conj hU]

/-- **The exact spectrum** for `V = 0`: apart from `E = (1 + δ) p`, which `threshold_states` covers,
the energies are exactly `E₋(μ_i)` and `E₊(μ_i)`. -/
theorem exact_spectrum (δ p : ℝ) (m : Matrix k n ℂ) {U : Matrix n n ℂ}
    (hU : U ∈ unitaryGroup n ℂ) (mu : n → ℝ)
    (hm : mᴴ * m = U * diagonal (fun i => (mu i : ℂ) ^ 2) * Uᴴ) (E : ℝ)
    (hE : E ≠ (1 + δ) * p) :
    (∃ w ≠ 0, blockH δ p 0 m *ᵥ w = (E : ℂ) • w) ↔
      ∃ i, E = Eminus δ p (mu i) ∨ E = Eplus δ p (mu i) := by
  have hE' : (E : ℂ) ≠ (1 + (δ : ℂ)) * p := by exact_mod_cast hE
  have hD := sub_ne_zero.mpr hE'
  have h1 : (∃ w ≠ 0, blockH δ p 0 m *ᵥ w = (E : ℂ) • w) ↔
      ((E : ℂ) • 1 - blockH δ p 0 m).det = 0 := by
    rw [← exists_mulVec_eq_zero_iff]
    refine exists_congr fun w => and_congr_right fun _ => ?_
    rw [sub_mulVec, smul_mulVec, one_mulVec, sub_eq_zero, eq_comm]
  have h2 := char_det δ p m hU mu hm E hE'
  have h3 : ((E : ℂ) • 1 - blockH δ p 0 m).det = 0 ↔
      ∏ i, (((E : ℂ) - p) * (E - (1 + (δ : ℂ)) * p) - (mu i : ℂ) ^ 2) = 0 := by
    constructor
    · intro h; rw [h, mul_zero] at h2
      exact (mul_eq_zero.mp h2.symm).resolve_left (pow_ne_zero _ hD)
    · intro h; rw [h, mul_zero] at h2
      exact (mul_eq_zero.mp h2).resolve_left (pow_ne_zero _ hD)
  rw [h1, h3, Finset.prod_eq_zero_iff]
  simp only [Finset.mem_univ, true_and, ← channel_iff, sub_eq_zero]
  refine exists_congr fun i => ?_
  norm_cast

/-! ### Effective Hamiltonian (eq:Heff) -/

/-- The effective mass-squared matrix of eq:Heff, `M² = -(2/δ) m† m`. -/
noncomputable def Msq (δ : ℝ) (m : Matrix k n ℂ) : Matrix n n ℂ := (-(2 / (δ : ℂ))) • (mᴴ * m)

/-- The effective Hamiltonian of eq:Heff, `p + V - m† m / (δ p)`. -/
noncomputable def Heff (δ p : ℝ) (V : Matrix n n ℂ) (m : Matrix k n ℂ) : Matrix n n ℂ :=
  (p : ℂ) • 1 + V - (1 / ((δ : ℂ) * p)) • (mᴴ * m)

/-- The usual Hamiltonian of ordinary ultrarelativistic massive neutrinos, `p + V + M²/(2p)`. -/
noncomputable def Hmass (p : ℝ) (V M2 : Matrix n n ℂ) : Matrix n n ℂ :=
  (p : ℂ) • 1 + V + (1 / (2 * (p : ℂ))) • M2

/-- `Heff` is the exact reduced operator with the self-energy evaluated at `E = p`. -/
theorem Heff_eq_onShell (δ p : ℝ) (V : Matrix n n ℂ) (m : Matrix k n ℂ) :
    Heff δ p V m = (p : ℂ) • 1 + V + selfEnergy δ p m p := by
  have h : ((p : ℂ) - (1 + (δ : ℂ)) * p)⁻¹ = -(1 / ((δ : ℂ) * p)) := by
    rw [show (p : ℂ) - (1 + (δ : ℂ)) * p = -((δ : ℂ) * p) by ring, inv_neg, one_div]
  rw [Heff, selfEnergy, h, neg_smul, sub_eq_add_neg]

/-- The second equality of eq:Heff: `p + V - m† m/(δ p) = p + V + M²/(2p)`. -/
theorem Heff_eq_Hmass (δ p : ℝ) (V : Matrix n n ℂ) (m : Matrix k n ℂ) :
    Heff δ p V m = Hmass p V (Msq δ m) := by
  rw [Heff, Hmass, Msq, smul_smul, sub_eq_add_neg, ← neg_smul]
  congr 2
  simp only [one_div, mul_inv]
  ring

/-- The expansion before eq:Heff with its exact remainder: at `E = p + ε` the self-energy is
`M²/(2p)` plus `ε/(ε - δ p)` times `m† m/(δ p)`. -/
theorem selfEnergy_expansion (δ p ε : ℝ) (m : Matrix k n ℂ) (hx : δ * p ≠ 0) (hε : ε ≠ δ * p) :
    selfEnergy δ p m ((p : ℂ) + ε) = (1 / (2 * (p : ℂ))) • Msq δ m +
      (((ε : ℂ) / (ε - δ * p)) * (1 / (δ * p))) • (mᴴ * m) := by
  have hx' : (δ : ℂ) * p ≠ 0 := by exact_mod_cast hx
  have hδ : (δ : ℂ) ≠ 0 := left_ne_zero_of_mul hx'
  have hp : (p : ℂ) ≠ 0 := right_ne_zero_of_mul hx'
  have h1 : (ε : ℂ) - δ * p ≠ 0 := sub_ne_zero.mpr (by exact_mod_cast hε)
  rw [selfEnergy, Msq, smul_smul, ← add_smul]
  congr 1
  rw [show (p : ℂ) + ε - (1 + (δ : ℂ)) * p = ε - δ * p by ring]
  field_simp
  ring

/-- `M²` is Hermitian. -/
theorem Msq_isHermitian (δ : ℝ) (m : Matrix k n ℂ) : (Msq δ m).IsHermitian := by
  simp [IsHermitian, Msq, conjTranspose_smul]

/-- For `δ > 0`, `-M²` is positive semidefinite. -/
theorem neg_Msq_posSemidef {δ : ℝ} (hδ : 0 < δ) (m : Matrix k n ℂ) :
    (-(Msq δ m)).PosSemidef := by
  have h : -(Msq δ m) = (2 / (δ : ℂ)) • (mᴴ * m) := by rw [Msq, neg_smul, neg_neg]
  rw [h]
  refine (posSemidef_conjTranspose_mul_self m).smul ?_
  have : (0 : ℝ) ≤ 2 / δ := by positivity
  exact_mod_cast this

/-- For `δ > 0`, every real `λ` with `M² u = λ u`, `u ≠ 0`, satisfies `λ ≤ 0`. -/
theorem Msq_eigenvalue_nonpos {δ : ℝ} (hδ : 0 < δ) (m : Matrix k n ℂ) {lam : ℝ} {u : n → ℂ}
    (hu : u ≠ 0) (h : Msq δ m *ᵥ u = (lam : ℂ) • u) : lam ≤ 0 := by
  have h1 := (neg_Msq_posSemidef hδ m).dotProduct_mulVec_nonneg u
  rw [neg_mulVec, h, dotProduct_neg, dotProduct_smul, smul_eq_mul] at h1
  have h2 : 0 < star u ⬝ᵥ u := dotProduct_star_self_pos_iff.mpr hu
  by_contra hl
  have h3 : (0 : ℂ) < lam := by exact_mod_cast not_le.mp hl
  have h4 := mul_pos h3 h2
  have h5 := add_pos_of_pos_of_nonneg h4 h1
  simp at h5

/-- **For `δ > 0` all eigenvalues of `M²` are `≤ 0`** (text below eq:Heff). -/
theorem Msq_eigenvalues_nonpos {δ : ℝ} (hδ : 0 < δ) (m : Matrix k n ℂ) (i : n) :
    (Msq_isHermitian δ m).eigenvalues i ≤ 0 := by
  refine Msq_eigenvalue_nonpos hδ m (u := (Msq_isHermitian δ m).eigenvectorBasis i) ?_ ?_
  · intro h
    apply (Msq_isHermitian δ m).eigenvectorBasis.orthonormal.ne_zero i
    ext a; exact congrFun h a
  · exact (Msq_isHermitian δ m).mulVec_eigenvectorBasis i

/-! ### Mass-basis form, splittings and the portal (eq:split, eq:portal) -/

/-- `M² = U diag(-2 μ_i²/δ) U†` with the same `U` as for `m† m`. -/
theorem Msq_diagonal (δ : ℝ) (m : Matrix k n ℂ) {U : Matrix n n ℂ} (mu : n → ℝ)
    (hm : mᴴ * m = U * diagonal (fun i => (mu i : ℂ) ^ 2) * Uᴴ) :
    Msq δ m = U * diagonal (fun i => ((-(2 * mu i ^ 2 / δ) : ℝ) : ℂ)) * Uᴴ := by
  have hd : diagonal (fun i => ((-(2 * mu i ^ 2 / δ) : ℝ) : ℂ)) =
      (-(2 / (δ : ℂ))) • diagonal (fun i => (mu i : ℂ) ^ 2) := by
    rw [← diagonal_smul]
    congr 1; ext i
    simp only [Pi.smul_apply, smul_eq_mul]
    push_cast
    ring
  rw [Msq, hm, hd, Matrix.mul_smul, Matrix.smul_mul]

/-- Eq:split: `Δm²_ij = M_i² - M_j² = (2/δ)(μ_j² - μ_i²)`. -/
theorem splitting (δ mi mj : ℝ) :
    -(2 * mi ^ 2 / δ) - -(2 * mj ^ 2 / δ) = 2 / δ * (mj ^ 2 - mi ^ 2) := by ring

/-- The order is inverted for `δ > 0`: the more strongly coupled state has the lower `M²`. -/
theorem order_inverted {δ : ℝ} (hδ : 0 < δ) (mi mj : ℝ) :
    -(2 * mj ^ 2 / δ) < -(2 * mi ^ 2 / δ) ↔ mi ^ 2 < mj ^ 2 := by
  rw [neg_lt_neg_iff, div_lt_div_iff_of_pos_right hδ]
  constructor <;> intro h <;> linarith

/-- Eq:portal, normal ordering: the stated couplings give the splittings `d21` and `d31`. The
hypotheses `h0`, `h1`, `h2` can be met by real couplings if `δ > 0` and `0 ≤ d21 ≤ d31`; see
`AetherSeesaw.portal_normal` in the one-channel file, which constructs them. -/
theorem portal_normal {δ : ℝ} (hδ : δ ≠ 0) (μ0 d21 d31 : ℝ) (mu : Fin 3 → ℝ)
    (h0 : mu 0 ^ 2 = δ / 2 * (μ0 ^ 2 + d31)) (h1 : mu 1 ^ 2 = δ / 2 * (μ0 ^ 2 + (d31 - d21)))
    (h2 : mu 2 ^ 2 = δ / 2 * (μ0 ^ 2 + 0)) :
    -(2 * mu 1 ^ 2 / δ) - -(2 * mu 0 ^ 2 / δ) = d21 ∧
      -(2 * mu 2 ^ 2 / δ) - -(2 * mu 0 ^ 2 / δ) = d31 := by
  rw [h0, h1, h2]
  constructor <;> field_simp <;> ring

/-- Eq:portal, inverted ordering (`d31 < 0`): the stated couplings give `d21` and `d31`. -/
theorem portal_inverted {δ : ℝ} (hδ : δ ≠ 0) (μ0 d21 d31 : ℝ) (hd : d31 < 0) (mu : Fin 3 → ℝ)
    (h0 : mu 0 ^ 2 = δ / 2 * (μ0 ^ 2 + d21)) (h1 : mu 1 ^ 2 = δ / 2 * (μ0 ^ 2 + 0))
    (h2 : mu 2 ^ 2 = δ / 2 * (μ0 ^ 2 + (|d31| + d21))) :
    -(2 * mu 1 ^ 2 / δ) - -(2 * mu 0 ^ 2 / δ) = d21 ∧
      -(2 * mu 2 ^ 2 / δ) - -(2 * mu 0 ^ 2 / δ) = d31 := by
  rw [h0, h1, h2, abs_of_neg hd]
  constructor <;> field_simp <;> ring

/-! ### Oscillation: equivalence with ordinary massive neutrinos -/

/-- The evolution operator `exp(-i H L)`. -/
noncomputable def amp (H : Matrix n n ℂ) (L : ℝ) : Matrix n n ℂ :=
  NormedSpace.exp ((-(I * L)) • H)

/-- The probability `P(ν_a → ν_b)` after distance `L`. -/
noncomputable def prob (H : Matrix n n ℂ) (L : ℝ) (a b : n) : ℝ := ‖amp H L b a‖ ^ 2

/-- The evolution operator of a diagonal Hamiltonian. -/
theorem amp_diagonal (d : n → ℂ) (L : ℝ) :
    amp (diagonal d) L = diagonal (fun i => cexp (-(I * L) * d i)) := by
  rw [amp, ← diagonal_smul, exp_diagonal]
  congr 1; ext i
  rw [Pi.coe_exp, Complex.exp_eq_exp_ℂ]
  rfl

/-- A shift of the Hamiltonian by a real multiple of the identity is a global phase. -/
theorem amp_add_smul_one (H : Matrix n n ℂ) (c : ℝ) (L : ℝ) :
    amp (H + (c : ℂ) • 1) L = cexp (-(I * (c * L : ℝ))) • amp H L := by
  have h1 : (-(I * L)) • (H + (c : ℂ) • 1) = (-(I * L)) • ((c : ℂ) • (1 : Matrix n n ℂ)) +
      (-(I * L)) • H := by rw [smul_add, add_comm]
  have hc : Commute ((-(I * L)) • ((c : ℂ) • (1 : Matrix n n ℂ))) ((-(I * L)) • H) :=
    (((Commute.one_left H).smul_left _).smul_left _).smul_right _
  have h2 : NormedSpace.exp ((-(I * L)) • ((c : ℂ) • (1 : Matrix n n ℂ))) =
      cexp (-(I * (c * L : ℝ))) • 1 := by
    have := amp_diagonal (fun _ : n => (c : ℂ)) L
    rw [amp, ← smul_one_eq_diagonal] at this
    rw [this, smul_one_eq_diagonal]
    congr 1; ext i
    congr 1; push_cast; ring
  rw [amp, h1, exp_add_of_commute _ _ hc, h2, Matrix.smul_mul, Matrix.one_mul, amp]

/-- A shift of the Hamiltonian by a real multiple of the identity does not change probabilities. -/
theorem prob_add_smul_one (H : Matrix n n ℂ) (c : ℝ) (L : ℝ) (a b : n) :
    prob (H + (c : ℂ) • 1) L a b = prob H L a b := by
  rw [prob, amp_add_smul_one, Matrix.smul_apply, smul_eq_mul, norm_mul, prob]
  rw [show -(I * ((c * L : ℝ) : ℂ)) = ((-(c * L) : ℝ) : ℂ) * I by push_cast; ring,
    norm_exp_ofReal_mul_I, one_mul]

/-- The evolution operator of a Hermitian Hamiltonian is unitary. -/
theorem amp_unitary {H : Matrix n n ℂ} (hH : H.IsHermitian) (L : ℝ) :
    (amp H L)ᴴ * amp H L = 1 := by
  have h : (amp H L)ᴴ = NormedSpace.exp (-((-(I * L)) • H)) := by
    rw [amp, ← exp_conjTranspose, conjTranspose_smul, hH.eq, ← neg_smul]
    congr 2
    simp
  rw [h, amp, Matrix.exp_neg, nonsing_inv_mul]
  exact (isUnit_iff_isUnit_det _).mp (Matrix.isUnit_exp _)

/-- Probabilities sum to one. -/
theorem sum_prob_eq_one {H : Matrix n n ℂ} (hH : H.IsHermitian) (L : ℝ) (a : n) :
    ∑ b, prob H L a b = 1 := by
  have h := congrFun (congrFun (amp_unitary hH L) a) a
  rw [Matrix.mul_apply, Matrix.one_apply_eq] at h
  have h2 : ∀ b, (amp H L)ᴴ a b * amp H L b a = ((prob H L a b : ℝ) : ℂ) := by
    intro b
    rw [conjTranspose_apply, prob, ← starRingEnd_apply, ← normSq_eq_conj_mul_self,
      normSq_eq_norm_sq]
  simp only [h2] at h
  exact_mod_cast h

/-- A common offset of all masses squared shifts the Hamiltonian by a multiple of the identity. -/
theorem Hmass_shift (p c : ℝ) (V M2 : Matrix n n ℂ) :
    Hmass p V (M2 + (c : ℂ) • 1) = Hmass p V M2 + ((c / (2 * p) : ℝ) : ℂ) • 1 := by
  rw [Hmass, Hmass, smul_add, smul_smul, ← add_assoc]
  congr 2
  push_cast; ring

/-- The amplitude of the effective theory equals that of ordinary neutrinos with mass-squared
matrix `M² + c`, up to a global phase, for every real `c`. -/
theorem amp_eq_massive (δ p L c : ℝ) (V : Matrix n n ℂ) (m : Matrix k n ℂ) :
    amp (Hmass p V (Msq δ m + (c : ℂ) • 1)) L =
      cexp (-(I * (c / (2 * p) * L : ℝ))) • amp (Heff δ p V m) L := by
  rw [Hmass_shift, amp_add_smul_one, Heff_eq_Hmass]

/-- **Physical equivalence.** For every real `c` and every matter potential `V`, the effective
Hamiltonian gives exactly the probabilities of ordinary neutrinos with mass-squared matrix `M² + c`. -/
theorem prob_eq_massive (δ p L c : ℝ) (V : Matrix n n ℂ) (m : Matrix k n ℂ) (a b : n) :
    prob (Heff δ p V m) L a b = prob (Hmass p V (Msq δ m + (c : ℂ) • 1)) L a b := by
  rw [Hmass_shift, prob_add_smul_one, Heff_eq_Hmass]

/-- Adding `c` times the identity shifts the eigenvalues in `U diag(d) U†`. -/
theorem conj_add_smul_one {U : Matrix n n ℂ} (hU : U ∈ unitaryGroup n ℂ) (d : n → ℝ) (c : ℝ) :
    U * diagonal (fun i => (d i : ℂ)) * Uᴴ + (c : ℂ) • 1 =
      U * diagonal (fun i => ((d i + c : ℝ) : ℂ)) * Uᴴ := by
  have hUU : U * Uᴴ = 1 := mem_unitaryGroup_iff.mp hU
  have hd : diagonal (fun i => ((d i + c : ℝ) : ℂ)) =
      diagonal (fun i => (d i : ℂ)) + (c : ℂ) • 1 := by
    rw [smul_one_eq_diagonal, diagonal_add]
    congr 1; ext i; push_cast; rfl
  rw [hd, Matrix.mul_add, Matrix.add_mul, Matrix.mul_smul, Matrix.mul_one, Matrix.smul_mul, hUU]

/-- `U diag(d) U†` is positive semidefinite if all `d_i ≥ 0`. -/
theorem conj_posSemidef (U : Matrix n n ℂ) (d : n → ℝ) (hd : ∀ i, 0 ≤ d i) :
    (U * diagonal (fun i => (d i : ℂ)) * Uᴴ).PosSemidef := by
  refine PosSemidef.mul_mul_conjTranspose_same ?_ U
  rw [posSemidef_diagonal_iff]
  intro i; exact_mod_cast hd i

/-- **Equivalence with real masses.** For every coupling there is an offset `c ≥ 0` such that all
masses squared of `M² + c` are nonnegative and all probabilities agree, at every momentum, distance
and (constant) matter potential. -/
theorem equivalent_to_massive_neutrinos (δ : ℝ) (m : Matrix k n ℂ) :
    ∃ c : ℝ, 0 ≤ c ∧ (Msq δ m + (c : ℂ) • 1).PosSemidef ∧
      ∀ (p L : ℝ) (V : Matrix n n ℂ) (a b : n),
        prob (Heff δ p V m) L a b = prob (Hmass p V (Msq δ m + (c : ℂ) • 1)) L a b := by
  obtain ⟨U, hU, mu, -, hm⟩ := coupling_diagonalisation m
  have hM := Msq_diagonal δ m mu hm
  refine ⟨∑ i, |(-(2 * mu i ^ 2 / δ))|, Finset.sum_nonneg fun i _ => abs_nonneg _, ?_,
    fun p L V a b => prob_eq_massive δ p L _ V m a b⟩
  rw [hM, conj_add_smul_one hU]
  refine conj_posSemidef U _ fun i => ?_
  have h1 := Finset.single_le_sum (f := fun i => |(-(2 * mu i ^ 2 / δ))|)
    (fun i _ => abs_nonneg _) (Finset.mem_univ i)
  have h2 := neg_abs_le (-(2 * mu i ^ 2 / δ))
  linarith

/-- Unitary change of basis in the evolution operator. -/
theorem amp_conj {U : Matrix n n ℂ} (hU : U ∈ unitaryGroup n ℂ) (D : Matrix n n ℂ) (L : ℝ) :
    amp (U * D * Uᴴ) L = U * amp D L * Uᴴ := by
  have hUU : U * Uᴴ = 1 := mem_unitaryGroup_iff.mp hU
  have hinv : U⁻¹ = Uᴴ := inv_eq_right_inv hUU
  have hu : IsUnit U := IsUnit.of_mul_eq_one _ hUU
  rw [amp, amp, ← hinv, ← exp_conj U _ hu, Matrix.mul_smul, Matrix.smul_mul]

/-- The probability of ordinary massive neutrinos in the mass basis. -/
theorem prob_mass_basis {U : Matrix n n ℂ} (hU : U ∈ unitaryGroup n ℂ) (M2 : n → ℝ)
    (p L : ℝ) (a b : n) :
    prob (Hmass p 0 (U * diagonal (fun i => (M2 i : ℂ)) * Uᴴ)) L a b =
      ‖∑ i, U b i * cexp (-(I * (M2 i * L / (2 * p) : ℝ))) * star (U a i)‖ ^ 2 := by
  have h1 : Hmass p 0 (U * diagonal (fun i => (M2 i : ℂ)) * Uᴴ) =
      U * diagonal (fun i => ((M2 i / (2 * p) : ℝ) : ℂ)) * Uᴴ + (p : ℂ) • 1 := by
    have hd : diagonal (fun i => ((M2 i / (2 * p) : ℝ) : ℂ)) =
        (1 / (2 * (p : ℂ))) • diagonal (fun i => (M2 i : ℂ)) := by
      rw [← diagonal_smul]; congr 1; ext i
      simp only [Pi.smul_apply, smul_eq_mul]; push_cast; ring
    rw [Hmass, hd, Matrix.mul_smul, Matrix.smul_mul, add_zero, add_comm]
  rw [h1, prob_add_smul_one, prob, amp_conj hU, amp_diagonal]
  congr 2
  rw [Matrix.mul_apply]
  refine Finset.sum_congr rfl fun i _ => ?_
  rw [mul_diagonal, conjTranspose_apply]
  congr 3
  push_cast; ring

/-- The first line of the probability formula after eq:portal, with `M_i² = -2 μ_i²/δ` and `p` for
the paper's `E`. -/
theorem theory_prob_formula (δ p L : ℝ) (m : Matrix k n ℂ) {U : Matrix n n ℂ}
    (hU : U ∈ unitaryGroup n ℂ) (mu : n → ℝ)
    (hm : mᴴ * m = U * diagonal (fun i => (mu i : ℂ) ^ 2) * Uᴴ) (a b : n) :
    prob (Heff δ p 0 m) L a b =
      ‖∑ i, U b i * cexp (-(I * (-(2 * mu i ^ 2 / δ) * L / (2 * p) : ℝ))) * star (U a i)‖ ^ 2 := by
  rw [Heff_eq_Hmass, Msq_diagonal δ m mu hm, prob_mass_basis hU]

/-! ### Converse: every ordinary mass-squared matrix is reproduced -/

/-- **Converse.** For `δ > 0`, every Hermitian mass-squared matrix `M` is reproduced, up to a
multiple of the identity, by a square coupling matrix, with equal probabilities for every `p`, `L`,
`V`. -/
theorem exists_coupling_of_hermitian {δ : ℝ} (hδ : 0 < δ) {M : Matrix n n ℂ}
    (hM : M.IsHermitian) :
    ∃ (m : Matrix n n ℂ) (c : ℝ), m.PosSemidef ∧ Msq δ m = M + (c : ℂ) • 1 ∧
      ∀ (p L : ℝ) (V : Matrix n n ℂ) (a b : n),
        prob (Heff δ p V m) L a b = prob (Hmass p V M) L a b := by
  obtain ⟨U, hU, hd⟩ := hermitian_diagonalisation hM
  have hUU : Uᴴ * U = 1 := mem_unitaryGroup_iff'.mp hU
  set lam := hM.eigenvalues
  set c := ∑ i, |lam i|
  have hc : ∀ i, 0 ≤ c - lam i := fun i => by
    have h1 := Finset.single_le_sum (f := fun i => |lam i|) (fun i _ => abs_nonneg _)
      (Finset.mem_univ i)
    have h2 := le_abs_self (lam i)
    linarith
  set r : n → ℝ := fun i => √(δ / 2 * (c - lam i))
  have hr : ∀ i, r i ^ 2 = δ / 2 * (c - lam i) := fun i =>
    Real.sq_sqrt (mul_nonneg (by positivity) (hc i))
  set m := U * diagonal (fun i => (r i : ℂ)) * Uᴴ with hmdef
  have hmP : m.PosSemidef := conj_posSemidef U r fun i => Real.sqrt_nonneg _
  have hmm : mᴴ * m = U * diagonal (fun i => (r i : ℂ) ^ 2) * Uᴴ := by
    rw [hmP.1.eq, hmdef]
    calc U * diagonal (fun i => (r i : ℂ)) * Uᴴ * (U * diagonal (fun i => (r i : ℂ)) * Uᴴ)
        = U * diagonal (fun i => (r i : ℂ)) * (Uᴴ * U) * diagonal (fun i => (r i : ℂ)) * Uᴴ := by
          simp only [Matrix.mul_assoc]
      _ = _ := by
          rw [hUU, Matrix.mul_one, Matrix.mul_assoc U, diagonal_mul_diagonal]
          congr 3; ext i; ring
  have hMsq : Msq δ m = M + ((-c : ℝ) : ℂ) • 1 := by
    rw [Msq_diagonal δ m r hmm]
    conv_rhs => rw [hd, conj_add_smul_one hU]
    congr 3; ext i
    rw [hr]
    congr 1
    field_simp
    ring
  refine ⟨m, -c, hmP, hMsq, fun p L V a b => ?_⟩
  rw [Heff_eq_Hmass, hMsq, Hmass_shift, prob_add_smul_one]

/-- **One hidden state fewer is enough** ("two `S` fields suffice if `μ₀² = 0`"). For `δ > 0` and
`N + 1` flavours, `N` hidden states reproduce every Hermitian `M`, with offset equal to its largest
eigenvalue. -/
theorem exists_coupling_one_fewer {N : ℕ} {δ : ℝ} (hδ : 0 < δ)
    {M : Matrix (Fin (N + 1)) (Fin (N + 1)) ℂ} (hM : M.IsHermitian) :
    ∃ (m : Matrix (Fin N) (Fin (N + 1)) ℂ) (c : ℝ),
      (∃ i, c = hM.eigenvalues i) ∧ (∀ i, hM.eigenvalues i ≤ c) ∧
      Msq δ m = M + ((-c : ℝ) : ℂ) • 1 ∧
      ∀ (p L : ℝ) (V : Matrix (Fin (N + 1)) (Fin (N + 1)) ℂ) (a b : Fin (N + 1)),
        prob (Heff δ p V m) L a b = prob (Hmass p V M) L a b := by
  obtain ⟨U, hU, hd⟩ := hermitian_diagonalisation hM
  set lam := hM.eigenvalues
  obtain ⟨i₀, -, hi₀⟩ := Finset.exists_max_image Finset.univ lam Finset.univ_nonempty
  have hc : ∀ i, 0 ≤ lam i₀ - lam i := fun i => sub_nonneg.mpr (hi₀ i (Finset.mem_univ i))
  set r : Fin (N + 1) → ℝ := fun i => √(δ / 2 * (lam i₀ - lam i))
  have hr : ∀ i, r i ^ 2 = δ / 2 * (lam i₀ - lam i) := fun i =>
    Real.sq_sqrt (mul_nonneg (by positivity) (hc i))
  have hr0 : r i₀ = 0 := by simp [r]
  let m : Matrix (Fin N) (Fin (N + 1)) ℂ :=
    of fun j a => (r (i₀.succAbove j) : ℂ) * star (U a (i₀.succAbove j))
  have hmm : mᴴ * m = U * diagonal (fun i => (r i : ℂ) ^ 2) * Uᴴ := by
    ext a b
    rw [Matrix.mul_apply, Matrix.mul_apply, Fin.sum_univ_succAbove _ i₀]
    rw [mul_diagonal, hr0]
    simp only [ofReal_zero, ne_eq, OfNat.ofNat_ne_zero, not_false_eq_true, zero_pow, mul_zero,
      zero_mul, zero_add]
    refine Finset.sum_congr rfl fun j _ => ?_
    simp only [m, conjTranspose_apply, of_apply, mul_diagonal, star_mul', star_star]
    have : star ((r (i₀.succAbove j) : ℂ)) = r (i₀.succAbove j) := conj_ofReal _
    rw [this]
    ring
  have hMsq : Msq δ m = M + ((-(lam i₀) : ℝ) : ℂ) • 1 := by
    rw [Msq_diagonal δ m r hmm]
    conv_rhs => rw [hd, conj_add_smul_one hU]
    congr 3; ext i
    rw [hr]
    congr 1
    field_simp
    ring
  refine ⟨m, lam i₀, ⟨i₀, rfl⟩, fun i => hi₀ i (Finset.mem_univ i), hMsq, fun p L V a b => ?_⟩
  rw [Heff_eq_Hmass, hMsq, Hmass_shift, prob_add_smul_one]

/-- **Fewer is not enough.** If `M` has distinct eigenvalues and `Msq δ m = M + c`, then the number of
hidden states is at least the number of flavours minus one. -/
theorem hidden_states_lower_bound (δ c : ℝ) {M : Matrix n n ℂ} (hM : M.IsHermitian)
    (hdist : Function.Injective hM.eigenvalues) (m : Matrix k n ℂ)
    (h : Msq δ m = M + (c : ℂ) • 1) : Fintype.card n ≤ Fintype.card k + 1 := by
  obtain ⟨U, hU, hd⟩ := hermitian_diagonalisation hM
  have hUU : U * Uᴴ = 1 := mem_unitaryGroup_iff.mp hU
  have hU1 : IsUnit U.det := (isUnit_iff_isUnit_det _).mp (IsUnit.of_mul_eq_one _ hUU)
  have hU2 : IsUnit Uᴴ.det := by rw [det_conjTranspose]; exact hU1.star
  have h1 : (Msq δ m).rank ≤ Fintype.card k := by
    have : Msq δ m = ((-(2 / (δ : ℂ))) • mᴴ) * m := by rw [Msq, Matrix.smul_mul]
    rw [this]
    exact (rank_mul_le_left _ _).trans (rank_le_card_width _)
  have h2 : (Msq δ m).rank = Fintype.card {i // ((hM.eigenvalues i + c : ℝ) : ℂ) ≠ 0} := by
    rw [h]
    conv_lhs => rw [hd, conj_add_smul_one hU]
    rw [rank_mul_eq_left_of_isUnit_det _ _ hU2, rank_mul_eq_right_of_isUnit_det _ _ hU1,
      Matrix.rank_diagonal]
  have h3 : Fintype.card {i // ¬ ((hM.eigenvalues i + c : ℝ) : ℂ) ≠ 0} ≤ 1 := by
    rw [Fintype.card_le_one_iff]
    rintro ⟨i, hi⟩ ⟨j, hj⟩
    have hi' : hM.eigenvalues i + c = 0 := by exact_mod_cast not_not.mp hi
    have hj' : hM.eigenvalues j + c = 0 := by exact_mod_cast not_not.mp hj
    exact Subtype.ext (hdist (by linarith))
  have h4 := Fintype.card_subtype_compl (fun i => ((hM.eigenvalues i + c : ℝ) : ℂ) ≠ 0)
  have h5 := Fintype.card_subtype_le (fun i => ((hM.eigenvalues i + c : ℝ) : ℂ) ≠ 0)
  omega

/-- One hidden state cannot give three flavours three distinct masses squared. -/
theorem three_flavours_need_two_hidden (δ c : ℝ) {M : Matrix (Fin 3) (Fin 3) ℂ}
    (hM : M.IsHermitian) (hdist : Function.Injective hM.eigenvalues)
    (m : Matrix (Fin 1) (Fin 3) ℂ) : Msq δ m ≠ M + (c : ℂ) • 1 := by
  intro h
  have := hidden_states_lower_bound δ c hM hdist m h
  simp at this

/-- Every unitary mixing matrix and every set of masses squared of ordinary neutrinos is
reproduced by some coupling with one hidden state fewer than flavours, in vacuum. -/
theorem any_pmns_reproduced {N : ℕ} {δ : ℝ} (hδ : 0 < δ)
    {U : Matrix (Fin (N + 1)) (Fin (N + 1)) ℂ} (hU : U ∈ unitaryGroup (Fin (N + 1)) ℂ)
    (M2 : Fin (N + 1) → ℝ) :
    ∃ m : Matrix (Fin N) (Fin (N + 1)) ℂ, ∀ (p L : ℝ) (a b : Fin (N + 1)),
      prob (Heff δ p 0 m) L a b =
        ‖∑ i, U b i * cexp (-(I * (M2 i * L / (2 * p) : ℝ))) * star (U a i)‖ ^ 2 := by
  have hM : (U * diagonal (fun i => (M2 i : ℂ)) * Uᴴ).IsHermitian := by
    refine isHermitian_mul_mul_conjTranspose U ?_
    rw [isHermitian_diagonal_iff]
    intro i; exact conj_ofReal _
  obtain ⟨m, c, -, -, -, h⟩ := exists_coupling_one_fewer hδ hM
  exact ⟨m, fun p L a b => by rw [h, prob_mass_basis hU]⟩

/-! ### Size of the correction to the effective Hamiltonian -/

/-- The eigenvectors of `m† m` are eigenvectors of `Heff` with energy `p - μ²/(δ p)`. -/
theorem Heff_eigenvector (δ p mu : ℝ) (m : Matrix k n ℂ) (u : n → ℂ)
    (hu : (mᴴ * m) *ᵥ u = ((mu : ℂ) ^ 2) • u) :
    Heff δ p 0 m *ᵥ u = ((p - mu ^ 2 / (δ * p) : ℝ) : ℂ) • u := by
  rw [Heff, add_zero, sub_mulVec, smul_mulVec, smul_mulVec, one_mulVec, hu, smul_smul, ← sub_smul]
  congr 1
  push_cast; ring

/-- An energy error `E - E'` changes the phase factor by at most `|E - E'| |L|`. -/
theorem phase_error (E E' L : ℝ) :
    ‖cexp (-(I * (E * L : ℝ))) - cexp (-(I * (E' * L : ℝ)))‖ ≤ |E - E'| * |L| := by
  have h : cexp (-(I * (E * L : ℝ))) - cexp (-(I * (E' * L : ℝ))) =
      cexp (((-(E' * L) : ℝ) : ℂ) * I) * (cexp (I * ((-((E - E') * L) : ℝ) : ℂ)) - 1) := by
    rw [mul_sub, ← Complex.exp_add, mul_one]
    congr 2 <;> · push_cast; ring
  rw [h, norm_mul, norm_exp_ofReal_mul_I, one_mul]
  refine Real.norm_exp_I_mul_ofReal_sub_one_le.trans ?_
  rw [Real.norm_eq_abs, abs_neg, abs_mul]

/-- **Exact energies against `Heff`** (`V = 0`, `δ p > 0`). With one momentum-independent `U`, the
exact neutrino-branch energies exceed the eigenvalues of `Heff` by at most `μ_i⁴/(δ p)³`, and the
phase factors differ by at most this times `|L|`. This does not bound the leakage into `S`. -/
theorem exact_vs_effective (m : Matrix k n ℂ) :
    ∃ U ∈ unitaryGroup n ℂ, ∃ mu : n → ℝ, (∀ i, 0 ≤ mu i) ∧
      mᴴ * m = U * diagonal (fun i => (mu i : ℂ) ^ 2) * Uᴴ ∧
      ∀ (δ p : ℝ), 0 < δ * p → ∀ i : n,
        (∃ S : k → ℂ, blockH δ p 0 m *ᵥ Sum.elim (fun a => U a i) S =
          (Eminus δ p (mu i) : ℂ) • Sum.elim (fun a => U a i) S) ∧
        Heff δ p 0 m *ᵥ (fun a => U a i) =
          ((p - mu i ^ 2 / (δ * p) : ℝ) : ℂ) • (fun a => U a i) ∧
        0 ≤ Eminus δ p (mu i) - (p - mu i ^ 2 / (δ * p)) ∧
        Eminus δ p (mu i) - (p - mu i ^ 2 / (δ * p)) ≤ mu i ^ 4 / (δ * p) ^ 3 ∧
        ∀ L : ℝ, ‖cexp (-(I * (Eminus δ p (mu i) * L : ℝ))) -
            cexp (-(I * ((p - mu i ^ 2 / (δ * p)) * L : ℝ)))‖ ≤
          mu i ^ 4 / (δ * p) ^ 3 * |L| := by
  obtain ⟨U, hU, mu, hmu, h, H⟩ := mixing_independent_of_momentum m
  refine ⟨U, hU, mu, hmu, h, fun δ p hδp i => ?_⟩
  obtain ⟨hb1, hb2⟩ := Eminus_bounds (mu i) hδp
  refine ⟨(H δ p hδp i).1, Heff_eigenvector δ p (mu i) m _ (diag_column _ hU _ h i),
    hb1, hb2, fun L => ?_⟩
  refine (phase_error _ _ L).trans ?_
  rw [abs_of_nonneg hb1]
  exact mul_le_mul_of_nonneg_right hb2 (abs_nonneg L)

/-! ### The standard probability formula -/

/-- A symmetric double sum with zero diagonal is twice its lower triangle. -/
theorem sum_symm_offdiag {N : ℕ} (f : Fin N → Fin N → ℝ) (hs : ∀ i j, f i j = f j i)
    (h0 : ∀ i, f i i = 0) :
    ∑ i, ∑ j, f i j = 2 * ∑ i, ∑ j with j < i, f i j := by
  have h1 : ∀ i, ∑ j, f i j = ∑ j with j < i, f i j + ∑ j with i < j, f i j := by
    intro i
    rw [Finset.sum_filter, Finset.sum_filter, ← Finset.sum_add_distrib]
    refine Finset.sum_congr rfl fun j _ => ?_
    rcases lt_trichotomy i j with h | h | h
    · simp [h, h.not_gt]
    · subst h; simp [h0]
    · simp [h, h.not_gt]
  have h2 : ∑ i, ∑ j with i < j, f i j = ∑ i, ∑ j with j < i, f i j := by
    simp only [Finset.sum_filter]
    rw [Finset.sum_comm]
    refine Finset.sum_congr rfl fun i _ => Finset.sum_congr rfl fun j _ => ?_
    rw [hs]
  simp only [h1, Finset.sum_add_distrib, h2]
  ring

/-- The standard three-flavour identity (second line of the probability formula), for any number of
flavours and any real phases `φ_i`. -/
theorem standard_probability_formula {N : ℕ} {U : Matrix (Fin N) (Fin N) ℂ}
    (hU : U ∈ unitaryGroup (Fin N) ℂ) (φ : Fin N → ℝ) (a b : Fin N) :
    ‖∑ i, U b i * cexp (-(I * (φ i : ℝ))) * star (U a i)‖ ^ 2 =
      (if a = b then 1 else 0) -
        4 * ∑ i, ∑ j with j < i,
          (star (U a i) * U b i * U a j * star (U b j)).re * Real.sin ((φ i - φ j) / 2) ^ 2 +
        2 * ∑ i, ∑ j with j < i,
          (star (U a i) * U b i * U a j * star (U b j)).im * Real.sin (φ i - φ j) := by
  set X : Fin N → Fin N → ℂ := fun i j => star (U a i) * U b i * U a j * star (U b j) with hX
  have hsq : ∀ z : ℂ, ((‖z‖ ^ 2 : ℝ) : ℂ) = z * star z := fun z => by
    rw [← normSq_eq_norm_sq, normSq_eq_conj_mul_self, starRingEnd_apply, mul_comm]
  have hP : ‖∑ i, U b i * cexp (-(I * (φ i : ℝ))) * star (U a i)‖ ^ 2 =
      ∑ i, ∑ j, (X i j * cexp (-(I * ((φ i - φ j : ℝ) : ℂ)))).re := by
    have : ((‖∑ i, U b i * cexp (-(I * (φ i : ℝ))) * star (U a i)‖ ^ 2 : ℝ) : ℂ) =
        ∑ i, ∑ j, X i j * cexp (-(I * ((φ i - φ j : ℝ) : ℂ))) := by
      rw [hsq, star_sum, Finset.sum_mul_sum]
      refine Finset.sum_congr rfl fun i _ => Finset.sum_congr rfl fun j _ => ?_
      have he : star (cexp (-(I * (φ j : ℝ)))) = cexp (I * (φ j : ℝ)) := by
        rw [← starRingEnd_apply, ← Complex.exp_conj]
        congr 1; simp
      have h2 : cexp (-(I * ((φ i - φ j : ℝ) : ℂ))) =
          cexp (-(I * (φ i : ℝ))) * cexp (I * (φ j : ℝ)) := by
        rw [← Complex.exp_add]; congr 1; push_cast; ring
      rw [h2]
      simp only [star_mul', star_star, he, hX]
      ring
    have h3 := congrArg Complex.re this
    rw [ofReal_re] at h3
    rw [h3]; simp only [re_sum]
  have h1 : ∑ i, ∑ j, (X i j).re = if a = b then 1 else 0 := by
    have hUU : U * Uᴴ = 1 := mem_unitaryGroup_iff.mp hU
    have hba := congrFun (congrFun hUU b) a
    have hab := congrFun (congrFun hUU a) b
    rw [Matrix.mul_apply, Matrix.one_apply] at hba hab
    have : ∑ i, ∑ j, X i j = (if a = b then 1 else 0 : ℂ) := by
      calc ∑ i, ∑ j, X i j = (∑ i, U b i * Uᴴ i a) * ∑ j, U a j * Uᴴ j b := by
            rw [Finset.sum_mul_sum]
            refine Finset.sum_congr rfl fun i _ => Finset.sum_congr rfl fun j _ => ?_
            simp only [hX, conjTranspose_apply]; ring
        _ = _ := by rw [hba, hab]; by_cases h : a = b <;> simp [h, eq_comm]
    have h3 := congrArg Complex.re this
    simp only [re_sum] at h3
    rw [h3]; split_ifs <;> simp
  have hterm : ∀ i j, (X i j * cexp (-(I * ((φ i - φ j : ℝ) : ℂ)))).re - (X i j).re =
      -2 * ((X i j).re * Real.sin ((φ i - φ j) / 2) ^ 2) + (X i j).im * Real.sin (φ i - φ j) := by
    intro i j
    have he : cexp (-(I * ((φ i - φ j : ℝ) : ℂ))) = cexp (((-(φ i - φ j) : ℝ) : ℂ) * I) := by
      congr 1; push_cast; ring
    rw [he, mul_re, exp_ofReal_mul_I_re, exp_ofReal_mul_I_im, Real.cos_neg, Real.sin_neg,
      Real.sin_sq_eq_half_sub, mul_div_cancel₀ _ (two_ne_zero)]
    ring
  have hXs : ∀ i j, X j i = star (X i j) := by
    intro i j; simp only [hX, star_mul', star_star]; ring
  have hre : ∀ i j, (X i j).re = (X j i).re := fun i j => by rw [hXs i j]; simp
  have him : ∀ i j, (X i j).im = -(X j i).im := fun i j => by rw [hXs i j]; simp
  have hsum := sum_symm_offdiag
    (fun i j => -2 * ((X i j).re * Real.sin ((φ i - φ j) / 2) ^ 2) +
      (X i j).im * Real.sin (φ i - φ j))
    (fun i j => by
      rw [hre i j, him i j, show φ i - φ j = -(φ j - φ i) by ring, neg_div, Real.sin_neg,
        Real.sin_neg]
      ring)
    (fun i => by simp)
  have hdiff : ∑ i, ∑ j, (X i j * cexp (-(I * ((φ i - φ j : ℝ) : ℂ)))).re - ∑ i, ∑ j, (X i j).re =
      ∑ i, ∑ j, (-2 * ((X i j).re * Real.sin ((φ i - φ j) / 2) ^ 2) +
        (X i j).im * Real.sin (φ i - φ j)) := by
    rw [← Finset.sum_sub_distrib]
    refine Finset.sum_congr rfl fun i _ => ?_
    rw [← Finset.sum_sub_distrib]
    exact Finset.sum_congr rfl fun j _ => hterm i j
  rw [hsum] at hdiff
  rw [hP, eq_add_of_sub_eq hdiff, h1]
  simp only [Finset.sum_add_distrib, ← Finset.mul_sum]
  ring

/-- **The standard oscillation formula holds for the effective theory**, with
`Δm²_ij = (2/δ)(μ_j² - μ_i²)` and `p` for the paper's `E`. -/
theorem theory_standard_formula {N : ℕ} (δ p L : ℝ) (m : Matrix k (Fin N) ℂ)
    {U : Matrix (Fin N) (Fin N) ℂ} (hU : U ∈ unitaryGroup (Fin N) ℂ) (mu : Fin N → ℝ)
    (hm : mᴴ * m = U * diagonal (fun i => (mu i : ℂ) ^ 2) * Uᴴ) (dm2 : Fin N → Fin N → ℝ)
    (hdm2 : ∀ i j, dm2 i j = 2 / δ * (mu j ^ 2 - mu i ^ 2)) (a b : Fin N) :
    prob (Heff δ p 0 m) L a b =
      (if a = b then 1 else 0) -
        4 * ∑ i, ∑ j with j < i,
          (star (U a i) * U b i * U a j * star (U b j)).re *
            Real.sin (dm2 i j * L / (4 * p)) ^ 2 +
        2 * ∑ i, ∑ j with j < i,
          (star (U a i) * U b i * U a j * star (U b j)).im *
            Real.sin (dm2 i j * L / (2 * p)) := by
  rw [theory_prob_formula δ p L m hU mu hm, standard_probability_formula hU]
  have h1 : ∀ i j, -(2 * mu i ^ 2 / δ) * L / (2 * p) - -(2 * mu j ^ 2 / δ) * L / (2 * p) =
      dm2 i j * L / (2 * p) := fun i j => by rw [hdm2]; ring
  have h2 : ∀ i j, dm2 i j * L / (2 * p) / 2 = dm2 i j * L / (4 * p) := fun i j => by ring
  simp only [h1, h2]

/-! ### Antineutrinos -/

/-- The matrix identity of the paragraph "Antineutrinos": `-h₊*` is the Hamiltonian with
`m → -m*` and `V → -V*`. For the real diagonal `V` of the paper this is `V → -V`. -/
theorem antineutrino_block (δ p : ℝ) (V : Matrix n n ℂ) (m : Matrix k n ℂ) :
    -((blockH δ (-p) V m).map (starRingEnd ℂ)) =
      blockH δ p (-(V.map (starRingEnd ℂ))) (-(m.map (starRingEnd ℂ))) := by
  ext (i | i) (j | j)
  · by_cases h : i = j
    · simp [blockH, h]; ring
    · simp [blockH, h]
  · simp [blockH]
  · simp [blockH]
  · by_cases h : i = j <;> simp [blockH, h]

/-- For antineutrinos `M² → (M²)*`, so the splittings are the same and `U → U*`. -/
theorem antineutrino_Msq (δ : ℝ) (m : Matrix k n ℂ) :
    Msq δ (-(m.map (starRingEnd ℂ))) = (Msq δ m).map (starRingEnd ℂ) := by
  ext i j
  simp [Msq, Matrix.mul_apply, map_ofNat]

/-- In vacuum `P(ν̄_a → ν̄_b) = P(ν_b → ν_a)`: no additional CPT asymmetry in the `1/p` term. -/
theorem antineutrino_vacuum_prob (δ p L : ℝ) (m : Matrix k n ℂ) (a b : n) :
    prob (Heff δ p 0 (-(m.map (starRingEnd ℂ)))) L a b = prob (Heff δ p 0 m) L b a := by
  have hT : Heff δ p 0 (-(m.map (starRingEnd ℂ))) = (Heff δ p 0 m)ᵀ := by
    rw [Heff_eq_Hmass, Heff_eq_Hmass, antineutrino_Msq]
    have h : (Msq δ m).map (starRingEnd ℂ) = (Msq δ m)ᵀ := by
      conv_rhs => rw [← (Msq_isHermitian δ m).eq]
      rfl
    rw [h, Hmass, Hmass]
    simp [transpose_add, transpose_smul]
  rw [hT, prob, prob, amp, amp, ← transpose_smul, exp_transpose, transpose_apply]

end Flavour
end AetherSeesaw
