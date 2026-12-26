import Mathlib

/-!
# Why something must be given up

Formal version of the mathematics in the section "Why something must be given up".

**Part 1 (Claim "Three active flavours only").**  Let `h` be a square matrix of polynomials in the
energy `E`, Hermitian for real `E`.  If all differences of eigenvalues tend to `0` as `E → +∞`,
then `h(E)` is a multiple of the identity for every `E`, and there is no flavour oscillation.  The
paper assumes that the differences are `O(1/E)`; tending to zero is a weaker assumption, so the
result here is slightly stronger.  Two examples mark the limits of the theorem:
* a `1/E` term in the Hamiltonian escapes it (`seesawH`);
* the word "all" is needed: a polynomial matrix can have *one* eigenvalue difference that falls as
  `1/E`, and it then does oscillate (`one_gap_is_not_enough`).

**Part 2 (Claim "Lorentz-invariant vacuum"), mathematical part only.**  The Källén–Lehmann form of
the propagator, and the resulting formula `A_ab(L) ∝ ∫ exp(-i μ² L / 2E) dρ_ab(μ²)` for the
amplitude, are *assumptions* taken from physics.  They are the definition `spectralAmplitude`
below and are not derived.  What is proved is what follows from that formula.

Physics inputs that are not proved: that the propagation of active neutrinos is described by
`exp(-i h(E) L)`, that finite-dimensional local operators give polynomials in `E`, and the spectral
formula of Part 2.
-/

open Matrix Filter Topology Asymptotics Polynomial MeasureTheory

namespace AetherSeesaw

/-! ## Part 1: polynomial Hamiltonians -/

section Polynomial

variable {n : Type*} [Fintype n] [DecidableEq n]

/-- The value at the real energy `E` of a matrix of polynomials. -/
noncomputable def evalAt (h : Matrix n n ℂ[X]) (E : ℝ) : Matrix n n ℂ :=
  h.map fun p => p.eval (E : ℂ)

/-- The probability `|⟨b| exp(-i H L) |a⟩|²` that flavour `a` is found as flavour `b` after a
distance `L`. -/
noncomputable def transitionProb (H : Matrix n n ℂ) (L : ℝ) (a b : n) : ℝ :=
  ‖(NormedSpace.exp ((-(Complex.I * L)) • H)) b a‖ ^ 2

omit [Fintype n] [DecidableEq n] in
@[simp] lemma evalAt_apply (h : Matrix n n ℂ[X]) (E : ℝ) (i j : n) :
    evalAt h E i j = (h i j).eval (E : ℂ) := rfl

/-- A polynomial that vanishes at infinity along the real axis is zero. -/
lemma polynomial_eq_zero_of_tendsto_zero {p : ℂ[X]}
    (hp : Tendsto (fun E : ℝ => p.eval (E : ℂ)) atTop (𝓝 0)) : p = 0 := by
  have hz : Tendsto (fun E : ℝ => ‖(E : ℂ)‖) atTop atTop := by
    simpa using tendsto_abs_atTop_atTop
  have hdeg : p.degree ≤ 0 := by
    by_contra hd
    exact not_tendsto_nhds_of_tendsto_atTop
      (p.tendsto_norm_atTop (not_le.mp hd) hz) _ hp.norm
  rw [eq_C_of_degree_le_zero hdeg] at hp ⊢
  simp only [eval_C] at hp
  rw [tendsto_nhds_unique tendsto_const_nhds hp, C_0]

/-- Two polynomials that agree at all large real `E` are equal. -/
lemma polynomial_eq_of_eventually_eq {p q : ℂ[X]}
    (h : ∀ᶠ E : ℝ in atTop, p.eval (E : ℂ) = q.eval (E : ℂ)) : p = q := by
  refine sub_eq_zero.mp (polynomial_eq_zero_of_tendsto_zero ?_)
  refine tendsto_const_nhds.congr' ?_
  filter_upwards [h] with E hE
  simp [hE]

omit [Fintype n] [DecidableEq n] in
/-- If a matrix of polynomials is Hermitian at all large real energies, it is Hermitian at every
real energy.  So it does not matter which of the two is assumed. -/
theorem isHermitian_of_eventually {h : Matrix n n ℂ[X]}
    (hH : ∀ᶠ E : ℝ in atTop, (evalAt h E).IsHermitian) (E : ℝ) : (evalAt h E).IsHermitian := by
  have conj_eval : ∀ (p : ℂ[X]) (x : ℝ),
      (p.map (starRingEnd ℂ)).eval (x : ℂ) = star (p.eval (x : ℂ)) := by
    intro p x
    have := Polynomial.eval_map_apply (f := starRingEnd ℂ) (p := p) (x : ℂ)
    simpa using this
  have key : ∀ i j, (h j i).map (starRingEnd ℂ) = h i j := by
    intro i j
    apply polynomial_eq_of_eventually_eq
    filter_upwards [hH] with x hx
    rw [conj_eval]
    exact hx.apply i j
  ext i j
  rw [conjTranspose_apply, evalAt_apply, evalAt_apply, ← conj_eval, key]

/-- For a Hermitian matrix `A` and a real number `μ`, every entry of `A - μ` is bounded by the sum
of the distances of the eigenvalues from `μ`. -/
lemma norm_sub_smul_one_apply_le {A : Matrix n n ℂ} (hA : A.IsHermitian) (μ : ℝ) (i j : n) :
    ‖(A - (μ : ℂ) • (1 : Matrix n n ℂ)) i j‖ ≤ ∑ k, |hA.eigenvalues k - μ| := by
  set U : Matrix n n ℂ := (hA.eigenvectorUnitary : Matrix n n ℂ) with hU
  have hUU : U * star U = 1 := Unitary.coe_mul_star_self hA.eigenvectorUnitary
  have hdecomp : A - (μ : ℂ) • (1 : Matrix n n ℂ) =
      U * diagonal (fun k => ((hA.eigenvalues k - μ : ℝ) : ℂ)) * star U := by
    have h1 : A = U * diagonal (fun k => ((hA.eigenvalues k : ℝ) : ℂ)) * star U := by
      have := hA.spectral_theorem
      rw [Unitary.conjStarAlgAut_apply] at this
      exact this
    have h2 : diagonal (fun k => ((hA.eigenvalues k - μ : ℝ) : ℂ)) =
        diagonal (fun k => ((hA.eigenvalues k : ℝ) : ℂ)) - (μ : ℂ) • (1 : Matrix n n ℂ) := by
      rw [smul_one_eq_diagonal, diagonal_sub]
      simp
    rw [h2, mul_sub, sub_mul, ← h1, mul_smul_comm, smul_mul_assoc, mul_one, hUU]
  have hentry : ∀ a b, ‖U a b‖ ≤ 1 :=
    fun a b => entry_norm_bound_of_unitary hA.eigenvectorUnitary.2 a b
  rw [hdecomp, Matrix.mul_apply]
  refine (norm_sum_le _ _).trans (Finset.sum_le_sum fun k _ => ?_)
  rw [mul_diagonal, norm_mul, norm_mul, Complex.norm_real, Real.norm_eq_abs, star_apply, norm_star]
  calc ‖U i k‖ * |hA.eigenvalues k - μ| * ‖U j k‖
      ≤ 1 * |hA.eigenvalues k - μ| * 1 := by
        gcongr
        · exact hentry i k
        · exact hentry j k
    _ = _ := by ring

/-- **No-go theorem, polynomial form.**  If all eigenvalue differences of a Hermitian matrix of
polynomials tend to zero as `E → +∞`, the matrix is `q(E)` times the identity for a single
polynomial `q`. -/
theorem exists_polynomial_of_gaps_tendsto_zero (h : Matrix n n ℂ[X])
    (hH : ∀ E : ℝ, (evalAt h E).IsHermitian)
    (hgap : ∀ i j, Tendsto (fun E => (hH E).eigenvalues i - (hH E).eigenvalues j) atTop (𝓝 0)) :
    ∃ q : ℂ[X], h = diagonal fun _ => q := by
  rcases isEmpty_or_nonempty n with hn | ⟨⟨k₀⟩⟩
  · exact ⟨0, Subsingleton.elim _ _⟩
  -- every entry of `h(E) - λ_{k₀}(E)` tends to zero
  have hentry : ∀ i j, Tendsto (fun E : ℝ => (evalAt h E -
      (((hH E).eigenvalues k₀ : ℝ) : ℂ) • (1 : Matrix n n ℂ)) i j) atTop (𝓝 0) := by
    intro i j
    refine squeeze_zero_norm (fun E => norm_sub_smul_one_apply_le (hH E) _ i j) ?_
    simpa using tendsto_finsetSum Finset.univ fun k _ => (hgap k k₀).abs
  refine ⟨h k₀ k₀, ?_⟩
  ext1 i j
  by_cases hij : i = j
  · subst hij
    rw [diagonal_apply_eq]
    refine sub_eq_zero.mp (polynomial_eq_zero_of_tendsto_zero ?_)
    have := (hentry i i).sub (hentry k₀ k₀)
    simpa using this
  · rw [diagonal_apply_ne _ hij]
    refine polynomial_eq_zero_of_tendsto_zero ?_
    simpa [hij] using hentry i j

/-- **Claim "Three active flavours only", stronger form.**  Let `h(E)` be a Hermitian `N × N`
matrix whose entries are polynomials in `E`.  If all eigenvalue differences tend to zero as
`E → +∞` (at any rate), then `h(E) = (tr h(E) / N) · 1` at every real energy. -/
theorem eq_trace_smul_one_of_gaps_tendsto_zero (h : Matrix n n ℂ[X])
    (hH : ∀ E : ℝ, (evalAt h E).IsHermitian)
    (hgap : ∀ i j, Tendsto (fun E => (hH E).eigenvalues i - (hH E).eigenvalues j) atTop (𝓝 0))
    (E : ℝ) :
    evalAt h E = ((evalAt h E).trace / Fintype.card n) • (1 : Matrix n n ℂ) := by
  rcases isEmpty_or_nonempty n with hn | hn
  · exact Subsingleton.elim _ _
  obtain ⟨q, rfl⟩ := exists_polynomial_of_gaps_tendsto_zero h hH hgap
  have hcard : (Fintype.card n : ℂ) ≠ 0 := by exact_mod_cast Fintype.card_ne_zero
  have hq : evalAt (diagonal fun _ : n => q) E = (q.eval (E : ℂ)) • (1 : Matrix n n ℂ) := by
    ext i j
    by_cases hij : i = j
    · subst hij; simp
    · simp [hij]
  rw [hq, trace_smul, trace_one, smul_eq_mul, mul_div_assoc, div_self hcard, mul_one]

/-- **Claim "Three active flavours only", as stated in the paper.**  Hermiticity is only needed at
large `E`, and all eigenvalue differences are assumed to be `O(1/E)`.  Then
`h(E) = (tr h(E) / N) · 1` at every real energy. -/
theorem eq_trace_smul_one_of_gaps_isBigO (h : Matrix n n ℂ[X])
    (hH : ∀ᶠ E : ℝ in atTop, (evalAt h E).IsHermitian)
    (hgap : ∀ i j, (fun E => (isHermitian_of_eventually hH E).eigenvalues i -
      (isHermitian_of_eventually hH E).eigenvalues j) =O[atTop] fun E : ℝ => 1 / E)
    (E : ℝ) :
    evalAt h E = ((evalAt h E).trace / Fintype.card n) • (1 : Matrix n n ℂ) := by
  refine eq_trace_smul_one_of_gaps_tendsto_zero h (isHermitian_of_eventually hH) (fun i j => ?_) E
  refine (hgap i j).trans_tendsto ?_
  simpa using tendsto_inv_atTop_zero (𝕜 := ℝ)

/-- A Hermitian Hamiltonian that is a multiple of the identity gives no oscillation. -/
lemma transitionProb_of_eq_smul_one {H : Matrix n n ℂ} (hH : H.IsHermitian) {c : ℂ}
    (hc : H = c • (1 : Matrix n n ℂ)) (L : ℝ) (a b : n) :
    transitionProb H L a b = if a = b then 1 else 0 := by
  have hreal : star c = c := by simpa [hc] using hH.apply a a
  obtain ⟨r, rfl⟩ : ∃ r : ℝ, (r : ℂ) = c :=
    (Complex.conj_eq_iff_real.mp hreal).imp fun _ h => h.symm
  have hexp : NormedSpace.exp ((-(Complex.I * L)) • H) =
      diagonal fun _ : n => Complex.exp (((-(L * r) : ℝ) : ℂ) * Complex.I) := by
    rw [hc, smul_smul, smul_one_eq_diagonal, Matrix.exp_diagonal]
    congr 1
    funext i
    rw [Pi.coe_exp, ← Complex.exp_eq_exp_ℂ]
    congr 1
    push_cast
    ring
  rw [transitionProb, hexp]
  by_cases hab : a = b
  · subst hab
    rw [diagonal_apply_eq, Complex.norm_exp_ofReal_mul_I]
    simp
  · rw [diagonal_apply_ne _ (Ne.symm hab)]
    simp [hab]

/-- **"There is no oscillation at all."**  Under the hypotheses of the claim (differences tending
to zero), a neutrino keeps its flavour with probability one at every energy and distance. -/
theorem no_oscillation_of_gaps_tendsto_zero (h : Matrix n n ℂ[X])
    (hH : ∀ E : ℝ, (evalAt h E).IsHermitian)
    (hgap : ∀ i j, Tendsto (fun E => (hH E).eigenvalues i - (hH E).eigenvalues j) atTop (𝓝 0))
    (E L : ℝ) (a b : n) :
    transitionProb (evalAt h E) L a b = if a = b then 1 else 0 :=
  transitionProb_of_eq_smul_one (hH E) (eq_trace_smul_one_of_gaps_tendsto_zero h hH hgap E) L a b

/-- **"There is no oscillation at all"**, with the paper's `O(1/E)` hypothesis. -/
theorem no_oscillation_of_gaps_isBigO (h : Matrix n n ℂ[X])
    (hH : ∀ᶠ E : ℝ in atTop, (evalAt h E).IsHermitian)
    (hgap : ∀ i j, (fun E => (isHermitian_of_eventually hH E).eigenvalues i -
      (isHermitian_of_eventually hH E).eigenvalues j) =O[atTop] fun E : ℝ => 1 / E)
    (E L : ℝ) (a b : n) :
    transitionProb (evalAt h E) L a b = if a = b then 1 else 0 :=
  transitionProb_of_eq_smul_one (isHermitian_of_eventually hH E)
    (eq_trace_smul_one_of_gaps_isBigO h hH hgap E) L a b

/-- The same result for a finite sum of operators `h(E) = ∑ₖ Eᵏ Cₖ` with constant matrices `Cₖ`:
if all eigenvalue differences tend to zero, every `Cₖ` is a multiple of the identity. -/
theorem coeff_eq_smul_one_of_gaps_tendsto_zero (d : ℕ) (C : ℕ → Matrix n n ℂ)
    (hH : ∀ E : ℝ, (∑ k ∈ Finset.range d, (E : ℂ) ^ k • C k).IsHermitian)
    (hgap : ∀ i j, Tendsto (fun E => (hH E).eigenvalues i - (hH E).eigenvalues j) atTop (𝓝 0)) :
    ∀ k < d, ∃ c : ℂ, C k = c • (1 : Matrix n n ℂ) := by
  let h : Matrix n n ℂ[X] := of fun i j => ∑ k ∈ Finset.range d, monomial k (C k i j)
  have hev : ∀ E : ℝ, evalAt h E = ∑ k ∈ Finset.range d, (E : ℂ) ^ k • C k := by
    intro E
    ext i j
    simp [h, eval_finsetSum, Matrix.sum_apply, mul_comm]
  have hH' : ∀ E : ℝ, (evalAt h E).IsHermitian := fun E => (hev E) ▸ hH E
  have heig : ∀ E i, (hH' E).eigenvalues i = (hH E).eigenvalues i := by
    intro E i
    congr 1
    exact hev E
  obtain ⟨q, hq⟩ := exists_polynomial_of_gaps_tendsto_zero h hH' (by simpa only [heig] using hgap)
  intro k hk
  refine ⟨q.coeff k, ?_⟩
  have hcoeff : ∀ i j, (h i j).coeff k = C k i j := by
    intro i j
    simp only [h, of_apply, finsetSum_coeff, coeff_monomial,
      Finsupp.single_apply, Finset.sum_ite_eq, Finset.mem_range, hk, ite_true]
  ext i j
  rw [← hcoeff, hq]
  by_cases hij : i = j
  · subst hij; simp
  · simp [hij]

/-- The hypotheses of the no-go theorem can be met: `h(E) = E · 1` satisfies them. -/
example : ∃ (h : Matrix (Fin 3) (Fin 3) ℂ[X]) (hH : ∀ E : ℝ, (evalAt h E).IsHermitian),
    ∀ i j, Tendsto (fun E => (hH E).eigenvalues i - (hH E).eigenvalues j) atTop (𝓝 0) := by
  have hev : ∀ E : ℝ, evalAt (diagonal fun _ : Fin 3 => (X : ℂ[X])) E =
      algebraMap ℝ (Matrix (Fin 3) (Fin 3) ℂ) E := by
    intro E
    ext i j
    by_cases hij : i = j
    · subst hij; simp [algebraMap_eq_diagonal]
    · simp [hij, algebraMap_eq_diagonal]
  have hH : ∀ E : ℝ, (evalAt (diagonal fun _ : Fin 3 => (X : ℂ[X])) E).IsHermitian := by
    intro E
    rw [hev, algebraMap_eq_diagonal]
    exact isHermitian_diagonal_of_self_adjoint _ (by ext; simp)
  refine ⟨_, hH, fun i j => ?_⟩
  have : ∀ E k, (hH E).eigenvalues k = E := by
    intro E k
    have hk := (hH E).eigenvalues_mem_spectrum_real k
    have hs : spectrum ℝ (evalAt (diagonal fun _ : Fin 3 => (X : ℂ[X])) E) = {E} := by
      rw [hev, spectrum.scalar_eq]
    exact Set.mem_singleton_iff.mp (hs ▸ hk)
  simp [this]

end Polynomial

/-! ## Limits of the no-go theorem: two examples -/

section Examples

variable {n : Type*} [Fintype n] [DecidableEq n]

/-- The transition probability of an explicitly diagonalised Hamiltonian `H = U diag(d) V`,
`U V = 1`. -/
lemma transitionProb_of_eq_mul_diagonal_mul {H U V : Matrix n n ℂ} {d : n → ℝ} (hUV : U * V = 1)
    (hH : H = U * diagonal (fun k => (d k : ℂ)) * V) (L : ℝ) (a b : n) :
    transitionProb H L a b =
      ‖∑ k, U b k * Complex.exp (-(Complex.I * L * d k)) * V k a‖ ^ 2 := by
  have hV : V = U⁻¹ := (inv_eq_right_inv hUV).symm
  have hU : IsUnit U := IsUnit.of_mul_eq_one V hUV
  have hexp : NormedSpace.exp ((-(Complex.I * L)) • H) =
      U * diagonal (fun k => Complex.exp (-(Complex.I * L * d k))) * V := by
    have h1 : (-(Complex.I * L)) • H =
        U * diagonal (fun k => -(Complex.I * L * d k)) * U⁻¹ := by
      have h2 : diagonal (fun k => -(Complex.I * L * d k)) =
          (-(Complex.I * L)) • diagonal (fun k => (d k : ℂ)) := by
        rw [← diagonal_smul]
        congr 1
        funext k
        simp
      rw [h2, hH, hV, mul_smul_comm, smul_mul_assoc]
    rw [h1, Matrix.exp_conj _ _ hU, Matrix.exp_diagonal, ← hV]
    congr 3
    funext k
    rw [Pi.coe_exp, ← Complex.exp_eq_exp_ℂ]
  rw [transitionProb, hexp, Matrix.mul_apply]
  simp only [mul_diagonal]

/-- The real spectrum of an explicitly diagonalised matrix. -/
lemma spectrum_of_eq_mul_diagonal_mul {H U V : Matrix n n ℂ} {d : n → ℝ} (hUV : U * V = 1)
    (hH : H = U * diagonal (fun k => (d k : ℂ)) * V) : spectrum ℝ H = Set.range d := by
  let u : (Matrix n n ℂ)ˣ := ⟨U, V, hUV, mul_eq_one_comm.mp hUV⟩
  ext x
  have h1 : H = (u : Matrix n n ℂ) * diagonal (fun k => (d k : ℂ)) * (↑u⁻¹ : Matrix n n ℂ) := hH
  rw [← spectrum.algebraMap_mem_iff ℂ, h1, spectrum.units_conjugate, spectrum_diagonal]
  simp

/-! ### A `1/E` term escapes the theorem -/

/-- The effective Hamiltonian `p - m'† m' / (δ p)` of the paper (`V = 0`), for two active flavours
coupled with equal strength `μ` to one hidden state, so that `m' = (μ, μ)`.  It is not a polynomial
in `p`. -/
noncomputable def seesawH (δ μ p : ℝ) : Matrix (Fin 2) (Fin 2) ℂ :=
  (p : ℂ) • (1 : Matrix (Fin 2) (Fin 2) ℂ) -
    ((1 / (δ * p) : ℝ) : ℂ) • ((!![(μ : ℂ), (μ : ℂ)])ᴴ * !![(μ : ℂ), (μ : ℂ)])

lemma seesawH_eq (δ μ p : ℝ) :
    seesawH δ μ p = !![(1 : ℂ), 1; 1, -1] *
      diagonal (fun k => ((![p - 2 * μ ^ 2 / (δ * p), p] k : ℝ) : ℂ)) *
      !![(1 / 2 : ℂ), 1 / 2; 1 / 2, -(1 / 2)] := by
  ext i j
  rw [Matrix.mul_apply]
  simp only [mul_diagonal, Fin.sum_univ_two]
  fin_cases i <;> fin_cases j <;> simp [seesawH, Matrix.mul_apply] <;> ring

lemma seesaw_inverse :
    (!![(1 : ℂ), 1; 1, -1] * !![(1 / 2 : ℂ), 1 / 2; 1 / 2, -(1 / 2)]) = 1 := by
  ext i j
  fin_cases i <;> fin_cases j <;> norm_num [Matrix.mul_apply, Fin.sum_univ_two]

lemma seesawH_isHermitian (δ μ p : ℝ) : (seesawH δ μ p).IsHermitian := by
  ext i j
  fin_cases i <;> fin_cases j <;> simp [seesawH, Matrix.mul_apply]

/-- All eigenvalue differences of `seesawH` are `O(1/p)`: it satisfies every hypothesis of the
no-go theorem except that its entries are polynomials. -/
theorem seesawH_gaps_isBigO (δ μ : ℝ) (i j : Fin 2) :
    (fun p => (seesawH_isHermitian δ μ p).eigenvalues i -
      (seesawH_isHermitian δ μ p).eigenvalues j) =O[atTop] fun p : ℝ => 1 / p := by
  refine IsBigO.of_bound |2 * μ ^ 2 / δ| (Eventually.of_forall fun p => ?_)
  have hspec := spectrum_of_eq_mul_diagonal_mul seesaw_inverse (seesawH_eq δ μ p)
  have hmem : ∀ k, (seesawH_isHermitian δ μ p).eigenvalues k = p - 2 * μ ^ 2 / (δ * p) ∨
      (seesawH_isHermitian δ μ p).eigenvalues k = p := by
    intro k
    have hk := (seesawH_isHermitian δ μ p).eigenvalues_mem_spectrum_real k
    rw [hspec] at hk
    obtain ⟨l, hl⟩ := hk
    rw [← hl]
    fin_cases l <;> simp
  have hκ : |2 * μ ^ 2 / δ| * ‖1 / p‖ = |2 * μ ^ 2 / (δ * p)| := by
    rw [Real.norm_eq_abs, ← abs_mul]
    congr 1
    rw [div_mul_div_comm, mul_one]
  rw [hκ, Real.norm_eq_abs]
  rcases hmem i with hi | hi <;> rcases hmem j with hj | hj <;> rw [hi, hj]
  · simp
  · rw [sub_sub_cancel_left, abs_neg]
  · rw [sub_sub_cancel]
  · simp

/-- **Oscillation with the standard `L/E` law from a `1/p` term.**  The flavour-change probability
of `seesawH` is `sin²(μ² L / (δ p))`, which is `sin²(|Δm²| L / 4p)` with `|Δm²| = 4 μ² / δ`, as in
`Δm²ᵢⱼ = (2/δ)(m'ⱼ² - m'ᵢ²)`. -/
theorem transitionProb_seesawH (δ μ p L : ℝ) :
    transitionProb (seesawH δ μ p) L 0 1 = Real.sin (μ ^ 2 * L / (δ * p)) ^ 2 := by
  rw [transitionProb_of_eq_mul_diagonal_mul seesaw_inverse (seesawH_eq δ μ p)]
  set x : ℝ := μ ^ 2 * L / (δ * p) with hx
  have hsum : (∑ k, !![(1 : ℂ), 1; 1, -1] 1 k *
      Complex.exp (-(Complex.I * L * ((![p - 2 * μ ^ 2 / (δ * p), p] k : ℝ) : ℂ))) *
      !![(1 / 2 : ℂ), 1 / 2; 1 / 2, -(1 / 2)] k 0) =
      Complex.exp (((x - L * p : ℝ) : ℂ) * Complex.I) * (Complex.I * (Real.sin x : ℝ)) := by
    have e1 : -(Complex.I * L * ((p - 2 * μ ^ 2 / (δ * p) : ℝ) : ℂ)) =
        ((x - L * p : ℝ) : ℂ) * Complex.I + (x : ℂ) * Complex.I := by
      rw [hx]; push_cast; ring
    have e2 : -(Complex.I * L * (p : ℂ)) =
        ((x - L * p : ℝ) : ℂ) * Complex.I + (-(x : ℂ)) * Complex.I := by
      push_cast; ring
    simp only [Fin.sum_univ_two, of_apply, cons_val', cons_val_zero, cons_val_one,
      cons_val_fin_one]
    rw [e1, e2, Complex.exp_add, Complex.exp_add, Complex.ofReal_sin, Complex.sin]
    linear_combination (-(1 / 2 : ℂ)) * Complex.exp (((x - L * p : ℝ) : ℂ) * Complex.I) *
      (Complex.exp (-(x : ℂ) * Complex.I) - Complex.exp ((x : ℂ) * Complex.I)) * Complex.I_sq
  rw [hsum, norm_mul, Complex.norm_exp_ofReal_mul_I, one_mul, norm_mul, Complex.norm_I, one_mul,
    Complex.norm_real, Real.norm_eq_abs, sq_abs]

/-- The `1/p` Hamiltonian does oscillate: at every momentum there is a distance at which the flavour
has changed completely. -/
theorem seesawH_oscillates {δ μ p : ℝ} (hδ : δ ≠ 0) (hμ : μ ≠ 0) (hp : p ≠ 0) :
    ∃ L, transitionProb (seesawH δ μ p) L 0 1 = 1 := by
  refine ⟨Real.pi / 2 * (δ * p) / μ ^ 2, ?_⟩
  rw [transitionProb_seesawH]
  have : μ ^ 2 * (Real.pi / 2 * (δ * p) / μ ^ 2) / (δ * p) = Real.pi / 2 := by field_simp
  rw [this, Real.sin_pi_div_two, one_pow]

/-- Consequence of the no-go theorem: no matrix of polynomials agrees with `seesawH` at all large
energies.  Local operators for the active flavours alone cannot reproduce it exactly. -/
theorem seesawH_not_polynomial {δ μ : ℝ} (hδ : δ ≠ 0) (hμ : μ ≠ 0) :
    ¬ ∃ h : Matrix (Fin 2) (Fin 2) ℂ[X], ∀ᶠ E : ℝ in atTop, evalAt h E = seesawH δ μ E := by
  rintro ⟨h, hh⟩
  have hH : ∀ᶠ E : ℝ in atTop, (evalAt h E).IsHermitian := by
    filter_upwards [hh] with E hE
    exact hE ▸ seesawH_isHermitian δ μ E
  have hgap : ∀ i j, (fun E => (isHermitian_of_eventually hH E).eigenvalues i -
      (isHermitian_of_eventually hH E).eigenvalues j) =O[atTop] fun E : ℝ => 1 / E := by
    intro i j
    refine (seesawH_gaps_isBigO δ μ i j).congr' ?_ EventuallyEq.rfl
    filter_upwards [hh] with E hE
    simp only [hE]
  obtain ⟨E, hE, hE0⟩ := (hh.and (eventually_gt_atTop 0)).exists
  obtain ⟨L, hL⟩ := seesawH_oscillates hδ hμ hE0.ne'
  rw [← hE, no_oscillation_of_gaps_isBigO h hH hgap] at hL
  simp at hL

/-! ### The word "all" is needed -/

/-- Three flavours with polynomial entries; the third entry on the diagonal grows with `E`. -/
noncomputable def oneGapH : Matrix (Fin 3) (Fin 3) ℂ[X] :=
  !![0, 0, 1; 0, 0, 1; 1, 1, X]

lemma oneGapH_isHermitian (E : ℝ) : (evalAt oneGapH E).IsHermitian := by
  ext i j
  fin_cases i <;> fin_cases j <;> simp [oneGapH]

/-- The size of the negative eigenvalue of `oneGapH`. -/
noncomputable def smallGap (E : ℝ) : ℝ := (√(E ^ 2 + 8) - E) / 2

lemma smallGap_pos (E : ℝ) : 0 < smallGap E := by
  have : E < √(E ^ 2 + 8) := by
    refine (le_abs_self E).trans_lt ?_
    rw [← Real.sqrt_sq_eq_abs]
    exact Real.sqrt_lt_sqrt (sq_nonneg E) (by linarith)
  unfold smallGap; linarith

lemma smallGap_mul (E : ℝ) : smallGap E * (E + smallGap E) = 2 := by
  have := Real.sq_sqrt (show (0 : ℝ) ≤ E ^ 2 + 8 by positivity)
  unfold smallGap; nlinarith

lemma smallGap_le {E : ℝ} (hE : 0 < E) : smallGap E ≤ 2 / E := by
  rw [le_div_iff₀ hE]
  nlinarith [smallGap_mul E, sq_nonneg (smallGap E)]

/-- Explicit diagonalisation of `oneGapH`: with `t = smallGap E` and `s = E + t`, the eigenvalues
are `0`, `-t`, `s`. -/
lemma oneGapH_diag {E t s : ℝ} (ht : 0 < t) (hs : 0 < s) (hst : t * s = 2) (hE : s = E + t) :
    (!![(1 : ℂ), 1, 1; -1, 1, 1; 0, -t, s] *
      !![(1 / 2 : ℂ), -(1 / 2), 0; s / (2 * (s + t)), s / (2 * (s + t)), -(1 / (s + t));
        t / (2 * (s + t)), t / (2 * (s + t)), 1 / (s + t)] = 1) ∧
    evalAt oneGapH E = !![(1 : ℂ), 1, 1; -1, 1, 1; 0, -t, s] *
      diagonal (fun k => ((![0, -t, s] k : ℝ) : ℂ)) *
      !![(1 / 2 : ℂ), -(1 / 2), 0; s / (2 * (s + t)), s / (2 * (s + t)), -(1 / (s + t));
        t / (2 * (s + t)), t / (2 * (s + t)), 1 / (s + t)] := by
  have hsum : (s : ℂ) + t ≠ 0 := by exact_mod_cast (add_pos hs ht).ne'
  have hst' : (t : ℂ) * s = 2 := by exact_mod_cast hst
  have hE' : (E : ℂ) = s - t := by rw [hE]; push_cast; ring
  constructor
  · ext i j
    fin_cases i <;> fin_cases j <;>
      simp [Matrix.mul_apply, Fin.sum_univ_three] <;> field_simp <;> ring
  · ext i j
    rw [Matrix.mul_apply]
    simp only [mul_diagonal, Fin.sum_univ_three]
    fin_cases i <;> fin_cases j <;> simp [oneGapH, hE'] <;> field_simp <;>
      first | ring1 | linear_combination (-((s : ℂ) + t)) * hst'

/-- **The word "all" in the claim is essential.**  The Hermitian polynomial matrix `oneGapH` has,
for every `E > 0`, two eigenvalues whose difference is non-zero and at most `2/E`, and it does
oscillate: flavour `0` turns into flavour `1` with probability at least `1/4` at a distance `L`
between `(π/2) E` and `(π/2) (E + 2/E)`, that is, at a nearly fixed value of `L/E` for large `E`.
Its third eigenvalue grows like `E`, so the no-go theorem does not apply.  Hence the claim alone
does not exclude active-only polynomial models in which only *some* splittings fall as `1/E`.
Whether data exclude such models is a separate, empirical question. -/
theorem one_gap_is_not_enough {E : ℝ} (hE : 0 < E) :
    (∃ x ∈ spectrum ℝ (evalAt oneGapH E), ∃ y ∈ spectrum ℝ (evalAt oneGapH E),
      0 < x - y ∧ x - y ≤ 2 / E) ∧
    ∃ L, Real.pi / 2 * E ≤ L ∧ L ≤ Real.pi / 2 * (E + 2 / E) ∧
      1 / 4 ≤ transitionProb (evalAt oneGapH E) L 0 1 := by
  set t := smallGap E with htdef
  have ht : 0 < t := smallGap_pos E
  obtain ⟨s, hsE⟩ : ∃ s, s = E + t := ⟨_, rfl⟩
  have hs : 0 < s := by linarith
  obtain ⟨hUV, hdiag⟩ := oneGapH_diag ht hs (hsE ▸ smallGap_mul E) hsE
  constructor
  · rw [spectrum_of_eq_mul_diagonal_mul hUV hdiag]
    refine ⟨0, ⟨0, rfl⟩, -t, ⟨1, rfl⟩, by linarith, ?_⟩
    simpa using smallGap_le hE
  · have hL : Real.pi / t = Real.pi / 2 * (E + t) := by
      rw [div_eq_iff ht.ne']
      linear_combination (-(Real.pi / 2)) * smallGap_mul E
    refine ⟨Real.pi / t, ?_, ?_, ?_⟩
    · rw [hL]; gcongr; linarith
    · rw [hL]; gcongr; exact smallGap_le hE
    rw [transitionProb_of_eq_mul_diagonal_mul hUV hdiag]
    have hst : 0 < s + t := add_pos hs ht
    have hsum : (∑ k, !![(1 : ℂ), 1, 1; -1, 1, 1; 0, -t, s] 1 k *
        Complex.exp (-(Complex.I * (Real.pi / t : ℝ) * ((![0, -t, s] k : ℝ) : ℂ))) *
        !![(1 / 2 : ℂ), -(1 / 2), 0; s / (2 * (s + t)), s / (2 * (s + t)), -(1 / (s + t));
          t / (2 * (s + t)), t / (2 * (s + t)), 1 / (s + t)] k 0) =
        ((t / (2 * (s + t)) : ℝ) : ℂ) *
          Complex.exp (((-(Real.pi / t * s) : ℝ) : ℂ) * Complex.I) -
          ((1 / 2 + s / (2 * (s + t)) : ℝ) : ℂ) := by
      have e1 : -(Complex.I * (Real.pi / t : ℝ) * ((-t : ℝ) : ℂ)) = Real.pi * Complex.I := by
        have : (t : ℂ) ≠ 0 := by exact_mod_cast ht.ne'
        push_cast; field_simp
      have e2 : -(Complex.I * (Real.pi / t : ℝ) * (s : ℂ)) =
          ((-(Real.pi / t * s) : ℝ) : ℂ) * Complex.I := by push_cast; ring
      have h0 : Complex.exp (-(Complex.I * (Real.pi / t : ℝ) * ((0 : ℝ) : ℂ))) = 1 := by simp
      simp only [Fin.sum_univ_three, of_apply, cons_val', cons_val_zero, cons_val_one,
        cons_val_fin_one, cons_val]
      rw [e1, e2, h0, Complex.exp_pi_mul_I]
      push_cast; ring
    rw [hsum, norm_sub_rev]
    have hlow : 1 / 2 ≤ ‖((1 / 2 + s / (2 * (s + t)) : ℝ) : ℂ) - ((t / (2 * (s + t)) : ℝ) : ℂ) *
        Complex.exp (((-(Real.pi / t * s) : ℝ) : ℂ) * Complex.I)‖ := by
      refine le_trans ?_ (norm_sub_norm_le _ _)
      rw [norm_mul, Complex.norm_exp_ofReal_mul_I, mul_one, Complex.norm_real, Complex.norm_real,
        Real.norm_of_nonneg (by positivity), Real.norm_of_nonneg (by positivity)]
      have : t / (2 * (s + t)) ≤ s / (2 * (s + t)) := by gcongr; linarith
      linarith
    calc (1 / 4 : ℝ) = (1 / 2) ^ 2 := by norm_num
      _ ≤ _ := by gcongr

end Examples

/-! ## Part 2: the spectral amplitude -/

section Spectral

open scoped ComplexOrder

variable {n : Type*}

/-- The amplitude `A_ab(L) = ∫ e^{-i μ² L / 2E} dρ_ab(μ²)` that the paper obtains from the
Källén–Lehmann form at large `L`.  **This formula is an assumption here, not a result.**  The
positive matrix of measures `ρ_ab` is written as a matrix density `R(s)`, `s = μ²`, with respect to
a positive measure `ρ`. -/
noncomputable def spectralAmplitude (ρ : Measure ℝ) (R : ℝ → Matrix n n ℂ) (E L : ℝ) (a b : n) :
    ℂ :=
  ∫ s, R s a b * Complex.exp (-(Complex.I * (s * L / (2 * E) : ℝ))) ∂ρ

/-- The total spectral weight at `μ² > 0`, summed over the diagonal entries. -/
noncomputable def massiveWeight [Fintype n] (ρ : Measure ℝ) (R : ℝ → Matrix n n ℂ) : ℝ :=
  ∫ s in Set.Ioi 0, (R s).trace.re ∂ρ

/-- If all spectral weight sits at `μ² = 0`, an integral against any phase function `g` only sees
its value at `μ² = 0`.  So the statement does not depend on the approximation
`√(E² - μ²) ≃ E - μ²/2E` made in the paper. -/
lemma integral_mul_of_massless (ρ : Measure ℝ) (R : ℝ → Matrix n n ℂ)
    (h0 : ∀ᵐ s ∂ρ, s ≠ 0 → R s = 0) (g : ℝ → ℂ) (a b : n) :
    ∫ s, R s a b * g s ∂ρ = (∫ s, R s a b ∂ρ) * g 0 := by
  rw [← integral_mul_const]
  refine integral_congr_ae ?_
  filter_upwards [h0] with s hs
  by_cases h : s = 0
  · rw [h]
  · simp [hs h]

/-- **Claim "Lorentz-invariant vacuum", mathematical part.**  If all spectral weight sits at
`μ² = 0`, the amplitude does not depend on `L` or on `E`: there is no phase. -/
theorem spectralAmplitude_of_massless (ρ : Measure ℝ) (R : ℝ → Matrix n n ℂ)
    (h0 : ∀ᵐ s ∂ρ, s ≠ 0 → R s = 0) (E L : ℝ) (a b : n) :
    spectralAmplitude ρ R E L a b = ∫ s, R s a b ∂ρ := by
  have := integral_mul_of_massless ρ R h0
    (fun s => Complex.exp (-(Complex.I * (s * L / (2 * E) : ℝ)))) a b
  simpa [spectralAmplitude] using this

/-- The same with the exact momentum `√(E² - μ²)` in place of its expansion (the complex square
root, so that states with `μ² > E²` decay): the probability does not depend on `L`. -/
theorem norm_exactAmplitude_of_massless (ρ : Measure ℝ) (R : ℝ → Matrix n n ℂ)
    (h0 : ∀ᵐ s ∂ρ, s ≠ 0 → R s = 0) {E : ℝ} (hE : 0 ≤ E) (L : ℝ) (a b : n) :
    ‖∫ s, R s a b * Complex.exp (Complex.I * ((E ^ 2 - s : ℝ) : ℂ) ^ (1 / 2 : ℂ) * L) ∂ρ‖ =
      ‖∫ s, R s a b ∂ρ‖ := by
  rw [integral_mul_of_massless ρ R h0
    (fun s => Complex.exp (Complex.I * ((E ^ 2 - s : ℝ) : ℂ) ^ (1 / 2 : ℂ) * L))]
  have hroot : ((E ^ 2 - 0 : ℝ) : ℂ) ^ (1 / 2 : ℂ) = (E : ℂ) := by
    have h := Complex.ofReal_cpow (sq_nonneg E) (1 / 2)
    rw [← Real.sqrt_eq_rpow, Real.sqrt_sq hE] at h
    rw [sub_zero, h]
    norm_num
  have hphase : Complex.I * (E : ℂ) * L = ((E * L : ℝ) : ℂ) * Complex.I := by push_cast; ring
  rw [hroot, hphase, norm_mul, Complex.norm_exp_ofReal_mul_I, mul_one]

/-- **Claim "Lorentz-invariant vacuum", contrapositive form.**  Let `R` be a positive semidefinite
matrix density with integrable entries and no weight at `μ² < 0`, for any number of fields.  If any
amplitude `A_ab` changes with `L` or `E`, there is strictly positive spectral weight at `μ² > 0`. -/
theorem massiveWeight_pos_of_amplitude_varies [Fintype n] (ρ : Measure ℝ) (R : ℝ → Matrix n n ℂ)
    (hneg : ρ (Set.Iio 0) = 0) (hpos : ∀ᵐ s ∂ρ, (R s).PosSemidef)
    (hint : ∀ a, Integrable (fun s => R s a a) ρ) {E L E' L' : ℝ} {a b : n}
    (hvary : spectralAmplitude ρ R E L a b ≠ spectralAmplitude ρ R E' L' a b) :
    0 < massiveWeight ρ R := by
  have htr : ∀ᵐ s ∂ρ.restrict (Set.Ioi 0), 0 ≤ (R s).trace.re := by
    filter_upwards [ae_restrict_of_ae hpos] with s hs
    exact (Complex.nonneg_iff.mp hs.trace_nonneg).1
  have hintt : Integrable (fun s => (R s).trace.re) (ρ.restrict (Set.Ioi 0)) := by
    refine Integrable.re (𝕜 := ℂ) (f := fun s => (R s).trace) ?_
    exact (integrable_finsetSum _ fun a _ => hint a).restrict
  refine lt_of_le_of_ne (integral_nonneg_of_ae htr) fun hzero => hvary ?_
  have hae := (integral_eq_zero_iff_of_nonneg_ae htr hintt).mp hzero.symm
  have hae' : ∀ᵐ s ∂ρ, s ∈ Set.Ioi (0 : ℝ) → (R s).trace.re = 0 :=
    (ae_restrict_iff' measurableSet_Ioi).mp hae
  have hneg' : ∀ᵐ s ∂ρ, ¬ s < 0 := by
    simpa [ae_iff, Set.Iio] using hneg
  have h0 : ∀ᵐ s ∂ρ, s ≠ 0 → R s = 0 := by
    filter_upwards [hae', hneg', hpos] with s h1 h2 h3 hs
    have hs0 : 0 < s := lt_of_le_of_ne (not_lt.mp h2) hs.symm
    refine h3.trace_eq_zero_iff.mp (Complex.ext (h1 hs0) ?_)
    exact (Complex.nonneg_iff.mp h3.trace_nonneg).2.symm
  rw [spectralAmplitude_of_massless ρ R h0, spectralAmplitude_of_massless ρ R h0]

/-- **One channel, both directions.**  For a finite positive measure `ρ` on `μ² ≥ 0` and `E ≠ 0`,
the amplitude `∫ e^{-i μ² L / 2E} dρ(μ²)` is independent of `L` if and only if `ρ` has no weight at
`μ² > 0`.  (The paper only claims "if".) -/
theorem amplitude_const_iff (ρ : Measure ℝ) [IsFiniteMeasure ρ] (hneg : ρ (Set.Iio 0) = 0)
    {E : ℝ} (hE : E ≠ 0) :
    (∀ L L' : ℝ, ∫ s, Complex.exp (-(Complex.I * (s * L / (2 * E) : ℝ))) ∂ρ =
      ∫ s, Complex.exp (-(Complex.I * (s * L' / (2 * E) : ℝ))) ∂ρ) ↔ ρ (Set.Ioi 0) = 0 := by
  constructor
  · intro h
    have hρ : ρ = ρ Set.univ • Measure.dirac 0 := by
      have : IsFiniteMeasure (ρ Set.univ • Measure.dirac (0 : ℝ)) :=
        Measure.smul_finite _ (measure_ne_top _ _)
      refine Measure.ext_of_charFun (funext fun t => ?_)
      have h1 := h (-(2 * E * t)) 0
      have h2 : ∀ s : ℝ, -(Complex.I * ((s * (-(2 * E * t)) / (2 * E) : ℝ) : ℂ)) =
          (t : ℂ) * s * Complex.I := by
        intro s
        have : s * (-(2 * E * t)) / (2 * E) = -(t * s) := by field_simp
        rw [this]; push_cast; ring
      simp only [h2] at h1
      rw [charFun_apply_real, h1, charFun_apply_real, integral_smul_measure, integral_dirac]
      simp [Measure.real]
    rw [hρ]
    simp
  · intro h L L'
    have h0 : ∀ᵐ s ∂ρ, s = 0 := by
      rw [ae_iff]
      have : {s : ℝ | ¬ s = 0} = Set.Iio 0 ∪ Set.Ioi 0 := by
        ext s; simp
      rw [this]
      exact measure_union_null hneg h
    refine integral_congr_ae ?_
    filter_upwards [h0] with s hs
    simp [hs]

/-- Dependence on `L` in one channel requires weight at `μ² > 0`. -/
theorem measure_pos_of_amplitude_varies (ρ : Measure ℝ) [IsFiniteMeasure ρ]
    (hneg : ρ (Set.Iio 0) = 0) {E : ℝ} (hE : E ≠ 0)
    (hvary : ∃ L L' : ℝ, ∫ s, Complex.exp (-(Complex.I * (s * L / (2 * E) : ℝ))) ∂ρ ≠
      ∫ s, Complex.exp (-(Complex.I * (s * L' / (2 * E) : ℝ))) ∂ρ) :
    0 < ρ (Set.Ioi 0) := by
  rw [pos_iff_ne_zero]
  intro h
  obtain ⟨L, L', hL⟩ := hvary
  exact hL ((amplitude_const_iff ρ hneg hE).mpr h L L')

/-- The hypotheses of `measure_pos_of_amplitude_varies` can be met: equal weights at `μ² = 0` and
`μ² = 1`, the ordinary massive case, give an amplitude that depends on `L`. -/
example : ∃ (ρ : Measure ℝ) (_ : IsFiniteMeasure ρ), ρ (Set.Iio 0) = 0 ∧
    ∃ L L' : ℝ, ∫ s, Complex.exp (-(Complex.I * (s * L / (2 * 1) : ℝ))) ∂ρ ≠
      ∫ s, Complex.exp (-(Complex.I * (s * L' / (2 * 1) : ℝ))) ∂ρ := by
  have hneg : (Measure.dirac (0 : ℝ) + Measure.dirac 1 : Measure ℝ) (Set.Iio 0) = 0 := by simp
  refine ⟨Measure.dirac 0 + Measure.dirac 1, inferInstance, hneg, ?_⟩
  by_contra hcon
  push Not at hcon
  have := (amplitude_const_iff _ hneg one_ne_zero).mp hcon
  simp at this

end Spectral

end AetherSeesaw
