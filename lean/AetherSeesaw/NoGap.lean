import Mathlib

/-!
# No gap can open (paragraph "No gap can open", Section "Why the vacuum mass is zero")

**Physical input (assumed, not derived here).** `N` left-handed Weyl fields with the same
conserved charge and a rotation-invariant quadratic Hamiltonian, with at most one derivative,
have the one-particle matrices
`h_∓(p) = A ± p K` for helicity `∓1/2` and `p = |𝐩| ≥ 0`, with `A`, `K` Hermitian `N × N` matrices
and `K` positive definite. A term with more derivatives would change the `p` dependence and is not
covered.

**Proved here**, for every finite `N`, every Hermitian `A` and every positive definite `K`:

* the sorted eigenvalues ("branches") of `h_-` are continuous, strictly increasing in `p`, and tend
  to `+∞`; those of `h_+` are strictly decreasing and tend to `-∞` (a form of Weyl's monotonicity
  theorem, proved from the spectral theorem by a dimension count);
* `det (A + X K)` has degree `N`, splits over the reals, and its roots, with multiplicity, are the
  momenta at which the `N` branches cross zero;
* the number of zero-energy states at `p > 0` with helicity `-1/2` (resp. `+1/2`) is the number of
  negative (resp. positive) eigenvalues of `A`, and at `p = 0` it is the number of zero eigenvalues.
  The total is exactly `N`, so there is never a gap;
* a Dirac mass, for contrast, does open a gap `|M|`; there `K = diag(1, -1)` is not positive.

**Reading of the count.** Version 3 of the paper said "exactly `N` gapless points or surfaces".
That holds only when crossings are counted with their degeneracy: see `coincident_crossings`, where
`N = 2` and there is one surface. A zero eigenvalue of `A` is one crossing, although both helicities
have zero energy there.
-/

open Matrix Polynomial Module Filter Topology
open scoped ComplexOrder InnerProductSpace Finset MatrixOrder Matrix.Norms.L2Operator

namespace AetherSeesaw

/-! ### Eigenvalues are monotone in the quadratic form -/

section FormBound
variable {E : Type*} [NormedAddCommGroup E] [InnerProductSpace ℂ E] [FiniteDimensional ℂ E]
  {T T' : E →ₗ[ℂ] E} {n : ℕ}

/-- The quadratic form of a symmetric operator in its own eigenbasis. -/
lemma re_inner_eq_sum (hT : T.IsSymmetric) (hn : finrank ℂ E = n) (x : E) :
    (⟪x, T x⟫_ℂ).re =
      ∑ j, hT.eigenvalues hn j * ‖⟪hT.eigenvectorBasis hn j, x⟫_ℂ‖ ^ 2 := by
  rw [← (hT.eigenvectorBasis hn).sum_inner_mul_inner x (T x), Complex.re_sum]
  refine Finset.sum_congr rfl fun j _ => ?_
  rw [← hT, hT.apply_eigenvectorBasis, inner_smul_left, ← inner_conj_symm x]
  have h : ∀ z : ℂ, ((starRingEnd ℂ) z * z) = ((‖z‖ ^ 2 : ℝ) : ℂ) := by
    intro z; rw [mul_comm, Complex.mul_conj, Complex.normSq_eq_norm_sq]
  rw [mul_left_comm, h, RCLike.conj_ofReal]
  exact Complex.re_ofReal_mul _ _ |>.trans (by rw [Complex.ofReal_re]; rfl)

/-- Weyl monotonicity: if the form of `T'` exceeds that of `T` by at least `c ‖x‖²`, then every sorted
eigenvalue of `T'` exceeds the corresponding one of `T` by at least `c`. -/
lemma eigenvalue_add_le_of_form_le (hT : T.IsSymmetric) (hT' : T'.IsSymmetric)
    (hn : finrank ℂ E = n) (c : ℝ)
    (h : ∀ x, (⟪x, T x⟫_ℂ).re + c * ‖x‖ ^ 2 ≤ (⟪x, T' x⟫_ℂ).re) (k : Fin n) :
    hT.eigenvalues hn k + c ≤ hT'.eigenvalues hn k := by
  classical
  set u := hT.eigenvectorBasis hn
  set w := hT'.eigenvectorBasis hn
  let f : E →ₗ[ℂ] ({j : Fin n // j ≠ k} → ℂ) :=
    LinearMap.pi fun j => if k < j.1 then (innerSL ℂ (u j.1)).toLinearMap
      else (innerSL ℂ (w j.1)).toLinearMap
  have hdim : finrank ℂ ({j : Fin n // j ≠ k} → ℂ) < finrank ℂ E := by
    rw [finrank_fintype_fun_eq_card, hn]
    simpa using Fintype.card_subtype_lt (p := fun j : Fin n => j ≠ k) (x := k) (by simp)
  obtain ⟨x, hx, hx0⟩ := (Submodule.ne_bot_iff _).mp (f.ker_ne_bot_of_finrank_lt hdim)
  have hfx : ∀ j (hj : j ≠ k), f x ⟨j, hj⟩ = 0 := fun j hj => by
    rw [LinearMap.mem_ker.mp hx]; rfl
  have hu : ∀ j, k < j → ⟪u j, x⟫_ℂ = 0 := fun j hj => by
    simpa [f, hj] using hfx j hj.ne'
  have hw : ∀ j, j < k → ⟪w j, x⟫_ℂ = 0 := fun j hj => by
    simpa [f, hj.not_gt] using hfx j hj.ne
  have h1 : hT.eigenvalues hn k * ‖x‖ ^ 2 ≤ (⟪x, T x⟫_ℂ).re := by
    rw [re_inner_eq_sum hT hn, ← u.sum_sq_norm_inner_right x, Finset.mul_sum]
    refine Finset.sum_le_sum fun j _ => ?_
    rcases le_or_gt j k with hj | hj
    · exact mul_le_mul_of_nonneg_right (hT.eigenvalues_antitone hn hj) (by positivity)
    · simp [u, hu j hj]
  have h2 : (⟪x, T' x⟫_ℂ).re ≤ hT'.eigenvalues hn k * ‖x‖ ^ 2 := by
    rw [re_inner_eq_sum hT' hn, ← w.sum_sq_norm_inner_right x, Finset.mul_sum]
    refine Finset.sum_le_sum fun j _ => ?_
    rcases le_or_gt k j with hj | hj
    · exact mul_le_mul_of_nonneg_right (hT'.eigenvalues_antitone hn hj) (by positivity)
    · simp [w, hw j hj]
  have hpos : 0 < ‖x‖ ^ 2 := by positivity
  have := h x
  nlinarith

end FormBound

/-! ### The two helicity matrices and their branches -/

variable {n : Type*} [Fintype n] [DecidableEq n] {A K : Matrix n n ℂ}

/-- Helicity `-1/2` one-particle matrix `h_-(p) = A + p K`. For `p < 0` it equals `h_+(|p|)`. -/
noncomputable def hMinus (A K : Matrix n n ℂ) (p : ℝ) : Matrix n n ℂ := A + p • K

/-- Helicity `+1/2` one-particle matrix `h_+(p) = A - p K`. -/
noncomputable def hPlus (A K : Matrix n n ℂ) (p : ℝ) : Matrix n n ℂ := A - p • K

omit [Fintype n] [DecidableEq n] in
lemma hPlus_eq (A K : Matrix n n ℂ) (p : ℝ) : hPlus A K p = hMinus A K (-p) := by
  simp [hPlus, hMinus, sub_eq_add_neg]

omit [Fintype n] [DecidableEq n] in
lemma hMinus_isHermitian (hA : A.IsHermitian) (hK : K.IsHermitian) (p : ℝ) :
    (hMinus A K p).IsHermitian :=
  hA.add (IsSelfAdjoint.smul (IsSelfAdjoint.all p) hK)

omit [Fintype n] [DecidableEq n] in
lemma hPlus_isHermitian (hA : A.IsHermitian) (hK : K.IsHermitian) (p : ℝ) :
    (hPlus A K p).IsHermitian := hPlus_eq A K p ▸ hMinus_isHermitian hA hK (-p)

lemma toLin_hMinus (p : ℝ) (x : EuclideanSpace ℂ n) :
    (⟪x, toEuclideanLin (hMinus A K p) x⟫_ℂ).re =
      (⟪x, toEuclideanLin A x⟫_ℂ).re + p * (⟪x, toEuclideanLin K x⟫_ℂ).re := by
  have : hMinus A K p = A + (p : ℂ) • K := by ext; simp [hMinus]
  rw [this, map_add, map_smul, LinearMap.add_apply, inner_add_right, LinearMap.smul_apply,
    inner_smul_right]
  simp

/-- A positive definite `K` satisfies `a ‖x‖² ≤ ⟨x, K x⟩ ≤ b ‖x‖²` with `a > 0`. -/
lemma form_bounds (hK : K.PosDef) : ∃ a b : ℝ, 0 < a ∧ ∀ x : EuclideanSpace ℂ n,
    a * ‖x‖ ^ 2 ≤ (⟪x, toEuclideanLin K x⟫_ℂ).re ∧
      (⟪x, toEuclideanLin K x⟫_ℂ).re ≤ b * ‖x‖ ^ 2 := by
  have hS := isSymmetric_toEuclideanLin_iff.mpr hK.1
  have hn : finrank ℂ (EuclideanSpace ℂ n) = Fintype.card n := finrank_euclideanSpace
  have hpos : ∀ j, 0 < hS.eigenvalues hn j := fun j => by
    have := hK.eigenvalues_pos ((Fintype.equivOfCardEq (Fintype.card_fin _)) j)
    simpa [IsHermitian.eigenvalues, IsHermitian.eigenvalues₀] using! this
  obtain ⟨a, ha, hle⟩ : ∃ a : ℝ, 0 < a ∧ ∀ j, a ≤ hS.eigenvalues hn j := by
    rcases isEmpty_or_nonempty (Fin (Fintype.card n)) with h | h
    · exact ⟨1, one_pos, fun j => h.elim j⟩
    · obtain ⟨j, hj⟩ := Finite.exists_min (hS.eigenvalues hn)
      exact ⟨_, hpos j, hj⟩
  refine ⟨a, ∑ j, hS.eigenvalues hn j, ha, fun x => ?_⟩
  rw [re_inner_eq_sum hS hn, ← (hS.eigenvectorBasis hn).sum_sq_norm_inner_right x,
    Finset.mul_sum, Finset.mul_sum]
  exact ⟨Finset.sum_le_sum fun j _ => mul_le_mul_of_nonneg_right (hle j) (by positivity),
    Finset.sum_le_sum fun j _ => mul_le_mul_of_nonneg_right
      (Finset.single_le_sum (fun i _ => (hpos i).le) (Finset.mem_univ j)) (by positivity)⟩

/-- The `k`-th energy branch of `h_-`: its `k`-th eigenvalue (in decreasing order, with multiplicity)
as a function of `p`. -/
noncomputable def branchMinus (hA : A.IsHermitian) (hK : K.IsHermitian)
    (k : Fin (Fintype.card n)) (p : ℝ) : ℝ := (hMinus_isHermitian hA hK p).eigenvalues₀ k

/-- The `k`-th energy branch of `h_+`. -/
noncomputable def branchPlus (hA : A.IsHermitian) (hK : K.IsHermitian)
    (k : Fin (Fintype.card n)) (p : ℝ) : ℝ := (hPlus_isHermitian hA hK p).eigenvalues₀ k

/-- The branches of `h_+` are those of `h_-` continued to negative `p`. -/
lemma branchPlus_eq (hA : A.IsHermitian) (hK : K.IsHermitian) (k : Fin (Fintype.card n)) (p : ℝ) :
    branchPlus hA hK k p = branchMinus hA hK k (-p) := by
  unfold branchPlus branchMinus; congr 1; simp only [hPlus_eq]

/-- At `p = 0` the branches of `h_-` start at the eigenvalues `a_k` of `A`. -/
lemma branchMinus_zero (hA : A.IsHermitian) (hK : K.IsHermitian) (k : Fin (Fintype.card n)) :
    branchMinus hA hK k 0 = hA.eigenvalues₀ k := by
  have h : hMinus A K 0 = A := by simp [hMinus]
  unfold branchMinus; simp only [h]

/-- Every branch of `h_-` rises at least at rate `a > 0` and at most at rate `b`. -/
lemma branch_bounds (hA : A.IsHermitian) (hK : K.PosDef) : ∃ a b : ℝ, 0 < a ∧
    ∀ (k : Fin (Fintype.card n)) (p q : ℝ), p ≤ q →
      branchMinus hA hK.1 k p + a * (q - p) ≤ branchMinus hA hK.1 k q ∧
      branchMinus hA hK.1 k q ≤ branchMinus hA hK.1 k p + b * (q - p) := by
  obtain ⟨a, b, ha, hab⟩ := form_bounds hK
  refine ⟨a, b, ha, fun k p q hpq => ⟨?_, ?_⟩⟩
  · refine eigenvalue_add_le_of_form_le _ _ _ _ (fun x => ?_) k
    rw [toLin_hMinus, toLin_hMinus]
    nlinarith [mul_le_mul_of_nonneg_left (hab x).1 (sub_nonneg.2 hpq)]
  · have := eigenvalue_add_le_of_form_le
      (isSymmetric_toEuclideanLin_iff.mpr (hMinus_isHermitian hA hK.1 q))
      (isSymmetric_toEuclideanLin_iff.mpr (hMinus_isHermitian hA hK.1 p))
      finrank_euclideanSpace (-(b * (q - p))) (fun x => ?_) k
    · unfold branchMinus IsHermitian.eigenvalues₀; linarith
    rw [toLin_hMinus, toLin_hMinus]
    nlinarith [mul_le_mul_of_nonneg_left (hab x).2 (sub_nonneg.2 hpq)]

/-- Every eigenvalue of `h_-(p)` strictly increases with `p`. -/
lemma branchMinus_strictMono (hA : A.IsHermitian) (hK : K.PosDef) (k : Fin (Fintype.card n)) :
    StrictMono (branchMinus hA hK.1 k) := by
  obtain ⟨a, b, ha, h⟩ := branch_bounds hA hK
  intro p q hpq
  nlinarith [(h k p q hpq.le).1, mul_pos ha (sub_pos.2 hpq)]

/-- Every branch is continuous in `p`. -/
lemma branchMinus_continuous (hA : A.IsHermitian) (hK : K.PosDef) (k : Fin (Fintype.card n)) :
    Continuous (branchMinus hA hK.1 k) := by
  obtain ⟨a, b, ha, h⟩ := branch_bounds hA hK
  have key : ∀ p q, p ≤ q → |branchMinus hA hK.1 k p - branchMinus hA hK.1 k q| ≤ |b| * |p - q| := by
    intro p q hpq
    have h1 := h k p q hpq
    have h2 : 0 ≤ a * (q - p) := mul_nonneg ha.le (sub_nonneg.2 hpq)
    rw [abs_sub_comm, abs_of_nonneg (by linarith), abs_sub_comm p q,
      abs_of_nonneg (sub_nonneg.2 hpq)]
    nlinarith [mul_le_mul_of_nonneg_right (le_abs_self b) (sub_nonneg.2 hpq)]
  refine (LipschitzWith.of_dist_le_mul (K := ⟨|b|, abs_nonneg b⟩) fun p q => ?_).continuous
  rw [Real.dist_eq, Real.dist_eq]
  rcases le_total p q with hpq | hpq
  · exact key p q hpq
  · rw [abs_sub_comm, abs_sub_comm p q]; exact key q p hpq

/-- Every eigenvalue of `h_-(p)` rises to `+∞`. -/
lemma branchMinus_tendsto_atTop (hA : A.IsHermitian) (hK : K.PosDef)
    (k : Fin (Fintype.card n)) : Tendsto (branchMinus hA hK.1 k) atTop atTop := by
  obtain ⟨a, b, ha, h⟩ := branch_bounds hA hK
  refine tendsto_atTop_mono' atTop ?_
    (tendsto_atTop_add_const_left atTop (branchMinus hA hK.1 k 0) (tendsto_id.const_mul_atTop ha))
  filter_upwards [eventually_ge_atTop 0] with p hp
  simpa using (h k 0 p hp).1

/-- Continued to `p → -∞`, every branch falls to `-∞`. -/
lemma branchMinus_tendsto_atBot (hA : A.IsHermitian) (hK : K.PosDef)
    (k : Fin (Fintype.card n)) : Tendsto (branchMinus hA hK.1 k) atBot atBot := by
  obtain ⟨a, b, ha, h⟩ := branch_bounds hA hK
  refine tendsto_atBot_mono' atBot ?_
    (tendsto_atBot_add_const_left atBot (branchMinus hA hK.1 k 0) (tendsto_id.const_mul_atBot ha))
  filter_upwards [eventually_le_atBot 0] with p hp
  have := (h k p 0 hp).1
  simp only [id]; linarith

/-- Every eigenvalue of `h_+(p)` strictly decreases with `p`. -/
lemma branchPlus_strictAnti (hA : A.IsHermitian) (hK : K.PosDef) (k : Fin (Fintype.card n)) :
    StrictAnti (branchPlus hA hK.1 k) := fun p q hpq => by
  rw [branchPlus_eq, branchPlus_eq]
  exact branchMinus_strictMono hA hK k (neg_lt_neg hpq)

/-- Every eigenvalue of `h_+(p)` falls to `-∞`. -/
lemma branchPlus_tendsto_atBot (hA : A.IsHermitian) (hK : K.PosDef)
    (k : Fin (Fintype.card n)) : Tendsto (branchPlus hA hK.1 k) atTop atBot := by
  have := (branchMinus_tendsto_atBot hA hK k).comp tendsto_neg_atTop_atBot
  exact this.congr fun p => (branchPlus_eq hA hK.1 k p).symm

/-- On the whole real line each branch crosses zero exactly once. -/
lemma existsUnique_crossing (hA : A.IsHermitian) (hK : K.PosDef) (k : Fin (Fintype.card n)) :
    ∃! p : ℝ, branchMinus hA hK.1 k p = 0 := by
  obtain ⟨p, hp⟩ := (branchMinus_continuous hA hK k).surjective
    (branchMinus_tendsto_atTop hA hK k) (branchMinus_tendsto_atBot hA hK k) 0
  exact ⟨p, hp, fun q hq => (branchMinus_strictMono hA hK k).injective (hq.trans hp.symm)⟩

/-- The signed momentum at which branch `k` crosses zero. Positive: helicity `-1/2` at `p`.
Negative: helicity `+1/2` at `|p|`. -/
noncomputable def crossing (hA : A.IsHermitian) (hK : K.PosDef) (k : Fin (Fintype.card n)) : ℝ :=
  (existsUnique_crossing hA hK k).choose

lemma branchMinus_eq_zero_iff (hA : A.IsHermitian) (hK : K.PosDef) (k : Fin (Fintype.card n))
    (p : ℝ) : branchMinus hA hK.1 k p = 0 ↔ crossing hA hK k = p := by
  have h := (existsUnique_crossing hA hK k).choose_spec
  exact ⟨fun hp => (h.2 p hp).symm, fun hp => hp ▸ h.1⟩

/-- The crossing lies at positive, negative or zero signed momentum according to whether `a_k` is
negative, positive or zero. -/
lemma crossing_sign (hA : A.IsHermitian) (hK : K.PosDef) (k : Fin (Fintype.card n)) :
    (0 < crossing hA hK k ↔ hA.eigenvalues₀ k < 0) ∧
    (crossing hA hK k < 0 ↔ 0 < hA.eigenvalues₀ k) ∧
    (crossing hA hK k = 0 ↔ hA.eigenvalues₀ k = 0) := by
  have h0 := (branchMinus_eq_zero_iff hA hK k _).2 rfl
  have hm := branchMinus_strictMono hA hK k
  rw [← branchMinus_zero hA hK.1 k]
  refine ⟨?_, ?_, ?_⟩
  · rw [← hm.lt_iff_lt, h0]
  · rw [← hm.lt_iff_lt, h0]
  · rw [← hm.injective.eq_iff, h0, eq_comm]

/-! ### Degeneracy and the determinant polynomial -/

/-- The number of sorted eigenvalues equal to `μ` is the dimension of the `μ`-eigenspace. -/
lemma card_eigenvalues₀_eq {H : Matrix n n ℂ} (hH : H.IsHermitian) (μ : ℝ) :
    #{k | hH.eigenvalues₀ k = μ} = finrank ℂ (LinearMap.ker (H - (μ : ℂ) • 1).mulVecLin) := by
  have hS := isSymmetric_toEuclideanLin_iff.mpr hH
  have h := hS.card_filter_eigenvalues_eq finrank_euclideanSpace (μ : ℂ)
  have e : LinearMap.ker (H - (μ : ℂ) • 1).mulVecLin =
      (End.eigenspace (toEuclideanLin H) (μ : ℂ)).map
        (WithLp.linearEquiv 2 ℂ (n → ℂ)).toLinearMap := by
    ext v
    rw [Submodule.mem_map_equiv, End.mem_eigenspace_iff, LinearMap.mem_ker, mulVecLin_apply,
      sub_mulVec, sub_eq_zero, smul_mulVec, one_mulVec, ← (WithLp.linearEquiv 2 ℂ (n → ℂ)).injective.eq_iff]
    rfl
  rw [e, LinearEquiv.finrank_map_eq, ← h]
  congr 1; ext k
  simp only [Finset.mem_filter_univ]
  exact Complex.ofReal_inj.symm

/-- The polynomial `det (A + X K)`. -/
noncomputable def detPoly (A K : Matrix n n ℂ) : ℂ[X] := (A.map C + (X : ℂ[X]) • K.map C).det

/-- At a real `p` the polynomial is `det h_-(p)`. -/
lemma detPoly_eval (A K : Matrix n n ℂ) (p : ℝ) :
    (detPoly A K).eval (p : ℂ) = (hMinus A K p).det := by
  rw [detPoly, ← coe_evalRingHom, RingHom.map_det]
  congr 1; ext i j; simp [hMinus]; ring

/-- With `K = Sᴴ S`, the pencil `A + p K` is congruent to `p - M` with `M = -(S⁻¹)ᴴ A S⁻¹` Hermitian. -/
lemma exists_congruence (hA : A.IsHermitian) (hK : K.PosDef) :
    ∃ M : Matrix n n ℂ, M.IsHermitian ∧ detPoly A K = C K.det * M.charpoly ∧
      ∀ p : ℝ, finrank ℂ (LinearMap.ker (hMinus A K p).mulVecLin) =
        finrank ℂ (LinearMap.ker (M - (p : ℂ) • 1).mulVecLin) := by
  obtain ⟨S, hS⟩ : ∃ S : Matrix n n ℂ, K = Sᴴ * S :=
    CStarAlgebra.nonneg_iff_eq_star_mul_self.mp hK.posSemidef.nonneg
  have hdet : K.det = Sᴴ.det * S.det := by rw [hS, det_mul]
  have hne : Sᴴ.det * S.det ≠ 0 := hdet ▸ hK.det_pos.ne'
  have hu : IsUnit S.det := (right_ne_zero_of_mul hne).isUnit
  have hu' : IsUnit Sᴴ.det := (left_ne_zero_of_mul hne).isUnit
  set B := (S⁻¹)ᴴ * A * S⁻¹ with hB
  have hBA : Sᴴ * B * S = A := by
    rw [hB, conjTranspose_nonsing_inv, mul_assoc, mul_assoc, mul_assoc, nonsing_inv_mul _ hu,
      ← mul_assoc, mul_nonsing_inv _ hu', one_mul, mul_one]
  have hBh : B.IsHermitian := isHermitian_conjTranspose_mul_mul _ hA
  refine ⟨-B, hBh.neg, ?_, fun p => ?_⟩
  · have : A.map C + (X : ℂ[X]) • K.map C = Sᴴ.map C * charmatrix (-B) * S.map C := by
      rw [charmatrix]
      conv_lhs => rw [hS, ← hBA]
      have h1 : ((-B).map C : Matrix n n ℂ[X]) = - B.map C := by ext; simp
      have h2 : Matrix.scalar n (X : ℂ[X]) = (X : ℂ[X]) • (1 : Matrix n n ℂ[X]) := by
        exact (smul_one_eq_diagonal (X : ℂ[X])).symm
      simp only [Matrix.map_mul, RingHom.mapMatrix_apply, h1, h2, mul_sub, sub_mul]
      simp [add_comm]
    rw [detPoly, this, det_mul, det_mul, Matrix.charpoly, hdet, C_mul]
    have h1 : ∀ Q : Matrix n n ℂ, (Q.map C).det = C Q.det := fun Q => (RingHom.map_det C Q).symm
    rw [h1, h1]; ring
  · have : hMinus A K p = Sᴴ * (-(-B - (p : ℂ) • 1)) * S := by
      conv_lhs => rw [hMinus, hS, ← hBA]
      ext i j
      simp [mul_add, add_mul, add_comm]
    have hr : (hMinus A K p).rank = (-B - (p : ℂ) • (1 : Matrix n n ℂ)).rank := by
      have hn : Sᴴ * (-(-B - (p : ℂ) • 1)) * S = Sᴴ * (-B - (p : ℂ) • 1) * (-S) := by
        rw [mul_neg, neg_mul, mul_neg]
      rw [this, hn, rank_mul_eq_left_of_isUnit_det _ _ (by rw [det_neg]; exact (isUnit_neg_one.pow _).mul hu),
        rank_mul_eq_right_of_isUnit_det _ _ hu']
    have h1 := (hMinus A K p).mulVecLin.finrank_range_add_finrank_ker
    have h2 := (-B - (p : ℂ) • (1 : Matrix n n ℂ)).mulVecLin.finrank_range_add_finrank_ker
    rw [finrank_range_mulVecLin] at h1 h2
    omega

/-- The number of independent zero-energy states of `h_-(p)` is the number of branches crossing at `p`. -/
lemma finrank_ker_hMinus (hA : A.IsHermitian) (hK : K.PosDef) (p : ℝ) :
    finrank ℂ (LinearMap.ker (hMinus A K p).mulVecLin) = #{k | crossing hA hK k = p} := by
  have := card_eigenvalues₀_eq (hMinus_isHermitian hA hK.1 p) 0
  rw [Complex.ofReal_zero, zero_smul, sub_zero] at this
  rw [← this]
  simp only [← branchMinus_eq_zero_iff]; rfl

/-- The number of independent zero-energy states of `h_+(p)` is the number of branches crossing at `-p`. -/
lemma finrank_ker_hPlus (hA : A.IsHermitian) (hK : K.PosDef) (p : ℝ) :
    finrank ℂ (LinearMap.ker (hPlus A K p).mulVecLin) = #{k | -crossing hA hK k = p} := by
  rw [hPlus_eq, finrank_ker_hMinus hA hK]
  simp only [neg_eq_iff_eq_neg]

/-- Zero-energy states exist at only finitely many signed momenta. So the sums `∑ᶠ` below really
are finite sums (Lean sets `∑ᶠ` to zero if infinitely many terms are non-zero). -/
theorem finite_zero_momenta (hA : A.IsHermitian) (hK : K.PosDef) :
    {p : ℝ | finrank ℂ (LinearMap.ker (hMinus A K p).mulVecLin) ≠ 0}.Finite := by
  refine (Set.finite_range (crossing hA hK)).subset fun p hp => ?_
  rw [Set.mem_ofPred_eq, finrank_ker_hMinus hA hK, Finset.card_ne_zero] at hp
  obtain ⟨k, hk⟩ := hp
  exact ⟨k, by simpa using hk⟩

/-- The roots of `det (A + X K)`, with multiplicity, are exactly the `N` real crossing momenta. -/
theorem detPoly_roots (hA : A.IsHermitian) (hK : K.PosDef) :
    (detPoly A K).roots = Finset.univ.val.map fun k => (crossing hA hK k : ℂ) := by
  obtain ⟨M, hM, hdet, hker⟩ := exists_congruence hA hK
  have h : Finset.univ.val.map hM.eigenvalues₀ = Finset.univ.val.map (crossing hA hK) := by
    ext p
    have h1 := card_eigenvalues₀_eq hM p
    rw [← hker, finrank_ker_hMinus hA hK] at h1
    rw [Multiset.count_map, Multiset.count_map]
    simpa [Finset.card_def, eq_comm] using h1
  rw [hdet, roots_C_mul _ hK.det_pos.ne', hM.roots_charpoly_eq_eigenvalues₀]
  have := congrArg (Multiset.map ((↑) : ℝ → ℂ)) h
  rw [Multiset.map_map, Multiset.map_map] at this
  exact this

/-- `det (A + X K)` has degree `N`. -/
theorem detPoly_natDegree (hA : A.IsHermitian) (hK : K.PosDef) :
    (detPoly A K).natDegree = Fintype.card n := by
  obtain ⟨M, hM, hdet, -⟩ := exists_congruence hA hK
  rw [hdet, natDegree_C_mul hK.det_pos.ne', charpoly_natDegree_eq_dim]

/-- `det (A + X K) = det K · ∏ₖ (X - pₖ)` with real `pₖ`, the crossing momenta. -/
theorem detPoly_eq_prod (hA : A.IsHermitian) (hK : K.PosDef) :
    detPoly A K = C K.det * ∏ k, (X - C (crossing hA hK k : ℂ)) := by
  obtain ⟨M, hM, hdet, -⟩ := exists_congruence hA hK
  have hs : (detPoly A K).Splits := hdet ▸ (Splits.C _).mul hM.splits_charpoly
  have hl : (detPoly A K).leadingCoeff = K.det := by
    rw [hdet, leadingCoeff_C_mul_of_isUnit hK.det_pos.ne'.isUnit, M.charpoly_monic, mul_one]
  rw [hs.eq_prod_roots, hl, detPoly_roots hA hK, Multiset.map_map]
  rfl

/-- The multiplicity of a real root `p` is the number of independent zero-energy states there. -/
theorem rootMultiplicity_detPoly (hA : A.IsHermitian) (hK : K.PosDef) (p : ℝ) :
    (detPoly A K).rootMultiplicity (p : ℂ) =
      finrank ℂ (LinearMap.ker (hMinus A K p).mulVecLin) := by
  rw [finrank_ker_hMinus hA hK, ← count_roots, detPoly_roots hA hK, Multiset.count_map,
    Finset.card_def, Finset.filter_val]
  congr 1
  refine Multiset.filter_congr fun k _ => ?_
  rw [Complex.ofReal_inj, eq_comm]

/-- `det (A + X K)` is a real polynomial of degree `N` that splits over the reals: it has exactly `N`
real zeros counted with multiplicity. -/
theorem detPoly_splits_real (hA : A.IsHermitian) (hK : K.PosDef) :
    ∃ q : ℝ[X], q.natDegree = Fintype.card n ∧ q.Splits ∧ q.roots.card = Fintype.card n ∧
      detPoly A K = q.map Complex.ofRealHom := by
  have hd : K.det = ((K.det.re : ℝ) : ℂ) := by
    apply Complex.ext <;> simp [(Complex.pos_iff.1 hK.det_pos).2.symm]
  have hs : (C K.det.re * ∏ k, (X - C (crossing hA hK k))).Splits :=
    (Splits.C _).mul (Splits.prod fun k _ => Splits.X_sub_C _)
  have he : detPoly A K = (C K.det.re * ∏ k, (X - C (crossing hA hK k))).map Complex.ofRealHom := by
    rw [detPoly_eq_prod hA hK, Polynomial.map_mul, Polynomial.map_prod]
    simp [← hd]
  have hn : (C K.det.re * ∏ k, (X - C (crossing hA hK k))).natDegree = Fintype.card n := by
    have := detPoly_natDegree hA hK
    rwa [he, natDegree_map] at this
  exact ⟨_, hn, hs, by rw [← hs.natDegree_eq_card_roots, hn], he⟩

/-- Counting a finite family by its values in a set. -/
lemma finsum_card_fiber {ι : Type*} [Fintype ι] (z : ι → ℝ) (s : Set ℝ) [DecidablePred (· ∈ s)] :
    ∑ᶠ p ∈ s, #{k | z k = p} = #{k | z k ∈ s} := by
  classical
  rw [finsum_mem_eq_sum_of_inter_support_eq (t := (Finset.univ.image z).filter (· ∈ s))]
  · rw [Finset.card_eq_sum_card_fiberwise (f := z) (t := (Finset.univ.image z).filter (· ∈ s))]
    · refine Finset.sum_congr rfl fun p hp => ?_
      congr 1; ext k
      simp only [Finset.mem_filter, Finset.mem_univ, true_and] at hp ⊢
      exact ⟨fun h => ⟨h ▸ hp.2, h⟩, fun h => h.2⟩
    · intro k hk; simpa using hk
  · ext p
    simp only [Set.mem_inter_iff, Function.mem_support, Finset.coe_filter, Finset.mem_image,
      Finset.mem_univ, true_and, Set.mem_ofPred_eq, ne_eq, Finset.card_eq_zero]
    refine ⟨fun h => ⟨⟨?_, h.1⟩, h.2⟩, fun h => ⟨h.1.2, h.2⟩⟩
    obtain ⟨k, hk⟩ := Finset.ne_empty_iff_nonempty.1 h.2
    exact ⟨k, by simpa using hk⟩

/-- Helicity `-1/2`: summed over all `p > 0`, the number of zero-energy states equals the number of
negative eigenvalues of `A` itself (Sylvester's inertia law, obtained from the branches). -/
theorem count_zero_states_minus (hA : A.IsHermitian) (hK : K.PosDef) :
    ∑ᶠ p ∈ Set.Ioi (0 : ℝ), finrank ℂ (LinearMap.ker (hMinus A K p).mulVecLin) =
      #{k | hA.eigenvalues₀ k < 0} := by
  simp only [finrank_ker_hMinus hA hK]
  rw [finsum_card_fiber]
  simp only [Set.mem_Ioi, (crossing_sign hA hK _).1]

/-- Helicity `+1/2`: summed over all `p > 0`, the number of zero-energy states equals the number of
positive eigenvalues of `A`. -/
theorem count_zero_states_plus (hA : A.IsHermitian) (hK : K.PosDef) :
    ∑ᶠ p ∈ Set.Ioi (0 : ℝ), finrank ℂ (LinearMap.ker (hPlus A K p).mulVecLin) =
      #{k | 0 < hA.eigenvalues₀ k} := by
  simp only [finrank_ker_hPlus hA hK]
  rw [finsum_card_fiber (fun k => -crossing hA hK k)]
  simp only [Set.mem_Ioi, neg_pos, (crossing_sign hA hK _).2.1]

/-- At `p = 0` the number of zero-energy states (per helicity) is the number of zero eigenvalues of `A`. -/
theorem count_zero_states_rest (hA : A.IsHermitian) (hK : K.PosDef) :
    finrank ℂ (LinearMap.ker A.mulVecLin) = #{k | hA.eigenvalues₀ k = 0} := by
  have := finrank_ker_hMinus hA hK 0
  simp only [(crossing_sign hA hK _).2.2] at this
  rw [← this, hMinus, zero_smul, add_zero]

/-- Paragraph "No gap can open", final count: helicity `-1/2` at `p > 0`, helicity `+1/2` at `p > 0`,
and `p = 0` (counted once) together give exactly `N` zeros, counted with degeneracy, for any `A`. -/
theorem count_zero_states_total (hA : A.IsHermitian) (hK : K.PosDef) :
    ∑ᶠ p ∈ Set.Ioi (0 : ℝ), finrank ℂ (LinearMap.ker (hMinus A K p).mulVecLin) +
      ∑ᶠ p ∈ Set.Ioi (0 : ℝ), finrank ℂ (LinearMap.ker (hPlus A K p).mulVecLin) +
      finrank ℂ (LinearMap.ker A.mulVecLin) = Fintype.card n := by
  rw [count_zero_states_minus hA hK, count_zero_states_plus hA hK, count_zero_states_rest hA hK]
  have h1 : #{k | hA.eigenvalues₀ k < 0} + #{k | ¬ hA.eigenvalues₀ k < 0} = Fintype.card n := by
    rw [Finset.card_filter_add_card_filter_not]; simp
  have h2 : #{k | ¬ hA.eigenvalues₀ k < 0} =
      #{k | 0 < hA.eigenvalues₀ k} + #{k | hA.eigenvalues₀ k = 0} := by
    rw [← Finset.card_union_of_disjoint]
    · congr 1; ext k
      simp only [Finset.mem_filter, Finset.mem_univ, true_and, Finset.mem_union, not_lt]
      rw [le_iff_lt_or_eq, eq_comm (a := (0 : ℝ))]
    · rw [Finset.disjoint_filter]; intro k _ h; exact h.ne'
  omega

/-- If `a_k < 0`, branch `k` of `h_-` crosses zero exactly once in `p ≥ 0`, and branch `k` of `h_+`
never does. -/
theorem branch_zero_of_neg (hA : A.IsHermitian) (hK : K.PosDef) (k : Fin (Fintype.card n))
    (h : hA.eigenvalues₀ k < 0) :
    (∃! p : ℝ, 0 ≤ p ∧ branchMinus hA hK.1 k p = 0) ∧
      ∀ p : ℝ, 0 ≤ p → branchPlus hA hK.1 k p ≠ 0 := by
  have hc := (crossing_sign hA hK k).1.2 h
  refine ⟨⟨_, ⟨hc.le, (branchMinus_eq_zero_iff hA hK k _).2 rfl⟩,
    fun q hq => ((branchMinus_eq_zero_iff hA hK k q).1 hq.2).symm⟩, fun p hp h0 => ?_⟩
  rw [branchPlus_eq, branchMinus_eq_zero_iff hA hK] at h0
  linarith

/-- If `a_k > 0`, branch `k` of `h_+` crosses zero exactly once in `p ≥ 0`, and branch `k` of `h_-`
never does. -/
theorem branch_zero_of_pos (hA : A.IsHermitian) (hK : K.PosDef) (k : Fin (Fintype.card n))
    (h : 0 < hA.eigenvalues₀ k) :
    (∃! p : ℝ, 0 ≤ p ∧ branchPlus hA hK.1 k p = 0) ∧
      ∀ p : ℝ, 0 ≤ p → branchMinus hA hK.1 k p ≠ 0 := by
  have hc := (crossing_sign hA hK k).2.1.2 h
  simp only [branchPlus_eq, ne_eq, branchMinus_eq_zero_iff hA hK]
  exact ⟨⟨-crossing hA hK k, ⟨by linarith, by ring⟩, fun q hq => by linarith [hq.2]⟩,
    fun p hp h0 => by linarith⟩

/-- If `a_k = 0`, the only crossing, for both helicities, is at `p = 0`. -/
theorem branch_zero_of_zero (hA : A.IsHermitian) (hK : K.PosDef) (k : Fin (Fintype.card n))
    (h : hA.eigenvalues₀ k = 0) (p : ℝ) :
    (branchMinus hA hK.1 k p = 0 ↔ p = 0) ∧ (branchPlus hA hK.1 k p = 0 ↔ p = 0) := by
  have hc := (crossing_sign hA hK k).2.2.2 h
  simp only [branchPlus_eq, branchMinus_eq_zero_iff hA hK, hc]
  exact ⟨eq_comm, by rw [eq_comm, neg_eq_zero]⟩

/-! ### Energies and gaps -/

/-- `E` is an energy level of `H`: there is a nonzero state `v` with `H v = E v`. -/
def IsEnergy {m : Type*} [Fintype m] (H : Matrix m m ℂ) (E : ℝ) : Prop :=
  ∃ v : m → ℂ, v ≠ 0 ∧ H *ᵥ v = (E : ℂ) • v

/-- The spectrum has a gap around zero: all energies of both helicities at all momenta satisfy
`Δ ≤ |E|` for one fixed `Δ > 0`. -/
def HasGap {m : Type*} [Fintype m] (A K : Matrix m m ℂ) : Prop :=
  ∃ Δ : ℝ, 0 < Δ ∧ ∀ p : ℝ, 0 ≤ p → ∀ E : ℝ,
    IsEnergy (hMinus A K p) E ∨ IsEnergy (hPlus A K p) E → Δ ≤ |E|

lemma isEnergy_iff_det {H : Matrix n n ℂ} {E : ℝ} :
    IsEnergy H E ↔ (H - (E : ℂ) • 1).det = 0 := by
  rw [← exists_mulVec_eq_zero_iff]
  simp only [IsEnergy, sub_mulVec, smul_mulVec, one_mulVec, sub_eq_zero]

lemma isEnergy_iff_eigenvalue {H : Matrix n n ℂ} (hH : H.IsHermitian) (E : ℝ) :
    IsEnergy H E ↔ ∃ k, hH.eigenvalues₀ k = E := by
  have h : (∃ k, hH.eigenvalues₀ k = E) ↔ #{k | hH.eigenvalues₀ k = E} ≠ 0 := by
    simp [Finset.filter_eq_empty_iff]
  rw [h, card_eigenvalues₀_eq hH, ne_eq, Submodule.finrank_eq_zero, ← ne_eq, Submodule.ne_bot_iff]
  simp only [IsEnergy, LinearMap.mem_ker, mulVecLin_apply, sub_mulVec, smul_mulVec, one_mulVec,
    sub_eq_zero, and_comm]

/-- The branches are the complete spectrum of `h_-(p)`. -/
theorem isEnergy_hMinus_iff (hA : A.IsHermitian) (hK : K.IsHermitian) (p E : ℝ) :
    IsEnergy (hMinus A K p) E ↔ ∃ k, branchMinus hA hK k p = E :=
  isEnergy_iff_eigenvalue _ E

/-- The branches are the complete spectrum of `h_+(p)`. -/
theorem isEnergy_hPlus_iff (hA : A.IsHermitian) (hK : K.IsHermitian) (p E : ℝ) :
    IsEnergy (hPlus A K p) E ↔ ∃ k, branchPlus hA hK k p = E :=
  isEnergy_iff_eigenvalue _ E

/-- For `N ≥ 1` some helicity has a zero-energy state at some momentum `p ≥ 0`. -/
theorem exists_zero_energy_state [Nonempty n] (hA : A.IsHermitian) (hK : K.PosDef) :
    ∃ p : ℝ, 0 ≤ p ∧ ∃ v : n → ℂ, v ≠ 0 ∧ (hMinus A K p *ᵥ v = 0 ∨ hPlus A K p *ᵥ v = 0) := by
  have k : Fin (Fintype.card n) := ⟨0, Fintype.card_pos⟩
  have h0 := (branchMinus_eq_zero_iff hA hK k _).2 rfl
  rcases le_total 0 (crossing hA hK k) with h | h
  · obtain ⟨v, hv, he⟩ := (isEnergy_hMinus_iff hA hK.1 _ 0).2 ⟨k, h0⟩
    exact ⟨_, h, v, hv, Or.inl (by simpa using he)⟩
  · obtain ⟨v, hv, he⟩ := (isEnergy_hPlus_iff hA hK.1 (-crossing hA hK k) 0).2
      ⟨k, by rw [branchPlus_eq, neg_neg, h0]⟩
    exact ⟨_, neg_nonneg.2 h, v, hv, Or.inr (by simpa using he)⟩

/-- No gap can open: for `N ≥ 1`, any Hermitian `A` and any positive definite `K`. -/
theorem no_gap [Nonempty n] (hA : A.IsHermitian) (hK : K.PosDef) : ¬ HasGap A K := by
  rintro ⟨Δ, hΔ, h⟩
  obtain ⟨p, hp, v, hv, hz⟩ := exists_zero_energy_state hA hK
  have := h p hp 0 (hz.imp (fun h => ⟨v, hv, by simpa using h⟩) fun h => ⟨v, hv, by simpa using h⟩)
  rw [abs_zero] at this; linarith

/-- Degeneracy must be counted. For `N = 2`, `A = -1`, `K = 1`, the only zero for either helicity is at
`p = 1`: one surface, not two (it is doubly degenerate). -/
theorem coincident_crossings (p : ℝ) (hp : 0 ≤ p) :
    ((hMinus (-1 : Matrix (Fin 2) (Fin 2) ℂ) 1 p).det = 0 ↔ p = 1) ∧
      (hPlus (-1 : Matrix (Fin 2) (Fin 2) ℂ) 1 p).det ≠ 0 := by
  have h1 : (hMinus (-1 : Matrix (Fin 2) (Fin 2) ℂ) 1 p).det = (((p - 1) ^ 2 : ℝ) : ℂ) := by
    simp [hMinus, det_fin_two]; ring
  have h2 : (hPlus (-1 : Matrix (Fin 2) (Fin 2) ℂ) 1 p).det = (((p + 1) ^ 2 : ℝ) : ℂ) := by
    simp [hPlus, det_fin_two]; ring
  rw [h1, h2, ne_eq, Complex.ofReal_eq_zero, Complex.ofReal_eq_zero, sq_eq_zero_iff,
    sq_eq_zero_iff, sub_eq_zero]
  exact ⟨Iff.rfl, by positivity⟩

/-! ### Contrast: a Dirac mass opens a gap -/

/-- `p`-independent part of the Dirac Hamiltonian `[[p, M], [M*, -p]]`. -/
noncomputable def diracA (M : ℂ) : Matrix (Fin 2) (Fin 2) ℂ := !![0, M; star M, 0]

/-- Kinetic part `diag(1, -1)` of the Dirac Hamiltonian; the second field has opposite chirality. -/
noncomputable def diracK : Matrix (Fin 2) (Fin 2) ℂ := !![1, 0; 0, -1]

lemma dirac_hMinus (M : ℂ) (p : ℝ) :
    hMinus (diracA M) diracK p = !![(p : ℂ), M; star M, -(p : ℂ)] := by
  ext i j; fin_cases i <;> fin_cases j <;> simp [hMinus, diracA, diracK]

/-- The energies with a Dirac mass are `± √(p² + |M|²)`. -/
theorem dirac_energy_iff (M : ℂ) (p E : ℝ) :
    IsEnergy (hMinus (diracA M) diracK p) E ↔ E = √(p ^ 2 + ‖M‖ ^ 2) ∨ E = -√(p ^ 2 + ‖M‖ ^ 2) := by
  have h : (hMinus (diracA M) diracK p - (E : ℂ) • 1).det =
      ((E ^ 2 - (p ^ 2 + ‖M‖ ^ 2) : ℝ) : ℂ) := by
    rw [dirac_hMinus, det_fin_two]
    have := Complex.mul_conj M
    rw [Complex.normSq_eq_norm_sq] at this
    simp at this ⊢
    linear_combination -this
  rw [isEnergy_iff_det, h, Complex.ofReal_eq_zero, sub_eq_zero, ← sq_eq_sq_iff_eq_or_eq_neg,
    Real.sq_sqrt (by positivity)]

/-- A Dirac mass has gap exactly `|M|`: no energy is closer to zero, and `|M|` is reached at `p = 0`. -/
theorem dirac_gap (M : ℂ) :
    (∀ p E : ℝ, IsEnergy (hMinus (diracA M) diracK p) E → ‖M‖ ≤ |E|) ∧
      IsEnergy (hMinus (diracA M) diracK 0) ‖M‖ := by
  refine ⟨fun p E h => ?_, (dirac_energy_iff M 0 _).2 (Or.inl (by simp))⟩
  have h1 : ‖M‖ ≤ √(p ^ 2 + ‖M‖ ^ 2) := Real.le_sqrt_of_sq_le (by nlinarith [sq_nonneg p])
  rcases (dirac_energy_iff M p E).1 h with h | h
  · rw [h]; exact h1.trans (le_abs_self _)
  · rw [h, abs_neg]; exact h1.trans (le_abs_self _)

/-- The Dirac Hamiltonian has a gap exactly when `M ≠ 0`. -/
theorem dirac_hasGap_iff (M : ℂ) : HasGap (diracA M) diracK ↔ M ≠ 0 := by
  constructor
  · rintro ⟨Δ, hΔ, h⟩ rfl
    have := h 0 le_rfl 0 (Or.inl (by simpa using (dirac_gap 0).2))
    rw [abs_zero] at this; linarith
  · intro hM
    refine ⟨‖M‖, norm_pos_iff.2 hM, fun p _ E h => ?_⟩
    rw [hPlus_eq] at h
    exact h.elim ((dirac_gap M).1 _ _) ((dirac_gap M).1 _ _)

/-- The Dirac kinetic matrix is not positive definite, so it does not contradict `no_gap`; it shows that
the hypothesis `K > 0` cannot be dropped. -/
theorem diracK_not_posDef : ¬ diracK.PosDef := fun h => by
  have := h.diag_pos (i := 1)
  simp [diracK] at this
  exact absurd this (by norm_num [Complex.lt_def])

/-! ### The theory's own block matrix -/

section Theory
variable {ν S : Type*} [Fintype ν] [Fintype S] [DecidableEq ν] [DecidableEq S]

/-- The theory's `p`-independent block `[[V, m'ᴴ], [m', 0]]` (Eq. H6). The vacuum has `V = 0`. -/
noncomputable def theoryA (V : Matrix ν ν ℂ) (m' : Matrix S ν ℂ) : Matrix (ν ⊕ S) (ν ⊕ S) ℂ :=
  fromBlocks V m'ᴴ m' 0

/-- The theory's kinetic block `diag(1, 1 + δ)` (Eq. H6). -/
noncomputable def theoryK (ν S : Type*) [DecidableEq ν] [DecidableEq S] (δ : ℝ) :
    Matrix (ν ⊕ S) (ν ⊕ S) ℂ :=
  fromBlocks 1 0 0 (((1 + δ : ℝ) : ℂ) • 1)

omit [Fintype ν] [Fintype S] [DecidableEq ν] [DecidableEq S] in
lemma theoryA_isHermitian {V : Matrix ν ν ℂ} (hV : V.IsHermitian) (m' : Matrix S ν ℂ) :
    (theoryA V m').IsHermitian :=
  hV.fromBlocks (by simp) isHermitian_zero

omit [Fintype ν] [Fintype S] in
/-- With at least one `S` field, `K > 0` holds exactly when `δ > -1`. -/
lemma theoryK_posDef_iff [Nonempty S] (δ : ℝ) : (theoryK ν S δ).PosDef ↔ -1 < δ := by
  have : theoryK ν S δ = diagonal (Sum.elim (fun _ => 1) fun _ => ((1 + δ : ℝ) : ℂ)) := by
    rw [theoryK, smul_one_eq_diagonal, ← diagonal_one, fromBlocks_diagonal]
  rw [this, posDef_diagonal_iff, Sum.forall]
  simp only [Sum.elim_inl, Sum.elim_inr, zero_lt_one, implies_true, true_and, Complex.zero_lt_real,
    forall_const]
  constructor <;> intro h <;> linarith

omit [Fintype ν] [Fintype S] in
lemma theoryK_posDef {δ : ℝ} (hδ : -1 < δ) : (theoryK ν S δ).PosDef := by
  have : theoryK ν S δ = diagonal (Sum.elim (fun _ => 1) fun _ => ((1 + δ : ℝ) : ℂ)) := by
    rw [theoryK, smul_one_eq_diagonal, ← diagonal_one, fromBlocks_diagonal]
  rw [this, posDef_diagonal_iff, Sum.forall]
  simp only [Sum.elim_inl, Sum.elim_inr, zero_lt_one, implies_true, true_and, Complex.zero_lt_real]
  intro _; linarith

omit [Fintype ν] [Fintype S] in
/-- Eq. (H6): `h_-(p) = [[p + V, m'ᴴ], [m', (1 + δ) p]]`. -/
theorem theory_hMinus_eq (V : Matrix ν ν ℂ) (m' : Matrix S ν ℂ) (δ p : ℝ) :
    hMinus (theoryA V m') (theoryK ν S δ) p =
      fromBlocks ((p : ℂ) • 1 + V) m'ᴴ m' (((1 + δ) * p : ℂ) • 1) := by
  ext (i | i) (j | j) <;> simp [hMinus, theoryA, theoryK, Matrix.one_apply]
  · exact add_comm _ _
  · congr 1; ring

/-- The theory has no gap, for any numbers of `ν` and `S` fields, any `m'`, any Hermitian matter
potential `V` and any `δ > -1`. -/
theorem theory_no_gap [Nonempty (ν ⊕ S)] {V : Matrix ν ν ℂ} (hV : V.IsHermitian)
    (m' : Matrix S ν ℂ) {δ : ℝ} (hδ : -1 < δ) :
    ¬ HasGap (theoryA V m') (theoryK ν S δ) :=
  no_gap (theoryA_isHermitian hV m') (theoryK_posDef hδ)

/-- The case of the paper: three `ν`, three `S`, `δ = 1/100`, no matter, any `m'`. -/
example (m' : Matrix (Fin 3) (Fin 3) ℂ) :
    ¬ HasGap (theoryA 0 m') (theoryK (Fin 3) (Fin 3) (1 / 100)) :=
  theory_no_gap isHermitian_zero m' (by norm_num)

/-- In the theory there are exactly `N_ν + N_S` zeros, counted with degeneracy. -/
theorem theory_count {V : Matrix ν ν ℂ} (hV : V.IsHermitian)
    (m' : Matrix S ν ℂ) {δ : ℝ} (hδ : -1 < δ) :
    ∑ᶠ p ∈ Set.Ioi (0 : ℝ),
        finrank ℂ (LinearMap.ker (hMinus (theoryA V m') (theoryK ν S δ) p).mulVecLin) +
      ∑ᶠ p ∈ Set.Ioi (0 : ℝ),
        finrank ℂ (LinearMap.ker (hPlus (theoryA V m') (theoryK ν S δ) p).mulVecLin) +
      finrank ℂ (LinearMap.ker (theoryA V m').mulVecLin) = Fintype.card ν + Fintype.card S := by
  rw [count_zero_states_total (theoryA_isHermitian hV m') (theoryK_posDef hδ), Fintype.card_sum]

/-- In vacuum, zero-energy states at `p ≠ 0` occur exactly where `(1 + δ) p²` is an eigenvalue of
`m'ᴴ m'`. Negative `p` is helicity `+1/2` at `|p|`, so both helicities cross at the same momenta. -/
theorem theory_fermi_momentum (m' : Matrix S ν ℂ) {δ p : ℝ} (hδ : δ ≠ -1) (hp : p ≠ 0) :
    (∃ v, v ≠ 0 ∧ hMinus (theoryA 0 m') (theoryK ν S δ) p *ᵥ v = 0) ↔
      ∃ x : ν → ℂ, x ≠ 0 ∧ (m'ᴴ * m') *ᵥ x = (((1 + δ) * p ^ 2 : ℝ) : ℂ) • x := by
  have hd : (1 + δ : ℂ) ≠ 0 := by
    exact_mod_cast fun h : (1 + δ : ℝ) = 0 => hδ (by linarith)
  have hpc : (p : ℂ) ≠ 0 := by exact_mod_cast hp
  have hq : ((1 + δ) * p : ℂ) ≠ 0 := mul_ne_zero hd hpc
  rw [theory_hMinus_eq, add_zero]
  constructor
  · rintro ⟨v, hv, h⟩
    obtain ⟨x, y, rfl⟩ : ∃ x y, v = Sum.elim x y := ⟨_, _, (Sum.elim_comp_inl_inr v).symm⟩
    rw [fromBlocks_mulVec, ← Sum.elim_zero_zero, Sum.elim_eq_iff] at h
    simp only [Sum.elim_comp_inl, Sum.elim_comp_inr, smul_mulVec, one_mulVec] at h
    obtain ⟨h1, h2⟩ := h
    have hx : m' *ᵥ x = -(((1 + δ) * p : ℂ) • y) := eq_neg_of_add_eq_zero_left h2
    have hy : m'ᴴ *ᵥ y = -((p : ℂ) • x) := eq_neg_of_add_eq_zero_right h1
    refine ⟨x, ?_, ?_⟩
    · rintro rfl
      rw [mulVec_zero, eq_comm, neg_eq_zero, smul_eq_zero] at hx
      exact hv (by rw [hx.resolve_left hq, Sum.elim_zero_zero])
    · rw [← mulVec_mulVec, hx, mulVec_neg, mulVec_smul, hy, smul_neg, neg_neg, smul_smul]
      congr 1; push_cast; ring
  · rintro ⟨x, hx, h⟩
    refine ⟨Sum.elim x (-(((1 + δ) * p : ℂ)⁻¹ • m' *ᵥ x)), fun h0 => hx ?_, ?_⟩
    · ext i; exact congrFun h0 (Sum.inl i)
    · rw [fromBlocks_mulVec, ← Sum.elim_zero_zero, Sum.elim_eq_iff]
      simp only [Sum.elim_comp_inl, Sum.elim_comp_inr, smul_mulVec, one_mulVec, mulVec_neg,
        mulVec_smul, mulVec_mulVec, h]
      refine ⟨?_, by
        rw [smul_mul, Matrix.one_mul, smul_mulVec, smul_smul, inv_mul_cancel₀ hq, one_smul,
          add_neg_cancel]⟩
      rw [smul_smul, ← sub_eq_add_neg, sub_eq_zero]
      congr 1; push_cast; field_simp

/-- One `ν` and one `S`: a zero-energy state exists exactly at `p_F = |m'| / √(1 + δ)` (table in Section
"Exact one-channel solution"), for both helicities, and only if `δ > -1`. So the condition `δ > -1`
is needed. -/
theorem one_channel_zero_iff {m : ℂ} (hm : m ≠ 0) (δ p : ℝ) :
    IsEnergy (hMinus (theoryA (0 : Matrix (Fin 1) (Fin 1) ℂ) !![m]) (theoryK (Fin 1) (Fin 1) δ) p) 0
      ↔ -1 < δ ∧ |p| = ‖m‖ / √(1 + δ) := by
  have hdet : (hMinus (theoryA (0 : Matrix (Fin 1) (Fin 1) ℂ) !![m])
      (theoryK (Fin 1) (Fin 1) δ) p).det = (((1 + δ) * |p| ^ 2 - ‖m‖ ^ 2 : ℝ) : ℂ) := by
    have hmm := Complex.mul_conj m
    rw [Complex.normSq_eq_norm_sq] at hmm
    rw [theory_hMinus_eq, add_zero, ← det_submatrix_equiv_self finSumFinEquiv.symm,
      det_fin_two, sq_abs]
    have e0 : (finSumFinEquiv (m := 1) (n := 1)).symm 0 = Sum.inl 0 := rfl
    have e1 : (finSumFinEquiv (m := 1) (n := 1)).symm 1 = Sum.inr 0 := rfl
    simp only [submatrix_apply, e0, e1]
    simp at hmm ⊢
    linear_combination -hmm
  have hm' : 0 < ‖m‖ := norm_pos_iff.2 hm
  rw [isEnergy_iff_det, Complex.ofReal_zero, zero_smul, sub_zero, hdet, Complex.ofReal_eq_zero]
  constructor
  · intro h
    have h1 : 0 < 1 + δ := by
      by_contra hc
      nlinarith [mul_nonneg (neg_nonneg.2 (not_lt.1 hc)) (sq_nonneg |p|), pow_pos hm' 2]
    refine ⟨by linarith, ?_⟩
    rw [eq_div_iff (Real.sqrt_pos.2 h1).ne', ← sq_eq_sq₀ (by positivity) hm'.le, mul_pow,
      Real.sq_sqrt h1.le]
    linarith
  · rintro ⟨h1, h2⟩
    have h1' : 0 < 1 + δ := by linarith
    rw [h2, div_pow, Real.sq_sqrt h1'.le]
    field_simp; ring

end Theory

end AetherSeesaw
