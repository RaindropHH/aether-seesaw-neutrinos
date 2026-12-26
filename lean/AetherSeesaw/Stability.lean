import Mathlib

/-!
# Stability of the preferred frame

Formal check of the section "Is the preferred frame stable?" (`sec:tilt`) of the theory paper and
of "The stability bound" (`sec:stab`) of the companion cosmology paper.

Inputs taken from the papers, not derived here:
* the implicit equations for the energy `E` of a relic neutrino when the aether moves with
  four-velocity component `v` relative to the cosmic frame (`TiltEqs`);
* the quadratic Lagrangian of a homogeneous tilt (`tiltLagrangian`): the `c₁₄` term, the neutrino
  energy `-½ W v²`, and the overall sign `-(M²/2) c₂ (∇·u)²` of the `c₂` term;
* the background equation `M² (1 + 3c₂/2) |Ḣ| = (ρ+P)/2` with `Ḣ < 0`.

What is proved:
1. the exact tilted energy for `e(q) = q - m`, the paper's second-order coefficient `E₂` for every
   `C²` dispersion relation, and the angular averages;
2. the lower bound on `c₂`, including the condition `x < 2/3` it needs;
3. the integration by parts of the `c₂` term and the equation of motion;
4. stability and instability with frozen (constant) coefficients.  Those theorems say nothing about
   coefficients that vary over a Hubble time;
5. some statements for time-dependent coefficients, under stated monotonicity or lower-bound
   hypotheses.  A full treatment of an arbitrary time dependence is not given.

Only a homogeneous tilt is treated, at linear order.  Finite wavelengths, the transverse modes of a
general vector, metric back-reaction, and the numerical values in the papers are not covered.
Nothing here says that the theory describes nature.
-/

open Real Set Filter Topology

namespace AetherSeesaw

/-! ## 1. Energy of a relic neutrino in a tilted frame -/

/-- `(E, q)` solves the paper's implicit equations at tilt `v`: with `ω = E √(1+v²) - v p μ`
one has `ω = e(q)` and `q² = ω² - E² + p²`.  Here `e` is the dispersion relation in the aether
frame, `p` the conserved momentum and `μ` the cosine of the angle to the tilt. -/
def TiltEqs (e : ℝ → ℝ) (p μ v E q : ℝ) : Prop :=
  E * √(1 + v ^ 2) - v * p * μ = e q ∧
    q ^ 2 = (E * √(1 + v ^ 2) - v * p * μ) ^ 2 - E ^ 2 + p ^ 2

/-- Exact tilted energy for `e(q) = q - m`. -/
noncomputable def tiltEnergy (m p μ v : ℝ) : ℝ :=
  -m * √(1 + v ^ 2) + √(p ^ 2 + 2 * m * v * p * μ + m ^ 2 * v ^ 2)

/-- The momentum `q` in the aether frame that goes with `tiltEnergy`. -/
noncomputable def tiltMomentum (m p μ v : ℝ) : ℝ :=
  √(p ^ 2 + 2 * m * v * p * μ + m ^ 2 * v ^ 2) * √(1 + v ^ 2) - m * v ^ 2 - v * p * μ

private lemma tilt_radicand_nonneg {μ : ℝ} (hμ : μ ^ 2 ≤ 1) (m p v : ℝ) :
    0 ≤ p ^ 2 + 2 * m * v * p * μ + m ^ 2 * v ^ 2 := by
  nlinarith [sq_nonneg (m * v + p * μ), mul_nonneg (sq_nonneg p) (sub_nonneg.2 hμ)]

/-- **Exact solution** (Sec. "Is the preferred frame stable?", case `δ → 0`). For `e(q) = q - m`
and any real direction cosine, `tiltEnergy` solves the implicit equations at *every* tilt `v`, not
only near `v = 0`, and the momentum it uses satisfies the sign condition `q ≥ 0`. -/
theorem tiltEnergy_solves {μ : ℝ} (hμ : μ ^ 2 ≤ 1) (m p v : ℝ) :
    TiltEqs (fun q => q - m) p μ v (tiltEnergy m p μ v) (tiltMomentum m p μ v) ∧
      0 ≤ tiltMomentum m p μ v := by
  have hR := Real.sq_sqrt (tilt_radicand_nonneg hμ m p v)
  have hs := Real.sq_sqrt (show (0 : ℝ) ≤ 1 + v ^ 2 by positivity)
  unfold TiltEqs tiltEnergy tiltMomentum
  have hR0 := Real.sqrt_nonneg (p ^ 2 + 2 * m * v * p * μ + m ^ 2 * v ^ 2)
  have hs0 := Real.sqrt_nonneg (1 + v ^ 2)
  set R := √(p ^ 2 + 2 * m * v * p * μ + m ^ 2 * v ^ 2)
  set s := √(1 + v ^ 2)
  refine ⟨⟨by linear_combination (-m) * hs, ?_⟩, ?_⟩
  · have h1 : (-m * s + R) * s - v * p * μ = R * s - m * v ^ 2 - v * p * μ - m := by
      linear_combination (-m) * hs
    rw [h1]
    linear_combination hR + m ^ 2 * hs
  · have h2 : (m * v ^ 2 + v * p * μ) ^ 2 ≤ (R * s) ^ 2 := by
      rw [mul_pow, hR, hs]
      nlinarith [sq_nonneg (m * v + p * μ), mul_nonneg (sq_nonneg p) (sub_nonneg.2 hμ),
        mul_nonneg (sq_nonneg v) (mul_nonneg (sq_nonneg p) (sub_nonneg.2 hμ))]
    linarith [(abs_le.1 (abs_le_of_sq_le_sq h2 (mul_nonneg hR0 hs0))).2]

/-- **Uniqueness.** With the sign condition `q ≥ 0`, `tiltEnergy` is the only solution of the
implicit equations. -/
theorem tiltEnergy_unique {μ : ℝ} (hμ : μ ^ 2 ≤ 1) {m p v E q : ℝ}
    (h : TiltEqs (fun q => q - m) p μ v E q) (hq : 0 ≤ q) :
    E = tiltEnergy m p μ v ∧ q = tiltMomentum m p μ v := by
  obtain ⟨h1, h2⟩ := h
  have hR := Real.sq_sqrt (tilt_radicand_nonneg hμ m p v)
  have hs := Real.sq_sqrt (show (0 : ℝ) ≤ 1 + v ^ 2 by positivity)
  obtain ⟨-, hq'⟩ := tiltEnergy_solves hμ m p v
  unfold tiltEnergy tiltMomentum at *
  have hR0 := Real.sqrt_nonneg (p ^ 2 + 2 * m * v * p * μ + m ^ 2 * v ^ 2)
  have hs0 := Real.sqrt_nonneg (1 + v ^ 2)
  have hs1 : 0 < √(1 + v ^ 2) := Real.sqrt_pos.2 (by positivity)
  set R := √(p ^ 2 + 2 * m * v * p * μ + m ^ 2 * v ^ 2)
  set s := √(1 + v ^ 2)
  have h1' : q = E * s - v * p * μ + m := by linarith
  have key : (E + m * s - R) * (E + m * s + R) = 0 := by
    rw [h1'] at h2
    linear_combination h2 - hR + m ^ 2 * hs
  have hE : E = -m * s + R := by
    rcases mul_eq_zero.1 key with h | h
    · linarith
    · -- the other root has `q ≤ 0`; it is allowed only when both roots coincide
      have hE' : E = -m * s - R := by linarith
      have hq2 : q = -(R * s) - m * v ^ 2 - v * p * μ := by
        rw [h1', hE']; linear_combination (-m) * hs
      have h3 : (m * v ^ 2 + v * p * μ) ^ 2 ≥ (R * s) ^ 2 := by
        have : 0 ≤ R * s := mul_nonneg hR0 hs0
        have h4 : R * s ≤ -(m * v ^ 2 + v * p * μ) := by linarith
        nlinarith
      rw [mul_pow, hR, hs] at h3
      have h5 : (m * v + p * μ) ^ 2 + p ^ 2 * (1 - μ ^ 2) ≤ 0 := by
        nlinarith [mul_nonneg (sq_nonneg v) (mul_nonneg (sq_nonneg p) (sub_nonneg.2 hμ))]
      have h6 : R ^ 2 ≤ 0 := by rw [hR]; nlinarith
      have h7 : R = 0 := by nlinarith
      rw [hE', h7]; ring
  exact ⟨hE, by rw [h1', hE]; linear_combination (-m) * hs⟩

/-! ### Second-order expansion for a general dispersion relation -/

/-- First-order coefficient `E₁ = (p - e' E₀) μ`. -/
def tiltE1 (e0 e1 p μ : ℝ) : ℝ := (p - e1 * e0) * μ

/-- `q₂ = [E₀²(1-μ²) + p²μ² - 2pμE₁]/(2p)`. -/
noncomputable def tiltQ2 (e0 e1 p μ : ℝ) : ℝ :=
  (e0 ^ 2 * (1 - μ ^ 2) + p ^ 2 * μ ^ 2 - 2 * p * μ * tiltE1 e0 e1 p μ) / (2 * p)

/-- `E₂ = e' q₂ + ½ e'' E₀² μ² - ½ E₀`, the paper's second-order coefficient.  The arguments
`e0 e1 e2` stand for `e(p), e'(p), e''(p)`. -/
noncomputable def tiltE2 (e0 e1 e2 p μ : ℝ) : ℝ :=
  e1 * tiltQ2 e0 e1 p μ + 1 / 2 * e2 * e0 ^ 2 * μ ^ 2 - 1 / 2 * e0

private lemma hasDerivAt_gamma (v : ℝ) :
    HasDerivAt (fun v : ℝ => √(1 + v ^ 2)) (v / √(1 + v ^ 2)) v := by
  have h : HasDerivAt (fun v : ℝ => 1 + v ^ 2) (2 * v) v := by
    simpa using (hasDerivAt_pow 2 v).const_add 1
  convert h.sqrt (by positivity) using 1
  field_simp

private lemma hasDerivAt_gamma' : HasDerivAt (fun v : ℝ => v / √(1 + v ^ 2)) 1 0 := by
  have := HasDerivAt.fun_div (hasDerivAt_id' (0 : ℝ)) (hasDerivAt_gamma 0) (by simp)
  simpa using this

/-- Core computation behind `tilt_expansion`, with explicit derivatives. -/
private lemma tilt_expansion_aux {e e1 E E1 q q1 : ℝ → ℝ} {e2 E2 q2 p μ : ℝ} (hp : p ≠ 0)
    (he : ∀ᶠ x in 𝓝 p, HasDerivAt e (e1 x) x) (he1 : HasDerivAt e1 e2 p)
    (hE : ∀ᶠ v in 𝓝 0, HasDerivAt E (E1 v) v) (hE1 : HasDerivAt E1 E2 0)
    (hq : ∀ᶠ v in 𝓝 0, HasDerivAt q (q1 v) v) (hq1 : HasDerivAt q1 q2 0)
    (hq0 : q 0 = p) (hsol : ∀ᶠ v in 𝓝 0, TiltEqs e p μ v (E v) (q v)) :
    E 0 = e p ∧ q1 0 = -(e p) * μ ∧ E1 0 = tiltE1 (e p) (e1 p) p μ ∧
      E2 = 2 * tiltE2 (e p) (e1 p) e2 p μ := by
  have hqc : Tendsto q (𝓝 0) (𝓝 p) := by
    simpa [hq0] using hq.self_of_nhds.continuousAt.tendsto
  have he' : ∀ᶠ v in 𝓝 (0 : ℝ), HasDerivAt e (e1 (q v)) (q v) := hqc.eventually he
  have hE0 : E 0 = e p := by simpa [hq0] using hsol.self_of_nhds.1
  -- first derivatives of the two equations, valid near `v = 0`
  have hA : ∀ᶠ v in 𝓝 (0 : ℝ),
      E1 v * √(1 + v ^ 2) + E v * (v / √(1 + v ^ 2)) - p * μ = e1 (q v) * q1 v := by
    filter_upwards [hE, hq, he', hsol.eventually_nhds] with v h1 h2 h3 h4
    have hl : HasDerivAt (fun v => E v * √(1 + v ^ 2) - v * p * μ)
        (E1 v * √(1 + v ^ 2) + E v * (v / √(1 + v ^ 2)) - p * μ) v := by
      refine (h1.mul (hasDerivAt_gamma v)).sub ?_
      simpa [mul_assoc] using (hasDerivAt_id v).mul_const (p * μ)
    exact hl.unique ((h3.comp v h2).congr_of_eventuallyEq (h4.mono fun x hx => hx.1))
  have hB : ∀ᶠ v in 𝓝 (0 : ℝ),
      2 * q v * q1 v = 2 * e (q v) * (e1 (q v) * q1 v) - 2 * E v * E1 v := by
    filter_upwards [hE, hq, he', hsol.eventually_nhds] with v h1 h2 h3 h4
    have hl : HasDerivAt (fun v => q v ^ 2) (2 * q v * q1 v) v := by
      simpa using h2.fun_pow 2
    have hr : HasDerivAt (fun v => e (q v) ^ 2 - E v ^ 2 + p ^ 2)
        (2 * e (q v) * (e1 (q v) * q1 v) - 2 * E v * E1 v) v := by
      have a := HasDerivAt.fun_pow (h3.comp v h2) 2
      have b := h1.fun_pow 2
      simpa using (HasDerivAt.fun_sub a b).add_const (p ^ 2)
    refine hl.unique (hr.congr_of_eventuallyEq (h4.mono fun x hx => ?_))
    have := hx.2
    rw [hx.1] at this
    exact this
  have A0 := hA.self_of_nhds
  have B0 := hB.self_of_nhds
  simp only [hq0, hE0] at A0 B0
  norm_num at A0 B0
  have hq10 : q1 0 = -(e p) * μ := by
    have : p * (q1 0 + e p * μ) = 0 := by linear_combination (1 / 2) * B0 - (e p) * A0
    rcases mul_eq_zero.1 this with h | h
    · exact absurd h hp
    · linarith
  have hE10 : E1 0 = tiltE1 (e p) (e1 p) p μ := by
    unfold tiltE1; rw [hq10] at A0; linear_combination A0
  -- second derivatives at `v = 0`
  have dq := hq.self_of_nhds
  have dE := hE.self_of_nhds
  have de1 : HasDerivAt (fun v => e1 (q v)) (e2 * q1 0) 0 :=
    HasDerivAt.comp (0 : ℝ) (by rw [hq0]; exact he1) dq
  have de : HasDerivAt (fun v => e (q v)) (e1 (q 0) * q1 0) 0 :=
    HasDerivAt.comp (0 : ℝ) he'.self_of_nhds dq
  have A2 := (((hE1.mul (hasDerivAt_gamma 0)).add (dE.mul hasDerivAt_gamma')).sub_const
    (p * μ)).unique ((de1.mul hq1).congr_of_eventuallyEq hA)
  have B2 := ((dq.const_mul 2).mul hq1).unique
    (((((de.const_mul 2).mul (de1.mul hq1))).sub ((dE.const_mul 2).mul hE1)).congr_of_eventuallyEq hB)
  simp only [hq0, hE0] at A2 B2
  norm_num at A2 B2
  refine ⟨hE0, hq10, hE10, ?_⟩
  have hq2 : q2 = 2 * tiltQ2 (e p) (e1 p) p μ := by
    unfold tiltQ2
    field_simp
    rw [hE10, hq10, hq0] at B2
    rw [hq10] at A2
    unfold tiltE1 at *
    linear_combination (1 / 2) * B2 - e p * A2
  unfold tiltE2
  rw [hq10, hq2] at A2
  linear_combination A2

/-- **The paper's formula for `E₂` holds for every `C²` dispersion relation.** If `E(v), q(v)` are
`C²` near `v = 0`, solve the implicit equations there and start at `q(0) = p ≠ 0`, then
`E(0) = e(p)`, `q'(0) = -E₀ μ`, `E'(0) = (p - e'E₀) μ` and `E''(0) = 2 E₂` with the paper's `E₂`. -/
theorem tilt_expansion {e E q : ℝ → ℝ} {p μ : ℝ} (hp : p ≠ 0)
    (he : ContDiffAt ℝ 2 e p) (hE : ContDiffAt ℝ 2 E 0) (hq : ContDiffAt ℝ 2 q 0)
    (hq0 : q 0 = p) (hsol : ∀ᶠ v in 𝓝 0, TiltEqs e p μ v (E v) (q v)) :
    E 0 = e p ∧ deriv q 0 = -(e p) * μ ∧ deriv E 0 = tiltE1 (e p) (deriv e p) p μ ∧
      deriv (deriv E) 0 = 2 * tiltE2 (e p) (deriv e p) (deriv (deriv e) p) p μ := by
  have key : ∀ {f : ℝ → ℝ} {x : ℝ}, ContDiffAt ℝ 2 f x →
      (∀ᶠ y in 𝓝 x, HasDerivAt f (deriv f y) y) ∧ HasDerivAt (deriv f) (deriv (deriv f) x) x := by
    intro f x hf
    constructor
    · filter_upwards [hf.eventually (by simp)] with y hy
      exact (hy.differentiableAt (by norm_num)).hasDerivAt
    · have : ContDiffAt ℝ 1 (deriv f) x := hf.derivWithin (by norm_num)
      exact (this.differentiableAt (by norm_num)).hasDerivAt
  exact tilt_expansion_aux hp (key he).1 (key he).2 (key hE).1 (key hE).2 (key hq).1 (key hq).2
    hq0 hsol

/-- **Such a solution always exists** (implicit function theorem), so `tilt_expansion` is not
vacuous for any `C²` dispersion relation. -/
theorem exists_tilt_solution {e : ℝ → ℝ} {p : ℝ} (μ : ℝ) (hp : p ≠ 0) (he : ContDiffAt ℝ 2 e p) :
    ∃ E q : ℝ → ℝ, ContDiffAt ℝ 2 E 0 ∧ ContDiffAt ℝ 2 q 0 ∧ q 0 = p ∧
      ∀ᶠ v in 𝓝 0, TiltEqs e p μ v (E v) (q v) := by
  let G : ℝ × ℝ → ℝ := fun x =>
    x.2 ^ 2 - e x.2 ^ 2 + ((e x.2 + x.1 * p * μ) / √(1 + x.1 ^ 2)) ^ 2
  have hs : ∀ v : ℝ, √(1 + v ^ 2) ≠ 0 := fun v => (Real.sqrt_pos.2 (by positivity)).ne'
  have hgam : ContDiff ℝ 2 fun v : ℝ => √(1 + v ^ 2) :=
    ContDiff.sqrt (by fun_prop) fun v => by positivity
  have hG : ContDiffAt ℝ 2 G (0, p) := by
    have h1 : ContDiffAt ℝ 2 (fun x : ℝ × ℝ => e x.2) (0, p) :=
      ContDiffAt.comp (0, p) (by exact he) contDiffAt_snd
    have h2 : ContDiffAt ℝ 2 (fun x : ℝ × ℝ => √(1 + x.1 ^ 2)) (0, p) :=
      (hgam.comp contDiff_fst).contDiffAt
    exact ((contDiffAt_snd.pow 2).sub (h1.pow 2)).add
      (((h1.add (by fun_prop)).div h2 (hs _)).pow 2)
  have hG0 : ∀ y, G (0, y) = y ^ 2 := fun y => by simp [G]
  have hder : (fderiv ℝ G (0, p) ∘L .inr ℝ ℝ ℝ) = (2 * p) • ContinuousLinearMap.id ℝ ℝ := by
    have h1 : HasFDerivAt (fun y : ℝ => G (0, y)) (fderiv ℝ G (0, p) ∘L .inr ℝ ℝ ℝ) p :=
      HasFDerivAt.comp p (hG.differentiableAt (by norm_num)).hasFDerivAt
        (hasFDerivAt_prodMk_right (0 : ℝ) p)
    have h2 : HasDerivAt (fun y : ℝ => G (0, y)) (2 * p) p := by
      simp only [hG0]; simpa using hasDerivAt_pow 2 p
    ext
    have := h1.hasDerivAt.unique h2
    simpa using this
  have hinv : (fderiv ℝ G (0, p) ∘L .inr ℝ ℝ ℝ).IsInvertible := by
    rw [hder]
    refine ⟨ContinuousLinearEquiv.smulLeft (Units.mk0 (2 * p) (by simpa using hp)), ?_⟩
    ext; simp
  let q := hG.implicitFunction (by norm_num) hinv
  have hq0 : q 0 = p := hG.implicitFunction_apply_self (by norm_num) hinv
  have hqC : ContDiffAt ℝ 2 q 0 := hG.contDiffAt_implicitFunction (by norm_num) hinv
  have hqe : ∀ᶠ v in 𝓝 (0 : ℝ), G (v, q v) = G (0, p) :=
    hG.eventually_apply_implicitFunction (by norm_num) hinv
  refine ⟨fun v => (e (q v) + v * p * μ) / √(1 + v ^ 2), q, ?_, hqC, hq0, ?_⟩
  · refine ContDiffAt.div (ContDiffAt.add ?_ (by fun_prop)) hgam.contDiffAt (hs _)
    exact ContDiffAt.comp (0 : ℝ) (by rw [hq0]; exact he) hqC
  · filter_upwards [hqe] with v hv
    rw [hG0] at hv
    have h1 : (e (q v) + v * p * μ) / √(1 + v ^ 2) * √(1 + v ^ 2) - v * p * μ = e (q v) := by
      rw [div_mul_cancel₀ _ (hs v)]; ring
    exact ⟨h1, by rw [h1]; simp only [G] at hv; linear_combination hv⟩

/-- **The expansion applies to the theory's own branch** `E₋(q)` at any detuning `δ`, if `m ≠ 0`:
a `C²` tilted energy exists near `v = 0` and its second derivative is `2 E₂`. -/
theorem tilt_expansion_neutrino_branch (δ μ : ℝ) {m p : ℝ} (hm : m ≠ 0) (hp : p ≠ 0) :
    let e : ℝ → ℝ := fun q => (1 + δ / 2) * q - √(δ ^ 2 * q ^ 2 / 4 + m ^ 2)
    ∃ E q : ℝ → ℝ, q 0 = p ∧ (∀ᶠ v in 𝓝 0, TiltEqs e p μ v (E v) (q v)) ∧ E 0 = e p ∧
      deriv E 0 = tiltE1 (e p) (deriv e p) p μ ∧
      deriv (deriv E) 0 = 2 * tiltE2 (e p) (deriv e p) (deriv (deriv e) p) p μ := by
  intro e
  have he : ContDiff ℝ 2 e :=
    ContDiff.sub (by fun_prop) (ContDiff.sqrt (by fun_prop) fun q => by positivity)
  obtain ⟨E, q, hE, hq, hq0, hsol⟩ := exists_tilt_solution μ hp he.contDiffAt
  obtain ⟨h0, -, h1, h2⟩ := tilt_expansion hp he.contDiffAt hE hq hq0 hsol
  exact ⟨E, q, hq0, hsol, h0, h1, h2⟩

/-! ### Reduction to `e(q) = q - m` and the angular average -/

/-- For `e(q) = q - m` the general coefficient is `2 E₂ = -m + m²(1-μ²)/p`. -/
theorem tiltE2_shift {p : ℝ} (hp : p ≠ 0) (m μ : ℝ) :
    2 * tiltE2 (p - m) 1 0 p μ = -m + m ^ 2 * (1 - μ ^ 2) / p := by
  unfold tiltE2 tiltQ2 tiltE1; field_simp; ring

/-- **Derivatives of the exact solution at zero tilt**, obtained from the general expansion:
`E(0) = p - m`, `E'(0) = m μ`, `E''(0) = -m + m²(1-μ²)/p`. -/
theorem tiltEnergy_derivs {p μ : ℝ} (hp : 0 < p) (hμ : μ ^ 2 ≤ 1) (m : ℝ) :
    tiltEnergy m p μ 0 = p - m ∧ deriv (tiltEnergy m p μ) 0 = m * μ ∧
      deriv (deriv (tiltEnergy m p μ)) 0 = -m + m ^ 2 * (1 - μ ^ 2) / p := by
  have hs : ContDiffAt ℝ 2 (fun v : ℝ => √(1 + v ^ 2)) 0 :=
    ContDiffAt.sqrt (by fun_prop) (by norm_num)
  have hR : ContDiffAt ℝ 2
      (fun v : ℝ => √(p ^ 2 + 2 * m * v * p * μ + m ^ 2 * v ^ 2)) 0 :=
    ContDiffAt.sqrt (by fun_prop) (by simpa using hp.ne')
  have hE : ContDiffAt ℝ 2 (tiltEnergy m p μ) 0 := (contDiffAt_const.mul hs).add hR
  have hq : ContDiffAt ℝ 2 (tiltMomentum m p μ) 0 :=
    ((hR.mul hs).sub (by fun_prop)).sub (by fun_prop)
  have h := tilt_expansion (e := fun q => q - m) (μ := μ) hp.ne' (by fun_prop) hE hq
    (by simp [tiltMomentum, Real.sqrt_sq hp.le])
    (Eventually.of_forall fun v => (tiltEnergy_solves hμ m p v).1)
  have d1 : deriv (fun q : ℝ => q - m) = fun _ => 1 := by ext x; simp
  simp only [d1, deriv_const] at h
  refine ⟨h.1, ?_, ?_⟩
  · rw [h.2.2.1]; unfold tiltE1; ring
  · rw [h.2.2.2, tiltE2_shift hp.ne']

/-- Average over directions, `½ ∫₋₁¹ f(μ) dμ`. -/
noncomputable def angAvg (f : ℝ → ℝ) : ℝ := (1 / 2) * ∫ μ in (-1 : ℝ)..1, f μ

private lemma angAvg_quadratic (A B : ℝ) : angAvg (fun μ => A + B * μ ^ 2) = A + B / 3 := by
  unfold angAvg
  rw [intervalIntegral.integral_add (by simp) (by apply Continuous.intervalIntegrable; fun_prop),
    intervalIntegral.integral_const_mul, integral_pow]
  norm_num; ring

/-- The first-order term averages to zero over directions. -/
theorem angAvg_tiltE1 (e0 e1 p : ℝ) : angAvg (tiltE1 e0 e1 p) = 0 := by
  unfold angAvg tiltE1
  rw [intervalIntegral.integral_const_mul, integral_id]; norm_num

/-- **Angular average** (paper Eq. `eq:tilt`):
`⟨d²E/dv²⟩ = -m (1 - 2m/(3p))`, for the exact solution with `e(q) = q - m`. -/
theorem angAvg_tiltEnergy {p : ℝ} (hp : 0 < p) (m : ℝ) :
    angAvg (fun μ => deriv (deriv (tiltEnergy m p μ)) 0) = -m * (1 - 2 * m / (3 * p)) := by
  have h : angAvg (fun μ => deriv (deriv (tiltEnergy m p μ)) 0) =
      angAvg (fun μ => (-m + m ^ 2 / p) + (-(m ^ 2 / p)) * μ ^ 2) := by
    unfold angAvg
    congr 1
    refine intervalIntegral.integral_congr fun μ hμ => ?_
    rw [uIcc_of_le (by norm_num)] at hμ
    have hμ' : μ ^ 2 ≤ 1 := by nlinarith [hμ.1, hμ.2]
    simp only [(tiltEnergy_derivs hp hμ' m).2.2]
    ring
  rw [h, angAvg_quadratic]; field_simp; ring

/-- **Sign of the tilt energy**: for `m, p > 0` the average is negative iff `p > 2m/3`. -/
theorem angAvg_tiltEnergy_neg_iff {m p : ℝ} (hm : 0 < m) (hp : 0 < p) :
    angAvg (fun μ => deriv (deriv (tiltEnergy m p μ)) 0) < 0 ↔ 2 * m / 3 < p := by
  rw [angAvg_tiltEnergy hp, neg_mul, neg_lt_zero, mul_pos_iff_of_pos_left hm, sub_pos,
    div_lt_one (by positivity)]
  constructor <;> intro h <;> linarith

/-- **Angular average for a general dispersion relation**, with `e0, e1, e2 = e(p), e'(p), e''(p)`. -/
theorem angAvg_tiltE2 {p : ℝ} (hp : p ≠ 0) (e0 e1 e2 : ℝ) :
    angAvg (fun μ => 2 * tiltE2 e0 e1 e2 p μ) =
      e1 * (2 * e0 ^ 2 - p ^ 2 + 2 * p * e1 * e0) / (3 * p) + e2 * e0 ^ 2 / 3 - e0 := by
  have h : (fun μ => 2 * tiltE2 e0 e1 e2 p μ) = fun μ =>
      (e1 * e0 ^ 2 / p - e0) +
        (e1 * (-e0 ^ 2 + p ^ 2 - 2 * p * (p - e1 * e0)) / p + e2 * e0 ^ 2) * μ ^ 2 := by
    ext μ; unfold tiltE2 tiltQ2 tiltE1; field_simp; ring
  rw [h, angAvg_quadratic]; field_simp; ring

/-- **The two papers agree on the relic source.** The companion paper writes the source as
`W₀ = -⟨D ε w⟩/3` with `w = 1 - e'e/p` and `D = d ln f/d ln p`.  After integration by parts in `p`
this is the statement that `p² ⟨d²E/dv²⟩ = -(1/3) d/dp [p³ e (1 - e'e/p)]`, proved here for every
twice differentiable `e`. -/
theorem angAvg_tiltE2_eq_deriv {e e1 : ℝ → ℝ} {e2 p : ℝ} (hp : p ≠ 0)
    (he : HasDerivAt e (e1 p) p) (he1 : HasDerivAt e1 e2 p) :
    HasDerivAt (fun x => x ^ 3 * e x * (1 - e1 x * e x / x))
      (-3 * (p ^ 2 * angAvg (fun μ => 2 * tiltE2 (e p) (e1 p) e2 p μ))) p := by
  rw [angAvg_tiltE2 hp]
  have h := HasDerivAt.fun_mul (HasDerivAt.fun_mul (hasDerivAt_pow 3 p) he)
    ((HasDerivAt.fun_div (HasDerivAt.fun_mul he1 he) (hasDerivAt_id' p) hp).const_sub 1)
  refine h.congr_deriv ?_
  field_simp
  push_cast
  ring

/-! ## 2. The bound on `c₂` -/

/-- The bracket on the right of Eq. `eq:tilteom`: `κ = 3 c₂ Ḣ + W/M²`. -/
noncomputable def tiltDrive (c2 Hd W M : ℝ) : ℝ := 3 * c2 * Hd + W / M ^ 2

/-- The dimensionless relic term `x = 2W/(3(ρ+P))`; `S` stands for `ρ + P`. -/
noncomputable def relicRatio (W S : ℝ) : ℝ := 2 * W / (3 * S)

/-- The critical value `x/(1 - 3x/2)` (companion paper, Eq. `eq:crit`). -/
noncomputable def critC2 (x : ℝ) : ℝ := x / (1 - 3 / 2 * x)

private lemma mul_neg_iff_right {a b : ℝ} (ha : 0 < a) : a * b < 0 ↔ b < 0 := by
  rw [← neg_pos, ← mul_neg, mul_pos_iff_of_pos_left ha, neg_pos]

/-- **Sign of the drive** (Eq. `eq:c2` at one redshift): for `Ḣ < 0` and `M > 0`,
`3 c₂ Ḣ + W/M² < 0` iff `c₂ > W/(3 M² |Ḣ|)`. -/
theorem tiltDrive_neg_iff {c2 Hd W M : ℝ} (hM : 0 < M) (hH : Hd < 0) :
    tiltDrive c2 Hd W M < 0 ↔ W / (3 * M ^ 2 * |Hd|) < c2 := by
  have hM2 : 0 < M ^ 2 := by positivity
  rw [abs_of_neg hH, div_lt_iff₀ (by nlinarith [mul_pos hM2 (neg_pos.2 hH)])]
  unfold tiltDrive
  rw [← sub_neg (a := W), ← mul_neg_iff_right hM2]
  have : M ^ 2 * (3 * c2 * Hd + W / M ^ 2) = W - c2 * (3 * M ^ 2 * -Hd) := by
    field_simp; ring
  rw [this]

/-- **The same condition after eliminating `Ḣ`.**  `|Ḣ|` itself depends on `c₂` through the
background equation `M² (1 + 3c₂/2) |Ḣ| = (ρ+P)/2`, so Eq. `eq:c2` is implicit in `c₂`.
Eliminating `Ḣ` gives the linear condition `x < c₂ (1 - 3x/2)`. -/
theorem tiltDrive_neg_iff_ratio {c2 Hd W M S : ℝ} (hM : 0 < M) (hH : Hd < 0) (hS : 0 < S)
    (hbg : M ^ 2 * (1 + 3 / 2 * c2) * |Hd| = S / 2) :
    tiltDrive c2 Hd W M < 0 ↔ relicRatio W S < c2 * (1 - 3 / 2 * relicRatio W S) := by
  have hM2 : 0 < M ^ 2 := by positivity
  have hg : 0 < 1 + 3 / 2 * c2 := by
    by_contra h
    have : M ^ 2 * (1 + 3 / 2 * c2) * |Hd| ≤ 0 :=
      mul_nonpos_of_nonpos_of_nonneg (mul_nonpos_of_nonneg_of_nonpos hM2.le (not_lt.1 h))
        (abs_nonneg _)
    linarith
  rw [abs_of_neg hH] at hbg
  have h1 : relicRatio W S - c2 * (1 - 3 / 2 * relicRatio W S) =
      (2 * M ^ 2 * (1 + 3 / 2 * c2) / (3 * S)) * tiltDrive c2 Hd W M := by
    unfold relicRatio tiltDrive
    field_simp
    linear_combination (6 * c2) * hbg
  rw [← sub_neg (a := relicRatio W S), h1, mul_neg_iff_right (by positivity)]

/-- **The boxed bound, one redshift** (companion paper, Eq. `eq:crit`), for `x < 2/3`. -/
theorem tiltDrive_neg_iff_crit {c2 Hd W M S : ℝ} (hM : 0 < M) (hH : Hd < 0) (hS : 0 < S)
    (hbg : M ^ 2 * (1 + 3 / 2 * c2) * |Hd| = S / 2) (hx : relicRatio W S < 2 / 3) :
    tiltDrive c2 Hd W M < 0 ↔ critC2 (relicRatio W S) < c2 := by
  rw [tiltDrive_neg_iff_ratio hM hH hS hbg, critC2, div_lt_iff₀ (by linarith)]

/-- **No `c₂` works when `x ≥ 2/3`.** The papers' formula needs the extra condition `x < 2/3`. -/
theorem tiltDrive_not_neg {c2 Hd W M S : ℝ} (hM : 0 < M) (hH : Hd < 0) (hS : 0 < S)
    (hbg : M ^ 2 * (1 + 3 / 2 * c2) * |Hd| = S / 2) (hx : 2 / 3 ≤ relicRatio W S) :
    0 ≤ tiltDrive c2 Hd W M := by
  have hg : 0 < 1 + 3 / 2 * c2 := by
    by_contra h
    have : M ^ 2 * (1 + 3 / 2 * c2) * |Hd| ≤ 0 :=
      mul_nonpos_of_nonpos_of_nonneg (mul_nonpos_of_nonneg_of_nonpos (by positivity) (not_lt.1 h))
        (abs_nonneg _)
    linarith
  rw [← not_lt, tiltDrive_neg_iff_ratio hM hH hS hbg]
  nlinarith

/-- For given `ρ + P > 0`, `M > 0` and `c₂ > -2/3` the background equation does have a solution
`Ḣ < 0`, so the hypotheses above can be met. -/
theorem exists_background {c2 M S : ℝ} (hM : 0 < M) (hc : -2 / 3 < c2) (hS : 0 < S) :
    ∃ Hd < 0, M ^ 2 * (1 + 3 / 2 * c2) * |Hd| = S / 2 := by
  have hg : 0 < 1 + 3 / 2 * c2 := by linarith
  refine ⟨-(S / (2 * (M ^ 2 * (1 + 3 / 2 * c2)))), by
    rw [neg_lt_zero]; positivity, ?_⟩
  rw [abs_neg, abs_of_pos (by positivity)]
  have := hg.ne'
  have := hM.ne'
  generalize 1 + 3 / 2 * c2 = g at *
  field_simp

/-- `x ↦ x/(1 - 3x/2)` is strictly increasing for `x < 2/3`. -/
theorem critC2_strictMonoOn : StrictMonoOn critC2 (Iio (2 / 3)) := by
  intro x hx y hy hxy
  simp only [mem_Iio] at hx hy
  unfold critC2
  rw [div_lt_div_iff₀ (by linarith) (by linarith)]
  linarith

/-- **The bound over a range of redshifts.**  Let `x(z)` take its largest value over the set `Z` at
`z₀`, with `x(z₀) < 2/3`.  Then the drive is negative at every `z ∈ Z` iff
`c₂ > x(z₀)/(1 - 3x(z₀)/2)`.  This is the boxed condition of the companion paper. -/
theorem tiltDrive_neg_forall_iff {ι : Type*} {Z : Set ι} {z0 : ι} {c2 M : ℝ} {Hd W S : ι → ℝ}
    (hM : 0 < M) (hz0 : z0 ∈ Z) (hH : ∀ z ∈ Z, Hd z < 0) (hS : ∀ z ∈ Z, 0 < S z)
    (hbg : ∀ z ∈ Z, M ^ 2 * (1 + 3 / 2 * c2) * |Hd z| = S z / 2)
    (hmax : IsMaxOn (fun z => relicRatio (W z) (S z)) Z z0)
    (hx : relicRatio (W z0) (S z0) < 2 / 3) :
    (∀ z ∈ Z, tiltDrive c2 (Hd z) (W z) M < 0) ↔ critC2 (relicRatio (W z0) (S z0)) < c2 := by
  constructor
  · intro h
    exact (tiltDrive_neg_iff_crit hM (hH _ hz0) (hS _ hz0) (hbg _ hz0) hx).1 (h _ hz0)
  · intro h z hz
    have h1 : relicRatio (W z) (S z) ≤ relicRatio (W z0) (S z0) := hmax hz
    exact (tiltDrive_neg_iff_crit hM (hH _ hz) (hS _ hz) (hbg _ hz) (h1.trans_lt hx)).2
      ((critC2_strictMonoOn.monotoneOn (h1.trans_lt hx) hx h1).trans_lt h)

/-- Version of the bound without assuming that the maximum is attained: with the supremum `X < 2/3`
of `x(z)`, `c₂ > X/(1 - 3X/2)` is sufficient and `c₂ ≥ X/(1 - 3X/2)` is necessary. -/
theorem tiltDrive_neg_forall_of_isLUB {ι : Type*} {Z : Set ι} {X c2 M : ℝ} {Hd W S : ι → ℝ}
    (hM : 0 < M) (hc : -2 / 3 < c2) (hH : ∀ z ∈ Z, Hd z < 0) (hS : ∀ z ∈ Z, 0 < S z)
    (hbg : ∀ z ∈ Z, M ^ 2 * (1 + 3 / 2 * c2) * |Hd z| = S z / 2)
    (hX : IsLUB ((fun z => relicRatio (W z) (S z)) '' Z) X) (hx : X < 2 / 3) :
    (critC2 X < c2 → ∀ z ∈ Z, tiltDrive c2 (Hd z) (W z) M < 0) ∧
      ((∀ z ∈ Z, tiltDrive c2 (Hd z) (W z) M < 0) → critC2 X ≤ c2) := by
  constructor
  · intro h z hz
    have h1 : relicRatio (W z) (S z) ≤ X := hX.1 (mem_image_of_mem _ hz)
    exact (tiltDrive_neg_iff_crit hM (hH _ hz) (hS _ hz) (hbg _ hz) (h1.trans_lt hx)).2
      ((critC2_strictMonoOn.monotoneOn (h1.trans_lt hx) hx h1).trans_lt h)
  · intro h
    have hg : 0 < 1 + 3 / 2 * c2 := by linarith
    have h2 : X ≤ c2 / (1 + 3 / 2 * c2) := by
      refine hX.2 ?_
      rintro _ ⟨z, hz, rfl⟩
      have := (tiltDrive_neg_iff_ratio hM (hH _ hz) (hS _ hz) (hbg _ hz)).1 (h z hz)
      simp only
      rw [le_div_iff₀ hg]; linarith
    rw [le_div_iff₀ hg] at h2
    rw [critC2, div_le_iff₀ (by linarith)]; linarith

/-! ## 3. The Lagrangian and the equation of motion -/

/-- `∇·u` for the homogeneous tilt `u⁰ = √(1+v²)`:
`(1/a³) d(a³ √(1+v²))/dt = 3H √(1+v²) + v v̇/√(1+v²)`. -/
noncomputable def divU (H v v1 : ℝ) : ℝ := 3 * H * √(1 + v ^ 2) + v * v1 / √(1 + v ^ 2)

/-- `divU` is indeed `(1/a³) d(a³ u⁰)/dt`. -/
theorem hasDerivAt_vol_mul_gamma {a v v1 : ℝ → ℝ} {H t : ℝ}
    (ha : HasDerivAt a (a t * H) t) (hv : HasDerivAt v (v1 t) t) :
    HasDerivAt (fun t => a t ^ 3 * √(1 + v t ^ 2)) (a t ^ 3 * divU H (v t) (v1 t)) t := by
  have hpos : (0 : ℝ) < 1 + v t ^ 2 := by positivity
  have h := HasDerivAt.fun_mul (ha.fun_pow 3) (((hv.fun_pow 2).const_add 1).sqrt hpos.ne')
  refine h.congr_deriv ?_
  have := (Real.sqrt_pos.2 hpos).ne'
  unfold divU
  field_simp
  push_cast
  ring

/-- The square of the divergence, exactly: `9H²(1+v²) + 6H v v̇` plus an explicit remainder of
fourth order in `(v, v̇)`. -/
theorem divU_sq (H v v1 : ℝ) :
    divU H v v1 ^ 2 = 9 * H ^ 2 * (1 + v ^ 2) + 6 * H * v * v1 + v ^ 2 * v1 ^ 2 / (1 + v ^ 2) := by
  have hpos : (0 : ℝ) < 1 + v ^ 2 := by positivity
  have h1 := (Real.sqrt_pos.2 hpos).ne'
  have h2 := Real.sq_sqrt hpos.le
  unfold divU
  rw [add_sq, div_pow, mul_pow, mul_pow, h2]
  field_simp
  ring

/-- The paper's truncated form `3H(1 + v²/2) + v v̇` has the same square up to fourth order. -/
theorem divU_trunc_sq (H v v1 : ℝ) :
    (3 * H * (1 + v ^ 2 / 2) + v * v1) ^ 2 =
      9 * H ^ 2 * (1 + v ^ 2) + 6 * H * v * v1 + v ^ 2 * (3 / 2 * H * v + v1) ^ 2 := by
  ring

/-- **The `c₂` term** ("squaring and integrating by parts leaves `(M²/2) 3c₂ Ḣ v²`").
With `ȧ = aH`, the derivative of `3 a³ H v²` is exactly
`a³ (∇·u)² - 9 a³H² + 3 a³ Ḣ v²` minus the fourth-order remainder.  So, up to a total derivative,
`a³ (∇·u)² = 9 a³H² - 3 a³ Ḣ v² + O(4)`, and the action term `-(M²/2) c₂ a³ (∇·u)²` contributes
`+(M²/2) 3c₂ Ḣ a³ v²`, as the paper says. -/
theorem c2_term_total_derivative {a H v v1 : ℝ → ℝ} {Hd t : ℝ}
    (ha : HasDerivAt a (a t * H t) t) (hH : HasDerivAt H Hd t) (hv : HasDerivAt v (v1 t) t) :
    HasDerivAt (fun t => 3 * a t ^ 3 * H t * v t ^ 2)
      (a t ^ 3 * divU (H t) (v t) (v1 t) ^ 2 -
        (9 * a t ^ 3 * H t ^ 2 - 3 * a t ^ 3 * Hd * v t ^ 2 +
          a t ^ 3 * (v t ^ 2 * v1 t ^ 2 / (1 + v t ^ 2)))) t := by
  have h := HasDerivAt.fun_mul (HasDerivAt.fun_mul ((ha.fun_pow 3).const_mul 3) hH) (hv.fun_pow 2)
  refine h.congr_deriv ?_
  rw [divU_sq]
  push_cast
  ring

/-- Quadratic Lagrangian of a homogeneous tilt, before integrating by parts.  It is an input taken
from the paper: `+(M²/2) c₁₄ (v̇+Hv)²`, the second-order part of `-(M²/2) c₂ (∇·u)²`, and minus the
neutrino energy `-½ W v²`, all times `a³`. -/
noncomputable def tiltLagrangian (M c14 c2 a H W x y : ℝ) : ℝ :=
  a ^ 3 * (M ^ 2 / 2 * c14 * (y + H * x) ^ 2 -
    M ^ 2 / 2 * c2 * (9 * H ^ 2 * x ^ 2 + 6 * H * x * y) + W * x ^ 2 / 2)

/-- The tilt equation, Eq. `eq:tilteom`, as a relation between `v, v̇, v̈` at one time. -/
def TiltEOM (c14 H Hd κ v v1 v2 : ℝ) : Prop :=
  c14 * (v2 + 3 * H * v1 + (2 * H ^ 2 + Hd) * v) = κ * v

/-- **Equation of motion** (Eq. `eq:tilteom`).  The Euler-Lagrange equation
`d/dt (∂L/∂v̇) = ∂L/∂v` of `tiltLagrangian` is
`c₁₄[v̈ + 3Hv̇ + (2H² + Ḣ)v] = [3c₂Ḣ + W/M²] v`. -/
theorem eulerLagrange_iff_tiltEOM {a H v v1 W : ℝ → ℝ} {M c14 c2 Hd v2 t : ℝ}
    (hM : 0 < M) (hat : 0 < a t)
    (ha : HasDerivAt a (a t * H t) t) (hH : HasDerivAt H Hd t)
    (hv : HasDerivAt v (v1 t) t) (hv1 : HasDerivAt v1 v2 t) :
    deriv (fun s => deriv (fun y => tiltLagrangian M c14 c2 (a s) (H s) (W s) (v s) y) (v1 s)) t =
        deriv (fun x => tiltLagrangian M c14 c2 (a t) (H t) (W t) x (v1 t)) (v t) ↔
      TiltEOM c14 (H t) Hd (tiltDrive c2 Hd (W t) M) (v t) (v1 t) v2 := by
  have hpy : ∀ s, deriv (fun y => tiltLagrangian M c14 c2 (a s) (H s) (W s) (v s) y) (v1 s) =
      a s ^ 3 * (M ^ 2 * c14 * (v1 s + H s * v s) - 3 * M ^ 2 * c2 * (H s * v s)) := by
    intro s
    unfold tiltLagrangian
    have h := ((((((hasDerivAt_id' (v1 s)).add_const (H s * v s)).fun_pow 2).const_mul
      (M ^ 2 / 2 * c14)).fun_sub ((((hasDerivAt_id' (v1 s)).const_mul (6 * H s * v s)).const_add
      (9 * H s ^ 2 * v s ^ 2)).const_mul (M ^ 2 / 2 * c2))).add_const
      (W s * v s ^ 2 / 2)).const_mul (a s ^ 3)
    rw [h.deriv]; push_cast; ring
  have hpx : deriv (fun x => tiltLagrangian M c14 c2 (a t) (H t) (W t) x (v1 t)) (v t) =
      a t ^ 3 * (M ^ 2 * c14 * H t * (v1 t + H t * v t) -
        M ^ 2 * c2 * (9 * H t ^ 2 * v t + 3 * H t * v1 t) + W t * v t) := by
    unfold tiltLagrangian
    have hx := hasDerivAt_id' (v t)
    have h := (((((((hx.const_mul (H t)).const_add (v1 t)).fun_pow 2).const_mul
      (M ^ 2 / 2 * c14)).fun_sub ((((hx.fun_pow 2).const_mul (9 * H t ^ 2)).fun_add
      ((hx.const_mul (6 * H t)).mul_const (v1 t))).const_mul (M ^ 2 / 2 * c2))).fun_add
      (((hx.fun_pow 2).const_mul (W t)).div_const 2))).const_mul (a t ^ 3)
    rw [h.deriv]; push_cast; ring
  have hHv := hH.fun_mul hv
  have hp : deriv (fun s => a s ^ 3 *
      (M ^ 2 * c14 * (v1 s + H s * v s) - 3 * M ^ 2 * c2 * (H s * v s))) t = _ :=
    ((ha.fun_pow 3).fun_mul (((hv1.fun_add hHv).const_mul (M ^ 2 * c14)).fun_sub
      (hHv.const_mul (3 * M ^ 2 * c2)))).deriv
  simp only [hpy]
  rw [hp, hpx, ← sub_eq_zero]
  unfold TiltEOM tiltDrive
  rw [← sub_eq_zero (b := (3 * c2 * Hd + W t / M ^ 2) * v t)]
  have hne : a t ^ 3 * M ^ 2 ≠ 0 := by positivity
  rw [← mul_right_inj' hne (b := c14 * _ - _), mul_zero]
  have hM' := hM.ne'
  constructor <;> intro h <;> rw [← h] <;> push_cast <;> field_simp <;> ring

/-! ## 4. Dynamics with frozen (constant) coefficients -/

/-- `v` (with velocity `v1`) solves `v̈ + b v̇ + K v = 0` for all times. -/
def IsDampedSol (b K : ℝ) (v v1 : ℝ → ℝ) : Prop :=
  ∀ t, HasDerivAt v (v1 t) t ∧ HasDerivAt v1 (-b * v1 t - K * v t) t

/-- `v` stays bounded for `t ≥ 0`. -/
def BoundedForward (v : ℝ → ℝ) : Prop := ∃ C, ∀ t, 0 ≤ t → |v t| ≤ C

/-- The growing exponent `λ = -b/2 + √(b²/4 - K)`. -/
noncomputable def growthRate (b K : ℝ) : ℝ := -b / 2 + √(b ^ 2 / 4 - K)

/-- If `f' ≤ 0` for `t ≥ t₀` then `f t ≤ f t₀`. -/
private lemma le_initial_of_deriv_nonpos {f f' : ℝ → ℝ} {t0 T : ℝ} (hT : t0 ≤ T)
    (hf : ∀ t ∈ Icc t0 T, HasDerivAt f (f' t) t) (h : ∀ t ∈ Icc t0 T, f' t ≤ 0) : f T ≤ f t0 := by
  refine antitoneOn_of_deriv_nonpos (convex_Icc t0 T)
    (fun t ht => (hf t ht).continuousAt.continuousWithinAt)
    (fun t ht => (hf t (interior_subset ht)).differentiableAt.differentiableWithinAt)
    (fun t ht => ?_) (left_mem_Icc.2 hT) (right_mem_Icc.2 hT) hT
  rw [(hf t (interior_subset ht)).deriv]; exact h t (interior_subset ht)

/-- If `f' ≥ 0` on `[t₀, T]` then `f t₀ ≤ f T`. -/
private lemma initial_le_of_deriv_nonneg {f f' : ℝ → ℝ} {t0 T : ℝ} (hT : t0 ≤ T)
    (hf : ∀ t ∈ Icc t0 T, HasDerivAt f (f' t) t) (h : ∀ t ∈ Icc t0 T, 0 ≤ f' t) : f t0 ≤ f T := by
  have := le_initial_of_deriv_nonpos hT (fun t ht => (hf t ht).fun_neg)
    (fun t ht => neg_nonpos.2 (h t ht))
  linarith

/-- For `K < 0` the exponent is positive, whatever the friction `b`. -/
theorem growthRate_pos {b K : ℝ} (hK : K < 0) : 0 < growthRate b K := by
  have : |b / 2| < √(b ^ 2 / 4 - K) := by
    rw [← Real.sqrt_sq_eq_abs]; exact Real.sqrt_lt_sqrt (sq_nonneg _) (by linarith)
  unfold growthRate; linarith [le_abs_self (b / 2)]

/-- **Growth.** For `K < 0`, `v = exp(λt)` with `λ > 0` solves the equation. -/
theorem exp_growthRate_isDampedSol {b K : ℝ} (hK : K < 0) :
    IsDampedSol b K (fun t => exp (growthRate b K * t))
      (fun t => growthRate b K * exp (growthRate b K * t)) := by
  have hq : growthRate b K ^ 2 = -b * growthRate b K - K := by
    have := Real.sq_sqrt (show 0 ≤ b ^ 2 / 4 - K by nlinarith [sq_nonneg b])
    unfold growthRate; linear_combination this
  intro t
  have h : HasDerivAt (fun t => exp (growthRate b K * t))
      (growthRate b K * exp (growthRate b K * t)) t := by
    simpa [mul_comm] using ((hasDerivAt_id' t).const_mul (growthRate b K)).exp
  refine ⟨h, (h.const_mul (growthRate b K)).congr_deriv ?_⟩
  linear_combination exp (growthRate b K * t) * hq

private lemma not_boundedForward_exp {l : ℝ} (hl : 0 < l) : ¬ BoundedForward fun t => exp (l * t) := by
  rintro ⟨C, hC⟩
  have hC0 : 1 ≤ C := by simpa using hC 0 le_rfl
  have h := hC (C / l) (by positivity)
  simp only [mul_div_cancel₀ _ hl.ne', abs_of_pos (exp_pos _)] at h
  linarith [add_one_le_exp C]

/-- **Energy argument.** For friction `b ≥ 0` the energy `v̇² + K v²` never increases. -/
theorem dampedEnergy_le {b K : ℝ} (hb : 0 ≤ b) {v v1 : ℝ → ℝ} (h : IsDampedSol b K v v1)
    {t : ℝ} (ht : 0 ≤ t) : v1 t ^ 2 + K * v t ^ 2 ≤ v1 0 ^ 2 + K * v 0 ^ 2 := by
  refine le_initial_of_deriv_nonpos (f := fun t => v1 t ^ 2 + K * v t ^ 2)
    (f' := fun t => -2 * b * v1 t ^ 2) ht (fun s _ => ?_) (fun s _ => ?_)
  · refine (((h s).2.fun_pow 2).fun_add (((h s).1.fun_pow 2).const_mul K)).congr_deriv ?_
    push_cast; ring
  · nlinarith [mul_nonneg hb (sq_nonneg (v1 s))]

/-- **Stability.** For `K > 0` and `b ≥ 0` every solution stays bounded. -/
theorem boundedForward_of_pos {b K : ℝ} (hb : 0 ≤ b) (hK : 0 < K) {v v1 : ℝ → ℝ}
    (h : IsDampedSol b K v v1) : BoundedForward v := by
  refine ⟨√((v1 0 ^ 2 + K * v 0 ^ 2) / K), fun t ht => Real.abs_le_sqrt ?_⟩
  rw [le_div_iff₀ hK]
  nlinarith [dampedEnergy_le hb h ht, sq_nonneg (v1 t)]

/-- Marginal case: for `K = 0` and `b > 0` every solution stays bounded. -/
theorem boundedForward_of_zero {b : ℝ} (hb : 0 < b) {v v1 : ℝ → ℝ}
    (h : IsDampedSol b 0 v v1) : BoundedForward v := by
  have h1 : ∀ t, 0 ≤ t → |v1 t| ≤ |v1 0| := fun t ht => by
    have := dampedEnergy_le hb.le h ht
    exact sq_le_sq.1 (by linarith)
  have hcons : ∀ t, v t + v1 t / b = v 0 + v1 0 / b := fun t =>
    is_const_of_deriv_eq_zero (f := fun t => v t + v1 t / b)
      (fun s => ((h s).1.fun_add ((h s).2.div_const b)).differentiableAt)
      (fun s => by
        rw [((h s).1.fun_add ((h s).2.div_const b)).deriv]; field_simp; ring) t 0
  refine ⟨|v 0 + v1 0 / b| + |v1 0| / b, fun t ht => ?_⟩
  have e : v t = (v 0 + v1 0 / b) - v1 t / b := by rw [← hcons t]; ring
  rw [e]
  refine (abs_sub _ _).trans ?_
  rw [abs_div (v1 t), abs_of_pos hb]
  exact add_le_add le_rfl (div_le_div_of_nonneg_right (h1 t ht) hb.le)

/-- **Exact criterion with constant friction `b ≥ 0`**: some solution is unbounded iff the constant
term `K` is negative, or `K = b = 0` (then `v = t` is a solution). -/
theorem exists_unbounded_iff {b K : ℝ} (hb : 0 ≤ b) :
    (∃ v v1, IsDampedSol b K v v1 ∧ ¬ BoundedForward v) ↔ K < 0 ∨ (K = 0 ∧ b = 0) := by
  constructor
  · rintro ⟨v, v1, h, hv⟩
    rcases lt_trichotomy K 0 with hK | hK | hK
    · exact Or.inl hK
    · subst hK
      rcases hb.eq_or_lt with h0 | h0
      · exact Or.inr ⟨rfl, h0.symm⟩
      · exact absurd (boundedForward_of_zero h0 h) hv
    · exact absurd (boundedForward_of_pos hb hK h) hv
  · rintro (hK | ⟨rfl, rfl⟩)
    · exact ⟨_, _, exp_growthRate_isDampedSol hK, not_boundedForward_exp (growthRate_pos hK)⟩
    · refine ⟨fun t => t, fun _ => 1, fun t => ⟨hasDerivAt_id' t, ?_⟩, ?_⟩
      · simpa using hasDerivAt_const t (1 : ℝ)
      · rintro ⟨C, hC⟩
        have h0 : 0 ≤ C := by simpa using hC 0 le_rfl
        have := hC (C + 1) (by linarith)
        rw [abs_of_pos (by linarith)] at this; linarith

/-- `v` solves the tilt equation `eq:tilteom` with `H, Ḣ, κ` *frozen* at constant values. -/
def IsFrozenTiltSol (c14 H Hd κ : ℝ) (v v1 : ℝ → ℝ) : Prop :=
  ∀ t, HasDerivAt v (v1 t) t ∧ ∃ v2, HasDerivAt v1 v2 t ∧ TiltEOM c14 H Hd κ (v t) (v1 t) v2

theorem isFrozenTiltSol_iff {c14 H Hd κ : ℝ} (hc : 0 < c14) {v v1 : ℝ → ℝ} :
    IsFrozenTiltSol c14 H Hd κ v v1 ↔
      IsDampedSol (3 * H) (2 * H ^ 2 + Hd - κ / c14) v v1 := by
  have hc' := hc.ne'
  refine forall_congr' fun t => and_congr_right fun _ => ?_
  have key : ∀ x, TiltEOM c14 H Hd κ (v t) (v1 t) x ↔
      x = -(3 * H) * v1 t - (2 * H ^ 2 + Hd - κ / c14) * v t := by
    intro x
    unfold TiltEOM
    constructor <;> intro h
    · field_simp; linear_combination h
    · rw [h]; field_simp; ring
  constructor
  · rintro ⟨x, hx, h⟩; rwa [(key x).1 h] at hx
  · exact fun h => ⟨_, h, (key _).2 rfl⟩

/-- **No expansion** (`H = Ḣ = 0`): there is an exponentially growing solution if `κ > 0`, and all
solutions stay bounded if `κ < 0`.  Here `c₁₄ > 0`. -/
theorem static_tilt {c14 κ : ℝ} (hc : 0 < c14) :
    (0 < κ → ∃ l > 0, IsFrozenTiltSol c14 0 0 κ (fun t => exp (l * t))
      (fun t => l * exp (l * t))) ∧
    (κ < 0 → ∀ v v1, IsFrozenTiltSol c14 0 0 κ v v1 → BoundedForward v) := by
  constructor
  · intro hκ
    have hK : 2 * (0 : ℝ) ^ 2 + 0 - κ / c14 < 0 := by have := div_pos hκ hc; linarith
    exact ⟨_, growthRate_pos hK, (isFrozenTiltSol_iff hc).2 (exp_growthRate_isDampedSol hK)⟩
  · intro hκ v v1 h
    refine boundedForward_of_pos (by norm_num) ?_ ((isFrozenTiltSol_iff hc).1 h)
    have := div_neg_of_neg_of_pos hκ hc; linarith

/-- **Frozen coefficients with expansion** (`H > 0`): an unbounded solution exists iff
`c₁₄ (2H² + Ḣ) < κ`.  This, and not `0 < κ`, is the exact frozen-coefficient condition. -/
theorem frozen_tilt_unstable_iff {c14 H Hd κ : ℝ} (hc : 0 < c14) (hH : 0 < H) :
    (∃ v v1, IsFrozenTiltSol c14 H Hd κ v v1 ∧ ¬ BoundedForward v) ↔
      c14 * (2 * H ^ 2 + Hd) < κ := by
  simp only [isFrozenTiltSol_iff hc]
  rw [exists_unbounded_iff (by positivity)]
  have : 2 * H ^ 2 + Hd - κ / c14 < 0 ↔ c14 * (2 * H ^ 2 + Hd) < κ := by
    rw [sub_neg, lt_div_iff₀ hc, mul_comm]
  rw [this]
  constructor
  · rintro (h | ⟨-, h⟩)
    · exact h
    · linarith
  · exact Or.inl

/-- **The sign of `κ` alone is not the frozen-coefficient criterion**: with `H = 1, Ḣ = -1,
c₁₄ = 1, κ = 1/2` the drive is positive and yet every frozen solution is bounded. -/
theorem positive_drive_can_be_bounded :
    ∀ v v1, IsFrozenTiltSol 1 1 (-1) (1 / 2) v v1 → BoundedForward v := by
  intro v v1 h
  by_contra hv
  have := (frozen_tilt_unstable_iff one_pos one_pos).1 ⟨v, v1, h, hv⟩
  norm_num at this

/-- **Why small `c₁₄` makes the sign of `κ` decisive.** If `c₁₄ |2H² + Ḣ| < |κ|` and `H > 0`, then
an unbounded frozen solution exists iff `κ > 0`. -/
theorem frozen_tilt_unstable_iff_of_small {c14 H Hd κ : ℝ} (hc : 0 < c14) (hH : 0 < H)
    (hsmall : c14 * |2 * H ^ 2 + Hd| < |κ|) :
    (∃ v v1, IsFrozenTiltSol c14 H Hd κ v v1 ∧ ¬ BoundedForward v) ↔ 0 < κ := by
  rw [frozen_tilt_unstable_iff hc hH]
  have h1 : |c14 * (2 * H ^ 2 + Hd)| < |κ| := by rwa [abs_mul, abs_of_pos hc]
  have h2 := abs_lt.1 h1
  constructor
  · intro h
    by_contra hκ
    rw [abs_of_nonpos (not_lt.1 hκ)] at h2; linarith [h2.1]
  · intro h; rw [abs_of_pos h] at h2; exact h2.2

/-- **Growth rate**: at least `√(κ/c₁₄ - (2H²+Ḣ)) - 3H/2`, hence of order `√(κ/c₁₄)` for small
`c₁₄`. -/
theorem frozen_growthRate_ge {c14 H Hd κ : ℝ} (h : c14 * (2 * H ^ 2 + Hd) ≤ κ) (hc : 0 < c14) :
    √(κ / c14 - (2 * H ^ 2 + Hd)) - 3 * H / 2 ≤
      growthRate (3 * H) (2 * H ^ 2 + Hd - κ / c14) := by
  have _ := div_le_div_of_nonneg_right h hc.le
  have : √(κ / c14 - (2 * H ^ 2 + Hd)) ≤ √((3 * H) ^ 2 / 4 - (2 * H ^ 2 + Hd - κ / c14)) :=
    Real.sqrt_le_sqrt (by nlinarith [sq_nonneg H])
  unfold growthRate; linarith

/-! ## 5. Dynamics with time-dependent coefficients

The term `2H² + Ḣ` is not an extra stiffness: with `ȧ = aH` the tilt equation is exactly
`c₁₄ d/dt[a² (v̇ + Hv)] = a² κ v`, that is `c₁₄ d²(av)/dη² = a² κ (av)` in conformal time `η`.
This allows statements without freezing the coefficients. -/

/-- A solution of the tilt equation `eq:tilteom` on `[t₀, T]` in an expanding background with
`ȧ = aH`; all of `a, H, Ḣ, κ` may depend on time. -/
structure IsTiltSol (c14 t0 T : ℝ) (a H Hd κ v v1 v2 : ℝ → ℝ) : Prop where
  a_pos : ∀ t ∈ Icc t0 T, 0 < a t
  a_deriv : ∀ t ∈ Icc t0 T, HasDerivAt a (a t * H t) t
  H_deriv : ∀ t ∈ Icc t0 T, HasDerivAt H (Hd t) t
  v_deriv : ∀ t ∈ Icc t0 T, HasDerivAt v (v1 t) t
  v1_deriv : ∀ t ∈ Icc t0 T, HasDerivAt v1 (v2 t) t
  eom : ∀ t ∈ Icc t0 T, TiltEOM c14 (H t) (Hd t) (κ t) (v t) (v1 t) (v2 t)

section
variable {c14 t0 T : ℝ} {a H Hd κ v v1 v2 : ℝ → ℝ}

lemma IsTiltSol.deriv_u (h : IsTiltSol c14 t0 T a H Hd κ v v1 v2) {t : ℝ} (ht : t ∈ Icc t0 T) :
    HasDerivAt (fun t => a t * v t) (a t ^ 2 * (v1 t + H t * v t) / a t) t := by
  refine ((h.a_deriv t ht).fun_mul (h.v_deriv t ht)).congr_deriv ?_
  have := (h.a_pos t ht).ne'
  field_simp; ring

/-- **Exact first-order form of the tilt equation**: `d/dt[a²(v̇ + Hv)] = a² κ v / c₁₄`. -/
theorem IsTiltSol.deriv_w (h : IsTiltSol c14 t0 T a H Hd κ v v1 v2) (hc : 0 < c14) {t : ℝ}
    (ht : t ∈ Icc t0 T) :
    HasDerivAt (fun t => a t ^ 2 * (v1 t + H t * v t)) (a t ^ 2 * κ t * v t / c14) t := by
  refine (((h.a_deriv t ht).fun_pow 2).fun_mul ((h.v1_deriv t ht).fun_add
    ((h.H_deriv t ht).fun_mul (h.v_deriv t ht)))).congr_deriv ?_
  have e := h.eom t ht
  unfold TiltEOM at e
  rw [eq_div_iff hc.ne']
  push_cast
  linear_combination a t ^ 2 * e

/-- **Envelope with time-dependent coefficients.** Suppose the drive `κ` is negative on `[t₀, T]`,
and let `r` be a positive non-decreasing function such that `a² |κ| / r` does not increase
(`ṙ κ ≤ r (κ̇ + 2Hκ)`); so `r` accounts for any rise of `a² |κ|`. Then
`a(T)⁴ |κ(T)| v(T)² ≤ (r(T)/r(t₀)) a(t₀)⁴ [ |κ(t₀)| v(t₀)² + c₁₄ (v̇(t₀) + H v(t₀))² ]`.
When `a⁴ |κ|` grows more than `r`, this forces the tilt to decay. No coefficient is frozen. -/
theorem IsTiltSol.envelope (h : IsTiltSol c14 t0 T a H Hd κ v v1 v2) (hc : 0 < c14) (hT : t0 ≤ T)
    {κ1 r r1 : ℝ → ℝ} (hκ : ∀ t ∈ Icc t0 T, κ t < 0)
    (hκ1 : ∀ t ∈ Icc t0 T, HasDerivAt κ (κ1 t) t)
    (hr : ∀ t ∈ Icc t0 T, 0 < r t) (hr1 : ∀ t ∈ Icc t0 T, HasDerivAt r (r1 t) t)
    (hr0 : ∀ t ∈ Icc t0 T, 0 ≤ r1 t)
    (hrise : ∀ t ∈ Icc t0 T, r1 t * κ t ≤ r t * (κ1 t + 2 * H t * κ t)) :
    a T ^ 4 * |κ T| * v T ^ 2 ≤
      r T / r t0 * (a t0 ^ 4 * (|κ t0| * v t0 ^ 2 + c14 * (v1 t0 + H t0 * v t0) ^ 2)) := by
  have h0 : t0 ∈ Icc t0 T := left_mem_Icc.2 hT
  have h1 : T ∈ Icc t0 T := right_mem_Icc.2 hT
  have hG := le_initial_of_deriv_nonpos
    (f := fun t => (c14 * (a t ^ 2 * (v1 t + H t * v t)) ^ 2 -
      a t ^ 2 * κ t * (a t * v t) ^ 2) / r t)
    (f' := fun t => -(a t ^ 2 * (a t * v t) ^ 2 * (r t * (κ1 t + 2 * H t * κ t) - r1 t * κ t) +
      r1 t * (c14 * (a t ^ 2 * (v1 t + H t * v t)) ^ 2)) / r t ^ 2) hT
    (fun t ht => by
      refine (((((h.deriv_w hc ht).fun_pow 2).const_mul c14).fun_sub
        ((((h.a_deriv t ht).fun_pow 2).fun_mul (hκ1 t ht)).fun_mul
          ((h.deriv_u ht).fun_pow 2))).fun_div (hr1 t ht) (hr t ht).ne').congr_deriv ?_
      have := (h.a_pos t ht).ne'
      have := hc.ne'
      push_cast
      field_simp
      ring)
    (fun t ht => by
      have e1 := sub_nonneg.2 (hrise t ht)
      have e2 := hr0 t ht
      exact div_nonpos_of_nonpos_of_nonneg (neg_nonpos.2 (by positivity)) (sq_nonneg _))
  have hrT := hr T h1
  rw [abs_of_neg (hκ _ h0), abs_of_neg (hκ _ h1)]
  rw [div_le_iff₀ hrT] at hG
  have h5 : 0 ≤ c14 * (a T ^ 2 * (v1 T + H T * v T)) ^ 2 := by positivity
  calc a T ^ 4 * -κ T * v T ^ 2
      ≤ c14 * (a T ^ 2 * (v1 T + H T * v T)) ^ 2 - a T ^ 2 * κ T * (a T * v T) ^ 2 := by linarith
    _ ≤ _ := hG
    _ = _ := by ring

/-- **Stability with time-dependent coefficients**, the case `r = 1` of `IsTiltSol.envelope`.
Suppose that on `[t₀, T]` the drive is negative, `a² |κ|` does not increase (`κ̇ + 2Hκ ≥ 0`), and
`a⁴ |κ|` does not end below its initial value.
Then `v(T)² ≤ v(t₀)² + c₁₄ (v̇(t₀) + H v(t₀))² / |κ(t₀)|`: a tilt can never grow beyond its initial
size, up to a correction proportional to `c₁₄`.  The monotonicity hypotheses are extra assumptions,
not in the paper.  `matter_radiation_drive` shows they hold for a matter-plus-radiation background
without the relic term `W`.  With `W` they can fail: a numerical check outside Lean finds that they
hold for the paper's benchmark A at `c₂ = 3e-3`, but that `a² |κ|` rises for benchmark B at the same
`c₂` (by a factor of about 1.3) and for both benchmarks close to the bound on `c₂`.  Those cases
need `IsTiltSol.envelope`; its hypotheses for the benchmarks are not verified in Lean either. -/
theorem IsTiltSol.bounded (h : IsTiltSol c14 t0 T a H Hd κ v v1 v2) (hc : 0 < c14) (hT : t0 ≤ T)
    {κ1 : ℝ → ℝ} (hκ : ∀ t ∈ Icc t0 T, κ t < 0) (hκ1 : ∀ t ∈ Icc t0 T, HasDerivAt κ (κ1 t) t)
    (hmono : ∀ t ∈ Icc t0 T, 0 ≤ κ1 t + 2 * H t * κ t)
    (hfour : a T ^ 4 * κ T ≤ a t0 ^ 4 * κ t0) :
    v T ^ 2 ≤ v t0 ^ 2 + c14 * (v1 t0 + H t0 * v t0) ^ 2 / |κ t0| := by
  have h0 : t0 ∈ Icc t0 T := left_mem_Icc.2 hT
  have hk0 := hκ t0 h0
  have ha0 := h.a_pos t0 h0
  have hE := h.envelope hc hT (r := fun _ => 1) (r1 := fun _ => 0) hκ hκ1 (fun _ _ => one_pos)
    (fun t _ => hasDerivAt_const t (1 : ℝ)) (fun _ _ => le_rfl)
    (fun t ht => by simpa using hmono t ht)
  rw [abs_of_neg hk0, abs_of_neg (hκ T (right_mem_Icc.2 hT))] at hE
  rw [abs_of_neg hk0, ← sub_le_iff_le_add', le_div_iff₀ (neg_pos.2 hk0)]
  have h4 : 0 < a t0 ^ 4 := by positivity
  refine le_of_mul_le_mul_left ?_ h4
  have h6 := mul_le_mul_of_nonneg_right hfour (sq_nonneg (v T))
  norm_num at hE
  nlinarith [hE, h6]

/-- **Instability with time-dependent coefficients.** Let `η` be conformal time (`η̇ = 1/a`,
`η(t₀) = 0`), and let `a² κ ≥ c₁₄ Ω²` on `[t₀, T]`.  A solution that starts with `v > 0` and
`v̇ + Hv ≥ 0` satisfies `a v ≥ a(t₀) v(t₀) cosh(Ω η)`.  No coefficient is frozen. -/
theorem IsTiltSol.growth (h : IsTiltSol c14 t0 T a H Hd κ v v1 v2) (hc : 0 < c14) (hT : t0 ≤ T)
    {η : ℝ → ℝ} {Ω : ℝ} (hη : ∀ t ∈ Icc t0 T, HasDerivAt η (1 / a t) t) (hη0 : η t0 = 0)
    (hΩ : ∀ t ∈ Icc t0 T, c14 * Ω ^ 2 ≤ a t ^ 2 * κ t)
    (hv0 : 0 < v t0) (hw0 : 0 ≤ v1 t0 + H t0 * v t0) :
    a t0 * v t0 * cosh (Ω * η T) ≤ a T * v T := by
  have h0 : t0 ∈ Icc t0 T := left_mem_Icc.2 hT
  have ha0 := h.a_pos t0 h0
  have hQ : ∀ t ∈ Icc t0 T, 0 ≤ a t ^ 2 * κ t := fun t ht =>
    (mul_nonneg hc.le (sq_nonneg Ω)).trans (hΩ t ht)
  have sub : ∀ {t}, t ∈ Icc t0 T → ∀ s ∈ Icc t0 t, s ∈ Icc t0 T := fun ht s hs =>
    ⟨hs.1, hs.2.trans ht.2⟩
  -- `u w ≥ 0`, hence `u² ≥ u₀²`, hence `u > 0`, where `u = a v`, `w = a²(v̇ + Hv)`
  have huw : ∀ t ∈ Icc t0 T, 0 ≤ (a t * v t) * (a t ^ 2 * (v1 t + H t * v t)) := by
    intro t ht
    refine le_trans (by positivity) (initial_le_of_deriv_nonneg
      (f := fun t => (a t * v t) * (a t ^ 2 * (v1 t + H t * v t))) ht.1
      (fun s hs => (h.deriv_u (sub ht s hs)).fun_mul (h.deriv_w hc (sub ht s hs)))
      (fun s hs => ?_))
    have ha := h.a_pos s (sub ht s hs)
    have e : a s ^ 2 * (v1 s + H s * v s) / a s * (a s ^ 2 * (v1 s + H s * v s)) +
        a s * v s * (a s ^ 2 * κ s * v s / c14) =
        (a s ^ 2 * (v1 s + H s * v s)) ^ 2 / a s + a s * v s ^ 2 / c14 * (a s ^ 2 * κ s) := by
      ring
    rw [e]
    have := hQ s (sub ht s hs)
    positivity
  have husq : ∀ t ∈ Icc t0 T, (a t0 * v t0) ^ 2 ≤ (a t * v t) ^ 2 := by
    intro t ht
    refine initial_le_of_deriv_nonneg (f := fun t => (a t * v t) ^ 2) ht.1
      (fun s hs => (h.deriv_u (sub ht s hs)).fun_pow 2) (fun s hs => ?_)
    have ha := h.a_pos s (sub ht s hs)
    have := huw s (sub ht s hs)
    have e : ((2 : ℕ) : ℝ) * (a s * v s) ^ (2 - 1) * (a s ^ 2 * (v1 s + H s * v s) / a s) =
        2 * ((a s * v s) * (a s ^ 2 * (v1 s + H s * v s))) / a s := by push_cast; ring
    rw [e]; positivity
  have hu0 : 0 < a t0 * v t0 := by positivity
  have hupos : ∀ t ∈ Icc t0 T, 0 < a t * v t := by
    intro t ht
    by_contra hneg
    have hcont : ContinuousOn (fun t => a t * v t) (Icc t0 t) := fun s hs =>
      (h.deriv_u (sub ht s hs)).continuousAt.continuousWithinAt
    obtain ⟨s, hs, hs0⟩ := intermediate_value_Icc' ht.1 hcont ⟨not_lt.1 hneg, hu0.le⟩
    have := husq s (sub ht s hs)
    simp only at hs0
    rw [hs0] at this
    nlinarith
  -- the Wronskian with `cosh (Ω η)`
  have dc : ∀ t ∈ Icc t0 T, HasDerivAt (fun t => cosh (Ω * η t))
      (sinh (Ω * η t) * (Ω * (1 / a t))) t := fun t ht => ((hη t ht).const_mul Ω).cosh
  have ds : ∀ t ∈ Icc t0 T, HasDerivAt (fun t => sinh (Ω * η t))
      (cosh (Ω * η t) * (Ω * (1 / a t))) t := fun t ht => ((hη t ht).const_mul Ω).sinh
  have hW : ∀ t ∈ Icc t0 T, 0 ≤ a t ^ 2 * (v1 t + H t * v t) * cosh (Ω * η t) -
      Ω * (a t * v t) * sinh (Ω * η t) := by
    intro t ht
    refine le_trans ?_ (initial_le_of_deriv_nonneg (f := fun t => a t ^ 2 * (v1 t + H t * v t) *
      cosh (Ω * η t) - Ω * (a t * v t) * sinh (Ω * η t)) ht.1
      (fun s hs => ((h.deriv_w hc (sub ht s hs)).fun_mul (dc s (sub ht s hs))).fun_sub
        (((h.deriv_u (sub ht s hs)).const_mul Ω).fun_mul (ds s (sub ht s hs))))
      (fun s hs => ?_))
    · simp only [hη0]; simp; positivity
    · have ha := h.a_pos s (sub ht s hs)
      have hu := hupos s (sub ht s hs)
      have e : a s ^ 2 * κ s * v s / c14 * cosh (Ω * η s) + a s ^ 2 * (v1 s + H s * v s) *
          (sinh (Ω * η s) * (Ω * (1 / a s))) - (Ω * (a s ^ 2 * (v1 s + H s * v s) / a s) *
          sinh (Ω * η s) + Ω * (a s * v s) * (cosh (Ω * η s) * (Ω * (1 / a s)))) =
          (a s * v s) * cosh (Ω * η s) / (a s * c14) * (a s ^ 2 * κ s - c14 * Ω ^ 2) := by
        field_simp; ring
      rw [e]
      have h1 := sub_nonneg.2 (hΩ s (sub ht s hs))
      have h2 := cosh_pos (Ω * η s)
      positivity
  have hfin := initial_le_of_deriv_nonneg (f := fun t => (a t * v t) / cosh (Ω * η t)) hT
    (fun s hs => (h.deriv_u hs).fun_div (dc s hs) (cosh_pos _).ne') (fun s hs => by
      have ha := h.a_pos s hs
      have e : a s ^ 2 * (v1 s + H s * v s) / a s * cosh (Ω * η s) -
          a s * v s * (sinh (Ω * η s) * (Ω * (1 / a s))) =
          (a s ^ 2 * (v1 s + H s * v s) * cosh (Ω * η s) -
            Ω * (a s * v s) * sinh (Ω * η s)) / a s := by ring
      rw [e]
      have := hW s hs
      positivity)
  simp only [hη0, mul_zero, cosh_zero, div_one] at hfin
  rwa [le_div_iff₀ (cosh_pos _)] at hfin

end

/-- **For small `c₁₄` a positive drive destabilises the frame by any chosen factor.** Fix the
background, a time interval `[t₀, T]` of positive conformal length, and a positive lower bound
`k ≤ a² κ`.  For every `N` there is a threshold `c* > 0` such that for all `0 < c₁₄ < c*` every
solution starting with `v > 0`, `v̇ + Hv ≥ 0` has `v(T) ≥ N v(t₀)`. -/
theorem tilt_grows_for_small_c14 {t0 T k : ℝ} {a H Hd κ η : ℝ → ℝ} (hT : t0 ≤ T) (hk : 0 < k)
    (haT : 0 < a T) (hat0 : 0 < a t0)
    (hη : ∀ t ∈ Icc t0 T, HasDerivAt η (1 / a t) t) (hη0 : η t0 = 0) (hηT : 0 < η T)
    (hκ : ∀ t ∈ Icc t0 T, k ≤ a t ^ 2 * κ t) (N : ℝ) :
    ∃ cstar > 0, ∀ c14, 0 < c14 → c14 < cstar → ∀ v v1 v2,
      IsTiltSol c14 t0 T a H Hd κ v v1 v2 → 0 < v t0 → 0 ≤ v1 t0 + H t0 * v t0 →
        N * v t0 ≤ v T := by
  set A : ℝ := |N| * a T / a t0 + 1 with hA
  have hA0 : 0 < A := by positivity
  refine ⟨k * η T ^ 2 / A ^ 2, by positivity, fun c14 hc hlt v v1 v2 h hv0 hw0 => ?_⟩
  have hΩ2 : √(k / c14) ^ 2 = k / c14 := Real.sq_sqrt (by positivity)
  have g := h.growth hc hT (Ω := √(k / c14)) hη hη0
    (fun t ht => by rw [hΩ2, mul_div_cancel₀ _ hc.ne']; exact hκ t ht) hv0 hw0
  have h1 : A ≤ √(k / c14) * η T := by
    refine le_of_sq_le_sq ?_ (by positivity)
    rw [mul_pow, hΩ2]
    rw [lt_div_iff₀ (by positivity)] at hlt
    rw [div_mul_eq_mul_div, le_div_iff₀ hc]; linarith
  have h2 : A ≤ cosh (√(k / c14) * η T) := by
    have e1 := add_one_le_exp (√(k / c14) * η T)
    have e2 : √(k / c14) * η T ≤ sinh (√(k / c14) * η T) :=
      Real.self_le_sinh_iff.2 (by positivity)
    linarith [Real.sinh_lt_cosh (√(k / c14) * η T)]
  have h3 : a t0 * v t0 * A ≤ a T * v T :=
    (mul_le_mul_of_nonneg_left h2 (by positivity)).trans g
  have h4 : a t0 * v t0 * A = a T * (|N| * v t0) + a t0 * v t0 := by
    rw [hA]; field_simp
  have h5 : a T * (|N| * v t0) ≤ a T * v T := by nlinarith [mul_pos hat0 hv0]
  exact (mul_le_mul_of_nonneg_right (le_abs_self N) hv0.le).trans (le_of_mul_le_mul_left h5 haT)

/-- The monotonicity hypotheses of `IsTiltSol.bounded` hold in an expanding universe for a drive
made of a matter-like and a radiation-like part, `κ = -(A a⁻³ + B a⁻⁴)` with `A, B ≥ 0`.  This is
the form of `3 c₂ Ḣ` when `ρ + P` is matter plus radiation. -/
theorem matter_radiation_drive {a H : ℝ → ℝ} {A B t : ℝ} (hA : 0 ≤ A) (hB : 0 ≤ B)
    (hat : 0 < a t) (hH : 0 ≤ H t) (ha : HasDerivAt a (a t * H t) t) :
    (∃ κ1, HasDerivAt (fun t => -(A / a t ^ 3 + B / a t ^ 4)) κ1 t ∧
      0 ≤ κ1 + 2 * H t * -(A / a t ^ 3 + B / a t ^ 4)) ∧
    ∀ s, 0 < a s → a t ≤ a s →
      a s ^ 4 * -(A / a s ^ 3 + B / a s ^ 4) ≤ a t ^ 4 * -(A / a t ^ 3 + B / a t ^ 4) := by
  constructor
  · refine ⟨H t * (3 * A / a t ^ 3 + 4 * B / a t ^ 4), ?_, ?_⟩
    · refine (((hasDerivAt_const t A).fun_div (ha.fun_pow 3) (by positivity)).fun_add
        ((hasDerivAt_const t B).fun_div (ha.fun_pow 4) (by positivity))).fun_neg.congr_deriv ?_
      push_cast; field_simp; ring
    · have : H t * (3 * A / a t ^ 3 + 4 * B / a t ^ 4) + 2 * H t * -(A / a t ^ 3 + B / a t ^ 4) =
          H t * (A / a t ^ 3 + 2 * (B / a t ^ 4)) := by ring
      rw [this]; positivity
  · intro s hs hts
    have e : ∀ x : ℝ, 0 < x → x ^ 4 * -(A / x ^ 3 + B / x ^ 4) = -(A * x + B) := by
      intro x hx; field_simp
    rw [e _ hs, e _ hat]
    nlinarith

/-- **An exact solution with time-dependent coefficients** (radiation era: `a = √t`, `H = 1/(2t)`,
`Ḣ = -1/(2t²)`, drive `κ = k/t²`, which is how `3c₂Ḣ` scales).  The power law `v = t^s` solves the
tilt equation when `c₁₄ (s² + s/2) = k`.  This also shows that `IsTiltSol` is not vacuous. -/
theorem radiation_power_law {c14 k s t0 : ℝ} (T : ℝ) (ht0 : 0 < t0)
    (hs : c14 * (s ^ 2 + s / 2) = k) :
    IsTiltSol c14 t0 T (fun t => √t) (fun t => 1 / (2 * t)) (fun t => -1 / (2 * t ^ 2))
      (fun t => k / t ^ 2) (fun t => t ^ s) (fun t => s * t ^ (s - 1))
      (fun t => s * ((s - 1) * t ^ (s - 1 - 1))) := by
  have pos : ∀ t ∈ Icc t0 T, 0 < t := fun t ht => ht0.trans_le ht.1
  refine ⟨fun t ht => Real.sqrt_pos.2 (pos t ht), fun t ht => ?_, fun t ht => ?_, fun t ht => ?_,
    fun t ht => ?_, fun t ht => ?_⟩
  · refine (Real.hasDerivAt_sqrt (pos t ht).ne').congr_deriv ?_
    have h1 := pos t ht
    have h2 := (Real.sqrt_pos.2 h1).ne'
    have h3 := Real.sq_sqrt h1.le
    have h4 := h1.ne'
    field_simp
    linear_combination -h3
  · have h1 := (pos t ht).ne'
    refine ((hasDerivAt_const t (1 : ℝ)).fun_div ((hasDerivAt_id' t).const_mul 2)
      (by positivity)).congr_deriv ?_
    field_simp; ring
  · exact Real.hasDerivAt_rpow_const (Or.inl (pos t ht).ne')
  · exact (Real.hasDerivAt_rpow_const (Or.inl (pos t ht).ne')).const_mul s
  · have h1 := pos t ht
    have h2 := h1.ne'
    unfold TiltEOM
    simp only [Real.rpow_sub_one h2]
    rw [← hs]
    field_simp
    ring

/-- In the radiation era a positive drive `κ = k/t²` always has a growing power-law solution, with
exponent `s = -1/4 + √(1/16 + k/c₁₄)`, which is large when `c₁₄` is small. -/
theorem radiation_growing_power {c14 k t0 : ℝ} (T : ℝ) (hc : 0 < c14) (hk : 0 < k)
    (ht0 : 0 < t0) :
    ∃ s > 0, s = -1 / 4 + √(1 / 16 + k / c14) ∧
      IsTiltSol c14 t0 T (fun t => √t) (fun t => 1 / (2 * t)) (fun t => -1 / (2 * t ^ 2))
        (fun t => k / t ^ 2) (fun t => t ^ s) (fun t => s * t ^ (s - 1))
        (fun t => s * ((s - 1) * t ^ (s - 1 - 1))) := by
  have h0 : 0 < k / c14 := div_pos hk hc
  have hsq := Real.sq_sqrt (show 0 ≤ 1 / 16 + k / c14 by positivity)
  refine ⟨-1 / 4 + √(1 / 16 + k / c14), ?_, rfl, radiation_power_law T ht0 ?_⟩
  · have : (1 / 4 : ℝ) < √(1 / 16 + k / c14) := Real.lt_sqrt_of_sq_lt (by linarith)
    linarith
  · have e : (-1 / 4 + √(1 / 16 + k / c14)) ^ 2 + (-1 / 4 + √(1 / 16 + k / c14)) / 2 =
        k / c14 := by linear_combination hsq
    rw [e, mul_div_cancel₀ _ hc.ne']

end AetherSeesaw
