# Machine-checked parts of the theory paper

This folder contains proofs, written in the language [Lean 4](https://lean-lang.org) with its library [Mathlib](https://github.com/leanprover-community/mathlib4), of core mathematical steps in [`papers/theory_final`](../papers/theory_final/theory_final.pdf) (version 3.2; the statements proved here are unchanged since version 3.1) and of the stability bound also used in [`papers/benchmark_b_fit`](../papers/benchmark_b_fit/benchmark_b_fit.pdf). A program checks every step.

**This does not show that the theory is true.** It shows that certain conclusions follow from certain assumptions. The assumptions are physics and could be wrong. The statements and the proofs were written by an AI (Claude). That each Lean statement says the same as the paper was checked only by the AI, in separate runs. No human expert has checked it.

## What is proved

"Ref." is the section or equation label in `theory_final.tex`. Names are inside the namespace `AetherSeesaw`. Each theorem has a comment that states its exact conditions.

### Why something must be given up: [`NoGo.lean`](AetherSeesaw/NoGo.lean)

| Statement | Lean name | Ref. |
|---|---|---|
| If a Hermitian matrix has entries polynomial in $E$ and all its eigenvalue differences are $O(1/E)$, it is a multiple of the identity and nothing oscillates. | `eq_trace_smul_one_of_gaps_isBigO`, `no_oscillation_of_gaps_isBigO` | Claim `cl:trace` |
| The same holds if the differences only tend to zero. | `eq_trace_smul_one_of_gaps_tendsto_zero`, `no_oscillation_of_gaps_tendsto_zero` | stronger than the paper |
| The word "all" is needed: a 3×3 example with one difference of at most $2/E$ oscillates. | `one_gap_is_not_enough` | Sec. `nogo` |
| A $1/p$ term with two flavours and one hidden state escapes the claim and oscillates. | `seesawH_oscillates`, `seesawH_not_polynomial` | `eq:Heff`, special case |
| *Given* the spectral formula for the amplitude: with weight only at $\mu^2=0$ the amplitude does not depend on $L$, and a varying amplitude needs weight at $\mu^2>0$. | `spectralAmplitude_of_massless`, `massiveWeight_pos_of_amplitude_varies` | Claim `cl:LI`, last step only |

### No gap: [`NoGap.lean`](AetherSeesaw/NoGap.lean)

| Statement | Lean name | Ref. |
|---|---|---|
| For $h_\mp=A\pm pK$ with $A$ Hermitian and $K>0$, a zero-energy state always exists, so there is no gap. | `exists_zero_energy_state`, `no_gap` | Sec. `zeromass` |
| There are exactly $N$ zero-energy crossings, counted with degeneracy. | `count_zero_states_total` | Sec. `zeromass` |
| Crossings can coincide: $N=2$ with a single surface. | `coincident_crossings` | Sec. `zeromass` |
| Both results for the matrix of this theory, any number of fields, $\delta>-1$. | `theory_no_gap`, `theory_count` | `eq:H6` |
| For contrast, a Dirac mass $M$ opens a gap of exactly $\lvert M\rvert$. | `dirac_gap` | not in the paper |

### One channel: [`OneChannel.lean`](AetherSeesaw/OneChannel.lean)

| Statement | Lean name | Ref. |
|---|---|---|
| The two energies $E_\mp(p)$ are exactly the eigenvalues. | `dispersion_iff`, `spectrum_H` | `eq:exact` |
| $E_-$ differs from $p-m'^2/(\delta p)$ by between 0 and $m'^4/(\delta p)^3$. | `Eminus_high_momentum` | `eq:Heff`, `eq:theta` |
| Low-momentum form, and the momentum $p_F$ below which $E_-<0$. | `Eminus_low_momentum`, `Eminus_neg_iff` | table after `eq:pstar` |
| Exact survival probability, from the matrix exponential. | `survival_probability` | formula for $P_{\nu\nu}$ |
| Splittings, and couplings that reproduce two given splittings. | `splitting`, `portal_normal`, `portal_inverted`, `portal_unique` | `eq:split`, `eq:portal` |
| The sum over roots is $E^2+m'^2/(1+\delta)$. For $E>m'$ it is the density of states. | `beta_density_of_states`, `hasDerivAt_stateCount` | `eq:dos` |
| Effective mass-squared in beta decay is $\le0$ (algebra and large-$E$ limit). | `beta_effective_mass`, `massive_spectrum_factor` | `eq:mbeta` |

### Flavour: [`Flavour.lean`](AetherSeesaw/Flavour.lean)

| Statement | Lean name | Ref. |
|---|---|---|
| The field equations for a plane wave of negative helicity are the matrix equation. | `Flavour.spinor_eom_iff_block` | `eq:eom1`, `eq:eom2`, `eq:H6` |
| Eliminating $S$ gives the self-energy form, for $E\neq(1+\delta)p$. | `Flavour.elimination_iff`, `Flavour.resolvent_active_block` | `eq:sigma`, `eq:G` |
| The geometric series converges to it if $G_0\Sigma$ is small. | `Flavour.forward_scattering_series` | `eq:G` |
| One mixing matrix $U$ serves all momenta (no matter). | `Flavour.mixing_independent_of_momentum` | Sec. `exact` |
| $H_{\rm eff}=p+V+M^2/2p$, and all eigenvalues of $M^2$ are $\le0$ for $\delta>0$. | `Flavour.Heff_eq_Hmass`, `Flavour.Msq_eigenvalues_nonpos` | `eq:Heff` |
| $H_{\rm eff}$ gives the same probabilities as $p+V+(M^2+c)/2p$ for any common offset $c$ (constant $V$). | `Flavour.prob_eq_massive`, `Flavour.equivalent_to_massive_neutrinos` | after `eq:portal` |
| The standard oscillation formula holds for $H_{\rm eff}$ in vacuum. | `Flavour.theory_standard_formula` | after `eq:portal` |
| Any mixing matrix and any masses squared of three flavours can be reproduced with two hidden states, and one is not enough for three different masses squared. | `Flavour.any_pmns_reproduced`, `Flavour.three_flavours_need_two_hidden` | `eq:portal` |
| Exact energies and phase factors differ from those of $H_{\rm eff}$ by a stated bound (no matter). | `Flavour.exact_vs_effective` | `eq:theta` |
| Matrix identities of the antineutrino rule. | `Flavour.antineutrino_block`, `Flavour.antineutrino_Msq` | paragraph "Antineutrinos" |

### Stability of the preferred frame: [`Stability.lean`](AetherSeesaw/Stability.lean)

| Statement | Lean name | Ref. |
|---|---|---|
| Energy of a relic neutrino in a tilted frame to second order, for any smooth dispersion relation and for $E_-$. | `tilt_expansion`, `tilt_expansion_neutrino_branch` | Sec. `tilt` |
| Average over directions, for $\delta\to0$. | `angAvg_tiltEnergy` | `eq:tilt` |
| The $c_2$ term after integrating by parts, and the equation of motion from the quadratic Lagrangian. | `c2_term_total_derivative`, `eulerLagrange_iff_tiltEOM` | `eq:tilteom` |
| The drive is negative exactly when $c_2>x/(1-\frac32x)$ with $x<\frac23$. If $x\ge\frac23$, no $c_2$ is enough. | `tiltDrive_neg_forall_iff`, `tiltDrive_not_neg` | `eq:c2`; `eq:crit` of the cosmology paper |
| With constant coefficients: the exact condition for instability. It agrees with the sign of the drive if $c_{14}$ is small. | `frozen_tilt_unstable_iff`, `frozen_tilt_unstable_iff_of_small` | after `eq:tilteom` |
| With time-dependent coefficients: boundedness or growth, under extra conditions. | `IsTiltSol.envelope`, `IsTiltSol.growth` | beyond the paper |

[`AxiomCheck.lean`](AetherSeesaw/AxiomCheck.lean) names all 185 main theorems, including those not in these tables.

## What is not proved

- **That nature behaves this way.** No experiment enters these files.
- The Lagrangian, and the step from it to the field equations. The proofs start from the field equations.
- Quantum field theory: loops, the absence of a mass term at every loop order, the Källén–Lehmann form of the propagator, the leakage through gravity.
- General relativity: the background equation and the quadratic action for the tilt are inputs.
- That probabilities of the *full* theory agree with the standard oscillation formula. This is proved for the approximate $H_{\rm eff}$. For the full theory with three flavours only energies and phase factors are bounded, and only without matter.
- Stability for the real expansion history, at finite wavelength, or for a general vector. The extra conditions of `IsTiltSol.envelope` were checked for the benchmarks only numerically.
- The density of states for $E\le m'$, where it depends on whether the Fermi pocket is filled.
- Frame independence (Sec. `cov`), the derivation of the matter potential, and matter that varies along the path.
- All numbers: bounds on $c_2$, fits to oscillation data, cosmological fits.

## What has to be trusted

1. The Lean kernel, the small program that checks proofs.
2. The definitions in Mathlib (matrices, eigenvalues, integrals and so on). Its proofs were checked by the same kernel, but `lake exe cache get` downloads the result, so you also trust that download, or build Mathlib yourself (hours).
3. That the Lean statements mean what the tables say. **No program checks this.** It is where a reader can help most: read the statement, not the proof.

The proofs use only the three standard axioms of Lean (`propext`, `Classical.choice`, `Quot.sound`). There is no `sorry`, no added axiom and no `native_decide`. The build fails if this changes.

## How to check it

1. Install Lean with [these instructions](https://lean-lang.org/install/). The right version (4.37.1) is then chosen automatically from `lean-toolchain`.
2. In this folder run

```
lake exe cache get
lake build
```

The first command downloads the compiled Mathlib (several GB). The second checks the proofs, in about a minute or a few. The last line should be `Build completed successfully`. [`build.out`](build.out) is the saved output of such a run. The same build is set up as the GitHub Actions workflow [`lean.yml`](../.github/workflows/lean.yml).

## Corrections to the paper found this way

No formula or number turned out to be wrong, but several statements were imprecise or lacked a condition. They are corrected in version 3.1 of the theory paper and listed in its appendix "Changes from version 3".

## Licence

The Lean files are under the [MIT licence](../LICENSE).
