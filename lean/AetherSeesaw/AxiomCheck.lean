import AetherSeesaw.NoGo
import AetherSeesaw.NoGap
import AetherSeesaw.OneChannel
import AetherSeesaw.Flavour
import AetherSeesaw.Stability

/-!
# Axiom check

Building this file checks the whole project. The build fails if

* any constant of any module of this project (lemmas and automatically generated ones included)
  depends on an axiom other than the three standard axioms of Lean, `propext`, `Classical.choice`
  and `Quot.sound`. An unfinished proof (`sorry`), a proof by compiled code (`native_decide`) and an
  added axiom would all show up here;
* one of the main theorems named in `README.md` is missing or is not a theorem.

This says that the proofs are complete. It does not say that the statements describe nature.
-/

open Lean Elab Command

namespace AetherSeesaw.AxiomCheck

/-- The three standard axioms of Lean. -/
def allowedAxioms : List Name := [``propext, ``Classical.choice, ``Quot.sound]

/-- `#check_project_axioms n` checks every constant of every imported `AetherSeesaw` module and
fails unless there are exactly `n` such modules. -/
elab "#check_project_axioms " n:num : command => do
  let env ← getEnv
  let mut modules : Nat := 0
  let mut report : MessageData := m!""
  for h : i in [0:env.header.moduleNames.size] do
    let modName := env.header.moduleNames[i]
    unless (`AetherSeesaw).isPrefixOf modName do continue
    modules := modules + 1
    let mut constants : Nat := 0
    let mut theorems : Nat := 0
    for c in env.header.moduleData[i]!.constNames do
      constants := constants + 1
      if let some (.thmInfo _) := env.find? c then theorems := theorems + 1
      for a in ← liftCoreM (collectAxioms c) do
        unless allowedAxioms.contains a do
          throwError "{c} in {modName} uses the axiom {a}"
    if constants = 0 then throwError "{modName} is empty"
    report := report ++ m!"\n{modName}: {constants} constants, {theorems} of them theorems"
  unless modules = n.getNat do throwError "expected {n.getNat} modules, found {modules}"
  logInfo m!"Only propext, Classical.choice and Quot.sound are used.{report}"

/-- `#check_theorems a b c` fails unless every name is a theorem of this project. -/
elab "#check_theorems " names:ident+ : command => do
  for n in names do
    let c ← liftCoreM (realizeGlobalConstNoOverloadWithInfo n)
    unless (`AetherSeesaw).isPrefixOf c do throwError "{c} is not in this project"
    let some (.thmInfo _) := (← getEnv).find? c | throwError "{c} is not a theorem"
  logInfo m!"{names.size} main theorems found."

end AetherSeesaw.AxiomCheck

namespace AetherSeesaw

#check_project_axioms 5

-- NoGo.lean
#check_theorems
  isHermitian_of_eventually exists_polynomial_of_gaps_tendsto_zero
  eq_trace_smul_one_of_gaps_tendsto_zero eq_trace_smul_one_of_gaps_isBigO
  no_oscillation_of_gaps_tendsto_zero no_oscillation_of_gaps_isBigO
  coeff_eq_smul_one_of_gaps_tendsto_zero seesawH_gaps_isBigO transitionProb_seesawH
  seesawH_oscillates seesawH_not_polynomial one_gap_is_not_enough spectralAmplitude_of_massless
  norm_exactAmplitude_of_massless massiveWeight_pos_of_amplitude_varies amplitude_const_iff
  measure_pos_of_amplitude_varies

-- NoGap.lean
#check_theorems
  branchMinus_strictMono branchMinus_continuous branchMinus_tendsto_atTop branchPlus_strictAnti
  branchPlus_tendsto_atBot branch_zero_of_neg branch_zero_of_pos branch_zero_of_zero
  detPoly_natDegree detPoly_splits_real detPoly_eq_prod detPoly_roots rootMultiplicity_detPoly
  finite_zero_momenta count_zero_states_minus count_zero_states_plus count_zero_states_rest
  count_zero_states_total isEnergy_hMinus_iff isEnergy_hPlus_iff exists_zero_energy_state no_gap
  coincident_crossings dirac_energy_iff dirac_gap dirac_hasGap_iff diracK_not_posDef
  theoryK_posDef_iff theory_hMinus_eq theory_no_gap theory_count theory_fermi_momentum
  one_channel_zero_iff

-- OneChannel.lean
#check_theorems
  dispersion_factor dispersion_iff charpoly_H spectrum_H H_mulVec_eigenvector branch_splitting_ge
  Eminus_high_momentum Eminus_relative_error effective_hamiltonian_with_potential
  Eminus_inverse_p_law massive_inverse_p_law Eminus_matches_massive Msq_nonpos pstar_eq
  Eminus_zero_detuning Eminus_tendsto_zero_detuning Eminus_low_momentum Eminus_neg_iff
  neg_le_Eminus Eminus_le Eminus_eq_iff evolution_nu_nu mixing_angle survival_probability
  survival_probability_zero_momentum splitting Msq_lt_iff effective_energy_difference
  portal_normal portal_inverted portal_unique portal_zero_offset hasDerivAt_dispersion
  dispersion_factor_p momentum_roots root_relations root_signs pOne_pos_iff roots_below_threshold
  branch_of_roots beta_density_of_states nuWeight_spec branches_strictMono
  pocket_state_below_threshold hasDerivAt_stateCount beta_effective_mass massive_spectrum_factor

-- Flavour.lean
#check_theorems
  Flavour.blockH_isHermitian Flavour.blockH_eigen_iff_eom Flavour.exists_negative_helicity
  Flavour.spinor_eom_iff_block Flavour.elimination_iff Flavour.det_elimination
  Flavour.threshold_states Flavour.decoupled_hidden_states Flavour.activeOp_dyson
  Flavour.resolvent_active_block Flavour.forward_scattering_series Flavour.series_fails_on_shell
  Flavour.OneChannel.channel_iff Flavour.OneChannel.Eminus_bounds Flavour.exact_eigenvector_Eminus
  Flavour.exact_eigenvector_Eplus Flavour.uncoupled_eigenvector Flavour.uncoupled_no_upper_partner
  Flavour.mixing_independent_of_momentum Flavour.char_det Flavour.exact_spectrum
  Flavour.Heff_eq_onShell Flavour.Heff_eq_Hmass Flavour.selfEnergy_expansion
  Flavour.neg_Msq_posSemidef Flavour.Msq_eigenvalue_nonpos Flavour.Msq_eigenvalues_nonpos
  Flavour.Msq_diagonal Flavour.splitting Flavour.order_inverted Flavour.portal_normal
  Flavour.portal_inverted Flavour.amp_eq_massive Flavour.prob_eq_massive
  Flavour.equivalent_to_massive_neutrinos Flavour.theory_prob_formula
  Flavour.standard_probability_formula Flavour.theory_standard_formula
  Flavour.exists_coupling_of_hermitian Flavour.exists_coupling_one_fewer
  Flavour.hidden_states_lower_bound Flavour.three_flavours_need_two_hidden
  Flavour.any_pmns_reproduced Flavour.Heff_eigenvector Flavour.exact_vs_effective
  Flavour.antineutrino_block Flavour.antineutrino_Msq Flavour.antineutrino_vacuum_prob

-- Stability.lean
#check_theorems
  tiltEnergy_solves tiltEnergy_unique tilt_expansion exists_tilt_solution
  tilt_expansion_neutrino_branch tiltE2_shift tiltEnergy_derivs angAvg_tiltE1 angAvg_tiltEnergy
  angAvg_tiltEnergy_neg_iff angAvg_tiltE2 angAvg_tiltE2_eq_deriv tiltDrive_neg_iff
  tiltDrive_neg_iff_ratio tiltDrive_neg_iff_crit tiltDrive_not_neg exists_background
  critC2_strictMonoOn tiltDrive_neg_forall_iff tiltDrive_neg_forall_of_isLUB
  hasDerivAt_vol_mul_gamma divU_sq divU_trunc_sq c2_term_total_derivative
  eulerLagrange_iff_tiltEOM static_tilt exists_unbounded_iff isFrozenTiltSol_iff
  frozen_tilt_unstable_iff positive_drive_can_be_bounded frozen_tilt_unstable_iff_of_small
  frozen_growthRate_ge IsTiltSol.deriv_w IsTiltSol.envelope IsTiltSol.bounded IsTiltSol.growth
  tilt_grows_for_small_c14 matter_radiation_drive radiation_power_law radiation_growing_power

end AetherSeesaw
