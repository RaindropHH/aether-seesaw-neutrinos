# Validation of `class_aether` (benchmark B fit)
**Verdict: ready to fit.** No sign, factor or approximation error found; no physics line of the code was changed. The validated source is CLASS v3.4.5 plus `class_patch/aether_class_v3.4.5.patch` (tag `aether-validated` in the working copy used for the fits).
Not covered: anything wrong in the shared premises (section 7) would be common to all codes. Vector modes are not coded.
Every table below is the output file named with it.

## 1. CLASS vs independent solver (`v2_run.py`, `v2_compare.py`, `v2_trace*.py`)
Same parameters (h=.6736, omega_b=.02237, omega_cdm=.12, YHe=.2454, tau=.0544). Difference of the response X(model)/X(GR)-1, max over the range, in percentage points (pp); effect in %.

| model | TT l=2-2500 effect / diff | EE | lensing pp | P_cb z=0 | rms diff / rms effect (TT EE TE pp P) % |
|---|---|---|---|---|---|
| c2 only 2.41e-3 | .59 / .021 | 2.75 / .13 | 3.9 / .028 | 4.0 / .012 | 1.5 2.5 3.9 .4 .1 |
| c2 only 1e-2 | 2.4 / .038 | 10.3 / .028 | 17 / .077 | 17.6 / .055 | .8 .3 .6 .3 .1 |
| B 2.6e-3 | 1.3 / .022 | 6.8 / .023 | 8.4 / .086 | 8.6 / .105 | 1.0 .4 .5 .6 .4 |
| B 3e-3 | 1.4 / .023 | 7.5 / .017 | 9.1 / .095 | 9.4 / .107 | 1.1 .4 .5 .6 .4 |
| B 5e-3 | 1.9 / .028 | 10.1 / .10 | 12.6 / .10 | 13.0 / .108 | 1.1 .6 .7 .5 .3 |
| B 1.0001 crit | 1.3 / .021 | 6.5 / .019 | 8.1 / .086 | 8.4 / .104 | 1.0 .4 .5 .6 .4 |
| A 3e-4 | .17 / .012 | .76 / .024 | .89 / .05 | 1.0 / .098 | 5.5 3.3 2.5 2.9 3.7 |
| A 1e-3 | .29 / .013 | 1.5 / .031 | 2.0 / .055 | 2.2 / .100 | 4.0 2.5 1.9 1.4 1.7 |

H(z) responses agree to <1e-6 (relative). phi+psi responses (z=1100..0): <=.05 pp for 5e-4<=k<=.01.
Residuals above that were traced:
- P_cb(z=100, k=1.3e-4) .67 pp and P(k~1) .1 pp for relic models: error of the independent solver (24 momentum nodes in Newtonian gauge; l_max=26). With 32 nodes / l_max 45 it moves by +.64 pp and -.13 pp, onto CLASS. m'->0 relics equal ur neutrinos in CLASS to 4e-4 at k=.9 and 1e-5 at k<=.1.
- phi+psi at k>=.05: up to 1.4 pp was linear interpolation of oscillations in my comparison; with cubic interpolation <=.15 pp, mostly <.01 (checked for B 3e-3, c2 only 1e-2, A 1e-3).
- phi+psi at k=.02: <=.14 pp with linear interpolation; not redone with cubic.
- phi+psi at k<=2e-4: <=.12 pp of an effect of .02-.2%, relic models only. Probably the first item again (same k, relics only); not proven. No visible effect on C_l.

## 2. EFTCAMB Horava, standard massless neutrinos (`v2_compare.out` part C, `v11*.out`)
c14=1e-5, perturbations switched on at a=1e-8. For c2=1e-3, 2.4e-3, 1e-2: unlensed and lensed TT <=.04 pp, EE <=.12 pp (effects up to 10%), pp <=.015 pp (17%), P(k) <=.06 pp (17.6%).
Same likelihoods, linear lensing, at the c2=2.5e-3 best fit: CamSpec chi2 10542.23 (CLASS fit), 10542.14 (CLASS high), 10541.44 (EFTCAMB AccuracyBoost 1.3), 10542.07 (AccuracyBoost 2). GR point: 10545.19, 10545.16, 10545.17, 10545.15. The first .8 disagreement was EFTCAMB's accuracy setting; Delta chi2(c2-GR) is -2.96, -3.02 (CLASS) and -3.08 (EFTCAMB acc 2).
**Do not use `setup/eftcamb_out/horava_*`**: GR perturbations before z=99.

## 3. Line-by-line review of the diff
Read in full (background, input, perturbations, thermodynamics, HMcode, Halofit, wrapper). Checked by hand: dispersion, v, w, dP/dlna, W0; closure Omega_Lambda=g-sum; 2x2 solves in both gauges including the cancellation-free Z; 0i with momentum density, khronon with flux minus momentum; hierarchy sources; fluid closure; streaming solution and its move to the left side (`ae_B`, `ae_Wa`); approximation switching; initial conditions; tight coupling (no GR h''); ISW/lensing sources; BBN shift 43/7(1-1/g); n_H and n_e with G_N. No error.
Remarks, none affecting the fit:
- To build a CLASS copy use `setup/build_class.sh <dir>`.
- Growth factor D,f of the background module is GR. Use P(k).
- HMcode-2015 input combined with `non_linear=halofit` or no non-linear option fails unless `hmcode_version` is removed.

## 4. Stress conservation along B (`v4_conserve.out`)
B at 1.001 crit and 3e-3, A at 1e-3, k=3e-4..0.03, a=3e-4..1; 95th percentile of residual / largest term:

| test | residual |
|---|---|
| energy, matter + aether stress | <=7e-8 |
| momentum, matter + aether stress | <=1e-7 |
| matter alone, energy flux and work term W0 theta_u | <=7e-8 |
| same, W0 dropped (deliberate error) | up to 1e-3 |
| same, flux := momentum density (deliberate error) | up to 2e-3 |

Same result with the fluid and streaming approximations of the fit.

## 5. Critical c2 (`v5_stability.out`)
- c2_crit = x/(1-3x/2), x=max_z (2/3)W0/(rho+P). B: **2.4385e-3 at z=266** for (.02237,.12), identical in both codes to 1e-6; 2.470e-3 at the CMB+DESI best fit. A: 2.765e-4 at z=54. The paper's bound c2>W/(3M^2|Hdot|) is the same condition: with the true Hdot, metric back-reaction enters only through g.
- Finite k is weaker: B 2.437e-3 (k=1e-4), 2.33e-3 (1e-3), 1.87e-3 (3e-3), 8.7e-4 (1e-2). k->0 is the binding case.
- Arbitrary (random) initial data from a=1/3000, 6 seeds, k=1e-4..0.03: max|phi+psi| is 0.99-1.02 of GR at c2/crit=1.0001, 1.05, 1.25, 4. No slow runaway of relics + khronon.
- Response near critical: theta_u at k=1e-4, z=264 is ~600 times its 1.25-crit value but only 6e-3 k; at k>=1e-2 it changes by <3%. TT changes <=.05 pp between 1.0001 and 1.01 crit. No observable signature of criticality. CLASS and the independent solver agree on theta_u at z=264 to 1% for k>=2e-4 and 4% at k=1e-4, for c2/crit-1=1e-4..1e-2 (`v5b_peak.out`). This needs fine output steps: theta_u is a narrow peak in time there, and the factor-2 differences in `v5_stability.out` part 3 are my interpolation.
- **If u is a general Einstein-aether vector** (not a khronon), sub-horizon transverse modes have no c2 k^2 term. The relaxed-relic bound is then **3.44e-3 (B), 3.5e-4 (A)** when c1->0, set at z~0. By hand: W_inf -> n sum m' at late times gives .0034. A fast spin-1 mode (c1 ~ c2) removes it. This is a model choice to state, not a CLASS issue.

## 6. Re-derivation (`v1_rederive.py`, all residuals 0)
Third route: unitary gauge, where the relics feel only N, beta, h_ij and no explicit aether force. It gives the 00, 0i and trace equations. d(00)/dtau then gives the khronon equation. The two terms judged most likely wrong:
1. **Khronon source.** Source = 3a^2(energy flux - momentum density), and momentum density in 0i. Follows from total energy conservation; confirmed.
2. **W0 and the force factor w.** From a boosted dispersion relation to second order in the tilt: E1=(1-vE/p)p mu=w p mu and W0=-<d^2E/dV^2>=-(1/3)<D eps w>. Confirmed; same as the paper's W.

## 7. Premises (`v7_premise.out`)
- S empty: production by collisions and mixing, 1 MeV-100 GeV, is 6e-9 (B) per neutrino (2e-8 without damping); the thermal potential adds to delta p, so no resonance for delta>0. Portal decays at the weak scale 5e-12. Projection onto E_+ at decoupling 1e-13. Adiabaticity H/2m' ~ 1e-27.
- f0(q) massless Fermi-Dirac: relic scattering and gravitational Cherenkov are negligible (<1e-30 per Hubble time). Setting N_eff=3.044 by temperature changes the number density by 1e-3, hence the -m'n term by 0.1%.
- **Assumption, not derived:** no S from physics above the weak scale. If S had been in equilibrium there, Delta N_eff=.14 and 10% of the shift would cancel.

## 8. Accuracy against the likelihoods (`v8_accuracy.out`, `v8b_act.out`)
chi2 change at best-fit points, CMB(Planck NPIPE + ACT lensing)+DESI:

| variant | GR massless | c2 only | B | B - GR |
|---|---|---|---|---|
| 1e-6 parameter jitter | -.003 | .000 | .000 | .003 |
| relic nodes 30 / l_max 30 / 3 species / no streaming | - | - | <=.002 | .002 |
| ODE tolerance, k, q, P_k_max | <=.011 | <=.006 | <=.006 | .017 |
| time sampling .05 | -.133 | -.172 | -.186 | **-.053** |
| all 'high' settings | -.123 | -.175 | -.197 | **-.074** |
| halofit instead of HMcode 2015 | -.22 | -.08 | +.09 | +.31 |
| HMcode 2020 | -.21 | -.11 | .00 | +.21 |
| Recfast instead of HyRec | +.32 | +.34 | +.47 | +.15 |

Numerical error on Delta chi2 <=.08: meets the .1-.2 target. The non-linear model is the largest theory uncertainty: .2-.3. (Switching it off entirely changes chi2 by 2.3 for B and 5.3 for GR.)
P-ACT-L+DESI, l_max 9100: time sampling -.12 / -.16; relic l_max 30 with trigger 60: +.043 (use it there); halofit -.05 / +.17.
Speed, B with one species: 9.7 / 6.2 / 4.6 s on 2 / 4 / 8 threads at l_max 4000; 20.6 / 12.2 / 8.0 s at 9100. One best fit on 24 cores: 60-85 s, 100 s for P-ACT-L.

## 9. Recommended fit
Models (all with the 6 LCDM parameters): (1) LCDM .06 eV, (2) massless, (3) massless + c2, (4) **B with c2=(1+x)c2_crit, x=1e-4, .1, .25, .4 (3.45e-3, the vector bound), 1, 3**, (5) A with x=1e-4 and at the c2 grid of (4), 3 species, (6) mu0^2 free in [0,1] eV^2 at x=1e-4 and x free. (3) is essential: it separates the c2 effect from the relics.
Data: CMB+DESI (primary), CMB alone, P-ACT-L+DESI, each +DES-Dovekie or Pantheon+. Rerun SN baselines at PREC fit.
Method: profile on a grid of x with `minimise`; the bound moves with omega_cdm, so fit x, not c2. `aefit.py` gives c2crit() (1e-6 agreement with CLASS) and a drop-in theory() accepting `ae_x`; tested in `v10_design_test.py`. N_ncdm=1 is good to 2e-5 for mu0^2>=.003; use 3 species below (error 3e-4 at mu0^2=0). Then surrogate MCMC for B and for model (3), with priors flat in c2 and flat in log c2 both reported.
Quote Delta chi2 against (1), (2) and (3); do not claim anything below ~.5.

**Test fits already made** (machinery tests, chi2 with smooth low-l EE; not the final result):

| model | CMB+DESI | P-ACT-L+DESI |
|---|---|---|
| LCDM .06 eV | 11001.16 | - |
| massless | 10995.56 | 822.13 |
| massless, c2=2.5e-3 | 10990.57 | - |
| B, x=1e-4 (c2=2.470e-3) | 10991.76 | - |
| B, c2=2.6e-3 | 10991.90 | 823.54 |
| B, x=.25 (3.09e-3) | 10992.68 | - |
| B, x=1 (4.95e-3) | 10998.04 | - |

B at its smallest c2 is not excluded by these. The two data sets differ on B against massless (-3.8 at x=1e-4 and -3.7 at 2.6e-3; +1.4). In CMB+DESI the gain comes with c2, not with the relics: c2 alone does 1.2 better than B.

## 10. Open
1. Non-linear lensing for c2>0 is uncalibrated (HMcode uses GR growth inside): .2-.3 in Delta chi2, more if the boost itself is wrong.
2. Relic sector: three codes agree, but all use the same Hamiltonian (adiabatic on E_-, S empty).
3. Finite c14 with relics is tested only in the independent solver (TT, EE change <=4e-6 at c14=2e-7).
4. ACT-lite chi2 offset of 9.8 against the ACT paper (seen in the baselines of `setup/`) is still unexplained; it should cancel in differences.
5. The published limit c2<1.6e-3 (Frusciante et al. 2021, other data and priors) and the preference for c2~2.5e-3 seen here need an explicit comparison in the fit stage.
