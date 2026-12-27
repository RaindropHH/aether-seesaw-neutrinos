# Audit of the literature inputs of `cosmology_fit/paper/benchmark_b_fit.tex`
Scripts and outputs: `scripts/`. The papers, listings and ACT DR6.02 chains (from LAMBDA) that were read are not included; the scripts expect them in `src/`. `cosmology_fit/` is `cosmology/` in this repository. The audit was made before the papers were changed, so "to do" remarks describe the older versions.
"file" = number in the installed data or code. OK = value, error, confidence level, convention and sign agree.

## 1. Likelihood data and priors
| quantity | where used | value here | source | value in source | ok? |
|---|---|---|---|---|---|
| Planck 2018 low-l EE | `lowEE` | tau = .0493 +- .0083 from the table at fixed A_s e^-2tau (`lik_checks.out`) | 1907.12875 v2, table of low-l HFI results | .0506 +- .0086 with A_s free | OK (.15 sigma, other prior) |
| SRoll2 low-l EE | `lowEEsroll2` | tau = .0565 +- .0059 (same test) | 1908.09856 eq. for tau, EE only | .0566 +.0053 -.0062 | OK |
| Planck low-l TT | `lowTT` | 21.87 at the .06 eV best fit of P-ACT-L+DESI | 2503.14452 main LCDM table, P-ACT-LB2 | 21.71 | OK |
| A_planck prior | all Planck | N(1, .0025) | cobaya default; Planck convention | same | OK |
| calTE, calEE | CamSpec | N(1, .01) | cobaya CamSpec NPIPE defaults | same | OK (likelihood release, not the paper text) |
| CamSpec foregrounds | CamSpec | amplitudes flat 0-50, indices flat 0-5; cal0=cal2=1; 100x100 not used | same | same | OK |
| Plik-lite cut for P-ACT | `planckcut` | l<=1000 TT, <=600 TE, EE; chi2 221.03 | 2503.14452 Sec. on combinations; LCDM table | same cut; 221.44 (252 points) | OK |
| A_act | P-ACT | N(1, .003), A_planck = A_act | 2503.14452 prior table (cal_dipole 1 +- .003); ACT chain yaml | same | OK |
| P_act | P-ACT | flat .9-1.1 | ACT chain yaml; paper: +-10% flat | same | OK |
| ACT lite chi2, ACT + SRoll2, .06 eV | `actlite` | 151.985 | 2503.14452 footnote: 142.2; ACT's own released minimum `actlite_lcdm_camb.minimum`: 151.964 | see section 2 | OK; the footnote disagrees with ACT's own chain |
| ACT lite chi2, P-ACT, .06 eV | `actlite` | 157.516 | footnote: 147.7; `p-actlite_lcdm_camb.minimum`: 157.376 | see section 2 | OK, same |
| ACT DR6+PR4 lensing | `actlens` | actplanck_baseline, Hartlap 792/400 sims, lens_only False; A_lens = 1.003 +- .017 | 2304.05202: ACT alone 1.013 +- .023; PR4 with their theory .993 +- .025 | inverse-variance mean 1.004 +- .017 (overlap ignored) | OK. chi2 19.78 against 19.64 in ACT's P-ACT-LB2 fit |
| PR4 lensing | `pr4lens` | A_lens = .989 +- .021 (not CMB-marginalised) | 2206.07773: 1.004 +- .024; 2304.05202 footnote: .993 +- .025 (CMB-marginalised) | | OK (theory model and marginalisation differ) |
| PR3 lensing | `pr3lens` | A_lens = .995 +- .024 (not CMB-marginalised) | 1807.06210: 1.011 +- .028 (CMB-marginalised, L 8-400) | | OK (.6 sigma, same reason) |
| DESI DR2 BAO, 13 values | `desi` | file, printed in `data_checks.out` | 2503.14738 BAO table | all 13 agree to the last printed digit (D_M at z=2.33: 38.989 against 38.988) | OK |
| DESI DR2 covariance | `desi` | released file, identical to the current public one; e.g. z=.934: D_M +- .162, D_H +- .201, r = -.347 | same table (v3) | +- .152, +- .193, r = -.416; other bins agree to 1-2%, r differs by up to .04 | OK, with a remark: the released covariance is about 6% wider than the printed table in one bin (z=.934) and 1-2% in the others. The DESI-alone result of the DESI paper is reproduced with the released file. Using the printed table instead changes the DESI part of the chi2 differences by at most .17 against massless GR and .29 for B minus .06 eV (no refit, `desi_cov.out`) |
| DESI alone, LCDM | tension table | Omega_m .2971 +- .0086, h r_d 101.55 +- .74, chi2 10.28 (own integral); paper code 10.27 | 2503.14738 | .2975 +- .0086, 101.54 +- .73 | OK |
| DESI in P-ACT-L+DESI, .06 eV | main fits | 11.89 | 2503.14452 table, P-ACT-LB2 | 11.77 (13 points) | OK |
| Pantheon+ | SN | 1590 SNe with z>.01; Omega_m = .332 +- .018 | 2202.04077 | .334 +- .018 (macro fLCDMOMPan in main.tex) | OK |
| DES-Dovekie | SN | 1820 SNe; Omega_m = .331 +- .015 | 2511.07517 | .330 +- .015 | OK |

## 2. The ACT chi2 offset of 9.8: explained
- The ACT collaboration's own ACT-lite minimisations, released on LAMBDA, give **151.96** (ACT + SRoll2) and **157.38** (P-ACT). This work: 151.985 and 157.516 (CLASS instead of CAMB).
- At ACT's released best-fit parameters the likelihood used here returns 152.07 and 157.27.
- The paper's footnotes say 142.2 and 147.7 "for 128 dof (135 data points and 7 parameters)". That is 9.76 and 9.68 below ACT's own released chains.
- So the offset is between the ACT paper's text and ACT's released chains, not in this work. Same data points (135), same calibration prior (its contribution at the minimum is below .1), no low-l term in either number, same best fit; the Planck cut is irrelevant because ACT alone shows the same offset.
- What produced 142.2 is unknown. Dropping spectra or multipole ranges was tried (`act_offset.out`); none of the cuts tried gives both numbers. The text is the same in arXiv v1 and v2.
- With 151.96 and 157.38 the PTE for 128 dof is 7% and 4%, not 18% and 11%.

## 3. Weak lensing (one-number S8 test)
| survey | value in paper code | value in source | convention in source | neutrino mass in source | ok? |
|---|---|---|---|---|---|
| KiDS-Legacy, 2503.19441 | .815 +.016 -.021 | same; also mean .813 +- .018 | marginal mode and HPDI, Nautilus | fixed .06 eV | OK |
| HSC Y3 + DESI n(z), 2511.18134v5 | .804 +.019 -.018 | same | 1D mode, 34% each side, pocoMC | fixed .06 eV | OK |
| DES Y6 shear NLA, 2602.10065 | .798 +.014 -.015 | same; **.803 +- .014 with the mass fixed at .06 eV** | posterior mean | **free, prior .06-.6 eV** | value OK, convention does not match the models |
| DES Y6 shear TATT, same | .783 +.019 -.015 | same; .789 +.020 -.014 with fixed mass | mean | free | same remark |
| DES Y6 3x2pt, 2601.14559 | .789 +- .012 | same | mean | free, .06-.6 eV; no fixed-mass value found | value OK, same remark |

Effect of the convention, CMB+DESI, B at the bound (`s8_conv.out`; the first block reproduces the paper's table):

| case | B-.06 eV | B-massless | B-(massless+c2) | lnB, B vs massless |
|---|---|---|---|---|
| DES Y6 NLA, free mass (paper) | +4.8 | +3.7 | +2.0 | -.05 |
| DES Y6 NLA, mass fixed .06 eV | +3.9 | +3.1 | +1.6 | +.27 |
| DES Y6 3x2pt (paper) | +8.2 | +6.1 | +3.4 | -1.25 |
| DES Y6 3x2pt moved by +.005, ILLUSTRATION only | +7.0 | +5.3 | +2.9 | -.85 |
| KiDS-Legacy, mean +- sd instead of mode | +1.3 | +1.2 | +.7 | +1.20 |

The first pair moves by about 1 in chi2. The sign of the 3x2pt result does not change in the illustration.

## 4. Published c2 results
| quantity | value here | source | value in source | ok? |
|---|---|---|---|---|
| Frusciante-Benetti limits | 6.3e-4, 7.9e-4, 1.6e-3 (95%) | 2005.14705 constraints table | log10(lambda-1) < -3.2, < -3.1, < -2.8 (95%) | OK |
| their prior | flat in log10, -13 to .1 | Sec. on constraints | same | OK |
| their G_c/G_N | 1/(1+3c2/2) at xi=1, eta=0 | their eq. for G_c | (2-eta)/(3 lambda -1) | OK |
| Wen et al. conversion | c2 = -(2/3) Omega_g | 2609.40176 eqs. (horava_mapping), (lambda_result) | G_N/G_c = 1-Omega_g = 1+(3/2)(lambda-1) | OK, sign and factor |
| Wen headline | (5.4 +- 1.7)e-3, 3.3 sigma | same | Omega_g = -.0081 +- .0025, c_s^2=1 | OK, **but not the khronon case** |
| Wen, c_s^2=1000 | not in the paper | tab:sm_summary | Omega_g = -.0059 +- .0020, 2.9 sigma, i.e. c2 = (3.9 +- 1.3)e-3; the authors say this run is the one that applies to a khronon | **should be added** |
| Wen, PR4+DESI | (4.1 +- 2.1)e-3, 2.0 sigma | same table | -.0062 +- .0031 | OK. It uses HiLLiPoP and LoLLiPoP and no lensing, not CamSpec/2018 EE/lensing |

## 5. BBN
| quantity | value here | source | value in source | ok? |
|---|---|---|---|---|
| Y_p | .2458 +- .0013 | 2601.22239 | same | OK |
| D/H | (2.513 +- .028)e-5 | 2601.22239 | same | OK |
| neutron lifetime | 878.3 s | 2601.22239 | 878.3 +- .4 s | OK |
| G_cosmo in PRyMordial | M_pl -> M_pl sqrt(1+3c2/2), so H^2 -> H^2/g | PRyM_main: H^2 = 8 pi rho/(3 Mpl^2) | | OK |
| size of the shifts | dY_p = -6.6e-4, d(D/H) = -.017e-5 at c2=5e-3 | scaling laws of 2601.22239: G^.363, G^.989 | -6.7e-4, -.018e-5 | OK |
| rounding | 2.523 (NACRE II, c2=0) | own output 2.5235 | 2.523 or 2.524 | OK |
| Y_He in the CMB fits | CLASS table, with Delta N_eff lowered by 43/7 (1-1/g) (`class_aether/source/thermodynamics.c` line 755): .24492 for B, .24524 for massless GR in CMB+DESI | PRyMordial shift for B: -3.4e-4 | | OK, the slower expansion is included. An extra test of this was started and stopped, because it was not needed (not included) |

## 6. Local and gravitational-wave tests
| quantity | value here | source | value in source | ok? |
|---|---|---|---|---|
| alpha1, alpha2 formulae | paper eq. in Sec. 6.4 | 1105.5149 eq. (46), beta = c13 = 0 | alpha1 = -4 alpha; alpha2 = alpha(-lambda+alpha(1+2 lambda))/((2-alpha) lambda) | OK, identical |
| alpha1 limit | 1e-4 | 1403.7377 Table 4 | 1e-4 (LLR); 7e-5 (PSR J1738+0333) | OK |
| alpha2, Sun | 2.4e-7 | 1307.2552 eq. (2) | 2.4e-7, already converted from Nordtvedt's alpha2/2 | OK |
| alpha2-hat, pulsars | 1.6e-9 (95%) | 1307.2552 eq. (15) | same | OK |
| c14 <= 2e-7 | Sec. 2.2 | 1802.04303 eqs. (1.2), (3.23) | uses abs(alpha2) <= 1e-7, not 2.4e-7 | OK, but the two limits in the paper differ; with 2.4e-7 the bound is c14 < 4.8e-7 |
| GW170817 | -6e-15 < c13 < 1.4e-15 | 1710.05834 abstract | -3e-15 < dv/c < 7e-16; c_T^2 = 1/(1-c13) | OK |
| f sigma8 | "do not discriminate" | 2007.08991 (public files), 2411.12021 App. A | first two DESI vectors compared, same | OK (other rows not compared digit by digit) |

## 7. Conventions
| quantity | value here | source | ok? |
|---|---|---|---|
| N_eff 3.044 | N_ur = 3.044 (massless); 2.0308 + one massive state | CLASS explanatory.ini; same number in 2503.14738 and 2609.40176 | OK |
| .06 eV | one massive state, omega_nu = .06/93.14 | 2503.14738 and 2609.40176 use the same | OK |
| T_CMB | 2.7255 K | CLASS default; same in PRyMordial | OK |
| Delta m^2_21, Delta m^2_31 | 7.388e-5, 2.509e-3 eV^2 | JUNO 2609.37895 abstract: 7.388 +- .078, +2.509 +.027 -.025 (NO, with the Daya Bay constraint) | OK; source is not named in the fit paper |

## 8. Bibliography
All 36 arXiv numbers were fetched. Every number, title and first author is right (script not included; its two flags are collaboration names: 1710.05834 and 2411.12021, both fine). Journal data that can be added (Crossref): 1310.5115 PRD 89, 081501 (2014); 2206.07773 JCAP 09 (2022) 039; 2304.05202 ApJ 962, 112 (2024); 2307.07061 EPJC 84, 86 (2024); 2503.14452 JCAP 11 (2025) 062.
