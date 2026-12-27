# Audit of literature inputs: theory paper (v3.1) and gravity-loop paper (v2)

How it was done: every source below was opened as arXiv e-print (or PDG 2026 / Nature PDF) and the number read in the text or table, not only in the abstract, unless marked "abstract". "ok" = value, sign, confidence level and definition agree with the use in the papers. Scripts and outputs: `scripts/`, outputs of the reruns: `rerun/`. The papers that were read and the bibliography check are not included. The audit was made before the papers were changed, so "to do" remarks describe the older versions.

## 1. What needs action
| # | item | finding | effect |
|---|---|---|---|
| 1 | SM couplings at the top mass, "from memory" (`gravity_leakage/calc_hidden/rge.py`) | values agree with Buttazzo et al. 1307.3536 Sec. 3 and Huang-Zhou 2009.04851 Tables to 0.7% or better | Lambda changes by < 0.3% |
| 2 | Reduced Planck mass 2.4e18 GeV | (8 pi G)^(-1/2) = 2.435e18 GeV (from PDG 2026 M_P = 1.220890e19). `code/rev_*.py` already use 2.435e18; `rev3_bounds.py` and the gravity paper use 2.4e18 | every Lambda, k_sc +1.5%; every loop size -2.9% |
| 3 | IceCube 2022 limit c_tautau < 2e-31 | the paper searched only one NON-NEGATIVE real element at a time (text before Table I). In the reference case the leakage gives c_tautau = v_numu - v_nutau < 0 | the published limit does not formally cover the predicted sign. The recast does (either sign; shifts at delta=0 are 0.251 / 0.245) |
| 4 | alpha_2 bound behind c14 <= 2e-7 | Oost et al. use the rounded bound 1e-7; the solar measurement is 2.4e-7 (Nordtvedt 1987, quoted in 1307.2552 Eq. a2solar), i.e. c14 < 4.8e-7 | conservative; wording only |
| 5 | Yukawa part of the speed RGE, "derived separately" | Anber-Donoghue 1102.0789, general N_f-N_b formula: beta(c_a) ~ 3c_a - c_b - 2c_H, beta(c_H) ~ 6c_H^2 - (c_a^2+4c_a c_b+c_b^2). Linearised: weights 1/3, 2/3 and 1/2, 1/2, with the same normalisation as rge.py | independent published confirmation |
| 6 | Pospelov-Shang / Coates normalisation of M | Coates: action 1/(2 kappa^2), M_p^2 = 1/kappa^2, so M_p = our M. Pospelov-Shang: text G_N = 1/(8 pi M_P^2) (M_P = our M), but their L_EH = M_P^2 sqrt(g) N(R+...) would mean M_P^2 = M^2/2 | ratio of coefficients is 6 or 3, signs opposite either way |
| 7 | JUNO2025 entry has no title | "First measurement of reactor neutrino oscillations at JUNO" | bibliography |

No limit used in a table was found with a wrong value, confidence level or factor (2, 4/3).

## 2. SM inputs: old and new
| | g1 | g2 | g3 | y_t | y_b | y_tau |
|---|---|---|---|---|---|---|
| paper, from memory, 173 GeV | 0.4626 | 0.6478 | 1.1666 | 0.937 | 0.0155 | 0.0100 |
| Buttazzo et al. at PDG 2026 inputs, mu = 172.60 | 0.46285 | 0.64759 | 1.16515 | 0.93303 | (HZ) | (HZ) |
| Huang-Zhou, mu = 173.1 | 0.46288 | 0.64765 | 1.16180 | 0.93120 | 0.01553 | 0.00999 |

PDG 2026: m_t = 172.60(27), m_W = 80.3625(77), alpha_s = 0.1180(9). y_f = sqrt2 m_f/(246 GeV), definition of 2009.04851. The quartic coupling, m_W and m_t enter the running only through these numbers; lambda does not enter at one loop.

Check of one-loop running against the full running tabulated in 2009.04851 (`scripts/osc_sensitivity.out`): y_tau agrees to 0.1% at 1e5 and 1e8 GeV and 0.5% at 1e12; gauge couplings to 0.6%; y_t and y_b are 2-5% high.

| quantity | old | cited inputs, M = 2.4e18 | cited inputs, M = 2.4353e18 |
|---|---|---|---|
| transfer factor nu_mu-nu_tau, k_SF, 1e11 GeV | 6.372e-6 | 6.358e-6 | same |
| its ratio to Int Y_tau^2 dln(mu)/16pi^2 ("0.48") | 0.478 | 0.479 | same |
| v_gamma-v_e: k_VF / k_SF | 0.6408 / 5.53e-3 | 0.6405 / 5.54e-3 | same |
| v_nue-v_e: k_VF / k_SF | 0.0294 / 3.51e-4 | 0.0293 / 3.50e-4 | same |
| misaligned c_tautau, (iii) c2, 1e10 GeV, A | -6.39e-30 | -6.37e-30 | -6.18e-30 |
| same, B | -5.64e-29 | -5.62e-29 | -5.46e-29 |
| same, 1e11 GeV, A / B | -6.91e-28 / -6.10e-27 | -6.89e-28 / -6.08e-27 | -6.69e-28 / -5.91e-27 |

Largest cut-offs in GeV, old -> new (Huang-Zhou inputs and M = 2.4353e18); Buttazzo inputs give the same to 3 digits or within 0.1%:
| case | flavour, recast | flavour, face value | photon-electron | neutrino-electron |
|---|---|---|---|---|
| A (i) | 9.34e11 -> 9.48e11 | 3.58e10 -> 3.63e10 | 1.38e13 -> 1.40e13 | 2.23e13 -> 2.27e13 |
| A (ii) | 5.65e10 -> 5.74e10 | 2.18e9 -> 2.22e9 | 8.09e12 -> 8.21e12 | 1.22e13 -> 1.24e13 |
| A (iii) c2 | 4.78e10 -> 4.85e10 | 1.83e9 -> 1.86e9 | 3.88e11 -> 3.94e11 | 6.75e11 -> 6.85e11 |
| A,B (iii) delta | 8.24e9 -> 8.37e9 | 3.19e8 -> 3.24e8 | 6.39e10 -> 6.48e10 | 1.16e11 -> 1.18e11 |
| A,B (iv) | 3.13e8 -> 3.18e8 | 1.24e7 -> 1.26e7 | 2.19e9 -> 2.22e9 | 4.37e9 -> 4.43e9 |
| B (i) | 1.01e12 -> 1.02e12 | 3.86e10 -> 3.91e10 | 1.38e13 -> 1.40e13 | 2.23e13 -> 2.27e13 |
| B (ii) | 3.25e10 -> 3.30e10 | 1.26e9 -> 1.28e9 | 5.58e12 -> 5.66e12 | 8.17e12 -> 8.29e12 |
| B (iii) c2 | 1.64e10 -> 1.66e10 | 6.31e8 -> 6.41e8 | 1.29e11 -> 1.31e11 | 2.31e11 -> 2.34e11 |

c13 condition (khronon / c1min / c1=c2): A (i) 2.36e12, 9.20e11, 6.56e11 -> 2.40e12, 9.33e11, 6.66e11; A (ii+) 6.61e11, 6.12e11, 1.85e11 -> 6.71e11, 6.21e11, 1.87e11; B (i) 2.02e12, 6.80e11, 5.62e11 -> 2.05e12, 6.90e11, 5.70e11; B (ii+) 3.84e11, 2.61e11, 1.07e11 -> 3.90e11, 2.64e11, 1.09e11. All other lines: `scripts/compare_rerun.out`. The rerun with the old inputs reproduces `fast_mode/tables_fm.out` line by line. The delta-mu0^2 map (`grid_fm.py`) was not rerun; it scales in the same way.

## 3. Limits and measured numbers used in a calculation or a table
| quantity | where used | value in paper | source | value in source | ok? |
|---|---|---|---|---|---|
| Re, Im c_mutau (d=4) | theory Sec. IceCube, table of delta; gravity Table lim | < 2.7e-28 (90%), 3.9e-28 (99%) | IceCube 1709.03434 Table 1; H = m^2/2E - E c^(4) | same; diagonal elements zero; 400 GeV-18 TeV | ok, no factor 4/3 |
| c_tautau (d=4) | theory, gravity Table lim, c_crit | < 2e-31, BF > 10 | IceCube 2111.04654 Table I | same; one non-negative real element at a time; any nu_e/nu_mu source; normal ordering | value ok, sign caveat (item 3) |
| m_nu^2, m_nu | theory tests | -0.14 +0.13 -0.15 eV^2 | KATRIN 2406.13516 | same; m < 0.45 eV (90%) | ok |
| Project 8 goal | theory predictions | 40 meV | 2203.07349 | m_beta <= 40 meV at 90% | ok |
| sum m_nu,eff | theory cosmology | -0.101 +0.047 -0.056 eV, 3.0 sigma | DESI 2503.14744 | same, 68%; tension from the posterior; 2.7-4.0 sigma with other metrics | ok |
| Feldman-Cousins; Bayesian; w0wa | theory | 0.053; 0.0642; 0.163 eV | 2503.14744 Eq. fc_lcdm, baseline Eq., parameter table | same, all 95% | ok |
| free curvature | theory | -0.011 +0.052 -0.050, 1.2 sigma | Pulido 2603.13208 parameter table | same; 1.17 sigma against 0.06 eV (text and table); Lambda-CDM with their data: 2.59 sigma | ok |
| evolving dark energy | theory | +0.098 +0.016 -0.037, 2.7 sigma | Du 2507.16589 | same (w0waCDM + sum m + N_eff) | ok; N_eff was also free |
| c2 preference | theory | 3.3 sigma, 0.06 eV neutrinos | Wen 2609.40176 | G_c/G_N = 0.9920(25), 3.3 sigma, with ACT+SPT | ok |
| DESI DR2 BAO and CMB prior | rev_cosmo.py | typed numbers | 2503.14738 Table IV, Eqs. (A1)-(A2) | all 7 redshifts, correlations, mean and covariance identical | ok |
| 100 theta* = 1.0411 "from memory" | rev_cosmo.py | 1.0411 | Planck 1807.06209 parameter tables | 1.04110(31) | ok, can be cited |
| sin2 th12, dm21, dm31 | core.py | 0.3036, 7.388e-5, 2.509e-3 | JUNO 2609.37895 | 0.3036(64), 7.388(78)e-5, 2.509e-3 | ok |
| draft values | theory_checks.py | 0.3092, 7.50e-5 "from memory" | JUNO 2511.14593 | 0.3092(87), 7.50(12)e-5 | ok |
| sin2 th13, th23, dCP | core.py | 0.0217, 0.51, 1.2 pi "representative" | NuFIT 6.0 2410.05380 Table (NO) | with SK 0.02215, 0.470, 212 deg; without SK 0.02195, 0.561, 177 deg | inside 3 sigma; c_mutau/delta changes by < 0.3%, delta_max 0.059 unchanged |
| Daya Bay best fit, baselines | data_fits.py | 0.0851, 2.466e-3; Table I | 2211.14988; 1610.04802 Table I | same; all 8 x 6 baselines identical (reactor powers not compared) | ok |
| KamLAND best fit | data_fits.py | tan2 0.436, sin2 th13 0.0315, 7.48e-5 | 1009.4771 | paper text 0.436, 0.032, 7.49e-5; the released map has its minimum at 0.436, 0.0315, 7.48e-5 | ok (map minimum) |
| SK+SNO quadratic fit | data_fits.py | c0,c1,c2, errors, correlations | 2312.12907 Table VIII | identical | ok |
| Borexino P_ee | data_fits.py | 0.57(9), 0.53(5), 0.43(11) | Nature 562, 505 (2018), text | same, 0.267 / 0.862 / 1.44 MeV | ok |
| T2K, NOvA best fits | figures.py | 0.561, 2.494e-3, -1.97; 0.57, 2.41e-3, 0.82 pi | 2303.03222, 2108.08219 result tables | same | ok |
| PREM "from memory" | core.py | density polynomials | Gandhi et al. hep-ph/9512364 Eq. PREM | identical; the 3 km ocean layer is replaced by rock | ok, can be cited |
| pair emission | theory | (1/14) G_F^2 E^5 delta^3/192 pi^3 | Cohen-Glashow 1109.6562 | k' = 1/14, delta = v^2-1 | ok (delta_v = 2 delta used) |
| relic capture | theory | 8 / 4 per yr in 100 g | Long 1405.7654 | 8.12 (Majorana), 4.06 (Dirac) | ok |
| SK exponent | theory | -0.9 +- 0.4, 90% | Fogli hep-ph/9904248 | same | ok |
| SN1987A survival | theory | at least half | Nunokawa hep-ph/9702372, text at Fig. 6 | "If we assume ... at least 50%" | ok; it is an assumption there, not an argument |
| photon faster than electron | gravity | < 6e-21, 98% | Duenkel 2106.01012 | same; SIBYLL 2.3d; kappa - (4/3)c00 | ok |
| electron faster than photon | gravity | < 3e-20, 98% | Duenkel 2303.05849 | same; 6e-20 for an arbitrary isotope mix | ok |
| v_nu - v_e | gravity | 9e-22; weak end 2.9e-21; 1 Mpc 2.1e-22 | KM3NeT 2502.12070 | c^2-1 = 1.8 +3.9 -1.7 e-21; 4.2e-22 | ok, halved correctly |
| v_nu - v_e | gravity | 5.2e-21, no C.L. | Stecker-Scully 1404.7025 | same | ok |
| c13 | gravity | -6e-15 to 1.4e-15 | 1710.05834 Eq. 1 | -3e-15 to 7e-16; delay 0-10 s, 26 Mpc | ok, factor 2 correct |
| c14 | both | <= 2e-7; c2 <~ 0.095 | Oost 1802.04303 Eq. (3.23); second reading 2104.04596 Sec. 2 | same; alpha_1 = -4c14 | ok, conservative (item 4) |
| c14, neutron stars with sensitivities | limits.csv only | 6e-6 | 2104.04596: alpha_1 > -2.4e-5 (95%) | same; cuts the upper part of region (ii) | ok, weaker than 2e-7 |
| pulsar alpha_2 | gravity | < 1.6e-9, 95% | Shao 1307.2552 | same, strong-field quantity | ok |
| c2, cosmology | both | 6.3e-4; 1.6e-3 (95%) | Frusciante-Benetti 2005.14705 tables | log10 < -3.2; < -2.8; -3.1 with JLA; log-flat prior | ok |
| lambda-1 < 10^-4.1 | gravity | same | 1508.01787, Eq. PPNLambda | 99.7%, alpha_1 < 3e-4, alpha_2 < 7e-7 | ok |
| gauge minus fermion | gravity | < 1.4e-23 | Gagnon-Moore hep-ph/0404196 | -1.6e-23 to 1.4e-23, single proton | ok |
| graviton slower | gravity | c13 > -4e-15 | Moore-Nelson hep-ph/0106220 | c - c_g < 2e-15, 10 kpc | ok |
| gauge RGE | gravity | all coefficients | Giudice et al. 1003.2364 | identical | ok |
| Yukawa RGE | gravity | 1/3, 2/3 | 1102.0789 | see item 5 | ok |
| spin-2,1,0 speeds | gravity | 1/(1-c13), c1/c14, ... | JM2004 gr-qc/0402005 Table 1 | same | ok |
| quadratic terms | gravity | -1/24pi^2, +1/4pi^2 | 1010.5249 final formula; 1805.10299 | same | ok (item 6) |
| v = 174 GeV | core.py | 174.0 | G_F, PDG 2026 | 174.10 | 0.1% |
| refraction papers | theory Sec. rejected | >4 sigma; 9-54%; 1e-16 eV; BBN | 2503.08439, 2608.06460, 2611.26549, 2509.22867, 2605.03477 | abstracts agree | ok |

Rows of `limits/limits.csv` that no table or calculation uses: the numbers of 1306.6095, 2204.02956, 2208.11420, 1303.6709, 1710.02507, 0809.3217, hep-ph/9812418, 0811.2230, 1702.03171 (up quark), 1705.07796, 1404.3185 and hep-ph/0609150 were found by text search only. Not confirmed there: 1612.07390, 1610.08188, 1106.0738, 2206.00570, 1608.02592, 2310.10100 (conversions derived by the papers' scripts from tabulated coefficients) and the two values attributed to 2112.06773.

## 4. Bibliography
All arXiv numbers, titles and named authors of both papers match the arXiv listings (automatic check, not included; "???" there only marks "et al." or collaboration entries whose authors are not all named). Borexino2018 has no arXiv number; journal, volume and page were confirmed by a search and the PDF.

Content now read, note can be updated: Barger2007, Barger2011, Cohen2011, Craig2024 (negative sums as enhanced clustering), Solomon2014 (scalar-aether coupling makes spin-0 and spin-1 modes grow; abstract), LiMota2008 (anisotropic stress sources the aether; abstract), Long2014 (rates), DESI2025, Pulido2026, Du2025, Fogli1999, JUNO2026, Project8, KATRIN2025, Oost2018, Shao2013, Frusciante2021, Pospelov2010.
Abstract read for: Klinkhamer2012, Dvali2016, Pas2005, Grossman2005, Carmona2000 (abstract and one passage), Marfatia2011, Aeikens2016, Doring2018, Hollenberg2009, Barenboim2019, Withers2009 and the refraction papers.
Left as they are (historical, only title and authors checked): KM2004a, KM2004b, Katori2006, Klinkhamer2005, Coleman1999, Fardon2004, Choi2019, Adams2006.
