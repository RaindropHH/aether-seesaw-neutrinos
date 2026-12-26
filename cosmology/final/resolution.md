# Resolution of the two referee reports
"Referee" means a separate run of the AI system (Claude), not an independent scientist. The reports themselves were not kept as files; each finding is summarised below. 20 findings: 19 accepted, 1 accepted in part; two referee statements are corrected (R1-4, R2-4). New work here: 141 fits (3471 CLASS runs, no z_reio=0 event), own S8 averaging, own stability bounds, DESI-only fit.
Numbers: `final_numbers.json`. Tables: `tables.txt` (`build.py`, `compose.py`). Fits: `results/`.
Data labels: CMB+DESI = CamSpec NPIPE + 2018 low-l TT, EE + ACT DR6/PR4 lensing + DESI DR2. P-ACT-L+DESI uses SRoll2 EE. Differences below .5 are not interpreted.

## Two new results that change the wording of both reports
1. **B does beat massless + free c2 in one corner.** Plik-lite PR3 + DESI without any lensing likelihood: B 1007.80, massless + c2 1008.96 (B better by 1.2; 1.1 with SRoll2 EE). Second starting points agree (1007.80, 1008.96). There a free A_L reaches 1005.90, so this is the known PR3 lensing anomaly. With any lensing likelihood added, or with CamSpec, the order reverses. "B never fits better" (profiles, referee 1) is therefore wrong as a general sentence.
2. **P-ACT with PR4 lensing is the worst case for B:** +4.0 against massless GR, +5.8 against massless + c2, +.1 against LCDM .06 eV.

## Ranges over likelihood choices (chi2 differences)
| | 16 CMB+DESI choices | 6 P-ACT+DESI choices |
|---|---|---|
| .06 eV - massless | +3.7 to +5.6 | +3.8 to +4.5 |
| massless+c2 - massless | -5.6 to -3.1 | -3.3 to -1.8 |
| B - massless | -6.8 to +1.3 | -2.9 to +4.0 |
| B - (massless+c2) | -1.2 to +4.5 | +.4 to +5.8 |
| B - (.06 eV+c2) | -2.0 to +4.4 | -.6 to +5.4 |
| B - .06 eV | -10.7 to -3.4 | -6.9 to +.1 |

16 = {CamSpec, Plik-lite} x {2018, SRoll2 EE} x {no, PR3, PR4, ACT DR6+PR4 lensing}. 6 = {2018, SRoll2 EE} x {no, PR4, ACT DR6+PR4 lensing}. B - massless is positive in 2 of 16 and 3 of 6. The choices share data; they are not independent tests.

## Referee 1 (numbers)
**R1-1 Sign of B - massless flips within CMB+DESI. ACCEPTED.** SRoll2 EE + PR4 lensing: +1.27 (two starts; referees +1.33, +1.28); with Plik-lite +.42 (below threshold). The full grid gives -6.8 to +1.3, wider than the referee's -4.4 to +1.3. Quote -3.8 only with this range.

**R1-2 mu0^2 limit holds only at delta=.01. ACCEPTED, delta profile done.** 95% (Delta chi2=2.71) limits, CMB+DESI:

| delta | mean m' | mu0^2 (eV^2) |
|---|---|---|
| .001 | 24.3 meV | 1.18 |
| .01 | 25.4 meV | .128 |
| .03 | 27.5 meV | .049 |
| .059 | > 29 meV (2.5 at 29) | > .027 |

The data limit m', nearly independent of delta. "mu0^2 scales as 1/delta" is good to about 30% between .001 and .03. For delta=.01: P-ACT-L+DESI 20.8 meV (.085 eV^2); SRoll2+PR4 lensing 19.4 meV (.074). B has 22.5 meV.

**R1-3 Lensing penalty only holds with DESI. ACCEPTED.** Own averaging over the chains (-2 Delta lnZ; B at the bound minus .06 eV / massless / massless+c2). CMB+DESI: KiDS-Legacy +1.4/+1.3/+.7; HSC+DESI n(z) +2.2/+1.8/+.9; DES Y6 shear NLA +4.8/+3.7/+2.0; DES Y6 3x2pt +8.2/+6.1/+3.4. CMB alone, DES Y6 3x2pt: -1.4/-1.4/0. The referee's -.8 for .06 eV leaves the neutrino mass out of Omega_m. P-ACT-L+DESI: +1.7/+1.6/+1.1 to +9.5/+7.2/+5.0.

**R1-4 "Always worse than massless + c2". ACCEPTED, with a correction.** CMB alone (.42) is a tie, and penalised rankings depend on how B's chosen parameters are counted (block `parameter_counting`). But the referee's own sentence that B never fits better fails for Plik-lite without lensing (above).

**R1-5 "Never preferred" in evidence. ACCEPTED.** Planck 2018 alone: B ahead of massless + c2 by .6 (flat) and .2 (log). With PR3 lensing+JLA+DES Y1 they tie (0.0 flat, -.2 log). In the other 12 combinations with a B run B is behind, by .2 to 3.5 (flat). Correct sentence: "not preferred in CMB+DESI, P-ACT-L+DESI or CMB alone".

**R1-6 Convention and range for the c2 preference. ACCEPTED.** One-sided sigma, massless: 1.8 to 2.4 (16 CMB+DESI choices), 1.3 to 1.8 (6 P-ACT choices), 1.5 (CMB alone), 1.1 (P-ACT-L without DESI). With .06 eV: 2.6 to 3.2 and 2.3 to 2.6. Always quote the Bayes factor with its prior.

**R1-7 Two definitions of S8. ACCEPTED.** Rule: S8 uses the density that sources lensing, omega_cb/h^2 (plus the neutrino mass for .06 eV). Corrected posterior means, free c2, CMB+DESI / P-ACT-L+DESI: B .8374 / .8395 (were .8332 / .8354); massless+c2 .8287 / .8277; .06 eV+c2 .8246 / .8230. B at the bound .8354 / .8378. The free-m_nu row was not recomputed: do not quote its S8.

**R1-8 Rounding +1.8 -> +1.7. ACCEPTED** (1.744).

**R1-9 P-ACT-L c2 is a grid point. ACCEPTED.** Free fit: 819.70 at c2=2.25e-3 (referee 819.73 at 2.18e-3); profile minimum 2.20e-3. c2 - massless = -2.42.

## Referee 2 (physics)
**R2-1 "B is allowed" is too broad. ACCEPTED, profiles completed.** B above its family minimum: 1.57 (CMB+DESI), 3.63 (P-ACT-L+DESI), 4.46 (SRoll2+PR4 lensing). Free-x fits at mu0^2=.03, .05 crossed the stability bound; replaced by fits at the bound and at x=.1 or .25.

**R2-2 Which theory is fitted. ACCEPTED.** Own calculation: khronon bound 2.470e-3 (B), 2.80e-4 (A); vector bound for c1->0 3.485e-3 (B), 3.58e-4 (A); by hand (2/3) n sum(m')/rho_m = 3.49e-3. At the vector bound B is 3.3 (CMB+DESI) and 6.5 (P-ACT-L+DESI) above the family minimum; 95% limits fall to .091 and .061 eV^2. I did not redo the e-fold numbers (46; c1 >~ 3.5e-4); two separate codes agree on them. The paper must say in its first paragraph: khronon, or c1 >~ 3.5e-4.

**R2-3 c2 absorbs known anomalies. ACCEPTED.** chi2(CMB+DESI) - chi2(CMB) - chi2(DESI alone, 10.27): .06 eV 7.8, massless 3.1, A at the bound 2.2, B 1.1, A_L .75, .06 eV+c2 .4, massless+c2 .05. Without lensing data and with Plik-lite, A_L gains 8.7 and c2 5.6. A physical c2 is not ruled out by this; it just cannot be told apart.

**R2-4 .06 eV + c2 as a fourth comparison. ACCEPTED, with a correction.** Real fits: CMB+DESI 10990.90 (B worse by .86), P-ACT-L+DESI 820.15 (B worse by 3.12; the referee had a chain value, 820.47). Not everywhere: B is ahead by 2.0 and 1.8 for Plik-lite without lensing, and P-ACT 2018 EE without lensing gives .6. lnB of B against .06 eV+c2, same prior: -1.7/-1.5 (CMB+DESI, flat/log), -3.3/-3.5 (P-ACT-L+DESI). With c2 free, .06 eV and massless differ by -.1 to +.8 (CMB+DESI).

**R2-5 S8 and Bayes factors. ACCEPTED.** All lnB values reproduced. B at the bound against massless GR, CMB+DESI: +1.80 without lensing surveys; +1.17 KiDS-Legacy, +.92 HSC, +.13 / -.04 DES Y6 shear, -1.25 DES Y6 3x2pt. P-ACT-L+DESI: -.73, then -1.5 to -4.3. S8 tension with DES Y6 3x2pt: .06 eV 1.6, massless 2.2, massless+c2 2.7, B 3.3 sigma. One-dimensional S8 only.

**R2-6 Limit is on m'. ACCEPTED,** see R1-2. mu0^2=.1 with delta=.03 is 10.2 above the minimum; with delta=.001 it is 1.6 above.

**R2-7 c14 -> 0. ACCEPTED** after reading 2508.03106 (abstract, introduction, Sec. 4.1). With only c_theta non-zero, a "half-mode" is unstable at high and strongly coupled at low frequency unless slices have constant mean curvature. Write "c14 finite and small enough not to change C_l". The solitary-pulsar bound (3.2e-9) is conditional; the strong-coupling floor for such c14 was not recomputed.

**R2-8 S empty. ACCEPTED as a stated premise.** Three S species once in equilibrium: Delta N = 3 x (10.75/106.75)^(4/3) = .14, 10% of the shift lost. Referee fits: +.3 (CMB+DESI), +5.4 (P-ACT-L+DESI) against B. Approximate model, not refitted here.

**R2-9 Published limit. ACCEPTED IN PART.** The papers' "mild tension" must go. In our CMB+DESI profile 6.3e-4 lies 3.3 and 1.6e-3 lies 1.3 above the minimum. The proposed "our 95% range .65-5.8e-3" is right only with "massless neutrinos, flat prior on [0,.013]". I did not repeat the EFTCAMB eta test. Neither use that limit against B nor call it wrong.

**R2-10 Paper 2609.40176. ACCEPTED** (table read in the source). Like-for-like entry: CMB-PR4+DESI DR2, Omega_g=-.0062+-.0031, c2=4.1+-2.1e-3, 2.0 sigma. The 3.9e-3 value is CMB-Hillik+BAO with c_s^2=1000. Their ln Z falls from +3.2 to +1.1 with lensing and supernovae. .06 eV throughout.

**R2-11 "c2 fixed at crit" is the most favourable choice. ACCEPTED.** Lead with B against massless+c2 at equal prior: -1.95 / -3.47 (flat), -2.3 / -4.2 (log), CMB+DESI / P-ACT-L+DESI.

## Text that had to change in the papers and notes
Done in version 3 of `theory_final.tex` and version 2 of `gravity_leakage.tex`. The two `results.md` files still have their original text: read them together with this list.
- `theory_final.tex`: Eq. (Lu) and first paragraph: khronon or c1 >~ 3.5e-4. "Stricter limits on the couplings", the limits table (`Cosmological limits on c_2`), the A/B table and the change list: replace the "mild tension" of B with 2005.14705.
- `gravity_leakage.tex`: Sec. "Cosmology and c_2"; the default spin-1 speed 1 (c1=c14) is unstable for B at c2_crit (46 e-folds) and A (13), so those tables need a fast spin-1 mode.
- `fit_posteriors/results.md`: S8 column, +1.7. `fit_profiles/results.md`: items 1, 4, 5 as above.

## Still open
- Non-linear lensing for c2>0 is not calibrated. Halofit/HMcode differences (<=.3) do not measure this error.
- No shear or 3x2pt likelihood with this theory's P(k).
- No evidence that integrates over delta and mu0^2; B's Bayes factors carry no penalty for choosing them.
- delta checked for P-ACT-L+DESI at one m' only (19 meV): +2.3 (delta=.001), +.9 (.059) above the family minimum; same trend as CMB+DESI.
- New fits have one starting point, except B, c2 and .06 eV+c2 in the key cases (agreement <=.02). All use the same CLASS code; no goodness of fit is given, and the 9.8 offset in ACT-lite chi2 is unexplained.
- Causes unknown: the z_reio=0 fault in CLASS and the published c2 limit.
