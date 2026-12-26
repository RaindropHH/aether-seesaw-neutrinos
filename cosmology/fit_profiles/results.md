# Profile likelihoods: massless neutrinos, c2, benchmarks A and B
chi2 = -2 ln L + calibration priors (smooth low-l EE), from a real CLASS run at the final point. PREC fit, HMcode 2015 unless stated. Every fit is in `results/*.json`; everything is also in `results.json`. Differences below ~.5 are not interpreted.

## Result
Primary data, CMB+DESI (Planck low-l + CamSpec NPIPE + ACT DR6/PR4 lensing + DESI DR2):

| model | parameters beyond the 6 | chi2 | vs .06 eV | vs massless | vs massless+c2 |
|---|---|---|---|---|---|
| LCDM .06 eV | 0 | 11001.16 | 0 | +5.60 | +10.83 |
| GR massless | 0 | 10995.56 | -5.60 | 0 | +5.23 |
| massless + c2 (3.2e-3) | 1 | 10990.33 | -10.83 | -5.23 | 0 |
| B, c2 at the stability bound (2.47e-3) | 0 fitted; mu0^2, delta, c2 chosen | 10991.76 | -9.41 | -3.80 | +1.43 |
| B, c2 twice the bound | same | 10998.04 | -3.12 | +2.48 | +7.71 |
| A at the bound (2.8e-4) | same | 10994.04 | -7.12 | -1.52 | +3.71 |
| A, best c2 (3.0e-3) | 1 | 10990.26 | -10.91 | -5.30 | -.07 |
| .06 eV + c2 (4.5e-3) | 1 | 10990.90 | -10.26 | -4.66 | +.57 |
| massless + A_L (1.06) | 1 | 10991.84 | -9.33 | -3.72 | +1.51 |

1. **The seesaw neutrinos gain nothing.** At equal c2=2.5e-3 plain massless neutrinos reach -4.99 and B reaches -3.80. The relics of B cost 1.2, and B is 1.4 worse than the best c2. A differs from massless+c2 by <=.6 at every common c2.
2. **Of B's -9.4 against .06 eV, -5.6 is masslessness and -3.8 is c2 plus relics.** Any massless-neutrino theory gets the first part.
3. **c2 is mildly preferred, not detected.** -5.2 for one parameter with a physical edge at 0 (about 2.3 sigma, local). It falls to -2.2 for CMB alone and -2.4 for P-ACT-L+DESI. The other CMB+DESI variants give -4.1 to -5.3.
4. **B against massless GR changes sign with the data**: -3.8 (CMB+DESI), -1.8 (CMB), -2.0 (+DES-Dovekie), -2.5 (+Pantheon+), +1.1 (P-ACT-L+DESI). It is never better than massless+c2.
5. **mu0^2 is only bounded from above.** Profile over mu0^2 and stable c2: minimum -5.37 at mu0^2=.01, flat (within .3) from 0 to .05. Delta chi2=1, 2.71, 4 at mu0^2 = .081, .129, .155 eV^2. B (.1) is 1.6 above the minimum. For mu0^2>=.1 the best stable c2 is the bound itself.
6. **c2 removes the preference for massless neutrinos.** With c2 free, .06 eV is only .6 worse than massless (5.6 without c2).

c2 ranges at Delta chi2=1 (=4), massless neutrinos, units 1e-3: CMB+DESI 1.79-4.54 (.38-5.91); CMB 1.02-5.28 (<7.36); P-ACT-L+DESI .79-3.62 (<5.03); +Dovekie 1.50-4.25 (.13-5.62); +Pantheon+ 1.59-4.28 (.22-5.64). Four real fits at the interpolated CMB+DESI crossings gave 1.01, 1.01, 3.98, 4.00. The published limit c2<1.6e-3 (other data and priors) lies 1.3 above the CMB+DESI minimum. I did not trace the difference.

## What drives c2, and where B gains or loses
- **c2 against massless, CMB+DESI (-5.23):** CamSpec -2.60, DESI -1.02, low-l EE -.68, calibration prior -.55, lensing -.46, low-l TT +.07. No single likelihood drives it: without the lensing likelihood it is still -4.1, without low-l TT -5.3, with Plik-lite -5.1. DESI matters most: without it -2.2.
- **Overlap with lensing excess:** c2 raises C_L^phiphi by ~3% and lowers tau from .056 to .050. A free A_L does much the same: -3.72 alone. c2 on top of A_L adds -1.86; A_L on top of c2 adds only -.35. So c2 largely absorbs the known lensing/low-tau preference. The 1.5 it has beyond A_L is mostly CamSpec (-1.6). An A_L that acts only on the peak smoothing gives -1.2, so smoothing alone is not the reason.
- **B against massless (-3.80):** CamSpec -2.39, DESI -.69, low-l EE -.34, calibration -.29, lensing -.12.
- **B against massless+c2 (+1.43):** spread over low-l EE +.34, lensing +.34, DESI +.32, calibration +.26, CamSpec +.20. B has more lensing (C_L^phiphi +6% against LCDM .06 eV at L=50-400, c2 alone +4%) and needs tau=.046.
- **B depends on low tau.** With SRoll2 low-l EE (higher tau) B gains only -1.75 instead of -3.80; c2 alone keeps -4.35.
- **P-ACT-L+DESI, B against massless (+1.14):** lensing +1.25, calibration +.94, Planck cut +.44, DESI +.38, low-l EE -.21, ACT -1.69. This combination uses SRoll2. With the 2018 low-l EE B is at -.91, without the lensing likelihood -1.84. The sign therefore depends on the low-l EE likelihood and on the lensing data.
- **Non-linear model:** Halofit and HMcode 2020 shift the differences by <=.3 (B-massless -3.51, -3.58; c2 -5.04, -5.06; P-ACT-L: B +1.36, +1.40). No conclusion changes.

## Reliability
- **Convergence:** three starting points 2-3 sigma apart agree to .04 (table at the end). The chi2 has a jitter of ~.05 between neighbouring points in models with c2.
- **CLASS fault found.** At isolated points CLASS returns z_reio=0 (no reionisation, chi2 off by 1e4) **without an error**. A 1e-12 relative change of c2 cures it. Rate: 1 in 1500 random points with class_aether, 0 in 1500 with class_ref (too few to tell them apart). The bisection loop in `thermodynamics.c` is skipped; it is upstream code, and I suspect a NaN but did not confirm it. It spoiled one fit (PR4 lensing, massless+free c2: 10991.90, kept in `results_bad/`, correct value 10979.09). `proflib.theory` now detects it and retries. An audit of the 725 stencil points of the 55 one-iteration fits made before the guard found no other case (`audit.py`). **Any chain or fit using class_aether needs the check z_reio>0.**
- **Stopping rule changed:** from the 33rd fit on, a fit also stops after a step below .6 h. In the earlier fits the repeated stencil changed chi2 by <=.003 in that case.
- B at x=3 (+31.1) has tau at my lower fitting limit .012, so +31.1 is an upper limit on its Delta chi2.
- Free-x fit at mu0^2=.05 ran into the stability bound; x=1e-4, .1, .25 were fitted instead (flat within .05).

## Not done
- No posterior or evidence. No mu0^2 or A profile (beyond A at its bound) for data other than CMB+DESI. delta fixed at .01 throughout.
- P-ACT-L with supernovae; .06 eV for P-ACT-L with other non-linear models, low-l EE 2018 or no lensing. c2 for P-ACT-L is a grid of 6 points, not a free fit.
- The non-linear boost for c2>0 is not calibrated; Halofit/HMcode differences do not test that.

Figures (pdf+png): `fig_c2_profile`, `fig_c2_profile_data`, `fig_mu0sq_profile`, `fig_residuals`.
Rerun: `run.py <nproc> <threads> <regex>` (skips finished fits), then `residuals.py`, `make_results.py`, `figures.py`.

# Tables

### Main table (B at x=1e-4)

| data | chi2 .06 eV | chi2 massless | chi2 massless+c2 | its c2 /1e-3 | chi2 B at bound | .06-massless | c2-massless | B-massless | B-(c2) | B-.06 eV |
|---|---|---|---|---|---|---|---|---|---|---|
| CMB+DESI | 11001.16 | 10995.56 | 10990.33 | 3.20 | 10991.76 | +5.60 | -5.23 | -3.80 | +1.43 | -9.41 |
| CMB alone | 10983.12 | 10982.22 | 10980.01 | 3.00 | 10980.43 | +0.90 | -2.21 | -1.79 | +0.42 | -2.69 |
| P-ACT-L+DESI | 826.29 | 822.13 | 819.75 | 2.50 | 823.27 | +4.16 | -2.38 | +1.14 | +3.52 | -3.02 |
| CMB+DESI+DES-Dovekie | 12635.70 | 12630.85 | 12626.43 | 2.88 | 12628.84 | +4.85 | -4.42 | -2.01 | +2.41 | -6.86 |
| CMB+DESI+Pantheon+ | 12406.51 | 12401.49 | 12396.85 | 3.13 | 12399.01 | +5.03 | -4.64 | -2.48 | +2.16 | -7.51 |

### Which data (B at x=1e-4)

| data | chi2 .06 eV | chi2 massless | chi2 massless+c2 | its c2 /1e-3 | chi2 B at bound | .06-massless | c2-massless | B-massless | B-(c2) | B-.06 eV |
|---|---|---|---|---|---|---|---|---|---|---|
| baseline | 11001.16 | 10995.56 | 10990.33 | 3.20 | 10991.76 | +5.60 | -5.23 | -3.80 | +1.43 | -9.41 |
| no lensing likelihood | 10978.46 | 10974.59 | 10970.51 | 3.23 | 10971.11 | +3.87 | -4.08 | -3.48 | +0.60 | -7.35 |
| Planck PR4 lensing instead of ACT DR6+PR4 | 10988.39 | 10983.29 | 10979.09 | 2.72 | 10981.88 | +5.10 | -4.20 | -1.41 | +2.79 | -6.51 |
| no low-l TT | 10978.26 | 10972.43 | 10967.12 | 3.19 | 10968.59 | +5.83 | -5.31 | -3.83 | +1.48 | -9.67 |
| SRoll2 low-l EE instead of 2018 | 10994.06 | 10988.88 | 10984.52 | 2.84 | 10987.12 | +5.18 | -4.35 | -1.75 | +2.60 | -6.94 |
| Plik-lite PR3 instead of CamSpec NPIPE | 1039.57 | 1034.60 | 1029.47 | 3.47 | 1030.18 | +4.97 | -5.13 | -4.42 | +0.71 | -9.39 |
| no DESI | 10983.12 | 10982.22 | 10980.01 | 3.00 | 10980.43 | +0.90 | -2.21 | -1.79 | +0.42 | -2.69 |
| P-ACT-L+DESI (SRoll2 EE) | 826.29 | 822.13 | 819.75 | 2.50 | 823.27 | +4.16 | -2.38 | +1.14 | +3.52 | -3.02 |
| P-ACT-L+DESI with 2018 low-l EE | - | 828.81 | 825.73 | 2.50 | 827.90 | - | -3.08 | -0.91 | +2.17 | - |
| P-ACT+DESI, no lensing likelihood | - | 802.43 | 799.63 | 2.50 | 800.59 | - | -2.80 | -1.84 | +0.96 | - |

### Non-linear model

| data | chi2 .06 eV | chi2 massless | chi2 massless+c2 | its c2 /1e-3 | chi2 B at bound | .06-massless | c2-massless | B-massless | B-(c2) | B-.06 eV |
|---|---|---|---|---|---|---|---|---|---|---|
| CMB+DESI, HMcode 2015 | 11001.16 | 10995.56 | 10990.33 | 3.20 | 10991.76 | +5.60 | -5.23 | -3.80 | +1.43 | -9.41 |
| CMB+DESI, Halofit | 11000.76 | 10995.34 | 10990.29 | 3.06 | 10991.82 | +5.42 | -5.04 | -3.51 | +1.53 | -8.94 |
| CMB+DESI, HMcode 2020 | 11000.86 | 10995.32 | 10990.26 | 3.24 | 10991.74 | +5.55 | -5.06 | -3.58 | +1.48 | -9.12 |
| P-ACT-L+DESI, HMcode 2015 | 826.29 | 822.13 | 819.75 | 2.50 | 823.27 | +4.16 | -2.38 | +1.14 | +3.52 | -3.02 |
| P-ACT-L+DESI, Halofit | - | 822.07 | 819.78 | 2.50 | 823.43 | - | -2.29 | +1.36 | +3.65 | - |
| P-ACT-L+DESI, HMcode 2020 | - | 821.87 | 819.61 | 2.50 | 823.27 | - | -2.26 | +1.40 | +3.66 | - |

### c2 profile (spline through real fits)

| profile | c2 min /1e-3 | chi2 min | Dchi2=1 | Dchi2=2.71 | Dchi2=4 | chi2(lowest c2)-min |
|---|---|---|---|---|---|---|
| CMB+desi, c2 | 3.17 | 10990.34 | 1.79 .. 4.54 | 0.88 .. 5.43 | 0.38 .. 5.91 | 5.22 at 0.00 |
| CMB, c2 | 3.10 | 10980.01 | 1.02 .. 5.28 | - .. 6.63 | - .. 7.36 | 2.21 at 0.00 |
| P-ACT-L+desi, c2 | 2.20 | 819.70 | 0.79 .. 3.62 | - .. 4.54 | - .. 5.03 | 2.43 at 0.00 |
| CMB+desi+desdovekie, c2 | 2.87 | 12626.46 | 1.50 .. 4.25 | 0.61 .. 5.14 | 0.13 .. 5.62 | 4.39 at 0.00 |
| CMB+desi+pantheonplus, c2 | 2.95 | 12396.82 | 1.59 .. 4.28 | 0.71 .. 5.15 | 0.22 .. 5.64 | 4.66 at 0.00 |
| CMB+desi, A | 3.02 | 10990.26 | 1.58 .. 4.33 | 0.68 .. - | - .. - | 3.78 at 0.28 |
| CMB+desi, m06+c2 | 4.44 | 10990.90 | 3.07 .. 5.82 | 2.17 .. 6.71 | 1.67 .. - | 10.27 at 0.00 |

### All c2 / x points, chi2 minus GR massless

| data | model | point: Dchi2 |
|---|---|---|
| CMB+DESI | c2 | 0.39: -1.24; 0.50: -1.54; 1.00: -2.81; 1.50: -3.79; 1.78: -4.21; 2.00: -4.50; 2.50: -4.99; 3.00: -5.21; 3.38: -5.20; 3.50: -5.17; 4.00: -4.86; 4.55: -4.21; 5.00: -3.44; 5.91: -1.22; 6.00: -0.96; 7.00: +2.57; 8.50: +9.81; 10.00: +19.29 |
| CMB+DESI | B | 2.47: -3.80; 2.72: -3.50; 3.09: -2.88; 3.46: -2.09; 4.95: +2.48; 7.44: +15.19; 9.93: +31.12; 9.93: +31.12 |
| CMB+DESI | A | 0.28: -1.52; 0.50: -2.13; 1.00: -3.30; 1.50: -4.19; 2.00: -4.85; 2.50: -5.17; 3.00: -5.30; 3.09: -5.28; 4.00: -4.74; 5.00: -3.11 |
| CMB+DESI | m06+c2 | 1.00: +1.52; 2.00: -1.55; 3.00: -3.57; 4.00: -4.56; 4.55: -4.66; 5.50: -4.07; 7.00: -1.20 |
| CMB alone | c2 | 1.00: -1.19; 2.00: -1.92; 2.64: -2.15; 3.00: -2.21; 4.00: -2.03; 5.00: -1.46; 7.00: +1.12; 10.00: +8.25 |
| CMB alone | B | 2.48: -1.79; 2.73: -1.77; 3.11: -1.69; 3.49: -1.53; 5.01: -0.09 |
| P-ACT-L+DESI | c2 | 0.50: -0.98; 1.00: -1.70; 1.50: -2.18; 2.50: -2.38; 4.00: -0.82; 6.00: +4.81 |
| P-ACT-L+DESI | B | 2.47: +1.14; 3.09: +2.77; 4.95: +10.14 |
| P-ACT-L+DESI | A | 0.28: -1.01 |
| CMB+DESI+DES-Dovekie | c2 | 1.00: -2.53; 2.88: -4.42; 4.00: -3.72; 5.00: -2.01; 6.50: +2.70 |
| CMB+DESI+DES-Dovekie | B | 2.47: -2.01; 3.08: -0.88; 4.94: +5.08 |
| CMB+DESI+Pantheon+ | c2 | 1.00: -2.61; 3.13: -4.64; 4.00: -4.04; 5.00: -2.31; 6.50: +2.17 |
| CMB+DESI+Pantheon+ | B | 2.47: -2.48; 3.09: -1.41; 4.94: +4.40 |

### mu0^2 profile, CMB+DESI

| mu0^2 eV^2 | c2 at bound /1e-3 | chi2 | - massless | best c2 /1e-3 | its x | chi2 | - massless |
|---|---|---|---|---|---|---|---|
| 0 | 0.28 | 10994.04 | -1.52 | 3.00 | 9.68 | 10990.26 | -5.30 |
| 0.003 | 0.57 | 10992.72 | -2.84 | 2.60 | 3.58 | 10990.22 | -5.34 |
| 0.01 | 0.89 | 10991.64 | -3.92 | 2.60 | 1.91 | 10990.19 | -5.37 |
| 0.03 | 1.44 | 10990.59 | -4.97 | 2.27 | 0.577 | 10990.31 | -5.25 |
| 0.05 | 1.81 | 10990.50 | -5.06 | 1.99 | 0.1 | 10990.50 | -5.06 |
| 0.1 | 2.47 | 10991.76 | -3.80 | 2.47 | 0.0001 | 10991.76 | -3.80 |
| 0.2 | 3.37 | 10996.53 | +0.97 | 3.37 | 0.0001 | 10996.53 | +0.97 |
| 0.4 | 4.55 | 11008.52 | +12.96 | 4.55 | 0.0001 | 11008.52 | +12.96 |

### chi2 split, CMB+DESI

| model | cosmo. params | c2 /1e-3 | lowTT | lowEE | camspec | actlens | desi | calib prior | total | - massless | tau | lnAs | H0 | Om | sigma8 | A_L |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| LCDM .06 eV | 6 | 0.00 | 22.72 | 397.07 | 10546.01 | 21.03 | 12.96 | 1.38 | 11001.16 | +5.60 | 0.0590 | 3.051 | 68.12 | 0.3031 | 0.8070 | - |
| GR massless | 6 | 0.00 | 22.97 | 396.35 | 10543.95 | 20.27 | 11.30 | 0.73 | 10995.56 | +0.00 | 0.0561 | 3.044 | 68.43 | 0.3001 | 0.8191 | - |
| massless+c2 best | 7 | 3.20 | 23.03 | 395.66 | 10541.35 | 19.81 | 10.29 | 0.18 | 10990.33 | -5.23 | 0.0502 | 3.029 | 68.52 | 0.2968 | 0.8311 | - |
| B x=1e-4 | 6 | 2.47 | 23.00 | 396.01 | 10541.55 | 20.15 | 10.61 | 0.44 | 10991.76 | -3.80 | 0.0459 | 3.018 | 68.79 | 0.2941 | 0.8400 | - |
| B x=1 | 6 | 4.95 | 23.05 | 397.35 | 10543.55 | 21.00 | 12.04 | 1.05 | 10998.04 | +2.48 | 0.0401 | 3.004 | 68.86 | 0.2916 | 0.8487 | - |
| A x=1e-4 | 6 | 0.28 | 22.97 | 396.08 | 10543.28 | 20.14 | 11.03 | 0.54 | 10994.04 | -1.52 | 0.0548 | 3.041 | 68.47 | 0.2995 | 0.8212 | - |
| A best c2 | 7 | 3.00 | 23.02 | 395.66 | 10541.29 | 19.81 | 10.29 | 0.19 | 10990.26 | -5.30 | 0.0501 | 3.029 | 68.56 | 0.2966 | 0.8317 | - |
| .06 eV + c2 | 7 | 4.55 | 22.80 | 395.65 | 10542.26 | 19.67 | 10.33 | 0.19 | 10990.90 | -4.66 | 0.0509 | 3.029 | 68.27 | 0.2984 | 0.8239 | - |
| massless + A_L | 7 | 0.00 | 22.52 | 395.74 | 10542.97 | 19.75 | 10.49 | 0.37 | 10991.84 | -3.72 | 0.0489 | 3.024 | 68.63 | 0.2975 | 0.8093 | 1.062 |
| massless + A_L (smoothing only) | 7 | 0.00 | 22.81 | 396.08 | 10542.42 | 20.85 | 11.08 | 1.15 | 10994.38 | -1.18 | 0.0549 | 3.043 | 68.50 | 0.2994 | 0.8183 | 1.049 |
| .06 eV + A_L | 7 | 0.00 | 22.10 | 395.73 | 10544.54 | 19.61 | 10.86 | 0.39 | 10993.22 | -2.34 | 0.0494 | 3.023 | 68.43 | 0.2991 | 0.7937 | 1.090 |
| c2 + A_L | 8 | 2.55 | 22.83 | 395.70 | 10541.11 | 19.80 | 10.29 | 0.25 | 10989.98 | -5.58 | 0.0489 | 3.024 | 68.59 | 0.2963 | 0.8249 | 1.024 |
| B x=1e-4 + A_L | 7 | 2.47 | 23.14 | 395.76 | 10541.74 | 19.95 | 10.43 | 0.21 | 10991.24 | -4.32 | 0.0478 | 3.024 | 68.72 | 0.2949 | 0.8429 | 0.982 |

### chi2 split, CMB alone

| model | cosmo. params | c2 /1e-3 | lowTT | lowEE | camspec | actlens | calib prior | total | - massless | tau | lnAs | H0 | Om | sigma8 | A_L |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| LCDM .06 eV | 6 | 0.00 | 23.72 | 395.89 | 10542.95 | 20.07 | 0.49 | 10983.12 | +0.90 | 0.0524 | 3.040 | 67.06 | 0.3178 | 0.8092 | - |
| GR massless | 6 | 0.00 | 23.63 | 395.76 | 10542.44 | 20.06 | 0.34 | 10982.22 | +0.00 | 0.0512 | 3.036 | 67.72 | 0.3095 | 0.8199 | - |
| massless+c2 best | 7 | 3.00 | 23.08 | 395.67 | 10541.25 | 19.83 | 0.18 | 10980.01 | -2.21 | 0.0499 | 3.028 | 68.45 | 0.2978 | 0.8302 | - |
| B x=1e-4 | 6 | 2.48 | 22.68 | 395.77 | 10541.86 | 19.86 | 0.26 | 10980.43 | -1.79 | 0.0481 | 3.022 | 69.17 | 0.2892 | 0.8393 | - |
| B x=1 | 6 | 5.01 | 22.29 | 395.93 | 10543.49 | 20.01 | 0.41 | 10982.13 | -0.09 | 0.0468 | 3.016 | 69.78 | 0.2802 | 0.8480 | - |

### chi2 split, P-ACT-L+DESI

| model | cosmo. params | c2 /1e-3 | lowTT | lowEEsroll2 | planckcut | actlite | actlens | desi | calib prior | total | - massless | tau | lnAs | H0 | Om | sigma8 | A_L |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| LCDM .06 eV | 6 | 0.00 | 21.87 | 391.26 | 221.03 | 159.81 | 19.78 | 11.88 | 0.67 | 826.29 | +4.16 | 0.0634 | 3.061 | 68.40 | 0.3006 | 0.8109 | - |
| GR massless | 6 | 0.00 | 22.10 | 390.51 | 220.71 | 158.18 | 19.70 | 10.79 | 0.15 | 822.13 | +0.00 | 0.0605 | 3.054 | 68.70 | 0.2977 | 0.8230 | - |
| massless+c2 best | 7 | 2.50 | 22.13 | 390.06 | 220.54 | 156.77 | 19.86 | 10.34 | 0.05 | 819.75 | -2.38 | 0.0572 | 3.043 | 68.77 | 0.2952 | 0.8329 | - |
| B x=1e-4 | 6 | 2.47 | 22.13 | 390.30 | 221.15 | 156.49 | 20.95 | 11.17 | 1.09 | 823.27 | +1.14 | 0.0537 | 3.032 | 69.08 | 0.2916 | 0.8457 | - |
| B x=1 | 6 | 4.95 | 22.21 | 391.05 | 223.34 | 157.26 | 22.44 | 13.11 | 2.86 | 832.27 | +10.14 | 0.0509 | 3.022 | 69.16 | 0.2890 | 0.8560 | - |
| A x=1e-4 | 6 | 0.28 | 22.10 | 390.35 | 220.57 | 157.75 | 19.69 | 10.59 | 0.06 | 821.12 | -1.01 | 0.0597 | 3.051 | 68.74 | 0.2971 | 0.8254 | - |
| massless + A_L | 7 | 0.00 | 21.85 | 390.16 | 220.54 | 156.53 | 19.91 | 10.40 | 0.18 | 819.56 | -2.56 | 0.0566 | 3.040 | 68.86 | 0.2956 | 0.8162 | 1.046 |

### chi2 split, CMB+DESI+DES-Dovekie

| model | cosmo. params | c2 /1e-3 | lowTT | lowEE | camspec | actlens | desi | desdovekie | calib prior | total | - massless | tau | lnAs | H0 | Om | sigma8 | A_L |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| LCDM .06 eV | 6 | 0.00 | 22.82 | 397.01 | 10545.33 | 20.87 | 14.10 | 1634.36 | 1.21 | 12635.70 | +4.85 | 0.0587 | 3.050 | 68.02 | 0.3045 | 0.8074 | - |
| GR massless | 6 | 0.00 | 23.08 | 396.16 | 10543.48 | 20.24 | 12.30 | 1635.01 | 0.57 | 12630.85 | +0.00 | 0.0551 | 3.042 | 68.29 | 0.3019 | 0.8192 | - |
| massless+c2 best | 7 | 2.88 | 23.15 | 395.67 | 10541.21 | 19.85 | 10.58 | 1635.79 | 0.18 | 12626.43 | -4.42 | 0.0495 | 3.028 | 68.36 | 0.2990 | 0.8299 | - |
| B x=1e-4 | 6 | 2.47 | 23.12 | 396.15 | 10541.75 | 20.29 | 10.30 | 1636.70 | 0.53 | 12628.84 | -2.01 | 0.0449 | 3.017 | 68.64 | 0.2960 | 0.8403 | - |
| B x=1 | 6 | 4.94 | 23.21 | 397.58 | 10544.11 | 21.28 | 11.00 | 1637.49 | 1.26 | 12635.93 | +5.08 | 0.0393 | 3.003 | 68.71 | 0.2936 | 0.8491 | - |

### chi2 split, CMB+DESI+Pantheon+

| model | cosmo. params | c2 /1e-3 | lowTT | lowEE | camspec | actlens | desi | pantheonplus | calib prior | total | - massless | tau | lnAs | H0 | Om | sigma8 | A_L |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| LCDM .06 eV | 6 | 0.00 | 22.79 | 397.09 | 10545.50 | 20.89 | 13.75 | 1405.26 | 1.23 | 12406.51 | +5.03 | 0.0590 | 3.051 | 68.05 | 0.3041 | 0.8074 | - |
| GR massless | 6 | 0.00 | 23.05 | 396.18 | 10543.60 | 20.27 | 12.04 | 1405.75 | 0.60 | 12401.49 | +0.00 | 0.0552 | 3.042 | 68.32 | 0.3015 | 0.8191 | - |
| massless+c2 best | 7 | 3.13 | 23.12 | 395.67 | 10541.24 | 19.84 | 10.39 | 1406.42 | 0.17 | 12396.85 | -4.64 | 0.0497 | 3.028 | 68.42 | 0.2982 | 0.8311 | - |
| B x=1e-4 | 6 | 2.47 | 23.09 | 396.18 | 10541.67 | 20.23 | 10.34 | 1407.03 | 0.47 | 12399.01 | -2.48 | 0.0448 | 3.017 | 68.68 | 0.2955 | 0.8399 | - |
| B x=1 | 6 | 4.94 | 23.16 | 397.63 | 10543.96 | 21.14 | 11.20 | 1407.59 | 1.20 | 12405.89 | +4.40 | 0.0391 | 3.003 | 68.74 | 0.2932 | 0.8487 | - |

mu0^2 profile (best stable c2): {'min': -5.37, 'upper dchi2=1': 0.081, 'upper dchi2=2.71': 0.129, 'upper dchi2=4': 0.155}

### Convergence: three starting points, CMB+DESI

| model | start 0 | start 1 | start 2 | spread |
|---|---|---|---|---|
| LCDM .06 eV | 11001.162 | 11001.148 | 11001.133 | 0.029 |
| GR massless | 10995.560 | 10995.584 | 10995.563 | 0.025 |
| massless + free c2 | 10990.364 | 10990.344 | 10990.326 | 0.038 |
| B x=1e-4 | 10991.756 | 10991.759 | 10991.769 | 0.013 |
