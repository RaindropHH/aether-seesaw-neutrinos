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
