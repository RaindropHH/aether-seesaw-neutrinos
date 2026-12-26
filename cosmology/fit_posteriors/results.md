# Posteriors of c2 and the published limit
All numbers: `results.json` (`analyse.py`), chains in `chains/`, figures in `fig/` (pdf+png). Runs: 1180 CLASS design runs (`design.py`), 32 EFTCAMB triples (`eft/pairs.py`), 40 check runs per main posterior (`reweight.py`).

## Method
- Emulator: polynomial (quadratic, plus cubic terms with c2 or m_nu) fitted to 280-300 CLASS runs per model at l_max 9100; stock likelihoods copied into vectorised quadratic forms (`fastlike.py`). It replaces the Taylor surrogate of `setup/surrogate_mcmc.py`.
- 256 Metropolis chains per posterior, all 9 (Planck CamSpec), 2 (P-ACT-L) or 1 (plik-lite) nuisance parameters sampled. Max R-1 = .024, min N_eff = 5000.
- Evidences by importance sampling (error <=.017 in lnZ). Direct lnZ(c2=0) and the c2->0 end of the c2 posterior agree to <=.14 (<=.05 for massless).
- **Real CLASS check**, 40 posterior samples each: rms of chi2(direct-emulated) .01-.06 (also for Planck 2018 + PR3 lensing), B on CMB+DESI .17 (one low-l EE outlier of 1.0). Importance reweighting: N_eff >=39.8/40, shifts <=.05 sigma. Best fits agree with the profiles of `fit_profiles` (free c2: 3.4e-3 massless, 4.6e-3 for .06 eV).
- Flat priors: 6 LCDM parameters, c2 in [0,.013], sum m_nu in [0,.45] eV (3 equal masses). B: benchmark delta=.01, mu0^2=.1 held fixed, c2>=c2_crit(omega_b,omega_cdm).

## (a) c2, in units of 1e-3: median [68%] [95%]; last column 95% upper limit
| data, model | flat in c2 | 95% | 95%, flat in log c2 from 1e-13 / 1e-4 (B: from crit) |
|---|---|---|---|
| CMB+DESI, massless | 3.12 [1.76,4.45] [.65,5.79] | 5.34 | 4.18 / 4.77 |
| CMB+DESI, .06 eV | 4.38 [3.00,5.72] [1.69,7.04] | 6.61 | 6.12 / 6.22 |
| CMB+DESI, free m_nu | 4.38 [2.71,6.20] [1.21,8.15] | 7.47 | 6.21 / 6.65 |
| CMB+DESI, B | 3.09 [2.64,3.91] [2.49,4.94] | 4.58 | 4.34 |
| P-ACT-L+DESI, massless | 2.28 [1.04,3.62] [.23,4.98] | 4.53 | 2.44 / 3.67 |
| P-ACT-L+DESI, .06 eV | 3.48 [2.10,4.90] [.84,6.31] | 5.84 | 4.78 / 5.24 |
| P-ACT-L+DESI, free m_nu | 3.52 [1.83,5.51] [.56,7.72] | 6.97 | 4.49 / 5.67 |
| P-ACT-L+DESI, B | 2.90 [2.58,3.50] [2.49,4.30] | 4.03 | 3.87 |

The lower edge of B is the stability bound, not a measurement. Upper limits under log priors depend on the lower end of the prior; they are not data limits.
Free m_nu, 95%: CMB+DESI .063 eV (c2=0) -> .170 eV (c2 free); P-ACT-L+DESI .074 -> .176 eV.

Other parameters, flat c2, mean +- half of the 68% interval (95% intervals in `results.json`):

| data, model | H0 | Omega_m | sigma8 | S8 | tau |
|---|---|---|---|---|---|
| CMB+DESI, massless + c2 | 68.54+-0.28 | 0.2967+-0.0038 | 0.8314+-0.0071 | 0.8268+-0.0078 | 0.0511+-0.0072 |
| CMB+DESI, .06 eV + c2 | 68.29+-0.28 | 0.2983+-0.0038 | 0.8243+-0.0072 | 0.8219+-0.0080 | 0.0524+-0.0071 |
| CMB+DESI, free m_nu + c2 | 68.27+-0.35 | 0.2986+-0.0039 | 0.8235+-0.0091 | 0.8215+-0.0090 | 0.0525+-0.0073 |
| CMB+DESI, B | 68.83+-0.28 | 0.2931+-0.0035 | 0.8430+-0.0058 | 0.8332+-0.0075 | 0.0440+-0.0074 |
| P-ACT-L+DESI, massless + c2 | 68.77+-0.27 | 0.2953+-0.0037 | 0.8328+-0.0066 | 0.8263+-0.0077 | 0.0582+-0.0056 |
| P-ACT-L+DESI, .06 eV + c2 | 68.51+-0.27 | 0.2970+-0.0037 | 0.8250+-0.0070 | 0.8208+-0.0078 | 0.0594+-0.0058 |
| P-ACT-L+DESI, free m_nu + c2 | 68.47+-0.36 | 0.2974+-0.0040 | 0.8239+-0.0094 | 0.8203+-0.0090 | 0.0594+-0.0060 |
| P-ACT-L+DESI, B | 69.11+-0.27 | 0.2909+-0.0034 | 0.8484+-0.0046 | 0.8354+-0.0070 | 0.0536+-0.0051 |

B uses sigma8 of cold matter + baryons. B needs a low tau in CMB+DESI (.044+-.007).

**ln Bayes factors against massless GR** (positive favours the model; only fixed-prior statements)

| model and c2 prior | CMB+DESI | P-ACT-L+DESI |
|---|---|---|
| .06 eV, c2=0 | -2.66 | -2.02 |
| free m_nu, c2=0 | -2.71 | -2.39 |
| massless + c2, flat [0,.005] / [0,.013] / [0,.083] | +2.07 / +1.20 / -.66 | +.70 / -.23 / -2.09 |
| massless + c2, log [1e-13,.1] / [1e-4,.013] | +.37 / +1.37 | +.01 / +.41 |
| .06 eV + c2, flat [0,.013] | +.94 | -.36 |
| B, c2 fixed at crit (no free parameter) | +1.80 | -.73 |
| B, flat [crit,.005] / [crit,.013] / [crit,.083] | +.86 / -.54 / -2.58 | -2.07 / -3.49 / -5.53 |
| B, flat [0,.013], c2<crit excluded | -.75 | -3.70 |
| B, log [crit,.013]; log [1e-4,.013], c2<crit excluded | +.15; -.91 | -2.74; -3.81 |

- B against massless + c2 with the same prior on c2 (flat [0,.013]): **-1.95 (CMB+DESI), -3.47 (P-ACT-L+DESI)**. With log [1e-4,.013]: -2.3, -4.2.
- With the same c2 prior B is never preferred over massless + c2. Even at the same c2=2.5e-3 it loses: +1.8 against +2.4 (CMB+DESI), -.7 against +1.1 (P-ACT-L+DESI). Against massless GR the sign depends on the prior for CMB+DESI and is negative for P-ACT-L+DESI.
- Against .06 eV LCDM in CMB+DESI, B has lnB = 1.8 (log [1e-4,.013]), 2.1 (flat [crit,.013]), 4.5 (c2 fixed at crit), but massless neutrinos alone have 2.7.
- c2 is not detected: ln(L_max/L(0)) = 2.5 (massless, CMB+DESI), 1.1 (P-ACT-L+DESI), i.e. 2.3 and 1.5 sigma for one parameter; 5.0 and 3.0 with .06 eV (3.2 and 2.4 sigma).

## (b) The published limit
**Paper.** Frusciante & Benetti, arXiv:2005.14705, PRD 103, 104060 (read). lambda-1 = c2 for xi=1 (c13=0), eta = c14, G_cosmo/G_N=(1-eta/2)/(1+3c2/2). Flat priors in log10(lambda-1) and log10(eta) on [-13,.1]; EFTCosmoMC. 95% limits: log10(lambda-1) < -3.2 / -3.1 (massless; Planck 2018+BK15+lensing+DES Y1+Pantheon/JLA; 6.3e-4 / 7.9e-4) and < -2.8 with free m_nu (1.6e-3). With Planck+BK15 alone they quote no limit but -5.7+-2.9 (massless) and -2.6(+.1,-6.7) (free m_nu).

**Reproduction.** Same plik-lite 2018, low-l TT, SimAll EE, PR3 lensing, Pantheon, JLA. DES Y1 replaced by its Gaussian S8=.783+-.023, Omega_m=.264+-.026 (1708.01530). Left out: BK15, r, eta. The LCDM fits agree: ours H0 67.86+-.61, Omega_m .309+-.008, sigma8 .824+-.008 (theirs 67.80+-.61, .310+-.008, .826+-.008); with lensing+DES+Pantheon 68.61+-.47, .299+-.006, .818+-.006 (theirs 68.80+-.47, .297+-.006, .819+-.006).

95% upper limit on c2 (1e-3), massless; "late" = EFT perturbations switched on at a=.01 (EFTCAMB difference spectra added):

| data | flat c2: mean+-sd | flat c2 95% | their log prior 95% | late, flat 95% | late, log 95% |
|---|---|---|---|---|---|
| Planck 2018 | 4.87+-2.35 | 8.9 | 5.8 | 3.9 | 1.4 |
| + PR3 lensing | 3.97+-2.08 | 7.7 | 4.3 | 3.5 | 1.1 |
| + 6dF, MGS, DR12 BAO | 2.76+-1.56 | 5.5 | 2.7 | 3.5 | 1.1 |
| + lensing + DES* + Pantheon | 4.48+-2.03 | 7.9 | 5.6 | 2.8 | **.55** (published .63) |
| + lensing + DES* + JLA | 4.79+-2.09 | 8.4 | 6.1 | 2.8 | **.54** (published .79) |
| + PR3 lensing + DESI DR2 | 3.31+-1.47 | 5.8 | 4.2 | 3.3 | .84 |
| + ACT lensing + DESI DR2 | 3.47+-1.46 | 5.9 | 4.5 | - | - |
| CMB+DESI (CamSpec NPIPE) | 3.12+-1.32 | 5.3 | 4.2 | 2.3 | .37 |

**Shown**
1. The data choice is not the reason. Their data give c2 = 4-5e-3 in our code, more than CMB+DESI. Plik-lite -> CamSpec NPIPE lowers the mean by 1.4e-3 (Planck only), lensing by .9e-3 (PR3); adding DESI or the older BAO to it lowers the mean by .7 / 1.2e-3 and narrows it; PR3 or ACT lensing: .2e-3 difference. .06 eV instead of massless raises c2 by .2-.7e-3 without DESI and 1.2e-3 with it.
2. The log prior from 1e-13 alone is not the reason either: 2.7-6.1e-3 instead of 5.3-8.9e-3. It gives about ten decades to c2 values that no data can tell from zero, so the "95% limit" moves with the lower edge of the prior.
3. A switch-on at a=.01 removes the preference (at c2=2.5e-3 the lensing response at l>=1000 falls from 4% to about 0, and TT at l<10 changes by -5%). Together with their log prior it gives .54-.55e-3, close to the published .63-.79e-3. With free m_nu it gives .55e-3, against 1.6e-3 published.
4. **But their Fig. 1 was not made with a=.01.** Read from the vector figure, their C_l^phiphi response for H1, H2, H3 matches EFTCAMB switched on at a<=1e-5 within about 1 point (H1 at l=200: 10.5% published, 10.5% early, 3.0% at a=.01). So item 3 is not established as the cause.
5. Their TT response at l<20 is lower than ours (H1 -3.5% at l=5; EFTCAMB now 0.0). Adding this difference (-1% at l=10 for c2=2.5e-3) to our spectra raises the preferred c2 (Planck 2018: 4.87 -> 5.47e-3), so it does not explain the limit. Only TT was tested.
6. Their posteriors in Fig. 4 are not converged at the level needed. Below about 1e-5 the likelihood cannot depend on lambda-1, and EFTCAMB's stability test (ghost and gradient tests off, as the code requires here) accepts all (lambda,eta) in the prior, so the curves must be flat there. Between -12.3 and -6 the massless curves change by factors 1.6-3.2, rising for Planck+BK15 and falling for the larger sets. As drawn, their Planck+BK15 curves peak at -3.4, on the lambda>1 side.

**Only plausible:** the chains used the EFTCAMB default a=.01 (a compile-time constant EFTturnonpiInitial=1.d-2 in the public v3 code; the paper does not mention it) while the figure used an early value; or the short plateau-plus-peak posterior was badly sampled. We cannot decide between these without their chains. The published number should not be used as a limit on c2 from the data.

**Other published results (read)**
- Wen, Hergt, Afshordi, Scott, arXiv:2609.40176 (30 Sep 2026): same background, dark-energy fluid (PPF) perturbations instead of a khronon, .06 eV. Planck+ACT+SPT+DESI DR2: lambda-1 = 5.4+-1.7e-3 (3.3 sigma); + lensing + SN 4.9+-1.5e-3; with c_s^2=1000 (closest to the khronon) Omega_g=-.0059+-.0020, i.e. 3.9+-1.3e-3. Ours for .06 eV: 4.4+-1.4e-3 (CMB+DESI), 3.5+-1.4e-3 (P-ACT-L+DESI). Consistent. Data overlap, so this is not independent evidence. They did not test massless neutrinos; here that lowers the preference to 2.3 / 1.5 sigma.
- Wen et al., arXiv:2311.03028 (2023): Planck 2018+lensing Omega_g=-.0087+-.0046, +BAO -.0063+-.0031, +DES -.0118+-.0042; lambda-1 = 5.8+-3.1, 4.2+-2.1, 7.9+-2.8 e-3; NPIPE -.0054+-.0042. Ours (.06 eV): 4.3+-2.2, 3.6+-1.7 e-3. This contradicts the limit of 2005.14705 with nearly the same data.
- Audren et al., arXiv:1410.6514 (2014): khronometric, Planck 2013, PPN relation imposed, log priors; alpha<1.8e-3, c_chi^2<91 (95%).
- No other khronon/Horava limit on c2 or lambda with CMB data from 2022-2026 was found (arXiv listing searches; not exhaustive).

## Not done / caveats
- BK15, r and eta (c14) not sampled; DES Y1 only as a Gaussian from LCDM; late switch-on uses linear lensing and eta=1e-4 (the response is 1% larger than at 1e-5).
- c2 above .013 is outside the emulator (likelihood there is negligible except <1% of the peak for Planck-only).
- Non-linear lensing for c2>0 uncalibrated (.2-.3 in chi2, `validation/report.md`). No SN combinations with the main data, no benchmark A, no free mu0^2 or delta: the evidences do not include a penalty for choosing delta and mu0^2.
- Lensed spectra of the published code beyond Fig. 1 could not be tested.
