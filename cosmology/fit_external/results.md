# Outside constraints and the vector modes
Conventions: c13=0, action as in `gravity_leakage.tex`, k in 1/Mpc. Best-fit points from `validation/fitpts*.json`. The papers are cited by arXiv number and are not included; I read the abstracts, tables and equations used here, not every paper in full. Nothing here is a new fit of CMB+DESI.

## (a) Transverse (vector) modes
**Khronometric theory (u = gradient of a time): there are none.** In the slicing T=t, u_i=0, so V=0 identically. The only bound is the scalar one, c2>c2_crit. Khronometric theory is the limit c_omega=2c1 -> infinity of Einstein-aether theory (Jacobson, 1310.5115). Everything below applies only if u is a general unit vector.

Metric ds^2=a^2dt^2-a^2(dx-B dt)^2, u_i=aV_i, B and V transverse. Derived symbolically from the action (`a1_vector_symbolic.py`, all residuals 0); K=a^2/M^2:

    c14 (aV)''/a + [c1 k^2 + 3c2(H^2-H') - K W0] V = K a^-4 <w q.V^ f1>
    k^2 B = 2 K a^-4 <q.B^ f1>                       (no aether term when c13=0)
    f1=f0 Psi:  Psi' + i k mu v Psi = i k mu D n.(B - w V)
c2 enters only through H^2-H' (no c2 k^2), unlike the khronon. When the relics have relaxed, W0 -> W_inf = W0 - <D q w^2/v>/(3a^4). Sub-horizon stability:

    c1 k^2 + 3 c2 (H^2-H') > (a^2/M^2) W_inf(z)      for all z
With c1->0: **c2 > 3.48e-3 (B), 3.58e-4 (A)** at the best-fit densities (3.44e-3 and 3.5e-4 at omega_b=.02237, omega_cdm=.12: earlier estimate confirmed), set at z=0. Khronon bounds: 2.470e-3, 2.803e-4. If c2 is smaller and c1=0, growth is exp(const*k): 207 e-folds at k=.1 for B at c2_crit.

Smallest c1 for growth below e (below e^7) at every k (`a5_wkb.py`, WKB, k>H, c14=0):

| B: c2 | c1, <e | c1, <e^7 | A: c2 | c1, <e | c1, <e^7 |
|---|---|---|---|---|---|
| 2.470e-3 (crit) | **3.5e-4** | 1.1e-5 | 2.803e-4 (crit) | **2.9e-5** | 8.8e-7 |
| 2.59e-3 | 1.6e-4 | 3.3e-6 | 2.94e-4 | 8.1e-6 | 1.7e-7 |
| 2.84e-3 | 1.9e-5 | 3.9e-7 | 3.08e-4 | 1.8e-6 | 3.6e-8 |
| 3.00e-3 | 3.8e-6 | 7.8e-8 | 3.22e-4 | 2.9e-7 | 5.8e-9 |
| >=3.5e-3 | 0 | 0 | >=3.6e-4 | 0 | 0 |

- So c1 ~ c2 is sufficient but not needed: c1 ~ .14 c2 (B) or .10 c2 (A) is enough at the khronon bound. No local instability at any k>H, however short-lived, needs 4.5e-3 (B), 3.3e-4 (A).
- A luminal spin-1 mode (c1=c14=2e-7) is **not** enough: 46 e-folds (B, k=.07) and 13 (A) at c2_crit. It is enough for c2 above about 3.2e-3 (B), 3.24e-4 (A).
- Check: full equations with B, momentum-resolved relics (`vecmod.py`), started at 8 redshifts, 16 cases: ln(growth) 18.0/12.2/9.4/7.67/1.97/4.36 against WKB 17.4/12.3/9.5/7.57/1.79/4.31; no case disagrees on stability. c14=2e-7 instead of 0 lowers ln(growth) from 16.3 to 13.1 in the one near-critical case tried.
- Trap: a smooth seed at z=3000 (`a3_scan.py`, `out/a4.out`) phase-mixes away before a late instability starts and hides it. Do not use that table as a stability map.

**Is c1 ~ 4e-4..2.5e-3 allowed? Yes, by everything I read.** At c13=0, alpha1=-4c14 and alpha2 do not contain c1. Spin-1 speed^2=c1/c14 ~ 2e3-1e4 >1: no Cherenkov loss (Elliott, Moore, Stoica hep-ph/0505211: only slower-than-light modes are constrained). Energy positivity needs c1>0. Binary pulsars and the triple system leave c_omega=2c1 unconstrained (Gupta et al. 2104.04596, flat posterior). Neutron-star sensitivity at c14=2e-7 is 7e-8, 2% of the 2-sigma triple-system limit, and is independent of c1 for c1>>c14 (`d2_limits.py`). c1 does not enter scalar perturbations or H. Price: c14 << c1 is one more unexplained hierarchy, and Einstein-aether theory has one more parameter.

## (b) BBN (`b1_bbn.py`, `b3_bbn_table.py`)
PRyMordial (2307.07061), H^2 -> H^2/(1+3c2/2). Relics at MeV energies are standard massless neutrinos (m'^2/p corrections <1e-13 relative).

| omega_b=.02226 | c2=0 | 2.47e-3 | 3.09e-3 | 5e-3 | measured |
|---|---|---|---|---|---|
| Yp | .24685 | .24651 | .24644 | .24619 | .2458+-.0013 |
| 1e5 D/H, PRIMAT rates | 2.468 | 2.457 | 2.455 | 2.451 | 2.513+-.028 |
| 1e5 D/H, NACRE II rates | 2.524 | 2.515 | 2.510 | 2.502 | |

Shift: dYp=-3.4e-4 to -6.6e-4 (.26-.51 sigma, towards the measurement), d(D/H)=-.009 to -.018e-5 (.3-.65 sigma of the measurement; code noise .004e-5). Same as the published scalings Yp~G^.363, D/H~G^.989 (Yeh et al. 2601.22239), and as Delta N_eff=-.023 to -.046. chi2 changes by at most .7: **no constraint, no preference.** The nuclear-rate choice moves D/H by three to six times more. Yp alone: c2 = .008+-.010, 95% upper limit ~.024 (fixed omega_b). Measured values: LBT Yp project and the D/H average quoted in 2601.22239.

## (c) Growth (`c1_growth.py`, `c2_chi2.py`, `c3_eff.py`, `c4_refit.py`; fig/growth.png)

| CMB+DESI best fit | Omega_m | sigma8 | **S8** | f sigma8(.51) |
|---|---|---|---|---|
| LCDM .06 eV | .3031 | .8070 | **.811** | .469 |
| massless | .3001 | .8192 | **.819** | .474 |
| massless + c2=2.5e-3 | .2987 | .8283 | **.827** | .480 |
| B, c2=2.47e-3 | .2967 | .8400 | **.835** | .486 |
| B, x=.25 / x=1 | .2962 / .2953 | .8426 / .8487 | .837 / .842 | .488 / .491 |

chi2 of S8 alone, Gaussian with split errors, plus the CMB+DESI spread of S8 (.0075, from the LCDM chain) in quadrature, as a stand-in for a joint re-fit. In brackets: without that spread.

| data | S8 | .06 eV | massless | +c2 | B | **B-.06** | **B-massless** | **B-(+c2)** |
|---|---|---|---|---|---|---|---|---|
| KiDS-Legacy shear, 2503.19441 | .815 +.016-.021 | .0 | .1 | .4 | 1.3 | +1.3 (1.6) | +1.3 (1.6) | +.9 (1.1) |
| DES Y6 shear NLA, 2602.10065 | .798 +.014-.015 | .7 | 1.8 | 3.2 | 5.5 | +4.8 (6.3) | +3.7 (4.8) | +2.3 (3.0) |
| DES Y6 shear TATT, same | .783 +.019-.015 | 1.9 | 3.1 | 4.5 | 6.6 | +4.7 (5.4) | +3.4 (4.0) | +2.0 (2.3) |
| DES Y6 3x2pt, 2601.14559 | .789+-.012 | 2.4 | 4.5 | 7.0 | 10.7 | **+8.3** (11.5) | **+6.2** (8.6) | +3.7 (5.1) |
| HSC Y3 + DESI n(z), 2511.18134v5 | .804 +.019-.018 | .1 | .6 | 1.2 | 2.4 | +2.2 (2.6) | +1.8 (2.1) | +1.1 (1.3) |
| DES Y3 3x2pt, 2105.13549 | .776+-.017 | 3.6 | 5.4 | 7.4 | 10.2 | +6.6 (7.9) | +4.8 (5.7) | +2.8 (3.4) |

(Alternatives, do not add. The original HSC Y3 C_l result and DES Y3+KiDS-1000 are in `out/c4.out`.) A naive average of KiDS-Legacy, DES Y6 shear NLA and HSC Y3+DESI, ignoring sky overlap, is .804+-.010: B-.06 = +6.1, B-massless = +4.9, B-(+c2) = +3.1.

RSD, f sigma8 only (Delta chi2, B minus .06 / massless / +c2): SDSS DR7-16 (2007.08991) -.6/-.3/-.1; DESI DR1 ShapeFit (2411.12021) -.4/-.2/-.05. **No information.** With SDSS conditional on each model's distances: -2.7/-1.7/-.8, but that re-uses BAO/AP information from sky shared with DESI, so do not add it to the fit. SDSS and DESI overlap.

**Net effect.** CMB+DESI prefers B by 9.4 over .06 eV and 3.8 over massless, and disfavours it by 1.2 against massless+c2. Adding the numbers above: with KiDS-Legacy B stays ahead of massless by 2.5; with DES Y6 shear (NLA) they are equal; with DES Y6 3x2pt B is worse than massless by 2.4 and ahead of .06 eV by only 1.1. Against massless+c2, B is worse with every lensing set (2.1 to 4.9). Weak lensing penalises c2, and the relics on top of it.

**Caveat: those analyses assume GR (and most assume massive neutrinos).** Checked: for k=.02-.3, z=0-1 lensing follows the GR Poisson equation with G_N and rho_cb to 4 digits in the massless and B models; reading sigma8 at z=.25-1 and extrapolating with LCDM growth shifts S8 by <=.0013. So the linear mapping is safe. Not checked: non-linear power for c2>0 (scales of 1-10/Mpc carry much of the shear signal), baryon feedback and intrinsic alignment re-marginalised in this theory, the S8-Omega_m correlation, 3x2pt galaxy bias. Shifts of ~1 sigma from modelling are quoted by DES Y6 itself (NLA vs TATT). Only a shear likelihood with this theory's P(k) can settle it.

## (d) Local and gravitational-wave tests: c13=0, 0<c14<=2e-7, c2~2.5e-3
**Allowed, within a factor 2.4 of the solar-spin limit at c14=2e-7 and comfortably for smaller c14. One conditional exception: solitary pulsars.**

alpha2 re-derived from a moving point mass in unitary gauge (`d1_ppn.py`): alpha1=-4c14,

    alpha2 = -c14 [c2 - c14(1+2c2)] / [c2 (2-c14)] = -c14/2 + c14^2/(2c2) + ...
Identical to Blas-Sanctuary 1105.5149 eq 46 (khronometric) and to Einstein-aether at c13=0 (independent of c1). The ratio c14/c2 enters only as a correction c14/c2 ~ 8e-5 here. It would dominate for c14 >~ c2; alpha2=0 by tuning c14=c2/(1+2c2) gives alpha1=-9.8e-3, excluded.

| test | value at c14=2e-7 | limit | result |
|---|---|---|---|
| alpha1 | -8e-7 | 1e-4 (Will 1403.7377) | pass, x120 |
| alpha2, solar spin | -1.0e-7 | 2.4e-7 (Nordtvedt, as quoted in 1307.2552); 1e-7 used by Oost et al. 1802.04303 | pass, x2.4; the stricter value defines c14<=2e-7 |
| alpha2-hat, solitary pulsars | -1.0e-7 | 1.6e-9 (Shao et al. 1307.2552) | **fails by 60 if the weak-field formula is used**; needs c14<3.2e-9 |
| GW170817 (1710.05834) | cT=1 exactly | -3e-15..7e-16 | pass; -6e-15<c13<1.4e-15 |
| Cherenkov, spin 0 | s0^2=1.2e4 | >1 | pass |
| neutron-star sensitivity (triple system; also sets dipole radiation) | 7e-8 | 4e-6 (2 sigma, 2104.04596) | pass; at c14=c13=0 sensitivities vanish and binaries radiate as in GR for any c2 (Barausse 1907.05958) |
| G_cosmo/G_N-1 | -3.7e-3 | BBN 1/8; here c2<.024 | pass |

The pulsar item: the strong-field alpha2-hat also contains the derivative of the neutron-star sensitivity, which Gupta et al. say is not known, and they therefore do not use this limit. Since alpha2 -> 0 with c14, c14<~3e-9 is always a safe choice; it costs nothing in cosmology. It does lower the strong-coupling scale (`gravity_leakage.tex`: for B, Lambda=1e10 GeV and spin-1 speed 1 needs c14>~6e-9, incompatible with 3.2e-9; a fast spin-1 mode, which (a) requires anyway, avoids this. A khronon is the c1 -> infinity limit, so the weaker, fast-mode condition should apply; I did not recompute it).
No local test bounds c2 at 2.5e-3. The relevant limits on c2 are cosmological.

## Not done
Joint fit with a shear likelihood; non-linear P(k) with c2; photon-baryon vorticity as a source of B and CMB B modes from vector modes; vector sector with finite c14 beyond one parameter set; own derivation of strong-field pulsar parameters; BBN theory-error propagation (D/H theory errors in `b3_bbn_table.py` are round assumed values).
