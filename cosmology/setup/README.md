# Setup: software, data, LCDM baselines
`$F` is the folder `cosmology/`. The scripts find it from their own location. Software and data are not part of this repository; `cosmology/README.md` says where to get them and where to put them.

## Software used
| what | where the scripts expect it |
|---|---|
| Python 3.11.18; pins in `setup/requirements.txt` | the `python` in your PATH |
| CLASS v3.4.5 (9c8c7f6f), unmodified | `$F/class_ref` |
| the same with `class_patch/aether_class_v3.4.5.patch` | `$F/class_aether` |
| EFTCAMB (d43ac04) | `$F/eftcamb` |
| stock CAMB 2.0.5, cobaya 3.6.2, getdist, iminuit, Py-BOBYQA | Python packages |

Build a CLASS copy: `setup/build_class.sh $F/class_aether` (make + wrapper; the wrapper is generated from the C headers).
Build EFTCAMB: `cd $F/eftcamb/fortran && make python` (serial only: `-j` breaks it).
Import a given CLASS: put `$F/class_ref/build/lib.*` on `PYTHONPATH`. In cobaya: `theory: {classy: {path: $F/class_ref}}`. One process must load only one of the two copies.

## Data (`$F/packages`, plus `$F/extlik` for ACT and PR4 lensing code)
See the `LIKS` table in `setup/fitlib.py` for keys, cobaya names and nuisance parameters. `setup/example_evaluate.yaml` is a working cobaya input.

## Fitting library `setup/fitlib.py`
    from fitlib import *                       # must run under if __name__=='__main__' (spawn pool)
    pl=pool(4,4); L=Likes(COMBO['CMB']+['desi'])
    r=minimise(L,pl,{**BASE,**PREC['fit'],**NU['massless']},class_dir=F+'/class_ref')
Any CLASS input can be added to `x0`/`h`, or fixed; `bounds` and `xprior` are available. `minimise` = Taylor surrogate of the theory vector (2n+1 CLASS runs in parallel), full likelihoods + nuisance on the surrogate, recentred to convergence. The final chi2 comes from a real CLASS run with the stock likelihoods.
A new parameter needs a finite-difference step `h` about 1 sigma wide.

    cd $F/setup; OMP_NUM_THREADS=4 python baseline.py 4 4 out.json CMB+desi:m06 P-ACT-L+desi:massless
Other scripts: `noise.py` (precision noise), `throughput.py`, `surrogate_mcmc.py`, `evaluate_stock.py` (stock cobaya cross-check), `test_fast.py`, `act_prec.py`, `act_camb_check.py`, `eftcamb_spectra.py <outdir>`, `eftcamb_compare.py`, `validate_eftcamb_vs_class.py`.

## Precision: use PREC['fit'], not CLASS defaults
- Default multipole sampling gives chi2(CMB) noise of 0.32 rms (0.7 peak). `l_logstep=1.025, l_linstep=20` removes it (0.002).
- The default ur fluid approximation shifts ACT-lite chi2 by 0.8. `fit` tightens it at almost no cost.
- `fit` vs `high`: noise 0.01, constant offset +0.14 for the CMB combination.
- Do not use `accurate_lensing` at l_max 9100: 12-18 GB per process, chi2 effect 0.03. `fit` needs 0.5 GB (l_max 4000) or 2.1 GB (l_max 9100).

## Results
`baseline_cmb.json` (final, PREC fit), `baseline_actonly.json`, `baseline_fit_defaultUFA.json` (same but default ur fluid approximation; the only place with SN and DESI-only fits), `baseline_defaultprec.json` (default precision, noisy: do not use). Published DESI best fits used for comparison are not included (official source: the DESI DR2 release, https://data.desi.lbl.gov/doc/releases/). Keys `chi2_like_total` (no priors), `chi2_prior`, `chi2_total_smooth_lowE` (low-l EE table interpolated; use this one for differences, the stock table lookup is a staircase of ~0.02).

## EFTCAMB spectra: `eftcamb_out/`
Not included; `eftcamb_spectra.py eftcamb_out` makes them again. The files with c2>0 are not valid references, because EFTCAMB kept the perturbations of general relativity before a=0.01 (see `validation/report.md`, section 2).
Horava_lambda = lambda-1 = c2, Horava_eta = c14, Horava_xi = 0 (c13=0). Massless neutrinos, N_eff 3.044, YHe fixed 0.2454, linear, H0 held fixed. Stability checks are switched off (as in EFTCAMB's own Horava example). Background: 3H^2 = 8 pi G_N rho (1-c14/2)/(1+3c2/2).

## Known issue
ACT-lite chi2 is 9.8 higher than quoted in the ACT paper, both for ACT alone and for P-ACT; parameters agree. Treated as a constant offset, cause unknown.
