# Cosmology: equations, code and fits

Code and results of the paper `../papers/benchmark_b_fit/benchmark_b_fit.pdf`.

## Where to look first

- `final/final_numbers.json`: all numbers of the paper. Each entry names the fit file it came from. `final/tables.txt` has the same in readable form, `final/verdict.txt` the conclusions.
- `equations.md`: the equations that were put into CLASS.
- `validation/report.md`: how the modified CLASS was checked.
- `final/resolution.md`: findings of the two AI referee runs and what was done about them.

## Folders

| Folder | Content |
|---|---|
| `class_patch/` | All changes to CLASS v3.4.5 as one patch, with instructions |
| `derive_action/`, `derive_covariant/` | Two separate derivations of the equations, with checks |
| `independent_solver/` | A separate Boltzmann solver in C, written without reading the patch |
| `class_tests/`, `validation/` | Tests of the patched CLASS |
| `setup/` | Fitting library `fitlib.py`, baselines, precision tests |
| `fit_profiles/` | Best fits and profiles, one JSON file per fit; summary in `results.md` |
| `fit_posteriors/` | Posteriors, Bayes factors, study of the published `c2` limit; `results.md` |
| `fit_external/` | Vector modes, big-bang nucleosynthesis, growth, local tests; `results.md` |
| `referee_numbers/`, `referee_physics/` | Fits and checks made by separate runs of the AI system |
| `final/` | Extra fits after the referee runs; `build.py` and `compose.py` make `final_numbers.json` |
| `paper/` | Figures and table rows of the paper |

The `results.md` files are working reports. Where they differ from `final/`, `final/` is right. In particular, `fit_posteriors/results.md` uses another definition of S8 for B, and `fit_profiles/results.md` says that B is never better than massless + `c2`, which fails for two likelihood combinations (see `final/resolution.md`).

Short names in the files: `m06` is one neutrino of 0.06 eV, `massless` is massless neutrinos in general relativity, `c2` is massless + free `c2`, `m06+c2` is 0.06 eV + free `c2`, `B` and `A` are the benchmarks. `x` means `c2 = (1+x) c2_crit`. `P-ACT-L` is Planck cut + ACT DR6 + ACT lensing. Masses are in eV.

## Not included

- Markov chains (`fit_posteriors/chains/*.npz`; the summaries `*.json` are here), emulator training runs (`fit_posteriors/design`, `rw`, `eft/pairs`), `setup/mcmc_CMB_desi_m06.npz`.
- `validation/class_runs.pkl` (147 MB; made by `validation/v2_run.py`), `derive_action/stab_modes.pkl`, `class_tests/results.npz`.
- Transfer functions of the independent solver and all EFTCAMB spectra (`setup/eftcamb_out`, `class_tests/eft_on`, `independent_solver/out/eftcamb`).
- Curves read from a figure of arXiv:2005.14705 (`fit_posteriors/eft/fb*.svg`, `fbP.npy`, `fbpost.json`). A few sampled values are kept in `fit_posteriors/eft/fbcompare.json`, and the curves of Figure 4 are redrawn in `fit_posteriors/fig/published_posterior`. To repeat this, convert Figures 1 and 4 of that paper to SVG and run `fbextract.py`.
- Log files, except those that contain results.

Scripts that read these files need them to be made again first.

## Software and data for the fits

The scripts look for software and data inside this folder. Links to other places work too. All these names are in `.gitignore`.

| Put here | What | Source |
|---|---|---|
| `class_ref/` | CLASS v3.4.5, unmodified, built | https://github.com/lesgourg/class_public (tag `v3.4.5`) |
| `class_aether/` | the same with the patch, built | see `class_patch/README.md` |
| `packages/` | cobaya data, from `cobaya-install --no-set-global -p packages setup/install_lik.yaml` | https://github.com/CobayaSampler: `planck_native_data`, `planck_supp_data_and_covmats`, `bao_data`, `sn_data`. Originals: Planck Legacy Archive https://pla.esac.esa.int, DESI https://data.desi.lbl.gov/doc/releases/ |
| `packages/data/ACTDR6CMBonly` | ACT DR6 CMB-only likelihood | https://github.com/ACTCollaboration/DR6-ACT-lite, data at https://lambda.gsfc.nasa.gov/product/act/act_dr6.02/ |
| (Python package) | ACT DR6 lensing likelihood and its data | https://github.com/ACTCollaboration/act_dr6_lenslike, data `ACT_dr6_likelihood_v1.2.tgz` on LAMBDA |
| (Python package) | Planck PR4 lensing | https://github.com/carronj/planck_PR4_lensing |
| `eftcamb/` | EFTCAMB, commit d43ac04; only for cross-checks | https://github.com/EFTCAMB/EFTCAMB |
| `fit_external/ext/PRyMordial` | PRyMordial, commit 725d8a8; only for nucleosynthesis | https://github.com/vallima/PRyMordial |

Versions of all Python packages: `setup/requirements.txt`. DESI best fits used for comparison: https://data.desi.lbl.gov/public/papers/y3/bao-cosmo-params/.

## Rerun

Run each script from its own folder.

```
python paper/figs.py                       # figures of the paper; no CLASS or data needed
cd independent_solver && ./build.sh        # then ref_class.py (needs class_ref), run_all.py, analyse.py
cd fit_profiles && python run.py 4 4 'CMB\+desi__hm15__B'   # <processes> <threads> <pattern>; skips finished fits
cd final && python build.py && python compose.py            # final_numbers.json from the fit files
```

One best fit takes one to two minutes on 24 cores. CLASS can return `z_reio=0` at isolated points without an error; the fit scripts detect this and repeat the point (see `fit_profiles/results.md`).
