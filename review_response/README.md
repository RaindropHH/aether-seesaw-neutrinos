# Response to comments on the papers

The author received comments on the three papers. This folder holds the calculations made to answer them. The papers were then changed: theory 3.2, gravity 3, fit 2, all of 27 December 2026.

**The work was done by an AI (Claude). No human expert has checked it.** A second, separate run of the AI repeated part of it; its scripts are in [`checks/`](checks). That run did not repeat everything, see [Limits of the checks](#limits-of-the-checks).

A and B are the two benchmarks of the papers. $c_2$ is the coupling between the preferred frame and gravity, $\delta$ the excess speed of $S$, $\Lambda$ the energy at which the graviton loops are cut off, $T_{\rm RH}$ the reheating temperature.

## The five comments

1. The papers do not reproduce a published upper limit on $c_2$. Find out why.
2. The limit from IceCube flavours and the assumed size of the loop term need more care. Could a counterterm change the result?
3. Relic neutrinos have negative energy at low momentum. Is the calculation regular there, and does the state stay as assumed?
4. The papers assume that there are no relic $S$ particles. This is a condition on the early universe.
5. Some input numbers were quoted from memory or without a source.

## 1. The published limit on $c_2$

**Result: a likely reason, not confirmed.** The limit is that of [arXiv:2005.14705](https://arxiv.org/abs/2005.14705). The public code EFTCAMB by default keeps the perturbations of general relativity until the scale factor $a=0.01$. I repeated the fit with the public 2019 version of the code, similar data and the same logarithmic prior, for massless neutrinos. Pantheon supernovae are used; values in brackets are with JLA.

| Modified perturbations | $c_2$, 95% | $1-G_c/G_N$, 95% | $H_0$ | $\sigma_8$ |
|---|---|---|---|---|
| on at $a=10^{-8}$ | 5.9 (6.2) × 10⁻³ | 9.0 × 10⁻³ | 69.1 ± 0.6 | 0.825 ± 0.010 |
| on at $a=0.01$ | 8.5 (8.1) × 10⁻⁴ | 1.9 × 10⁻³ | 68.75 ± 0.45 | 0.818 ± 0.006 |
| published | 6.3 (7.9) × 10⁻⁴ | 1.9 × 10⁻³ | 68.74 ± 0.47 | 0.819 ± 0.006 |

These fits use an interpolation (emulator) of the code. Direct runs of the code lower the first limit to about 5.0 × 10⁻³ and leave the second unchanged. A separate calculation by the second run, without emulator and without BICEP2/Keck data, gives 5.9 × 10⁻³ and 1.1 × 10⁻³. Switching on at $a=10^{-3}$ or $0.03$ gives nearly the same limit as $0.01$.

The limit for the late switch-on is mostly set by the prior. The same $\chi^2$ curve gives 1.2, 1.7 or 2.2 × 10⁻³ if the logarithmic prior starts at 10⁻¹³, 10⁻⁸ or 10⁻⁵, and 3.3 × 10⁻³ for a flat prior. At B's $c_2$ its $\chi^2$ is only 0.3 above that of $c_2=0$.

The 2019 code also contains a wrong factor in the time derivative of the expansion rate. [`published_limit/eftcamb_patch/`](published_limit/eftcamb_patch) corrects it. With the patch the two limits become 3.9 × 10⁻³ and 7.7 × 10⁻⁴ (emulator, no direct runs). The switch-on time remains the larger effect.

**Open:**

- The run files of the published analysis are not public. Only its authors can say which setting was used.
- The published chains are flat in $\log_{10}$ of the coupling. The public package does not offer this, so the authors probably used a modified version.
- The published rows for Planck+BICEP2/Keck alone fit neither switch-on time.
- The published differences in the information criterion (3.7 to 6.1) are not explained; I get 0.5 to 1.0 with the switch-on at 0.01.
- The curves in the published figure need a switch-on at $a\lesssim10^{-5}$, not at 0.01.
- The agreement in $H_0$ and $\sigma_8$ is weak evidence, because fits without modified gravity give almost the same values.

The published limit is neither used against B nor called wrong.

## 2. IceCube flavours and the loop term

- **The logarithm was too large.** In the loop of ordinary neutrinos with $S$, the logarithm at 100 TeV is 14.6, not 18.2. The loop term there is about 600 times the oscillation term, not 760. The energy where both are equal is 3.7 TeV, not 3.6 TeV. The atmospheric limit on $\delta$ moves from 0.059 to between 0.062 and 0.074.
- **The critical value stays, with a new definition.** $c_{\rm crit}=1.5\times10^{-28}$ at $\delta=0.01$ is now the published limit times the factor by which the loop term weakens it (740 to 760, found with my own likelihood). The older definition at one energy gives 1.2 × 10⁻²⁸ with the corrected logarithm. My likelihood alone gives about 4 × 10⁻²⁸. I take the value as uncertain by a factor of about three.

| $\delta$ | 2 × 10⁻⁶ | 10⁻⁵ | 10⁻⁴ | 10⁻³ | 0.01 | 0.05 |
|---|---|---|---|---|---|---|
| $c_{\rm crit}$ | 2.4 × 10⁻³¹ | 3.8 × 10⁻³¹ | 1.9 × 10⁻³⁰ | 1.6 × 10⁻²⁹ | 1.5 × 10⁻²⁸ | 6.8 × 10⁻²⁸ |

- **Cut-offs.** $\Lambda=5\times10^{10}$ GeV (A) and $2\times10^{10}$ GeV (B; unrounded 1.6 × 10¹⁰) hold to about a factor of two. They assume that the loop term is not cancelled. If it is reduced by a factor $r$, they fall as $\sqrt r$.
- **Counterterm.** A constant counterterm cannot cancel the loop at all energies. For the best cancellation $c_{\rm crit}$ falls to a few 10⁻³⁰, comparable to the value of A at $\Lambda=10^{10}$ GeV, so A would then be at the limit. (The saved `final_table.out` finds 8.3 × 10⁻³⁰ and says that A "passes even at the best constant cancellation". The second run finds 2.2 to 3.0 × 10⁻³⁰. The papers therefore do not claim that A passes.)
- **Other sources.** If the sources emit only muon neutrinos (0:1:0), the limit is about five times stronger. B would then need $\Lambda$ below about 7 × 10⁹ GeV and fails at 10¹⁰ GeV.

**Open:** my likelihood finds the best-fit flavours 0.20 : 0.40 : 0.40 (published 0.20 : 0.39 : 0.42), but its limit on $c$ without the loop term is about 2.5 times weaker than the published one. For operators of dimension 5 to 8 it is 19 to 50 times weaker, and I do not understand why. IceCube searched only for positive $c_{\tau\tau}$; the reference case of the gravity paper gives a negative one.

## 3. Negative energies

- **Regular.** The energy $E$ never stands in a denominator of the equations solved. The code divides by the relic $\rho$ and $\rho+P$ only in output variables, where the factor cancels. With the metric taken from CLASS, a second way of integrating the relic equations gives the same density and momentum of the relics to about 1.3 × 10⁻³ or better through the zero crossings, if enough multipoles are kept. At the smallest scale tested ($k=0.05$/Mpc) the density differs by 3.5 × 10⁻³ today, and the relics' anisotropic stress, which is very small there, agrees only to some per cent below redshift 31 and not today. Other grids and tolerances change the spectra by less than 5 × 10⁻⁴, except a deliberately coarse grid of 6 momenta (8 × 10⁻⁴).
- **The total stays positive.** The relics alone have $\rho<0$ below redshift 41 (B) or 3.4 (A), and $\rho+P<0$ below 31 (B) or 2.3 (A). They lower the total $\rho+P$ by at most 0.5% (B) or 0.05% (A).
- **The relics stay on their branch.** For momenta $q\ge0.01\,T_\nu$ the expansion moves them to the other branch with a probability below 10⁻⁴¹.
- **The empty states are not filled** by the weak interaction. In the age of the universe this gives about 10⁻³⁵ (A) or 10⁻²⁸ eV⁴ (B), from $G_F^2m'^9t_0$; earlier versions wrote $m'^{10}$. A filled pocket acts as a cosmological constant if it is kept filled at fixed physical $p_F$. Expansion alone does not do this.
- **Pair creation** by density waves is below 10⁻¹⁹ per mode for wavelengths of a kiloparsec or more. **Open:** shorter scales were not computed.

## 4. No relic $S$: a condition on reheating

**This is an extra premise that earlier versions did not state.** If $S$ was once in thermal equilibrium, it adds $\Delta N_{\rm eff}=0.09$ (A) or 0.14 (B). Mixing alone makes very little: about 5 × 10⁻⁹ (A) or 2 × 10⁻⁷ (B) of the equilibrium number. Unknown physics at the scale $\Lambda$ can make more. $\Delta N_{\rm eff}<0.05$ then requires $T_{\rm RH}$ below (B, in GeV):

| $\Lambda$ [GeV] | dimension 6, $C=1$ | dimension 6, $C=1/16\pi^2$ | dimension 8, $C=1$ |
|---|---|---|---|
| 10⁹ | 7.5 × 10⁵ | 2.2 × 10⁷ | 2.6 × 10⁷ |
| 10¹⁰ | 1.6 × 10⁷ | 4.7 × 10⁸ | 3.6 × 10⁸ |
| 2 × 10¹⁰ | 4.1 × 10⁷ | 1.2 × 10⁹ | 8.0 × 10⁸ |
| 5 × 10¹⁰ | 1.4 × 10⁸ | 4.0 × 10⁹ | 2.3 × 10⁹ |
| 10¹² | 7.5 × 10⁹ | 2.2 × 10¹¹ | 7.0 × 10¹⁰ |

Assumed: equal coefficients $C$ for all 45 Weyl fermions, three $S$, instantaneous reheating. Entries above $\Lambda/10$ are only indicative. At $\Lambda=2\times10^{10}$ GeV no condition is left if $C<9\times10^{-5}$ (dimension 6) and $1.3\times10^{-5}$ (dimension 8). Graviton exchange alone gives $\Delta N_{\rm eff}\approx8\times10^{-14}\,(T_{\rm RH}/10^{15}\,{\rm GeV})^3$. From below, nucleosynthesis and the CMB require 4 to 6 MeV.

If $S$ is thermal after all, the best fit of B gets worse by 0.3 in $\chi^2$ (CMB+DESI) or 5.4 (Planck+ACT+DESI). In the second combination, A would then probably lie outside the 95% range of the family, as B does now. I have not fitted this case directly.

**Open:** operators of dimension 6 with a single $S$ exist and were not computed. The khronon rate is an estimate. Loop-induced speed shifts are by power counting only.

## 5. Input numbers

Tables of all inputs with their sources: [`inputs_theory_gravity/audit.md`](inputs_theory_gravity/audit.md) and [`inputs_fit/audit.md`](inputs_fit/audit.md).

- The Standard Model couplings quoted "from memory" agree with arXiv:1307.3536 and arXiv:2009.04851 to 0.7% or better. No $\Lambda$ changes by more than 0.3%.
- The reduced Planck mass 2.4 × 10¹⁸ GeV is kept. The precise value 2.435 × 10¹⁸ GeV raises every $\Lambda$ by 1.5%.
- The $\chi^2$ of the ACT spectra here (151.99 and 157.52) is about 9.8 higher than in the text of the ACT paper (142.2 and 147.7), but agrees with the fits that ACT released (151.96 and 157.38).
- DES cosmic shear with the neutrino mass fixed as in the other surveys moves the $S_8$ comparison of B to +3.9, +3.1 and +1.6 in $\chi^2$ against the three reference models.
- [arXiv:2609.40176](https://arxiv.org/abs/2609.40176): the variant that applies to a khronon gives $c_2=(3.9\pm1.3)\times10^{-3}$, 2.9 σ. The papers quoted only the 3.3 σ of another variant.
- The released DESI covariance is about 6% wider than the printed table in one redshift bin and 1 to 2% in the others. This changes $\chi^2$ differences by at most 0.3 (without refitting).

## Which script gives which number

`.out` files are the saved output. Paths are relative to this folder.

| Number | Script → output |
|---|---|
| Table of point 1 | `published_limit/posts.py`, `batch.py` → `published_limit/post/*.json`. Names: neutrinos, switch-on (`early` 10⁻⁸, `mid` 10⁻³, `late` 0.01, `…fix` with the patch), data, model. `lc2_95` is log₁₀ of the limit; the table rounds it to two decimals first. `DIC` is the information criterion |
| Direct runs of the code | `published_limit/t_direct.py`, `t_rew.py` → `t_rew_early.out`, `t_rew_late.out` |
| Calculation without emulator | `checks/published_limit/indep2.py` → `prof2_*.json`; `limit.py` → `limit.out`; `prior.py` → `prior.out` (dependence on the prior) |
| Published figure | `published_limit/t_fig1.py`, `checks/published_limit/hmodels.py` |
| Stability cuts are not the cause | `checks/published_limit/stab.sh`, `stab2.sh` |
| Effect of the patch on spectra | `published_limit/t_fix.py` |
| Corrected logarithm, 3.7 TeV, limit on $\delta$ | `icecube/loop.py`, `side.py`; `checks/negative_energy/v3_ice.py` |
| $c_{\rm crit}$, cut-offs, sources, counterterm | `icecube/scan.py` → `scan_*.npz` → `final_table.py`; `toy.py`; `checks/negative_energy/v3_ice.py`, `v4_counter.py` |
| Table of $c_{\rm crit}$ for other $\delta$, reduction factor $r$ | `edit_gravity/ccrit_table.py` |
| Test of my IceCube likelihood | `icecube/validate_limit.py`, `validate_dims.py` |
| Grids and tolerances | `negative_energy/n1_class_runs.py` |
| Branch crossing, energy conditions, pocket | `negative_energy/n2_quantum.py`, `n4_energy_conditions.py`, `n5_pocket.py`; `checks/negative_energy/v1_ne.py` |
| Integration with the metric from CLASS | `negative_energy/n3_crossing.py` |
| $S$ from mixing | `reheating/ew.py`; `checks/negative_energy/v2_reheat.py` |
| $T_{\rm RH}$ table | `reheating/rates.py`, `trh.py`; `checks/negative_energy/v2_reheat.py` |
| Khronon rate | `reheating/khronon.py` |
| Fits with thermal $S$ | `reheating/thermalS_fits.py` → `reheating/fits/`; `shift.py` |
| Standard Model inputs, Planck mass | `inputs_theory_gravity/scripts/sm_inputs.py`, `compare_rerun.py` |
| ACT, DESI, DES | `inputs_fit/scripts/act_offset.py`, `desi_cov.py`, `s8_conv.py` |

## Limits of the checks

- The second run did not repeat the full IceCube likelihood, the integration with the metric from CLASS, the khronon rate or the PDG 2026 values.
- In its calculation for point 1 the second run did not include BICEP2/Keck, the full DES likelihood or a neutrino mass.

## Running it

Python packages as in [`requirements.txt`](../requirements.txt). Run each script from its own folder. These need no downloaded data: `checks/negative_energy/*.py`, `edit_gravity/ccrit_table.py`, `icecube/loop.py`, `side.py`, `final_table.py`, `negative_energy/n2`, `n4`, `n5`, `inputs_theory_gravity/scripts/*.py`, `checks/published_limit/limit.py` and `prior.py`, and all of `reheating/` except `bbn.sh` and `thermalS_fits.py`.

The fits need the setup of [`cosmology/`](../cosmology). In `published_limit/`, run `run_design.sh` and then `run2.sh` to `run6.sh`. `bk15.py`, `bk_ab.py` and `sn_fit.py` make the input files for BICEP2/Keck and the supernovae; `sn_fit.py` needs the emulator runs of `run_design.sh`. This takes many CPU hours. The scripts were cleaned of local paths after the runs. The scripts that need no data were then run again and gave the same output.

## Left out, and where to get it

| Left out | Source |
|---|---|
| EFTCAMB and EFTCosmoMC | <https://github.com/EFTCAMB> (EFTCAMB commit `c08ea08`). Expected in `published_limit/public_code/`: `EFTCosmoMC`, `src_c08ea08`, and `src_hdotfix` with the patch |
| BICEP2/Keck 2015 and DES Y1 data | included in EFTCosmoMC (`data/BK15`, `data/DES`) |
| IceCube HESE 7.5-year data and simulation, and the templates made from it | <https://github.com/icecube/HESE-7-year-data-release>, to be placed in `icecube/src/hese/`; `icecube/hese_build.py` makes the templates |
| Flavour contours of IceCube | sources of arXiv:2510.24957, arXiv:2612.41336 and arXiv:2011.03561 |
| Planck, DESI, ACT and supernova data | see [`cosmology/README.md`](../cosmology/README.md) |
| ACT DR6 chains | <https://lambda.gsfc.nasa.gov/product/act/act_dr6.02/> |
| Published curves read from the figure of arXiv:2005.14705 | the paper itself |
| Own chains, emulator runs and simulated short chains (about 400 MB) | made by the scripts above |

## Licences

As in the [main README](../README.md#licences), with one exception: `published_limit/eftcamb_patch/horava_hdot.patch` changes a file of EFTCAMB, copyright by the EFTCAMB authors. It falls under the **GNU General Public License, version 3 or later**, like EFTCAMB. The text of version 3 is in [`cosmology/class_patch/COPYING`](../cosmology/class_patch/COPYING). The patch is not made or endorsed by the EFTCAMB authors. If you use EFTCAMB, follow its citation request.
