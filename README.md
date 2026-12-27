# Aether seesaw: neutrino oscillation without neutrino mass

A theory of neutrino oscillation in which neutrinos have no mass in vacuum, with the papers, the code and the fit results.

Author: **RaindropHH**

> **This is an exploratory theory, developed with AI (Claude). It has not been peer reviewed and may contain errors. Current data do not rule it out, but do not favour it either. Corrections are welcome.**

"Referee" in the papers, file names and reports means another run of the AI system. It does not mean an independent scientist. No human expert has checked this work.

## The idea

Ordinary neutrino oscillation is explained by small masses: the phase between two mass states grows as $\Delta m^2 L/2E$, where $L$ is the distance and $E$ the energy. This theory gets the same $L/E$ law without a mass.

- The three known neutrinos $\nu$ mix with hidden particles $S$ that feel no Standard Model force. The mixing energy $m'$ does not depend on the neutrino energy.
- $S$ moves slightly faster than light, with speed $1+\delta$ in units of the speed of light. Its energy at momentum $p$ therefore differs from that of $\nu$ by $\delta\,p$.
- The mixing is allowed only because the vacuum contains a preferred time direction, a unit vector field $u^\mu$. In the frame where $u^\mu$ is at rest, a neutrino with momentum $p$ obeys

```math
E\begin{pmatrix}\nu\\ S\end{pmatrix}=\begin{pmatrix}p+V & m'^{\dagger}\\ m' & (1+\delta)\,p\end{pmatrix}\begin{pmatrix}\nu\\ S\end{pmatrix}
\quad\Longrightarrow\quad
H_{\rm eff}\simeq p+V-\frac{m'^{\dagger}m'}{\delta\,p}
```

Here $V$ is the usual matter potential and $m'$ is a $3\times3$ matrix ($2\times3$ for benchmark A, which needs only two $S$ fields). A constant coupling divided by an energy gap that grows with $p$ gives a term that falls as $1/p$. This is the same form as a mass-squared term,

```math
\frac{M^2}{2p}\quad\text{with}\quad M^2=-\frac{2}{\delta}\,m'^{\dagger}m' ,
```

but for $\delta>0$ it is *negative or zero*, conserves lepton number and does not flip helicity. In flight it acts as an effective negative mass-squared. "Without mass" means that there is no Dirac or Majorana mass term and no energy gap.

**The word "aether"** has its modern meaning here: the unit timelike vector field $u^\mu$ of Einstein–aether and khronometric gravity, which marks a preferred frame. It is not the nineteenth-century medium for light.

## Main results

**Oscillations.** The theory is built to match oscillation data, so agreement is not evidence for it. In a combined fit to JUNO, Daya Bay, KamLAND, IceCube DeepCore and solar data its $\chi^2$ differs from that of ordinary massive neutrinos by at most 0.012. Mixing angles and splittings are inputs.

**Cosmology.** Relic neutrinos in this theory carry a small negative energy shift. They also make the preferred frame unstable unless a coupling $c_2$ between $u^\mu$ and gravity exceeds a lower bound. Two benchmarks are used, both with $\delta=0.01$. They differ in a common offset $\mu_0^2$ of the mass-like terms, which oscillations cannot see: A has $\mu_0^2=0$ and B has $\mu_0^2=0.1\ {\rm eV}^2$.

| Lower bound on $c_2$ | Benchmark A | Benchmark B |
|---|---|---|
| $u^\mu$ is the gradient of a time function (a "khronon") | $2.80\times10^{-4}$ | $2.47\times10^{-3}$ |
| $u^\mu$ is a general vector, second coupling $c_1\to0$ | $3.58\times10^{-4}$ | $3.49\times10^{-3}$ |
| $c_1$ a general vector needs if $c_2$ is at the khronon bound | about $2.9\times10^{-5}$ | about $3.5\times10^{-4}$ |

The fit uses the cosmic microwave background (CMB), baryon acoustic oscillations (BAO) from DESI DR2, and in some combinations supernovae. Benchmark B must be compared with four models without the seesaw, because it can gain from massless neutrinos or from the new gravity alone. The table gives the best-fit $\chi^2$ relative to standard cosmology with a neutrino mass of 0.06 eV. Lower is better.

| Model | extra fitted parameters | CMB + DESI (baseline) | CMB alone | Planck+ACT + DESI |
|---|---|---|---|---|
| 1. Standard, one neutrino of 0.06 eV | 0 | 0 | 0 | 0 |
| 2. Standard, massless neutrinos | 0 | −5.60 | −0.90 | −4.16 |
| 3. Massless neutrinos + free $c_2$ | 1 | −10.84 | −3.11 | −6.58 |
| 4. 0.06 eV neutrino + free $c_2$ | 1 | −10.27 | −2.87 | −6.14 |
| **Benchmark B**, $c_2$ at its bound | 0 (three values chosen) | **−9.41** | **−2.69** | **−3.02** |
| Benchmark A, $c_2$ at its bound | 0 (three values chosen) | −7.12 | −1.55 | −5.17 |

"CMB" is Planck (2018 low multipoles, CamSpec NPIPE) and ACT DR6 lensing. "Planck+ACT" is ACT DR6 combined with a cut of the Planck data. The "chosen values" are $\delta$, $\mu_0^2$ and $c_2$. Differences below about 0.5 are not interpreted. Source: [`cosmology/final/final_numbers.json`](cosmology/final/final_numbers.json).

What this says:

- **B is not preferred.** The same gravity with ordinary neutrinos (models 3 and 4) fits better in the baseline. Of B's gain of 9.4, a part of 5.6 comes from massless neutrinos in general.
- **B is not excluded by the baseline data.** But in 7 of the 22 combinations of CMB and lensing likelihoods tried with DESI, it lies outside the 95% range of its own family of models.
- **$c_2$ is not detected.** The preference for $c_2>0$ is 1.3 to 2.4 σ for massless neutrinos and 2.3 to 3.2 σ for 0.06 eV neutrinos, depending on the likelihoods (with DESI). It cannot be told apart from known mild anomalies in the CMB lensing signal. Another group, using additional CMB data from SPT, finds 3.3 σ for the same kind of change with 0.06 eV neutrinos ([arXiv:2609.40176](https://arxiv.org/abs/2609.40176)); that was not tested here. In the variant of their model that applies to a khronon it is 2.9 σ.
- **A cannot be told apart** from massless neutrinos with the same gravity.
- A published upper limit on $c_2$ ([arXiv:2005.14705](https://arxiv.org/abs/2005.14705)) is about nine times stronger than the one found here with nearly the same data. A likely reason, not confirmed, is a default setting of the public code EFTCAMB, which keeps the perturbations of general relativity until the scale factor $a=0.01$. The limit is neither used against B nor called wrong. Details: [`review_response/`](review_response).

## What the theory costs

- **A preferred frame.** Exact Lorentz invariance is given up.
- **A hidden particle that is faster than light.** Causality holds only with respect to the time defined by $u^\mu$.
- **Tuned couplings.** The gravitational couplings must obey $c_{13}\ll c_{14}\ll c_2$ (where $c_{13}=c_1+c_3$ and $c_{14}=c_1+c_4$ are combinations of the four couplings of $u^\mu$). This pattern is chosen, not explained. $\delta$ and $\mu_0^2$ are free inputs too.
- **No relic $S$ particles.** The cosmological results assume that the early universe did not produce them. This limits how hot the universe may have been after inflation (the reheating temperature), depending on unknown physics at high energy. Versions of the papers before 27 December 2026 did not state this condition. Numbers: [`review_response/`](review_response).
- **Leakage through gravity is undecided.** Graviton loops can pass the Lorentz violation on to ordinary matter, where it is tightly limited. A one-loop calculation neither excludes the theory nor shows that it survives. The answer depends on unknown physics at high energy.
- **No high-energy completion** is known.
- **More parameters and no better fit.** Ordinary neutrino mass remains the simpler explanation.

It can be tested: it predicts a zero or negative effective mass-squared in beta decay, no neutrinoless double beta decay, and no positive neutrino mass signal in cosmology. A positive neutrino mass, confirmed in a way that does not depend on the cosmological model, would rule it out.

## Formally checked parts

The folder [`lean/`](lean) contains proofs of core mathematical steps of the theory paper, checked by the program Lean 4: the two no-go claims (one of them only from its spectral formula onward), the absence of an energy gap, the steps from the field equations to the $1/p$ Hamiltonian and its oscillation formula, the beta decay sum rule, and the algebra behind the bound on $c_2$. They show that these conclusions follow from the stated assumptions. They do not show that the assumptions are true, and they do not cover the Lagrangian, loops, general relativity or any comparison with data. Statements and proofs were written by the AI, and only the AI has checked that they say the same as the paper. The work led to several corrections of wording and conditions (version 3.1 of the paper). Details, and how to check it yourself: [`lean/README.md`](lean/README.md).

## Prior work

The core Hamiltonian is not new.

- K. Labe, [arXiv:1008.0105](https://arxiv.org/abs/1008.0105) (2010): the "tricycle" model, with the same core Hamiltonian and the same $1/E$ mechanism.
- V. A. Kostelecký and M. Mewes, [hep-ph/0308300](https://arxiv.org/abs/hep-ph/0308300) and [hep-ph/0309025](https://arxiv.org/abs/hep-ph/0309025): Lorentz violation in neutrinos and the Lorentz-violating seesaw.
- T. Jacobson and D. Mattingly, [gr-qc/0007031](https://arxiv.org/abs/gr-qc/0007031): gravity with a dynamical preferred frame. The khronon: D. Blas, O. Pujolàs and S. Sibiryakov, [arXiv:1007.3503](https://arxiv.org/abs/1007.3503).
- J. Leite, [arXiv:1612.08370](https://arxiv.org/abs/1612.08370): neutrino masses and mixing from Lorentz violation, and Lorentz violation passed from gravity to matter. There the mechanism generates a mass.

The combination studied here is the massless, lepton-number-conserving Lagrangian, its loop terms, the stability bound from relic neutrinos and the cosmological fit. We did not find this combination in a limited search. No complete survey was made, so this is not a firm claim of novelty. The theory paper has a longer list.

## What is in this repository

| Folder | Content |
|---|---|
| [`papers/`](papers) | Three papers: PDF, LaTeX source and figures. Start with `theory_final`. |
| [`code/`](code) | Exact oscillation code, fits to oscillation data, loop estimates, beta decay, supernovae, stability bounds, figures of the theory paper |
| [`gravity_leakage/`](gravity_leakage) | One-loop graviton calculation, done by two methods, with limits and figures |
| [`cosmology/`](cosmology) | Equations, patch for the CLASS code, independent solver, fits, validation, AI referee checks, all fit results |
| [`lean/`](lean) | Computer-checked proofs (Lean 4) of core mathematical steps of the theory paper |
| [`review_response/`](review_response) | Calculations made to answer comments on the papers: the published limit on $c_2$, IceCube flavours, negative energies, reheating, sources of the inputs. What came out and what remains open |
| [`data/`](data) | Only the list of sources. No data files of the experiments are included. |

Each folder has its own README. `.out` files are the saved output of the script with the same name. The papers use some paths of the working folder; [`papers/README.md`](papers/README.md) translates them.

**Left out:** the Markov chains, the emulator training runs, pickles and large arrays (about 1 GB), installed software, CLASS and EFTCAMB themselves, all downloaded data and other people's papers. Older drafts are not included either.

## How to rerun

Python 3.11 was used. Nothing needs to be installed beyond:

```
pip install -r requirements.txt
```

These run without any downloaded data. Run each script from its own folder:

```
cd code            && python tests.py            # solver checks
cd code            && python rev3_bounds.py      # stability bounds on c2
cd gravity_leakage/final     && python derivation_check.py   # hand derivation, symbolic
cd cosmology/derive_covariant && python check1_action.py     # field equations from the action
cd cosmology/paper && python figs.py             # figures of the cosmology paper
```

The oscillation fits (`code/scans.py`) need the public data listed in [`data/SOURCES.txt`](data/SOURCES.txt). The cosmological fits need CLASS v3.4.5 with the patch, plus the likelihood packages listed in [`cosmology/README.md`](cosmology/README.md). A full rerun of the cosmological fits takes many CPU hours.

To compile a paper, run `pdflatex` two or three times in its folder.

## Data sources

Oscillation data: KamLAND, Daya Bay, JUNO, IceCube DeepCore, the Honda flux tables and the BS2005 solar model. Cosmology: Planck, ACT DR6, DESI DR2, Pantheon+ and DES supernovae. The official address of each is in [`data/SOURCES.txt`](data/SOURCES.txt) and [`cosmology/README.md`](cosmology/README.md). Please cite the experiments, not this repository, for their data.

Some published measured values do appear here: as points in figures, typed into scripts and tables with their source (for example the DESI BAO values and the S8 values), and in `cosmology/fit_profiles/residuals.npz` (binned Planck and ACT residuals, CMB lensing band powers and DESI DR2 distances, used for one figure). A few values were read from the figures of arXiv:2005.14705 for comparison.

## Licences

- Own code, including the Lean files: [MIT](LICENSE).
- Papers, figures, documentation and result tables: [Creative Commons Attribution 4.0](LICENSE-docs) (CC BY 4.0). This does not cover measured values and curves published by others, which are quoted for comparison and belong to their sources.
- `cosmology/class_patch/`: a change to CLASS by J. Lesgourgues, T. Tram and co-authors. It falls under the licence of CLASS, the [GNU LGPL, version 3 or later](cosmology/class_patch/COPYING.LESSER), and not under MIT.
- `review_response/published_limit/eftcamb_patch/horava_hdot.patch`: a small change to EFTCAMB, copyright by the EFTCAMB authors. It falls under the licence of EFTCAMB, the [GNU GPL, version 3 or later](cosmology/class_patch/COPYING), and not under MIT.

If you use the patched CLASS, please follow the citation request of the CLASS authors.

## Errors and corrections

Please open an [issue](https://github.com/RaindropHH/aether-seesaw-neutrinos/issues). Useful details are the paper and equation number, or the file and line, and why it is wrong. Reports that the theory is excluded, or that part of it was published before, are as welcome as bug reports.
