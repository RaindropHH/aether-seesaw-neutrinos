# Patch for CLASS v3.4.5

`aether_class_v3.4.5.patch` adds to CLASS

- the relic neutrinos of the aether seesaw (dispersion relation, background, perturbations), and
- khronometric gravity with coupling `c2`, in the limit `c13=0`, `c14 -> 0`.

It changes 13 files. The equations are in `../equations.md`; comments in the code call this file `cosmology_fit/equations.md`. The patch was made on 25 December 2026 and applies to the public release **v3.4.5** (commit 9c8c7f6f) only.

## Apply and build

```
git clone --branch v3.4.5 --depth 1 https://github.com/lesgourg/class_public.git class_aether
cd class_aether
git apply ../class_patch/aether_class_v3.4.5.patch
../setup/build_class.sh .
```

Run this inside `cosmology/`. Without git, use `patch -p1 < ../class_patch/aether_class_v3.4.5.patch`. The build needs `make`, a C compiler, the Python headers and the Python packages numpy, scipy, Cython, setuptools and PyYAML (`pip install numpy scipy cython setuptools pyyaml`).

## New input parameters

| Name | Meaning |
|---|---|
| `ae_c2` | coupling `c2`; 0 gives general relativity |
| `ae_delta` | `delta`, excess speed of the hidden fermion (default 0.01) |
| `ae_mu0sq` | `mu_0^2` in eV^2; switches the relics on. Use `N_ncdm=3`, or `N_ncdm=1` for one species of weight 3 with the mean `m'` |
| `ae_mprime` | alternative to `ae_mu0sq`: list of `m'` in eV |

Benchmark B: `ae_mu0sq=0.1`, `ae_delta=0.01`, `N_ncdm=1`, `ae_c2` above the stability bound (about `2.47e-3`). CLASS stops with an error if `ae_c2` is below the bound. `source/input.c` in the patch lists all options.

## Licence

CLASS is free software under the GNU Lesser General Public License, version 3 or later. Its authors are J. Lesgourgues, T. Tram, N. Schöneberg and co-authors. This patch is a modification of CLASS and falls under the same licence, not under the MIT licence of the rest of the code. The licence texts are in `COPYING.LESSER` and `COPYING`, copied from CLASS v3.4.5. The patch was developed with AI (Claude) and comes without any warranty. It is not made or endorsed by the CLASS authors. Please do not report problems with it to them.

If you use it, follow the citation request in the CLASS README (at least D. Blas, J. Lesgourgues, T. Tram, *CLASS II: Approximation schemes*, arXiv:1104.2933).
