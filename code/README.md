# Oscillations, loops and laboratory tests

| File | Content |
|---|---|
| `core.py` | Exact evolution of the 6×6 system, matter effect, Earth model. All other scripts import it. |
| `tests.py` | Checks of the solver against independent methods |
| `data_fits.py`, `scans.py`, `exponent_*.py`, `rev_fits.py` | Fits to JUNO, Daya Bay, KamLAND, DeepCore and solar data. **Need data**, see `../data/SOURCES.txt`. |
| `solar_evolution.py` | Step-by-step evolution through the Sun. **Needs the solar model table.** |
| `katrin.py` | Tritium beta decay |
| `rev_loops.py` | Loop term, flavour alignment, supernova estimate |
| `rev_tilt.py`, `rev3_bounds.py` | Stability bound on `c2`. `rev3_bounds.py` replaces the `c2` values of `rev_tilt.out`. |
| `rev_cosmo.py` | Early background-only cosmology. Superseded by `../cosmology`. |
| `figures.py` | Figures of the theory paper. Writes into `../papers/theory_final/figures`. Some figures need the data. |
| `lv_direction/`, `early_checks/` | First exploratory calculations, kept because the paper cites one of them. `early_checks/refractive_numerics.py` concerns a rejected alternative (refraction on dark matter). |

`mu0^2` in the code is the offset called $\mu_0^2$ in the papers, `lnL` is $\ln(\Lambda/\mu)$, `delta` is $\delta$. Units are eV and 1/eV unless stated.

Two warnings from the paper: the fits in `scans.out` with a loop term used an old cut-off, and `rev_fits.out` replaces them. Section 2 of `rev_loops.out` still prints old power-counting estimates, which the gravity paper replaces.

Some scripts use many processes (`scans.py`, `exponent_*.py`). Change the pool size in the script to fit your machine.
