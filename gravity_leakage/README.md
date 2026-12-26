# Leakage of Lorentz violation through gravity

Code of the paper `../papers/gravity_leakage/gravity_leakage.pdf`.

| Folder | Content |
|---|---|
| `calc_covariant/` | Method 1: covariant graviton–aether propagator and matter loops |
| `calc_physical/` | Method 2: physical polarisations and residues; strong coupling |
| `calc_hidden/` | Loops of the hidden fermion, running of couplings |
| `combined/` | Comparison of the two methods, aether loops, scans |
| `limits/` | Experimental limits (`limits.csv`) and derived limits |
| `final/` | Hand derivation checked symbolically (`derivation_check.py`), tables and figures of version 1 |
| `fast_mode/` | New in version 2: khronon, and vector with a fast spin-1 wave; Figures 2 to 5 |
| `referee_calculation/`, `referee_interpretation/` | Checks made by separate runs of the AI system |

Figures go to `../papers/gravity_leakage/figures`. `combined/figs.py` and the older parts of `final/figs2.py` belong to version 1.

**Pickles.** Some scripts read small intermediate sympy results (`*.pkl`), which are not in the repository. `./rebuild_pickles.sh` makes them again. They are needed by `combined/compare.py`, `fast_mode/matter_c1.py`, Figure 1 in `final/figs2.py`, and the later steps of `calc_covariant/` and `calc_physical/`.

Run each script from its own folder.
