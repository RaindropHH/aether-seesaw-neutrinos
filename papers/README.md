# Papers

| Folder | Title | Version |
|---|---|---|
| `theory_final/` | Neutrino oscillation with zero vacuum mass: the aether seesaw | version 3.2, 27 December 2026 |
| `gravity_leakage/` | Does Lorentz violation leak through gravity? A one-loop calculation for the aether seesaw | version 3, 27 December 2026 |
| `benchmark_b_fit/` | Do cosmological data allow neutrinos with zero vacuum mass? | version 2, 27 December 2026 |

Each paper contains a list of the changes from its previous version. The calculations behind the changes of 27 December are in [`review_response/`](../review_response).

Author: RaindropHH. Developed with AI (Claude), not peer reviewed. "Referee" means another run of the AI system.

Compile: run `pdflatex <name>.tex` three times in the folder of the paper. Only standard LaTeX packages are needed.

## File names used in the papers

The papers were written in a working folder with slightly different names.

| In the papers | In this repository |
|---|---|
| `cosmology_fit/` | `cosmology/` |
| `class_aether/`, git tag `aether-validated` | CLASS v3.4.5 plus `cosmology/class_patch/aether_class_v3.4.5.patch` |
| `paper/figs.py` | `cosmology/paper/figs.py` |
| `lv_direction/bounds.py` | `code/lv_direction/bounds.py` |
| `review_response/verify_negative_energy/` | `review_response/checks/negative_energy/` |
| `review_response/verify_published_limit/` | `review_response/checks/published_limit/` |
| `versions/theory_final_v1.tex` | not included (older draft) |

"This folder" in the theory paper means the top level of this repository.
