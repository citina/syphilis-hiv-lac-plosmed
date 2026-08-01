# Syphilis–HIV microsimulation for Los Angeles County: diagnosis and DoxyPEP interventions

Code and data release accompanying:

> **Evaluating Diagnosis and DoxyPEP Interventions for Syphilis–HIV Co-infection in Men Who Have Sex with Men in Los Angeles County.** Liang C, Miyashita Ochoa A, Avendaño AC, Carlos-Henderson J, Lising L, Rohde Bowers J, Kulkarni S, Poortinga K, Sey K, Tolentino J, Pérez MJ, Holloway IW, Suen S. *PLOS Medicine* (under review).

This repository contains the microsimulation model, the post-processing code, and the
aggregate data underlying every figure and table in the manuscript.

## Layout

| Path | Contents |
|---|---|
| `data_release/` | Aggregate data underlying each figure/table, one folder per item, with a full **file → figure/table** map in [`data_release/README.md`](data_release/README.md). |
| `pipeline/` | MATLAB microsimulation core (model, calibration, initial-population construction, HPC job scripts). Entry points: `setup_project.m`, `project_paths.m`, `simulation/`. |
| `analysis/` | Python/R post-processing that turns simulation outputs into the figures and tables. Shared modules: `path_config.py`, `plot_config.py`, `py_cost.py`. |

## Reproducing the results

1. **Simulate** (MATLAB R2024a). From `pipeline/`, run `setup_project.m`, then the scenario
   jobs in `simulation/` (300 iterations per scenario). Outputs are written under
   `results/runs/<scenario>/`.
2. **Post-process** (Python 3, `numpy`/`pandas`/`matplotlib`; R with `dplyr`/`tidyr`/`xlsx`/`here`).
   Run the scripts in `analysis/` listed against each item in `data_release/README.md`.
   Scripts locate results via `analysis/path_config.py`; override the results location with the
   `SYPHILIS_RESULTS_ROOT` environment variable if needed.

The files in `data_release/` are the outputs of step 2 and reproduce the manuscript figures/tables directly.

## Key conventions
- 300 iterations/scenario; 95% uncertainty intervals from 500 bootstrap resamples.
- Analysis period 2027–2035; base transmission intensity 0.086, higher-intensity sensitivity 0.088.
- Economic analysis from the public-health-department perspective = 10% of total costs
  (uncompensated-care share); see the cost note in `data_release/README.md`.

## Data availability / restriction
Only **aggregate model outputs** are shared here. The model was calibrated to **individual-level
HIV/STI surveillance data** from the Los Angeles County Department of Public Health, which are
confidential and are **not** included in this repository. Qualified researchers may request those
data from the LAC DPH Division of HIV and STD Programs; contact information is available on the
Division's official Los Angeles County Department of Public Health HIV/STD surveillance website.
Access is subject to a data use agreement and applicable approvals (see the manuscript Data
Availability Statement).

## License
- Code (`pipeline/`, `analysis/`): **MIT License** — see [`LICENSE`](LICENSE).
- Data (`data_release/`): **Creative Commons Attribution 4.0 (CC BY 4.0)** — see [`data_release/LICENSE`](data_release/LICENSE).

## Citation
Please cite the manuscript above. Repository metadata is in `CITATION.cff`; the archived
version is available via the Zenodo DOI listed there once minted.
