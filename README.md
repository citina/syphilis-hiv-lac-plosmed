# Syphilis-HIV microsimulation for Los Angeles County: screening and DoxyPEP interventions

Code and data release accompanying:

> **Evaluating Screening and DoxyPEP Interventions for Syphilis-HIV Co-infection in Men Who Have Sex with Men in Los Angeles County.** Liang C, Miyashita Ochoa A, Avendaño AC, Carlos-Henderson J, Lising L, Rohde Bowers J, Kulkarni S, Poortinga K, Sey K, Tolentino J, Pérez MJ, Holloway IW, Suen S. *PLOS Medicine* (under review).

This repository contains the individual-level microsimulation model, its calibration, the post-processing code, the
notebooks that draw every figure and table, and the aggregate model outputs underlying every figure and table of the
revised manuscript and S1 Appendix (version 2.0.0, December 2026). Version 1.0.0 (July 2026) holds the first
submission and remains available under the same Zenodo concept DOI.

## Layout

| Path | Contents |
|---|---|
| `pipeline/` | MATLAB microsimulation (MATLAB R2024a). Entry points: `setup_project.m`, `project_paths.m`, `simulation/SY_ShellScript.m`. Model code in `src/`; staged Latin hypercube calibration in `calibration/` (see `calibration/README.md`); scenario run list `simulation/rev2026_runs.csv`; SLURM job templates `*.sbatch.example` and `simulation/submit_rev2026_batch.sh` (set `<PROJECT_ROOT>` and `<account>`). |
| `input_data/` | Model inputs that are not derived from LAC DPH surveillance data: `model/` (parameter and cost workbooks, mixing matrices, partner numbers, tally definitions `tally_info.csv`), `transitions/` (transition probabilities, outreach screening programs and targeted DoxyPEP start counts), and `calibration_targets/calibration_param/` (calibrated parameters and their ranges, calibration stages, target definitions). See "Data availability" for what is withheld. |
| `analysis/` | Python post-processing. `main_paper/` turns the simulation output into the CSVs in `paper_main/data/` (see `main_paper/INDEX.md`); shared modules `path_config.py`, `py_bootstrap.py` (paired bootstrap), `py_cost.py` (unit costs and cost rule), `plot_config.py`; calibration scoring and plots in `calibration/`. |
| `paper_main/` | Jupyter notebooks that draw every figure and table: `manuscript_figures.ipynb` (Figs 2-4), `appendix_figures.ipynb` (S1 Appendix figures and tables), `revision_notes/review_figures_2026-11-21/review_figures.ipynb` (appendix Figs S23, S24, S26-S30), `reviewers_response.ipynb` (response-letter figures). `data/` holds the model-output CSVs they read. |
| `data_release/` | The values printed in each figure and table, one CSV per item, with a full figure/table to file map in [`data_release/README.md`](data_release/README.md). |

## Study design in brief

- 300 iterations per strategy with common random numbers (paired comparisons); 95% uncertainty intervals from 2,000
  bootstrap resamples of the paired iterations (Monte Carlo variation only).
- Calibrated to 2013-2023 Los Angeles County data (accepted calibration `rev2026c`); interventions from January 2027,
  outcomes cumulative over 2027-2035.
- Syphilis transmission intensity during 2027-2035: base case 0.097; sensitivity analyses at 0.088, 0.095 and 0.100.
- Economic analysis from the health care sector perspective: all medical and intervention costs, regardless of payer,
  in 2024 US dollars, without discounting.
- Strategies (manuscript Table 3): outreach screening of 4,000, 8,000 or 12,000 additional MSM a month
  (4k, 8k, 12k Screening); 6-, 12- or 18-fold DoxyPEP initiation (6x, 12x, 18x DP); their combinations
  (for example 4k Screening + 6x DP); and screening, DoxyPEP and combined strategies targeted to men engaged in care
  (EIC) or not engaged in care (not-EIC). The appendix adds further levels and sensitivity analyses.

## Reproducing the results

1. **Simulate** (MATLAB R2024a, Parallel Computing Toolbox). Each run is one strategy at one transmission-intensity
   case (`hi` = 0.097, `low` = 0.088, `mid` = 0.095, `extrahi` = 0.100, plus the DoxyPEP sensitivity cases `adh08`,
   `eff50`, `eff50cure90`), 300 iterations. `pipeline/simulation/run_rev2026.sbatch.example` sets the calibrated
   values and the environment variables for a case and calls

   ```
   matlab -batch "addpath(fullfile('<PROJECT_ROOT>','pipeline')); setup_project; run(fullfile('<PROJECT_ROOT>','pipeline','simulation','SY_ShellScript.m'));"
   ```

   `pipeline/simulation/rev2026_runs.csv` lists every run (batch, scenario, case) and `submit_rev2026_batch.sh`
   submits a batch. Outputs are written to `results/runs/Rev2026*_S<n>_<case>/` (set `SYPHILIS_RESULTS_ROOT` to write
   them elsewhere). A full run needs the withheld initial population (see below).
2. **Process** (Python 3 with numpy, pandas, scipy, statsmodels, matplotlib, contourpy, Pillow, openpyxl; optional
   python-docx). From the repository root, with `MAIN_RUNSET=rev2026`, run the scripts in `analysis/main_paper/`
   (order and outputs in `analysis/main_paper/INDEX.md`), for example

   ```
   MAIN_RUNSET=rev2026 python analysis/main_paper/main_infections.py
   MAIN_RUNSET=rev2026 python analysis/main_paper/main_cost.py
   ```

   They write the CSVs in `paper_main/data/`. Steps that compare the model with observed data
   (`main_calibration_rev2026.py`, `main_infections.py` for the timeline, `main_treatment_uptake.py`,
   `main_covid_monthly_diagnoses.py`) also read withheld surveillance-derived inputs; their outputs are included,
   except the two files listed under "Data availability".
3. **Draw** (Jupyter). Start Jupyter with `MAIN_RUNSET=rev2026` in the environment (the notebooks' default,
   `submitted`, refers to the first-submission runs, which are not in this version) and run
   `paper_main/manuscript_figures.ipynb`, `paper_main/appendix_figures.ipynb`,
   `paper_main/revision_notes/review_figures_2026-11-21/review_figures.ipynb` and `paper_main/reviewers_response.ipynb`
   in this order. They read only `paper_main/data/` and write figures and tables to `paper_main/figures_revision/`.

Steps 2 and 3 run on a laptop; step 1 was run on a computing cluster (64 cores, about 200 GB of memory per run).
The files in `paper_main/data/` and `data_release/` are the outputs of steps 2 and 3, so the figures and tables can
be redrawn without rerunning the simulation.

## Data availability

Only aggregate model outputs and aggregate calibration targets are shared. The model was calibrated to aggregate,
de-identified HIV/STI surveillance data from the Los Angeles County Department of Public Health (LAC DPH), which
cannot be shared publicly because of confidentiality and legal restrictions and are **not** included. Withheld from
this repository:

- `input_data/raw/`: the LAC DPH surveillance extracts (counts of diagnoses by month, stage and population
  characteristics);
- `input_data/calibration_targets/` (except `calibration_param/`): the calibration target workbooks and CSVs built
  from those extracts (their aggregate values appear as `observed` in `paper_main/data/main_calibration_fit_rev2026c.csv`);
- `input_data/initial_population/`: the simulated starting population (December 2012) that every run reads;
- two response-letter files with yearly and race-specific treatment counts (`rr_treatment_uptake_by_year.csv`,
  `rr_treatment_uptake_by_race.csv`), because some counts among MSM experiencing homelessness are below 11.

Qualified researchers may request the surveillance data from the LAC DPH Division of HIV and STD Programs
(http://publichealth.lacounty.gov/dhsp/), subject to a data use agreement and the applicable approvals.

## License

- Code (`pipeline/`, `analysis/`, `paper_main/*.ipynb`): MIT License, see [`LICENSE`](LICENSE).
- Data (`data_release/`, `paper_main/data/`, `input_data/`): Creative Commons Attribution 4.0 (CC BY 4.0), see
  [`data_release/LICENSE`](data_release/LICENSE).

## Citation

Please cite the article above. Repository metadata are in [`CITATION.cff`](CITATION.cff); the archived code and data
are on Zenodo under the concept DOI [10.5281/zenodo.21737596](https://doi.org/10.5281/zenodo.21737596), which always
resolves to the latest version.
