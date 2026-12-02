# Data release

**Evaluating Screening and DoxyPEP Interventions for Syphilis-HIV Co-infection in Men Who Have Sex with Men in Los Angeles County**

The data underlying every figure and table of the manuscript and S1 Appendix (revised version, December 2026)
are in two places in this repository:

- `data_release/` (this folder): the values printed in each figure and table, one CSV per item, named by its
  number in the manuscript or appendix. Cells hold the value as printed, usually "mean (lower to upper)" with the
  95% uncertainty interval (UI).
- `paper_main/data/`: the model-output summaries (means and 95% UIs by strategy, year and transmission intensity)
  that the figure notebooks read. Every figure and table is drawn from these files only.

The analysis code that writes `paper_main/data/` from the simulation output is in `analysis/main_paper/`; the
notebooks that draw the figures and write the tables in this folder are in `paper_main/`.

## Study conventions (needed to read these files)

- **Iterations.** 300 iterations per strategy, with the same random seeds across strategies so that strategies
  are compared iteration by iteration (paired). Point estimates are means over the 300 iterations; ratios
  (cost per case averted, percent differences, shares) are ratios of means.
- **Uncertainty.** 95% UIs from 2,000 bootstrap resamples of the paired iterations (one shared resample matrix,
  `analysis/py_bootstrap.py`, seed 666). They reflect Monte Carlo variation only, not parameter or structural
  uncertainty.
- **Period.** Interventions start in January 2027; outcomes are cumulative over 2027-2035.
- **Transmission intensity.** Base case 0.097 during 2027-2035; sensitivity analyses at 0.088, 0.095 and 0.100.
  Columns or rows labelled with these values refer to these cases.
- **Costs.** Health care sector perspective, all medical and intervention costs (100%, regardless of payer),
  2024 US dollars, not discounted. Unit costs are in `analysis/py_cost.py` (Rev2026 rule) and manuscript Table 2.
- **Strategy names** follow manuscript Table 3: outreach screening of 4,000, 8,000 or 12,000 additional MSM a month
  (4k, 8k, 12k Screening); 6-, 12- or 18-fold DoxyPEP initiation (6x, 12x, 18x DP); their combinations
  (for example 4k Screening + 6x DP); and strategies targeted to men engaged in care (EIC) or not engaged in
  care (not-EIC), for example 8k Screening, EIC. The appendix adds 1k, 2k and 16k Screening, 2x to 20x DP, and
  4k-budget Screening, EIC / not-EIC (the same program spending as 4k Screening).

## Figure / table to file map

Notebooks: `MS` = `paper_main/manuscript_figures.ipynb`, `AP` = `paper_main/appendix_figures.ipynb`,
`RV` = `paper_main/revision_notes/review_figures_2026-11-21/review_figures.ipynb`,
`RL` = `paper_main/reviewers_response.ipynb`. Data files without a folder are in `paper_main/data/`.

### Manuscript

| Item | Values as printed (`data_release/`) | Model-output data | Drawn by |
|---|---|---|---|
| Fig 1 (state-transition schematic) | none (diagram) | none | draw.io |
| Fig 2A (cumulative early syphilis infections) | `main/Fig2A_cumulative_early_syphilis_infections.csv` (the figure shows the 0.097 column; the other columns are the sensitivity intensities) | `main_infections_by_year_rev2026.csv` | MS |
| Fig 2B (cumulative HIV infections) | `main/Fig2B_cumulative_hiv_infections.csv` | `main_infections_by_year_rev2026.csv` | MS |
| Fig 3A (incremental cost vs early syphilis cases averted) | `main/Fig3A_cost_vs_early_syphilis_cases_averted.csv` (rows at 0.097; the 0.100 rows are Fig S28A) | `main_ce_plane_rev2026.csv` | MS |
| Fig 3B (incremental cost vs HIV infections averted) | `main/Fig3B_cost_vs_hiv_cases_averted.csv` | `main_ce_plane_rev2026.csv` | MS |
| Fig 3C (cost per case averted) | `main/Fig3C_cost_per_case_averted.csv` | `main_cost_per_hiv_case_rev2026.csv` | MS |
| Fig 4 (cumulative incremental cost by component) | `main/Fig4_cumulative_incremental_cost_by_component.csv` ($ millions) | `main_cost_components_by_year_rev2026.csv`, `main_cost_by_year_rev2026.csv` | MS |
| Tables 1-3 | none (printed in full in the manuscript) | parameters: `pipeline/src/utilities/load_parameters.m`, `input_data/model/`, `input_data/transitions/`; unit costs: `analysis/py_cost.py`; strategies: `input_data/transitions/outreach_screening_programs.csv`, `pipeline/simulation/rev2026_runs.csv` | |

### S1 Appendix

| Item | Values as printed (`data_release/`) | Model-output data | Drawn by |
|---|---|---|---|
| Fig S1 (study timeline) | | `main_timeline_diagnoses_rev2026.csv` | AP |
| Fig S2 (parameter values and scores by calibration stage) | | `main_calibration_sets_rev2026c.csv` | AP |
| Fig S3, Table S4 (detection rate under outreach screening) | `appendix/TableS4_detection_rate.csv` | `main_diagnosis_rate_monthly_rev2026.csv` | AP |
| Figs S4, S5, Table S5 (PrEP and DoxyPEP users) | `appendix/TableS5_doxypep_and_prep_users_2035.csv` | `main_doxypep_prep_yearly_rev2026.csv` | AP |
| Figs S6-S14 (calibration fit), Figs S15-S17 (validation) | | `main_calibration_fit_rev2026c.csv` (model and observed values by target and year); `main_calibration_stages_rev2026c.csv` (targets scored at each calibration stage) | AP |
| Fig S18 (yearly early syphilis and HIV infections) | | `main_infections_by_year_rev2026.csv` | AP |
| Fig S19 (status quo cost by component) | `appendix/FigS19_status_quo_cost_components.csv` | `main_cost_components_status_quo_rev2026.csv` | AP |
| Fig S20 (first-year incremental cost by component) | `appendix/FigS20_first_year_incremental_cost_by_component.csv` ($ millions, 2027) | `main_cost_components_by_year_rev2026.csv` | AP |
| Fig S21 (percent difference in cost from the status quo, base case) | `appendix/FigS21_pct_cost_difference_base_case.csv` (+ `_95ui`) | `main_cost_by_year_rev2026.csv` | AP |
| Fig S22 (additional intervention levels) | values in Table S7 | `main_ce_plane_rev2026.csv`, `main_cost_per_hiv_case_rev2026.csv` | AP |
| Fig S23 (targeted strategies by intervention class) | values in Table S7 | `main_ce_plane_rev2026.csv` | RV |
| Fig S24 (targeted screening, same screens or same budget as 4k Screening) | values in Table S7 | `main_ce_plane_rev2026.csv` | RV |
| Fig S25 (four transmission intensities) | | `main_ce_plane_rev2026.csv` | AP |
| Figs S26-S28 (Fig 3 at 0.088, 0.095, 0.100) | | `main_ce_plane_rev2026.csv`, `main_cost_per_hiv_case_rev2026.csv` | RV |
| Fig S29, Table S9 (reduced DoxyPEP efficacy and syphilis treatment efficacy) | `appendix/TableS9_doxypep_protection_and_recovery_sensitivity.csv` | `main_doxypep_sensitivity_rev2026.csv`, `main_doxypep_sensitivity_by_year_rev2026.csv`; HIV columns of Fig S29: `paper_main/revision_notes/review_figures_2026-11-21/doxypep_sa_hiv_rev2026.csv` | RV (figure), AP (table) |
| Fig S30 (change in cost per case averted under alternative unit costs) | `appendix/FigS30_unit_cost_pct_change.csv` | `main_cost_outreach_price_rev2026.csv`, `main_cost_prep_price_rev2026.csv`, `main_cost_art_price_rev2026.csv` | RV |
| Table S7 (incremental cost, infections averted, cost per infection averted; every strategy) | `appendix/TableS7_cost_and_infections_averted_all_strategies.csv` | `main_ce_plane_rev2026.csv`, `main_cost_per_hiv_case_rev2026.csv` | AP |
| Table S8 (percent difference in cost at other transmission intensities) | `appendix/TableS8_pct_cost_difference_0.088.csv`, `_0.095`, `_0.100` (each + `_95ui`) | `main_cost_by_year_rev2026.csv` | AP |
| Table S10 (alternative unit costs) | `appendix/TableS10_unit_cost_sensitivity.csv` (+ `_95ui`) | `main_cost_outreach_price_rev2026.csv`, `main_cost_prep_price_rev2026.csv`, `main_cost_art_price_rev2026.csv` | AP |
| Tables S1-S3, S6 | none (printed in full in the appendix) | calibration parameters and targets: `input_data/calibration_targets/calibration_param/` | |

### Response to reviewers

| Item | Values as printed (`data_release/`) | Data | Drawn by |
|---|---|---|---|
| Table R1 (syphilis treatment after diagnosis, LAC surveillance 2013-2022) | `response_letter/TableR1_treatment_after_diagnosis.csv` | `rr_treatment_uptake_summary.csv` | RL |
| Fig R1 (adequate treatment by year of diagnosis) | | not included (yearly counts by stage and housing status; some counts below 11) | RL (only with the withheld file) |
| Fig R2 (monthly syphilis diagnoses 2013-2023) | | `rr_monthly_diagnoses.csv` | RL |

### Other model-output files in `paper_main/data/`

`main_cost_offsets_rev2026.csv`, `main_cost_offsets_by_year_rev2026.csv` and `main_cost_offsets_reference_rev2026.csv`
(the change in cost split into accounts, and published costs per infection for comparison) and
`main_cost_averted_rev2026.csv` (net cost if the lifetime medical cost of each averted infection were counted) are
described in `analysis/main_paper/INDEX.md`.

## Observed data in these files

The `observed` values in `main_calibration_fit_rev2026c.csv`, `main_calibration_stages_rev2026c.csv` and
`main_timeline_diagnoses_rev2026.csv`, and the `rr_*` files, are aggregate counts and proportions: syphilis
diagnoses among MSM from Los Angeles County Department of Public Health (LAC DPH) surveillance (yearly or monthly,
overall and by stage, race/ethnicity, age group, HIV status and housing status; no count below 16), PrEP users from
AIDSVu, and HIV targets from published LAC HIV surveillance reports. The yearly and race-specific treatment counts
behind response-letter Fig R1 (`rr_treatment_uptake_by_year.csv`, `rr_treatment_uptake_by_race.csv`) are not included
because some counts among MSM experiencing homelessness are below 11. The individual-level surveillance records are
confidential and are not included; see "Data availability" in the repository [`README.md`](../README.md).

## Regenerating

1. Simulate with `pipeline/` (see the repository `README.md`); outputs go to `results/runs/`.
2. Run the scripts in `analysis/main_paper/` with `MAIN_RUNSET=rev2026` to write `paper_main/data/`.
3. Run `paper_main/manuscript_figures.ipynb`, `paper_main/appendix_figures.ipynb`,
   `paper_main/revision_notes/review_figures_2026-11-21/review_figures.ipynb` and `paper_main/reviewers_response.ipynb`
   (in this order) with `MAIN_RUNSET=rev2026`. They write the figures, and the tables copied into this folder, to
   `paper_main/figures_revision/`.

## License

The data in `data_release/` and `paper_main/data/` are released under the Creative Commons Attribution 4.0
International license (CC BY 4.0); see [`LICENSE`](LICENSE).
