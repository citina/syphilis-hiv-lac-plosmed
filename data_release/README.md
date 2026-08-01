# Data and code release

**Evaluating Diagnosis and DoxyPEP Interventions for Syphilis–HIV Co-infection in Men Who Have Sex with Men in Los Angeles County**

This folder contains the minimal data set underlying the figures and tables of the
manuscript. Each file is the direct source for the figure/table noted below. The
analysis code that produces these files and the figures is in the same repository
(`pipeline/` for the MATLAB simulation core; `analysis/` for the Python/R
post-processing); the script that generates each item is listed in the mapping.

## Study conventions (needed to read these files)
- Model run for **300 iterations** per scenario; **95% uncertainty intervals** are from
  **500 bootstrap resamples** of the 300 iterations (`lower_95ui`/`upper_95ui`,
  or `LowerBound`/`UpperBound`).
- Analysis period **2027–2035**. Base-case syphilis transmission intensity **0.086**;
  the higher-intensity sensitivity analysis uses **0.088** (files labelled `0.088`).
- **Cost convention.** The economic analysis is from the public-health-department
  perspective = **10% of total costs** (uncompensated-care share). Percent-difference
  tables (Table 4 / Table S4) are scale-invariant (identical at 10% or 100%).
  For absolute dollars: `cea_*` and `total_annual_cost.xlsx` store **full (100%) costs**;
  the manuscript applies the 10% share (÷10) — e.g., Fig 3 and Fig 4. The
  `cost_components` file is scaled by 0.10 inside `plot_incremental_cost_2027.py`;
  the `foi_robustness_*` file already includes both the full and the ÷10 columns.

## Figure / table → file mapping

| Manuscript item | File | Generating script |
|---|---|---|
| **Fig 2A** yearly early-syphilis infections | `01_fig2_infections/Fig2A_yearly_early_infections_by_scenario_base_0.086.csv` | `analysis/intervention_results/main_paper/compare_yearly_infections.py` |
| **Fig 2B** cumulative early-syphilis infections | `01_fig2_infections/Fig2B_cumulative_early_infections_by_scenario_base_0.086.csv` | `analysis/intervention_results/main_paper/plot_cumulative_bar.py` |
| **Fig 3** cost-effectiveness (cases averted vs incremental cost) | `02_fig3_cost_effectiveness/Fig3_cost_effectiveness_base_0.086.csv` | `analysis/intervention_results/main_paper/plot_cea.py` |
| **Fig 4** first-year (2027) incremental cost by component | `03_fig4_first_year_cost/Fig4_incremental_cost_components_by_year_base_0.086.xlsx` (sheet `cost_components`, year 2027) | `analysis/cost/plot_incremental_cost_2027.py` |
| **Table 4** annual % cost difference vs status quo | `04_table4_cost_pct/Table4_annual_pct_cost_diff_base_0.086.csv` (yearly rows) | `analysis/cost/make_pct_cost_diff_table.py` |
| **Table 4** "Overall" row (= Σ incremental ÷ Σ status-quo cost) | `04_table4_cost_pct/Table4_total_annual_cost_base_0.086_Overall-row-source.xlsx` | ratio of totals from `analysis/cost/process_intervention_scenarios.R` output |
| **Fig S14 / Fig S15** and 0.086-vs-0.088 robustness | `05_sensitivity_0.088/FigS14_FigS15_TableS4_robustness_0.086_vs_0.088.csv` | `analysis/intervention_results/main_paper/foi_robustness_extrahi.py` |
| **Table S4** annual % cost difference (0.088) | `05_sensitivity_0.088/TableS4_annual_pct_cost_diff_0.088.csv` (yearly) + `..._total_annual_cost_0.088_Overall-row-source.xlsx` (Overall) | `analysis/cost/make_pct_cost_diff_table.py` |
| **Fig S16** cumulative early infections at 0.088 | `05_sensitivity_0.088/FigS16_cumulative_early_infections_by_scenario_0.088.csv` | `analysis/intervention_results/main_paper/plot_cumulative_bar.py` |
| Cost savings over time (Results "Cost Savings over Time") | `06_cost_over_time/cost_savings_over_time_lines_base_0.086.csv`; `incremental_cost_yearly_*.xlsx` | `analysis/intervention_results/main_paper/plot_cost_savings_over_time_lines.py` |
| Modeled incidence / calibration targets (Fig 2A basis; calibration Figs S6–S12) | `07_incidence_calibration/` (`incidence_*`, `cum_incidence_*`, `incidence_by_race_*`) | `analysis/cost/process_intervention_scenarios.R` |
| Per-scenario total-cost detail (behind Fig 3 savings / Table 4) | `08_cost_detail/` (`total_cost_by_scenario_*.xlsx`, `sensitivity_comparison_*.xlsx`) | `analysis/cost/process_intervention_scenarios.R` |
| Appendix scenario-rationale (diagnoses and DoxyPEP-vs-PrEP uptake per scenario) | `09_appendix_scenario_mechanism/` | `analysis/scenario_reasons/generate_diagnosis_summary.py`, `generate_dp_prep_summary.py` |

### Not included as data files (by design)
- **Fig 1** (state-transition schematic) and the **study-timeline / Fig S1** are diagrams, not data.
- **Table 1** (model inputs/parameters) and **Table 2** (unit costs) are printed in full in the
  manuscript; the authoritative parameter values live in `pipeline/src/utilities/load_parameters.m`.
  **Table 3** lists scenario definitions (no data).
- **Restricted input:** the individual-level LAC HIV/STI **surveillance data** used to calibrate the
  model are confidential and are **not** included here (see the manuscript Data Availability
  Statement); only aggregate model outputs are shared.

## Column definitions for the compiled infection files (Fig 2A, 2B, S16)
`scenario` — intervention scenario label · `category` — Diagnosis expansion / DoxyPEP
expansion / Combined strategies / Targeted strategies / Status Quo · `year` — 2027–2035 ·
`mean` — mean across 300 iterations (Fig 2A = new infections that year; Fig 2B/S16 =
cumulative since 2027) · `lower_95ui`, `upper_95ui` — 95% bootstrap uncertainty interval.

## Regenerating
Run the MATLAB simulation (`pipeline/`) to produce per-scenario outputs under
`results/runs/<scenario>/`, then the `analysis/` scripts above to reproduce every file here
and the manuscript figures/tables.
