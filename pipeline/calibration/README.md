# Calibration

Staged Latin hypercube calibration of the Rev2026 model, ported from `jid_long_acting_arv` (design: appendix
Section 3 and Table S2; plan `paper_main/revision_notes/rev2026_plan.md` Section 3). On the MATLAB path via `setup_project`.
The submitted two-phase grid-search scripts are in `archive/calibration_two_phase/`. What was run, and every change to
the design files, is in `calibration_log.md` (working notes in the project repository; not part of the public release).

## Files

| File | Role |
| --- | --- |
| `calibration_driver.m` | One step: Latin hypercube sample of one stage's parameters (or all, stage 0), `(set, iteration)` runs in parallel, then scoring. Writes `param_sets.csv`, `calibration_config.txt`, copies of the parameter and target files, `set<id>/iter<k>/Tally_calib.csv`. |
| `run_calibration_chain.m` | Every step of `calibration_steps.csv` in one MATLAB session (resumes; `until` stops after one step). |
| `run_calibration_step.m` | One step, or one slice of it for a SLURM array task (starts the pool itself, so the driver leaves it open). |
| `calibration_step_config.m`, `read_calibration_steps.m` | Step settings shared by the two: which earlier steps fix a stage's parameters, narrow a round's ranges, centre the joint run. |
| `calibration_best_set.m` | Best-scoring set over a stage's rounds: earlier stages are held at it (appendix Section 3). |
| `run_calibration_check.m` | Reruns a step's best set with more iterations (e.g. 50) and scores it against every target. |
| `run_calibration_job.m` | One `(set, iteration)` run: `config.calib`, seed, `hiv_shellMod`; a failed run writes `error.txt`, a finished one is skipped. |
| `apply_calibration.m` | Applies `config.calib` in memory after `load_parameters.m` (called by `hiv_shellMod.m`). |
| `set_early_pool.m` | Sets the undiagnosed early syphilis pool of December 2012 in memory. |
| `merge_config.m`, `ensure_parallel_pool.m` | Config defaults; local parallel pool (SLURM-aware). |
| `calibration_chain.sbatch.example` | Template: the chain in one job. |
| `calibration_step.sbatch.example`, `calibration_score.sbatch.example`, `calibration_check.sbatch.example` | Templates: one step (or a check) as a SLURM array, then its scoring job. The array tasks stop a MATLAB that hangs after its runs are done. |
| `calibration_chain_jobs.sbatch.example`, `calibration_weights.sbatch.example`, `calibration_bestset_S0.sbatch.example` | The Discovery job scripts of the rev2026c recalibration (`jobs/calib_chain_rev2026c.sbatch`, `calib_weights_rev2026c.sbatch`, `calib_bestset_S0_rev2026c.sbatch`): a 1-CPU job that submits every step as an array with its scoring job (resubmitting failed or missing runs, pausing on a round-1 range edge), the normalization-weights run before stage 3 and the 50-iteration check of the best set; the weights run; a status quo run of the best set (`SYPHILIS_CALIB`) with the scenario seeds. rev2026b's versions are on Discovery as `jobs/*_rev2026b.sbatch` (no automatic retry or edge pause; best-set run with `SYPHILIS_NAT_DEATH_STAGE3=1`). |
| `calibration_sq_checks.sbatch.example` | Status quo variants of the best set (one per job: no DoxyPEP protection; intensity from 2027 at the 2019-2026 value, +6.2% or +10%; HIV transmission multiplier 1; the two intensities and the December 2012 pool refitted to early diagnoses alone, or with 2017-2019 at the data level; no HIV-related deaths; one treatment chance and/or deaths as in the original HIV model), run 2026-11-06 and 2026-11-07 to explain the status quo decline after 2023 and to test the 2013-2018 fit, the deaths of men with HIV and the treatment re-offer (log). |
| `calibration_sq_checks_rev2026c.sbatch.example` | Status quo variants of the rev2026c best set (`jobs/sq_check_rev2026c.sbatch`, 2026-11-08): intensity from 2027 at the 2019-2026 value or 2-10% above the 2013-2018 value, to choose the intensity cases of the scenario runs (log, "post-2026 intensity variants of rev2026c"). |

Inputs in `input_data/calibration_targets/calibration_param/`:
- `calibration_parameters.csv`: 14 calibrated parameters (`calibrate = 1`) with stage, starting value (`base`), range
  and sampling scale (Table S2A); fixed rows (`hiv_p_sym3`, `sy_rr_est`, `sy_p_sym`) for reference.
  Stages (Rev2026, 2026-11-05/06): 1 PrEP, 2 HIV (transmission multiplier, screening of men with undiagnosed HIV),
  3 intensity 2013-2018 and the December 2012 pool, 4 intensity 2019-2026, 5 late latent decay, 6 risk ratios, then
  the joint run (stage 0) and a second joint round re-centred on the first one's best set (`joint_r2`, added during
  rev2026b). The superseded 2026-10-31 calibration had no HIV stage (its stages 2-5 are 3-6 here).
- `calibration_targets.csv`: targets with stage, weight (1 = placeholder; 0 = reported only), data file and columns,
  model tally columns (`;` between groups, `a+b-c` to add and subtract), kind (`level` or `distribution`), years, and the
  per-year / mean tolerances (Table S2B).
- `calibration_steps.csv`: the steps in order (name, stage, sets, round narrowed from, iterations, years simulated).

Target data: `calibration_sy_aware.csv` (LAC DPH early and late latent diagnoses, 2013-2023),
`aidsvu_lac_prep_users.csv` (AIDSVu LAC men on PrEP during the year, 2012-2025; copied from jid_long_acting_arv with
ages 45+ summed; `prep_users_msm` = male users x 0.96, the MSM share of male PrEP users, from 2026-11-07; provenance
in `aidsvu_lac_prep_users.meta.json`), `lac_msm_hiv_deaths.csv` (LAC deaths among MSM with diagnosed HIV, 2019-2024;
not scored or plotted yet; meta file) and `lac_msm_hiv_targets.csv` (LAC MSM HIV
diagnoses, estimated infections scaled to MSM, knowledge of status, stage 3 at diagnosis, diagnoses by race and age,
MSM living with diagnosed HIV; copied from jid_long_acting_arv; columns in `lac_msm_hiv_targets.meta.json`); `lac_msm_hiv_stage3_legacy.csv` (validation only, Fig S12d: 2011-2016 share of new MSM diagnoses with a first CD4 count <=200, from the DHSP extract of the earlier LAC model; copied from jid_long_acting_arv).

Scoring: `analysis/calibration/calibration_fit.py` (squared log ratio for counts, chi-square for shares, weighted mean;
within tolerance = 3-year moving averages inside the per-year band every year and mean difference inside the mean
band); `analysis/calibration/calibration_step_summary.py` prints a scored step (best values against the range edges,
the best set's fit year by year). Figures: `analysis/main_paper/main_calibration_rev2026.py` summarizes the joint run's best
set (`joint_check50`) and best 10% of sets by year into `paper_main/data/main_calibration_fit_<run>.csv` (`--chain`;
default rev2026c, the accepted calibration), and `paper_main/appendix_figures.ipynb` draws the calibration and
validation figures into `paper_main/figures_revision/appendix/` (`CALIB_RUN=rev2026b`: the superseded calibration, into
`figures_rev2026b/`). Normalization weights: `analysis/calibration/sy_rr_weights.py` (from a 50-iteration
status quo run).

## Current calibration: rev2026c (designed 2026-11-07, run 2026-11-07/08, accepted by Citina 2026-11-08)

The recalibration after the 2026-11-07 decisions; results in `results/calibration/rev2026c/` (Discovery, then copied
here without state matrices). The tables restate the three design files; the files are what the runs read.

Model: the Rev2026 defaults of `calibration_driver.m` (= `SY_ShellScript.m` plus the risk-ratio normalization on): S0
from December 2012 (`init_pop_950.csv`), monthly HIV diagnosis at syphilis tests with no HIV symptom path, treatment
once per opportunity with the re-offer at the next screen, HIV-related deaths for everyone with stage 3 HIV, and **no
natural death for men with stage 3 HIV** (`natDeathStage3` 0: they die only in the HIV-related step, at the natural
probability x DeathCalib if treated or from the untreated table, as in the original HIV model). Intensities are on the
normalized scale; raw = normalized x the normalization factor of the run (`sy_risk_ratios.txt`; 0.5650 at rev2026b's
best set, 0.6627 at rev2026c's).

Result (run 2026-11-07 18:45 to 2026-11-08 00:01): best set = joint set 96, confirmed by joint_r2, 50-iteration
check 0.0105; intensities 0.1377 / 0.1324 normalized (raw 0.0913 / 0.0877); values, fit and projection in
`calibration_log.md` ("Where it stands (rev2026c)"). **Accepted** (Citina, 2026-11-08): under the same scoring rule
it ties with rev2026b (0.0117 vs 0.0118), and it is the only calibration with the original HIV model's deaths (no
natural death at stage 3; rev2026b counted it twice); early diagnoses 2021-2023 are 5-8% low. The normalization
weights file holds the rev2026c weights (here and on Discovery); `calibration_targets.csv` holds this design (PrEP
x 0.96, late latent weight 0.25); rev2026b's scored targets are in its run folders
(`results/calibration/rev2026b/chain/<step>/calibration_targets_scored.csv`).

Calibrated parameters (`calibration_parameters.csv`, `calibrate` = 1; Table S2A); all as in rev2026b:

| Stage | Parameter | Start | Range | Scale | Meaning |
| --- | --- | ---: | --- | --- | --- |
| 1 | `prep_init_mult` | 1 | 0.6-1.6 | log | multiplier on every PrEP start probability |
| 2 | `hiv_infect_mult` | 1 | 0.5-1.2 | log | multiplier on the HIV transmission constant (0.0085) |
| 2 | `hiv_screen_rel` | 0.32 | 0.1-1 | log | routine screening of men with undiagnosed HIV, relative to their care status |
| 3 | `sy_foi_phase1` | 0.129 | 0.08-0.25 | log | transmission intensity 2013-2018 (normalized) |
| 3 | `sy_early_pool` | 950 | 600-1,400 | linear | MSM with undiagnosed early syphilis, December 2012 |
| 4 | `sy_foi_phase2` | 0.121 | 0.08-0.25 | log | transmission intensity 2019-2026 (normalized) |
| 5 | `sy_late_decay` | 0.1 | 0.02-0.5 | log | late latent screening decay k |
| 6 | `sy_rr_hiv`, `sy_rr_peh` | 3.9, 6 | 2-6, 2-10 | log | acquisition risk ratios: men with HIV, PEH |
| 6 | `sy_rr_age2534`, `sy_rr_age3544`, `sy_rr_age45` | 1.40, 1.22, 0.50 | 0.7-2.5, 0.6-2, 0.25-1 | log | ages 25-34, 35-44, 45+ vs 15-24 |
| 6 | `sy_rr_black`, `sy_rr_hispanic` | 1.10, 1.13 | 0.5-2, 0.5-2 | log | Black, Hispanic vs White |

Fixed: `hiv_p_sym3` 0 (no HIV symptom path), `sy_rr_est` 1.41, `sy_p_sym` 0.25.

Scored targets (`calibration_targets.csv`; Table S2B). Tolerance = largest difference of the 3-year moving averages
in any year / of the mean over the years (relative for counts, share points for shares); it sets `accepted` only:

| Stage | Target | Weight | Years | Data (file: column) | Model tally | Kind | Tolerance |
| --- | --- | ---: | --- | --- | --- | --- | --- |
| 1 | `prep_users` | 1 | 2015-2023 | `aidsvu_lac_prep_users.csv`: `prep_users_msm` | `prep_users_yr_total` (December) | count | 10% / 5% |
| 2 | `hiv_dx` | 1 | 2014-2023 | `lac_msm_hiv_targets.csv`: `hiv_dx` | `new_hiv_aware` | count | 15% / 5% |
| 2 | `hiv_infections` | 1 | 2013-2022 | same file: `est_infections_msm` | `new_hiv_infect` | count | 25% / 10% |
| 2 | `hiv_aware` | 1 | 2013-2022 | same file: `aware_share`, `unaware_share` | `plwh_aware` vs the rest of `hiv_s1`-`hiv_s3` (December) | share | 3 / 1.5 points |
| 3 | `early_dx_2013_2018` | 1 | 2013-2018 | `calibration_sy_aware.csv`: `new_aware_early_total` | same name | count | 15% / 5% |
| 4 | `early_dx_2019_2023` | 1 | 2019-2023 | same | same | count | 15% / 5% |
| 5 | `late_dx` | 0.25 | 2013-2023 | `new_aware_late_total` | same name | count | 15% / 5% |
| 6 | `early_dx_hiv` | 1 | 2013-2023 | `new_aware_early_pwh` vs the rest | same | share | 3 / 1.5 points |
| 6 | `early_dx_peh` | 1 | 2013-2023 | `new_aware_early_peh` vs the rest | same | share | 1 / 0.5 points |
| 6 | `early_dx_age` | 1 | 2013-2023 | 15-24, 25-29, 30-34, 35-44, 45+ | `new_aware_early_age1`-`age5` | share | 1-2 / 0.5-1 points |
| 6 | `early_dx_race` | 1 | 2013-2023 | Black, Hispanic, White | `new_aware_early_b`, `_h`, `_w` | share | 2-3 / 1-1.5 points |

Reported only (weight 0): HIV diagnoses at stage 3 (2019-2023), by race and by age; MSM living with diagnosed HIV;
PrEP users by age; late latent diagnoses by HIV, PEH, age and race.

Score of a set: weighted mean of its target errors (counts: mean over years of ln(model / data)^2; shares: mean over
years of the chi-square distance), lower is better; sets are ranked by score. A stage step scores its own stage's
targets only; the joint rounds and the 50-iteration check score all eleven. So the late latent weight acts only there
(late latent is stage 5's only target): its share of the total weight is 0.25 / 10.25 = 2.4% (rev2026b 1 / 11 = 9%).

Steps (`calibration_steps.csv`, run in this order by `jobs/calib_chain_rev2026c.sbatch`). Every step samples the
listed sets by Latin hypercube (sample seed 20261031) plus set 0; iteration k of every set uses seed 12345 + 1000 k.
A stage's best set is the lowest score over all its rounds; later steps hold every earlier stage at it and later
stages' parameters at their starting values.

| # | Step | Sets + set 0 | Iterations | Years | Sampled ranges | Set 0 |
| --- | --- | ---: | ---: | --- | --- | --- |
| 1-2 | `stage1_r1`, `stage1_r2` | 20 | 3 | 2013-2023 | r1: the file's ranges; r2: narrowed from r1 (1) | starting values |
| 3-4 | `stage2_r1`, `stage2_r2` | 60 | 3 | 2013-2023 | as stage 1 | starting values |
| - | weights run | - | 50 | 2013-2023 | `SY_ShellScript.m` S0, normalization off, PrEP and HIV at the stage 2 best, syphilis at the starting values; `sy_rr_weights.py --write` | - |
| 5-6 | `stage3_r1`, `stage3_r2` | 60 | 3 | 2013-2018 | as stage 1 | starting values |
| 7-10 | `stage4_r1`-`stage5_r2` | 20 | 3 | 2013-2023 | as stage 1 | starting values |
| 11 | `stage6_r1` | 100 | 3 | 2013-2023 | the file's ranges | starting values |
| 12-13 | `stage6_r2`, `stage6_r3` | 100 | 3 | 2013-2023 | the previous round's best / 1.25 to x 1.25 | previous round's best |
| 14 | `joint` (all 14) | 100 | 10 | 2013-2023 | each parameter from its stage's last round (1), widened to include set 0 | the stage bests |
| 15 | `joint_r2` | 100 | 10 | 2013-2023 | `joint`'s ranges, same widths on the sampling scale, centred on its best | `joint`'s best |
| 16 | `joint_r2_check50` | set 0 | 50 | 2013-2023 | - | `joint_r2`'s best (the best of both joint rounds) |
| 17 | best-set status quo run | - | 50 | 2013-2035 | `SY_ShellScript.m` S0 with `SYPHILIS_CALIB` = that set, normalization on, scenario seeds | - |

(1) Narrowing: the span of the parameter's values in the sets within tolerance (or the best 10%, at least 5 sets, when
fewer than 5 are), widened by a quarter of the span on each side (on the log scale for log parameters), inside the
file's range. Range-edge rule: if a round-1 best is within 5% of an edge of the file's range, the chain pauses, and the
round is redone with that range widened (rev2026b). Runs that fail (e.g. a toolbox license refused) are resubmitted
automatically, up to 3 attempts; a step still incomplete stops the chain.

Changes from rev2026b:
1. No natural death for men with stage 3 HIV (`natDeathStage3` 0; rev2026b 1). The natural death table is unchanged.
2. PrEP target `prep_users_msm`, AIDSVu male users x 0.96 (rev2026b `prep_users_male`).
3. Late latent weight 0.25 (rev2026b 1; Citina, 2026-11-07).
4. `stage6_r3` and `joint_r2` are planned from the start (rev2026b added them during the run under the range-edge
   rule); the 50-iteration check is of `joint_r2`, whose set 0 is the `joint` best.
5. The chain job resubmits failed runs and pauses on a round-1 range edge (rev2026b: by hand).
The normalization weights are re-estimated with the new model before stage 3, as in rev2026b; the run wrote the
rev2026c weights into the weights file (copy: `results/calibration/rev2026c/chain/sy_rr_infection_weights_rev2026c.csv`;
rev2026b's: `results/calibration/rev2026b/chain/sy_rr_infection_weights_rev2026b.csv`).

## Model hooks (inert outside calibration)

- `config.calib` (one field per parameter) is applied by `apply_calibration.m` right after `load_parameters.m` and
  before the risk-ratio normalization: PrEP start multiplier `prep_init_mult` (passed to `transition5` for every PrEP
  start period; default 1), intensities `config.sy_foi_phase1/2`, pool `sy_early_pool` (`set_early_pool.m`: removes
  random members or adds infections to susceptible men of the same age band, race and care status as random members
  of the file's pool, with their months since infection; own random stream), decay `sy_dx.late_decay`, and the HIV,
  PEH, age (25-34, 35-44, 45+ vs 15-24) and race (Black, Hispanic vs White) risk ratios in `sy_risk_ratios`.
- Seed: iteration k of every set uses `base_seed + 1000 k` (common random numbers). `SY_ShellScript.m` keeps
  `base_seed + 1000 k + round(intensity x 1e6)`, so Jun2026 / Rev2026 runs reproduce.
- Model settings: the Rev2026 defaults of `SY_ShellScript.m`, risk-ratio normalization on (intensities on the
  normalized scale), S0, 2013-2023 (T = 11; stage 2 2013-2018).
- Output (`config.is_calibration`): `Tally_calib.csv` with year, month and every column the targets file names
  (`config.cal_tally_headers`, built by the driver); no state matrices, DPTally or `sy_risk_ratios.txt`.

## Running

Calibration runs go inside `results/` (Citina, 2026-10-31): `results/calibration/<name>/chain/`, one folder per step
(`results/calibration/rev2026b/chain/`, the calibration accepted 2026-11-06 and superseded 2026-11-08, with `best_set_S0/`, its best set's status
quo run, and `sq_checks/`, the status quo variants of the 2026-11-06 and 2026-11-07 checks, on Discovery only since
2026-11-09, when the local copy was removed; the superseded 2026-10-31 run, `results/calibration/rev2026/`, is on Discovery
only; the accepted calibration, rev2026c, is in `results/calibration/rev2026c/` with `chain/`, `weights_run/` and
`best_set_S0/`). The output folder is always given explicitly.

```matlab
addpath('pipeline'); setup_project;
run_calibration_chain('/path/to/calibration/chain', 'python3', struct('until', 'stage1_r1'))   % one step
run_calibration_chain(dir, 'python3', struct('sets', 1, 'iterations', 1, 'T', 2, 'workers', 2))  % plumbing test
```

On Discovery each step ran as a SLURM array (`calibration_step.sbatch`) followed by its scoring job
(`calibration_score.sbatch`), Python from a venv with numpy and pandas (`~/venvs/syphilis_calib`); see the log.
Results of a step: `<step>/fit_scores.csv` (rank 1 = best set) and `<step>/fit_by_target.csv`.
