# ==============================================================================
# SYPHILIS SIMULATION RESULTS PROCESSING SCRIPT
# ==============================================================================
#
# PURPOSE:
#   Processes Monte Carlo simulation results for syphilis intervention scenarios.
#   Primary output: cost analysis Excel files.
#   Secondary output: epidemiological metrics (incidence, awareness, DoxyPEP usage).
#
# HOW TO USE:
#   1. Set simulation_prefix / result_suffix to match your run folder names.
#   2. Update num / scenario_names to match the scenarios you want to analyze.
#   3. Set num_year to match T in SY_ShellScript.m (simulation starts in 2013).
#   4. Set intervention_start_yr to match interventionStart_yr in SY_ShellScript.m.
#   5. Run: source("process_intervention_scenarios.R")
#   6. Outputs saved to results/runs/results_YYYYMMDDHH/
#
# SCENARIO DESCRIPTIONS:
#   S0:  Status Quo
#   S1:  2x Dx, S4: 1.1x Dx, S5: 1.3x Dx
#   S2:  2x DP, S3: 10x DP, S6: 4x DP, S14: 6x DP, S15: 8x DP, S16: 20x DP, S17: 15x DP, S24: 13x DP
#   S7:  1.3x Dx, engaged in care, S11: 2x DP, engaged in care, S20: 18x DP, engaged in care
#   S9:  1.3x Dx + 4x DP, engaged in care, S10: 1.3x Dx + 2x DP, engaged in care
#   S12: contact tracing (20% of 1st contacts infected/undiagnosed)
#   S13: 20x DP for people 18-24, S19: 20x DP for people 15-24, S21: DP for all people 15-24, S22: DP for all people 18-24, S23: DP for all people 15-18, S25: 20x DP for people 15-18
#
# PRIMARY OUTPUT FILES (Section 9):
#   - total_annual_cost.xlsx        : total annual cost, wide (year x scenario)
#   - incremental_cost_yearly.xlsx  : cost above S0 Status Quo, wide (year x scenario)
#   - cost_components_yearly.xlsx   : all cost components, long format
#   - df_cost.csv                   : raw monthly cost data for all components
#
# SUPPLEMENTARY OUTPUT FILES (Section 10 — comment out entire block if not needed):
#   - incidence_yearly.xlsx, incidence.csv, cum_incidence.csv, incidence_race.csv
#   - diagnosed_yearly.csv, early_aware.csv, early_aware_race.csv, early_aware_age.csv
#   - ondp_yearly.csv, ondp.csv, startDP_yearly.csv, cum_msm_ondp.csv
#   - est_patients_yearly.csv, est_patients.csv, df_save_alive.csv
# ==============================================================================

# ==============================================================================
# 1. LOAD LIBRARIES
# ==============================================================================
library(dplyr)
library(xlsx)
library(tidyr)
library(here)

# Anchor all paths to the project root regardless of the working directory.
# `here()` finds the repo root via .git/.Rproj markers; `i_am()` makes the
# script's expected location explicit so the resolution stays predictable.
here::i_am("analysis/cost/process_intervention_scenarios.R")

results_root <- Sys.getenv("SYPHILIS_RESULTS_ROOT")
if (results_root == "") {
  results_root <- here("results")
}
runs_dir <- file.path(results_root, "runs")
analysis_results_dir <- file.path(results_root, "processed")

# ==============================================================================
# 2. CONFIGURATION
# ==============================================================================

# --- Simulation run identifiers ---
# Prefix/suffix default to the Jun2026 base case (_hi, FOI 0.086) but can be
# overridden via environment variables so the same cost pipeline runs against
# the FOI sensitivity variants (_low 0.081, _extrahi 0.088, _extrahi2 0.090)
# without editing this file:
#   SYPHILIS_SIM_PREFIX=Jun2026_ SYPHILIS_RESULT_SUFFIX=_extrahi Rscript ...
simulation_prefix  <- Sys.getenv("SYPHILIS_SIM_PREFIX",    "Jun2026_")  # shared folder prefix
result_suffix      <- Sys.getenv("SYPHILIS_RESULT_SUFFIX", "_hi")       # shared folder suffix
base_scenario_name <- "S0"          # Scenario used as reference for incremental costs

# --- Output directory ---
# Tagged with result_suffix so FOI variants run in the same hour do not collide
# (output_date is hour-granularity).
output_date <- format(Sys.time(), "%Y%m%d%H")
output_dir  <- file.path(analysis_results_dir,
                         paste0("results_", output_date, result_suffix))
if (!dir.exists(output_dir)) {
  dir.create(output_dir, recursive = TRUE)
  cat("Created output directory:", output_dir, "\n")
}

# --- Scenarios to process ---
# num must be unique; scenario_names must match num in order.
# Previous-paper (diagnosis + DoxyPEP dose-response) scenario set: all 29 that
# exist as Jun2026_S*_hi runs, grouped Status Quo / Diagnosis Expansion /
# DoxyPEP Expansion / Combined (S36-S44) / Targeting.  Age-targeted redirect
# scenarios (S45-S47) and the 15-18 eligibility arm (S18) belong to the
# young-adults paper and are handled there (per-iteration Python cost), so
# they are not included here.
num <- c(0,
         4, 29, 5, 30, 31,
         2, 6, 14, 15, 3, 32, 33, 34, 35, 16,
         36, 37, 38, 39, 40, 41, 42, 43, 44,
         7, 27, 20, 28)
scenario_names <- c("Status Quo",
  "1.1x Dx", "1.2x Dx", "1.3x Dx", "1.4x Dx", "1.5x Dx",
  "2x DP", "4x DP", "6x DP", "8x DP", "10x DP", "12x DP", "14x DP", "16x DP", "18x DP", "20x DP",
  "1.1x Dx + 6x DP",  "1.1x Dx + 12x DP", "1.1x Dx + 18x DP",
  "1.2x Dx + 6x DP",  "1.2x Dx + 12x DP", "1.2x Dx + 18x DP",
  "1.3x Dx + 6x DP",  "1.3x Dx + 12x DP", "1.3x Dx + 18x DP",
  "1.3x Dx, engaged in care", "1.3x Dx, not engaged in care",
  "18x DP, engaged in care",  "18x DP, not engaged in care")
stopifnot("num and scenario_names must have the same length" =
            length(num) == length(scenario_names))

# --- Time parameters (must match SY_ShellScript.m) ---
# num_year: value of T in SY_ShellScript.m; simulation covers 2013:(2013+num_year-1)
num_year              <- 23
num_months            <- num_year * 12
intervention_start_yr <- 2027   # interventionStart_yr in SY_ShellScript.m

# --- Syphilis screening parameters ---
sy_pos_rate    <- 0.242
num_screenings <- round(100 / sy_pos_rate)  # Tests needed per positive detected

# --- Common iteration base -----------------------------------------------------
# Four previous-paper scenarios (S0/S2/S6/S14 at _hi) were reused from the
# young-adults paper and physically carry 600 Monte-Carlo iterations, whereas
# every other previous-paper scenario carries 300. The canonical
# AvgTally_<run>.csv averages *all* iterations present, so those four would sit
# on a 600-iter mean while the rest sit on 300 - a mixed base that shifts the S0
# incremental reference and is the only reason these R cost points differed ~1%
# from the 300-iter Python CEA.
#
# To keep every scenario on a common 300-iteration base, avg_tally_file() prefers
# an iteration-capped sidecar AvgTally_<run>_it<cap>.csv (written by
# analysis/cost/regen_avgtally_capped.py) when it exists, and falls back to the
# canonical AvgTally_<run>.csv otherwise. The canonical file is never modified,
# so MATLAB calibration (which also reads it) is unaffected. Scenarios that
# already have exactly `iteration_cap` iterations need no sidecar - their
# canonical AvgTally is identical to the capped mean (verified bit-for-bit).
iteration_cap  <- 300
avg_tally_file <- function(run_name) {
  capped <- file.path(runs_dir, run_name,
                      paste0("AvgTally_", run_name, "_it", iteration_cap, ".csv"))
  if (file.exists(capped)) {
    cat("Using", iteration_cap, "-iter capped AvgTally for", run_name, "\n")
    return(capped)
  }
  file.path(runs_dir, run_name, paste0("AvgTally_", run_name, ".csv"))
}

# ==============================================================================
# 3. COST PARAMETERS
# ==============================================================================
cost_params <- list(
  # DoxyPEP costs
  dp = list(
    new_patient = 128.36,  # Initiation cost per new DP patient
    est_patient = 110.72,  # Initiation cost per established DP patient
    medical     = 32.57,   # Monthly medical cost per continuing DP patient
    outreach = list(
      new = 50,            # Outreach cost per additional new DP patient vs Status Quo
      est = 15             # Outreach cost per additional established DP patient vs Status Quo
    )
  ),
  # Diagnosis costs
  diagnosis = list(
    new = 73.21,           # Per-test cost for new patients
    est = 55.47,           # Per-test cost for established patients
    outreach = list(
      new = 6489,          # Outreach cost per additional new diagnosis vs Status Quo
      est = 5163           # Outreach cost per additional established diagnosis vs Status Quo
    )
  ),
  # Treatment costs
  treatment = list(
    early = 80.09,         # Early syphilis treatment cost per case
    late  = 240.27         # Late syphilis treatment cost per case
  ),
  # HIV-related costs
  # Note: on_prep and hiv_vls are year-end stock counts (non-zero once per year),
  # so annual unit costs are applied directly without dividing by 12.
  hiv = list(
    prep = list(
      annual = 2138.4 * 12   # Annual PrEP cost per person
    ),
    treatment = list(
      reach_vls = 12988.4    # Annual ART cost per person
    ),
    diag = list(
      prep       = 477.92,   # HIV diagnosis cost for PrEP users
      age_le39   = 151.56,   # HIV diagnosis cost, age ≤39
      age_40_64  = 172.47,   # HIV diagnosis cost, age 40-64
      age_65plus = 184.21    # HIV diagnosis cost, age 65+
    )
  ),
  # Contact tracing costs (S12 only)
  contact_tracing = list(
    hourly       = 25,     # Hourly outreach labor cost
    ppl_per_hour = 1,      # Contacts reached per hour
    base         = 1440    # Fixed program overhead per period
  )
)

# ==============================================================================
# 4. INITIALIZE STORAGE DATA FRAMES
# ==============================================================================
make_df <- function() {
  data.frame(month = 1:num_months,
             year  = rep(2013:(2013 + num_year - 1), each = 12))
}

df_save_inc        <- make_df()
df_save_inc_race   <- make_df()
df_save_aware      <- make_df()
df_save_aware_plwh <- make_df()
df_save_aware_race <- make_df()
df_save_aware_age  <- make_df()
df_save_newondp    <- make_df()
df_save_ondp       <- make_df()
df_save_cost       <- make_df()
df_save_alive      <- make_df()
df_save_est        <- make_df()

# ==============================================================================
# 5. LOAD Status Quo DATA FOR INCREMENTAL COST CALCULATIONS
# ==============================================================================
base_name <- paste0(simulation_prefix, base_scenario_name, result_suffix)
df_base   <- read.csv(avg_tally_file(base_name))
df_base   <- df_base[-1, ]   # Remove initial-state row

base_new_on_dp_new       <- df_base$new_on_dp_new
base_new_on_dp_est       <- df_base$new_on_dp_est
base_new_aware_early_new <- df_base$new_aware_early_new
base_new_aware_early_est <- df_base$new_aware_early_est

# ==============================================================================
# 6. COST CALCULATION FUNCTION
# ==============================================================================
# Returns per-period cost components for all cost categories.
#
# Cost components:
#   dp_init_cost          - DoxyPEP initiation (new patient onboarding this period)
#   dp_ongoing_cost       - DoxyPEP ongoing medical for patients already on DP
#   dp_outreach_cost      - Incremental DP outreach above Status Quo (>=0)
#   sy_diag_test_cost     - Syphilis screening tests (random testing only; S12 excluded)
#   sy_diag_outreach_cost - Incremental diagnosis outreach above Status Quo (>=0)
#   trt_early_cost        - Early syphilis treatment
#   trt_late_cost         - Late syphilis treatment
#   prep_cost             - PrEP (year-end stock count x annual unit cost)
#   hiv_trt_cost          - ART (year-end stock count x annual unit cost)
#   hiv_diag_cost         - HIV diagnosis (all age groups + PrEP users combined)
#   s12_traced_cost       - Contact tracing labor + testing (S12 only; 0 otherwise)
#   base_cost             - Sum of all direct program costs (excludes outreach/contact tracing)
#   total_cost            - base_cost + outreach costs + s12_traced_cost
calculate_costs <- function(df, cost_params,
                             base_new_on_dp_new, base_new_on_dp_est,
                             base_new_aware_early_new, base_new_aware_early_est) {
  # 1. DoxyPEP initiation vs ongoing
  step1 <- df %>%
    mutate(
      dp_init_cost    = new_on_dp_new * cost_params$dp$new_patient +
                        new_on_dp_est * cost_params$dp$est_patient,
      dp_ongoing_cost = pmax(on_dp_total - new_on_dp_new - new_on_dp_est, 0) *
                        cost_params$dp$medical
    )

  # 2. Incremental DP outreach above Status Quo
  step2 <- step1 %>%
    mutate(
      dp_outreach_cost =
        pmax(new_on_dp_new - base_new_on_dp_new, 0) * cost_params$dp$outreach$new +
        pmax(new_on_dp_est - base_new_on_dp_est, 0) * cost_params$dp$outreach$est
    )

  # 3. Syphilis diagnosis test costs
  # S12-traced contacts are excluded from random screening here and handled in
  # s12_traced_cost. s12_aware is split proportionally by new/est ratio.
  # Intermediate variables diag_new_excl_s12 / diag_est_excl_s12 are retained
  # for reuse in step 4 and dropped after.
  step3 <- step2 %>%
    mutate(
      est_ratio = ifelse(
        (new_aware_early_new + new_aware_early_est) > 0,
        new_aware_early_est / (new_aware_early_new + new_aware_early_est),
        0.5
      ),
      diag_new_excl_s12 = pmax(new_aware_early_new - s12_aware * (1 - est_ratio), 0),
      diag_est_excl_s12 = pmax(new_aware_early_est - s12_aware * est_ratio, 0),
      sy_diag_test_cost =
        diag_new_excl_s12 * num_screenings * cost_params$diagnosis$new +
        diag_est_excl_s12 * num_screenings * cost_params$diagnosis$est
    ) %>%
    dplyr::select(-est_ratio)

  # 4. Incremental diagnosis outreach above Status Quo
  # S12-traced diagnoses are excluded (same proportional split as step 3) to
  # avoid double-counting with s12_traced_cost.
  step4 <- step3 %>%
    mutate(
      sy_diag_outreach_cost =
        pmax(diag_new_excl_s12 - base_new_aware_early_new, 0) *
          cost_params$diagnosis$outreach$new +
        pmax(diag_est_excl_s12 - base_new_aware_early_est, 0) *
          cost_params$diagnosis$outreach$est
    ) %>%
    dplyr::select(-diag_new_excl_s12, -diag_est_excl_s12)

  # 5. Treatment costs
  step5 <- step4 %>%
    mutate(
      trt_early_cost = new_com_trt_early_total * cost_params$treatment$early,
      trt_late_cost  = new_com_trt_late_total  * cost_params$treatment$late
    )

  # 6. HIV-related costs
  step6 <- step5 %>%
    mutate(
      prep_cost    = on_prep * cost_params$hiv$prep$annual,
      hiv_trt_cost = hiv_vls * cost_params$hiv$treatment$reach_vls,
      hiv_diag_cost =
        new_hiv_aware_prep      * cost_params$hiv$diag$prep +
        new_hiv_aware_age39     * cost_params$hiv$diag$age_le39 +
        new_hiv_aware_age64     * cost_params$hiv$diag$age_40_64 +
        new_hiv_aware_age65plus * cost_params$hiv$diag$age_65plus
    )

  # 7. Contact tracing costs (non-zero only for S12)
  # Testing cost uses established-patient rate as a conservative estimate
  # since traced contacts are already in the care network.
  # Base cost (program setup/overhead) is charged once in the first active month.
  step7 <- step6 %>%
    mutate(
      s12_traced_cost = ifelse(
        s12_traced > 0,
        s12_traced * (cost_params$contact_tracing$hourly /
                        cost_params$contact_tracing$ppl_per_hour) +
          s12_traced * cost_params$diagnosis$est +
          (cumsum(s12_traced > 0) == 1) * cost_params$contact_tracing$base,
        0
      )
    )

  # 8. Totals
  step7 %>%
    mutate(
      base_cost  = dp_init_cost + dp_ongoing_cost +
                   sy_diag_test_cost + trt_early_cost + trt_late_cost +
                   prep_cost + hiv_trt_cost + hiv_diag_cost,
      total_cost = base_cost + dp_outreach_cost + sy_diag_outreach_cost + s12_traced_cost
    )
}

# ==============================================================================
# 7. MAIN LOOP: LOAD AND PROCESS EACH SCENARIO
# ==============================================================================
cost_component_cols <- c(
  "dp_init_cost", "dp_ongoing_cost", "dp_outreach_cost",
  "sy_diag_test_cost", "sy_diag_outreach_cost",
  "trt_early_cost", "trt_late_cost",
  "prep_cost", "hiv_trt_cost", "hiv_diag_cost",
  "s12_traced_cost", "base_cost", "total_cost"
)

for (i in num) {
  scenario  <- paste0("S", i)
  run_name  <- paste0(simulation_prefix, scenario, result_suffix)
  file_path <- avg_tally_file(run_name)

  df <- read.csv(file_path)
  df <- df[-1, ]   # Remove initial-state row

  # Population
  df_alive <- df %>%
    dplyr::select(alive_msm) %>%
    rename(!!paste0("alive_msm_", scenario) := alive_msm)

  # Incidence
  df_incidence <- df %>%
    dplyr::select(new_early_infect_total) %>%
    rename(!!paste0("new_sy_infect_", scenario) := new_early_infect_total)

  df_incidence_race <- df %>%
    dplyr::select(new_early_infect_b, new_early_infect_h, new_early_infect_w) %>%
    rename(!!paste0("new_sy_infect_b_", scenario) := new_early_infect_b,
           !!paste0("new_sy_infect_h_", scenario) := new_early_infect_h,
           !!paste0("new_sy_infect_w_", scenario) := new_early_infect_w)

  # Awareness (new_aware_early_total includes all diagnosis pathways)
  df_aware <- df %>%
    dplyr::select(new_aware_early_total) %>%
    rename(!!paste0("new_aware_early_", scenario) := new_aware_early_total)

  df_aware_plwh <- df %>%
    dplyr::select(new_aware_early_pwh) %>%
    rename(!!paste0("new_aware_early_plwh_", scenario) := new_aware_early_pwh)

  df_aware_race <- df %>%
    dplyr::select(new_aware_early_b, new_aware_early_h, new_aware_early_w) %>%
    rename(!!paste0("new_aware_early_b_", scenario) := new_aware_early_b,
           !!paste0("new_aware_early_h_", scenario) := new_aware_early_h,
           !!paste0("new_aware_early_w_", scenario) := new_aware_early_w)

  # Age columns retain their loop-assigned names (5 columns per scenario)
  df_aware_age <- df %>%
    dplyr::select(new_aware_early_age1, new_aware_early_age2, new_aware_early_age3,
                  new_aware_early_age4, new_aware_early_age5) %>%
    rename(!!paste0("new_aware_early_age1_", scenario) := new_aware_early_age1,
           !!paste0("new_aware_early_age2_", scenario) := new_aware_early_age2,
           !!paste0("new_aware_early_age3_", scenario) := new_aware_early_age3,
           !!paste0("new_aware_early_age4_", scenario) := new_aware_early_age4,
           !!paste0("new_aware_early_age5_", scenario) := new_aware_early_age5)

  # DoxyPEP
  df_newondp <- df %>%
    dplyr::select(new_on_dp_total) %>%
    rename(!!paste0("new_on_dp_", scenario) := new_on_dp_total)

  df_ondp <- df %>%
    dplyr::select(on_dp_total) %>%
    rename(!!paste0("on_dp_", scenario) := on_dp_total)

  # Established patients
  df_est <- df %>%
    dplyr::select(est_patients) %>%
    rename(!!paste0("est_patients_", scenario) := est_patients)

  # Cost components
  df_cost_full <- calculate_costs(df, cost_params,
                                   base_new_on_dp_new, base_new_on_dp_est,
                                   base_new_aware_early_new, base_new_aware_early_est)

  df_cost_selected <- df_cost_full %>%
    dplyr::select(all_of(cost_component_cols)) %>%
    rename_with(~ paste0(., "_", scenario))

  # Append to storage
  df_save_alive      <- cbind(df_save_alive,      df_alive)
  df_save_inc        <- cbind(df_save_inc,        df_incidence)
  df_save_inc_race   <- cbind(df_save_inc_race,   df_incidence_race)
  df_save_aware      <- cbind(df_save_aware,      df_aware)
  df_save_aware_plwh <- cbind(df_save_aware_plwh, df_aware_plwh)
  df_save_aware_race <- cbind(df_save_aware_race, df_aware_race)
  df_save_aware_age  <- cbind(df_save_aware_age,  df_aware_age)
  df_save_newondp    <- cbind(df_save_newondp,    df_newondp)
  df_save_ondp       <- cbind(df_save_ondp,       df_ondp)
  df_save_est        <- cbind(df_save_est,        df_est)
  df_save_cost       <- cbind(df_save_cost,       df_cost_selected)
}

# ==============================================================================
# 8. COLUMN NAMING FOR SINGLE-COLUMN-PER-SCENARIO DATA FRAMES
# ==============================================================================
# df_save_inc_race and df_save_aware_age retain loop-assigned names because
# they carry multiple columns per scenario (3 race groups / 5 age groups).
names(df_save_inc)        <- c("month", "year", scenario_names)
names(df_save_newondp)    <- c("month", "year", scenario_names)
names(df_save_ondp)       <- c("month", "year", scenario_names)
names(df_save_est)        <- c("month", "year", scenario_names)
names(df_save_alive)      <- c("month", "year", scenario_names)
names(df_save_aware)      <- c("month", "year", scenario_names)

# ==============================================================================
# 9. PRIMARY OUTPUTS: COST ANALYSIS
# ==============================================================================

# Helper: sum monthly cost columns by year, return wide table (year x scenario)
annual_cost_wide <- function(df_save_cost, col_prefix, start_yr) {
  cols <- paste0(col_prefix, "_S", num)
  df_save_cost %>%
    dplyr::select(year, all_of(cols)) %>%
    filter(year >= start_yr) %>%
    group_by(year) %>%
    summarise(across(everything(), sum), .groups = "drop") %>%
    rename_with(~ scenario_names, all_of(cols))
}

# --- 9a. Total annual cost per scenario (wide: year x scenario) ---
total_cost_wide <- annual_cost_wide(df_save_cost, "total_cost", intervention_start_yr)
write.xlsx(total_cost_wide,
           file      = file.path(output_dir, "total_annual_cost.xlsx"),
           sheetName = "total_cost")

# --- 9b. Incremental total cost above Status Quo (wide: year x scenario) ---
# Negative values indicate cost savings vs Status Quo. Status Quo column = 0.
incremental_wide <- total_cost_wide %>%
  mutate(across(-year, ~ . - `Status Quo`))
write.xlsx(incremental_wide,
           file      = file.path(output_dir, "incremental_cost_yearly.xlsx"),
           sheetName = "incremental_cost")

# --- 9c. Incremental cost breakdown by component per scenario per year (long format) ---
# Shows the ADDITIONAL funds needed above Status Quo to run each intervention.
# Status Quo rows = 0 for all components (reference point).
# Negative values indicate cost savings vs Status Quo for that component.
# Columns: year, scenario, component, incremental_cost

# Build base-case annual cost by component and year (one row per year)
base_annual <- df_save_cost %>%
  dplyr::select(year, all_of(paste0(cost_component_cols, "_", base_scenario_name))) %>%
  filter(year >= intervention_start_yr) %>%
  group_by(year) %>%
  summarise(across(everything(), sum), .groups = "drop") %>%
  rename_with(~ gsub(paste0("_", base_scenario_name, "$"), "", .), -year)

cost_components_long <- lapply(seq_along(num), function(idx) {
  s     <- paste0("S", num[idx])
  sname <- scenario_names[idx]
  cols  <- paste0(cost_component_cols, "_", s)

  scenario_annual <- df_save_cost %>%
    dplyr::select(year, all_of(cols)) %>%
    filter(year >= intervention_start_yr) %>%
    group_by(year) %>%
    summarise(across(everything(), sum), .groups = "drop") %>%
    rename_with(~ gsub(paste0("_", s, "$"), "", .), -year)

  # Subtract base-case cost for each component column
  scenario_annual %>%
    mutate(across(-year, ~ . - base_annual[[cur_column()]])) %>%
    pivot_longer(-year, names_to = "component", values_to = "incremental_cost") %>%
    mutate(scenario = sname) %>%
    dplyr::select(year, scenario, component, incremental_cost)
}) %>%
  bind_rows()

write.xlsx(cost_components_long,
           file      = file.path(output_dir, "cost_components_yearly.xlsx"),
           sheetName = "cost_components")

# --- 9d. Raw monthly cost data (all components, all scenarios) ---
# write.csv(df_save_cost,
#           file      = file.path(output_dir, "df_cost.csv"))

# ==============================================================================
# 10. SUPPLEMENTARY OUTPUTS (comment out this entire section if not needed)
# ==============================================================================

# --- Incidence ---
df_save_inc %>%
  group_by(year) %>%
  summarise(across(where(is.numeric), sum), .groups = "drop") %>%
  filter(year >= intervention_start_yr) %>%
  dplyr::select(-month) %>%
  write.xlsx(., file = file.path(output_dir, "incidence_yearly.xlsx"))

df_save_inc %>%
  group_by(year) %>%
  summarise(across(where(is.numeric), sum, .names = "Total_{.col}"), .groups = "drop") %>%
  filter(year >= intervention_start_yr) %>%
  dplyr::select(-year, -Total_month) %>%
  colSums() %>%
  as.data.frame() %>%
  write.csv(., file = file.path(output_dir, "cum_incidence.csv"), row.names = TRUE)

write.csv(df_save_inc,      file = file.path(output_dir, "incidence.csv"),      row.names = FALSE)
write.csv(df_save_inc_race, file = file.path(output_dir, "incidence_race.csv"), row.names = FALSE)

# # --- Awareness ---
# df_save_aware %>%
#   group_by(year) %>%
#   dplyr::select(-month) %>%
#   summarise(across(where(is.numeric), sum), .groups = "drop") %>%
#   filter(year >= intervention_start_yr) %>%
#   write.csv(., file = file.path(output_dir, "diagnosed_yearly.csv"), row.names = FALSE)

# write.csv(df_save_aware,      file = file.path(output_dir, "early_aware.csv"),      row.names = FALSE)
# write.csv(df_save_aware_plwh, file = file.path(output_dir, "early_aware_plwh.csv"), row.names = FALSE)
# write.csv(df_save_aware_race, file = file.path(output_dir, "early_aware_race.csv"), row.names = FALSE)
# write.csv(df_save_aware_age,  file = file.path(output_dir, "early_aware_age.csv"),  row.names = FALSE)

# # --- DoxyPEP ---
# df_save_newondp %>%
#   group_by(year) %>%
#   summarise(across(where(is.numeric), sum), .groups = "drop") %>%
#   filter(year >= intervention_start_yr) %>%
#   dplyr::select(-month) %>%
#   write.csv(., file = file.path(output_dir, "startDP_yearly.csv"), row.names = FALSE)

# df_save_ondp %>%
#   group_by(year) %>%
#   summarise(across(where(is.numeric), mean, .names = "Total_{.col}"), .groups = "drop") %>%
#   filter(year >= intervention_start_yr) %>%
#   dplyr::select(-year, -Total_month) %>%
#   colSums() %>%
#   as.data.frame() %>%
#   write.csv(., file = file.path(output_dir, "cum_msm_ondp.csv"), row.names = TRUE)

# df_save_ondp %>%
#   group_by(year) %>%
#   summarise(across(where(is.numeric), mean), .groups = "drop") %>%
#   filter(year >= intervention_start_yr) %>%
#   dplyr::select(-month) %>%
#   write.csv(., file = file.path(output_dir, "ondp_yearly.csv"), row.names = FALSE)

# write.csv(df_save_ondp, file = file.path(output_dir, "ondp.csv"), row.names = FALSE)

# # --- Patients and population ---
# df_save_est %>%
#   group_by(year) %>%
#   summarise(across(where(is.numeric), mean), .groups = "drop") %>%
#   filter(year >= intervention_start_yr) %>%
#   dplyr::select(-month) %>%
#   write.csv(., file = file.path(output_dir, "est_patients_yearly.csv"), row.names = FALSE)

# df_save_alive %>%
#   group_by(year) %>%
#   summarise(across(where(is.numeric), sum), .groups = "drop") %>%
#   filter(year >= intervention_start_yr) %>%
#   dplyr::select(-month) %>%
#   write.csv(., file = file.path(output_dir, "df_save_alive.csv"), row.names = FALSE)

# write.csv(df_save_est, file = file.path(output_dir, "est_patients.csv"), row.names = FALSE)

# ==============================================================================
# END OF SUPPLEMENTARY OUTPUTS
# ==============================================================================

cat("\n=== Processing Complete ===\n")
cat("Output files saved to:", output_dir, "\n")
cat("Date:", output_date, "\n")

# ==============================================================================
# END OF SCRIPT
# ==============================================================================
