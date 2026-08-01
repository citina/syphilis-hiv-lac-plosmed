#!/bin/bash
#SBATCH --account=ssuen_1366
#SBATCH --partition=epyc-64
#SBATCH --job-name=syp_S41
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=64
#SBATCH --mem=240GB
#SBATCH --time=8:00:00
#SBATCH --mail-user=citinal@usc.edu
#SBATCH --mail-type=END,FAIL
#SBATCH --output=logs/slurm-syp_S41-%j.out

module purge
unset LM_LICENSE_FILE MLM_LICENSE_FILE
module load matlab/2024a

# Scenario 41 (combined dx+DP: 1.2x diagnosis + 18x DP): FRESH full regen iters 1-300 under the
# Jun2026 319-col schema -> Jun2026_S41_hi. No reuse (April 195-col runs
# were archived + deleted; they cannot be appended across the schema change).
export SYPHILIS_SCENARIO=41
export SYPHILIS_ITER_START=1           # fresh run, compute 1-300 from scratch
export SYPHILIS_NUM_ITERATIONS=300     # TOTAL target (computes + aggregates 1-300)

# Results default to <repo>/results/runs. Only set if results live OUTSIDE the repo:
# export SYPHILIS_RESULTS_ROOT=/project2/ssuen_1366/syphilis_2026

SUBMIT_DIR="${SLURM_SUBMIT_DIR:-$(pwd)}"
if [[ -n "${SYPHILIS_PROJECT_ROOT:-}" ]]; then
    PROJECT_ROOT="$SYPHILIS_PROJECT_ROOT"
elif [[ -f "$SUBMIT_DIR/pipeline/project_paths.m" ]]; then
    PROJECT_ROOT="$SUBMIT_DIR"
elif [[ -f "$SUBMIT_DIR/project_paths.m" ]]; then
    PROJECT_ROOT="$SUBMIT_DIR/.."
else
    echo "Submit from the repository root or set SYPHILIS_PROJECT_ROOT." >&2
    exit 2
fi

PROJECT_ROOT="$(cd "$PROJECT_ROOT" && pwd)"
cd "$PROJECT_ROOT"

matlab -batch "addpath(fullfile('$PROJECT_ROOT','pipeline')); setup_project; run(fullfile('$PROJECT_ROOT','pipeline','simulation','SY_ShellScript.m'));"
