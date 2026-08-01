#!/bin/bash

#SBATCH --account=ssuen_1366
#SBATCH --partition=epyc-64
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=64
#SBATCH --mem=120GB
#SBATCH --time=12:00:00
#SBATCH --mail-user=citinal@usc.edu
#SBATCH --mail-type=END,FAIL
#SBATCH --output=logs/slurm-%x-%j.out

# NOTE on walltime: this single job loops over all 8 scenarios
# ([0 2 6 14 18 45 46 47] in SY_ShellScript.m), each computing 100 new
# iterations (51-150). That is far more work than the original 2h/50-iter run,
# so --time is raised to 12:00:00. To finish faster, submit one scenario per
# job instead: pipeline/simulation/hpc_jobs/run_S<N>.sbatch.

module purge
unset LM_LICENSE_FILE MLM_LICENSE_FILE
module load matlab/2024a

# Results default to <repo>/results/runs (where the uploaded 1-50 runs live).
# Only set this if results are stored OUTSIDE the repo:
# export SYPHILIS_RESULTS_ROOT=/project2/ssuen_1366/syphilis_2026

SUBMIT_DIR="${SLURM_SUBMIT_DIR:-$(pwd)}"

if [[ -n "${SYPHILIS_PROJECT_ROOT:-}" ]]; then
    PROJECT_ROOT="$SYPHILIS_PROJECT_ROOT"
elif [[ -f "$SUBMIT_DIR/pipeline/project_paths.m" ]]; then
    PROJECT_ROOT="$SUBMIT_DIR"
elif [[ -f "$SUBMIT_DIR/project_paths.m" ]]; then
    PROJECT_ROOT="$SUBMIT_DIR/.."
elif [[ -f "$SUBMIT_DIR/../project_paths.m" ]]; then
    PROJECT_ROOT="$SUBMIT_DIR/../.."
else
    echo "Cannot locate the Syphilis2024 repository root." >&2
    echo "Submit from the repository root or set SYPHILIS_PROJECT_ROOT." >&2
    exit 2
fi

PROJECT_ROOT="$(cd "$PROJECT_ROOT" && pwd)"
cd "$PROJECT_ROOT"

matlab -batch "addpath(fullfile('$PROJECT_ROOT','pipeline')); setup_project; run(fullfile('$PROJECT_ROOT','pipeline','simulation','SY_ShellScript.m'));"
