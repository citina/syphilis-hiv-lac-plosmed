#!/bin/bash
#SBATCH --account=ssuen_1366
#SBATCH --partition=epyc-64
#SBATCH --job-name=syp_S41_extrahi
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=64
#SBATCH --mem=240GB
#SBATCH --time=8:00:00
#SBATCH --mail-user=citinal@usc.edu
#SBATCH --mail-type=END,FAIL
#SBATCH --output=logs/slurm-syp_S41_extrahi-%j.out

module purge
unset LM_LICENSE_FILE MLM_LICENSE_FILE
module load matlab/2024a

# Sensitivity variant: scenario 41 (combined dx+DP: 1.2x diagnosis + 18x DP), projection-period
# (2027+) FOI phase-3 = 0.088 -> Jun2026_S41_extrahi. FRESH full 1-300
# (phase 1/2 stay 0.086/0.081; seed uses phase 1, so iters 1-50 reproduce _hi's seeds).
export SYPHILIS_SCENARIO=41
export SYPHILIS_ITER_START=1
export SYPHILIS_NUM_ITERATIONS=300
export SYPHILIS_FOI3=0.088
export SYPHILIS_SUFFIX=extrahi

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
