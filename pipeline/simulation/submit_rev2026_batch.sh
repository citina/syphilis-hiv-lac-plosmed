#!/bin/bash
# Submit one batch of the Rev2026 scenario runs on Discovery: one run_rev2026.sbatch job per row of
# rev2026_runs.csv (batch,scenario,case; plan: paper_main/revision_notes/rev2026_plan.md, Section 6), skipping runs whose
# folder already exists or whose job is already queued or running. Copy this file, rev2026_runs.csv and run_rev2026.sbatch to jobs/, then from the project root:
#   bash jobs/submit_rev2026_batch.sh <batch> [--dry-run]
# To keep jobs off nodes whose MATLAB worker pools did not start, set REV_EXCLUDE to a node list, for example
#   REV_EXCLUDE=a01-13,a01-14,b22-12 bash jobs/submit_rev2026_batch.sh 4
# (sbatch has no SBATCH_EXCLUDE environment variable; a list set that way is ignored.)
B=$1
DRY=$2
ROOT="<PROJECT_ROOT>"
cd "$ROOT" || exit 2
[[ -n "$B" ]] || { echo "Usage: bash jobs/submit_rev2026_batch.sh <batch> [--dry-run]" >&2; exit 2; }
n=0
while IFS=, read -r batch scen cs; do
    [[ "$batch" == "$B" ]] || continue
    prefix=Rev2026; suffix=$cs
    [[ "$cs" == hi ]] && suffix=hi
    [[ "$cs" == adh08 ]] && { prefix=Rev2026adh08; suffix=hi; }
    [[ "$cs" == eff50 ]] && { prefix=Rev2026eff50; suffix=hi; }
    [[ "$cs" == eff50cure90 ]] && { prefix=Rev2026eff50cure90; suffix=hi; }
    [[ "$cs" == young ]] && { prefix=Rev2026young; suffix=hi; }
    dir=results/runs/${prefix}_S${scen}_${suffix}
    if [[ -e "$dir" ]]; then echo "skip S$scen $cs: $dir exists"; continue; fi
    # a queued job has no folder yet: skip runs with a pending or running job of the same name
    if [[ -n "$(squeue -h -u "$USER" -n "rev_S${scen}_${cs}" -o %i)" ]]; then
        echo "skip S$scen $cs: job rev_S${scen}_${cs} already queued or running"; continue
    fi
    if [[ "$DRY" == --dry-run ]]; then
        echo "would submit S$scen $cs -> $dir"
    else
        sbatch ${REV_EXCLUDE:+--exclude="$REV_EXCLUDE"} --job-name="rev_S${scen}_${cs}" jobs/run_rev2026.sbatch "$scen" "$cs" || exit 1
    fi
    n=$((n + 1))
done < <(tail -n +2 jobs/rev2026_runs.csv)
echo "batch $B: $n runs ${DRY:+(dry run)}"
