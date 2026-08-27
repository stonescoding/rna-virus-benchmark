#!/bin/bash

# =============================================================================
# run_kraken2.sh  —  submitter for kraken2.sh (spiked-in samples, kmer=35)
# =============================================================================
# Generates a flat conditions file (sample × mutation rate × read count),
# then submits kraken2.sh as a SLURM array job (one task per condition).
#
# Total conditions: 5 samples × 7 rates × 8 read counts = 280 array tasks.
#
# Usage:
#   PROJECT_ROOT=/path/to/project bash run_kraken2.sh
# =============================================================================

: "${PROJECT_ROOT:?Set PROJECT_ROOT to your HPC project's data directory}"

SAMPLE_LIST="${PROJECT_ROOT}/metadata/uShuffle/sample_ids.txt"
CONDITIONS="${PROJECT_ROOT}/metadata/spike_in_conditions_k35.txt"
export SAMPLE_LIST CONDITIONS

[[ -s "$SAMPLE_LIST" ]] || { echo "ERROR: Sample list not found or empty: $SAMPLE_LIST" >&2; exit 1; }

MUT_RATES=(0 5 10 15 20 25 30)
READ_COUNTS=(50 100 200 500 1000 2000 3000 5000)

# ── Generate flat conditions list ─────────────────────────────────────────────
: > "$CONDITIONS"
while IFS= read -r SAMPLE; do
    [[ -z "$SAMPLE" ]] && continue
    for RATE in "${MUT_RATES[@]}"; do
        for N_READS in "${READ_COUNTS[@]}"; do
            echo "${SAMPLE} ${RATE} ${N_READS}" >> "$CONDITIONS"
        done
    done
done < "$SAMPLE_LIST"

N=$(wc -l < "$CONDITIONS")
[[ "$N" -gt 0 ]] || { echo "ERROR: No conditions generated in $CONDITIONS" >&2; exit 1; }

echo "Generated $N conditions. Submitting array job 1-${N}%50."
sbatch --array=1-${N}%50 kraken2.sh
