#!/bin/bash

# =============================================================================
# run_spike_in.sh  —  submitter for spike_in.sh
# =============================================================================
# Reads the benchmark sample list and submits spike_in.sh as a SLURM array
# job (one task per sample).
#
# Usage:
#   PROJECT_ROOT=/path/to/project bash run_spike_in.sh
# =============================================================================

: "${PROJECT_ROOT:?Set PROJECT_ROOT to your HPC project's data directory}"

SAMPLE_LIST="${PROJECT_ROOT}/metadata/uShuffle/sample_ids.txt"
export SAMPLE_LIST

[[ -s "$SAMPLE_LIST" ]] || { echo "ERROR: Sample list not found or empty: $SAMPLE_LIST" >&2; exit 1; }

N=$(grep -cv '^[[:space:]]*$' "$SAMPLE_LIST")
[[ "$N" -gt 0 ]] || { echo "ERROR: No samples found in $SAMPLE_LIST" >&2; exit 1; }

mkdir -p "${PROJECT_ROOT}/human-phiX_decontam/spiked-in"

echo "Found $N samples. Submitting array job 1-${N}."
sbatch --array=1-${N}%${N} spike_in.sh
