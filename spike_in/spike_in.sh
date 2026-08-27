#!/bin/bash
#SBATCH --job-name=Spike_in
#SBATCH --account=YOUR_SLURM_ACCOUNT
#SBATCH --partition=small
#SBATCH --time=02:00:00
#SBATCH --cpus-per-task=1
#SBATCH --mem=4G
#SBATCH --output=%x_%A_%a.out
#SBATCH --error=%x_%A_%a.err
#SBATCH --mail-type=BEGIN,END,FAIL

# =============================================================================
# spike_in.sh  —  SLURM array worker (one task per sample)
# =============================================================================
# For each (mutation rate × read count) combination, concatenates real
# background metagenomic reads with ISS-simulated reads for ALL spike-in
# viruses and phages.
#
# Each sample receives reads generated with a unique simuG seed, ensuring
# independent mutations across samples:
#   SLURM array task 1 → sample 1 → seed 1
#   SLURM array task 2 → sample 2 → seed 2
#   ...
#   SLURM array task 5 → sample 5 → seed 5
#
# Spike-in genomes (all spiked in together per condition):
#   RNA_viruses : Alphanodavirus_nodamuraense, Marnavirus_taichanarum
#   RNA_phages  : Apeevirus_quebecense, Pepevirus_rubrum
#   (public NCBI GenBank reference genomes — see README)
#
# Input reads:
#   Real  : {FASTQ_DIR}/{sample}/{sample}_1.fastq.gz  (and _2)
#   ISS   : {ISS_BASE}/{RNA_viruses|RNA_phages}/{rate}pc/{n}_reads/seed_{N}/*_R[1|2].fastq.gz
#
# Output:
#   {OUTBASE}/{sample}/{rate}pc/{n}_reads/{sample}_R[1|2].fastq.gz
#
# Required environment variable (exported by run_spike_in.sh):
#   SAMPLE_LIST — path to the sample ID file
# =============================================================================

set -euo pipefail

# ── Validate inputs ────────────────────────────────────────────────────────────
[[ -n "${SAMPLE_LIST:-}" ]] || { echo "ERROR: SAMPLE_LIST not set" >&2; exit 1; }
[[ -f "$SAMPLE_LIST"     ]] || { echo "ERROR: SAMPLE_LIST not found: $SAMPLE_LIST" >&2; exit 1; }

# ── Resolve sample and seed for this array task ────────────────────────────────
# The SLURM array task ID is used both to select the sample and as the seed,
# ensuring a 1-to-1 mapping: sample N always gets reads from seed N.
SAMPLE=$(awk -v n="${SLURM_ARRAY_TASK_ID}" \
    'NF { c++; if (c == n) { print $1; exit } }' "$SAMPLE_LIST")
[[ -n "${SAMPLE:-}" ]] || { echo "ERROR: no sample at index ${SLURM_ARRAY_TASK_ID}" >&2; exit 1; }

SEED=${SLURM_ARRAY_TASK_ID}

echo "======================================================================"
echo "Spike-in — task ${SLURM_ARRAY_TASK_ID} | Sample: ${SAMPLE} | Seed: ${SEED}"
echo "Started : $(date)"
echo "======================================================================"

# ── Paths (set these before submitting) ─────────────────────────────────────────
FASTQ_DIR="${PROJECT_ROOT:?Set PROJECT_ROOT}/human-phiX_decontam/fastq_files"
ISS_BASE="${PROJECT_ROOT:?Set PROJECT_ROOT}/sim_data/ISS/metagenomics"
OUTBASE="${PROJECT_ROOT:?Set PROJECT_ROOT}/human-phiX_decontam/spiked-in"

# ── Real sample reads ─────────────────────────────────────────────────────────
REAL_R1="${FASTQ_DIR}/${SAMPLE}/${SAMPLE}_1.fastq.gz"
REAL_R2="${FASTQ_DIR}/${SAMPLE}/${SAMPLE}_2.fastq.gz"

[[ -s "$REAL_R1" ]] || { echo "ERROR: Real R1 not found: $REAL_R1" >&2; exit 1; }
[[ -s "$REAL_R2" ]] || { echo "ERROR: Real R2 not found: $REAL_R2" >&2; exit 1; }

echo "Real R1 : $REAL_R1"
echo "Real R2 : $REAL_R2"
echo "Seed    : ${SEED}"

# ── Factorial design ──────────────────────────────────────────────────────────
MUT_RATES=(0 5 10 15 20 25 30)
READ_COUNTS=(50 100 200 500 1000 2000 3000 5000)

# ── Main loop ─────────────────────────────────────────────────────────────────
for RATE in "${MUT_RATES[@]}"; do
    for N_READS in "${READ_COUNTS[@]}"; do

        OUT_DIR="${OUTBASE}/${SAMPLE}/${RATE}pc/${N_READS}_reads"
        mkdir -p "$OUT_DIR"

        OUT_R1="${OUT_DIR}/${SAMPLE}_R1.fastq.gz"
        OUT_R2="${OUT_DIR}/${SAMPLE}_R2.fastq.gz"

        if [[ -s "$OUT_R1" && -s "$OUT_R2" ]]; then
            echo "[SKIP ] ${SAMPLE}/${RATE}pc/${N_READS}_reads — already exists"
            continue
        fi

        # ── Collect ISS files for this sample's seed ───────────────────────────
        ISS_R1=()
        ISS_R2=()
        for ISS_CAT in RNA_viruses RNA_phages; do
            ISS_DIR="${ISS_BASE}/${ISS_CAT}/${RATE}pc/${N_READS}_reads/seed_${SEED}"
            if [[ ! -d "$ISS_DIR" ]]; then
                echo "WARNING: ISS directory not found: ${ISS_DIR}" >&2
                continue
            fi
            for f in "${ISS_DIR}"/*_R1.fastq.gz; do [[ -s "$f" ]] && ISS_R1+=("$f"); done
            for f in "${ISS_DIR}"/*_R2.fastq.gz; do [[ -s "$f" ]] && ISS_R2+=("$f"); done
        done

        if [[ ${#ISS_R1[@]} -eq 0 ]]; then
            echo "WARNING: No ISS files found for seed=${SEED} ${RATE}pc / ${N_READS}_reads — skipping" >&2
            continue
        fi

        echo "----------------------------------------------------------------------"
        echo "[RUN  ] ${SAMPLE}/${RATE}pc/${N_READS}_reads | seed=${SEED} | ${#ISS_R1[@]} spike-in file(s) | $(date)"

        # ── Concatenate: real reads + seed-specific spike-in reads ─────────────
        # Write to .tmp first; rename only on success (prevents corrupt output
        # if the job is killed mid-write).
        cat "$REAL_R1" "${ISS_R1[@]}" > "${OUT_R1}.tmp" && mv "${OUT_R1}.tmp" "$OUT_R1"
        cat "$REAL_R2" "${ISS_R2[@]}" > "${OUT_R2}.tmp" && mv "${OUT_R2}.tmp" "$OUT_R2"

        echo "[DONE ] $OUT_DIR"

    done
done

echo ""
echo "======================================================================"
echo "Sample ${SAMPLE} (seed ${SEED}) complete."
echo "Ended : $(date)"
echo "======================================================================"
