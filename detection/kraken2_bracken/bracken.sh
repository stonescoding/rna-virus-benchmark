#!/bin/bash -l
#SBATCH --job-name=bracken_spiked_in_k35
#SBATCH --account=YOUR_SLURM_ACCOUNT
#SBATCH --mail-type=BEGIN,FAIL,END
#SBATCH --output=%x_%A_%a.out
#SBATCH --error=%x_%A_%a.err
#SBATCH --time=00:20:00
#SBATCH --partition=small
#SBATCH --ntasks=1
#SBATCH --nodes=1
#SBATCH --cpus-per-task=2
#SBATCH --mem=1G

# =============================================================================
# bracken.sh  —  SLURM array worker (one task per sample × rate × read count)
# =============================================================================
# Runs Bracken (kmer=35) on the combined Kraken2 report for each spiked-in
# condition (sample × mutation_rate × spike-in read count).  Used to evaluate
# the sensitivity of abundance re-estimation across the factorial design.
#
# Input  : {KRAKEN_DIR}/{sample}/{rate}pc/{n}_reads/{sample}_kraken2_report_combined.txt
# Output : {OUTBASE}/{sample}/{rate}pc/{n}_reads/{cond_id}_bracken_S.txt
#          where cond_id = {sample}_{rate}pc_{n_reads}reads
#
# NOTE: READ_LEN must match a pre-built kmer distribution file in the Bracken
#       database directory (database{READ_LEN}mers.kmer_distrib).  Adjust if
#       your sequencing read length differs.
#
# Required environment variable (exported by run_bracken.sh):
#   CONDITIONS — path to the three-column conditions file
#                (columns: sample  mutation_rate  read_count)
# =============================================================================

set -euo pipefail

# ── Modules ───────────────────────────────────────────────────────────────────
module load biokit
module load bracken/3.1

# ── Validate inputs ───────────────────────────────────────────────────────────
[[ -n "${CONDITIONS:-}" ]] || { echo "ERROR: CONDITIONS not set" >&2; exit 1; }
[[ -f "$CONDITIONS"     ]] || { echo "ERROR: CONDITIONS not found: $CONDITIONS" >&2; exit 1; }

# ── Resolve condition for this array task ─────────────────────────────────────
read -r SAMPLE RATE N_READS <<< \
    "$(awk -v n="${SLURM_ARRAY_TASK_ID}" 'NR == n { print; exit }' "$CONDITIONS")"

[[ -n "${SAMPLE:-}"  ]] || { echo "ERROR: empty SAMPLE at line ${SLURM_ARRAY_TASK_ID}"  >&2; exit 1; }
[[ -n "${RATE:-}"    ]] || { echo "ERROR: empty RATE at line ${SLURM_ARRAY_TASK_ID}"    >&2; exit 1; }
[[ -n "${N_READS:-}" ]] || { echo "ERROR: empty N_READS at line ${SLURM_ARRAY_TASK_ID}" >&2; exit 1; }

echo "======================================================================"
echo "Bracken spiked-in k35 — task ${SLURM_ARRAY_TASK_ID}"
echo "Sample: ${SAMPLE} | Rate: ${RATE}% | Reads: ${N_READS}"
echo "Started : $(date)"
echo "======================================================================"

# ── Paths (set PROJECT_ROOT and REF_DB_ROOT before submitting) ────────────────
KRAKEN_DIR="${PROJECT_ROOT:?Set PROJECT_ROOT}/kraken2/benchmarking/ICTV_RNA_viruses_k35/spiked-in"
OUTBASE="${PROJECT_ROOT:?Set PROJECT_ROOT}/bracken/benchmarking/ICTV_RNA_viruses_k35/spiked-in"
BRACKEN_DB="${REF_DB_ROOT:?Set REF_DB_ROOT}/kraken2/ICTV/kraken2_ICTV_RNA_viruses_k35"

READ_LEN=125        # must match a database{READ_LEN}mers.kmer_distrib file in BRACKEN_DB
BRACKEN_LEVEL=S     # species-level abundance re-estimation

# ── Condition identifier ──────────────────────────────────────────────────────
COND_ID="${SAMPLE}_${RATE}pc_${N_READS}reads"

# ── Input report ──────────────────────────────────────────────────────────────
IN_REPORT="${KRAKEN_DIR}/${SAMPLE}/${RATE}pc/${N_READS}_reads/${SAMPLE}_kraken2_report_combined.txt"
[[ -s "$IN_REPORT" ]] || { echo "ERROR: Combined Kraken2 report not found or empty: $IN_REPORT" >&2; exit 1; }

echo "Report : $IN_REPORT"

# ── Check for species-level classified reads ──────────────────────────────────
SPECIES_READS=$(awk '$4 == "S" { sum += $3 } END { print sum+0 }' "$IN_REPORT")
if [[ "$SPECIES_READS" -eq 0 ]]; then
    echo "[INFO] No reads classified at species level — skipping Bracken for ${COND_ID}."
    exit 0
fi
echo "Species-level reads : ${SPECIES_READS}"

# ── Output directory ──────────────────────────────────────────────────────────
OUTDIR="${OUTBASE}/${SAMPLE}/${RATE}pc/${N_READS}_reads"
mkdir -p "$OUTDIR"

# ── Skip if already done ──────────────────────────────────────────────────────
if [[ -s "${OUTDIR}/${COND_ID}_bracken_${BRACKEN_LEVEL}.txt" ]]; then
    echo "[SKIP] ${COND_ID} — Bracken output already exists"
    exit 0
fi

# ── Validate Bracken DB ───────────────────────────────────────────────────────
[[ -d "$BRACKEN_DB" ]] || { echo "ERROR: Bracken DB not found: $BRACKEN_DB" >&2; exit 1; }

# ── Run Bracken ───────────────────────────────────────────────────────────────
bracken \
    -d "$BRACKEN_DB" \
    -i "$IN_REPORT" \
    -o "${OUTDIR}/${COND_ID}_bracken_${BRACKEN_LEVEL}.txt" \
    -l "$BRACKEN_LEVEL" \
    -r "$READ_LEN" \
    -t 0

echo ""
echo "======================================================================"
echo "[DONE] ${SAMPLE} | ${RATE}pc | ${N_READS}_reads"
echo "Output : ${OUTDIR}/${COND_ID}_bracken_${BRACKEN_LEVEL}.txt"
echo "Ended  : $(date)"
echo "======================================================================"
