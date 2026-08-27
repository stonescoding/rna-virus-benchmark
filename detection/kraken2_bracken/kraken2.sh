#!/bin/bash -l
#SBATCH --job-name=kraken2_spiked_k35
#SBATCH --account=YOUR_SLURM_ACCOUNT
#SBATCH --mail-type=BEGIN,FAIL,END
#SBATCH --output=%x_%A_%a.out
#SBATCH --error=%x_%A_%a.err
#SBATCH --time=02:00:00
#SBATCH --partition=small
#SBATCH --ntasks=1
#SBATCH --nodes=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=10GB

# =============================================================================
# kraken2.sh  —  SLURM array worker (one task per sample × rate × read count)
# =============================================================================
# Runs Kraken2 (kmer=35) on spiked-in reads for every (sample, mutation rate,
# spike-in read count) combination.
# Two runs are performed per condition:
#   (A) Paired-end run  : spiked R1 + R2
#   (B) Single-end run  : original unmatched reads (optional — skipped if absent)
#
# Input  : {SPIKED_DIR}/{sample}/{rate}pc/{n}_reads/{sample}_R[1|2].fastq.gz
#           {READS_DIR}/{sample}/{sample}_trimmed_clean_unmatched.fastq.gz (optional)
# Output : {OUTBASE}/{sample}/{rate}pc/{n}_reads/
#
# Required environment variable (exported by run_kraken2.sh):
#   CONDITIONS — path to the three-column conditions file
#                (columns: sample  mutation_rate  read_count)
# =============================================================================

set -euo pipefail

# ── Module ────────────────────────────────────────────────────────────────────
module load biokit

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
echo "Kraken2 spiked-in k35 — task ${SLURM_ARRAY_TASK_ID}"
echo "Sample: ${SAMPLE} | Rate: ${RATE}% | Reads: ${N_READS}"
echo "Started : $(date)"
echo "======================================================================"

# ── Paths (set PROJECT_ROOT and REF_DB_ROOT before submitting) ────────────────
SPIKED_DIR="${PROJECT_ROOT:?Set PROJECT_ROOT}/human-phiX_decontam/spiked-in"
READS_DIR="${PROJECT_ROOT:?Set PROJECT_ROOT}/human-phiX_decontam/fastq_files"
OUTBASE="${PROJECT_ROOT:?Set PROJECT_ROOT}/kraken2/benchmarking/ICTV_RNA_viruses_k35/spiked-in"
KRAKEN_DB="${REF_DB_ROOT:?Set REF_DB_ROOT}/kraken2/ICTV/kraken2_ICTV_RNA_viruses_k35"

# ── Input reads ───────────────────────────────────────────────────────────────
INPUT_DIR="${SPIKED_DIR}/${SAMPLE}/${RATE}pc/${N_READS}_reads"
R1="${INPUT_DIR}/${SAMPLE}_R1.fastq.gz"
R2="${INPUT_DIR}/${SAMPLE}_R2.fastq.gz"
UNMATCHED="${READS_DIR}/${SAMPLE}/${SAMPLE}_trimmed_clean_unmatched.fastq.gz"

[[ -s "$R1" ]] || { echo "ERROR: R1 not found or empty: $R1" >&2; exit 1; }
[[ -s "$R2" ]] || { echo "ERROR: R2 not found or empty: $R2" >&2; exit 1; }

echo "R1        : $R1"
echo "R2        : $R2"
echo "Unmatched : $UNMATCHED"

# ── Output directory ──────────────────────────────────────────────────────────
OUTDIR="${OUTBASE}/${SAMPLE}/${RATE}pc/${N_READS}_reads"
mkdir -p "$OUTDIR"

# ── Validate Kraken DB ────────────────────────────────────────────────────────
[[ -d "$KRAKEN_DB" ]] || { echo "ERROR: Kraken DB not found: $KRAKEN_DB" >&2; exit 1; }

# ── Kraken2 options:
# --use-names         : human-readable taxon names in output
# --report-zero-counts: include zero-count taxa in report (easier to merge)

KRAKEN_THREADS="${SLURM_CPUS_PER_TASK:-1}"

PAIRED_RPT="${OUTDIR}/${SAMPLE}_kraken2_report_paired_reads.txt"
PAIRED_TSV="${OUTDIR}/${SAMPLE}_kraken2_classifications_paired_reads.tsv"
# Kraken2 appends _1 and _2 when --paired is used (# is the placeholder)
CLASSIFIED_PAIRED_PREFIX="${OUTDIR}/${SAMPLE}_classified_paired_reads"

# ── (A) Paired-end run ────────────────────────────────────────────────────────
echo ""
echo "--- (A) Paired-end run ---"

if [[ -s "${PAIRED_RPT}" ]]; then
    echo "[SKIP] Paired report already exists: ${PAIRED_RPT}"
else
    kraken2 \
      --db "$KRAKEN_DB" \
      --paired \
      --threads "$KRAKEN_THREADS" \
      --use-names \
      --report-zero-counts \
      --classified-out "${CLASSIFIED_PAIRED_PREFIX}#.fastq" \
      --output  "$PAIRED_TSV" \
      --report  "$PAIRED_RPT" \
      "$R1" "$R2"

    # Gzip classified paired reads
    for f in "${CLASSIFIED_PAIRED_PREFIX}_1.fastq" "${CLASSIFIED_PAIRED_PREFIX}_2.fastq"; do
        [[ -s "$f" ]] && gzip -f "$f" || true
    done

    echo "Paired run complete."
fi

# ── (B) Single-end run on unmatched reads (if present) ───────────────────────
echo ""
echo "--- (B) Unmatched reads run ---"

UNMATCHED_RPT="${OUTDIR}/${SAMPLE}_kraken2_report_unmatched_reads.txt"
UNMATCHED_TSV="${OUTDIR}/${SAMPLE}_kraken2_classifications_unmatched_reads.tsv"
CLASSIFIED_UNMATCHED="${OUTDIR}/${SAMPLE}_classified_unmatched_reads.fastq"

if [[ ! -s "${UNMATCHED}" ]]; then
    echo "[SKIP] No unmatched reads file found for ${SAMPLE}: ${UNMATCHED}"
else
    if [[ -s "${UNMATCHED_RPT}" ]]; then
        echo "[SKIP] Unmatched report already exists: ${UNMATCHED_RPT}"
    else
        kraken2 \
          --db "$KRAKEN_DB" \
          --threads "$KRAKEN_THREADS" \
          --use-names \
          --report-zero-counts \
          --classified-out "$CLASSIFIED_UNMATCHED" \
          --output  "$UNMATCHED_TSV" \
          --report  "$UNMATCHED_RPT" \
          "$UNMATCHED"

        # Gzip classified unmatched reads
        [[ -s "$CLASSIFIED_UNMATCHED" ]] && gzip -f "$CLASSIFIED_UNMATCHED" || true

        echo "Unmatched run complete."
    fi
fi

echo ""
echo "======================================================================"
echo "[DONE] ${SAMPLE} | ${RATE}pc | ${N_READS}_reads"
echo "Output directory : ${OUTDIR}"
echo "  Paired report    : ${PAIRED_RPT}"
if [[ -s "${UNMATCHED_RPT}" ]]; then
echo "  Unmatched report : ${UNMATCHED_RPT}"
fi
echo "Ended : $(date)"
echo "======================================================================"
