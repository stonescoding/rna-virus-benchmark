#!/bin/bash -l
#SBATCH --job-name=genomad_spiked
#SBATCH --account=YOUR_SLURM_ACCOUNT
#SBATCH --mail-type=BEGIN,FAIL,END
#SBATCH --output=%x_%A_%a.out
#SBATCH --error=%x_%A_%a.err
#SBATCH --time=04:00:00
#SBATCH --partition=small
#SBATCH --ntasks=1
#SBATCH --nodes=1
#SBATCH --cpus-per-task=16
#SBATCH --mem=64G

# =============================================================================
# genomad_spiked_in.sh  —  SLURM array worker (one task per sample × rate × read count)
# =============================================================================
# Runs geNomad end-to-end on MEGAHIT assemblies of spiked-in reads.
# The virus_summary.tsv produced here is used to compute the true positive
# rate of geNomad across mutation rates and spike-in read counts.
#
# Input  : {ASSEMBLY_BASE}/spike_in/{sample}/{rate}pc/{n}_reads/final.contigs.fa
# Output : {GENOMAD_BASE}/spiked-in/{sample}/{rate}pc/{n}_reads/
#
# Required environment variable (exported by run_genomad_spiked_in.sh):
#   CONDITIONS — path to the three-column conditions file
#                (columns: sample  mutation_rate  read_count)
# =============================================================================

set -euo pipefail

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
echo "geNomad spiked-in — task ${SLURM_ARRAY_TASK_ID}"
echo "Sample: ${SAMPLE} | Rate: ${RATE}% | Reads: ${N_READS}"
echo "Started : $(date)"
echo "Node    : $(hostname)"
echo "Job ID  : ${SLURM_JOB_ID}"
echo "======================================================================"

# ── Paths (set PROJECT_ROOT, REF_DB_ROOT and APPTAINER_DIR before submitting) ─
ASSEMBLY_BASE="${PROJECT_ROOT:?Set PROJECT_ROOT}/MEGAHIT/benchmarking"
GENOMAD_BASE="${PROJECT_ROOT:?Set PROJECT_ROOT}/geNomad/benchmarking"
GENOMAD_SIF="${APPTAINER_DIR:?Set APPTAINER_DIR}/geNomad.sif"
GENOMAD_DB="${REF_DB_ROOT:?Set REF_DB_ROOT}/geNomad/genomad_db"

# ── Input contig file ─────────────────────────────────────────────────────────
CONTIG_FILE="${ASSEMBLY_BASE}/spike_in/${SAMPLE}/${RATE}pc/${N_READS}_reads/final.contigs.fa"
[[ -s "${CONTIG_FILE}" ]] || {
    echo "ERROR: contig file not found or empty: ${CONTIG_FILE}" >&2; exit 1;
}

# ── Output directory ──────────────────────────────────────────────────────────
OUTPUT_DIR="${GENOMAD_BASE}/spiked-in/${SAMPLE}/${RATE}pc/${N_READS}_reads"

echo "Input  : ${CONTIG_FILE}"
echo "Output : ${OUTPUT_DIR}"
echo "DB     : ${GENOMAD_DB}"

# ── Validate DB and SIF ───────────────────────────────────────────────────────
[[ -d "${GENOMAD_DB}" ]] || { echo "ERROR: geNomad DB not found: ${GENOMAD_DB}" >&2; exit 1; }
[[ -f "${GENOMAD_SIF}" ]] || { echo "ERROR: geNomad SIF not found: ${GENOMAD_SIF}" >&2; exit 1; }

# ── Skip if already done ──────────────────────────────────────────────────────
# geNomad names summary files after the input FASTA prefix (final.contigs)
INPUT_PREFIX=$(basename "${CONTIG_FILE}" | sed 's/\.[^.]*$//')
VIRUS_SUMMARY="${OUTPUT_DIR}/${INPUT_PREFIX}_summary/${INPUT_PREFIX}_virus_summary.tsv"

if [[ -s "${VIRUS_SUMMARY}" ]]; then
    echo "[SKIP] ${SAMPLE}/${RATE}pc/${N_READS}_reads — virus_summary.tsv already exists"
    exit 0
fi

# ── Input statistics ──────────────────────────────────────────────────────────
n_contigs=$(grep -c '^>' "${CONTIG_FILE}" || echo "0")
echo "Total contigs: ${n_contigs}"

# ── Prepare output directory ──────────────────────────────────────────────────
# geNomad creates OUTPUT_DIR itself; it must not exist beforehand.
[[ -n "${OUTPUT_DIR}" ]] || { echo "ERROR: OUTPUT_DIR is empty" >&2; exit 1; }
mkdir -p "${GENOMAD_BASE}/spiked-in/${SAMPLE}/${RATE}pc"
rm -rf "${OUTPUT_DIR}"

# ── Run geNomad ───────────────────────────────────────────────────────────────
THREADS="${SLURM_CPUS_PER_TASK:-1}"

echo ""
echo "Running geNomad (--relaxed, --splits 8, --threads ${THREADS})..."

apptainer exec \
    --bind "${PROJECT_ROOT}:${PROJECT_ROOT}" \
    "${GENOMAD_SIF}" \
    genomad end-to-end \
        --cleanup \
        --splits 8 \
        --relaxed \
        --threads "${THREADS}" \
        "${CONTIG_FILE}" \
        "${OUTPUT_DIR}" \
        "${GENOMAD_DB}"

# ── Validate output and print summary ─────────────────────────────────────────
echo ""
echo "======================================================================"
if [[ -s "${VIRUS_SUMMARY}" ]]; then
    n_viruses=$(tail -n +2 "${VIRUS_SUMMARY}" | wc -l || echo "0")
    echo "[DONE] ${SAMPLE} | ${RATE}pc | ${N_READS}_reads"
    echo "  Contigs analysed : ${n_contigs}"
    echo "  Viral sequences  : ${n_viruses}"
    echo "  Virus summary    : ${VIRUS_SUMMARY}"
else
    echo "WARNING: virus_summary.tsv not found — geNomad may have failed" >&2
    echo "Checking output directory:"
    find "${OUTPUT_DIR}" -type f -name "*summary.tsv" 2>/dev/null || echo "  No summary files found"
fi
echo "Ended : $(date)"
echo "======================================================================"
