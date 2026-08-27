#!/bin/bash -l
#SBATCH --job-name=vitap_spiked
#SBATCH --account=YOUR_SLURM_ACCOUNT
#SBATCH --mail-type=BEGIN,FAIL,END
#SBATCH --output=%x_%A_%a.out
#SBATCH --error=%x_%A_%a.err
#SBATCH --time=04:00:00
#SBATCH --partition=small
#SBATCH --ntasks=1
#SBATCH --nodes=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=32G

# =============================================================================
# vitap_spiked_in.sh  —  SLURM array worker (one task per sample × rate × read count)
# =============================================================================
# Runs VITAP taxonomic assignment on MEGAHIT assemblies of spiked-in reads.
# The best_determined_lineages.tsv produced here is used to compute the true
# positive rate of VITAP across mutation rates and spike-in read counts.
#
# Input  : {ASSEMBLY_BASE}/spike_in/{sample}/{rate}pc/{n}_reads/final.contigs.fa
# Output : {OUT_BASE}/{sample}/{rate}pc/{n}_reads/best_determined_lineages.tsv
#
# Required environment variable (exported by run_vitap_spiked_in.sh):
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
echo "VITAP spiked-in — task ${SLURM_ARRAY_TASK_ID}"
echo "Sample: ${SAMPLE} | Rate: ${RATE}% | Reads: ${N_READS}"
echo "Started : $(date)"
echo "Node    : $(hostname)"
echo "Job ID  : ${SLURM_JOB_ID}"
echo "======================================================================"

# ── Paths (set PROJECT_ROOT, REF_DB_ROOT and APPTAINER_DIR before submitting) ─
VITAP_SIF="${APPTAINER_DIR:?Set APPTAINER_DIR}/VITAP_v1.10.sif"
VITAP_DB="${REF_DB_ROOT:?Set REF_DB_ROOT}/VITAP_new/DB_ICTV_RNA_viruses"
ASSEMBLY_BASE="${PROJECT_ROOT:?Set PROJECT_ROOT}/MEGAHIT/benchmarking"
OUT_BASE="${PROJECT_ROOT:?Set PROJECT_ROOT}/VITAP/benchmarking/spiked-in"

INPUT_FASTA="${ASSEMBLY_BASE}/spike_in/${SAMPLE}/${RATE}pc/${N_READS}_reads/final.contigs.fa"
OUTPUT_PARENT="${OUT_BASE}/${SAMPLE}/${RATE}pc"
OUTPUT_DIR="${OUTPUT_PARENT}/${N_READS}_reads"

echo ""
echo "Sample:           ${SAMPLE}"
echo "Mutation rate:    ${RATE}%"
echo "Read count:       ${N_READS}"
echo "Input FASTA:      ${INPUT_FASTA}"
echo "Output directory: ${OUTPUT_DIR}"
echo "VITAP database:   ${VITAP_DB}"
echo ""

# ── Validate inputs ───────────────────────────────────────────────────────────
[[ -s "${INPUT_FASTA}" ]] || {
    echo "ERROR: MEGAHIT contig FASTA not found or empty: ${INPUT_FASTA}" >&2; exit 1;
}
[[ -d "${VITAP_DB}" ]] || {
    echo "ERROR: VITAP database not found: ${VITAP_DB}" >&2; exit 1;
}
[[ -f "${VITAP_SIF}" ]] || {
    echo "ERROR: VITAP SIF not found: ${VITAP_SIF}" >&2; exit 1;
}

n_seqs=$(grep -c "^>" "${INPUT_FASTA}" || true)
echo "MEGAHIT contigs: ${n_seqs}"

# ── Skip if already completed ─────────────────────────────────────────────────
if [[ -f "${OUTPUT_DIR}/best_determined_lineages.tsv" ]]; then
    echo "[SKIP] Output already exists for ${SAMPLE}/${RATE}pc/${N_READS}_reads — skipping VITAP."
    exit 0
fi

# ── Prepare output directory ──────────────────────────────────────────────────
rm -rf "${OUTPUT_DIR}"
mkdir -p "${OUTPUT_PARENT}"

echo "Starting VITAP..."
echo ""

# ── Run VITAP ─────────────────────────────────────────────────────────────────
# Run from OUTPUT_PARENT so the relative -o resolves correctly
cd "${OUTPUT_PARENT}"

apptainer run \
    --bind "${PROJECT_ROOT}:${PROJECT_ROOT}" \
    "${VITAP_SIF}" \
    assignment \
        -i "${INPUT_FASTA}" \
        -d "${VITAP_DB}" \
        -o "${N_READS}_reads"

# ── Validate output and print summary ─────────────────────────────────────────
echo ""
echo "======================================================================"
if [[ -f "${OUTPUT_DIR}/best_determined_lineages.tsv" ]]; then
    n_annotated=$(tail -n +2 "${OUTPUT_DIR}/best_determined_lineages.tsv" | wc -l || echo "0")
    echo "VITAP completed successfully!"
    echo "----------------------------------------"
    echo "Sample:                ${SAMPLE} | ${RATE}pc | ${N_READS} reads"
    echo "Input contigs:         ${n_seqs}"
    echo "Sequences annotated:   ${n_annotated}"
    echo "Output:                ${OUTPUT_DIR}/best_determined_lineages.tsv"
    echo "----------------------------------------"
else
    echo "WARNING: VITAP did not complete successfully for ${SAMPLE}/${RATE}pc/${N_READS}_reads" >&2
    echo "Expected output not found: ${OUTPUT_DIR}/best_determined_lineages.tsv"
    echo "Contents of output directory:"
    ls -lh "${OUTPUT_DIR}" 2>/dev/null || echo "Output directory not found"
fi
echo "Done: ${SAMPLE} | ${RATE}pc | ${N_READS}_reads"
echo "Ended : $(date)"
echo "======================================================================"
