#!/bin/bash -l
#SBATCH --job-name=baqlava_spiked
#SBATCH --account=YOUR_SLURM_ACCOUNT
#SBATCH --mail-type=BEGIN,FAIL,END
#SBATCH --output=%x_%A_%a.out
#SBATCH --error=%x_%A_%a.err
#SBATCH --time=12:00:00
#SBATCH --partition=small
#SBATCH --ntasks=1
#SBATCH --nodes=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=16G

# =============================================================================
# baqlava_spiked_in.sh  —  SLURM array worker (one task per sample × rate × read count)
# =============================================================================
# Merges spiked-in R1 + R2 reads and (if present) the original unmatched reads
# into a single FASTQ, runs BAQLaVa, then removes the temporary merged file to
# save disk space.
# BAQLaVa does not distinguish between paired and unpaired reads, so merging
# all reads into one file is both correct and more efficient than two runs.
#
# Input  : {SPIKED_DIR}/{sample}/{rate}pc/{n}_reads/{sample}_R[1|2].fastq.gz
#           {READS_DIR}/{sample}/{sample}_trimmed_clean_unmatched.fastq.gz (optional)
# Output : {OUTBASE}/spiked-in/{sample}/{rate}pc/{n}_reads/
#   Profile: {sample}_{rate}pc_{n}reads_BAQLaVa_profile.txt
#
# Required environment variable (exported by run_baqlava_spiked_in.sh):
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
echo "BAQLaVa spiked-in — task ${SLURM_ARRAY_TASK_ID}"
echo "Sample: ${SAMPLE} | Rate: ${RATE}% | Reads: ${N_READS}"
echo "Started : $(date)"
echo "Node    : $(hostname)"
echo "Job ID  : ${SLURM_JOB_ID}"
echo "======================================================================"

# ── Paths (set PROJECT_ROOT, REF_DB_ROOT and APPTAINER_DIR before submitting) ─
SPIKED_DIR="${PROJECT_ROOT:?Set PROJECT_ROOT}/human-phiX_decontam/spiked-in"
READS_DIR="${PROJECT_ROOT:?Set PROJECT_ROOT}/human-phiX_decontam/fastq_files"
OUTBASE="${PROJECT_ROOT:?Set PROJECT_ROOT}/BAQLaVa/benchmarking"
APPTAINER_IMAGE="${APPTAINER_DIR:?Set APPTAINER_DIR}/BAQLaVa.sif"
DB_DIR="${REF_DB_ROOT:?Set REF_DB_ROOT}/BAQLaVa/data"
BIND_DIR="${PROJECT_ROOT:?Set PROJECT_ROOT}"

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

# ── Condition identifier (used for the merged FASTQ and BAQLaVa profile) ──────
# BAQLaVa names the output profile after the input file basename, so using
# a condition-specific identifier avoids collisions in the combined directory.
COND_ID="${SAMPLE}_${RATE}pc_${N_READS}reads"

# ── Output directory ──────────────────────────────────────────────────────────
OUTDIR="${OUTBASE}/spiked-in/${SAMPLE}/${RATE}pc/${N_READS}_reads"
mkdir -p "${OUTDIR}"

# ── Skip if already done ──────────────────────────────────────────────────────
if [[ -s "${OUTDIR}/${COND_ID}_BAQLaVa_profile.txt" ]]; then
    echo "[SKIP] ${SAMPLE}/${RATE}pc/${N_READS}_reads — BAQLaVa profile already exists"
    exit 0
fi

# ── Merge R1 + R2 + unmatched (if present) into a single FASTQ ───────────────
MERGED="${OUTDIR}/${COND_ID}.fastq.gz"

if [[ -s "${UNMATCHED}" ]]; then
    echo "Merging R1 + R2 + unmatched → ${MERGED}"
    cat "${R1}" "${R2}" "${UNMATCHED}" > "${MERGED}"
else
    echo "No unmatched reads found — merging R1 + R2 only → ${MERGED}"
    cat "${R1}" "${R2}" > "${MERGED}"
fi
[[ -s "${MERGED}" ]] || { echo "ERROR: merged FASTQ is empty: ${MERGED}" >&2; exit 1; }

# ── Run BAQLaVa ───────────────────────────────────────────────────────────────
# BAQLaVa writes log_file_name.log into the current working directory.
# cd to $TMPDIR (unique per array task) to avoid collisions, then rename and
# move the log to a stable output location after the run.
echo "Running BAQLaVa on: ${MERGED}"
cd "$TMPDIR"

apptainer exec --bind "${BIND_DIR}" "${APPTAINER_IMAGE}" \
    baqlava \
    -i "${MERGED}" \
    --nucdb "${DB_DIR}/BAQLaVa.V0.5.nucleotide" \
    --protdb "${DB_DIR}/BAQLaVa.V0.5.protein" \
    -o "${OUTDIR}" \
    --threads "${SLURM_CPUS_PER_TASK}" \
    --bypass-bacterial-depletion

# ── Move BAQLaVa internal log with a unique name ──────────────────────────────
[[ -f "$TMPDIR/log_file_name.log" ]] && \
    mv "$TMPDIR/log_file_name.log" \
       "${OUTBASE}/log_file_${SLURM_JOB_ID}_${SLURM_ARRAY_TASK_ID}.log"

# ── Validate output ───────────────────────────────────────────────────────────
PROFILE="${OUTDIR}/${COND_ID}_BAQLaVa_profile.txt"
[[ -s "${PROFILE}" ]] || { echo "ERROR: BAQLaVa profile not found or empty: ${PROFILE}" >&2; exit 1; }

# ── Remove temporary merged FASTQ to save disk space ─────────────────────────
echo "Removing temporary merged FASTQ: ${MERGED}"
rm -f "${MERGED}"

echo ""
echo "======================================================================"
echo "[DONE] ${SAMPLE} | ${RATE}pc | ${N_READS}_reads"
echo "Profile : ${PROFILE}"
echo "Ended   : $(date)"
echo "======================================================================"
