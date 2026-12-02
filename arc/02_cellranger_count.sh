#!/bin/bash
#SBATCH --job-name=02_cellranger_count
#SBATCH --partition=normal_q
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=16
#SBATCH --mem=64G
#SBATCH --time=08:00:00
# Account, log path and --array are given on the sbatch command line (see README_ARC.md).
# One array task per row of the sample sheet (task 1 = first sample).

# Step 08 / ARC 2: Cell Ranger count for one sample: FASTQs -> filtered
# gene x cell matrix (filtered_feature_bc_matrix/), which the R template reads.
#   --create-bam false: BAM files are large and not needed for counting (Cell Ranger >= 8
#     requires this flag to be set explicitly).
#   Chemistry is detected automatically (v2, v3 or v4).
set -euo pipefail
source "${SLURM_SUBMIT_DIR:-$(dirname "$0")}/00_config.sh"   # submit from the arc/ folder
cd "$PROJ"
mkdir -p cellranger logs

# Cell Ranger: ARC module if set, otherwise the unpacked download
if [[ -n $CELLRANGER_MODULE ]]; then module load "$CELLRANGER_MODULE"; else export PATH=$CELLRANGER_DIR:$PATH; fi
cellranger --version

# Row N of the sample sheet (skip the header)
TASK=${SLURM_ARRAY_TASK_ID:-1}
IFS=, read -r SAMPLE FASTQ_DIR PREFIX GROUP SEX < <(sed -n "$((TASK + 1))p" "$SAMPLE_SHEET")
echo "host: $(hostname)  job: ${SLURM_JOB_ID:-none}  task: $TASK  sample: $SAMPLE  start: $(date)"

if [[ -s cellranger/$SAMPLE/outs/filtered_feature_bc_matrix/matrix.mtx.gz ]]; then
  echo "already done: cellranger/$SAMPLE"; exit 0
fi
rm -rf "cellranger/$SAMPLE"   # Cell Ranger refuses to reuse a half-finished folder

cd cellranger
cellranger count \
  --id="$SAMPLE" \
  --transcriptome="$PROJ/references/$REF_NAME" \
  --fastqs="$PROJ/$FASTQ_DIR" \
  --sample="$PREFIX" \
  --create-bam=false \
  --localcores="${SLURM_CPUS_PER_TASK:-16}" \
  --localmem=60

echo "--- metrics ---"; cat "$SAMPLE/outs/metrics_summary.csv"
echo "done: $(date)"
