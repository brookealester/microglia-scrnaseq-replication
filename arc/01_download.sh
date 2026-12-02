#!/bin/bash
#SBATCH --job-name=01_download
#SBATCH --partition=normal_q
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=8G
#SBATCH --time=04:00:00
# Account and log path are given on the sbatch command line (see README_ARC.md),
# because #SBATCH lines can't read variables from 00_config.sh.

# Step 08 / ARC 1: download the 10x mouse reference and the rehearsal FASTQs.
#   Reference: 10x refdata-gex-GRCm39-2024-A (10.3 GB, unpacks to ~15 GB)
#   Rehearsal: 10x "1k Brain Cells from an E18 Mouse" (v3 chemistry), FASTQs 7.1 GB,
#              plus 10x's own filtered matrix to compare our Cell Ranger output against.
# Downloads run as a job (not on the login node) and skip files already present.
set -euo pipefail
source "${SLURM_SUBMIT_DIR:-$(dirname "$0")}/00_config.sh"   # submit from the arc/ folder
cd "$PROJ"
mkdir -p references data/fastq data/10x_reference_output logs

echo "host: $(hostname)  job: ${SLURM_JOB_ID:-none}  start: $(date)"

get() {  # get URL DEST: resume-able download with retries
  local url=$1 dest=$2
  if [[ -s $dest && ! -e $dest.part ]]; then echo "have $dest"; return; fi
  touch "$dest.part"
  curl -fL --retry 5 --retry-delay 30 -C - -o "$dest" "$url"
  rm -f "$dest.part"
}

# Reference
if [[ ! -d references/$REF_NAME ]]; then
  get "$REF_URL" "references/$REF_NAME.tar.gz"
  tar -xzf "references/$REF_NAME.tar.gz" -C references
  rm "references/$REF_NAME.tar.gz"
fi
echo "reference: $(du -sh references/$REF_NAME | cut -f1)"

# Rehearsal FASTQs
BASE=https://cf.10xgenomics.com/samples/cell-exp/3.0.0/neuron_1k_v3
if [[ ! -d data/fastq/neuron_1k_v3_fastqs ]]; then
  get "$BASE/neuron_1k_v3_fastqs.tar" data/fastq/neuron_1k_v3_fastqs.tar
  tar -xf data/fastq/neuron_1k_v3_fastqs.tar -C data/fastq
  rm data/fastq/neuron_1k_v3_fastqs.tar
fi
ls -lh data/fastq/neuron_1k_v3_fastqs

# 10x's own result for the same FASTQs (Cell Ranger 3.0, mm10), for comparison
get "$BASE/neuron_1k_v3_filtered_feature_bc_matrix.h5" data/10x_reference_output/neuron_1k_v3_filtered_feature_bc_matrix.h5
get "$BASE/neuron_1k_v3_metrics_summary.csv" data/10x_reference_output/neuron_1k_v3_metrics_summary.csv || true

echo "done: $(date)"
