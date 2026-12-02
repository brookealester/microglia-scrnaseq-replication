#!/bin/bash
# =============================================================================
# 00_config.sh  -- settings shared by every script in this folder.
# Edit this file for your cluster; the other scripts read it.
# =============================================================================

# Slurm allocation (account) and partition on your cluster
ACCOUNT=your_allocation
PARTITION=your_partition

# Project folder on the cluster (references, FASTQs, Cell Ranger output, logs).
# Needs ~30 GB free for the rehearsal (reference 10 GB + 15 GB unpacked, FASTQs 7 GB).
PROJ=/path/to/MicrogliaSingleCell

# Cell Ranger. If the cluster has a module, give its name; otherwise leave it empty and
# put the unpacked download in CELLRANGER_DIR (see README_HPC.md).
CELLRANGER_MODULE=""
CELLRANGER_DIR=$PROJ/software/cellranger

# 10x mouse reference (GRCm39 + GENCODE vM33, 10x release 2024-A)
REF_NAME=refdata-gex-GRCm39-2024-A
REF_URL=https://cf.10xgenomics.com/supp/cell-exp/${REF_NAME}.tar.gz

# Sample sheet: one row per 10x capture (see samples_rehearsal.csv)
SAMPLE_SHEET=$PROJ/hpc/samples_rehearsal.csv
