#!/bin/bash
# =============================================================================
# 00_config.sh  -- settings shared by every ARC script in this folder.
# Edit this file only; the other scripts read it.
# =============================================================================

# Slurm account and partition (TinkerCliffs). introtogds = class allocation used for
# the 16S project; for lab data, switch to the lab's allocation.
ACCOUNT=introtogds
PARTITION=normal_q

# Where everything lives on ARC (references, FASTQs, Cell Ranger output, logs).
# Needs ~30 GB free for the rehearsal (reference 10 GB + 15 GB unpacked, FASTQs 7 GB).
PROJ=/projects/intro2gds/I2GDS2026/Team2/MicrogliaSingleCell

# Cell Ranger. If ARC has a module, give its name; otherwise leave MODULE empty and
# put the path to the unpacked download in CELLRANGER_DIR (see README_ARC.md).
CELLRANGER_MODULE=""
CELLRANGER_DIR=$PROJ/software/cellranger

# 10x mouse reference (GRCm39 + GENCODE vM33, 10x release 2024-A)
REF_NAME=refdata-gex-GRCm39-2024-A
REF_URL=https://cf.10xgenomics.com/supp/cell-exp/${REF_NAME}.tar.gz

# Sample sheet: one row per 10x capture (see samples_rehearsal.csv)
SAMPLE_SHEET=$PROJ/arc/samples_rehearsal.csv
