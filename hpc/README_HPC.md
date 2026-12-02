# Cell Ranger on a Slurm cluster (step 08 rehearsal)

Turns 10x FASTQs into the gene x cell matrices the R template reads. Cell Ranger runs on Linux and
needs ~64 GB RAM, so it runs on an HPC cluster rather than a laptop. Rehearsal dataset: 10x
"1k Brain Cells from an E18 Mouse" (v3 chemistry, one sample), chosen because 10x publishes its own
Cell Ranger output for it, so the run can be checked.

| File | What it does |
|---|---|
| `00_config.sh` | Allocation, partition, project folder, Cell Ranger location, reference. **Edit only this.** |
| `samples_rehearsal.csv` | One row per 10x capture: `sample_id, fastq_dir, fastq_prefix, group, sex` |
| `01_download.sh` | Slurm job: downloads the reference (10.3 GB) and rehearsal FASTQs (7.1 GB) |
| `02_cellranger_count.sh` | Slurm array job: `cellranger count`, one task per sample |

Below, `username@your-cluster` is your login, and `/path/to/MicrogliaSingleCell` is the project
folder on the cluster (the same as `PROJ` in `00_config.sh`).

## 1. Set up and copy this folder to the cluster

Fill in `ACCOUNT`, `PARTITION` and `PROJ` in `00_config.sh`, then from the project folder on your computer:

```
ssh username@your-cluster "mkdir -p /path/to/MicrogliaSingleCell"
scp -r hpc username@your-cluster:/path/to/MicrogliaSingleCell/
```

## 2. Log in and start the downloads

```bash
ssh username@your-cluster
cd /path/to/MicrogliaSingleCell/hpc
sed -i 's/\r$//' *.sh *.csv          # remove Windows line endings if any
source 00_config.sh                  # loads ACCOUNT and PARTITION
mkdir -p ../logs
sbatch --account="$ACCOUNT" --partition="$PARTITION" --output=../logs/%x_%j.out 01_download.sh
```

Downloads take ~30-90 min. Check with `squeue -u $USER` and `tail ../logs/01_download_*.out`.

## 3. Get Cell Ranger (while the download runs)

See whether the cluster provides it:

```bash
module spider cellranger
```

- **If a module is listed** (e.g. `CellRanger/9.0.1`): put its name in `00_config.sh`
  (`CELLRANGER_MODULE="CellRanger/9.0.1"`).
- **If not:** on https://www.10xgenomics.com/support/software/cell-ranger/downloads fill in the
  short form; it shows a `curl -o cellranger-X.Y.Z.tar.gz "https://..."` command. On the cluster:

```bash
mkdir -p ../software && cd ../software
curl -o cellranger.tar.gz "PASTE-THE-LINK-FROM-10X-HERE"
tar -xzf cellranger.tar.gz && rm cellranger.tar.gz
ln -sfn "$(ls -d cellranger-*/ | head -1)" cellranger    # so 00_config.sh finds it
./cellranger/cellranger --version
cd ../hpc
```

## 4. Run Cell Ranger (after the download job finishes)

```bash
source 00_config.sh
N=$(( $(wc -l < samples_rehearsal.csv) - 1 ))      # number of samples
sbatch --account="$ACCOUNT" --partition="$PARTITION" --output=../logs/%x_%A_%a.out --array=1-$N 02_cellranger_count.sh
```

About 30-60 min for the rehearsal sample. Output: `../cellranger/neuron_1k_v3/outs/`
(`web_summary.html`, `metrics_summary.csv`, `filtered_feature_bc_matrix/`).

## 5. Check against 10x's own run

```bash
cat ../cellranger/neuron_1k_v3/outs/metrics_summary.csv
```

10x reports 1,301 cells for this dataset (Cell Ranger 3.0, mm10 reference). A newer Cell Ranger and
the GRCm39 reference should give a similar but not identical cell count.

## 6. Bring the result back (from your computer)

```
scp -r username@your-cluster:/path/to/MicrogliaSingleCell/cellranger/neuron_1k_v3/outs data/cellranger_rehearsal_neuron_1k_v3
```

## For a real study

Add one row per mouse to a new sample sheet (`group` = e.g. Sham or mTBI, `sex` = male/female), point
`SAMPLE_SHEET` in `00_config.sh` to it, and run step 4 with `--array=1-<number of mice>`.
