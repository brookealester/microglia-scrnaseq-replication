# Microglia single-cell RNA-seq: replicating Hammond et al. 2019 (Fig 1 + Fig 2C)

Built by Brooke A. Lester (Neuroscience PhD, Virginia Tech).

**Goal:** build and test a single-cell pipeline by replicating Figure 1 (A–G) and Figure 2C of
Hammond, T. R. et al. (2019). Single-cell RNA sequencing of microglia throughout the mouse lifespan and in
the injured brain reveals complex cell-state changes. *Immunity*, 50(1), 253–271.
https://doi.org/10.1016/j.immuni.2018.11.004. The same pipeline is set up to run on future
**whole-brain FACS-sorted microglia, Sham vs mild TBI** data (`template/`).

- **Data:** GEO **GSE121654** (SRA PRJNA498043). We start from the authors' Cell Ranger 1.2 count
  matrices (`*.dge.txt.gz`, 137 MB, downloaded by step 01), not FASTQ (see "Why not FASTQ" below).
- **Compute:** a Windows laptop (15 GB RAM, R 4.6.1). Cell Ranger, when needed, runs on Virginia Tech's
  ARC cluster (`arc/`).

## How to reproduce

```
# from this folder, R 4.6.1
Rscript scripts/00b_restore_from_snapshot.R      # exact package versions from renv.lock (no Rtools needed)
Rscript scripts/01_download_geo.R                # GEO count matrices + sample metadata
Rscript scripts/02_load_merge_qc.R               # then 03, 04, 04b, 05, 06, 07 in order
```

Large intermediate objects (Seurat `.rds`, up to ~1 GB) go to a work folder outside the project:
`../MicrogliaSingleCell_work` by default, or set `MICROGLIA_WORK_DIR` (e.g. in `.Renviron`).

## Status

| Step | Script | What | Status | Matches paper? |
|---|---|---|---|---|
| 00 | `00_setup_environment.R` | Install packages, lock versions (renv) | Done | n/a |
| 01 | `01_download_geo.R` | Download 47 count matrices + build metadata | Done | Yes: 41 mice, 29 M / 12 F |
| 02 | `02_load_merge_qc.R` | Load + merge, repair gene names, QC (≥650 genes/cell, genes in ≥20 cells); mito % and doublets reported, not filtered | Done | 80,356 cells, 15,423 genes (paper's 76,149 is after step 03) |
| 00b | `00b_restore_from_snapshot.R` | Rebuild the renv library on a new Windows computer from Posit's dated binary snapshot (no Rtools needed) | Done | n/a |
| 03 | `03_round1_remove_nonmicroglia.R` | Round 1 clustering (50 PCs, res 0.8, no Harmony): flag contaminant clusters by marker scores, keep microglia + Mono/Mac; silhouette scores | Done | Yes: neurons form their own island (Fig S2B); 77,915 cells kept vs 76,149 (+2.3%) |
| 04 | `04_round2_harmony_tsne.R` | Round 2 clustering: 40 PCs, res 0.8, tSNE (Fig 1B) + UMAP; no batch correction; technical genes excluded from variable genes (main). Comparisons kept: Harmony by mouse, and all genes | Done (20.0 min) | Yes: **15 clusters = 13 microglia + 2 Mono/Mac, same count as the paper**; ages separate as in Fig 1C |
| 04b | `04b_cluster_by_mouse.R` | Which mice make up each cluster (table + heatmap); flags clusters driven by 1-2 mice | Done | 1 flagged cluster (10: 84% one mouse) |
| 05 | `05_cluster_markers.R` | Cluster markers (>= 1.5-fold, BH p < 1e-4); proposed match to paper clusters; mouse/batch flags; sex-gene check | Done (2.9 min) | Matched 2a, 2b, 2c, 4, 7, 8, 9, Mono/Mac; not 1, 6; 3 vs 5 unclear (see below) |
| 06 | `06_figure_panels.R` | Figure panels 1B, 1C, 1E-G on the final tSNE (paper's YlOrBr scale; fold change vs paper per gene) | Done (~3 min) | Yes for layout, canonical genes and cluster genes; fold changes see below |
| 07 | `07_proportions.R` | % cells per cluster by condition (Fig 1D) with two-way ANOVA + Tukey (paper) and propeller (per-mouse); proportion of sample counts for Ms4a7/Ccr1/Ms4a6c (Fig 2C) | Done (~1 min) | Yes: same age/injury pattern as Fig 1D; Ms4a7 microglia signal at E14.5 (Fig 2C) |
| 08 | `arc/` + `template/` | Reusable template for Sham vs mTBI: Cell Ranger on ARC (`arc/README_ARC.md`); R template T1-T4 (QC, cleaning, mapping to the paper's states, propeller + pseudobulk DESeq2; `template/README.md`) | R template done and rehearsed; ARC Cell Ranger rehearsal in progress | Rehearsal (Saline vs LPC) recovers the known result: interferon state 9 8x higher after LPC (FDR 0.001) |

## Software versions (reproducibility)

Every package version is recorded in **`renv.lock`**. To rebuild the identical environment on
any computer: open R in this folder and run `renv::restore()` (or run `scripts/00_setup_environment.R`
the first time). Key versions are listed in `results/00_environment/key_package_versions.csv`, and each step
saves its own `sessionInfo.txt` in its results folder.

| Software | Version |
|---|---|
| R | 4.6.1 |
| Bioconductor | 3.23 |
| Seurat / SeuratObject | 6.0.0 / 5.4.0 |
| harmony | 2.0.5 |
| scDblFinder | 1.26.9 |
| DESeq2 | 1.52.0 |
| speckle | 1.12.0 |
| data.table | 1.18.6.1 |
| ggplot2 | 4.0.3 |
| renv | 1.3.1 |

The package library can live outside the project (`RENV_PATHS_LIBRARY_ROOT` in `.Renviron`), which
keeps cloud-synced folders from syncing thousands of package files.

## Dataset (step 01 results)

| Condition | Experiment (batch) | 10x chemistry | Samples | M / F | Cells in files | Cells ≥650 genes |
|---|---|---|---|---|---|---|
| E14.5 | Development_v1 | v1 | 8 | 4 / 4 | 24,112 | 19,284 |
| P4/P5 | Development_v1 | v1 | 8 | 4 / 4 | 25,728 | 17,770 |
| P30 | Juvenile_Adult_Aged | v2 | 4 | 4 / 0 | 9,791 | 8,678 |
| P100 | Juvenile_Adult_Aged | v2 | 8 | 4 / 4 | 17,686 | 15,808 |
| P540 | Juvenile_Adult_Aged | v2 | 4 | 4 / 0 | 8,077 | 7,136 |
| Control WB | Injury | v2 | 3 | 3 / 0 | 7,841 | 6,505 |
| Saline WM | Injury | v2 | 3 | 3 / 0 | 2,724 | 2,510 |
| LPC WM | Injury | v2 | 3 | 3 / 0 | 2,794 | 2,665 |
| **Fig 1 total** | | | **41** | **29 / 12** | **98,753** | **80,356** |
| P5 Percoll test (excluded) | Percoll_test | v2 | 6 | 0 / 6 | 15,297 | 14,474 |

Notes:
- The paper's 76,149 cells is **after** removing non-microglial cell types, so the 80,356 cells that pass
  the 650-gene filter are the right ballpark.
- **Chemistry is a batch variable:** GEO's processing notes say samples 1–16 (E14.5, P4, P5) used 10x v1
  and samples 17–47 used v2. Chemistry is therefore confounded with age (all the young samples are v1), so
  batch correction must be done carefully so it doesn't erase real developmental differences.
- Files contain different gene sets (11,920–16,442 genes; genes with no counts were dropped per sample),
  and gene names were altered by R (`X0610007P14Rik`). Step 02 handles both.
- LPC/Saline WM are micro-dissected subcortical white matter; everything else is whole brain.
  For our mTBI project (whole brain), the closest comparison is P100 / Control WB.

## Step 02 QC results

| Condition | Cells | Median genes/cell | Median % mito | % doublets (scDblFinder) |
|---|---|---|---|---|
| E14.5 | 19,284 | 1,076 | 0.41 | 5.2 |
| P4/P5 | 17,770 | 896 | 0.39 | 4.9 |
| P30 | 8,678 | 1,105 | 0.48 | 2.7 |
| P100 | 15,808 | 1,102 | 0.47 | 2.4 |
| P540 | 7,136 | 1,169 | 0.49 | 4.1 |
| Control WB | 6,505 | 902 | 0.56 | 2.9 |
| Saline WM | 2,510 | 1,144 | 0.61 | 1.6 |
| LPC WM | 2,665 | 1,221 | 0.86 | 3.6 |
| **Total** | **80,356** | **1,073** | **0.44** | **3.9 (3,140 cells)** |

- Gene names repaired (`results/02_qc/gene_name_fixes.csv`); all 22 figure marker genes are present.
- Mito % is very low everywhere (no cell above 10%), so a mito filter would change almost nothing here.
- Doublet calls are stored per cell (`dbl_class`, `dbl_score`) but not removed, to match the paper.
  Doublet rates are higher in the v1-chemistry samples (about 5% vs 2–3%).
- Control WB sample P100_M_B5 has noticeably more genes/UMIs per cell than A1/A2 (1,507 vs about 870 median genes).
- Runtime: scDblFinder takes about 5 min per sample on this laptop; it runs on 4 workers with per-sample
  checkpoints in `<WORK_DIR>/02_doublets/` (about 35 min total; re-runs skip finished samples).
- Seurat object: `<WORK_DIR>/02_merged_qc.rds`.

## Step 03 results (round 1: remove non-microglia)

| | Ours | Paper |
|---|---|---|
| Round-1 clusters | 23 (50 PCs, res 0.8) | not reported (50 ICs) |
| Removed | 2,441 cells (3.0%): 2 neuron clusters, 1 neuron/choroid-like, 1 endothelial, cluster 20 (manual) | neurons, astrocytes, oligodendrocytes, endothelial |
| Cells kept | **77,915** | **76,149** |
| Mono/Mac kept | 1,370 (1.8%) | 0–3% per sample |

- Neurons (Tubb3, Meg3, Dcx) form a separate island, as in Fig S2B; Gfap/Olig1/Vtn only in scattered cells (Fig S2C).
- Almost all contamination is from E14.5 (11% of E14.5 cells removed; ~0% elsewhere).
- Cluster 20 (294 cells, E14.5) removed by manual override (`results/03_round1/cluster_overrides.csv`):
  it sat on the contaminant island, scored high for both microglia and neuron markers, and had 11.6%
  scDblFinder doublets (likely microglia-neuron doublets).
- The uncorrected map splits into two continents by 10x chemistry (silhouette: chemistry 0.22 vs
  round-1 cluster 0.04). Chemistry is confounded with age, so step 04 checks Harmony's effect before/after.
- T/B-cell and neutrophil markers (Cd3e, Cd79a, S100a9, Ly6g) were in <20 cells and filtered in step 02.

## Step 04: why the main analysis has no batch correction

A first run used Harmony grouped by mouse (`results/04_round2_harmony_comparison/`; 24.9 min, 15 clusters).
Because each mouse belongs to one age, Harmony blended E14.5 with P4/P5, and the adult ages and injury
conditions with each other, while the 10x v1/v2 split remained:

| Silhouette (6,000-cell subsamples) | No correction | Harmony by mouse |
|---|---|---|
| by condition (age/injury) | -0.018 | -0.052 |
| by 10x chemistry | 0.251 | 0.268 |
| by mouse | -0.046 | -0.089 |
| by round-2 cluster | 0.064 | 0.075 |

The paper removed only a few technical-noise components (Fig S2D) and did not correct away age or
chemistry, so the main analysis clusters on the uncorrected PCA. The paper's
state markers (Rrm2, Ube2c, Fabp5, Spp1, Ms4a7, F13a1) marked distinct groups in both runs.

## Step 04 results (no batch correction)

| | Ours | Paper |
|---|---|---|
| Cells | 77,915 | 76,149 |
| Clusters (res 0.8, 40 PCs) | 19 (17 microglia + 2 Mono/Mac) | 13 + Mono/Mac |
| Run time | 15.2 min (tSNE single-threaded, fixed seed) | n/a |
| Silhouette by cluster / chemistry / condition | 0.061 / 0.251 / -0.018 | n/a |

- Matches: E14.5 and P4/P5 occupy different regions (Fig 1C); P540 has its own corner; LPC-injured white
  matter forms its own cluster (7); dividing cells (Rrm2, Ube2c, Cenpa), Spp1 and Fabp5 mark distinct young
  groups; F13a1/Ms4a7 mark two Mono/Mac clusters. Within each half, states form a continuum (low cluster silhouette).
- Mouse/batch-driven clusters (`04b_cluster_by_mouse.R`, `results/04_round2/Heatmap_cluster_by_mouse.png`):
  - 11: 98% from one mouse (P100_M_B5, the high-UMI Control WB sample flagged in step 02)
  - 17: Saline_B9 + LPC_B10 (same "B" processing series)
  - 12: 89% from Old_male_1 + Old_male_2
  - 6: ~93% from three P4 "B" mice (B3, B4, B5); 3 leans to P4 "A" mice
  - 13: only the four P100 females (sex or batch; checked in step 05)
  The paper removed batch-related ICs by hand, which likely accounts for most of the 19 vs 13 difference.

## Steps 04-05, final: technical genes excluded (matches the paper's IC removal)

The all-genes run (kept in `results/*_all_genes_comparison/`) gave 19 clusters. Step 05 showed the extra ones
were defined by the same genes as the paper's hand-removed batch ICs (Fig S2D: Uba52/Gm8797/Hmgn2;
Gm2000/ribosomal pseudogenes; AY036118/Gm genes), by Xist/Tsix (P100 females) and by dissociation-stress genes
(Fos, Egr1, Hspa1a). Excluding 163 such genes from the variable genes (126 had been in the top 2,000) gave:

| Our cluster | Cells' main source | Paper cluster | Defining genes (fold) | Paper fold (Fig 1F) |
|---|---|---|---|---|
| 0, 3 (P30/P100), 1 (P4/P5) | many mice | 7a-c homeostatic | none unique | none unique |
| 4 (E14.5) | 22 mice | 2a | Rrm2 7.4; Ung, Ccne1/2 | Rrm2 2.95 |
| 6 (E14.5), 9 (P4/P5) | 17 / 31 mice | 2b | Ube2c 17.7 / 14.5; Ccnb1, Plk1 | Ube2c 8.46 |
| 12 (P4/P5) | 27 mice | 2c | Cenpa 9.8; Ccnb2, Cdc20 | Cenpa 3.48 |
| 7 (P4/P5) | 17 mice | 4 | Spp1 42.4; Atp6v0d2, Gpnmb, Igf1, Itgax | Spp1 57.0 |
| 11 (P540) | 28 mice | 8 | Ccl4 27.8; Tnf, Ccl2 (some stress genes) | Ccl4 20.6 |
| 8 (LPC WM) | 41 mice | 9 | Ifi27l2a 24.1; Rsad2, Ccl5, Ifit genes | Ifi27l2a 7.77 |
| 2 (E14.5) | 20 mice | 3 or 5 (unclear) | Hmox1 4.7, Fabp5 4.4, Tubb3, Pla2g7 | Fabp5 12.6 / Hmox1 21.3 |
| 5 (P540) | 30 mice | (weak 9) | Ifi27l2a 2.5; Rtp4, Sp100, H2-K1 | n/a |
| 13, 14 | many mice | Mono/Mac | Lyve1, Hp, F13a1 / H2-Aa, H2-Eb1, Cd74 | F13a1 5.75, H2-Aa 48.1 |
| 10 | 84% P100_M_B5 | mouse/batch | Gm genes, Tlr9, Gfm2 (paper batch IC1 gene) | n/a |

- Not matched: paper clusters 1 (Arg1) and 6 (Ms4a7), both small in the paper.
- Sex labels confirmed for all 41 mice (females Xist+, males Y+; `results/05_markers/sex_genes_by_mouse.csv`).
- Silhouette by cluster 0.060, chemistry 0.250: still a continuum within each half.

## Step 06: figure panels (`results/06_figures/`)

- **1B:** clusters colored by paper label: adult homeostatic (7) region on top, young states below
  (2a-c dividing, 3/5, 4 Spp1 at the bottom edge), 8 (Ccl4) and 9 (injury IFN) between, Mono/Mac as
  small separate islands. Same overall layout as Fig 1B.
- **1C:** E14.5 and P4/P5 occupy different parts of the young half; P30/P100/P540 the adult half;
  LPC WM concentrated in cluster 9. Control WB shows the one-mouse batch cluster at the top.
- **1E:** Fcrls, P2ry12, Cx3cr1, Trem2, C1qa high in nearly every cell, as in the paper.
- **1F/1G fold changes** (`fold_change_vs_paper.csv`): microglial states are within ~0.5-3x of the paper
  (Spp1 42 vs 57; Ccl4 28 vs 21; Ube2c 18 vs 8.5; Ifi27l2a 24 vs 7.8; Rrm2 7.4 vs 3.0). Fabp5 and Hmox1
  are weaker (4.4 and 4.7 vs 12.6 and 21.3), consistent with our "3/5" cluster being a merge of the paper's
  3 and 5. Arg1 (paper 1) is in scattered young cells, not a cluster; Ms4a7 (paper 6) is highest in a
  Mono/Mac cluster. Mono/Mac fold changes are far higher than the paper's (e.g. H2-Aa 1,844 vs 48),
  because these genes are near zero in microglia and the paper likely used a different fold-change
  definition; compare their direction, not size.

## Step 07: cluster proportions (`results/07_proportions/`)

The one-mouse batch cluster (2,543 cells) is left out; 75,372 cells used.

- **Fig 1D pattern matches the paper:** dividing clusters 2a-c, 3/5 and 4 come almost entirely from
  E14.5 and P4/P5 (60-95% of each cluster); the adult homeostatic clusters from P30/P100 and the injury
  controls; cluster 8 (Ccl4) 79% from P540; cluster 9 (IFN) 75% from LPC-injured white matter.
- **Statistics:** propeller (per-mouse proportions, mouse as the unit) finds every one of the 14 clusters
  differs by condition (FDR < 0.05; F = 27-220). The paper-style two-way ANOVA + Tukey (p < 1e-4) marks
  E14.5 for 2b and 3/5, P4/P5 for the P4/P5 homeostatic cluster, P540 for 8, LPC for 9, and P30/P100/Control
  for adult homeostatic. It does not mark 2a, 2c or 4 despite their strong skew, because the P4/P5 mice vary a
  lot (the A/B processing series). The paper doesn't define its "blue square" rule; ours is "higher than at
  least half the other conditions at Tukey p < 1e-4".
- **Fig 2C:** at E14.5, 30-50% of each mouse's Ms4a7 UMIs come from microglial cluster 3/5 (and at P4/P5
  from cluster 4), while in adults nearly all Ms4a7 comes from Mono/Mac. This reproduces the paper's finding
  of Ms4a7+ microglia in the embryonic brain (their cluster 6), which in our data sits inside cluster 3/5
  rather than forming its own cluster.

## Why not start from FASTQ?
- Samples 1–16 use 10x v1 chemistry (a 14 bp barcode read plus a separate UMI read), unlike modern v3/v4 data.
- About 320–500 GB of reads (188 runs). Cell Ranger is Linux-only and needs about 64 GB RAM, so it can't run locally.
- The paper's figures were made from these exact Cell Ranger 1.2 matrices; re-aligning would add differences
  unrelated to the analysis we're testing.
- Plan instead: rehearse Cell Ranger on ARC with a small modern 10x v3 mouse dataset (step 08).

## Folder layout
```
scripts/             numbered scripts (run from this folder: Rscript scripts/NN_*.R)
data/raw_geo/        GEO count matrices + SOFT file (downloaded by step 01; not in the repository)
data/sample_metadata.csv   one row per sample (condition, sex, batch, chemistry, in_fig1, ...)
results/NN_*/        tables, 300-dpi PNG figures, sessionInfo.txt per step (PDF copies made locally)
arc/                 Cell Ranger on Virginia Tech's ARC cluster (Slurm scripts + how-to)
template/            Sham vs mTBI analysis template (T1-T4) + rehearsal on Saline vs LPC
renv.lock            exact package versions
```
