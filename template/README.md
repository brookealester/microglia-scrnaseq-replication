# Sham vs mTBI template (step 08)

Reusable analysis for our own data: FACS-sorted microglia, 10x, two groups of mice. It applies the
choices validated in the Hammond et al. 2019 replication (steps 00-07): no Harmony, technical genes
left out of clustering, mouse-driven clusters flagged, and the mouse (not the cell) as the unit for
statistics.

```
FASTQs --(hpc/: Cell Ranger on a cluster)--> filtered_feature_bc_matrix per mouse
       --T1--> QC + doublets --T2--> clusters, non-microglia removed
       --T3--> each cell named with the paper's states (mapped onto our replication)
       --T4--> Sham vs mTBI: state proportions (propeller) + pseudobulk DESeq2 per state
```

## Run

From the `MicrogliaSingleCell` folder (so renv activates):

```
"C:/Program Files/R/R-4.6.1/bin/Rscript.exe" template/run_template.R template/config/<file>.yaml
"C:/Program Files/R/R-4.6.1/bin/Rscript.exe" template/run_template.R template/config/<file>.yaml T3 T4   # some steps
```

For our data: copy `config/config_sham_vs_mtbi_TEMPLATE.yaml`, make a sample sheet
(`sample_id, path, group, sex, batch`; `path` = each mouse's Cell Ranger
`outs/filtered_feature_bc_matrix` folder), and check the QC violin plot (T1) before trusting the
`min_genes_per_cell` cutoff.

| Step | Script | Output |
|---|---|---|
| T1 | `R/T1_load_qc.R` | `T1_qc/qc_per_sample.csv`, QC violins |
| T2 | `R/T2_cluster_clean.R` | round-1 cell types, cleaned clusters, cluster x mouse flags, UMAPs |
| T3 | `R/T3_map_to_hammond.R` | paper label + prediction score per cell, cells per label by group |
| T4 | `R/T4_compare_groups.R` | `propeller_composition.csv`, `pseudobulk_DE_summary.csv`, `pseudobulk_DE_all_genes.csv`, per-mouse composition plot |

## Rehearsal: Hammond Saline vs LPC white matter (3 vs 3 mice)

`config/rehearsal_saline_vs_lpc.yaml`; results in `results_rehearsal/`. Run time ~5 min. The six
mice were left out of the reference before mapping (they are part of it).

| Check | Expected (paper / our steps 04-07) | Template result |
|---|---|---|
| Cells after QC + doublet removal | n/a | 5,034 (6 mice) |
| Cells mapped (score >= 0.5) | n/a | 95.6% |
| Interferon state (paper cluster 9) | expanded after LPC (75% of cluster 9 was LPC) | **8.1x higher in LPC** (57% vs 7% of cells), propeller FDR 0.001 |
| Homeostatic state (7) | reduced as cells shift to injury states | 75% -> 10% of cells, FDR 0.0003 |
| Dividing state (2b) | n/a (proliferation after demyelination is expected) | 1.1% vs 0.03%, FDR 0.001 |
| Pseudobulk DE in state 9 (LPC vs Saline) | interferon / activation genes up, homeostatic genes down | 16 DEGs: Ccl5, Gas6 up; P2ry12, Rgs2 down |

With 3 mice per group the DE test has little power (0 DEGs in the homeostatic state); the
composition test is the more sensitive readout at this size. Some DEGs are ribosomal genes
(Rps18, Rpl23), which are often technical; check them before interpreting.
