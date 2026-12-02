# =============================================================================
# 03_round1_remove_nonmicroglia.R
# Step 03: clustering round 1. Cluster ALL QC-passed cells, identify clusters of
#          contaminating (non-microglial) cell types, remove them, and keep
#          microglia + monocytes/macrophages (Mono/Mac), as the paper did.
#
# Paper (STAR Methods): "In the first round, 50 ICs were generated. The goal of the
#   first round of clustering analysis was to identify (and remove) contaminating cell
#   types using well-established markers for neurons and other brain cell types."
#   Mono/Mac (0-3% of cells) were deliberately KEPT as a reference population.
#   Paper total after this step: 76,149 cells.
#
# Our version: Seurat log-normalisation (= paper's log(UMI/total x 10,000 + 1)),
#   2,000 variable genes, PCA with 50 PCs (paper: 50 ICs), Louvain clustering at
#   resolution 0.8, UMAP for viewing.
#   NO Harmony in round 1: the aim is to find different CELL TYPES, which differ far
#   more than batches do, and batch correction can pull small contaminant groups
#   into the microglia. The chemistry/batch make-up of each cluster is reported so
#   we can see whether this was safe.
#
# Removal decision (a PROPOSAL, review it before trusting it):
#   For each cell type below, score = mean log-expression of its marker genes per cell.
#   A cluster is called a contaminant when one non-microglial, non-Mono/Mac score is
#   (a) >= 0.3 on average in the cluster, (b) >= 4x that score's median across
#   clusters, and (c) higher, after 0-1 scaling across clusters, than the microglia
#   score. To overrule a call, create results/03_round1/cluster_overrides.csv with
#   columns: cluster,keep,reason  (keep = TRUE/FALSE) and re-run. Clustering is
#   saved as a checkpoint, so a re-run only redoes the decision + outputs.
#
# Also: silhouette scores (how well groups separate) on the 50-PC space, by cluster,
#   by 10x chemistry and by coarse cell type, on random subsamples of 6,000 cells.
#
# Input : <WORK_DIR>/02_merged_qc.rds
# Output: <WORK_DIR>/03_round1_clustered.rds     checkpoint (all cells, clustered)
#         <WORK_DIR>/03_microglia_monomac.rds     counts + metadata of kept cells -> step 04
#         results/03_round1/  tables, figures (PDF + PNG), checks.txt, sessionInfo.txt
#
# Run from the project folder:
#   "C:/Program Files/R/R-4.6.1/bin/Rscript.exe" scripts/03_round1_remove_nonmicroglia.R > logs/03_round1.log 2>&1
# =============================================================================

source("scripts/_helpers.R")
suppressPackageStartupMessages({
  library(data.table); library(Matrix); library(Seurat)
  library(ggplot2); library(patchwork); library(RColorBrewer); library(cluster)
})
set.seed(2019)

N_HVG  <- 2000   # variable genes
N_PCS  <- 50     # paper: 50 ICs in round 1
RES    <- 0.8    # paper
PAPER_N_AFTER <- 76149

out  <- step_dir("03_round1")
ckpt <- file.path(WORK_DIR, "03_round1_clustered.rds")
YLORBR <- brewer.pal(9, "YlOrBr")

# ---- 1. Normalise, PCA, cluster (or load the checkpoint) ---------------------
if (file.exists(ckpt)) {
  message("Loading checkpoint ", ckpt, " (delete it to re-cluster)")
  so <- readRDS(ckpt)
} else {
  so <- readRDS(file.path(WORK_DIR, "02_merged_qc.rds"))
  message(sprintf("Loaded %s cells x %s genes", format(ncol(so), big.mark = ","),
                  format(nrow(so), big.mark = ",")))
  so <- NormalizeData(so, normalization.method = "LogNormalize", scale.factor = 1e4, verbose = FALSE)
  so <- FindVariableFeatures(so, selection.method = "vst", nfeatures = N_HVG, verbose = FALSE)
  so <- ScaleData(so, features = VariableFeatures(so), verbose = FALSE)
  so <- RunPCA(so, npcs = N_PCS, verbose = FALSE)
  so <- FindNeighbors(so, dims = 1:N_PCS, verbose = FALSE)
  so <- FindClusters(so, resolution = RES, random.seed = 2019, verbose = FALSE)
  so <- RunUMAP(so, dims = 1:N_PCS, seed.use = 2019, verbose = FALSE)
  so$r1_cluster <- so$seurat_clusters
  # The scaled matrix is only needed for PCA; drop it to keep the checkpoint small
  so <- DietSeurat(so, layers = c("counts", "data"), dimreducs = c("pca", "umap"))
  saveRDS(so, ckpt)
}
message(sprintf("Round 1: %d clusters", nlevels(so$r1_cluster)))

# ---- 2. Cell-type marker scores ---------------------------------------------
# Marker choices: paper's Fig S2B/C (Tubb3, Meg3, Dcx, Gfap, Olig1, Vtn) and Fig 1G
# (F13a1, H2-Aa, Ccr2, Lyve1, Mgl2), plus standard markers for each brain/blood type.
MARKERS <- list(
  Microglia   = c("P2ry12", "Tmem119", "Fcrls", "Sall1", "Siglech", "Hexb"),
  MonoMac     = c("F13a1", "Mrc1", "Lyve1", "Pf4", "Cd163", "Mgl2", "Ms4a7", "Ccr2", "H2-Aa"),
  Neuron      = c("Tubb3", "Meg3", "Dcx", "Stmn2", "Snap25", "Sox11"),
  Astrocyte   = c("Gfap", "Aqp4", "Slc1a3", "Aldh1l1"),
  Oligo_OPC   = c("Olig1", "Olig2", "Pdgfra", "Plp1", "Mbp", "Mog"),
  Endothelial = c("Cldn5", "Flt1", "Pecam1", "Slco1a4"),
  Mural       = c("Vtn", "Pdgfrb", "Rgs5", "Kcnj8"),
  Neutrophil  = c("S100a8", "S100a9", "Ngp", "Camp", "Ly6g"),
  T_NK        = c("Cd3e", "Cd3g", "Nkg7", "Gzma"),
  B_cell      = c("Cd79a", "Cd79b", "Ms4a1"),
  Erythroid   = c("Hba-a1", "Hba-a2", "Hbb-bs", "Hbb-bt"),
  ChoroidEpend = c("Ttr", "Foxj1", "Kl")
)
KEEP_TYPES <- c("Microglia", "MonoMac")
present <- lapply(MARKERS, intersect, rownames(so))
missing <- setdiff(unlist(MARKERS), rownames(so))
if (length(missing)) message("Marker genes not in data (skipped): ", paste(missing, collapse = ", "))
present <- present[lengths(present) > 0]

dat <- LayerData(so, assay = "RNA", layer = "data")
for (ct in names(present))
  so[[paste0("score_", ct)]] <- Matrix::colMeans(dat[present[[ct]], , drop = FALSE])
rm(dat); invisible(gc())
score_cols <- paste0("score_", names(present))

# ---- 3. Per-cluster summary + proposed decision ------------------------------
md <- as.data.table(so@meta.data, keep.rownames = "cell")
md[, r1_cluster := factor(r1_cluster, levels = levels(so$r1_cluster))]
cl <- md[, c(list(n_cells = .N,
                  pct_of_all = round(100 * .N / nrow(md), 2),
                  median_genes = as.numeric(median(nFeature_RNA)),
                  pct_v1 = round(100 * mean(chemistry == "10x_v1"), 1),
                  pct_doublet = round(100 * mean(dbl_class == "doublet"), 1),
                  main_condition = names(which.max(table(condition)))),
             lapply(.SD, mean)),
         by = r1_cluster, .SDcols = score_cols][order(r1_cluster)]

S  <- as.matrix(cl[, ..score_cols]); colnames(S) <- names(present)
Ss <- apply(S, 2, function(x) if (diff(range(x)) > 0) (x - min(x)) / diff(range(x)) else x * 0)
med <- apply(S, 2, median)
contam_types <- setdiff(colnames(S), KEEP_TYPES)
call_one <- function(i) {
  ok <- contam_types[S[i, contam_types] >= 0.3 &
                     S[i, contam_types] >= 4 * pmax(med[contam_types], 1e-3) &
                     Ss[i, contam_types] > Ss[i, "Microglia"]]
  if (length(ok)) return(ok[which.max(Ss[i, ok])])
  if (Ss[i, "MonoMac"] > Ss[i, "Microglia"] && S[i, "MonoMac"] >= 0.3) "MonoMac" else "Microglia"
}
cl[, proposed_type := vapply(seq_len(.N), call_one, character(1))]
cl[, keep := proposed_type %in% KEEP_TYPES]
cl[, reason := "automatic rule"]

ov_file <- file.path(out, "cluster_overrides.csv")
if (file.exists(ov_file)) {
  ov <- fread(ov_file, colClasses = list(character = "cluster"))
  idx <- match(ov$cluster, as.character(cl$r1_cluster))
  if (anyNA(idx)) stop("Unknown cluster(s) in overrides: ", paste(ov$cluster[is.na(idx)], collapse = ", "))
  cl[idx, `:=`(keep = as.logical(ov$keep), reason = paste("override:", ov$reason))]
  message(sprintf("Applied %d manual override(s) from %s", nrow(ov), ov_file))
}
num_cols <- c(score_cols)
cl[, (num_cols) := lapply(.SD, round, 3), .SDcols = num_cols]
fwrite(cl, file.path(out, "cluster_annotation.csv"))

md <- merge(md, cl[, .(r1_cluster, r1_type = proposed_type, keep)], by = "r1_cluster", sort = FALSE)
md <- md[match(colnames(so), cell)]
so$r1_type <- md$r1_type
so$r1_keep <- md$keep

# Contaminant-looking cells hiding inside KEPT clusters (reported, not removed)
hidden <- md[keep == TRUE, lapply(.SD, function(x) sum(x >= 1)), .SDcols = paste0("score_", contam_types)]
fwrite(melt(hidden, measure.vars = names(hidden), variable.name = "score", value.name = "cells_score_ge1_in_kept_clusters"),
       file.path(out, "kept_clusters_contaminant_like_cells.csv"))

# ---- 4. Cells removed per condition ------------------------------------------
md[, condition := factor(condition, levels = COND_LEVELS)]
by_cond <- md[, .(cells_before = .N, removed = sum(!keep), kept = sum(keep),
                  pct_removed = round(100 * mean(!keep), 1),
                  monomac_kept = sum(keep & r1_type == "MonoMac")), by = condition][order(condition)]
by_cond <- rbind(by_cond, md[, .(condition = "Total", cells_before = .N, removed = sum(!keep),
                                 kept = sum(keep), pct_removed = round(100 * mean(!keep), 1),
                                 monomac_kept = sum(keep & r1_type == "MonoMac"))])
fwrite(by_cond, file.path(out, "cells_removed_by_condition.csv"))
removed_by_type <- md[keep == FALSE, .N, by = r1_type][order(-N)]
fwrite(removed_by_type, file.path(out, "cells_removed_by_type.csv"))

# ---- 5. Silhouette scores: how well groups separate ---------------------------
# Silhouette width per cell: +1 = much closer to its own group than to the nearest
# other group, 0 = on the border, <0 = closer to another group. Computed in the same
# 50-PC space used for clustering, on 3 random subsamples of 6,000 cells (the full
# distance matrix for 80k cells would need ~25 GB).
emb <- Embeddings(so, "pca")[, 1:N_PCS]
sil_run <- function(labels, what, n = 6000, seeds = 1:3) {
  rbindlist(lapply(seeds, function(s) {
    set.seed(s); i <- sample(nrow(emb), min(n, nrow(emb)))
    lab <- droplevels(factor(labels[i]))
    if (nlevels(lab) < 2) return(NULL)
    sw <- silhouette(as.integer(lab), dist(emb[i, ]))
    data.table(grouping = what, seed = s, group = levels(lab)[sw[, "cluster"]], width = sw[, "sil_width"])
  }))
}
sil <- rbind(sil_run(so$r1_cluster, "round-1 cluster"),
             sil_run(so$chemistry,  "10x chemistry (v1 vs v2)"),
             sil_run(so$r1_type,    "coarse cell type"))
sil_overall <- sil[, .(mean_width = mean(width)), by = .(grouping, seed)][
  , .(mean_silhouette = round(mean(mean_width), 3), sd_across_subsamples = round(sd(mean_width), 3)), by = grouping]
sil_group <- sil[, .(mean_silhouette = round(mean(width), 3), cells_sampled = .N / 3), by = .(grouping, group)]
fwrite(sil_overall, file.path(out, "silhouette_overall.csv"))
fwrite(sil_group,   file.path(out, "silhouette_by_group.csv"))

# ---- 6. Figures --------------------------------------------------------------
umap_theme <- theme_classic(base_size = 9) + theme(axis.text = element_blank(), axis.ticks = element_blank())
type_cols <- c(Microglia = "#D7D2CB", MonoMac = "black",
               setNames(colorRampPalette(unname(VT[c("maroon", "orange", "teal", "purple", "pink", "turquoise", "stone")]))(length(contam_types)),
                        contam_types))

p_cl   <- DimPlot(so, group.by = "r1_cluster", label = TRUE, label.size = 2.5, raster = TRUE) +
          NoLegend() + ggtitle(sprintf("Round 1: %d clusters (res %.1f, %d PCs)", nlevels(so$r1_cluster), RES, N_PCS)) + umap_theme
p_type <- DimPlot(so, group.by = "r1_type", cols = type_cols, raster = TRUE) +
          ggtitle("Proposed cell type per cluster") + umap_theme
p_cond <- DimPlot(so, group.by = "condition", cols = COND_COLS, shuffle = TRUE, raster = TRUE) + ggtitle("Condition") + umap_theme
p_chem <- DimPlot(so, group.by = "chemistry", cols = unname(VT[c("purple", "orange")]), shuffle = TRUE, raster = TRUE) +
          ggtitle("10x chemistry") + umap_theme
save_fig((p_cl | p_type) / (p_cond | p_chem), out, "UMAP_round1_overview", w = 12, h = 10)

p_split <- DimPlot(so, split.by = "condition", group.by = "r1_keep", cols = c(`TRUE` = "grey30", `FALSE` = "red"),
                   ncol = 4, raster = TRUE) + ggtitle("By condition (red = proposed for removal)") + umap_theme
save_fig(p_split, out, "UMAP_round1_by_condition", w = 12, h = 6.5)

# Paper Fig S2B/C genes + microglia and Mono/Mac references, paper's YlOrBr scale
fp_genes <- intersect(c("Tubb3", "Meg3", "Dcx", "Gfap", "Olig1", "Vtn", "Fcrls", "P2ry12", "F13a1", "Mrc1",
                        "S100a8", "Hbb-bs"), rownames(so))
p_fp <- FeaturePlot(so, features = fp_genes, order = TRUE, raster = TRUE, ncol = 4) &
        scale_colour_gradientn(colours = YLORBR, name = "log(UMI/10k+1)") & umap_theme
save_fig(p_fp, out, "UMAP_round1_marker_genes", w = 13, h = 9)

p_dot <- DotPlot(so, features = present, group.by = "r1_cluster", cols = c("grey90", VT[["maroon"]])) +
         theme(axis.text.x = element_text(angle = 90, vjust = 0.5, hjust = 1, size = 6),
               strip.text = element_text(size = 6, angle = 90)) + labs(x = NULL, y = "Round-1 cluster")
save_fig(p_dot, out, "DotPlot_celltype_markers_by_cluster", w = 16, h = 9)

comp <- md[, .N, by = .(r1_cluster, condition)][, pct := 100 * N / sum(N), by = condition]
p_comp <- ggplot(comp, aes(condition, r1_cluster, fill = pct)) + geom_tile() +
  scale_fill_gradient(low = "white", high = "black", name = "% of condition's cells") +
  labs(x = NULL, y = "Round-1 cluster") + theme_classic(base_size = 9) +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))
save_fig(p_comp, out, "Heatmap_cluster_by_condition", w = 6, h = 8)

save_fig(ElbowPlot(so, ndims = N_PCS) + theme_classic(base_size = 9), out, "ElbowPlot_PCs", w = 6, h = 4)

p_sil <- ggplot(sil_group[grouping == "round-1 cluster"],
                aes(reorder(group, mean_silhouette), mean_silhouette)) + geom_col(fill = VT[["maroon"]]) +
  geom_hline(yintercept = 0) + coord_flip() + labs(x = "Round-1 cluster", y = "Mean silhouette width") +
  theme_classic(base_size = 9)
save_fig(p_sil, out, "Silhouette_by_cluster", w = 5, h = 7)

# ---- 7. Save kept cells for step 04 (counts + metadata only) ----------------
keep_cells <- colnames(so)[so$r1_keep]
meta_keep  <- so@meta.data[keep_cells, setdiff(colnames(so@meta.data), c("nCount_RNA", "nFeature_RNA", "seurat_clusters"))]
so_keep <- CreateSeuratObject(LayerData(so, assay = "RNA", layer = "counts")[, keep_cells],
                              project = "Hammond2019", meta.data = meta_keep)
saveRDS(so_keep, file.path(WORK_DIR, "03_microglia_monomac.rds"))
fwrite(data.table(cell = colnames(so), r1_cluster = so$r1_cluster, r1_type = so$r1_type, keep = so$r1_keep,
                  Embeddings(so, "umap")), file.path(WORK_DIR, "03_round1_cells.csv.gz"))

# ---- 8. Checks -----------------------------------------------------------------
n_keep <- length(keep_cells)
chk <- c(
  sprintf("Cells in (after step 02):           %s", format(ncol(so), big.mark = ",")),
  sprintf("Round-1 clusters (res %.1f, %d PCs): %d", RES, N_PCS, nlevels(so$r1_cluster)),
  sprintf("Clusters proposed for removal:      %d (%s)", sum(!cl$keep),
          paste(cl[keep == FALSE, paste0(r1_cluster, "=", proposed_type)], collapse = ", ")),
  sprintf("Cells removed:                      %s (%.1f%%)", format(sum(!so$r1_keep), big.mark = ","),
          100 * mean(!so$r1_keep)),
  sprintf("Cells kept (microglia + Mono/Mac):  %s   paper: %s   difference: %+.1f%%",
          format(n_keep, big.mark = ","), format(PAPER_N_AFTER, big.mark = ","),
          100 * (n_keep - PAPER_N_AFTER) / PAPER_N_AFTER),
  sprintf("  of which Mono/Mac clusters:       %s (%.1f%%; paper: 0-3%% per sample)",
          format(sum(so$r1_keep & so$r1_type == "MonoMac"), big.mark = ","),
          100 * mean(so$r1_type[so$r1_keep] == "MonoMac")),
  sprintf("Manual overrides applied:           %s", if (file.exists(ov_file)) "yes" else "none"),
  "Silhouette (50-PC space, mean of 3 x 6,000-cell subsamples):",
  sprintf("  %-26s %6.3f (sd %.3f)", sil_overall$grouping, sil_overall$mean_silhouette, sil_overall$sd_across_subsamples)
)
writeLines(chk, file.path(out, "checks.txt"))
save_session(out)
cat(chk, sep = "\n"); cat("\n")
print(by_cond)
print(cl[, c("r1_cluster", "n_cells", "pct_v1", "pct_doublet", "main_condition", "proposed_type", "keep"), with = FALSE], nrows = 200)
