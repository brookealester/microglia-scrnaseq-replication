# =============================================================================
# 05_cluster_markers.R
# Step 05: marker genes for every round-2 cluster, a proposed match of each cluster
#          to the paper's clusters, labels for mouse/batch-driven clusters, and a
#          sex-gene check.
#
# Paper (STAR Methods): cluster markers were genes >= 1.5-fold higher in the cluster
#   than in all other cells, p < 1e-4 after Benjamini-Hochberg correction. Clusters
#   and their defining genes (Fig 1F/G): 1 Arg1; 2a Rrm2; 2b Ube2c; 2c Cenpa; 3 Fabp5;
#   4 Spp1; 5 Hmox1; 6 Ms4a7; 7a-c no unique genes (homeostatic); 8 Ccl4; 9 Ifi27l2a;
#   Mono/Mac F13a1, H2-Aa, Ccr2, Lyve1, Mgl2.
#
# Our version:
#   - Wilcoxon test per cluster vs all other cells (Seurat FindAllMarkers). Without the
#     presto package this is slow on 78k cells, so each comparison uses up to 2,000
#     random cells per group (fixed seed). Genes kept at >= 1.5-fold (log2FC >= 0.585)
#     and BH-adjusted p < 1e-4, as in the paper (Seurat's own p_val_adj is Bonferroni,
#     so BH is recomputed per cluster).
#   - Paper match is a PROPOSAL from the paper's defining genes: a cluster is matched to
#     the paper cluster whose gene is most enriched in it (>= 1.5-fold over all other
#     cells and detected in >= 20% of its cells). Clusters with no such gene are called
#     "7 (homeostatic)" if microglial, as the paper's 7a-c had no unique genes.
#     Review it against the marker tables before trusting it.
#   - Mouse/batch flags come from step 04b (one mouse >= 50% of a cluster, or 2 mice
#     >= 80%), plus any listed in BATCH_EXTRA after review.
#   - Sex genes (Xist; Y genes Ddx3y, Eif2s3y, Kdm5d, Uty) per cluster and per mouse.
#
# Input : <WORK_DIR>/04_round2.rds, results/04_round2/cluster_mouse_flags.csv
# Output: results/05_markers/  marker tables, cluster_annotation.csv, figures, checks.txt
#
# Run from the project folder:
#   "C:/Program Files/R/R-4.6.1/bin/Rscript.exe" scripts/05_cluster_markers.R > logs/05_markers.log 2>&1
# =============================================================================

source("scripts/_helpers.R")
suppressPackageStartupMessages({
  library(data.table); library(Matrix); library(Seurat); library(ggplot2); library(patchwork)
})
set.seed(2019)

FC_MIN    <- 1.5      # paper
P_BH_MAX  <- 1e-4     # paper
MAX_CELLS <- 2000     # cells per group in each Wilcoxon comparison
PCT_MIN   <- 0.20     # a paper gene must be detected in >= 20% of a cluster's cells to name it
BATCH_EXTRA <- character(0) # cluster ids to flag by hand after reviewing the 04b heatmap
                            # (cluster numbers change whenever step 04 is re-run)

PAPER <- data.table(
  paper_cluster = c("1", "2a", "2b", "2c", "3", "4", "5", "6", "8", "9",
                    "Mono/Mac", "Mono/Mac", "Mono/Mac", "Mono/Mac", "Mono/Mac"),
  gene = c("Arg1", "Rrm2", "Ube2c", "Cenpa", "Fabp5", "Spp1", "Hmox1", "Ms4a7", "Ccl4", "Ifi27l2a",
           "F13a1", "H2-Aa", "Ccr2", "Lyve1", "Mgl2"))
SEX_GENES <- c("Xist", "Ddx3y", "Eif2s3y", "Kdm5d", "Uty")

out <- step_dir("05_markers")
t0 <- Sys.time()
so <- readRDS(file.path(WORK_DIR, "04_round2.rds"))
Idents(so) <- "r2_cluster"
message(sprintf("Loaded %s cells, %d clusters", format(ncol(so), big.mark = ","), nlevels(Idents(so))))

# ---- 1. Markers: each cluster vs all other cells ---------------------------------------
mk <- FindAllMarkers(so, only.pos = TRUE, test.use = "wilcox", logfc.threshold = log2(FC_MIN),
                     min.pct = 0.1, max.cells.per.ident = MAX_CELLS, random.seed = 2019, verbose = FALSE)
mk <- as.data.table(mk)
mk[, p_BH := p.adjust(p_val, "BH"), by = cluster]
mk[, fold_change := round(2^avg_log2FC, 2)]
sig <- mk[avg_log2FC >= log2(FC_MIN) & p_BH < P_BH_MAX][order(cluster, -avg_log2FC)]
fwrite(sig[, .(cluster, gene, fold_change, avg_log2FC, pct.1, pct.2, p_val, p_BH)],
       file.path(out, "markers_all_clusters.csv"))
top10 <- sig[, head(.SD, 10), by = cluster]
fwrite(top10[, .(cluster, gene, fold_change, pct.1, pct.2, p_BH)], file.path(out, "markers_top10_per_cluster.csv"))
message(sprintf("Markers done: %d significant gene-cluster pairs (%.1f min)", nrow(sig),
                as.numeric(difftime(Sys.time(), t0, units = "mins"))))

# ---- 2. Paper genes in every cluster: fold change and % detected ------------------------
# Fold change as in Seurat: mean of (exp(x) - 1) in the cluster over the mean in all other cells.
dat <- LayerData(so, assay = "RNA", layer = "data")
cl  <- so$r2_cluster
pg  <- intersect(unique(c(PAPER$gene, SEX_GENES)), rownames(dat))
lin <- expm1(as.matrix(dat[pg, , drop = FALSE]))
pt <- rbindlist(lapply(levels(cl), function(k) {
  inn <- cl == k
  data.table(cluster = k, gene = pg,
             fold_change = round((rowMeans(lin[, inn, drop = FALSE]) + 1e-9) / (rowMeans(lin[, !inn, drop = FALSE]) + 1e-9), 2),
             pct_in = round(rowMeans(lin[, inn, drop = FALSE] > 0), 3),
             pct_out = round(rowMeans(lin[, !inn, drop = FALSE] > 0), 3))
}))
rm(lin, dat); invisible(gc())
fwrite(dcast(pt[gene %in% PAPER$gene], gene ~ cluster, value.var = "fold_change"),
       file.path(out, "paper_genes_fold_change_by_cluster.csv"))

# ---- 3. Proposed match to the paper's clusters --------------------------------------------
md <- as.data.table(so@meta.data)
r1 <- md[, .(r1_type = names(which.max(table(r1_type)))), by = r2_cluster]
cand <- merge(pt, PAPER, by = "gene")[fold_change >= FC_MIN & pct_in >= PCT_MIN]
best <- cand[order(cluster, -fold_change), head(.SD, 1), by = cluster]
ann <- data.table(cluster = levels(cl))
ann <- merge(ann, best[, .(cluster, paper_match = paper_cluster, by_gene = gene, gene_fold = fold_change, gene_pct = pct_in)],
             by = "cluster", all.x = TRUE)
ann <- merge(ann, r1[, .(cluster = as.character(r2_cluster), r1_type)], by = "cluster")
ann[r1_type == "MonoMac", paper_match := "Mono/Mac"]
ann[is.na(paper_match), paper_match := "7 (homeostatic, no unique genes)"]

# Mouse/batch flags from step 04b
fl <- fread(file.path("results", "04_round2", "cluster_mouse_flags.csv"), colClasses = list(character = "r2_cluster"))
ann <- merge(ann, fl[, .(cluster = r2_cluster, n_cells, n_mice, top_mouse, top_mouse_pct, mice_for_80pct, flag)], by = "cluster")
ann[flag == "" & cluster %in% BATCH_EXTRA, flag := "added after review (few mice)"]
ann[, use_for_biology := flag == ""]

# Sex check per cluster: share of cells with any Y-gene UMI vs Xist UMI
ann <- merge(ann, dcast(pt[gene %in% SEX_GENES], cluster ~ gene, value.var = "pct_in"), by = "cluster")
ann[, main_condition := md[, names(which.max(table(condition))), by = r2_cluster][match(ann$cluster, as.character(r2_cluster)), V1]]
ann[, cluster := factor(cluster, levels = levels(cl))]
setorder(ann, cluster)
fwrite(ann, file.path(out, "cluster_annotation.csv"))

# Sex check per mouse (sanity: Xist in females, Y genes in males)
y_genes <- intersect(SEX_GENES[-1], rownames(so))
cnt <- LayerData(so, assay = "RNA", layer = "counts")
md[, xist_pos := as.numeric(cnt["Xist", ] > 0)]
md[, y_pos := as.numeric(colSums(cnt[y_genes, , drop = FALSE]) > 0)]
sex_mouse <- md[, .(cells = .N, pct_Xist = round(100 * mean(xist_pos), 1), pct_Y = round(100 * mean(y_pos), 1)),
                by = .(sample_id, sex, condition)][order(condition, sample_id)]
fwrite(sex_mouse, file.path(out, "sex_genes_by_mouse.csv"))
rm(cnt); invisible(gc())

# ---- 4. Figures --------------------------------------------------------------------------
lab_map <- setNames(paste0(ann$cluster, " | ", ann$paper_match, ifelse(ann$use_for_biology, "", " [mouse/batch]")),
                    as.character(ann$cluster))
so$cluster_label <- factor(unname(lab_map[as.character(so$r2_cluster)]), levels = unname(lab_map))

p_dot <- DotPlot(so, features = unique(PAPER$gene), group.by = "cluster_label", cols = c("grey90", VT[["maroon"]])) +
  theme(axis.text.x = element_text(angle = 45, hjust = 1), axis.text.y = element_text(size = 7)) +
  labs(x = NULL, y = NULL, title = "Paper's defining genes (Fig 1F/G) in our clusters")
save_fig(p_dot, out, "DotPlot_paper_genes_by_cluster", w = 10, h = 7)

top3 <- unique(sig[, head(.SD, 3), by = cluster]$gene)
p_top <- DotPlot(so, features = top3, group.by = "cluster_label", cols = c("grey90", VT[["maroon"]])) +
  theme(axis.text.x = element_text(angle = 90, vjust = 0.5, hjust = 1, size = 6), axis.text.y = element_text(size = 7)) +
  labs(x = NULL, y = NULL, title = "Top 3 marker genes per cluster")
save_fig(p_top, out, "DotPlot_top3_markers_by_cluster", w = 16, h = 7)

p_sex <- DotPlot(so, features = intersect(SEX_GENES, rownames(so)), group.by = "cluster_label",
                 cols = c("grey90", VT[["maroon"]])) +
  theme(axis.text.y = element_text(size = 7)) + labs(x = NULL, y = NULL, title = "Sex genes by cluster")
save_fig(p_sex, out, "DotPlot_sex_genes_by_cluster", w = 7, h = 7)

p_tsne <- DimPlot(so, reduction = "tsne", group.by = "cluster_label", label = TRUE, label.size = 2.4,
                  repel = TRUE, raster = TRUE) + NoLegend() +
  theme_classic(base_size = 9) + theme(axis.text = element_blank(), axis.ticks = element_blank()) +
  ggtitle("Round-2 clusters with proposed paper match ([mouse/batch] = driven by few mice)")
save_fig(p_tsne, out, "tSNE_proposed_paper_match", w = 9, h = 8)

# ---- 5. Checks -----------------------------------------------------------------------------
matched <- sort(unique(ann[use_for_biology == TRUE, paper_match]))
missing <- setdiff(c("1", "2a", "2b", "2c", "3", "4", "5", "6", "8", "9", "Mono/Mac"), matched)
chk <- c(
  sprintf("Clusters: %d; significant markers (>= %.1f-fold, BH p < %g): %d gene-cluster pairs",
          nrow(ann), FC_MIN, P_BH_MAX, nrow(sig)),
  sprintf("Mouse/batch-driven clusters (excluded from biology): %s",
          paste(ann[use_for_biology == FALSE, sprintf("%s (%s)", cluster, flag)], collapse = "; ")),
  sprintf("Paper clusters matched by a biological cluster: %s", paste(matched, collapse = ", ")),
  sprintf("Paper clusters NOT matched:                    %s", if (length(missing)) paste(missing, collapse = ", ") else "none"),
  sprintf("Run time: %.1f min", as.numeric(difftime(Sys.time(), t0, units = "mins")))
)
writeLines(chk, file.path(out, "checks.txt"))
save_session(out)
cat(chk, sep = "\n"); cat("\n")
print(ann[, .(cluster, paper_match, by_gene, gene_fold, gene_pct, main_condition, n_mice, flag, Xist, Ddx3y)], nrows = 100)
print(top10[, .(genes = paste(head(gene, 6), collapse = ", ")), by = cluster])
print(sex_mouse)
