# =============================================================================
# 06_figure_panels.R
# Step 06: Figure 1B, 1C and 1E-G panels on our final tSNE, laid out to sit next to
#          the paper's panels.
#
# Paper Fig 1: B = tSNE colored by cluster; C = tSNE split by condition; E = canonical
#   microglia genes (Fcrls, P2ry12, Cx3cr1, Trem2, C1qa); F = one gene per cluster with
#   its fold change; G = Mono/Mac genes. Expression = log(UMI / total x 10,000 + 1),
#   YlOrBr color scale.
#
# Cluster names: scripts/_paper_labels.R maps our step-04 clusters to the paper's, from
#   the step 05 marker review (README "Steps 04-05, final"). Edit it there if the matching
#   changes; cluster numbers change whenever step 04 is re-run.
# Fold change for each Fig 1F/G gene: from step 05 (mean of exp(x)-1 in the matched
#   cluster over all other cells, same definition as Seurat). Genes whose paper cluster
#   has no match in our data show the best cluster instead, marked "best".
#
# Input : <WORK_DIR>/04_round2.rds, results/05_markers/paper_genes_fold_change_by_cluster.csv
# Output: results/06_figures/{pdf,png}/Fig1B..Fig1G, fold_change_vs_paper.csv
#
# Run from the project folder:
#   "C:/Program Files/R/R-4.6.1/bin/Rscript.exe" scripts/06_figure_panels.R > logs/06_figures.log 2>&1
# =============================================================================

source("scripts/_helpers.R")
suppressPackageStartupMessages({
  library(data.table); library(Seurat); library(ggplot2); library(patchwork); library(RColorBrewer); library(ggrastr)
})

out <- step_dir("06_figures")
YLORBR <- brewer.pal(9, "YlOrBr")

# Our cluster -> paper label and colors (shared with step 07)
source("scripts/_paper_labels.R")

# Paper's fold changes (Fig 1F/G)
PAPER_FC <- data.table(
  panel = c(rep("F", 10), rep("G", 5)),
  gene = c("Arg1", "Rrm2", "Ube2c", "Cenpa", "Fabp5", "Spp1", "Hmox1", "Ms4a7", "Ccl4", "Ifi27l2a",
           "F13a1", "H2-Aa", "Ccr2", "Lyve1", "Mgl2"),
  paper_cluster = c("1", "2a", "2b", "2c", "3", "4", "5", "6", "8", "9", rep("Mono/Mac", 5)),
  paper_fold = c(6.92, 2.95, 8.46, 3.48, 12.59, 57.03, 21.25, 2.85, 20.60, 7.77, 5.75, 48.10, 3.44, 2.47, 2.68))

so <- readRDS(file.path(WORK_DIR, "04_round2.rds"))
check_labels(levels(so$r2_cluster))
so$paper_label <- factor(unname(PAPER_LABEL[as.character(so$r2_cluster)]), levels = names(LABEL_COLS))
emb <- as.data.table(Embeddings(so, "tsne")); setnames(emb, c("x", "y"))
emb[, condition := factor(so$condition, levels = COND_LEVELS)]

th <- theme_classic(base_size = 9) +
  theme(axis.text = element_blank(), axis.ticks = element_blank(), axis.title = element_blank(),
        plot.title = element_text(face = "bold", size = 10))

# ---- Fig 1B: tSNE colored by paper label --------------------------------------------------
n_mice <- length(unique(so$sample_id))
p_b <- DimPlot(so, reduction = "tsne", group.by = "paper_label", cols = LABEL_COLS, raster = TRUE,
               label = TRUE, repel = TRUE, label.size = 3) + th +
  ggtitle(sprintf("Fig 1B equivalent: %d mice, %s cells", n_mice, format(ncol(so), big.mark = ","))) +
  guides(color = guide_legend(override.aes = list(size = 3), ncol = 1)) + labs(color = "Paper cluster")
save_fig(p_b, out, "Fig1B_tSNE_paper_clusters", w = 8, h = 6.5)

# ---- Fig 1C: each condition's cells in black on all cells in light grey ----------------------
p_c <- ggplot(emb, aes(x, y)) +
  rasterise(geom_point(data = emb[, .(x, y)], color = "grey90", size = 0.05), dpi = 300) +
  rasterise(geom_point(color = "black", size = 0.05, alpha = 0.6), dpi = 300) +
  facet_wrap(~ condition, ncol = 4) + th + theme(strip.background = element_blank(),
                                                 strip.text = element_text(face = "bold", size = 9)) +
  ggtitle("Fig 1C equivalent: cells from each condition")
save_fig(p_c, out, "Fig1C_tSNE_by_condition", w = 11, h = 5.5)

# ---- Fold changes for Fig 1F/G ------------------------------------------------------------------
fcw <- fread(file.path("results", "05_markers", "paper_genes_fold_change_by_cluster.csv"), header = TRUE)  # column names are cluster numbers
fcl <- melt(fcw, id.vars = "gene", variable.name = "cluster", value.name = "our_fold")
fcl[, cluster := as.character(cluster)]
fcl[, our_label := PAPER_LABEL[cluster]]
fc <- rbindlist(lapply(seq_len(nrow(PAPER_FC)), function(i) {
  r <- PAPER_FC[i]; g <- fcl[gene == r$gene]
  hit <- g[our_label == r$paper_cluster | (r$paper_cluster %in% c("3", "5") & our_label == "3/5")]
  how <- "matched cluster"
  if (!nrow(hit)) { hit <- g; how <- "best cluster (no match)" }
  hit <- hit[which.max(our_fold)]
  data.table(r, our_cluster = hit$cluster, our_fold = round(hit$our_fold, 2), how = how)
}))
fwrite(fc, file.path(out, "fold_change_vs_paper.csv"))

feat <- function(g, title) {
  FeaturePlot(so, features = g, reduction = "tsne", order = TRUE, raster = TRUE, pt.size = 1) +
    scale_colour_gradientn(colours = YLORBR, name = "Log counts/\n10,000") + th + ggtitle(title) +
    theme(legend.key.width = unit(0.25, "cm"), legend.title = element_text(size = 6), legend.text = element_text(size = 6))
}
title_of <- function(i) {
  r <- fc[i]
  sprintf("%s  (paper %s)\nours: %.1fx in cl %s%s | paper: %.2fx", r$gene, r$paper_cluster, r$our_fold, r$our_cluster,
          if (r$how == "matched cluster") "" else "*", r$paper_fold)
}

# ---- Fig 1E: canonical microglia genes ---------------------------------------------------------
canon <- c("Fcrls", "P2ry12", "Cx3cr1", "Trem2", "C1qa")
p_e <- wrap_plots(lapply(canon, function(g) feat(g, g)), nrow = 1) +
  plot_annotation(title = "Fig 1E equivalent: canonical microglia genes")
save_fig(p_e, out, "Fig1E_canonical_microglia", w = 16, h = 3.6)

# ---- Fig 1F: one gene per paper cluster ----------------------------------------------------------
iF <- which(fc$panel == "F")
p_f <- wrap_plots(lapply(iF, function(i) feat(fc$gene[i], title_of(i))), nrow = 2) +
  plot_annotation(title = "Fig 1F equivalent: cluster-specific genes",
                  caption = "* no matching cluster in our data; fold change shown for the cluster with the highest value")
save_fig(p_f, out, "Fig1F_cluster_specific", w = 16, h = 7.5)

# ---- Fig 1G: Mono/Mac genes ------------------------------------------------------------------------
iG <- which(fc$panel == "G")
p_g <- wrap_plots(lapply(iG, function(i) feat(fc$gene[i], title_of(i))), nrow = 1) +
  plot_annotation(title = "Fig 1G equivalent: monocyte/macrophage genes")
save_fig(p_g, out, "Fig1G_monocyte_macrophage", w = 16, h = 3.9)

save_session(out)
print(fc[, .(panel, gene, paper_cluster, paper_fold, our_cluster, our_fold, how)])
