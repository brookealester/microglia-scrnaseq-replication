# =============================================================================
# T4_compare_groups.R -- Template step 4: compare groups (e.g. Sham vs mTBI).
#
#   Rscript template/R/T4_compare_groups.R template/config/<file>.yaml
#
# Two questions, both with the MOUSE as the unit (cells from one mouse are not independent):
# 1. Composition: does the proportion of cells in each state change? speckle::propeller
#    (logit-transformed per-mouse proportions, moderated t-test, BH FDR); for mapped
#    Hammond labels and for this dataset's own clusters.
# 2. Expression: within each state, which genes change? Pseudobulk DESeq2: counts summed
#    per mouse per label, design ~ covariates + group (covariates used only if they vary).
#    Labels are tested only when >= min_samples_per_group mice per group have
#    >= min_cells_per_sample_label cells.
# Output: <results_dir>/T4_compare/ tables + figures
# =============================================================================

source("template/R/_template_utils.R")
suppressPackageStartupMessages({ library(Seurat); library(ggplot2); library(speckle); library(DESeq2) })
cfg <- load_cfg(); K <- cfg$compare; G <- cfg$groups
out <- t_out(cfg, "T4_compare")
q <- readRDS(t_rds(cfg, "T3_mapped"))
md <- as.data.table(q@meta.data, keep.rownames = "cell")
md[, grp := factor(get(G$column), levels = c(G$reference, G$comparison))]
stopifnot(!anyNA(md$grp))
log_t(sprintf("T4: %d cells, %d mice (%s)", nrow(md), uniqueN(md$sample_id),
              paste(md[, uniqueN(sample_id), by = grp][, sprintf("%s %d", grp, V1)], collapse = ", ")))

# ---- 1. Composition (propeller) ------------------------------------------------------------
# Proportions are bounded by 0 and 1 and their variance depends on their size; the logit
# transform makes them closer to normal so a t-test (2 groups) or F-test (more) is reasonable.
run_prop <- function(clusters, what) {
  r <- as.data.table(propeller(clusters = clusters, sample = md$sample_id, group = md$grp, transform = "logit"),
                     keep.rownames = "state")
  mref <- paste0("PropMean.", G$reference); mcmp <- paste0("PropMean.", G$comparison)
  r[, higher_in := fifelse(get(mcmp) > get(mref), G$comparison, G$reference)]
  r[, fold_cmp_over_ref := round(get(mcmp) / pmax(get(mref), 1e-9), 2)]
  r[, tested := what][]
}
prop <- rbind(run_prop(md[, fifelse(label == "unassigned", "unassigned", label)], "Hammond label"),
              run_prop(paste0("cl", md$cluster), "own cluster"), fill = TRUE)
fwrite(prop, file.path(out, "propeller_composition.csv"))

# Per-mouse % for the plot. CJ() adds the label/mouse pairs with no cells, so they show as 0
pm <- md[, .N, by = .(sample_id, grp, label)][, pct := 100 * N / sum(N), by = sample_id]
pm <- merge(CJ(sample_id = unique(pm$sample_id), label = unique(pm$label)), pm, by = c("sample_id", "label"), all.x = TRUE)
pm[is.na(pct), pct := 0][, grp := md$grp[match(sample_id, md$sample_id)]]
fdr <- prop[tested == "Hammond label", .(label = state, FDR)]
pm <- merge(pm, fdr, by = "label", all.x = TRUE)
pm[, facet := sprintf("%s\nFDR %s", label, signif(FDR, 2))]
p_c <- ggplot(pm, aes(grp, pct, color = grp)) + geom_point(size = 2, position = position_jitter(width = 0.1, height = 0, seed = 1)) +
  stat_summary(fun = mean, geom = "crossbar", width = 0.4, color = "black", linewidth = 0.3) +
  facet_wrap(~ facet, scales = "free_y", nrow = 2) + scale_color_manual(values = unname(VT[c("stone", "maroon")])) +
  labs(x = NULL, y = "% of the mouse's cells", title = "Cell-state composition per mouse (propeller FDR)") +
  theme_classic(base_size = 9) + theme(legend.position = "none", strip.text = element_text(size = 7))
save_fig(p_c, out, "Composition_per_mouse", w = 12, h = 6)

# ---- 2. Pseudobulk DESeq2 per mapped label --------------------------------------------------
cnt <- LayerData(q, layer = "counts")
# A covariate with one value (e.g. sex when all mice are male) can't be estimated, so it is dropped.
# grp goes last so the last model coefficient is the group effect.
covs <- Filter(function(v) v %in% names(md) && uniqueN(md[[v]]) > 1, unlist(K$covariates))
design <- as.formula(paste("~", paste(c(covs, "grp"), collapse = " + ")))
log_t("  pseudobulk design: ", deparse(design))
labels <- setdiff(sort(unique(md$label)), "unassigned")
de_sum <- list(); de_all <- list()
for (lb in labels) {
  n <- md[label == lb, .N, by = .(sample_id, grp)][N >= K$min_cells_per_sample_label]
  if (any(table(factor(n$grp, levels = levels(md$grp))) < K$min_samples_per_group)) {
    de_sum[[lb]] <- data.table(label = lb, tested = FALSE, n_mice = nrow(n)); next
  }
  cells <- md[label == lb & sample_id %in% n$sample_id]
  # Sum counts per mouse: (genes x cells) %*% (cells x mice) indicator matrix, where
  # column j is 1 for cells from mouse j. Same result as adding up each mouse's columns.
  ind <- Matrix::sparse.model.matrix(~ 0 + factor(sample_id), data = cells)
  colnames(ind) <- sub("^factor\\(sample_id\\)", "", colnames(ind))
  pb <- as.matrix(cnt[, cells$cell] %*% ind); storage.mode(pb) <- "integer"   # genes x mice
  cd <- unique(md[sample_id %in% colnames(pb), c("sample_id", "grp", covs), with = FALSE])
  cd <- as.data.frame(cd); rownames(cd) <- cd$sample_id; cd <- cd[colnames(pb), , drop = FALSE]
  # Keep genes with >= 10 counts in at least as many mice as the smallest group needs;
  # nearly empty genes can't be tested and only add to the multiple-testing burden
  pb <- pb[rowSums(pb >= 10) >= K$min_samples_per_group, , drop = FALSE]
  dds <- DESeqDataSetFromMatrix(pb, cd, design = design)
  dds <- DESeq(dds, quiet = TRUE)
  # Last coefficient = comparison vs reference group (grp is last in the design)
  res <- as.data.table(as.data.frame(results(dds, name = resultsNames(dds)[length(resultsNames(dds))])), keep.rownames = "gene")
  res[, label := lb][, DEG := !is.na(padj) & padj < K$padj_cutoff & abs(log2FoldChange) > log2(K$fold_change_cutoff)]
  de_all[[lb]] <- res
  de_sum[[lb]] <- data.table(label = lb, tested = TRUE, n_mice = ncol(pb), n_cells = nrow(cells), genes_tested = nrow(res),
                             DEGs_up = sum(res$DEG & res$log2FoldChange > 0), DEGs_down = sum(res$DEG & res$log2FoldChange < 0),
                             top_up = paste(head(res[DEG & log2FoldChange > 0][order(padj), gene], 6), collapse = ", "),
                             top_down = paste(head(res[DEG & log2FoldChange < 0][order(padj), gene], 6), collapse = ", "))
  log_t(sprintf("  %-14s %d mice, %d DEGs", lb, ncol(pb), sum(res$DEG)))
}
de_sum <- rbindlist(de_sum, fill = TRUE); fwrite(de_sum, file.path(out, "pseudobulk_DE_summary.csv"))
if (length(de_all)) fwrite(rbindlist(de_all)[order(label, padj)], file.path(out, "pseudobulk_DE_all_genes.csv"))

save_session(out)
cat("\nComposition (Hammond labels):\n"); print(prop[tested == "Hammond label"][order(FDR)])
cat("\nPseudobulk DE:\n"); print(de_sum)
log_t("T4 done")
