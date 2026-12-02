# =============================================================================
# T3_map_to_hammond.R -- Template step 3: name each cell by mapping it onto the
# Hammond et al. 2019 replication (main steps 04-06).
#
#   Rscript template/R/T3_map_to_hammond.R template/config/<file>.yaml
#
# Why: new data will cluster differently from the paper, and cluster numbers mean nothing
# across datasets. Seurat's label transfer projects each new cell into the reference PCA
# space and takes the paper label (scripts/_paper_labels.R) of its nearest reference cells,
# with a prediction score (0-1). Cells below min_prediction_score are "unassigned".
# The reference's one-mouse batch cluster and any samples listed in reference$exclude_samples
# are left out (for the rehearsal, the query mice themselves).
# Output: <work_dir>/T3_mapped.rds; <results_dir>/T3_mapping/ tables + UMAPs
# =============================================================================

source("template/R/_template_utils.R")
source("scripts/_paper_labels.R")
suppressPackageStartupMessages({ library(Seurat); library(ggplot2); library(patchwork) })
cfg <- load_cfg(); R <- cfg$reference
out <- t_out(cfg, "T3_mapping")
q <- readRDS(t_rds(cfg, "T2_clean"))

ref <- readRDS(R$rds)
check_labels(levels(ref$r2_cluster))
ref$paper_label <- unname(PAPER_LABEL[as.character(ref$r2_cluster)])
keep <- !(ref$paper_label %in% TECHNICAL_LABELS) & !(ref$sample_id %in% unlist(R$exclude_samples))
n_excl <- sum(ref$sample_id %in% unlist(R$exclude_samples))
cells <- colnames(ref)[keep]
if (length(cells) > R$max_cells) { set.seed(cfg$seed); cells <- sample(cells, R$max_cells) }
ref <- subset(ref, cells = cells)
log_t(sprintf("T3: reference %s cells (left out %s cells from excluded samples); query %s cells",
              format(ncol(ref), big.mark = ","), format(n_excl, big.mark = ","), format(ncol(q), big.mark = ",")))

n_dims <- min(30, ncol(Embeddings(ref, "pca")))
anchors <- FindTransferAnchors(reference = ref, query = q, normalization.method = "LogNormalize",
                               reference.reduction = "pca", dims = 1:n_dims, verbose = FALSE)
pred <- TransferData(anchorset = anchors, refdata = ref$paper_label, dims = 1:n_dims, verbose = FALSE)
q$predicted_label <- pred$predicted.id
q$prediction_score <- pred$prediction.score.max
q$label <- ifelse(q$prediction_score >= R$min_prediction_score, q$predicted_label, "unassigned")
rm(ref, anchors); invisible(gc())

g <- cfg$groups$column
tab <- as.data.table(q@meta.data)[, .N, by = c("label", g)]
fwrite(dcast(tab, as.formula(paste("label ~", g)), value.var = "N", fill = 0), file.path(out, "cells_per_label_by_group.csv"))
fwrite(as.data.table(q@meta.data)[, .N, by = .(cluster, label)][order(cluster, -N)], file.path(out, "own_cluster_vs_label.csv"))

cols <- c(LABEL_COLS, unassigned = "#E5E1E6")
p1 <- DimPlot(q, group.by = "label", cols = cols, raster = TRUE, label = TRUE, repel = TRUE) + ggtitle("Mapped Hammond label")
p2 <- FeaturePlot(q, "prediction_score", raster = TRUE) + ggtitle("Prediction score")
p3 <- DimPlot(q, group.by = "label", split.by = g, cols = cols, raster = TRUE) + NoLegend()
save_fig((p1 | p2) / p3, out, "UMAP_mapped_labels", w = 12, h = 10)

saveRDS(q, t_rds(cfg, "T3_mapped"))
save_session(out)
print(dcast(tab, as.formula(paste("label ~", g)), value.var = "N", fill = 0))
log_t(sprintf("T3 done: %.1f%% of cells assigned (score >= %.2f)", 100 * mean(q$label != "unassigned"), R$min_prediction_score))
