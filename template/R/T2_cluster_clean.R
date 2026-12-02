# =============================================================================
# T2_cluster_clean.R -- Template step 2: cluster, remove non-microglia, re-cluster.
#
#   Rscript template/R/T2_cluster_clean.R template/config/<file>.yaml
#
# Same approach as main steps 03-04: technical genes left out of the variable genes;
# each cluster scored for cell-type markers; a cluster is a contaminant when a
# non-microglial, non-Mono/Mac score is >= 0.3, >= 4x its median across clusters, and
# (0-1 scaled) above the microglia score. Mono/Mac clusters are kept and flagged.
# After removal, cells are re-clustered. A cluster x mouse table flags clusters driven by
# one or two mice (possible batch effects).
# Output: <work_dir>/T2_clean.rds; <results_dir>/T2_cluster/ tables + UMAPs
# =============================================================================

source("template/R/_template_utils.R")
suppressPackageStartupMessages({ library(Seurat); library(ggplot2); library(patchwork) })
cfg <- load_cfg(); C <- cfg$clustering
out <- t_out(cfg, "T2_cluster")
so <- readRDS(t_rds(cfg, "T1_qc"))
log_t("T2: ", ncol(so), " cells")

so <- cluster_cells(so, cfg)
so$round1_cluster <- so$seurat_clusters

# ---- Marker scores per cluster, contaminant call ---------------------------------------
present <- Filter(length, lapply(MARKERS, intersect, rownames(so)))
# Score = mean log-expression of a cell type's marker genes in each cell
dat <- LayerData(so, layer = "data")
for (ct in names(present)) so[[paste0("score_", ct)]] <- Matrix::colMeans(dat[present[[ct]], , drop = FALSE])
rm(dat)
md <- as.data.table(so@meta.data)
sc <- paste0("score_", names(present))
cl <- md[, c(list(n_cells = .N), lapply(.SD, mean)), by = round1_cluster, .SDcols = sc][order(round1_cluster)]
S  <- as.matrix(cl[, ..sc]); colnames(S) <- names(present)
# Scores rescaled 0-1 across clusters, so different marker sets can be compared with each other
Ss <- apply(S, 2, function(x) if (diff(range(x)) > 0) (x - min(x)) / diff(range(x)) else x * 0)
contam <- setdiff(colnames(S), c("Microglia", "MonoMac"))
# Contaminant call: the cluster's mean score for a non-microglial type must be clearly above
# zero (>= 0.3 on the log-normalized scale), well above that type's typical cluster
# (>= 4x the median), and higher than its microglia score after rescaling. These cutoffs were
# set on the Hammond data (main step 03), where they flagged the neuron and endothelial clusters.
cl[, type := vapply(seq_len(.N), function(i) {
  hit <- contam[S[i, contam] >= 0.3 & S[i, contam] >= 4 * pmax(apply(S, 2, median)[contam], 1e-3) & Ss[i, contam] > Ss[i, "Microglia"]]
  if (length(hit)) hit[which.max(Ss[i, hit])]
  else if ("MonoMac" %in% colnames(S) && Ss[i, "MonoMac"] > Ss[i, "Microglia"] && S[i, "MonoMac"] >= 0.3) "MonoMac" else "Microglia"
}, character(1))]
cl[, keep := type == "Microglia" | (type == "MonoMac" & isTRUE(C$keep_monomac))]
if (!isTRUE(C$remove_contaminants)) cl[, keep := TRUE]
fwrite(cl, file.path(out, "round1_cluster_types.csv"))
so$round1_type <- cl$type[match(so$round1_cluster, cl$round1_cluster)]
p1 <- DimPlot(so, group.by = "round1_type", raster = TRUE) + ggtitle("Round 1: cell type per cluster")

n_before <- ncol(so)
so <- subset(so, cells = colnames(so)[so$round1_cluster %in% cl[keep == TRUE, round1_cluster]])
log_t(sprintf("  removed %d contaminant cells (%s); %d left", n_before - ncol(so),
              paste(cl[keep == FALSE, sprintf("%s=%s", round1_cluster, type)], collapse = ", "), ncol(so)))

# ---- Re-cluster the cleaned cells ---------------------------------------------------------
# Start again from raw counts so variable genes and PCs are chosen from microglia only
so <- DietSeurat(so, layers = "counts")
so <- cluster_cells(so, cfg)
so$cluster <- so$seurat_clusters

g <- cfg$groups$column
p2 <- DimPlot(so, group.by = "cluster", label = TRUE, raster = TRUE) + NoLegend() + ggtitle("Clusters (cleaned)")
p3 <- DimPlot(so, group.by = g, shuffle = TRUE, raster = TRUE) + ggtitle("Group")
p4 <- DimPlot(so, group.by = "sample_id", shuffle = TRUE, raster = TRUE) + ggtitle("Mouse")
save_fig((p1 | p2) / (p3 | p4), out, "UMAP_overview", w = 12, h = 10)

# ---- Which mice make up each cluster -------------------------------------------------------
cm <- as.data.table(so@meta.data)[, .N, by = .(cluster, sample_id)][, pct := round(100 * N / sum(N), 1), by = cluster]
fwrite(dcast(cm, cluster ~ sample_id, value.var = "pct", fill = 0), file.path(out, "cluster_by_mouse_pct.csv"))
flags <- cm[order(cluster, -pct), .(n_cells = sum(N), n_mice = .N, top_mouse = sample_id[1], top_mouse_pct = pct[1]), by = cluster]
flags[, flag := fifelse(top_mouse_pct >= 50, "one mouse >= 50%", "")]
fwrite(flags, file.path(out, "cluster_mouse_flags.csv"))

saveRDS(so, t_rds(cfg, "T2_clean"))
save_session(out)
print(flags)
log_t(sprintf("T2 done: %d cells, %d clusters", ncol(so), nlevels(so$cluster)))
