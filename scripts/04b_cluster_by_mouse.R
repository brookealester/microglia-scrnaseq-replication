# =============================================================================
# 04b_cluster_by_mouse.R
# Which mice contribute to which round-2 cluster. Flags clusters that come mostly
# from one or two mice (possible sample or batch artifacts rather than biology).
#
# Input : <WORK_DIR>/04_round2.rds   (step 04)
# Output: results/04_round2/cluster_by_mouse_counts.csv    cells per cluster x mouse
#         results/04_round2/cluster_by_mouse_pct.csv       % of each cluster from each mouse
#         results/04_round2/cluster_mouse_flags.csv        top mouse share, mice needed for 80%
#         results/04_round2/{pdf,png}/Heatmap_cluster_by_mouse
#
# Run from the project folder:
#   "C:/Program Files/R/R-4.6.1/bin/Rscript.exe" scripts/04b_cluster_by_mouse.R
# =============================================================================

source("scripts/_helpers.R")
suppressPackageStartupMessages({ library(data.table); library(SeuratObject); library(ggplot2) })

out  <- step_dir("04_round2")
meta <- fread(META_CSV)[in_fig1 == TRUE]
md   <- as.data.table(readRDS(file.path(WORK_DIR, "04_round2.rds"))@meta.data)

# Mice ordered by condition, then name, so columns group by age/injury
mice <- meta[order(factor(condition, levels = COND_LEVELS), sample_id), sample_id]
md[, sample_id := factor(sample_id, levels = mice)]

counts <- dcast(md[, .N, by = .(r2_cluster, sample_id)], r2_cluster ~ sample_id, value.var = "N", fill = 0, drop = FALSE)
fwrite(counts, file.path(out, "cluster_by_mouse_counts.csv"))

pct <- md[, .N, by = .(r2_cluster, sample_id)][, pct := round(100 * N / sum(N), 1), by = r2_cluster]
fwrite(dcast(pct, r2_cluster ~ sample_id, value.var = "pct", fill = 0, drop = FALSE),
       file.path(out, "cluster_by_mouse_pct.csv"))

# A cluster driven by one or two mice is a warning sign: real cell states should
# appear in every mouse of the relevant age/condition.
flags <- pct[order(r2_cluster, -pct), .(
  n_cells        = sum(N),
  n_mice         = .N,
  top_mouse      = sample_id[1],
  top_mouse_pct  = pct[1],
  mice_for_80pct = which(cumsum(pct) >= 80)[1]
), by = r2_cluster]
flags[, flag := fifelse(top_mouse_pct >= 50, "one mouse >= 50%",
                fifelse(mice_for_80pct <= 2, "2 mice make up >= 80%", ""))]
fwrite(flags, file.path(out, "cluster_mouse_flags.csv"))

cond_of <- setNames(as.character(meta$condition), meta$sample_id)
pct[, condition := factor(cond_of[as.character(sample_id)], levels = COND_LEVELS)]
p <- ggplot(pct, aes(sample_id, r2_cluster, fill = pct)) + geom_tile(color = "white", linewidth = 0.2) +
  geom_text(data = pct[pct >= 20], aes(label = round(pct)), size = 2.2, color = "white") +
  facet_grid(~ condition, scales = "free_x", space = "free_x") +
  scale_fill_gradient(low = "#F2EEEA", high = VT[["maroon"]], name = "% of\ncluster") +
  labs(x = NULL, y = "Round-2 cluster",
       title = "Which mice make up each cluster (numbers shown where a mouse is >= 20% of a cluster)") +
  theme_minimal(base_size = 8) +
  theme(axis.text.x = element_text(angle = 90, vjust = 0.5, hjust = 1, size = 6),
        strip.text = element_text(size = 7, face = "bold"), panel.grid = element_blank())
save_fig(p, out, "Heatmap_cluster_by_mouse", w = 13, h = 6)

print(flags, nrows = 100)
