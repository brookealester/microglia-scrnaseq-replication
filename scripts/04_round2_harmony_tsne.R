# =============================================================================
# 04_round2_harmony_tsne.R
# Step 04: clustering round 2 on microglia + Mono/Mac only, and the main maps
#          (tSNE as in Fig 1B, plus UMAP).
#
# Paper (STAR Methods): after removing contaminating cells, a second round of ICA
#   used 40 components; a few batch-related ICs (technical noise) were removed by
#   hand; clusters at resolution 0.8; tSNE for display (Fig 1B: 76,149 cells,
#   clusters 1-9 + Mono/Mac). Age and chemistry were NOT corrected away.
#
# BATCH sets the batch handling:
#   "none"    (main analysis) clusters and maps on the uncorrected PCA, closest to the
#             paper. Output: results/04_round2/, <WORK_DIR>/04_round2.rds
#   "harmony" (comparison) Harmony on the PCs, grouped by mouse (sample_id).
#             Output: results/04_round2_harmony_comparison/, <WORK_DIR>/04_round2_harmony.rds
# Why the main analysis uses "none": each mouse belongs to one age, and 10x chemistry
#   (v1 = E14.5, P4/P5; v2 = older) is confounded with age. Harmony by mouse blended
#   E14.5 with P4/P5 and the adult ages and injury conditions with each other, while the
#   v1/v2 split remained (silhouette by condition fell, by chemistry rose). That run is
#   kept as a documented comparison.
#
# EXCLUDE_TECH: technical genes are left out of the variable genes used for PCA and
#   clustering (they stay in the data, so marker plots still show them). This mirrors the
#   paper's hand removal of batch-related ICs (Fig S2D lists Gm genes, ribosomal genes and
#   pseudogenes). A first run without this step produced clusters defined by exactly those
#   genes (Uba52/Gm8797/Hmgn2, Gm2000/Rpl pseudogenes, AY036118/Gm genes), by Xist/Tsix
#   (females) and by dissociation-stress genes (Fos, Egr1, Hspa1a). That run is kept in
#   results/04_round2_all_genes_comparison/ and results/05_markers_all_genes_comparison/.
#
# tSNE runs on ONE thread with a fixed seed so the map is identical on every run
# (multi-threaded tSNE can differ slightly between runs). A time stamp is printed after
# each stage and saved to stage_times.csv.
#
# Input : <WORK_DIR>/03_microglia_monomac.rds        (from step 03)
# Run from the project folder:
#   "C:/Program Files/R/R-4.6.1/bin/Rscript.exe" scripts/04_round2_harmony_tsne.R > logs/04_round2.log 2>&1
# =============================================================================

source("scripts/_helpers.R")
suppressPackageStartupMessages({
  library(data.table); library(Matrix); library(Seurat)
  library(ggplot2); library(patchwork); library(RColorBrewer); library(cluster)
})
set.seed(2019)

BATCH      <- "none"        # "none" (main) or "harmony" (comparison)
N_HVG      <- 2000
N_PCS      <- 40            # paper: 40 ICs in round 2
RES        <- 0.8           # paper
HARMONY_BY <- "sample_id"   # used only when BATCH == "harmony"
EXCLUDE_TECH <- TRUE        # leave technical genes out of the variable genes (see header)
TECH_REGEX <- c(sex = "^(Xist|Tsix|Ddx3y|Eif2s3y|Kdm5d|Uty)$",
                predicted_genes = "^Gm[0-9]+$|^AY036118$",
                pseudogenes = "-ps[0-9]*$",
                ribosomal = "^Rp[sl][0-9]+[a-z]?([0-9]+)?$|^Uba52$",
                mitochondrial = "^mt-",
                # dissociation-stress genes (immediate-early / heat-shock; van den Brink et al. 2017)
                stress = "^(Fos|Fosb|Jun|Junb|Egr1|Egr2|Egr3|Ier2|Ier3|Dusp1|Hspa1a|Hspa1b|Hsp90aa1|Hspa8|Nr4a1|Zfp36|Btg2|Klf2|Klf4)$")
PAPER_N    <- 76149
PAPER_CLUSTERS <- 13        # 1, 2a, 2b, 2c, 3, 4, 5, 6, 7a, 7b, 7c, 8, 9 (+ Mono/Mac)

stopifnot(BATCH %in% c("none", "harmony"))
use_harmony <- BATCH == "harmony"
if (use_harmony) suppressPackageStartupMessages(library(harmony))
sfx  <- if (use_harmony) "_harmony" else ""
out  <- step_dir(if (use_harmony) "04_round2_harmony_comparison" else "04_round2")
ckpt <- file.path(WORK_DIR, paste0("04_round2", sfx, "_pre_tsne.rds"))
RED  <- if (use_harmony) "harmony" else "pca"   # embedding used for clusters and maps
LAB  <- if (use_harmony) "Harmony by mouse" else "no batch correction"
YLORBR <- brewer.pal(9, "YlOrBr")

# Time stamp after each stage, so peer reviewers know what to expect
t0 <- Sys.time(); times <- list()
stage <- function(name) {
  now <- Sys.time()
  times[[length(times) + 1]] <<- data.table(stage = name, minutes = round(as.numeric(difftime(now, t0, units = "mins")), 1))
  message(sprintf("[%s] %s (%.1f min since start)", format(now, "%H:%M:%S"), name,
                  as.numeric(difftime(now, t0, units = "mins"))))
}

# ---- 1. Normalise, PCA, (Harmony), cluster, UMAP (or load the checkpoint) -----
if (file.exists(ckpt)) {
  message("Loading checkpoint ", ckpt, " (delete it to redo everything before the tSNE)")
  so <- readRDS(ckpt); stage("loaded checkpoint")
} else {
  so <- readRDS(file.path(WORK_DIR, "03_microglia_monomac.rds"))
  message(sprintf("Loaded %s cells x %s genes", format(ncol(so), big.mark = ","), format(nrow(so), big.mark = ",")))
  stage("loaded step 03 output")

  so <- NormalizeData(so, normalization.method = "LogNormalize", scale.factor = 1e4, verbose = FALSE)
  if (EXCLUDE_TECH) {
    # Rank more genes than needed, drop technical ones, keep the top N_HVG of the rest
    so <- FindVariableFeatures(so, selection.method = "vst", nfeatures = N_HVG + 1000, verbose = FALSE)
    hv <- VariableFeatures(so)
    tech <- rbindlist(lapply(names(TECH_REGEX), function(k)
      data.table(gene = grep(TECH_REGEX[[k]], hv, value = TRUE), category = k)))
    tech <- unique(tech, by = "gene")
    VariableFeatures(so) <- head(setdiff(hv, tech$gene), N_HVG)
    tech[, in_top_2000_before := gene %in% head(hv, N_HVG)]
    fwrite(tech, file.path(out, "technical_genes_excluded_from_HVG.csv"))
    message(sprintf("Excluded %d technical genes from the variable genes (%d were in the original top %d)",
                    nrow(tech), sum(tech$in_top_2000_before), N_HVG))
  } else {
    so <- FindVariableFeatures(so, selection.method = "vst", nfeatures = N_HVG, verbose = FALSE)
  }
  so <- ScaleData(so, features = VariableFeatures(so), verbose = FALSE)   # variable genes only, to save memory
  so <- RunPCA(so, npcs = N_PCS, verbose = FALSE)
  stage("normalised, scaled, PCA")

  if (use_harmony) {
    # Uncorrected map, kept only for comparison with the Harmony map
    so <- RunUMAP(so, reduction = "pca", dims = 1:N_PCS, reduction.name = "umap_nocorr",
                  reduction.key = "umapNC_", seed.use = 2019, verbose = FALSE)
    set.seed(2019)   # Harmony starts from a random initialisation
    so <- RunHarmony(so, group.by.vars = HARMONY_BY, reduction.use = "pca", dims.use = 1:N_PCS,
                     reduction.save = "harmony", verbose = FALSE)
    stage("Harmony")
  }

  so <- FindNeighbors(so, reduction = RED, dims = 1:N_PCS, verbose = FALSE)
  so <- FindClusters(so, resolution = RES, random.seed = 2019, verbose = FALSE)
  so$r2_cluster <- so$seurat_clusters
  so <- RunUMAP(so, reduction = RED, dims = 1:N_PCS, reduction.name = "umap", seed.use = 2019, verbose = FALSE)
  stage("clusters + UMAP")

  # The scaled matrix is only needed for PCA; drop it to keep files small
  so <- DietSeurat(so, layers = c("counts", "data"), dimreducs = Reductions(so))
  saveRDS(so, ckpt)
}

# ---- 2. tSNE (single thread, fixed seed) ---------------------------------------
so <- RunTSNE(so, reduction = RED, dims = 1:N_PCS, seed.use = 2019, num_threads = 1,
              reduction.name = "tsne", verbose = FALSE)
stage("tSNE")
saveRDS(so, file.path(WORK_DIR, paste0("04_round2", sfx, ".rds")))

# ---- 3. Cluster table ----------------------------------------------------------------
md <- as.data.table(so@meta.data, keep.rownames = "cell")
md[, condition := factor(condition, levels = COND_LEVELS)]
cl <- md[, .(n_cells = .N, pct_of_all = round(100 * .N / nrow(md), 2),
             pct_v1 = round(100 * mean(chemistry == "10x_v1"), 1),
             n_mice = uniqueN(sample_id),
             main_condition = names(which.max(table(condition))),
             r1_type = names(which.max(table(r1_type)))), by = r2_cluster][order(r2_cluster)]
comp <- dcast(md[, .N, by = .(r2_cluster, condition)][, pct := round(100 * N / sum(N), 1), by = condition],
              r2_cluster ~ condition, value.var = "pct", fill = 0)
cl <- merge(cl, comp, by = "r2_cluster")
fwrite(cl, file.path(out, "cluster_summary.csv"))

# ---- 4. Silhouette scores: how well groups separate ----------------------------------
# Same 3 random subsamples of 6,000 cells in every space, so numbers are comparable.
# High by chemistry/mouse = cells group by batch; high by cluster = clusters are distinct.
subs <- lapply(1:3, function(s) { set.seed(s); sample(ncol(so), min(6000, ncol(so))) })
sil_one <- function(emb, labels) sapply(subs, function(i) {
  lab <- droplevels(factor(labels[i])); if (nlevels(lab) < 2) return(NA_real_)
  mean(silhouette(as.integer(lab), dist(emb[i, ]))[, "sil_width"])
})
spaces <- list("PCA (no correction)" = Embeddings(so, "pca")[, 1:N_PCS])
if (use_harmony) spaces[["Harmony"]] <- Embeddings(so, "harmony")[, 1:N_PCS]
groupings <- list("round-2 cluster" = so$r2_cluster, "10x chemistry" = so$chemistry,
                  "condition (age/injury)" = so$condition, "mouse (sample)" = so$sample_id)
sil <- rbindlist(lapply(names(spaces), function(sp) rbindlist(lapply(names(groupings), function(g) {
  v <- sil_one(spaces[[sp]], groupings[[g]])
  data.table(space = sp, grouping = g, mean_silhouette = round(mean(v), 3), sd = round(sd(v), 3))
}))))
fwrite(sil, file.path(out, "silhouette_scores.csv"))
stage("silhouette scores")

# ---- 5. Figures ------------------------------------------------------------------------
th <- theme_classic(base_size = 9) + theme(axis.text = element_blank(), axis.ticks = element_blank())
chem_cols <- unname(VT[c("purple", "orange")])

p_tsne <- DimPlot(so, reduction = "tsne", group.by = "r2_cluster", label = TRUE, label.size = 3, raster = TRUE) +
  NoLegend() + th + ggtitle(sprintf("tSNE (%s): %d clusters, %s cells (paper Fig 1B: 13 + Mono/Mac, 76,149)",
                                    LAB, nlevels(so$r2_cluster), format(ncol(so), big.mark = ",")))
save_fig(p_tsne, out, "tSNE_clusters", w = 7, h = 6.5)

p_umap <- DimPlot(so, reduction = "umap", group.by = "r2_cluster", label = TRUE, label.size = 3, raster = TRUE) +
  NoLegend() + th + ggtitle(paste0("UMAP (", LAB, "): clusters"))
save_fig(p_umap, out, "UMAP_clusters", w = 7, h = 6.5)

dp <- function(red, by, cols, ttl) DimPlot(so, reduction = red, group.by = by, cols = cols, shuffle = TRUE,
                                           raster = TRUE) + th + ggtitle(ttl)
if (use_harmony) {
  p_cc <- (dp("umap_nocorr", "condition", COND_COLS, "No correction: condition") |
           dp("umap", "condition", COND_COLS, "Harmony: condition")) /
          (dp("umap_nocorr", "chemistry", chem_cols, "No correction: 10x chemistry") |
           dp("umap", "chemistry", chem_cols, "Harmony: 10x chemistry")) + plot_layout(guides = "collect")
  save_fig(p_cc, out, "UMAP_before_vs_after_Harmony", w = 12, h = 10)
} else {
  p_cc <- (dp("tsne", "condition", COND_COLS, "tSNE: condition") | dp("tsne", "chemistry", chem_cols, "tSNE: 10x chemistry")) /
          (dp("umap", "condition", COND_COLS, "UMAP: condition") | dp("umap", "chemistry", chem_cols, "UMAP: 10x chemistry")) +
          plot_layout(guides = "collect")
  save_fig(p_cc, out, "maps_by_condition_and_chemistry", w = 12, h = 10)
}

# Paper Fig 1C equivalent: tSNE split by condition
p_split <- DimPlot(so, reduction = "tsne", split.by = "condition", group.by = "condition", cols = COND_COLS,
                   ncol = 4, raster = TRUE) + NoLegend() + th + ggtitle("tSNE by condition (compare Fig 1C)")
save_fig(p_split, out, "tSNE_by_condition", w = 12, h = 6.5)

# Paper state markers (Fig 1E-G) on the tSNE, paper's YlOrBr scale
genes <- intersect(c("P2ry12", "Rrm2", "Ube2c", "Cenpa", "Fabp5", "Spp1", "Hmox1", "Ms4a7",
                     "Ccl4", "Ifi27l2a", "Arg1", "F13a1"), rownames(so))
p_fp <- FeaturePlot(so, features = genes, reduction = "tsne", order = TRUE, raster = TRUE, ncol = 4) &
  scale_colour_gradientn(colours = YLORBR, name = "log(UMI/10k+1)") & th
save_fig(p_fp, out, "tSNE_paper_marker_genes", w = 13, h = 9)

p_sil <- ggplot(sil, aes(grouping, mean_silhouette, fill = space)) + geom_col(position = "dodge") +
  geom_hline(yintercept = 0) + scale_fill_manual(values = unname(VT[c("stone", "maroon")])) +
  labs(x = NULL, y = "Mean silhouette width", fill = NULL, title = "How strongly cells group") +
  theme_classic(base_size = 9) + theme(axis.text.x = element_text(angle = 20, hjust = 1))
save_fig(p_sil, out, "Silhouette_scores", w = 6, h = 4)
stage("figures")

# ---- 6. Checks ---------------------------------------------------------------------------
times <- rbindlist(times); fwrite(times, file.path(out, "stage_times.csv"))
chk <- c(
  sprintf("Cells (microglia + Mono/Mac):   %s   paper: %s", format(ncol(so), big.mark = ","), format(PAPER_N, big.mark = ",")),
  sprintf("Round-2 clusters (res %.1f, %d PCs, %s): %d   paper: %d + Mono/Mac",
          RES, N_PCS, LAB, nlevels(so$r2_cluster), PAPER_CLUSTERS),
  "Silhouette (mean of 3 x 6,000-cell subsamples):",
  sprintf("  %-22s %-24s %6.3f", sil$space, sil$grouping, sil$mean_silhouette),
  sprintf("Total run time: %.1f min (tSNE single-threaded)", max(times$minutes))
)
writeLines(chk, file.path(out, "checks.txt"))
save_session(out)
cat(chk, sep = "\n"); cat("\n")
print(cl[, .(r2_cluster, n_cells, pct_v1, n_mice, main_condition, r1_type)], nrows = 100)
print(times)
