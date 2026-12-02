# =============================================================================
# 02_load_merge_qc.R
# Step 02: load the 41 Fig-1 count matrices, repair gene names, merge, and apply
#          the paper's QC filters. Mito % and doublet scores are calculated and
#          REPORTED but not used to filter (the paper didn't filter on them).
#
# Paper (STAR Methods): "Cells with fewer than 650 detected genes/cell and genes that
#   were expressed by fewer than 20 cells (0.025% of all cells) were removed."
#
# Input : data/raw_geo/*.dge.txt.gz, data/sample_metadata.csv
# Output: <WORK_DIR>/02_merged_qc.rds           Seurat object (all QC columns)
#         results/02_qc/per_sample_qc.csv, gene_name_fixes.csv, checks.txt, figures
# =============================================================================

source("scripts/_helpers.R")
suppressPackageStartupMessages({
  library(data.table); library(Matrix); library(Seurat)
  library(SingleCellExperiment); library(scDblFinder); library(BiocParallel)
  library(ggplot2); library(patchwork)
})
set.seed(2019)

MIN_GENES_PER_CELL <- 650   # paper
MIN_CELLS_PER_GENE <- 20    # paper

out  <- step_dir("02_qc")
meta <- fread(META_CSV)[in_fig1 == TRUE]
meta[, condition := factor(condition, levels = COND_LEVELS)]

# ---- 1. Read each sample, repair gene names, keep cells with >= 650 genes -----
mats <- list(); per_sample <- list(); name_log <- list()
for (i in seq_len(nrow(meta))) {
  s  <- meta$sample_id[i]
  dt <- fread(file.path(RAW_DIR, meta$file[i]), showProgress = FALSE)
  raw_genes <- dt[[1]]
  genes <- fix_gene_names(raw_genes)
  if (anyDuplicated(genes)) stop("Duplicate gene names after repair in ", s)
  changed <- raw_genes != genes
  if (any(changed)) name_log[[s]] <- data.table(raw = raw_genes[changed], fixed = genes[changed])

  m <- as(as.matrix(dt[, -1]), "CsparseMatrix"); rm(dt)  # sparse: most entries are 0
  rownames(m) <- genes
  # Prefix barcodes with the sample id: the same barcode can occur in different samples
  colnames(m) <- paste0(s, "_", sub("-1$", "", colnames(m)))
  n_genes <- diff(m@p)   # genes detected per cell (m@p marks where each column's non-zero values start)
  keep <- n_genes >= MIN_GENES_PER_CELL
  per_sample[[s]] <- data.table(sample_id = s, cells_in_file = ncol(m),
                                cells_ge650 = sum(keep))
  mats[[s]] <- m[, keep]
  message(sprintf("%2d/%d %-22s %5d cells -> %5d kept", i, nrow(meta), s, ncol(m), sum(keep)))
}
per_sample <- rbindlist(per_sample)
fwrite(unique(rbindlist(name_log)), file.path(out, "gene_name_fixes.csv"))

# ---- 2. Merge on the union of genes (a gene missing from a file = 0 counts) ---
all_genes <- sort(unique(unlist(lapply(mats, rownames))))
# Rebuild each sample's matrix on the full gene list: keep its non-zero values and
# move their row numbers to the matching rows of all_genes. Rows the sample lacks stay 0.
counts <- do.call(cbind, lapply(mats, function(m) {
  idx <- match(rownames(m), all_genes)
  sparseMatrix(i = idx[m@i + 1], p = m@p, x = m@x,
               dims = c(length(all_genes), ncol(m)), dimnames = list(all_genes, colnames(m)))
}))
rm(mats); invisible(gc())

# ---- 3. Gene filter: detected in >= 20 cells ----------------------------------
# counts@i holds the row (gene) of every non-zero value, so counting each row gives cells per gene
cells_per_gene <- tabulate(counts@i + 1, nbins = nrow(counts))
genes_keep <- cells_per_gene >= MIN_CELLS_PER_GENE
counts <- counts[genes_keep, ]
message(sprintf("Genes: %d in union -> %d detected in >= %d cells",
                length(all_genes), sum(genes_keep), MIN_CELLS_PER_GENE))

# ---- 4. Seurat object + QC metrics ---------------------------------------------
# Sample id = cell name minus its "_<barcode>" ending
cell_meta <- data.frame(sample_id = sub("_[ACGT]+$", "", colnames(counts)), row.names = colnames(counts))
md_cols <- c("sample_id", "gsm", "condition", "age", "sex", "region", "experiment", "chemistry")
cell_meta <- cbind(cell_meta, as.data.frame(meta[match(cell_meta$sample_id, meta$sample_id), ..md_cols][, -1]))
so <- CreateSeuratObject(counts, project = "Hammond2019", meta.data = cell_meta)
so$percent_mt   <- PercentageFeatureSet(so, pattern = "^mt-")
so$percent_ribo <- PercentageFeatureSet(so, pattern = "^Rp[sl][0-9]")

# ---- 5. Doublets (scDblFinder, run per sample = per 10x capture) ---------------
# About 5 min per sample on this laptop, so samples run in parallel (N_WORKERS at
# once) and each result is saved as it finishes (checkpoint): a re-run skips
# samples that are already done. Delete <WORK_DIR>/02_doublets/ to recompute.
N_WORKERS <- 4
dbl_dir <- file.path(WORK_DIR, "02_doublets")
dir.create(dbl_dir, showWarnings = FALSE)
samples <- unique(so$sample_id)
todo <- samples[!file.exists(file.path(dbl_dir, paste0(samples, ".csv")))]
message(sprintf("scDblFinder: %d samples done earlier, %d to run on %d workers ...",
                length(samples) - length(todo), length(todo), N_WORKERS))
if (length(todo)) {
  jobs <- lapply(setNames(todo, todo), function(s) counts[, so$sample_id == s])
  run_one <- function(m, s, dbl_dir) {
    suppressPackageStartupMessages({ library(SingleCellExperiment); library(scDblFinder) })
    set.seed(2019)
    sce <- scDblFinder(SingleCellExperiment(list(counts = m)), verbose = FALSE)
    res <- data.frame(cell = colnames(m), dbl_class = as.character(sce$scDblFinder.class),
                      dbl_score = sce$scDblFinder.score)
    write.csv(res, file.path(dbl_dir, paste0(s, ".csv")), row.names = FALSE)
    sprintf("%s: %d cells, %.1f%% doublets", s, ncol(m), 100 * mean(res$dbl_class == "doublet"))
  }
  msgs <- bpmapply(run_one, jobs, names(jobs), MoreArgs = list(dbl_dir = dbl_dir),
                   BPPARAM = SnowParam(workers = N_WORKERS, progressbar = TRUE, RNGseed = 2019))
  message(paste(msgs, collapse = "\n"))
  rm(jobs)
}
dbl <- rbindlist(lapply(file.path(dbl_dir, paste0(samples, ".csv")), fread))
dbl <- dbl[match(colnames(so), cell)]
stopifnot(!anyNA(dbl$cell))
so$dbl_class <- dbl$dbl_class
so$dbl_score <- dbl$dbl_score
rm(counts, dbl); invisible(gc())

# ---- 6. Per-sample summary ------------------------------------------------------
md <- as.data.table(so@meta.data)
qc <- md[, .(cells_after_qc = .N,
             median_genes = as.numeric(median(nFeature_RNA)),
             median_UMI = as.numeric(median(nCount_RNA)),
             median_pct_mt = round(median(percent_mt), 2),
             pct_cells_mt_gt10 = round(100 * mean(percent_mt > 10), 2),
             pct_doublets = round(100 * mean(dbl_class == "doublet"), 2)),
         by = .(sample_id, condition, sex, experiment, chemistry)]
qc <- merge(per_sample, qc, by = "sample_id")[order(condition, sample_id)]
fwrite(qc, file.path(out, "per_sample_qc.csv"))

# ---- 7. Figures --------------------------------------------------------------
md[, sample_id := factor(sample_id, levels = qc$sample_id)]
vio <- function(y, lab, log = FALSE) {
  p <- ggplot(md, aes(sample_id, .data[[y]], fill = condition)) +
    geom_violin(scale = "width", linewidth = 0.2) +
    scale_fill_manual(values = COND_COLS) + labs(x = NULL, y = lab, fill = NULL) +
    theme_classic(base_size = 9) +
    theme(axis.text.x = element_text(angle = 90, vjust = 0.5, hjust = 1, size = 6))
  if (log) p <- p + scale_y_log10()
  p
}
p_qc <- (vio("nFeature_RNA", "Genes per cell", TRUE) + geom_hline(yintercept = 650, linetype = 2)) /
        vio("nCount_RNA", "UMIs per cell", TRUE) / vio("percent_mt", "% mitochondrial UMIs") +
        plot_layout(guides = "collect")
save_fig(p_qc, out, "QC_violins_per_sample", w = 11, h = 9)

p_dbl <- ggplot(qc, aes(factor(sample_id, levels = sample_id), pct_doublets, fill = condition)) +
  geom_col() + scale_fill_manual(values = COND_COLS) +
  labs(x = NULL, y = "% cells called doublets (scDblFinder)", fill = NULL) +
  theme_classic(base_size = 9) +
  theme(axis.text.x = element_text(angle = 90, vjust = 0.5, hjust = 1, size = 6))
save_fig(p_dbl, out, "Doublet_rate_per_sample", w = 10, h = 4)

# ---- 8. Save + checks ----------------------------------------------------------
saveRDS(so, file.path(WORK_DIR, "02_merged_qc.rds"))

markers <- c("Fcrls", "P2ry12", "Cx3cr1", "Trem2", "C1qa", "Arg1", "Rrm2", "Ube2c", "Cenpa",
             "Fabp5", "Spp1", "Hmox1", "Ms4a7", "Ccl4", "Ifi27l2a", "F13a1", "H2-Aa", "Ccr2",
             "Lyve1", "Mgl2", "Ccr1", "Ms4a6c")
chk <- c(
  sprintf("Samples:                         %d", length(unique(so$sample_id))),
  sprintf("Cells in files:                  %s", format(sum(qc$cells_in_file), big.mark = ",")),
  sprintf("Cells after >=650-gene filter:   %s   (paper, after also removing non-microglia: 76,149)",
          format(ncol(so), big.mark = ",")),
  sprintf("Genes in union of files:         %s", format(length(all_genes), big.mark = ",")),
  sprintf("Genes detected in >=20 cells:    %s", format(nrow(so), big.mark = ",")),
  sprintf("Median genes / UMIs per cell:    %d / %d", as.integer(median(so$nFeature_RNA)),
          as.integer(median(so$nCount_RNA))),
  sprintf("Median %% mito:                   %.2f   (cells >10%%: %.2f%%)",
          median(so$percent_mt), 100 * mean(so$percent_mt > 10)),
  sprintf("Doublets called (not removed):   %s (%.1f%%)",
          format(sum(so$dbl_class == "doublet"), big.mark = ","), 100 * mean(so$dbl_class == "doublet")),
  sprintf("Figure marker genes present:     %d / %d %s", sum(markers %in% rownames(so)), length(markers),
          if (all(markers %in% rownames(so))) "" else paste("MISSING:", paste(setdiff(markers, rownames(so)), collapse = ", ")))
)
writeLines(chk, file.path(out, "checks.txt"))
save_session(out)
cat(chk, sep = "\n"); cat("\n")
print(qc[, .(cells = sum(cells_after_qc), median_genes = median(median_genes),
             median_pct_mt = median(median_pct_mt), pct_doublets = round(mean(pct_doublets), 1)),
         by = condition])
