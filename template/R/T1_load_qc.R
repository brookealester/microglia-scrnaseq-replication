# =============================================================================
# T1_load_qc.R -- Template step 1: load every sample, merge, QC, doublets.
#
#   Rscript template/R/T1_load_qc.R template/config/<file>.yaml
#
# Input types (config input$type):
#   cellranger  path = a Cell Ranger outs/filtered_feature_bc_matrix folder (from arc/)
#   dge_txt     path = a gene x cell text matrix like the GEO files (gene names repaired)
# Samples are merged on the union of genes (a gene missing from a sample = 0 counts).
# Filters: genes per cell, % mitochondrial reads, genes seen in >= N cells; doublets
# called per sample with scDblFinder (one 10x capture per sample) and optionally removed.
# Output: <work_dir>/T1_qc.rds; <results_dir>/T1_qc/ table + violin plots
# =============================================================================

source("template/R/_template_utils.R")
suppressPackageStartupMessages({ library(Seurat); library(SingleCellExperiment); library(scDblFinder); library(ggplot2); library(patchwork) })
cfg <- load_cfg(); Q <- cfg$qc
out <- t_out(cfg, "T1_qc")
ss  <- fread(cfg$input$sample_sheet)
stopifnot(all(c("sample_id", "path", cfg$groups$column) %in% names(ss)), !anyDuplicated(ss$sample_id))
log_t("T1: ", nrow(ss), " samples, input type ", cfg$input$type)

read_sample <- function(path) {
  if (cfg$input$type == "cellranger") {
    m <- Read10X(path)
    if (is.list(m)) m <- m[["Gene Expression"]]     # multi-modal output: keep RNA only
  } else if (cfg$input$type == "dge_txt") {
    dt <- fread(path, showProgress = FALSE)
    m <- as(as.matrix(dt[, -1]), "CsparseMatrix"); rownames(m) <- fix_gene_names(dt[[1]])
  } else stop("input$type must be 'cellranger' or 'dge_txt'")
  m[!duplicated(rownames(m)), , drop = FALSE]      # a few gene symbols appear twice; keep the first
}

mats <- list(); per <- list()
for (i in seq_len(nrow(ss))) {
  s <- ss$sample_id[i]; m <- read_sample(ss$path[i])
  colnames(m) <- paste0(s, "_", sub("-1$", "", colnames(m)))   # barcodes repeat across samples
  ng <- diff(m@p); keep <- ng >= Q$min_genes_per_cell          # genes detected per cell
  per[[s]] <- data.table(sample_id = s, cells_in_input = ncol(m), cells_min_genes = sum(keep))
  mats[[s]] <- m[, keep, drop = FALSE]
  log_t(sprintf("  %-20s %6d cells -> %6d with >= %d genes", s, ncol(m), sum(keep), Q$min_genes_per_cell))
}
# Put every sample on the full gene list (genes a sample lacks = 0), as in main step 02
genes <- sort(unique(unlist(lapply(mats, rownames))))
counts <- do.call(cbind, lapply(mats, function(m) {
  idx <- match(rownames(m), genes)
  sparseMatrix(i = idx[m@i + 1], p = m@p, x = m@x, dims = c(length(genes), ncol(m)), dimnames = list(genes, colnames(m)))
}))
rm(mats); invisible(gc())
counts <- counts[tabulate(counts@i + 1, nbins = nrow(counts)) >= Q$min_cells_per_gene, ]   # cells per gene

md <- data.frame(sample_id = sub("_[ACGT]+$", "", colnames(counts)), row.names = colnames(counts))
md <- cbind(md, as.data.frame(ss[match(md$sample_id, ss$sample_id), !"path"])[, -1, drop = FALSE])
so <- CreateSeuratObject(counts, meta.data = md)
so$percent_mt <- PercentageFeatureSet(so, pattern = "^mt-")
rm(counts)

if (!is.null(Q$max_pct_mito)) so <- subset(so, subset = percent_mt <= Q$max_pct_mito)

# Doublets per sample: two cells can only share a droplet within one 10x capture, and
# scDblFinder's simulated doublets should be made from cells of the same capture
cnt <- LayerData(so, layer = "counts")
dbl <- rbindlist(lapply(unique(so$sample_id), function(s) {
  m <- cnt[, so$sample_id == s]
  sce <- scDblFinder(SingleCellExperiment(list(counts = m)), verbose = FALSE)
  data.table(cell = colnames(m), dbl_class = as.character(sce$scDblFinder.class))
}))
so$dbl_class <- dbl$dbl_class[match(colnames(so), dbl$cell)]
rm(cnt); invisible(gc())

qc <- as.data.table(so@meta.data)[, .(cells_after_mito = .N, median_genes = as.numeric(median(nFeature_RNA)),
                                       median_UMI = as.numeric(median(nCount_RNA)), median_pct_mt = round(median(percent_mt), 2),
                                       pct_doublets = round(100 * mean(dbl_class == "doublet"), 1)), by = sample_id]
qc <- merge(rbindlist(per), qc, by = "sample_id")
if (isTRUE(Q$remove_doublets)) so <- subset(so, subset = dbl_class == "singlet")
qc <- merge(qc, as.data.table(so@meta.data)[, .(cells_final = .N), by = sample_id], by = "sample_id")
fwrite(qc, file.path(out, "qc_per_sample.csv"))

g <- cfg$groups$column
vio <- function(y, lab) ggplot(as.data.table(so@meta.data), aes(sample_id, .data[[y]], fill = .data[[g]])) +
  geom_violin(scale = "width", linewidth = 0.2) + scale_y_log10() + labs(x = NULL, y = lab, fill = NULL) +
  theme_classic(base_size = 9) + theme(axis.text.x = element_text(angle = 45, hjust = 1))
save_fig(vio("nFeature_RNA", "Genes per cell") / vio("nCount_RNA", "UMIs per cell"), out, "QC_violins", w = 8, h = 6)

saveRDS(so, t_rds(cfg, "T1_qc"))
save_session(out)
print(qc)
log_t(sprintf("T1 done: %s cells x %s genes", format(ncol(so), big.mark = ","), format(nrow(so), big.mark = ",")))
