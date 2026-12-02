# =============================================================================
# 01_download_geo.R
# Step 01: download Hammond et al. 2019 (GSE121654) count matrices and build the
#          sample metadata table from GEO's own sample annotations.
#
# Input : GEO SOFT file (sample annotations) + per-sample .dge.txt.gz files
# Output: data/raw_geo/*.dge.txt.gz           (47 files; 41 are used for Fig 1)
#         data/sample_metadata.csv            (one row per sample)
#         results/01_download/sample_summary.csv, checks.txt, sessionInfo.txt
#
# Run from the project folder:  Rscript scripts/01_download_geo.R
# =============================================================================

suppressPackageStartupMessages(library(data.table))

raw_dir <- "data/raw_geo"
out_dir <- "results/01_download"
dir.create(raw_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
options(timeout = 600)

# ---- 1. Sample annotations from GEO's SOFT file ------------------------------
soft <- file.path(raw_dir, "GSE121654_family.soft.gz")
if (!file.exists(soft)) download.file(
  "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE121nnn/GSE121654/soft/GSE121654_family.soft.gz",
  soft, mode = "wb")

# The SOFT file lists the samples one after another. Each one starts with a
# "^SAMPLE = GSM..." line followed by "!Sample_..." lines. Characteristics are
# "key: value" pairs (e.g. "age: P100"), which become columns.
lines <- readLines(gzfile(soft))
recs  <- list(); cur <- NULL
for (ln in lines) {
  if (startsWith(ln, "^SAMPLE")) {
    if (!is.null(cur)) recs[[length(recs) + 1]] <- cur
    cur <- list(gsm = sub("^\\^SAMPLE = ", "", ln))
  } else if (!is.null(cur)) {
    if (startsWith(ln, "!Sample_title"))
      cur$title <- sub("^!Sample_title = ", "", ln)
    if (startsWith(ln, "!Sample_characteristics_ch1")) {
      kv <- sub("^!Sample_characteristics_ch1 = ", "", ln)
      cur[[tolower(trimws(sub(":.*", "", kv)))]] <- trimws(sub("^[^:]*:", "", kv))
    }
    if (startsWith(ln, "!Sample_supplementary_file_1"))   # GEO gives ftp:// links; the same path works over https
      cur$url <- sub("^ftp://", "https://", sub("^!Sample_supplementary_file_1 = ", "", ln))
  }
}
recs[[length(recs) + 1]] <- cur                       # last sample has no following ^SAMPLE line
meta <- rbindlist(recs, fill = TRUE)
setnames(meta, c("brain region"), c("region"))

# ---- 2. Derived columns --------------------------------------------------------
meta[, sample_no := seq_len(.N)]                       # GEO order = "Samples 1-47"
meta[, file  := basename(url)]
meta[, sample_id := sub("^GSM[0-9]+_(.*)\\.dge\\.txt\\.gz$", "\\1", file)]
meta[, sex := tolower(sex)]

# 10x chemistry, from GEO data-processing notes:
#   samples 1-16 : R1 98 bp cDNA, R2 14 bp barcode, R3 10 bp UMI  -> v1
#   samples 17-47: R1 26 bp (16 bp barcode + 10 bp UMI), R2 98 bp -> v2
meta[, chemistry := fifelse(sample_no <= 16, "10x_v1", "10x_v2")]

# Condition labels in the order the paper plots them (Fig 2C inset)
meta[, condition := fcase(
  grepl("percoll", title, ignore.case = TRUE), "P5_percoll_test",
  grepl("LPC", title),                         "LPC WM",
  grepl("saline", title),                      "Saline WM",
  grepl("control WB", title),                  "Control WB",
  age == "E14.5",                              "E14.5",
  age %in% c("P4", "P5"),                      "P4/P5",
  default = age)]
cond_levels <- c("E14.5", "P4/P5", "P30", "P100", "P540",
                 "Control WB", "Saline WM", "LPC WM", "P5_percoll_test")
meta[, condition := factor(condition, levels = cond_levels)]

# Experiment = which sequencing experiment the sample came from (possible batch)
meta[, experiment := fcase(
  condition == "P5_percoll_test",                         "Percoll_test",
  condition %in% c("Control WB", "Saline WM", "LPC WM"),  "Injury",
  chemistry == "10x_v1",                                  "Development_v1",
  default =                                               "Juvenile_Adult_Aged")]

# Figure 1 uses 41 animals: everything except the P5 Percoll comparison
meta[, in_fig1 := condition != "P5_percoll_test"]

# ---- 3. Download count matrices ------------------------------------------------
for (i in seq_len(nrow(meta))) {
  dest <- file.path(raw_dir, meta$file[i])
  if (file.exists(dest) && file.size(dest) > 0) next  # already downloaded; lets a re-run resume
  message("Downloading ", meta$file[i])
  download.file(meta$url[i], dest, mode = "wb", quiet = TRUE)
}
meta[, file_MB := round(file.size(file.path(raw_dir, file)) / 1e6, 2)]

# ---- 4. Quick look inside each file (genes x cells, total UMIs) ---------------
message("Reading each file to record its dimensions ...")
dims <- rbindlist(lapply(meta$file, function(f) {
  m <- fread(file.path(raw_dir, f), showProgress = FALSE)
  counts <- as.matrix(m[, -1])
  data.table(file = f, n_genes_in_file = nrow(m), n_cells_in_file = ncol(m) - 1,
             total_UMI = sum(counts),
             median_genes_per_cell = median(colSums(counts > 0)),
             cells_ge650_genes = sum(colSums(counts > 0) >= 650))
}))
meta <- merge(meta, dims, by = "file", sort = FALSE)
setorder(meta, sample_no)

# ---- 5. Save -----------------------------------------------------------------
keep <- c("sample_no", "gsm", "sample_id", "title", "age", "sex", "region", "treatment",
          "condition", "experiment", "chemistry", "in_fig1", "file", "file_MB",
          "n_genes_in_file", "n_cells_in_file", "total_UMI",
          "median_genes_per_cell", "cells_ge650_genes", "url")
fwrite(meta[, ..keep], "data/sample_metadata.csv")

summ <- meta[, .(n_samples = .N, male = sum(sex == "male"), female = sum(sex == "female"),
                 cells = sum(n_cells_in_file), cells_ge650 = sum(cells_ge650_genes)),
             by = .(condition, experiment, chemistry, in_fig1)][order(condition)]
fwrite(summ, file.path(out_dir, "sample_summary.csv"))

f1 <- meta[in_fig1 == TRUE]
chk <- c(
  sprintf("Samples on GEO:                  %d", nrow(meta)),
  sprintf("Samples in Fig 1 set:            %d   (paper: 41 mice)", nrow(f1)),
  sprintf("  males / females:               %d / %d   (paper: 29 / 12)",
          sum(f1$sex == "male"), sum(f1$sex == "female")),
  sprintf("  cells in files (before QC):    %s", format(sum(f1$n_cells_in_file), big.mark = ",")),
  sprintf("  cells with >=650 genes:        %s   (paper after all QC + removal of other cell types: 76,149)",
          format(sum(f1$cells_ge650_genes), big.mark = ",")),
  sprintf("  genes per file (min-max):      %d - %d", min(f1$n_genes_in_file), max(f1$n_genes_in_file))
)
writeLines(chk, file.path(out_dir, "checks.txt"))
writeLines(capture.output(sessionInfo()), file.path(out_dir, "sessionInfo.txt"))
cat(chk, sep = "\n"); cat("\n"); print(summ)
