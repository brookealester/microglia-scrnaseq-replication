# =============================================================================
# 00_setup_environment.R
# Builds the project's R environment with renv and records exact versions.
#
#   First time / new computer:   Rscript scripts/00_setup_environment.R
#   Rebuild the SAME versions:   in R, from the project folder: renv::restore()
#
# The version record is renv.lock (in the project folder). The package library
# itself can live outside the project (set RENV_PATHS_LIBRARY_ROOT in .Renviron).
# =============================================================================

if (!requireNamespace("renv", quietly = TRUE)) install.packages("renv")
options(repos = c(CRAN = "https://cloud.r-project.org"))
renv::settings$bioconductor.version("3.23")   # Bioconductor release for R 4.6

pkgs <- c(
  # --- single-cell core ---
  "Seurat",            # normalization, PCA, clustering, tSNE, markers
  "harmony",           # batch / replicate correction (stands in for removing batch ICs)
  "bioc::scDblFinder", # doublet detection
  "bioc::SingleCellExperiment",
  "bioc::glmGamPoi",   # fast GLM fitting (used by SCTransform)
  # --- statistics for Sham vs mTBI (your own data) ---
  "bioc::DESeq2",      # pseudobulk differential expression
  "bioc::speckle",     # propeller: per-mouse cell-type proportion tests
  "bioc::limma",
  # --- data handling + figures ---
  "data.table", "R.utils", "Matrix",
  "ggplot2", "patchwork", "RColorBrewer", "pheatmap", "ggrepel",
  "rmarkdown", "knitr"
)

renv::install(pkgs, prompt = FALSE)

# Stop if anything failed to install (renv rolls back silently instead of erroring)
missing <- sub("^bioc::", "", pkgs)[!vapply(sub("^bioc::", "", pkgs), requireNamespace,
                                            logical(1), quietly = TRUE)]
if (length(missing)) stop("Not installed: ", paste(missing, collapse = ", "))

# Record exactly what is installed (all dependencies included) in renv.lock
renv::snapshot(type = "all", prompt = FALSE)

# Human-readable version table, for the README / methods section
ip  <- installed.packages(lib.loc = renv::paths$library())
key <- c("Seurat", "SeuratObject", "harmony", "scDblFinder", "SingleCellExperiment",
         "glmGamPoi", "DESeq2", "speckle", "limma", "data.table", "Matrix",
         "ggplot2", "patchwork", "RColorBrewer", "pheatmap", "renv")
v <- data.frame(package = key, version = ip[match(key, ip[, "Package"]), "Version"])
v <- rbind(data.frame(package = "R", version = paste(R.version$major, R.version$minor, sep = ".")), v)
dir.create("results/00_environment", recursive = TRUE, showWarnings = FALSE)
write.csv(v, "results/00_environment/key_package_versions.csv", row.names = FALSE)
writeLines(capture.output(sessionInfo()), "results/00_environment/sessionInfo.txt")
print(v, row.names = FALSE)
