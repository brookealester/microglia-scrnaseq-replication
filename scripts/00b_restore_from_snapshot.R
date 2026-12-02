# =============================================================================
# 00b_restore_from_snapshot.R
# Rebuild the exact package versions in renv.lock on a new Windows computer
# without Rtools.
#
# Why: CRAN only keeps Windows binaries of the newest version of each package.
# Once a package in renv.lock has been updated on CRAN, renv::restore() tries to
# compile the old version from source, which fails without Rtools. Posit Package
# Manager keeps dated snapshots with Windows binaries, so pointing renv at the
# snapshot from the lockfile's date installs the same versions as binaries.
#
# Run from the project folder:
#   "C:/Program Files/R/R-4.6.1/bin/Rscript.exe" scripts/00b_restore_from_snapshot.R
# =============================================================================

SNAPSHOT <- "2026-11-10"   # date renv.lock was written (step 00)
ppm <- paste0("https://packagemanager.posit.co/cran/", SNAPSHOT)

options(renv.config.repos.override = ppm, repos = c(CRAN = ppm))
renv::restore(prompt = FALSE)

cat("RESTORE DONE\n")
for (p in c("Seurat", "SeuratObject", "harmony", "scDblFinder", "DESeq2", "speckle")) {
  cat(sprintf("%-14s %s\n", p, as.character(packageVersion(p))))
}
