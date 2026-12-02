# =============================================================================
# run_template.R -- run the Sham vs mTBI template (T1-T4) in order.
#
#   Rscript template/run_template.R template/config/<file>.yaml            all steps
#   Rscript template/run_template.R template/config/<file>.yaml T3 T4      some steps
#
# Run from the MicrogliaSingleCell project folder (renv activates there). Each step reads
# the previous step's saved object, so any step can be re-run on its own.
# =============================================================================

args <- commandArgs(trailingOnly = TRUE)
if (!length(args)) stop("Usage: Rscript template/run_template.R <config.yaml> [T1 T2 T3 T4]")
steps <- c(T1 = "T1_load_qc.R", T2 = "T2_cluster_clean.R", T3 = "T3_map_to_hammond.R", T4 = "T4_compare_groups.R")
todo <- if (length(args) > 1) args[-1] else names(steps)
bad <- setdiff(todo, names(steps)); if (length(bad)) stop("Unknown step(s): ", paste(bad, collapse = ", "))
rscript <- file.path(R.home("bin"), "Rscript")
for (s in todo) {
  message("\n===== ", s, " =====")
  st <- system2(rscript, c(file.path("template", "R", steps[[s]]), shQuote(args[1])))
  if (st != 0) stop(s, " failed (exit ", st, ")")
}
message("\nAll requested steps finished.")
