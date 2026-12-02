# =============================================================================
# _helpers.R  -- shared settings for every step (source() it at the top)
# =============================================================================

# ---- Paths -------------------------------------------------------------------
# Large intermediate objects (Seurat .rds, up to ~1 GB) are kept outside the project folder.
# Default: a folder next to the project. Set MICROGLIA_WORK_DIR (e.g. in .Renviron) to use
# another location, such as one outside a cloud-synced folder.
WORK_DIR <- Sys.getenv("MICROGLIA_WORK_DIR", "../MicrogliaSingleCell_work")
dir.create(WORK_DIR, showWarnings = FALSE, recursive = TRUE)
RAW_DIR  <- "data/raw_geo"
META_CSV <- "data/sample_metadata.csv"

step_dir <- function(step) {
  d <- file.path("results", step)
  for (s in c("", "pdf", "png")) dir.create(file.path(d, s), recursive = TRUE, showWarnings = FALSE)
  d
}

# ---- Virginia Tech colors ------------------------------------------------------
VT <- c(maroon = "#861F41", orange = "#E5751F", stone = "#75787B", purple = "#642667",
        pink = "#CE0058", yellow = "#F7EA48", teal = "#508590", turquoise = "#2CD5C4",
        grey = "#D7D2CB", smoke = "#E5E1E6")

COND_LEVELS <- c("E14.5", "P4/P5", "P30", "P100", "P540", "Control WB", "Saline WM", "LPC WM")
COND_COLS <- setNames(c(VT["purple"], VT["pink"], VT["orange"], VT["maroon"], VT["stone"],
                        VT["teal"], VT["turquoise"], "#4D0F24"), COND_LEVELS)

# ---- Figures: always PDF + 300-dpi PNG -----------------------------------------
save_fig <- function(p, dir, name, w = 7, h = 5) {
  ggplot2::ggsave(file.path(dir, "pdf", paste0(name, ".pdf")), p, width = w, height = h)
  ggplot2::ggsave(file.path(dir, "png", paste0(name, ".png")), p, width = w, height = h, dpi = 300)
}

# ---- Undo R's make.names() damage to gene symbols in the GEO files -------------
#   X0610007P14Rik -> 0610007P14Rik ; H2.Aa -> H2-Aa ; mt.Co1 -> mt-Co1
#   RP23.106P7.5 -> RP23-106P7.5 ; H2.M10.4 -> H2-M10.4 (only the first dot was a hyphen)
#   AC125149.1, CAAA01147332.1 unchanged (clone IDs really contain a dot)
#   Gt.ROSA.26Sor -> Gt(ROSA)26Sor
fix_gene_names <- function(g) {
  g <- sub("^X(?=[0-9])", "", g, perl = TRUE)
  clone      <- grepl("^([A-Z]{2}[0-9]+|CAAA[0-9]+)\\.[0-9]+$", g)
  first_only <- grepl("^(RP2[34]|H2)\\.", g) & grepl("\\..*\\.", g)
  out <- g
  out[first_only] <- sub("\\.", "-", g[first_only])
  rest <- !clone & !first_only
  out[rest] <- gsub("\\.", "-", g[rest])
  out[g == "Gt.ROSA.26Sor"] <- "Gt(ROSA)26Sor"
  out
}

save_session <- function(dir) writeLines(capture.output(sessionInfo()), file.path(dir, "sessionInfo.txt"))
