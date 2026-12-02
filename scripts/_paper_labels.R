# =============================================================================
# _paper_labels.R  -- our round-2 clusters (step 04) -> the paper's cluster names
# Source it after _helpers.R. Used by steps 06 and 07.
#
# From the step 05 marker review (README "Steps 04-05, final"). Cluster numbers
# change whenever step 04 is re-run, so update this file after re-running 04/05.
# =============================================================================

PAPER_LABEL <- c("0" = "7 (adult)", "3" = "7 (adult)", "1" = "7 (P4/P5)",
                 "4" = "2a", "6" = "2b", "9" = "2b", "12" = "2c",
                 "7" = "4", "11" = "8", "8" = "9", "2" = "3/5",
                 "5" = "aged IFN-low", "10" = "batch (1 mouse)",
                 "13" = "Mono/Mac", "14" = "Mono/Mac")

# Colors chosen to resemble Fig 1B (2a-c pinks, 3/5 green, 4 navy, 8 orange, 9 red, 7 greys, Mono/Mac black)
LABEL_COLS <- c("7 (adult)" = "#BDBDBD", "7 (P4/P5)" = "#8C8C8C", "2a" = "#F7B6E4", "2b" = "#E58AD8",
                "2c" = "#C564C9", "3/5" = "#2E9E4F", "4" = "#1B2A8C", "8" = "#F5A623", "9" = "#E3221C",
                "aged IFN-low" = "#7FC8E8", "batch (1 mouse)" = "#E6E1D6", "Mono/Mac" = "black")

# Clusters left out of biological comparisons (proportions, Fig 1D)
TECHNICAL_LABELS <- c("batch (1 mouse)")

check_labels <- function(clusters) {
  miss <- setdiff(as.character(clusters), names(PAPER_LABEL))
  if (length(miss)) stop("PAPER_LABEL has no entry for cluster(s): ", paste(miss, collapse = ", "),
                         " - update scripts/_paper_labels.R after re-running step 04/05", call. = FALSE)
}
