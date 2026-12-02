# =============================================================================
# _template_utils.R  -- shared code for the Sham vs mTBI template (T1-T4).
# Every T script: source("template/R/_template_utils.R"); cfg <- load_cfg()
# Run from the MicrogliaSingleCell project folder.
# =============================================================================

source("scripts/_helpers.R")   # VT colors, save_fig(), fix_gene_names(), save_session()
suppressPackageStartupMessages({ library(data.table); library(Matrix); library(yaml) })

# Config path: first command-line argument, or CONFIG_FILE set in an R session
load_cfg <- function() {
  a <- commandArgs(trailingOnly = TRUE)
  path <- if (length(a)) a[1] else if (exists("CONFIG_FILE", envir = globalenv())) get("CONFIG_FILE", envir = globalenv()) else
    stop("Give the config file: Rscript template/R/T1_load_qc.R template/config/<file>.yaml", call. = FALSE)
  cfg <- yaml::read_yaml(path)
  cfg$config_path <- path
  # "WORK_DIR/..." in the config means the project's work folder (scripts/_helpers.R)
  sub_wd <- function(p) if (is.character(p)) sub("^WORK_DIR", WORK_DIR, p) else p
  cfg$work_dir <- sub_wd(cfg$work_dir); cfg$reference$rds <- sub_wd(cfg$reference$rds)
  dir.create(cfg$results_dir, recursive = TRUE, showWarnings = FALSE)
  dir.create(cfg$work_dir, recursive = TRUE, showWarnings = FALSE)
  set.seed(cfg$seed)
  cfg
}

# Results folder for one template step, with pdf/ and png/ subfolders
t_out <- function(cfg, step) {
  d <- file.path(cfg$results_dir, step)
  for (s in c("", "pdf", "png")) dir.create(file.path(d, s), recursive = TRUE, showWarnings = FALSE)
  d
}
t_rds <- function(cfg, name) file.path(cfg$work_dir, paste0(name, ".rds"))
log_t <- function(...) message(format(Sys.time(), "[%H:%M:%S] "), ...)

# Technical genes left out of the variable genes (same list as main step 04)
TECH_REGEX <- c(sex = "^(Xist|Tsix|Ddx3y|Eif2s3y|Kdm5d|Uty)$",
                predicted_genes = "^Gm[0-9]+$|^AY036118$",
                pseudogenes = "-ps[0-9]*$",
                ribosomal = "^Rp[sl][0-9]+[a-z]?([0-9]+)?$|^Uba52$",
                mitochondrial = "^mt-",
                stress = "^(Fos|Fosb|Jun|Junb|Egr1|Egr2|Egr3|Ier2|Ier3|Dusp1|Hspa1a|Hspa1b|Hsp90aa1|Hspa8|Nr4a1|Zfp36|Btg2|Klf2|Klf4)$")

# Cell-type marker sets for contaminant detection (same as main step 03)
MARKERS <- list(
  Microglia   = c("P2ry12", "Tmem119", "Fcrls", "Sall1", "Siglech", "Hexb"),
  MonoMac     = c("F13a1", "Mrc1", "Lyve1", "Pf4", "Cd163", "Mgl2", "Ms4a7", "Ccr2", "H2-Aa"),
  Neuron      = c("Tubb3", "Meg3", "Dcx", "Stmn2", "Snap25", "Sox11"),
  Astrocyte   = c("Gfap", "Aqp4", "Slc1a3", "Aldh1l1"),
  Oligo_OPC   = c("Olig1", "Olig2", "Pdgfra", "Plp1", "Mbp", "Mog"),
  Endothelial = c("Cldn5", "Flt1", "Pecam1", "Slco1a4"),
  Mural       = c("Vtn", "Pdgfrb", "Rgs5", "Kcnj8"),
  Neutrophil  = c("S100a8", "S100a9", "Ngp", "Camp", "Ly6g"),
  T_NK        = c("Cd3e", "Cd3g", "Nkg7", "Gzma"),
  B_cell      = c("Cd79a", "Cd79b", "Ms4a1"),
  Erythroid   = c("Hba-a1", "Hba-a2", "Hbb-bs", "Hbb-bt"),
  ChoroidEpend = c("Ttr", "Foxj1", "Kl")
)

# Normalise, pick variable genes (optionally without technical genes), PCA, cluster, UMAP
cluster_cells <- function(so, cfg) {
  C <- cfg$clustering
  so <- Seurat::NormalizeData(so, verbose = FALSE)
  # Rank 1,000 extra genes so there are still n_hvg left after technical genes are dropped
  so <- Seurat::FindVariableFeatures(so, nfeatures = C$n_hvg + 1000, verbose = FALSE)
  hv <- Seurat::VariableFeatures(so)
  if (isTRUE(C$exclude_technical_genes)) hv <- hv[!Reduce(`|`, lapply(TECH_REGEX, grepl, x = hv))]
  Seurat::VariableFeatures(so) <- head(hv, C$n_hvg)
  so <- Seurat::ScaleData(so, features = Seurat::VariableFeatures(so), verbose = FALSE)   # variable genes only, saves memory
  so <- Seurat::RunPCA(so, npcs = C$n_pcs, verbose = FALSE)
  so <- Seurat::FindNeighbors(so, dims = 1:C$n_pcs, verbose = FALSE)
  so <- Seurat::FindClusters(so, resolution = C$resolution, random.seed = cfg$seed, verbose = FALSE)
  Seurat::RunUMAP(so, dims = 1:C$n_pcs, seed.use = cfg$seed, verbose = FALSE)
}
