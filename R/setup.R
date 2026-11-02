# =============================================================================
# Project Environment: Package Loading
# =============================================================================
# Checks the required packages and attaches them quietly from grouped lists.
# This is the central package-loading script, sourced once by R/setup.R.
# Missing packages are reported; installation is handled separately.
# =============================================================================

#' Check and Quietly Attach Required Packages
#' @description Checks package availability, reports all missing dependencies,
#'   then attaches the supplied packages while suppressing startup messages.
#' @param pkgs Character vector of package names to check and attach in order.
#' @return Invisibly, the list returned by attaching the packages.
quiet_library <- function(pkgs) {
  # Check all dependencies before attaching packages in the requested order.

  missing <- pkgs[!vapply(pkgs, requireNamespace, logical(1), quietly = TRUE)]
  if (length(missing) > 0) {
    stop(
      "Missing packages:\n  - ",
      paste(missing, collapse = "\n  - "),
      call. = FALSE
    )
  }
  suppressPackageStartupMessages(
    invisible(lapply(pkgs, library, character.only = TRUE))
  )
}

# -------------------------
# Core data manipulation
# -------------------------
pkgs_core <- c(
  "dplyr", "tidyr", "tibble", "purrr", "stringr",
  "forcats", "data.table", "readr", "qs",
  "reticulate",
  "reshape2"
)

# -------------------------
# Plotting & Figure Layout
# -------------------------
pkgs_plots <- c(
  "ggplot2", "ggpubr", "ggforce", "patchwork",
  "cowplot", "gridExtra", "RColorBrewer", "scales",
  "ggraph", "tidygraph", "ggridges","ggrepel",
  "viridis", "ggalluvial", "ggnewscale"
)

# -------------------------
# Heatmaps & Complex Graphics
# -------------------------
pkgs_heatmaps <- c(
  "pheatmap", "ComplexHeatmap", "circlize", "grid", "igraph", "dendextend"
)

# -------------------------
# Set Visualization (UpSet/Venn)
# -------------------------
pkgs_sets <- c(
  "UpSetR", "VennDiagram"
)

# -------------------------
# Statistics & Misc Utilities
# -------------------------
pkgs_stats_utils <- c(
  "limma", "DescTools", "matrixStats", "FactoMineR", "factoextra", "cluster"
)

# -------------------------
# Multi-omics / MOFA
# -------------------------
pkgs_mofa <- c(
  "MOFA2"
)

# -------------------------
# Enrichment / Pathways / Gene Sets
# -------------------------
pkgs_enrichment <- c(
  "msigdbr", "fgsea", "clusterProfiler",
  "gprofiler2", "FELLA", "TissueEnrich", "KEGGREST", "RefMet"
)

# -------------------------
# Annotation / Ontology
# -------------------------
pkgs_annotation <- c(
  "biomaRt", "AnnotationDbi", "GO.db", "GOSemSim",
  "org.Rn.eg.db", "GenomicRanges", "reactome.db"
)

# -------------------------
# MoTrPAC Packages
# -------------------------
pkgs_motrpac <- c(
  "MotrpacRatTraining6moData",
  "MotrpacRatTrainingPhysiologyData"
)

# Load all packages
quiet_library(c(
  pkgs_core, pkgs_plots, pkgs_heatmaps, pkgs_sets, pkgs_stats_utils, pkgs_mofa, pkgs_enrichment,
  pkgs_annotation,
  pkgs_motrpac
))


# Resolve this script without changing the caller's working directory.
.setup_files <- Filter(Negate(is.null), lapply(sys.frames(), function(frame) frame$ofile))
.setup_root <- dirname(dirname(normalizePath(tail(.setup_files, 1)[[1]], mustWork = TRUE)))
.setup_sources <- c(
  "config/paths.R", "config/display.R", "config/analysis.R",
  "R/data_helpers.R", "R/plotting.R", "R/single_omics.R", "R/single_omics_enrichment.R",
  "R/mofa_model.R", "R/mofa_samples.R", "R/mofa_features.R", "R/mofa_enrichment.R",
  "R/feature_heatmaps.R", "R/metabolic_figures.R", "R/cardiac_genetics.R",
  "R/cross_tissue_descriptions.R", "R/cross_tissue_alignment.R", "R/cross_tissue_pathways.R",
  "R/cardiac_atlas.R",
  NULL
)
for (.setup_source in .setup_sources) source(file.path(.setup_root, .setup_source), local = FALSE)
rm(.setup_files, .setup_root, .setup_sources, .setup_source)
