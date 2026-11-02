# =============================================================================
# Project Environment: Package Installation
# =============================================================================
# Installs missing CRAN and Bioconductor dependencies for initial environment
# setup. Run manually before project_setup.R when dependencies are missing.
# Package attachment during analyses is centralized in load_libraries.R.
# =============================================================================

# CRAN packages
cran_packages <- c(
    "UpSetR", "FactoMineR", "factoextra", "gridExtra", "ggplot2", "dplyr",
    "ggpubr", "VennDiagram", "pheatmap", "data.table", "DescTools",
    "cowplot", "RefMet", "stringr", "qs", "tidyr", "RColorBrewer",
    "patchwork", "tibble", "purrr", "ggforce", "igraph", "circlize",
    "matrixStats", "forcats", "reticulate", "readr", "rlang", "cluster"
)

# Bioconductor packages
bioc_packages <- c(
    "MOFA2", "MotrpacRatTraining6moData", "msigdbr", "fgsea", "reactome.db",
    "biomaRt", "GenomicRanges", "limma", "TissueEnrich", "FELLA",
    "gprofiler2", "AnnotationDbi", "GO.db", "GOSemSim", "org.Rn.eg.db",
    "KEGGREST", "ComplexHeatmap", "clusterProfiler",
    "MotrpacRatTrainingPhysiologyData"
)

# Install CRAN packages if not already installed
for (pkg in cran_packages) {
    if (!requireNamespace(pkg, quietly = TRUE)) {
        install.packages(pkg)
    }
}

# Install Bioconductor packages if not already installed
if (!requireNamespace("BiocManager", quietly = TRUE)) {
    install.packages("BiocManager")
}

for (pkg in bioc_packages) {
    if (!requireNamespace(pkg, quietly = TRUE)) {
        BiocManager::install(pkg)
    }
}
