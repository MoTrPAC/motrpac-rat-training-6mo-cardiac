# =============================================================================
# Project Configuration: Plotting and Display
# =============================================================================
# Defines shared plot labels, colour palettes, category/display orderings and
# figure settings used by the analysis and reusable plotting functions.
# =============================================================================

# -------------------------
# Global parameters
# -------------------------

# Timepoints included in the study
timepoints <- c("1w", "2w", "4w", "8w")

# Color palette for raw omics categories
PARAM.OMIC_COLOR_CODE <- c(
  Transcriptomic   = "#D73027",
  ATAC_seq         = "pink2",
  RRBS             = "#FC8D59",
  Proteomic        = "#7570B3",
  Acetylation      = "#1F78B4",
  Phosphorylation  = "#A6CEE3",
  Ubiquitination   = "#08306B",
  Metabolites      = "#66A61E"
)

# Mapping for consistent naming across figures and tables
PARAM.OMIC_NAME <- c(
  Transcriptomic   = "Transcripts",
  ATAC_seq         = "Chromatin peaks",
  RRBS             = "Methylation sites",
  Proteomic        = "Proteins",
  Acetylation      = "Acetylation sites",
  Phosphorylation  = "Phosphosites",
  Ubiquitination   = "Ubiquitination sites",
  Metabolites      = "Metabolites"
)

# Standardized order for displaying omics in plots
PARAM.OMIC_ORDER <- c("Transcripts","Methylation sites","Chromatin peaks",
                "Proteins","Acetylation sites","Phosphosites",
                "Ubiquitination sites","Metabolites")

# Final color mapping using renamed omics labels
PARAM.OMIC_COLOR <- setNames(PARAM.OMIC_COLOR_CODE, PARAM.OMIC_NAME[names(PARAM.OMIC_COLOR_CODE)])

# Heatmap and aesthetic colors
PARAM.HEATMAP_MAX_COLOR_CODE <- '#8C1515'

# Biological row blocks shared by the supplementary remodeling heatmaps.
# The shared multi-tissue helper supplies the standard blue-white-red FC scale.
PARAM.REMODELING_HEATMAP_BLOCK_COLORS <- c(
  "Complement" = "#528C8A",
  "Contact / kinin system" = "#8B78A8",
  "Coagulation / fibrinolysis" = "#B49458",
  "Plasma protease regulators" = "#777777",
  "Chaperone/proteostasis" = "#4E79A7",
  "Mitochondrial/redox defense" = "#6B8E4E",
  "Cytoprotective/electrophile defense" = "#B56C50",
  "Immune/stress transcriptional remodeling" = "#528C8A"
)

# Compartments of the curated cardiac PTM candidates (the multi-omics/cross-tissue callers).
PARAM.CARDIAC_PTM_COMPARTMENT_COLORS <- c(
  "Costamere" = "#BEBADA",
  "Sarcomere" = "#80B1D3",
  "Intercalated disc" = "#8DD3C7",
  "Excitation / Ca2+" = "#FDB462"
)

# Sex-specific colors
PARAM.FEMALE_COLOR <- '#E377C2'
PARAM.MALE_COLOR  <- '#1F78B4'
PARAM.SEX_SHARED_COLOR  <- '#7F7F7F'

# Timepoint colors, ordered from sedentary to late training
PARAM.TIMEPOINT_COLOR <- c(
  SED = "#F7FCF5",
  `1w` = "#E5F5E0",
  `2w` = "#98BA9E",
  `4w` = "#4C7F5C",
  `8w` = "#00441B"
)

# --------------------------
# Multi-omic plotting options
# --------------------------

# Factor colors
PARAM.FACTOR_COLORS <- c(
  "Factor1" = "#E69F00",
  "Factor2" = "#56B4E9",
  "Factor3" = "#009E73",
  "Factor4" = "#F0E442",
  "Factor5" = "#0072B2",
  "Factor6" = "#D55E00",
  "Factor7" = "#CC79A7"
)

# Display settings shared by curated MOFA enrichment summaries and category maps.
# These orders apply to enrichment panels, independently of the sex-specific
# sample-loading trajectory labels in the selection block beside the caller.
PARAM.MOFA_ENRICHMENT_CATEGORY_ORDER <- c(
  "Immune / coagulation", "Mitochondrial energy", "Lipid / fuel metabolism",
  "Cardiac structure / function", "Cardiomyopathy",
  "Translation / protein turnover"
)
PARAM.MOFA_ENRICHMENT_KINETIC_CLASS_ORDER <- c(
  "Sustained / progressive", "Early / transient", "Delayed / sex-shifted"
)
PARAM.MOFA_ENRICHMENT_FACTOR_ORDER <- c(
  "Factor2", "Factor3", "Factor1", "Factor4", "Factor5", "Factor6", "Factor7"
)
PARAM.MOFA_ENRICHMENT_CATEGORY_COLORS <- c(
  "Immune / coagulation" = "#ac6731",
  "Mitochondrial energy" = "#2166AC",
  "Lipid / fuel metabolism" = "#4DAF4A",
  "Cardiac structure / function" = "#984EA3",
  "Cardiomyopathy" = "#B2182B",
  "Translation / protein turnover" = "#E69F00"
)

# Function-block colours for the curated metabolism-regulatory PTM heatmap.
PARAM.METABOLISM_PTM_FUNCTION_COLORS <- c(
  "Lipid handling / FA entry" = "#7B3294",
  "PDH gate" = "#008837",
  "Mitochondrial FAO" = "#D95F02",
  "TCA cycle" = "#1B9E77",
  "ETC / OXPHOS" = "#386CB0"
)

# Covariable display labels and order shared by sample-level association and trend plots.
# Order uses the display names after applying the rename map.
PARAM.MOFA_COVARIABLE_RENAME_MAP <- c("Body_mass" = "Body mass", "%fat" = "% fat")
PARAM.MOFA_COVARIABLE_ORDER <- c(
  "VO2max", "Body mass", "% fat", "Glucose", "Ketones", "Lactate",
  "Leptin", "Corticosterone", "Insulin", "NEFA"
)

# --------------------------
# Cross-tissue comparison options
# --------------------------

# Tissue-specific colors used across cross-tissue plots
PARAM.TISSUE_COLORS <- c(
  "HEART" = "#C51B1D",
  "SKMGN" = "#2C7FB8",
  "SKMVL" = "#41AB5D",
  "LIVER" = "#7B3294",
  "BLOOD" = "#E08214",
  "WATSC" = "#B8A500"
)

# Peripheral trajectory fits: sign of the fitted response and individual QC lines.
# Keep these meanings separate from omic identities and CVD direction labels.
PARAM.CROSS_TISSUE_TRAJECTORY_QC_COLORS <- c(
  positive = "#D73027",
  negative = "#2166AC",
  feature = "#777777"
)

# Relationship to the original cardiac factor/trend in the trajectory alluvial plot.
PARAM.CROSS_TISSUE_TRAJECTORY_RELATIONSHIP_COLORS <- c(
  "Conserved" = "#238443",
  "Different trend" = "#D89000",
  "Opposed" = "#7B3294"
)

# Display order for the single-tissue cardiac-program category summary.
# Category assignment rules are applied by the category-outcome helper.
PARAM.CROSS_TISSUE_CARDIAC_CATEGORY_ORDER <- c(
  "Cardiac structure/function", "Cardiomyopathy", "Mitochondrial energy",
  "Lipid/fuel metabolism", "Translation/protein turnover", "Immune/coagulation"
)
PARAM.CROSS_TISSUE_CARDIAC_EVIDENCE_LABELS <- c(
  PARAM.OMIC_NAME[c("Transcriptomic", "Proteomic", "Metabolites")],
  PTM = "PTM"
)

# Direction colors used in CVD comparison plots
PARAM.CVD_DIRECTION_COLORS <- c(
  "Same as CVD" = "#B2182B",
  "Opposite to CVD" = "#2166AC"
)

# Preserve the curated metabolic CVD-focus heatmap's function and direction strips.
PARAM.METABOLISM_CVD_FUNCTION_COLORS <- c(
  "Lipoprotein-associated lipid handling" = "#9E9AC8",
  "Glucose/glycogen and intermediary metabolism" = "#A1D99B",
  "Lipid mobilization and fatty-acid processing" = "#FDD0A2",
  "Mitochondrial oxidative adaptation" = "#9ECAE1"
)
PARAM.METABOLISM_CVD_PATTERN_COLORS <- c(
  "Opposed" = unname(PARAM.CVD_DIRECTION_COLORS["Opposite to CVD"]),
  "Mixed" = "grey55",
  "Similar" = unname(PARAM.CVD_DIRECTION_COLORS["Same as CVD"])
)

# Shared direction legend for compact disease-protein / disease-RNA strips.
PARAM.REMODELING_CARDIAC_DISEASE_ANNOTATION_COLORS <- c(
  "Similar" = unname(PARAM.CVD_DIRECTION_COLORS["Same as CVD"]),
  "Opposed" = unname(PARAM.CVD_DIRECTION_COLORS["Opposite to CVD"]),
  "Mixed" = "#8064A2",
  "No overlap" = "#F2F2F2",
  "Unclassified" = "#BDBDBD"
)
