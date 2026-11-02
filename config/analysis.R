# =============================================================================
# Project Configuration: Analysis Options
# =============================================================================
# Defines analysis thresholds, rerun/reuse switches, model-training settings
# and selection options shared by the analysis pipelines.
# =============================================================================

# --------------------------
# Single-omic related options
# --------------------------

# Require and reuse saved enrichment, joint clustering and metabolomic category files.
# Missing caches stop this stage. Set FALSE only for an intentional recomputation.
PARAM.SINGLE_OMICS_REUSE_RESULTS <- TRUE
PARAM.SINGLE_OMICS_ALPHA <- 0.05
PARAM.SINGLE_OMICS_MIN_CLUSTER_SIZE <- 10L
PARAM.SINGLE_OMICS_PHYSIOLOGY_AGE <- "6M"
PARAM.SINGLE_OMICS_PHYSIOLOGY_TIMEPOINTS <- c("SED", "1W", "2W", "4W", "8W")
PARAM.SINGLE_OMICS_METABOLITE_P_CUT <- 0.01
PARAM.SINGLE_OMICS_METABOLITE_MIN_INPUT <- 3L
PARAM.SINGLE_OMICS_FELLA_METHODS <- "diffusion"
PARAM.SINGLE_OMICS_METABOLITE_CLUSTER_DISTANCE <- 0.5

# Data preparation options
PARAM.CREATE_INPUT_FILES_OBJECTS <- FALSE

# --------------------------
# Multi-omic related options
# --------------------------

# Rebuild inputs and rerun both fitting stages after changing input filtering.
# Changing K or training settings also requires the corresponding rerun flag.
PARAM.MULTI_OMICS_MODEL_K_GRID <- 2:15
PARAM.MULTI_OMICS_MODEL_SEEDS <- 1:10
PARAM.MULTI_OMICS_MODEL_FINAL_SEED <- 123L

# Model-related options
PARAM.MULTI_OMICS_MODEL_MAKE_INPUT <- FALSE
PARAM.MULTI_OMICS_MODEL_RERUN_BATCH <- FALSE
PARAM.MULTI_OMICS_MODEL_RERUN_MODEL <- FALSE
PARAM.MULTI_OMICS_MODEL_k_FACTORS <- 7

# Sample-level trajectory clustering and physiological association methods.
PARAM.MOFA_SAMPLE_TREND_CORRELATION_METHOD <- "pearson"
PARAM.MOFA_SAMPLE_TREND_CORRELATION_CUTOFF <- 0.7
PARAM.MOFA_SAMPLE_TREND_USE_ABS_CORRELATION <- TRUE
PARAM.MOFA_COVARIABLE_CORRELATION_METHOD <- "spearman"

# Feature-factor associations in analysis pipeline 04; keep diagnostic/report labels in sync.
PARAM.MOFA_FEATURE_CORRELATION_METHOD <- "pearson"

# CVD Atlas enrichment and ortholog mapping: require/reuse saved analysis tables.
# Enable only for an intentional refresh of Atlas calculations and figures.
PARAM.CARDIAC_COMPARISONS_RERUN <- FALSE

# Analysis definitions shared across stages.
PARAM.MULTI_OMICS_FACTORS_TO_FLIP <- c('Factor1', 'Factor3', 'Factor4', 'Factor6', 'Factor7')

PARAM.MOFA_FACTOR_TREND_CATEGORIES <- tibble::tribble(
  ~factor,   ~sex,      ~trend,

  "Factor1", "female",  "Mid",
  "Factor1", "male",    "Mid",
  "Factor6", "female",  "Mid",

  "Factor5", "female",  "Early",
  "Factor5", "male",    "Early",
  "Factor3", "female",  "Early",
  "Factor3", "male",    "Early",
  "Factor4", "female",  "Early",
  "Factor4", "male",    "Early",
  "Factor6", "male",    "Early",
  "Factor7", "male",    "Early",

  "Factor2", "female",  "Sustained",
  "Factor2", "male",    "Sustained",
  "Factor7", "female",  "Sustained"
)

PARAM.CVD_CARDIAC_CORE_TISSUES <- c(
  "Heart", "Myocardium", "Heart left ventricle", "Heart right ventricle", "Wall of left ventricle",
  "Cardiac atrium"
)

PARAM.CVD_PRIMARY_DISEASE_STANDARDS <- c(
  "Hypertrophic cardiomyopathy", "Dilated cardiomyopathy", "Restrictive cardiomyopathy",
  "Ischemic cardiomyopathy", "Chronic heart failure", "Heart failure",
  "Left ventricle heart failure", "Biventricular heart failure",
  "Heart failure with reduced ejection fraction", "Heart failure with preserved ejection fraction",
  "Myocardial ischemia", "Coronary artery disease",
  "Compensated hypertrophy"
)

PARAM.CVD_SELECTED_FEATURE_COR_CUTOFF <- 0.4

PARAM.CVD_SELECTED_FEATURE_PADJ_CUTOFF <- 0.05

PARAM.CVD_ABUNDANCE_VIEWS <- c("Transcriptomic", "Proteomic")

# Rebuild existing PNGs from saved statistics independently of statistical reruns.
PARAM.REDRAW_PLOTS <- FALSE
# Recalculate the single-omics descriptive/physiology tables only on request.
PARAM.SINGLE_OMICS_RECOMPUTE_SUMMARIES <- FALSE
