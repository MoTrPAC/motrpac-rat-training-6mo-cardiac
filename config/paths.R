# =============================================================================
# Project Configuration: File Paths
# =============================================================================
# Defines input manifests, cached data filenames, model files and result paths.
# Relative paths are resolved from 01.Scripts, the main report working directory.
# Edit the configured roots and export filenames for another installation.
# Source before data preparation and analysis; project_setup.R handles this.
# =============================================================================

# -------------------------
# Input roots and annotation tables
# -------------------------
# Rn7 export root: transcriptomics, epigenomics, and proteomics subdirectories.
# Preserve original dataset filenames and existing source-directory names.
raw_data_path <- '../../Rn7_upgrade/rn7_data/'

# Prepared Rn7 .qs caches. Keep the DA alias for existing notebooks and helpers.
PATH.QC_NORM_FILES <- '../00.Data/Rn7_data/'
da_norm_files_path <- PATH.QC_NORM_FILES

# Metabolomics exports are separate from the Rn7 RNA/epigenetic/protein exports.
PATH.METABOLITE_DATA <- '../00.Data/Metabolites'
# HEART normalized metabolites currently use this original merged-data download.
PATH.HEART_METABOLITE_NORMALIZED_DATA <- '../00.Data/motrpac-data-download-b5f24a254ecd7d494f76130e6dbd06be/pass1b-06/analysis/metabolomics-named-merged/normalized-data'

# Shared feature and epigenetic annotation exports.
PATH.RN7_ANNOTATION_FILES <- '../../Rn7_upgrade/feature_to_genes_infos/02.Results/Rn7_annotation_files'
PATH.FEATURE_TO_GENE_FILE <- file.path(PATH.RN7_ANNOTATION_FILES, 'feature_to_gene.tsv')
PATH.EPIGENETIC_REGION_MAP_FILE <- file.path(PATH.RN7_ANNOTATION_FILES, 'epigenetic_region_annotation.tsv')

# MitoCarta pathways for enrichment.
PATH.MITOCARTA_GMT_FILE <- '../00.Data/MitoCarta/MitoPathways3.0.gmx'

# Cardiovascular Disease Atlas export used by the comparison analysis pipeline.
PATH.CVD_ATLAS_DIR <- '../../PASS1B_cardiac_companion_research_letter/00.Data/Cardiovascular_disease_atlas'

# -------------------------
# Output roots
# -------------------------
# Path where single-omics analysis results will be saved
PATH.SINGLE_OMICS_RESULTS <- '../02.Results/01.Single_omics_analysis/'

# Path where multi-omics analysis results (MOFA) will be saved
PATH.MULTI_OMIC_RESULTS <- '../02.Results/02.Multi_omics_analysis/'

# Path where CVD comparison results will be saved
PATH.CARDIAC_COMPARISONS <- '../02.Results/03.Cardiac_comparisons/'

# Cross-tissue comparison result root
PATH.CROSS_TISSUE_OUTPUT <- '../02.Results/04.Cross_tissue_comparisons'

# -------------------------
# Rn7 normalized-data input manifests
# -------------------------
# Paths in this manifest are relative to raw_data_path. Omic names match the
# prepared data lists; absent views are intentional (e.g. no SKMGN ubiquitination).
RN7_NORMALIZED_RELATIVE_FILES <- list(
  HEART = c(
    Transcriptomic = "transcriptomics/qc-norm/motrpac_pass1b-06_t58-heart_transcript-rna-seq_normalized-log-cpm.txt",
    RRBS = "epigenomics/qc-norm/motrpac_pass1b-06_t58-heart_epigen-rrbs_normalized-log-M-window.txt",
    ATAC_seq = "epigenomics/qc-norm/motrpac_pass1b-06_epigen-atac-seq_t58-heart_stanford_DESEQ2_norm_20250704.txt",
    Proteomic = "proteomics/qc-norm/motrpac_pass1b-06_t58-heart_prot-pr_med-mad-normalized-imputed-logratio_v2.0.txt",
    Acetylation = "proteomics/qc-norm/motrpac_pass1b-06_t58-heart_prot-ac_med-mad-normalized-protein-corrected-logratio_v2.0.txt",
    Phosphorylation = "proteomics/qc-norm/motrpac_pass1b-06_t58-heart_prot-ph_med-mad-normalized-protein-corrected-logratio_v2.0.txt",
    Ubiquitination = "proteomics/qc-norm/motrpac_pass1b-06_t58-heart_prot-ub_med-mad-normalized-protein-corrected-logratio_v2.0.txt"
  ),
  SKMGN = c(
    Transcriptomic = "transcriptomics/qc-norm/motrpac_pass1b-06_t55-gastrocnemius_transcript-rna-seq_normalized-log-cpm.txt",
    RRBS = "epigenomics/qc-norm/motrpac_pass1b-06_t55-gastrocnemius_epigen-rrbs_normalized-log-M-window.txt",
    ATAC_seq = "epigenomics/qc-norm/motrpac_pass1b-06_epigen-atac-seq_t55-gastrocnemius_stanford_DESEQ2_norm_20250704.txt",
    Proteomic = "proteomics/qc-norm/motrpac_pass1b-06_t55-gastrocnemius_prot-pr_med-mad-normalized-imputed-logratio_v2.0.txt",
    Acetylation = "proteomics/qc-norm/motrpac_pass1b-06_t55-gastrocnemius_prot-ac_med-mad-normalized-protein-corrected-logratio_v2.0.txt",
    Phosphorylation = "proteomics/qc-norm/motrpac_pass1b-06_t55-gastrocnemius_prot-ph_med-mad-normalized-protein-corrected-logratio_v2.0.txt"
  ),
  SKMVL = c(
    Transcriptomic = "transcriptomics/qc-norm/motrpac_pass1b-06_t56-vastus-lateralis_transcript-rna-seq_normalized-log-cpm.txt"
  ),
  BLOOD = c(
    Transcriptomic = "transcriptomics/qc-norm/motrpac_pass1b-06_t30-blood-rna_transcript-rna-seq_normalized-log-cpm.txt"
  ),
  LIVER = c(
    Transcriptomic = "transcriptomics/qc-norm/motrpac_pass1b-06_t68-liver_transcript-rna-seq_normalized-log-cpm.txt",
    RRBS = "epigenomics/qc-norm/motrpac_pass1b-06_t68-liver_epigen-rrbs_normalized-log-M-window.txt",
    ATAC_seq = "epigenomics/qc-norm/motrpac_pass1b-06_epigen-atac-seq_t68-liver_stanford_DESEQ2_norm_20250704.txt",
    Proteomic = "proteomics/qc-norm/motrpac_pass1b-06_t68-liver_prot-pr_med-mad-normalized-imputed-logratio_v2.0.txt",
    Acetylation = "proteomics/qc-norm/motrpac_pass1b-06_t68-liver_prot-ac_med-mad-normalized-protein-corrected-logratio_v2.0.txt",
    Phosphorylation = "proteomics/qc-norm/motrpac_pass1b-06_t68-liver_prot-ph_med-mad-normalized-protein-corrected-logratio_v2.0.txt",
    Ubiquitination = "proteomics/qc-norm/motrpac_pass1b-06_t68-liver_prot-ub_med-mad-normalized-protein-corrected-logratio_v2.0.txt"
  ),
  WATSC = c(
    Transcriptomic = "transcriptomics/qc-norm/motrpac_pass1b-06_t70-white-adipose_transcript-rna-seq_normalized-log-cpm.txt",
    RRBS = "epigenomics/qc-norm/motrpac_pass1b-06_t70-white-adipose_epigen-rrbs_normalized-log-M-window.txt",
    ATAC_seq = "epigenomics/qc-norm/motrpac_pass1b-06_epigen-atac-seq_t70-white-adipose_stanford_DESEQ2_norm_20250704.txt",
    Proteomic = "proteomics/qc-norm/motrpac_pass1b-06_t70-white-adipose_prot-pr_med-mad-normalized-imputed-logratio_v2.0.txt",
    Acetylation = "proteomics/qc-norm/motrpac_pass1b-06_t70-white-adipose_prot-ac_med-mad-normalized-protein-corrected-logratio_v2.0.txt",
    Phosphorylation = "proteomics/qc-norm/motrpac_pass1b-06_t70-white-adipose_prot-ph_med-mad-normalized-protein-corrected-logratio_v2.0.txt"
  )
)

# Full metabolite paths, indexed by tissue. BLOOD uses plasma metabolites.
PATH.RN7_METABOLITE_NORMALIZED_FILES <- c(
  HEART = file.path(PATH.HEART_METABOLITE_NORMALIZED_DATA, "pass1b-06_t58-heart_metab_merged-data_20211006.txt"),
  SKMGN = file.path(PATH.METABOLITE_DATA, "pass1b-06_t55-gastrocnemius_metab_merged-data_20211006.txt"),
  SKMVL = file.path(PATH.METABOLITE_DATA, "pass1b-06_t56-vastus-lateralis_metab_merged-data_20211006.txt"),
  BLOOD = file.path(PATH.METABOLITE_DATA, "pass1b-06_t31-plasma_metab_merged-data_20211006.txt"),
  LIVER = file.path(PATH.METABOLITE_DATA, "pass1b-06_t68-liver_metab_merged-data_20211006.txt"),
  WATSC = file.path(PATH.METABOLITE_DATA, "pass1b-06_t70-white-adipose_metab_merged-data_20211006.txt")
)

# -------------------------
# Rn7 differential-analysis input manifests
# -------------------------
# Each view has timewise and training exports relative to raw_data_path.
# Protein/PTM exports are v2.0-rn7; PTM effects are protein-corrected.
RN7_DA_RELATIVE_FILES <- list(
  HEART = list(
    Transcriptomic = c(
      timewise = "transcriptomics/da/pass1b-06_t58-heart_transcript-rna-seq_timewise-dea_20250805.txt",
      training = "transcriptomics/da/pass1b-06_t58-heart_transcript-rna-seq_training-dea_20250805.txt"
    ),
    RRBS = c(
      timewise = "epigenomics/da/pass1b-06_t58-heart_epigen-rrbs_timewise-dea-fdr_20250805.txt",
      training = "epigenomics/da/pass1b-06_t58-heart_epigen-rrbs_training-dea-fdr_20250805.txt"
    ),
    ATAC_seq = c(
      timewise = "epigenomics/da/pass1b-06_t58-heart_epigen-atac-seq_timewise-dea-deseq2-fdr_20250805.txt",
      training = "epigenomics/da/pass1b-06_t58-heart_epigen-atac-seq_training-dea-fdr_20250805.txt"
    ),
    Proteomic = c(
      timewise = "proteomics/da/pass1b-06_t58-heart_prot-pr_timewise-dea-fdr_v2.0-rn7.txt",
      training = "proteomics/da/pass1b-06_t58-heart_prot-pr_training-dea-fdr_v2.0-rn7.txt"
    ),
    Acetylation = c(
      timewise = "proteomics/da/pass1b-06_t58-heart_prot-ac-protein-corrected_timewise-dea-fdr_v2.0-rn7.txt",
      training = "proteomics/da/pass1b-06_t58-heart_prot-ac-protein-corrected_training-dea-fdr_v2.0-rn7.txt"
    ),
    Phosphorylation = c(
      timewise = "proteomics/da/pass1b-06_t58-heart_prot-ph-protein-corrected_timewise-dea-fdr_v2.0-rn7.txt",
      training = "proteomics/da/pass1b-06_t58-heart_prot-ph-protein-corrected_training-dea-fdr_v2.0-rn7.txt"
    ),
    Ubiquitination = c(
      timewise = "proteomics/da/pass1b-06_t58-heart_prot-ub-protein-corrected_timewise-dea-fdr_v2.0-rn7.txt",
      training = "proteomics/da/pass1b-06_t58-heart_prot-ub-protein-corrected_training-dea-fdr_v2.0-rn7.txt"
    )
  ),
  SKMGN = list(
    Transcriptomic = c(
      timewise = "transcriptomics/da/pass1b-06_t55-gastrocnemius_transcript-rna-seq_timewise-dea_20250805.txt",
      training = "transcriptomics/da/pass1b-06_t55-gastrocnemius_transcript-rna-seq_training-dea_20250805.txt"
    ),
    RRBS = c(
      timewise = "epigenomics/da/pass1b-06_t55-gastrocnemius_epigen-rrbs_timewise-dea-fdr_20250805.txt",
      training = "epigenomics/da/pass1b-06_t55-gastrocnemius_epigen-rrbs_training-dea-fdr_20250805.txt"
    ),
    ATAC_seq = c(
      timewise = "epigenomics/da/pass1b-06_t55-gastrocnemius_epigen-atac-seq_timewise-dea-deseq2-fdr_20250805.txt",
      training = "epigenomics/da/pass1b-06_t55-gastrocnemius_epigen-atac-seq_training-dea-fdr_20250805.txt"
    ),
    Proteomic = c(
      timewise = "proteomics/da/pass1b-06_t55-gastrocnemius_prot-pr_timewise-dea-fdr_v2.0-rn7.txt",
      training = "proteomics/da/pass1b-06_t55-gastrocnemius_prot-pr_training-dea-fdr_v2.0-rn7.txt"
    ),
    Acetylation = c(
      timewise = "proteomics/da/pass1b-06_t55-gastrocnemius_prot-ac-protein-corrected_timewise-dea-fdr_v2.0-rn7.txt",
      training = "proteomics/da/pass1b-06_t55-gastrocnemius_prot-ac-protein-corrected_training-dea-fdr_v2.0-rn7.txt"
    ),
    Phosphorylation = c(
      timewise = "proteomics/da/pass1b-06_t55-gastrocnemius_prot-ph-protein-corrected_timewise-dea-fdr_v2.0-rn7.txt",
      training = "proteomics/da/pass1b-06_t55-gastrocnemius_prot-ph-protein-corrected_training-dea-fdr_v2.0-rn7.txt"
    )
  ),
  SKMVL = list(
    Transcriptomic = c(
      timewise = "transcriptomics/da/pass1b-06_t56-vastus-lateralis_transcript-rna-seq_timewise-dea_20250805.txt",
      training = "transcriptomics/da/pass1b-06_t56-vastus-lateralis_transcript-rna-seq_training-dea_20250805.txt"
    )
  ),
  BLOOD = list(
    Transcriptomic = c(
      timewise = "transcriptomics/da/pass1b-06_t30-blood-rna_transcript-rna-seq_timewise-dea_20250805.txt",
      training = "transcriptomics/da/pass1b-06_t30-blood-rna_transcript-rna-seq_training-dea_20250805.txt"
    )
  ),
  LIVER = list(
    Transcriptomic = c(
      timewise = "transcriptomics/da/pass1b-06_t68-liver_transcript-rna-seq_timewise-dea_20250805.txt",
      training = "transcriptomics/da/pass1b-06_t68-liver_transcript-rna-seq_training-dea_20250805.txt"
    ),
    RRBS = c(
      timewise = "epigenomics/da/pass1b-06_t68-liver_epigen-rrbs_timewise-dea-fdr_20250805.txt",
      training = "epigenomics/da/pass1b-06_t68-liver_epigen-rrbs_training-dea-fdr_20250805.txt"
    ),
    ATAC_seq = c(
      timewise = "epigenomics/da/pass1b-06_t68-liver_epigen-atac-seq_timewise-dea-deseq2-fdr_20250805.txt",
      training = "epigenomics/da/pass1b-06_t68-liver_epigen-atac-seq_training-dea-fdr_20250805.txt"
    ),
    Proteomic = c(
      timewise = "proteomics/da/pass1b-06_t68-liver_prot-pr_timewise-dea-fdr_v2.0-rn7.txt",
      training = "proteomics/da/pass1b-06_t68-liver_prot-pr_training-dea-fdr_v2.0-rn7.txt"
    ),
    Acetylation = c(
      timewise = "proteomics/da/pass1b-06_t68-liver_prot-ac-protein-corrected_timewise-dea-fdr_v2.0-rn7.txt",
      training = "proteomics/da/pass1b-06_t68-liver_prot-ac-protein-corrected_training-dea-fdr_v2.0-rn7.txt"
    ),
    Phosphorylation = c(
      timewise = "proteomics/da/pass1b-06_t68-liver_prot-ph-protein-corrected_timewise-dea-fdr_v2.0-rn7.txt",
      training = "proteomics/da/pass1b-06_t68-liver_prot-ph-protein-corrected_training-dea-fdr_v2.0-rn7.txt"
    ),
    Ubiquitination = c(
      timewise = "proteomics/da/pass1b-06_t68-liver_prot-ub-protein-corrected_timewise-dea-fdr_v2.0-rn7.txt",
      training = "proteomics/da/pass1b-06_t68-liver_prot-ub-protein-corrected_training-dea-fdr_v2.0-rn7.txt"
    )
  ),
  WATSC = list(
    Transcriptomic = c(
      timewise = "transcriptomics/da/pass1b-06_t70-white-adipose_transcript-rna-seq_timewise-dea_20250805.txt",
      training = "transcriptomics/da/pass1b-06_t70-white-adipose_transcript-rna-seq_training-dea_20250805.txt"
    ),
    RRBS = c(
      timewise = "epigenomics/da/pass1b-06_t70-white-adipose_epigen-rrbs_timewise-dea-fdr_20250805.txt",
      training = "epigenomics/da/pass1b-06_t70-white-adipose_epigen-rrbs_training-dea-fdr_20250805.txt"
    ),
    ATAC_seq = c(
      timewise = "epigenomics/da/pass1b-06_t70-white-adipose_epigen-atac-seq_timewise-dea-deseq2-fdr_20250805.txt",
      training = "epigenomics/da/pass1b-06_t70-white-adipose_epigen-atac-seq_training-dea-fdr_20250805.txt"
    ),
    Proteomic = c(
      timewise = "proteomics/da/pass1b-06_t70-white-adipose_prot-pr_timewise-dea-fdr_v2.0-rn7.txt",
      training = "proteomics/da/pass1b-06_t70-white-adipose_prot-pr_training-dea-fdr_v2.0-rn7.txt"
    ),
    Acetylation = c(
      timewise = "proteomics/da/pass1b-06_t70-white-adipose_prot-ac-protein-corrected_timewise-dea-fdr_v2.0-rn7.txt",
      training = "proteomics/da/pass1b-06_t70-white-adipose_prot-ac-protein-corrected_training-dea-fdr_v2.0-rn7.txt"
    ),
    Phosphorylation = c(
      timewise = "proteomics/da/pass1b-06_t70-white-adipose_prot-ph-protein-corrected_timewise-dea-fdr_v2.0-rn7.txt",
      training = "proteomics/da/pass1b-06_t70-white-adipose_prot-ph-protein-corrected_training-dea-fdr_v2.0-rn7.txt"
    )
  )
)

# Metabolite DA exports use PATH.METABOLITE_DATA for every tissue.
PATH.RN7_METABOLITE_DA_FILES <- list(
  HEART = c(
    timewise = file.path(PATH.METABOLITE_DATA, "pass1b-06_t58-heart_metab_timewise-dea-fdr_20211006.txt"),
    training = file.path(PATH.METABOLITE_DATA, "pass1b-06_t58-heart_metab_training-dea-fdr_20211006.txt")
  ),
  SKMGN = c(
    timewise = file.path(PATH.METABOLITE_DATA, "pass1b-06_t55-gastrocnemius_metab_timewise-dea-fdr_20211006.txt"),
    training = file.path(PATH.METABOLITE_DATA, "pass1b-06_t55-gastrocnemius_metab_training-dea-fdr_20211006.txt")
  ),
  SKMVL = c(
    timewise = file.path(PATH.METABOLITE_DATA, "pass1b-06_t56-vastus-lateralis_metab_timewise-dea-fdr_20211006.txt"),
    training = file.path(PATH.METABOLITE_DATA, "pass1b-06_t56-vastus-lateralis_metab_training-dea-fdr_20211006.txt")
  ),
  BLOOD = c(
    timewise = file.path(PATH.METABOLITE_DATA, "pass1b-06_t31-plasma_metab_timewise-dea-fdr_20211006.txt"),
    training = file.path(PATH.METABOLITE_DATA, "pass1b-06_t31-plasma_metab_training-dea-fdr_20211006.txt")
  ),
  LIVER = c(
    timewise = file.path(PATH.METABOLITE_DATA, "pass1b-06_t68-liver_metab_timewise-dea-fdr_20211006.txt"),
    training = file.path(PATH.METABOLITE_DATA, "pass1b-06_t68-liver_metab_training-dea-fdr_20211006.txt")
  ),
  WATSC = c(
    timewise = file.path(PATH.METABOLITE_DATA, "pass1b-06_t70-white-adipose_metab_timewise-dea-fdr_20211006.txt"),
    training = file.path(PATH.METABOLITE_DATA, "pass1b-06_t70-white-adipose_metab_training-dea-fdr_20211006.txt")
  )
)

# -------------------------
# Rn7 cache filenames
# -------------------------
# Resolved under qc_norm_files_path/da_norm_files_path by the preparation helpers.
# Preserve the unprefixed HEART names to reuse existing caches.
RN7_NORMALIZED_CACHE_FILENAMES <- c(
  HEART = "Normalized_data_Rn7.qs",
  SKMGN = "SKMGN_Normalized_data_Rn7.qs",
  SKMVL = "SKMVL_Normalized_data_Rn7.qs",
  BLOOD = "BLOOD_Normalized_data_Rn7.qs",
  LIVER = "LIVER_Normalized_data_Rn7.qs",
  WATSC = "WATSC_Normalized_data_Rn7.qs"
)

RN7_DA_CACHE_FILENAMES <- c(
  HEART = "DA_files_RN7.qs",
  SKMGN = "SKMGN_DA_files_RN7.qs",
  SKMVL = "SKMVL_DA_files_RN7.qs",
  BLOOD = "BLOOD_DA_files_RN7.qs",
  LIVER = "LIVER_DA_files_RN7.qs",
  WATSC = "WATSC_DA_files_RN7.qs"
)

# -------------------------
# Derived Analysis Paths
# -------------------------

# Single-omics result folders
single_omics_results_path <- PATH.SINGLE_OMICS_RESULTS

# Single-omics outputs
PATH.SINGLE_OMICS_DATASETS_DESCRIPTION <- file.path(PATH.SINGLE_OMICS_RESULTS, "01.Datasets_description")
PATH.SINGLE_OMICS_COVARIABLES <- file.path(PATH.SINGLE_OMICS_RESULTS, "02.Physiology")
SINGLE_OMICS_DE_HEATMAP_FILE <- file.path(PATH.SINGLE_OMICS_DATASETS_DESCRIPTION, "Heatmap_nb_DE_2lines.png")
SINGLE_OMICS_CUTOFF_COUNTS_PNG <- "Cutoff_relaxing_nb_features.png"
SINGLE_OMICS_CUTOFF_JACCARD_PNG <- "Cutoff_relaxing_jaccard_overlap.png"
SINGLE_OMICS_LOGFC_CORRELATION_FILE <- file.path(PATH.SINGLE_OMICS_DATASETS_DESCRIPTION, "log2FC_correlation_sex_heatmap.png")
SINGLE_OMICS_EFFECT_RATIO_HEATMAP_FILE <- file.path(PATH.SINGLE_OMICS_DATASETS_DESCRIPTION, "log2FC_median_absolute_effect_ratio_sex_heatmap.png")
SINGLE_OMICS_SE_RATIO_HEATMAP_FILE <- file.path(PATH.SINGLE_OMICS_DATASETS_DESCRIPTION, "log2FC_median_paired_SE_ratio_sex_heatmap.png")
SINGLE_OMICS_COVARIABLE_STATS_FILE <- file.path(PATH.SINGLE_OMICS_COVARIABLES, "Covariables_wilcox_stats_FDR.tsv")
PATH.SINGLE_OMICS_ENRICHMENT <- file.path(PATH.SINGLE_OMICS_RESULTS, "03.Pathway_enrichment")
PATH.SINGLE_OMICS_GO_ENRICHMENT <- file.path(PATH.SINGLE_OMICS_ENRICHMENT, "01.GO")
PATH.SINGLE_OMICS_GO_CLUSTERS <- file.path(PATH.SINGLE_OMICS_GO_ENRICHMENT, "02.Clusters")
SINGLE_OMICS_GO_FINAL_TABLE_FILE <- file.path(PATH.SINGLE_OMICS_GO_CLUSTERS, "final_table.RDS")
PATH.SINGLE_OMICS_METABOLITE_ENRICHMENT <- file.path(PATH.SINGLE_OMICS_ENRICHMENT, "02.Metabolites")
PATH.SINGLE_OMICS_FELLA_DATABASE <- file.path(PATH.SINGLE_OMICS_METABOLITE_ENRICHMENT, "01.FELLA_database")
SINGLE_OMICS_KEGG_NAME_CACHE_FILE <- file.path(PATH.SINGLE_OMICS_METABOLITE_ENRICHMENT, "kegg_name_to_cid_cache.rds")
PATH.SINGLE_OMICS_METABOLITE_CLUSTERS <- file.path(PATH.SINGLE_OMICS_METABOLITE_ENRICHMENT, "02.Pathway_clusters")
SINGLE_OMICS_METABOLITE_ANNOTATED_CLUSTER_TABLE_FILE <- file.path(PATH.SINGLE_OMICS_METABOLITE_CLUSTERS, "metabolite_cluster_table_with_category.rds")
SINGLE_OMICS_FELLA_RESULTS_FILE <- file.path(PATH.SINGLE_OMICS_METABOLITE_CLUSTERS, "fella_results_by_sex_timepoint.rds")
PATH.SINGLE_OMICS_PATHWAY_TRENDS <- file.path(PATH.SINGLE_OMICS_ENRICHMENT, "03.Pathway_panels")

# MOFA inputs, saved fits, factor summaries and feature tables
PATH.MULTI_OMIC_RESULTS_PRE_MODEL_FILES <- file.path(PATH.MULTI_OMIC_RESULTS, "01.Inputs/")
PATH.MULTI_OMIC_RESULTS_MODEL <- file.path(PATH.MULTI_OMIC_RESULTS, "02.Models/")
MOFA_INPUT_MODEL_FILE <- file.path(PATH.MULTI_OMIC_RESULTS_PRE_MODEL_FILES, "mofa_input_model.RDS")
MOFA_OVERVIEW_PLOT_FILE <- file.path(PATH.MULTI_OMIC_RESULTS_PRE_MODEL_FILES, "Plot_features_samples_model.png")
MOFA_BATCH_MODEL_FILENAME_PATTERN <- "Run_K%d_seed%d.hdf5"
MOFA_BATCH_METRICS_FILE <- file.path(PATH.MULTI_OMIC_RESULTS_MODEL, "mofa_metrics.csv")
MOFA_K_METRICS_PLOT_FILE <- file.path(PATH.MULTI_OMIC_RESULTS_MODEL, "Multi-omic_K_factors.png")
MOFA_FINAL_MODEL_FILE <- file.path(PATH.MULTI_OMIC_RESULTS_MODEL, "MOFA_final_model.hdf5")
MOFA_FINAL_MODEL_PTM_CORRECTED_FILE <- file.path(PATH.MULTI_OMIC_RESULTS_MODEL, "MOFA_final_model_PTM_corrected.hdf5")
mofa_model_object <- MOFA_INPUT_MODEL_FILE
batch_results_file <- MOFA_BATCH_METRICS_FILE
PATH.MULTI_OMIC_RESULTS_SAMPLE_ANALYSIS <- file.path(PATH.MULTI_OMIC_RESULTS, "03.Factors/")
PATH.MULTI_OMIC_RESULTS_SAMPLE_ANALYSIS_LOADINGS <- PATH.MULTI_OMIC_RESULTS_SAMPLE_ANALYSIS
PATH.MULTI_OMIC_RESULTS_SAMPLE_ANALYSIS_COVARIABLES <- PATH.MULTI_OMIC_RESULTS_SAMPLE_ANALYSIS
FACTOR_SAMPLES_LOADINGS_FILE <- file.path(PATH.MULTI_OMIC_RESULTS_SAMPLE_ANALYSIS, "Factor_samples_loadings.tsv")
factor_samples_loadings <- FACTOR_SAMPLES_LOADINGS_FILE
MOFA_SAMPLE_BOXPLOT_FILE <- file.path(PATH.MULTI_OMIC_RESULTS_SAMPLE_ANALYSIS, "Samples_loadings_boxplot.png")
MOFA_SAMPLE_ZSCORE_TREND_FILE <- file.path(PATH.MULTI_OMIC_RESULTS_SAMPLE_ANALYSIS, "Samples_loadings_Zscore_trend.png")
MOFA_SAMPLE_DENDROGRAM_FILE <- file.path(PATH.MULTI_OMIC_RESULTS_SAMPLE_ANALYSIS, "Samples_loadings_Factor_correlation_dendrogram_both_sex.png")
MOFA_SAMPLE_COMPARISON_STATS_FILE <- file.path(PATH.MULTI_OMIC_RESULTS_SAMPLE_ANALYSIS, "Samples_loadings_comparison_test_stat.tsv")
MOFA_SAMPLE_SED_PREV_HEATMAP_FILE <- file.path(PATH.MULTI_OMIC_RESULTS_SAMPLE_ANALYSIS, "Samples_loadings_comparison_TP_vs_SED_or_PREV_heatmap.png")
MOFA_COVARIABLE_STATS_FILE <- file.path(PATH.MULTI_OMIC_RESULTS_SAMPLE_ANALYSIS, "Factor_covariables_associations_test_stat.tsv")
MOFA_COVARIABLE_BUBBLE_PLOT_FILE <- file.path(PATH.MULTI_OMIC_RESULTS_SAMPLE_ANALYSIS, "Covariable_bubble_plot.png")
PATH.MULTI_OMIC_RESULTS_FEATURES_ANALYSIS <- file.path(PATH.MULTI_OMIC_RESULTS, "04.Features/")
PATH.MULTI_OMIC_RESULTS_FEATURES_ANALYSIS_R2_MATRIX <- PATH.MULTI_OMIC_RESULTS_FEATURES_ANALYSIS
PATH.MULTI_OMIC_RESULTS_FEATURES_ANALYSIS_FEATURE_SELECTION <- PATH.MULTI_OMIC_RESULTS_FEATURES_ANALYSIS
MOFA_VARIANCE_TABLE_FILE <- file.path(PATH.MULTI_OMIC_RESULTS_FEATURES_ANALYSIS, "R2_matrix.txt")
MOFA_VARIANCE_HORIZONTAL_PLOT_FILE <- file.path(PATH.MULTI_OMIC_RESULTS_FEATURES_ANALYSIS, "Variability_explained_barplot_horizontal.png")
MOFA_FEATURE_TIER_SCORES_FILE <- file.path(PATH.MULTI_OMIC_RESULTS_FEATURES_ANALYSIS, "Selected_features_with_score.tsv")
MOFA_FEATURE_LOGFC_PLOT_FILE <- file.path(PATH.MULTI_OMIC_RESULTS_FEATURES_ANALYSIS, "Log2FC_F2_8w_Correlation.png")
PATH.MULTI_OMIC_FEATURE_INDIVIDUAL_TRENDS <- file.path(PATH.MULTI_OMIC_RESULTS_FEATURES_ANALYSIS, "Individual_trajectories")
FEATURES_WEIGHTS_FILE <- file.path(PATH.MULTI_OMIC_RESULTS_FEATURES_ANALYSIS, "All_features_weights_per_factor.txt")
SELECTED_FEATURES_FILE <- file.path(PATH.MULTI_OMIC_RESULTS_FEATURES_ANALYSIS, "Selected_features_with_cor.txt")
SELECTED_FEATURES_WITH_SCORE_FILE <- file.path(PATH.MULTI_OMIC_RESULTS_FEATURES_ANALYSIS, "Selected_features_with_cor_and_score.txt")
TOP_FEATURES_CORRELATION_FILE <- file.path(PATH.MULTI_OMIC_RESULTS_FEATURES_ANALYSIS, "Top_features_correlation.txt")
features_weights_file <- FEATURES_WEIGHTS_FILE
selected_features_file <- SELECTED_FEATURES_FILE
selected_features_with_score_file <- SELECTED_FEATURES_WITH_SCORE_FILE
MOFA_SAMPLE_LOADINGS_FILE <- FACTOR_SAMPLES_LOADINGS_FILE
MOFA_FEATURE_WEIGHTS_FILE <- FEATURES_WEIGHTS_FILE
MOFA_SELECTED_FEATURES_FILE <- SELECTED_FEATURES_FILE
PATH.MULTI_OMIC_GLOBAL_ORA <- file.path(PATH.MULTI_OMIC_RESULTS, "05.Pathway_enrichment")
PATH.MULTI_OMIC_GLOBAL_ORA_SUMMARY <- PATH.MULTI_OMIC_GLOBAL_ORA
PATH.MULTI_OMIC_RESULTS_FEATURES_ANALYSIS_GENE_ENRICHMENT <- PATH.MULTI_OMIC_GLOBAL_ORA

# Cardiac biological follow-ups
PATH.CARDIAC_TRANSCRIPT_PROTEIN_HEATMAPS <- file.path(PATH.MULTI_OMIC_RESULTS, "06.Cardiac_structure", "01.Transcript_protein")
PATH.CARDIAC_PTM_EXPLORATION <- file.path(PATH.MULTI_OMIC_RESULTS, "06.Cardiac_structure", "02.PTM")
PATH.METABOLISM_HEART_TRENDS <- file.path(PATH.MULTI_OMIC_RESULTS, "07.Metabolism", "01.Heart_trends")
PATH.METABOLISM_MINI_HEATMAPS <- file.path(PATH.MULTI_OMIC_RESULTS, "07.Metabolism", "02.Heart_heatmaps")
PATH.METABOLISM_PTM_EXPLORATION <- file.path(PATH.MULTI_OMIC_RESULTS, "07.Metabolism", "03.PTM")
PATH.METABOLISM_REFMET_CLASS_OVERVIEW <- file.path(PATH.MULTI_OMIC_RESULTS, "07.Metabolism", "04.Metabolites")
PATH.METABOLISM_HEART_METABOLITES <- PATH.METABOLISM_REFMET_CLASS_OVERVIEW
PATH.METABOLISM_ATAC_EXPLORATION <- file.path(PATH.MULTI_OMIC_RESULTS, "07.Metabolism", "05.Chromatin")

# Cardiac disease comparisons and shared disease-evidence caches
PATH.CVD_ATLAS_COMPARISON <- file.path(PATH.CARDIAC_COMPARISONS, "01.CVD_Atlas")
PATH.CVD_ATLAS_GLOBAL_MAPPING <- file.path(PATH.CVD_ATLAS_COMPARISON, "01.Ortholog_mapping")
PATH.CVD_ATLAS_OVERLAP <- file.path(PATH.CVD_ATLAS_COMPARISON, "02.Disease_overlap")
CVD_ATLAS_DIRECTION_GENES_FILE <- file.path(PATH.CVD_ATLAS_OVERLAP, "cvd_exercise_direction_genes.tsv")
CVD_ATLAS_MANUSCRIPT_SUMMARY_FILE <- file.path(PATH.CVD_ATLAS_OVERLAP, "CVD_atlas_manuscript_gene_patterns.tsv")
CVD_ATLAS_PROTEOMIC_GENES_FILE <- file.path(PATH.CVD_ATLAS_GLOBAL_MAPPING, "cvd_atlas_proteomic_genes.tsv")
CVD_ATLAS_TRANSCRIPTOMIC_GENES_FILE <- file.path(PATH.CVD_ATLAS_GLOBAL_MAPPING, "cvd_atlas_transcriptomic_genes.tsv")
PATH.CARDIAC_G2P_REFERENCE <- file.path(PATH.CARDIAC_COMPARISONS, "02.Inherited_disease", "01.Reference_data")
PATH.CARDIAC_G2P_RESPONSES <- file.path(PATH.CARDIAC_COMPARISONS, "02.Inherited_disease", "02.Exercise_responses")
PATH.CARDIAC_G2P_PROFILES <- file.path(PATH.CARDIAC_COMPARISONS, "02.Inherited_disease", "03.Gene_profiles")
PATH.CLINGEN_DOSAGE_FILE <- "../00.Data/ClinVar/Clingen-Dosage-Sensitivity-2026-06-07.csv"

# Cross-tissue summaries, fits and biological comparisons
PATH.CROSS_TISSUE_DE_COMPARISON <- file.path(PATH.CROSS_TISSUE_OUTPUT, "01.DE_overlap")
PATH.CROSS_TISSUE_LINEAR_MODEL <- file.path(PATH.CROSS_TISSUE_OUTPUT, "02.Temporal_alignment")
PATH.CROSS_TISSUE_OUTPUT_TREND_FIT <- PATH.CROSS_TISSUE_LINEAR_MODEL
PATH.CROSS_TISSUE_CARDIAC_ENRICHMENT_OUTPUT <- file.path(PATH.CROSS_TISSUE_OUTPUT, "03.Pathway_alignment")
PATH.CROSS_TISSUE_FEATURE_ALIGNMENT_EXAMPLES <- file.path(PATH.CROSS_TISSUE_OUTPUT, "04.Structural_examples")
PATH.CROSS_TISSUE_METABOLISM_TRENDS <- file.path(PATH.CROSS_TISSUE_OUTPUT, "05.Metabolism", "01.Trends")
PATH.METABOLISM_HEATMAP_SUMMARIES <- file.path(PATH.CROSS_TISSUE_OUTPUT, "05.Metabolism", "02.Heatmaps")
PATH.METABOLISM_CARDIAC_DISEASES_FOCUS <- file.path(PATH.CROSS_TISSUE_OUTPUT, "05.Metabolism", "03.Disease_patterns")
PATH.METABOLISM_METABOLITE_SUMMARY_HEATMAP <- file.path(PATH.CROSS_TISSUE_OUTPUT, "05.Metabolism", "04.Metabolites")
PATH.METABOLISM_HEART_LIVER_TRIGLYCERIDES <- file.path(PATH.CROSS_TISSUE_OUTPUT, "05.Metabolism", "05.Triglycerides")
PATH.COAGULATION_INFLAMMATION_STRESS <- file.path(PATH.CROSS_TISSUE_OUTPUT, "06.Stress_immune")
