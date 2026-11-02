# Mofa Model
# Reusable calculations and plotting; display selections are supplied by analysis callers.

#' Prepare Filtered Multi-Omic Inputs for MOFA
#'
#' @description
#' Select differential features, restrict epigenetic features by TSS distance and overlap
#' with selected transcript/protein genes, and harmonize samples. Initialize a sex-grouped
#' MOFA object with continuous training-week covariates for MEFISTO.
#'
#' @details
#' Feature rows containing any NA are removed before sample alignment. Samples missing more
#' than one omic view are excluded; missing samples in retained views are padded with NA.
#' The normalized-data element contains the filtered matrices before final MOFA sample
#' harmonization.
#'
#' @param list_de_test Named list of differential-analysis timewise and training tables per
#'   omic.
#' @param list_norm_data Named list of normalized feature-by-sample matrices with feature
#'   IDs as row names and sample BIDs as column names.
#' @param PHENO Phenotype table with bid, sex, and group columns. Sex labels are
#'   male/female; control groups start with c and training groups start with the week
#'   number.
#' @param feature_to_gene Mapping table with feature_ID, rat_ensembl_id, and rat_gene_name
#'   columns; the original annotation column names must be retained.
#' @param epigenetic_feature_to_gene Region mapping table with feature_ID, Omic,
#'   rat_gene_name, and distance_from_tss columns for RRBS/ATAC_seq.
#' @param p_timewise Maximum timewise feature p-value used for selection. The helper
#'   prefers raw p_value when present.
#' @param p_training Maximum sex-specific overall training-effect p-value; a feature is
#'   selected when either male or female passes. This is not a male-versus-female test.
#' @param rrbs_tss_window Numeric lower/upper RRBS distance-to-TSS bounds in base pairs,
#'   inclusive.
#' @param atac_tss_window Numeric lower/upper ATAC distance-to-TSS bounds in base pairs,
#'   inclusive.
#' @param outdir Root output directory, configured by
#'   PATH.MULTI_OMIC_RESULTS_PRE_MODEL_FILES.
#' @param subfolder Optional output subdirectory relative to outdir.
#' @param save_inputs_rds Logical; write the selected-feature, normalized-data, metadata,
#'   and MOFA-object bundle as RDS.
#' @param inputs_rds_name Bare filename resolved under outdir/subfolder, or an explicit
#'   relative/absolute path honored as supplied. Defaults to the configured model-input
#'   filename (MOFA_INPUT_MODEL_FILE).
#' @param save_overview_png Logical; draw and save the MOFA data-overview plot.
#' @param overview_png_name Overview PNG filename relative to outdir/subfolder; defaults
#'   to the filename in MOFA_OVERVIEW_PLOT_FILE from config/paths.R.
#' @param overview_png_width PNG width in inches.
#' @param overview_png_height PNG height in inches.
#' @param overview_png_res PNG resolution in dots per inch.
#'
#' @return
#' Invisibly, a list with selected_features, norm_data_filtered, metadata, and MOFAobject;
#' optional RDS and overview PNG files are written.
#' @md
prepare_input_for_MOFA <- function(
  list_de_test, list_norm_data, PHENO, feature_to_gene, epigenetic_feature_to_gene,
  p_timewise = 0.01,
  p_training = 0.01,
  rrbs_tss_window = c(-1000, 1000),
  atac_tss_window = c(-1500, 1000),
  outdir = PATH.MULTI_OMIC_RESULTS_PRE_MODEL_FILES,
  subfolder = "",
  save_inputs_rds = TRUE,
  inputs_rds_name = basename(MOFA_INPUT_MODEL_FILE),
  save_overview_png = TRUE,
  overview_png_name = basename(MOFA_OVERVIEW_PLOT_FILE),
  overview_png_width = 8,
  overview_png_height = 6,
  overview_png_res = 600
) {

  # --- Internal Helpers ---

  .pick_required <- function(df, candidates, label) {
    hit <- intersect(candidates, names(df))
    if (!length(hit)) stop("Missing required column for ", label, ": one of {", paste(candidates, collapse = ", "), "}")
    hit[1]
  }

  .as_num_mat <- function(x) {
    x <- as.matrix(x)
    suppressWarnings(storage.mode(x) <- "numeric")
    x
  }

  # --- Sanity Checks ---
  stopifnot(is.list(list_de_test), is.list(list_norm_data))
  if (!all(c("bid", "sex", "group") %in% names(PHENO))) {
    stop("PHENO must contain columns: bid, sex, group")
  }
  if (!all(c("feature_ID", "rat_ensembl_id", "rat_gene_name") %in% names(feature_to_gene))) {
    stop("feature_to_gene must have columns: feature_ID, rat_ensembl_id, rat_gene_name")
  }

  # Resolve bare filenames under the output directory; preserve supplied explicit paths.
  out_dir <- file.path(outdir, subfolder)
  if (save_inputs_rds || save_overview_png) safe_mkdir(out_dir)
  inputs_rds_path <- if (dirname(inputs_rds_name) == ".") {
    file.path(out_dir, inputs_rds_name)
  } else {
    inputs_rds_name
  }

  # 1) Define high-confidence gene set from Transcriptomic + Proteomic
  genes_to_keep <- character(0)

  for (omic in c("Transcriptomic", "Proteomic")) {
    if (!omic %in% names(list_de_test)) next

    tw <- list_de_test[[omic]]$timewise
    tr <- list_de_test[[omic]]$training

    fid_col_tw <- .pick_required(tw, c("feature_ID", "feature", "Feature"), paste0(omic, "$timewise"))
    p_col_tw   <- .pick_required(tw, c("p_value","pval","P.Value","p"), paste0(omic, "$timewise"))

    fid_col_tr <- .pick_required(tr, c("feature_ID", "feature", "Feature"), paste0(omic, "$training"))
    pm_col_tr  <- .pick_required(tr, c("p_value_male","p_male","padj_male"), paste0(omic, "$training"))
    pf_col_tr  <- .pick_required(tr, c("p_value_female","p_female","padj_female"), paste0(omic, "$training"))

    # Apply significance filters
    tw_f <- tw %>% filter(.data[[p_col_tw]] <= p_timewise)
    tr_f <- tr %>% filter(.data[[pm_col_tr]] <= p_training | .data[[pf_col_tr]] <= p_training)

    feats <- unique(c(tw_f[[fid_col_tw]], tr_f[[fid_col_tr]]))
    feats <- as.character(feats)

    # Map features to gene names for epigenetic cross-referencing
    genes <- feature_to_gene$rat_gene_name[which(feature_to_gene$feature_ID %in% feats & !is.na(feature_to_gene$rat_gene_name))]
    genes <- unique(as.character(genes))
    genes_to_keep <- unique(c(genes_to_keep, genes))
  }

  # 2) Filter features per omic view
  selected_features <- list()

  for (omic in names(list_de_test)) {
    tw <- list_de_test[[omic]]$timewise
    tr <- list_de_test[[omic]]$training

    fid_col_tw <- .pick_required(tw, c("feature_ID", "feature", "Feature"), paste0(omic, "$timewise"))
    p_col_tw   <- .pick_required(tw, c("p_value","pval","P.Value","p"), paste0(omic, "$timewise"))
    fid_col_tr <- .pick_required(tr, c("feature_ID", "feature", "Feature"), paste0(omic, "$training"))

    pm_col_tr <- intersect(c("p_value_male","p_male","padj_male"), names(tr))
    pf_col_tr <- intersect(c("p_value_female","p_female","padj_female"), names(tr))

    tw_f <- tw %>% filter(.data[[p_col_tw]] <= p_timewise)

    if (length(pm_col_tr) && length(pf_col_tr)) {
      tr_f <- tr %>% filter(.data[[pm_col_tr[1]]] <= p_training | .data[[pf_col_tr[1]]] <= p_training)
      feats <- unique(c(tw_f[[fid_col_tw]], tr_f[[fid_col_tr]]))
    } else {
      feats <- unique(tw_f[[fid_col_tw]])
    }

    feats <- as.character(feats)

    # Special logic for Epigenetics: Restrict by distance to TSS and overlap with DE genes
    if (omic %in% c("RRBS", "ATAC_seq")) {
      if (nrow(epigenetic_feature_to_gene[epigenetic_feature_to_gene$Omic == omic,]) == 0) {
        stop("epigenetic_feature_to_gene[['", omic, "']] is missing")
      }
      sel <- epigenetic_feature_to_gene[epigenetic_feature_to_gene$Omic == omic,]

      sel <- sel %>%
        filter(feature_ID %in% feats) %>%
        filter(rat_gene_name %in% genes_to_keep)

      if (omic == "RRBS") {
        sel <- sel %>% filter(distance_from_tss >= rrbs_tss_window[1], distance_from_tss <= rrbs_tss_window[2])
      } else {
        sel <- sel %>% filter(distance_from_tss >= atac_tss_window[1], distance_from_tss <= atac_tss_window[2])
      }
      feats <- unique(as.character(sel$feature_ID))
    }
    else if(omic != 'Metabolites'){
      feats <- feats[feats %in% feature_to_gene$feature_ID[!is.na(feature_to_gene$rat_gene_name)]]
    }

    selected_features[[omic]] <- unique(feats)
  }

  # 3) Filter normalized matrices to finalized feature lists
  norm_data_filtered <- list()
  for (omic_name in names(list_norm_data)) {
    if (is.null(selected_features[[omic_name]])) next

    mat <- list_norm_data[[omic_name]]
    mat <- mat[rownames(mat) %in% selected_features[[omic_name]], , drop = FALSE]
    mat <- .as_num_mat(mat)
    mat <- stats::na.omit(mat) # Remove feature rows containing any NA before harmonizing samples.

    norm_data_filtered[[omic_name]] <- mat
  }

  if (!length(norm_data_filtered)) stop("No omics left after filtering.")

  # 4) Construct Metadata
  allSamples <- unique(unlist(lapply(norm_data_filtered, colnames)))
  allSamples <- as.character(allSamples)
  metadata <- tibble(Sample = allSamples)

  male_ids <- as.character(PHENO$bid[PHENO$sex == "male"])
  metadata <- metadata %>% mutate(Sex = ifelse(Sample %in% male_ids, "male", "female"))

  # Convert control groups (c*) to 0 and training labels (1w, 2w, 4w, 8w) to weeks.
  ph <- PHENO %>%
    transmute(Sample = as.character(bid), group_raw = as.character(group)) %>%
    distinct()

  metadata <- metadata %>%
    left_join(ph, by = "Sample") %>%
    mutate(
      group = substr(group_raw, 1, 1),
      group = ifelse(group == "c", "0", group),
      group = suppressWarnings(as.numeric(group))
    ) %>%
    dplyr::select(Sample, Sex, group) %>%
    arrange(Sex, group, Sample)

  # 5) Sample Filtering: Quality Control for missingness
  sample_presence <- sapply(allSamples, function(s) {
    sum(sapply(norm_data_filtered, function(mat) s %in% colnames(mat)))
  })

  total_omics <- length(norm_data_filtered)
  # Selection: Keep samples present in at least (N-1) views
  samples_to_keep <- names(sample_presence[sample_presence >= (total_omics - 1)])
  metadata <- metadata %>% filter(Sample %in% samples_to_keep)

  message(paste("Filtering:", length(allSamples) - length(samples_to_keep),
                "samples removed for missing > 1 omic."))

  # 6) Harmonize matrices and initialize MOFA
  listMOFA <- list()
  for (omic_name in names(norm_data_filtered)) {
    mat <- norm_data_filtered[[omic_name]]
    missingSamples <- metadata$Sample[!metadata$Sample %in% colnames(mat)]
    if (length(missingSamples)) {
      add <- matrix(NA_real_, nrow = nrow(mat), ncol = length(missingSamples),
                    dimnames = list(rownames(mat), missingSamples))
      mat <- cbind(mat, add)
    }
    mat <- mat[, metadata$Sample, drop = FALSE]
    colnames(mat) <- paste0("x", colnames(mat)) # Prefix to avoid numeric column name issues
    listMOFA[[omic_name]] <- mat
  }

  MOFAobject <- MOFA2::create_mofa(listMOFA, groups = metadata$Sex)

  # Set exercise timepoints as continuous covariates
  covariate <- metadata[, c('Sample', 'group')]
  covariate$covariate <- rep('Training', nrow(covariate))
  colnames(covariate)[1:2] <- c('sample', 'value')
  covariate$sample <- paste('x', covariate$sample, sep = '')
  MOFAobject <- MOFA2::set_covariates(MOFAobject, covariates = covariate)

  # 7) Export outputs
  bundle <- list(
    selected_features   = selected_features,
    norm_data_filtered  = norm_data_filtered,
    metadata            = as.data.frame(metadata),
    MOFAobject          = MOFAobject
  )

  if (save_inputs_rds) {
    safe_mkdir(dirname(inputs_rds_path))
    saveRDS(bundle, inputs_rds_path)
  }

  if (save_overview_png) {
    png(file.path(out_dir, overview_png_name),
        units = "in", width = overview_png_width, height = overview_png_height, res = overview_png_res)
    on.exit(grDevices::dev.off(), add = TRUE)
    print(MOFA2::plot_data_overview(MOFAobject, covariate = NULL))
  }

  invisible(bundle)
}

#' Fit a K/Seed Grid and Summarize MOFA Diagnostics
#'
#' @description
#' Train or reload sex-grouped MEFISTO models for each requested K and seed, then summarize
#' variance explained and threshold-based factor activity by sex and across both sexes.
#'
#' @details
#' R² values use percentage units. Shared activity means a factor passes the activity rule
#' in both sexes. These diagnostics summarize variation across seeds, rather than matching
#' individual factors across runs. Reusing HDF5 files does not verify whether their input
#' data or settings have changed.
#'
#' @param MOFAobject Initialized MOFA object with female/male groups and training
#'   covariates from prepare_input_for_MOFA().
#' @param K_grid Integer vector of requested factor counts.
#' @param seeds Integer vector of training seeds.
#' @param outdir Directory containing per-run HDF5 models and the metrics CSV; configured
#'   by PATH.MULTI_OMIC_RESULTS_MODEL.
#' @param maxiter Maximum number of training iterations.
#' @param stochastic Logical; forwarded to MOFA training options. Any incompatibility with
#'   MEFISTO is checked by MOFA2.
#' @param convergence_mode MOFA convergence mode, such as fast, medium, or slow.
#' @param scale_views Logical; scale the omic views before fitting.
#' @param use_basilisk Logical; run fitting in the MOFA2-managed Python environment.
#' @param per_view_thr_multi Minimum per-view variance explained (%) for a view to count as
#'   active.
#' @param total_thr_multi Minimum summed variance explained across views (%) for a factor
#'   active in at least two views.
#' @param single_view_strong Minimum variance explained (%) in any one view sufficient to
#'   retain a factor.
#' @param overwrite Logical; refit existing per-run model files. Set TRUE after changing
#'   input data or training settings.
#' @param save_csv Logical; write the metrics table to outdir/csv_name.
#' @param csv_name Filename of the sweep metrics CSV relative to outdir; defaults to
#'   the filename in MOFA_BATCH_METRICS_FILE. Per-run model filenames use
#'   MOFA_BATCH_MODEL_FILENAME_PATTERN from config/paths.R.
#' @param return_models Logical; include trained or reloaded models in a named list keyed
#'   by K/seed run ID.
#'
#' @return
#' Invisibly, a list with metrics and outdir. When return_models is TRUE, models contains
#' the per-run MOFA objects.
#' @md
run_k_factors <- function(
  MOFAobject,
  K_grid = 2:20,
  seeds  = 1:10,
  outdir = PATH.MULTI_OMIC_RESULTS_MODEL,
  maxiter = 1000,
  stochastic = FALSE,
  convergence_mode = "fast",
  scale_views = TRUE,
  use_basilisk = FALSE,
  per_view_thr_multi = 2,
  total_thr_multi    = 5,
  single_view_strong = 5,
  overwrite = FALSE,
  save_csv  = TRUE,
  csv_name  = basename(MOFA_BATCH_METRICS_FILE),
  return_models = FALSE
) {
  # Fit or reload each K/seed model, then summarize explained variance and factor activity.


  dir.create(outdir, recursive = TRUE, showWarnings = FALSE)
  run_summaries <- vector("list", length(K_grid) * length(seeds))
  models <- if (return_models) list() else NULL
  idx <- 0L

  for (K in K_grid) {
    for (sd in seeds) {
      idx <- idx + 1L
      run_id  <- sprintf("K%d_seed%d", K, sd)
      outfile <- file.path(outdir, sprintf(MOFA_BATCH_MODEL_FILENAME_PATTERN, K, sd))

      # Train model or load existing
      if (!file.exists(outfile) || overwrite) {
        m_in <- MOFAobject
        data_opts  <- MOFA2::get_default_data_options(m_in)
        data_opts$scale_views <- scale_views
        model_opts <- MOFA2::get_default_model_options(m_in)
        model_opts$num_factors <- K
        train_opts <- MOFA2::get_default_training_options(m_in)
        train_opts$maxiter <- maxiter
        train_opts$seed <- sd
        train_opts$convergence_mode <- convergence_mode
        train_opts$drop_factor_threshold <- 0
        train_opts$stochastic <- stochastic
        mefisto_opts <- MOFA2::get_default_mefisto_options(MOFAobject)
        mefisto_opts$model_groups <- FALSE

        m_prep <- MOFA2::prepare_mofa(m_in, data_options=data_opts,
                                      model_options=model_opts, training_options=train_opts, mefisto_options = mefisto_opts)
        m_fit <- MOFA2::run_mofa(m_prep, outfile = outfile, use_basilisk = use_basilisk)
      } else {
        m_fit <- MOFA2::load_model(outfile)
      }

      if (return_models) models[[run_id]] <- m_fit

      # Extract sex-specific variance and activity diagnostics.
      vx <- MOFA2::calculate_variance_explained(m_fit)
      # Variance matrices are grouped by the female/male labels in the input bundle.
      if (is.null(vx$r2_per_factor$female) || is.null(vx$r2_per_factor$male)) {
        stop("calculate_variance_explained() did not return vx$r2_per_factor$female/male. ",
             "Check your groups in create_mofa(groups=...).")
      }

      r2F <- as.matrix(vx$r2_per_factor$female)
      r2M <- as.matrix(vx$r2_per_factor$male)

      # align factors/views
      common_f <- intersect(rownames(r2F), rownames(r2M))
      common_v <- intersect(colnames(r2F), colnames(r2M))
      r2F <- r2F[common_f, common_v, drop = FALSE]
      r2M <- r2M[common_f, common_v, drop = FALSE]

      # combined rule uses max across sexes per view
      r2_comb  <- pmax(r2F, r2M)
      tot_comb <- rowSums(r2_comb, na.rm = TRUE)

      n_views_ge_thr <- rowSums(r2_comb >= per_view_thr_multi, na.rm = TRUE)
      keep_multi_all <- (n_views_ge_thr >= 2) & (tot_comb >= total_thr_multi)
      keep_single_all<- apply(r2_comb >= single_view_strong, 1, any)
      keep_flags_all <- keep_multi_all | keep_single_all
      n_active_all   <- sum(keep_flags_all)

      # per-sex
      n_views_F <- rowSums(r2F >= per_view_thr_multi, na.rm = TRUE)
      tot_F     <- rowSums(r2F, na.rm = TRUE)
      keep_F    <- ((n_views_F >= 2) & (tot_F >= total_thr_multi)) | apply(r2F >= single_view_strong, 1, any)
      n_active_female <- sum(keep_F)
      single_F <- apply(r2F >= single_view_strong, 1, any) & (n_views_F < 2)
      n_single_factor_F <- sum(single_F)

      n_views_M <- rowSums(r2M >= per_view_thr_multi, na.rm = TRUE)
      tot_M     <- rowSums(r2M, na.rm = TRUE)
      keep_M    <- ((n_views_M >= 2) & (tot_M >= total_thr_multi)) | apply(r2M >= single_view_strong, 1, any)
      n_active_male <- sum(keep_M)
      single_M <- apply(r2M >= single_view_strong, 1, any) & (n_views_M < 2)
      n_single_factor_M <- sum(single_M)

      n_active_shared <- sum(keep_F & keep_M)
      n_active_either <- sum(keep_F | keep_M)

      # totals and means
      tot_r2_sum   <- sum(r2F, na.rm = TRUE) + sum(r2M, na.rm = TRUE)
      n_views      <- ncol(r2F)
      mean_r2_all  <- tot_r2_sum / (n_views * 2)

      vF_per_view  <- colSums(r2F, na.rm = TRUE)
      vM_per_view  <- colSums(r2M, na.rm = TRUE)
      mean_r2_female <- mean(vF_per_view, na.rm = TRUE)
      mean_r2_male   <- mean(vM_per_view, na.rm = TRUE)

      run_summaries[[idx]] <- tibble(
        K = K, seed = sd,
        total_r2 = tot_r2_sum,
        mean_r2  = mean_r2_all,
        mean_r2_female = mean_r2_female,
        mean_r2_male   = mean_r2_male,
        n_active_all   = n_active_all,
        n_active_female = n_active_female,
        n_active_male   = n_active_male,
        n_active_shared = n_active_shared,
        n_active_either = n_active_either,
        n_single_factor_F = n_single_factor_F,
        n_single_factor_M = n_single_factor_M,
        model_file = outfile
      )
    }
  }

  metrics <- dplyr::bind_rows(run_summaries)
  if (save_csv) utils::write.csv(metrics, file.path(outdir, csv_name), row.names = FALSE)
  result <- list(metrics = metrics, outdir = outdir)
  if (return_models) result$models <- models
  invisible(result)
}

#' Plot the Saved MOFA K-Sweep Diagnostics
#'
#' @description
#' Read a sweep metrics CSV, compare variance explained and active/single-view factor
#' counts across seeds, and save a three-panel diagnostic figure.
#'
#' @param metrics_file Full path to the CSV returned by run_k_factors().
#' @param output_dir Default directory for the diagnostic PNG when output_file is NULL.
#' @param male_col Color for male-specific metrics.
#' @param female_col Color for female-specific metrics.
#' @param shared_color Color for factors active in both sexes.
#' @param selected_k Optional selected factor count to mark with a dotted vertical line.
#' @param output_file Optional full output PNG path; NULL uses the filename from
#'   MOFA_K_METRICS_PLOT_FILE under output_dir.
#'
#' @return
#' A patchwork object with mean R², active-factor, and single-view-factor boxplots. The PNG
#' is also saved.
#' @md
plot_mofa_k_metrics <- function(metrics_file,
                                output_dir,
                                male_col = "blue",
                                female_col = "red",
                                shared_color = 'grey50',
                                selected_k = NULL,
                                output_file = NULL) {

  # Read the saved sweep metrics and verify the columns required by all three panels.
  metrics <- utils::read.csv(metrics_file, stringsAsFactors = FALSE)
  required <- c("K", "n_active_male", "n_active_female", "n_active_shared",
                "mean_r2_male", "mean_r2_female", "n_single_factor_M", "n_single_factor_F")
  missing_columns <- setdiff(required, names(metrics))
  if (length(missing_columns)) {
    stop("Missing MOFA metric columns: ", paste(missing_columns, collapse = ", "))
  }
  metrics$K <- as.integer(metrics$K)
  k_breaks <- sort(unique(metrics$K))
  selected_k <- if (is.null(selected_k)) NA_integer_ else as.integer(selected_k)

  # Helper function to reshape specific metric columns into long format for ggplot
  reshape_metrics <- function(df, cols, sex_names, val_name) {
    do.call(rbind, lapply(1:length(cols), function(i) {
      data.frame(K = df$K, value = df[[cols[i]]], Sex = sex_names[i])
    })) |> setNames(c("K", val_name, "Sex"))
  }

  add_selected_k_line <- function(plot) {
    if (is.na(selected_k) || !selected_k %in% k_breaks) {
      return(plot)
    }

    plot +
      geom_vline(
        xintercept = selected_k,
        linetype = "dotted",
        linewidth = 0.7,
        color = "grey20"
      )
  }

  base_theme <- theme_minimal(base_size = 12) +
    theme(
      panel.grid.minor = element_blank(),
      axis.title.x = element_blank(),
      legend.position = "right"
    )

  # 2. Plot 1: Active Factors
  p1 <- ggplot(
        reshape_metrics(
          metrics,
          c('n_active_male', 'n_active_female', 'n_active_shared'),
          c('Male', 'Female', 'Male & female'),
          'n_active'
        ),
        aes(x = K, y = n_active, color = Sex, group = interaction(K, Sex))
      ) +
        geom_boxplot(outlier.size = 0.8, linewidth = 0.45) +
        scale_x_continuous(breaks = k_breaks) +
        scale_color_manual(values = c('Male' = male_col, 'Female' = female_col, 'Male & female' = shared_color)) +
        ylab('N active factors') +
        base_theme
  p1 <- add_selected_k_line(p1)

  # 3. Plot 2: Mean R2
  p2 <- ggplot(
        reshape_metrics(
          metrics,
          c('mean_r2_male', 'mean_r2_female'),
          c('Male', 'Female'),
          'mean_r2'
        ),
        aes(x = K, y = mean_r2, color = Sex, group = interaction(K, Sex))
      ) +
        geom_boxplot(outlier.size = 0.8, linewidth = 0.45) +
        scale_x_continuous(breaks = k_breaks) +
        scale_color_manual(values = c('Male' = male_col, 'Female' = female_col)) +
        ylab('Mean R2') +
        base_theme
  p2 <- add_selected_k_line(p2)

  # 4. Plot 3: factors active in only one view.
  p3 <- ggplot(
        reshape_metrics(
          metrics,
          c('n_single_factor_M', 'n_single_factor_F'),
          c('Male', 'Female'),
          'n_single_factor'
        ),
        aes(x = K, y = n_single_factor, color = Sex, group = interaction(K, Sex))
      ) +
        geom_boxplot(outlier.size = 0.8, linewidth = 0.45) +
        scale_x_continuous(breaks = k_breaks) +
        scale_color_manual(values = c('Male' = male_col, 'Female' = female_col)) +
        xlab('Number of requested factors (K)') +
        ylab('N single-view factors') +
        base_theme +
        theme(axis.title.x = element_text())
  p3 <- add_selected_k_line(p3)

  # 5. Combine and Save
  combined_plot <- p2 / p1 / p3 +
    patchwork::plot_annotation(
      caption = if (!is.na(selected_k) && selected_k %in% k_breaks) {
        paste0("Dotted line marks selected final model: K = ", selected_k)
      } else {
        NULL
      }
    )

  if (is.null(output_file)) output_file <- file.path(output_dir, basename(MOFA_K_METRICS_PLOT_FILE))
  dir.create(dirname(output_file), recursive = TRUE, showWarnings = FALSE)

  ggsave(output_file,
         plot = combined_plot, width = 6, height = 6, dpi = 300)

  return(combined_plot)
}

#' Train and Save the Selected Final MEFISTO Model
#'
#' @description
#' Apply the selected factor count and seed, scale views, and fit the temporal model with
#' at most 1000 iterations, slow convergence, no factor dropping, and non-stochastic
#' training.
#'
#' @details
#' MEFISTO group modeling is disabled and fitting uses the MOFA2-managed Python
#' environment. Slow convergence is a stopping criterion; it does not guarantee a global
#' ELBO optimum.
#'
#' @param MOFAobject Initialized MOFA object with sex groups and continuous training
#'   covariates.
#' @param outfile Full output HDF5 path; its parent directory is created if needed.
#' @param n_factors Selected number of latent factors.
#' @param seed Integer training seed for reproducibility.
#'
#' @return
#' The trained MOFA object returned by MOFA2::run_mofa(); its HDF5 file is written to
#' outfile.
#' @md
train_mofa_final <- function(MOFAobject, outfile, n_factors = 8, seed = 123) {
  # Apply the selected K and fixed training options, then save the fitted MEFISTO model.
  dir.create(dirname(outfile), recursive = TRUE, showWarnings = FALSE)

  data_opts  <- MOFA2::get_default_data_options(MOFAobject)
  model_opts <- MOFA2::get_default_model_options(MOFAobject)
  train_opts <- MOFA2::get_default_training_options(MOFAobject)
  mefisto_opts <- MOFA2::get_default_mefisto_options(MOFAobject)

  model_opts$num_factors <- n_factors
  train_opts$seed        <- seed
  train_opts$maxiter     <- 1000
  train_opts$convergence_mode <- 'slow'
  data_opts$scale_views  <- TRUE
  train_opts$drop_factor_threshold <- 0
  train_opts$stochastic <- FALSE
  mefisto_opts$model_groups <- FALSE

  MOFAobject <- MOFA2::prepare_mofa(MOFAobject, model_options = model_opts, training_options = train_opts, data_options = data_opts, mefisto_options = mefisto_opts)
  MOFA2::run_mofa(MOFAobject, outfile, use_basilisk = TRUE)
}
