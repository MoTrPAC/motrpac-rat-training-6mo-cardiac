# Mofa Features
# Reusable calculations and plotting; display selections are supplied by analysis callers.

#' Get Feature Weights
#' @description Checks if the feature loadings file exists. If not, calculates
#' loadings from the model, flips signs for specific factors based on
#' PARAM.MULTI_OMICS_FACTORS_TO_FLIP, joins with gene metadata, and saves.
#' @details Existing weights are reused unless
#'   `PARAM.MULTI_OMICS_MODEL_RERUN_MODEL` is TRUE. Recompute after changing the
#'   model or `PARAM.MULTI_OMICS_FACTORS_TO_FLIP`.
#'
#' @param model Trained MOFA object whose unscaled feature weights are extracted.
#' @param output_path TSV filename used to save and reload annotated feature weights.
#' @return A data.frame containing the feature loadings and metadata.
#' @md
get_feature_weights <- function(model, output_path) {
  if (!file.exists(output_path) | PARAM.MULTI_OMICS_MODEL_RERUN_MODEL == TRUE) {
    message("Generating feature weights from model...")

    # 1. Extract weights
    # Assumes get_weights is available (MOFA2)
    myFeatures <- MOFA2::get_weights(model,
      views = "all",
      factors = "all",
      scale = FALSE,
      as.data.frame = TRUE
    )

    # 2. Flip factors if specified in your configuration
    # This ensures biological consistency across different model runs
    myFeatures$value <- ifelse(
      myFeatures$factor %in% PARAM.MULTI_OMICS_FACTORS_TO_FLIP,
      -myFeatures$value,
      myFeatures$value
    )

    # 3. Rename and Join with Gene Metadata
    colnames(myFeatures)[1] <- "feature_ID"

    # Reuse the project mapping table when available.
    feature_to_gene <- if (exists("load_feature_to_gene_once", mode = "function")) {
      load_feature_to_gene_once()
    } else {
      read.table(PATH.FEATURE_TO_GENE_FILE, sep = "\t", header = TRUE)
    }

    myFeatures <- myFeatures %>%
      dplyr::left_join(feature_to_gene, by = "feature_ID") %>%
      dplyr::distinct()

    # 4. Save the result
    # Ensure the directory exists before writing
    if (!dir.exists(dirname(output_path))) {
      dir.create(dirname(output_path), recursive = TRUE)
    }

    write.table(myFeatures, output_path, sep = "\t", row.names = FALSE, quote = FALSE)
  } else {
    message("Loading existing feature weights file...")
    myFeatures <- read.table(output_path, sep = "\t", header = TRUE, check.names = FALSE)
  }

  return(myFeatures)
}

#' Feature Level Log2FC Factor Factor Correlation Plot
#' @description Generates sex-specific scatter plots comparing transcriptomic and
#' proteomic log2 fold changes at a selected time point. Genes are retained when
#' they are significantly correlated with the selected factor in the corresponding
#' sex. Selected genes can be labeled on the plot.
#' @param de_list_path Optional character path to differential-expression
#' results. Used only when `de_list` is not supplied.
#' @param de_list Optional nested differential-expression list already loaded
#' by `initialize_project_data()`.
#' @param selected_features Annotated feature-factor table with `feature_ID`,
#'   `factor`, `rat_gene_name`, and sex-specific correlation and adjusted p-value columns.
#' @param target_factor Character. Factor used to select significant genes.
#' @param tp Character. Time-point comparison group to plot.
#' @param genes_to_label Character vector. Gene names to label. Use `NULL` to
#' disable gene labels.
#' @param output_path Optional PNG filename; `NULL` skips file export.
#' @return A ggplot object.
#' @md
feature_level_log2FC_factor_factor_correlation_plot <- function(
  de_list_path = NULL,
  de_list = NULL,
  selected_features = NULL,
  target_factor = "Factor2",
  tp = "8w",
  genes_to_label = NULL,
  output_path = "Factor2_Sync_8w_quadrants.png"
) {
  # 1. Prepare Feature ID to Gene Name Mapping
  if (is.null(selected_features)) {
    stop("selected_features is required.", call. = FALSE)
  }

  mapping <- selected_features %>%
    dplyr::select(feature_ID, rat_gene_name) %>%
    dplyr::filter(!is.na(feature_ID), !is.na(rat_gene_name)) %>%
    dplyr::distinct()

  # 2. Identify Significant Genes for Each Sex
  sig_genes <- selected_features %>%
    dplyr::filter(factor == target_factor, !is.na(rat_gene_name)) %>%
    dplyr::group_by(rat_gene_name) %>%
    dplyr::summarise(
      is_sig_female = any(
        female_padj <= 0.05 & abs(female_correlation) >= 0.4,
        na.rm = TRUE
      ),
      is_sig_male = any(
        male_padj <= 0.05 & abs(male_correlation) >= 0.4,
        na.rm = TRUE
      ),
      .groups = "drop"
    )

  # 3. Reuse Gene-Level Differential-Expression Results
  if (is.null(de_list)) {
    if (is.null(de_list_path)) {
      stop("Provide either de_list or de_list_path.", call. = FALSE)
    }
    de_list <- qread_once(de_list_path)
  }

  rna_de <- de_list$Transcriptomic$timewise %>%
    dplyr::filter(comparison_group == tp) %>%
    dplyr::inner_join(mapping, by = "feature_ID") %>%
    dplyr::select(rat_gene_name, sex, rna_logFC = logFC) %>%
    dplyr::filter(!is.na(rna_logFC)) %>%
    dplyr::group_by(rat_gene_name, sex) %>%
    dplyr::slice_max(abs(rna_logFC), n = 1, with_ties = FALSE) %>%
    dplyr::ungroup()

  prot_de <- de_list$Proteomic$timewise %>%
    dplyr::filter(comparison_group == tp) %>%
    dplyr::inner_join(mapping, by = "feature_ID") %>%
    dplyr::select(rat_gene_name, sex, prot_logFC = logFC) %>%
    dplyr::filter(!is.na(prot_logFC)) %>%
    dplyr::group_by(rat_gene_name, sex) %>%
    dplyr::slice_max(abs(prot_logFC), n = 1, with_ties = FALSE) %>%
    dplyr::ungroup()

  # 4. Join Omics and Determine Directional Consistency
  plot_data <- dplyr::inner_join(
    rna_de,
    prot_de,
    by = c("rat_gene_name", "sex")
  ) %>%
    dplyr::inner_join(sig_genes, by = "rat_gene_name") %>%
    dplyr::filter(
      (sex == "female" & is_sig_female) |
        (sex == "male" & is_sig_male)
    ) %>%
    dplyr::mutate(
      consistency = dplyr::case_when(
        sign(rna_logFC) == sign(prot_logFC) ~ "Consistent",
        TRUE ~ "Inconsistent"
      )
    )

  # 5. Report Shared Gene Counts
  counts <- plot_data %>%
    dplyr::group_by(sex) %>%
    dplyr::summarise(
      unique_genes = dplyr::n_distinct(rat_gene_name),
      .groups = "drop"
    )

  cat(
    "\n--- Unique Shared Genes (RNA + Protein) at ",
    tp,
    " ---\n",
    sep = ""
  )
  print(counts)
  cat("--------------------------------------------------\n")

  # 6. Select Requested Gene Labels
  top_labels <- plot_data %>%
    dplyr::filter(
      !is.null(genes_to_label),
      rat_gene_name %in% genes_to_label
    )

  if (!is.null(genes_to_label)) {
    missing_labels <- setdiff(genes_to_label, unique(top_labels$rat_gene_name))

    if (length(missing_labels) > 0) {
      warning(
        "The following requested genes are absent after filtering and cannot ",
        "be labeled: ",
        paste(missing_labels, collapse = ", ")
      )
    }
  }

  # 7. Build Plot
  p <- ggplot2::ggplot(
    plot_data,
    ggplot2::aes(x = rna_logFC, y = prot_logFC)
  ) +
    ggplot2::geom_hline(
      yintercept = 0,
      linetype = "dashed",
      color = "grey80"
    ) +
    ggplot2::geom_vline(
      xintercept = 0,
      linetype = "dashed",
      color = "grey80"
    ) +
    ggplot2::geom_point(
      ggplot2::aes(color = consistency),
      alpha = 0.5,
      size = 1.8
    ) +
    ggplot2::scale_color_manual(
      values = c(
        "Consistent" = "#2166ac",
        "Inconsistent" = "#b2182b"
      )
    ) +
    ggplot2::geom_smooth(
      method = "lm",
      color = "black",
      fill = "grey90",
      linewidth = 0.8
    ) +
    ggrepel::geom_label_repel(
      data = top_labels,
      ggplot2::aes(label = rat_gene_name),
      size = 4.5,
      fontface = "italic",
      fill = "white",
      label.size = 0.2,
      label.padding = grid::unit(0.15, "lines"),
      segment.color = "grey30",
      segment.size = 0.4,
      min.segment.length = 0,
      box.padding = 0.6,
      point.padding = 0.4,
      max.overlaps = Inf,
      force = 2.5
    ) +
    ggpubr::stat_cor(
      method = "pearson",
      ggplot2::aes(
        label = after_stat(paste(r.label, p.label, sep = "\n"))
      ),
      output.type = "text",
      color = "black",
      fontface = "bold",
      label.x.npc = "left",
      size = 5
    ) +
    ggplot2::facet_wrap(~sex) +
    ggplot2::theme_classic(base_size = 14) +
    ggplot2::theme(
      strip.background = ggplot2::element_blank(),
      strip.text = ggplot2::element_text(face = "bold", size = 16),
      legend.position = "none"
    ) +
    ggplot2::labs(
      x = expression(Transcriptomic ~ log[2] * FC),
      y = expression(Proteomic ~ log[2] * FC)
    )

  # 8. Save and Return
  if (!is.null(output_path)) {
    output_folder <- dirname(output_path)

    if (!dir.exists(output_folder)) {
      dir.create(output_folder, recursive = TRUE)
    }

    ggplot2::ggsave(
      filename = output_path,
      plot = p,
      device = "png",
      width = 10,
      height = 5,
      units = "in",
      dpi = 600
    )
  }

  return(p)
}

#' Select Features by Cumulative Absolute MOFA Weight
#' @description Within each factor and view, retain the smallest ranked set reaching
#' the requested fraction of total absolute weight. Preserve the original ranking,
#' tie handling, view labels and selected-table columns used for correlations.
#' @param features_weights Table with feature_ID, factor, value and raw view columns.
#' @param cum_pct Fraction of cumulative absolute weight to retain.
#' @param omic_renaming Optional mapping of raw view names to display names.
#' @return Selected feature-weight table; no exploratory plots or files are created.
select_mofa_features_by_weight <- function(
    features_weights, cum_pct = 0.50, omic_renaming = NULL) {
  # 1. Input check
  req_fw <- c("feature_ID", "factor", "value", "view")
  if (!all(req_fw %in% colnames(features_weights))) {
    stop("features_weights must contain columns: ", paste(req_fw, collapse = ", "))
  }
  if (!is.numeric(cum_pct) || length(cum_pct) != 1 || cum_pct <= 0 || cum_pct > 1) {
    stop("cum_pct must be a single numeric value in (0, 1].")
  }

  # 2. Handle default parameters (colors and renaming)
  if (is.null(omic_renaming)) {
    omic_renaming <- c(
      Transcriptomic   = "Transcripts",
      ATAC_seq         = "Chromatin peaks",
      RRBS             = "Methylation sites",
      Proteomic        = "Proteins",
      Acetylation      = "Acetylation sites",
      Phosphorylation  = "Phosphosites",
      Ubiquitination   = "Ubiquitination sites",
      Metabolites      = "Metabolites"
    )
  }
  # 3. Pre-process data and rename views
  fw <- features_weights |>
    dplyr::select("feature_ID", "factor", "value", "view") |>
    dplyr::mutate(
      view_raw = .data$view,
      view_tmp = dplyr::recode(.data$view, !!!omic_renaming), # unmatched -> NA
      view = dplyr::coalesce(.data$view_tmp, .data$view_raw),
      abs_value = abs(.data$value)
    ) |>
    dplyr::select(-dplyr::all_of("view_tmp"))

  # 4. Calculate cumulative mass selection per factor/view
  fw2 <- fw |>
    dplyr::group_by(.data$factor, .data$view) |>
    dplyr::arrange(dplyr::desc(.data$abs_value), .by_group = TRUE) |>
    dplyr::mutate(
      total_abs = sum(.data$abs_value, na.rm = TRUE),
      cum_abs = cumsum(.data$abs_value),
      cum_frac = dplyr::if_else(.data$total_abs > 0, .data$cum_abs / .data$total_abs, 0),
      k = {
        idx <- which(.data$cum_frac >= cum_pct)
        if (length(idx) == 0) NA_integer_ else idx[1]
      },
      selected = !is.na(.data$k) & dplyr::row_number() <= .data$k
    ) |>
    dplyr::ungroup()

  # 6. Extract selected features table
  selected_tbl <- fw2 |>
    dplyr::filter(.data$selected) |>
    dplyr::arrange(.data$view, .data$factor, dplyr::desc(.data$abs_value)) |>
    dplyr::select(
      "feature_ID", "factor", "view", "view_raw",
      "value", "abs_value", "total_abs", "cum_abs", "cum_frac"
    )

  selected_tbl
}

#' Compute Sex-Specific Feature–Factor Correlations
#' @description Validates MOFA factor loadings by calculating the correlation
#' between raw normalized feature expression/abundance and the corresponding
#' factor scores. Correlations are calculated separately for males and females
#' to identify sex-specific associations.
#' @param selected_table Selected feature-weight table from select_mofa_features_by_weight().
#' @param factors_samples_path TSV filename containing sample IDs, sex, factor, and loading values.
#' @param list_norm_data_path Optional character path to the normalized-data
#' `.qs` file. Used only when `list_norm_data` is not supplied.
#' @param list_norm_data Optional normalized-data list already loaded by
#' `initialize_project_data()`.
#' @param sex_col Character. Column name for sex/grouping (default "group").
#' @param sample_col Character. Column name for sample IDs (default "sample").
#' @param factor_col Character. Column name for factors (default "factor").
#' @param score_col Character. Column name for factor scores (default "value").
#' @param views_col Character. Column name for the raw view names (default "view_raw").
#' @param feature_col Character. Column name for feature IDs (default "feature_ID").
#' @param method Correlation method passed to `stats::cor.test()`. The historical
#'   function name is retained; both Pearson and rank correlations are supported.
#' @param min_n Integer. Minimum number of overlapping samples required to compute correlation.
#' @param verbose Logical. If TRUE, prints warnings for missing views.
#' @return A data.frame updated with male/female correlation coefficients, p-values, and sample sizes (n).
#' @md
compute_spearman_correlation <- function(selected_table,
                                         factors_samples_path,
                                         list_norm_data_path = NULL,
                                         list_norm_data = NULL,
                                         sex_col = "group",
                                         sample_col = "sample",
                                         factor_col = "factor",
                                         score_col = "value",
                                         views_col = "view_raw",
                                         feature_col = "feature_ID",
                                         method = "spearman",
                                         min_n = 5,
                                         verbose = TRUE) {
  # 1. Load factor scores and reuse normalized matrices
  factors_samples <- read.table(factors_samples_path, sep = "\t", header = TRUE)
  if (is.null(list_norm_data)) {
    if (is.null(list_norm_data_path)) {
      stop("Provide either list_norm_data or list_norm_data_path.", call. = FALSE)
    }
    list_norm_data <- qread_once(list_norm_data_path)
  }

  # 2. Namespace and Column Validation
  stopifnot(requireNamespace("dplyr", quietly = TRUE))
  stopifnot(requireNamespace("purrr", quietly = TRUE))
  stopifnot(requireNamespace("tibble", quietly = TRUE))

  req_sel <- c(feature_col, factor_col, views_col)
  miss_sel <- setdiff(req_sel, colnames(selected_table))
  if (length(miss_sel) > 0) stop("selected_table missing columns: ", paste(miss_sel, collapse = ", "))

  req_fs <- c(sample_col, factor_col, score_col, sex_col)
  miss_fs <- setdiff(req_fs, colnames(factors_samples))
  if (length(miss_fs) > 0) stop("factors_samples missing columns: ", paste(miss_fs, collapse = ", "))

  # 3. Standardize Input Data for Processing
  sel <- selected_table %>%
    dplyr::mutate(
      .feature = as.character(.data[[feature_col]]),
      .factor  = as.character(.data[[factor_col]]),
      .view    = as.character(.data[[views_col]])
    )

  fs <- factors_samples %>%
    dplyr::mutate(
      .sample = as.character(.data[[sample_col]]),
      .factor = as.character(.data[[factor_col]]),
      .sex    = as.character(.data[[sex_col]]),
      .score  = as.numeric(.data[[score_col]])
    )

  # 4. Pre-split Factor Scores by Factor/Sex for Efficiency
  fs_split <- fs %>%
    dplyr::filter(.sex %in% c("male", "female")) %>%
    dplyr::group_by(.factor, .sex) %>%
    dplyr::summarise(
      samples = list(.sample),
      scores  = list(.score),
      .groups = "drop"
    )

  # 5. Internal Helper: Compute Correlation for a Single Feature vs Factor Score
  cor_one <- function(x_named, sex, factor_name) {
    row <- fs_split %>% dplyr::filter(.factor == factor_name, .sex == sex)
    if (nrow(row) == 0) {
      return(list(cor = NA_real_, p = NA_real_, n = 0L))
    }

    samp <- row$samples[[1]]
    z <- row$scores[[1]]

    common <- intersect(names(x_named), samp)
    if (length(common) < min_n) {
      return(list(cor = NA_real_, p = NA_real_, n = length(common)))
    }

    x <- as.numeric(x_named[common])

    z_named <- stats::setNames(z, samp)
    z2 <- as.numeric(z_named[common])

    ok <- is.finite(x) & is.finite(z2)
    n_ok <- sum(ok)
    if (n_ok < min_n) {
      return(list(cor = NA_real_, p = NA_real_, n = n_ok))
    }

    if (n_ok < 3) {
      return(list(cor = NA_real_, p = NA_real_, n = n_ok))
    }

    ct <- suppressWarnings(
      stats::cor.test(
        x[ok], z2[ok],
        method = method,
        exact = FALSE
      )
    )

    list(
      cor = as.numeric(ct$estimate),
      p   = as.numeric(ct$p.value),
      n   = as.integer(n_ok)
    )
  }

  # 6. Iterate through Views and Features to Calculate Correlations
  out <- sel %>%
    dplyr::group_by(.view) %>%
    dplyr::group_modify(function(df_view, key) {
      view_name <- key$.view

      if (!view_name %in% names(list_norm_data)) {
        if (verbose) message("View not found in list_norm_data: ", view_name, " (setting NA correlations)")
        df_view$male_correlation <- NA_real_
        df_view$female_correlation <- NA_real_
        df_view$n_male <- 0L
        df_view$n_female <- 0L
        return(df_view)
      }

      # Extract matrix once per view for speed
      mat <- list_norm_data[[view_name]]
      mat <- as.matrix(mat)

      if (is.null(rownames(mat)) || is.null(colnames(mat))) {
        stop("Normalized matrix for view '", view_name, "' must have rownames=features and colnames=samples.")
      }

      # Map over each feature and factor pair within the view
      res <- purrr::pmap_dfr(
        list(df_view$.feature, df_view$.factor),
        function(feat, fac) {
          if (!feat %in% rownames(mat)) {
            return(tibble::tibble(
              male_correlation = NA_real_,
              female_correlation = NA_real_,
              n_male = 0L,
              n_female = 0L
            ))
          }

          x <- mat[feat, , drop = TRUE]
          x_named <- stats::setNames(as.numeric(x), colnames(mat))

          # Run correlation for both sexes
          male <- cor_one(x_named, sex = "male", factor_name = fac)
          fem <- cor_one(x_named, sex = "female", factor_name = fac)

          tibble::tibble(
            male_correlation   = male$cor,
            male_pvalue        = male$p,
            female_correlation = fem$cor,
            female_pvalue      = fem$p,
            n_male             = as.integer(male$n),
            n_female           = as.integer(fem$n)
          )
        }
      )

      dplyr::bind_cols(df_view, res)
    }) %>%
    dplyr::ungroup()

  # 7. Final Cleanup and Output
  out %>%
    dplyr::select(-.feature, -.factor, -.view)
}

#' Assign Sex-Specific Feature Concordance Tiers
#'
#' @description
#' Score feature trajectories against each factor at its active timepoints.
#' Active timepoints pass either a standardized adjacent-loading-change cutoff
#' or an absolute median-loading change from SED. Feature movements are measured
#' in SD units using all available samples within sex.
#'
#' @details
#' Tier 2 requires consistent alignment or anti-alignment with the factor at
#' every active timepoint and sufficient feature movement relative to SED or
#' the preceding timepoint. Tier 3 additionally passes a training p-value test;
#' tier 4 passes a timewise test at one or more active timepoints. Other features
#' receive tier 1. Changing cutoffs or inputs requires `rerun = TRUE`.
#'
#' @param selected_features Feature-factor correlation table with `feature_ID`,
#'   `factor`, and `view_raw`; original correlation and annotation columns are preserved.
#' @param myFactors Data.frame. Factor latent values with 'Sex', 'factor', 'group', and 'value'.
#' @param path_list_norm_data Optional character path to the normalized-data `.qs`
#' file. Used only when `list_norm_data` is not supplied.
#' @param list_norm_data Optional normalized-data list already loaded by
#' `initialize_project_data()`.
#' @param path_list_de_test Optional character path to the differential-analysis
#' `.qs` file. Used only when `list_de_test` is not supplied.
#' @param list_de_test Optional differential-analysis list already loaded by
#' `initialize_project_data()`.
#' @param path_to_save TSV filename for saving or reloading the scored feature table.
#' @param factor_z_cutoff Threshold applied to standardized adjacent factor changes
#'   or absolute median factor changes from SED (default 1.2).
#' @param feature_move_cutoff Minimum absolute feature movement in SD units
#'   relative to SED or the preceding timepoint (default 0.5).
#' @param p_val_cutoff Numeric. Alpha threshold for timewise and training p-values (default 0.05).
#' @param rerun Logical. If FALSE, loads existing file at path_to_save if it exists (default FALSE).
#'
#' @return A Data.frame containing the original features with added 'female_tier' and 'male_tier' columns.
#' @export
#' @md
compute_mofa_tier_scores <- function(selected_features,
                                     myFactors,
                                     path_list_norm_data = NULL,
                                     path_list_de_test = NULL,
                                     path_to_save,
                                     factor_z_cutoff = 1.2,
                                     feature_move_cutoff = 0.5,
                                     p_val_cutoff = 0.05,
                                     rerun = FALSE,
                                     list_norm_data = NULL,
                                     list_de_test = NULL) {
  # --- 0. Setup and IO ---
  if (!rerun && file.exists(path_to_save)) {
    message("Loading existing score table from: ", path_to_save)
    return(utils::read.table(path_to_save, sep = "\t", header = TRUE, check.names = FALSE))
  }

  # --- 1. Factor Kinetic Analysis ---
  # Identify windows where the Factor shows significant kinetic shifts.
  message("Calculating Kinetic Factor Activity...")
  tps_ordered <- c("0", "1", "2", "4", "8")

  factor_kinetics <- myFactors %>%
    dplyr::group_by(Sex, factor, group) %>%
    dplyr::summarise(med_f = stats::median(value, na.rm = TRUE), .groups = "drop") %>%
    dplyr::mutate(group = factor(group, levels = tps_ordered)) %>%
    dplyr::arrange(Sex, factor, group) %>%
    dplyr::group_by(Sex, factor) %>%
    dplyr::mutate(
      diff_prev = med_f - dplyr::lag(med_f),
      diff_sed  = med_f - dplyr::first(med_f),
      z_delta   = (diff_prev - mean(diff_prev, na.rm = TRUE)) / (stats::sd(diff_prev, na.rm = TRUE) + 1e-6)
    ) %>%
    dplyr::filter(group != "0" & (abs(z_delta) >= factor_z_cutoff | abs(diff_sed) >= factor_z_cutoff)) %>%
    dplyr::select(Sex, factor, group, diff_sed)

  factor_kinetics_list <- split(factor_kinetics, list(factor_kinetics$Sex, factor_kinetics$factor))

  # --- 2. Data reuse and P-value indexing ---
  message("Preparing normalized data and DE results...")
  if (is.null(list_norm_data)) {
    if (is.null(path_list_norm_data)) {
      stop("Provide either list_norm_data or path_list_norm_data.", call. = FALSE)
    }
    list_norm_data <- qread_once(path_list_norm_data)
  }
  if (is.null(list_de_test)) {
    if (is.null(path_list_de_test)) {
      stop("Provide either list_de_test or path_list_de_test.", call. = FALSE)
    }
    list_de_test <- qread_once(path_list_de_test)
  }

  prep_p_mats <- function(de_list, view) {
    # Timewise P-values
    tp_p_df <- de_list[[view]]$timewise %>%
      dplyr::mutate(key = paste(sex, stringr::str_remove(comparison_group, "w"), sep = "_")) %>%
      dplyr::select(feature_ID, key, p_value) %>%
      dplyr::group_by(feature_ID, key) %>%
      dplyr::slice_head(n = 1) %>%
      dplyr::ungroup() %>%
      tidyr::pivot_wider(names_from = key, values_from = p_value) %>%
      as.data.frame()

    rownames(tp_p_df) <- make.unique(as.character(tp_p_df$feature_ID))
    tp_p_mat <- as.matrix(tp_p_df[, -1, drop = FALSE])

    # Training P-values
    train_p_df <- de_list[[view]]$training %>%
      dplyr::select(feature_ID, p_value_female, p_value_male) %>%
      dplyr::rename(female = p_value_female, male = p_value_male) %>%
      dplyr::group_by(feature_ID) %>%
      dplyr::slice_head(n = 1) %>%
      dplyr::ungroup() %>%
      as.data.frame()

    rownames(train_p_df) <- make.unique(as.character(train_p_df$feature_ID))
    train_p_mat <- as.matrix(train_p_df[, -1, drop = FALSE])

    return(list(tp = tp_p_mat, train = train_p_mat))
  }

  # --- 3. Vectorized Tier Scoring ---
  all_results <- list()

  for (v in unique(selected_features$view_raw)) {
    message("Processing View: ", v)
    mat <- as.matrix(list_norm_data[[v]])
    p_mats <- prep_p_mats(list_de_test, v)

    for (s in c("female", "male")) {
      s_meta <- myFactors %>%
        dplyr::filter(Sex == s) %>%
        dplyr::filter(Sample %in% colnames(mat))
      if (nrow(s_meta) == 0) next

      view_feats <- selected_features %>%
        dplyr::filter(view_raw == v) %>%
        dplyr::pull(feature_ID) %>%
        unique()
      s_feats <- intersect(view_feats, rownames(mat))
      if (length(s_feats) == 0) next

      current_samples <- as.character(s_meta$Sample)

      # --- 3a. Normalization and Delta Calculations ---
      row_means <- matrixStats::rowMeans2(mat[s_feats, current_samples, drop = FALSE], na.rm = TRUE)
      row_sds <- matrixStats::rowSds(mat[s_feats, current_samples, drop = FALSE], na.rm = TRUE) + 1e-9

      view_meds_z <- sapply(tps_ordered, function(tp) {
        tp_samples <- as.character(s_meta$Sample[s_meta$group == tp])
        if (length(tp_samples) == 0) {
          return(rep(NA, length(s_feats)))
        }
        (matrixStats::rowMedians(mat[s_feats, tp_samples, drop = FALSE], na.rm = TRUE) - row_means) / row_sds
      })
      rownames(view_meds_z) <- s_feats

      move_sed_z <- view_meds_z[, 2:5, drop = FALSE] - view_meds_z[, 1]
      move_prev_z <- view_meds_z[, 2:5, drop = FALSE] - view_meds_z[, 1:4, drop = FALSE]

      view_sex_factors <- selected_features %>%
        dplyr::filter(view_raw == v) %>%
        dplyr::pull(factor) %>%
        unique()

      for (fac in view_sex_factors) {
        target_df <- factor_kinetics_list[[paste(s, fac, sep = ".")]]
        if (is.null(target_df) || nrow(target_df) == 0) next

        avail_tps <- intersect(as.character(target_df$group), colnames(move_sed_z))
        if (length(avail_tps) == 0) next

        # --- 3b. Trend Consistency Calculation ---
        # Get factor movement signs
        f_signs <- sign(target_df$diff_sed[match(avail_tps, target_df$group)])
        f_signs_mat <- matrix(f_signs, nrow = length(s_feats), ncol = length(avail_tps), byrow = TRUE)

        # Feature movement signs
        feat_signs <- sign(move_sed_z[s_feats, avail_tps, drop = FALSE])

        # Calculate consistency: abs(sum of sign products) == number of timepoints
        # This allows for both 1 (perfectly in-phase) and -1 (perfectly out-of-phase)
        consistency_val <- abs(matrixStats::rowSums2(feat_signs * f_signs_mat, na.rm = TRUE))
        trend_consistent <- consistency_val == length(avail_tps)

        # Magnitude check: Must still move enough to be considered a real signal
        mag_match <- matrixStats::rowAlls(
          (abs(move_sed_z[s_feats, avail_tps, drop = FALSE]) >= feature_move_cutoff) |
            (abs(move_prev_z[s_feats, avail_tps, drop = FALSE]) >= feature_move_cutoff),
          na.rm = TRUE
        )

        all_match <- trend_consistent & mag_match

        # --- 3c. P-value Checks ---
        pass_train_vec <- logical(length(s_feats))
        names(pass_train_vec) <- s_feats
        train_overlap <- intersect(s_feats, rownames(p_mats$train))
        if (length(train_overlap) > 0) pass_train_vec[train_overlap] <- p_mats$train[train_overlap, s] <= p_val_cutoff

        pass_time_vec <- logical(length(s_feats))
        names(pass_time_vec) <- s_feats
        sig_keys <- paste(s, avail_tps, sep = "_")
        valid_keys <- intersect(sig_keys, colnames(p_mats$tp))
        valid_feats_p <- intersect(s_feats, rownames(p_mats$tp))
        if (length(valid_keys) > 0 && length(valid_feats_p) > 0) {
          pass_time_vec[valid_feats_p] <- matrixStats::rowAnys(p_mats$tp[valid_feats_p, valid_keys, drop = FALSE] <= p_val_cutoff, na.rm = TRUE)
        }

        # --- 3d. Final Tier Assignment ---
        tiers <- rep(1, length(s_feats))
        tiers[all_match] <- 2
        tiers[all_match & (pass_train_vec | pass_time_vec)] <- 3
        tiers[all_match & pass_time_vec] <- 4

        all_results[[paste(v, s, fac, sep = "_")]] <- data.table::data.table(
          feature_ID = s_feats, factor = fac, Sex = s, tier = tiers
        )
      }
    }
  }

  # --- 4. Assemble Final Table ---
  message("Compiling final tiered table...")
  res_df <- data.table::rbindlist(all_results)
  res_df$Sex <- factor(res_df$Sex, levels = c("female", "male"))

  final_output <- selected_features %>%
    dplyr::left_join(res_df, by = c("feature_ID", "factor")) %>%
    tidyr::pivot_wider(names_from = Sex, values_from = tier, names_glue = "{Sex}_tier", values_fill = 1) %>%
    dplyr::select(-any_of("NA_tier"))

  utils::write.table(final_output, path_to_save, sep = "\t", row.names = FALSE, quote = FALSE)
  return(final_output)
}

#' Plot Individual Factor/Sex Feature Trajectories
#' @description Draw one panel per factor and sex using the original feature filters,
#' normalization, consensus mean/SD, feature-opacity rules and count labels.
#' Each feature is standardized across all samples in its normalized matrix;
#' these are not SED-referenced z-scores. No combined grids are generated.
#' @param top_features_df Feature-factor correlation table.
#' @param individual_plot_folder Directory for FactorN_F.png and FactorN_M.png panels.
#' @param path_list_norm_data Optional normalized-data QS path.
#' @param norm_data_list Optional normalized-data list already in memory.
#' @param cor_cutoff,padj_cutoff Sex-specific feature association thresholds.
#' @param min_features Minimum features per factor, sex and weight direction.
#' @param female_color,male_color Consensus trajectory colors.
#' @param individual_fig_width,individual_fig_height Panel dimensions in inches.
#' @param count_label_size Text size for direction-specific feature counts.
#' @param overwrite Logical; replace existing panels only when TRUE.
#' @return Invisibly, panel filenames. Existing panels are preserved by default.
plot_individual_feature_trends <- function(
    top_features_df, individual_plot_folder,
    path_list_norm_data = NULL, norm_data_list = NULL,
    cor_cutoff = 0.4, padj_cutoff = 0.05, min_features = 5,
    female_color = "#D73027", male_color = "#1F78B4",
    individual_fig_width = 3.2, individual_fig_height = 2.8,
    count_label_size = 3.8, overwrite = FALSE) {
  # --- 1. Reuse normalized data and create metadata ---
  if (is.null(norm_data_list)) {
    if (is.null(path_list_norm_data)) {
      stop("Provide either norm_data_list or path_list_norm_data.", call. = FALSE)
    }
    norm_data_list <- qread_once(path_list_norm_data)
  }

  allSamples <- unique(unlist(lapply(norm_data_list, colnames)))
  metadata <- data.frame(Sample = allSamples)
  metadata$Sex <- ifelse(metadata$Sample %in% PHENO$bid[PHENO$sex == "male"], "male", "female")
  myPHENO <- PHENO[, c("bid", "group")]
  colnames(myPHENO)[1] <- "Sample"
  myPHENO$Sample <- as.character(myPHENO$Sample)
  metadata <- unique(dplyr::left_join(metadata, myPHENO, by = "Sample"))

  meta_clean <- metadata %>%
    dplyr::mutate(
      Sample = as.character(Sample),
      group_clean = dplyr::if_else(group == "control", "SED", group),
      weeks_numeric = dplyr::case_when(
        group_clean == "SED" ~ 0,
        group_clean == "1w" ~ 1,
        group_clean == "2w" ~ 2,
        group_clean == "4w" ~ 4,
        group_clean == "8w" ~ 8,
        TRUE ~ as.numeric(gsub("w", "", group_clean))
      )
    )

  # --- 2. Sex-specific threshold filtering ---
  features_male <- top_features_df %>%
    dplyr::filter(male_padj <= padj_cutoff, abs(male_correlation) >= cor_cutoff) %>%
    dplyr::mutate(Sex_Assigned = "male")

  features_female <- top_features_df %>%
    dplyr::filter(female_padj <= padj_cutoff, abs(female_correlation) >= cor_cutoff) %>%
    dplyr::mutate(Sex_Assigned = "female")

  # Clean direction signs, order factors strictly 1-7, and apply size limits
  factor_features <- dplyr::bind_rows(features_male, features_female) %>%
    dplyr::mutate(
      view = trimws(view),
      Direction_Raw = dplyr::if_else(value >= 0, "(+)", "(-)"),
      Direction = factor(Direction_Raw, levels = c("(+)", "(-)")),
      Factor_Order = factor(factor, levels = paste0("Factor", 1:7)),
      Sex_Assigned = factor(Sex_Assigned, levels = c("female", "male"))
    ) %>%
    dplyr::group_by(Sex_Assigned, Factor_Order, Direction) %>%
    dplyr::filter(dplyr::n() >= min_features) %>%
    dplyr::ungroup() %>%
    dplyr::select(feature_ID, view, Direction, factor, Factor_Order, Sex_Assigned) %>%
    dplyr::distinct()

  if (nrow(factor_features) == 0) {
    stop("No feature groups met the feature selection metrics and minimum count thresholds.")
  }

  # --- 3. Dynamic omic view mapping ---
  clean_to_raw_map <- names(PARAM.OMIC_NAME)
  names(clean_to_raw_map) <- PARAM.OMIC_NAME
  view_to_list_map <- c(clean_to_raw_map, setNames(names(PARAM.OMIC_NAME), names(PARAM.OMIC_NAME)))

  # --- 4. Matrix row extractions & normalization ---
  extracted_data <- list()
  for (i in 1:nrow(factor_features)) {
    feat_id <- factor_features$feature_ID[i]
    view_name <- factor_features$view[i]
    target_sex <- factor_features$Sex_Assigned[i]
    list_key <- view_to_list_map[[view_name]]

    omic_matrix <- norm_data_list[[list_key]]

    if (!is.null(omic_matrix) && feat_id %in% rownames(omic_matrix)) {
      raw_vals <- as.numeric(omic_matrix[feat_id, ])
      val_names <- colnames(omic_matrix)

      if (all(is.na(raw_vals))) next
      feat_sd <- sd(raw_vals, na.rm = TRUE)

      if (!is.na(feat_sd) && feat_sd > 0) {
        z_vals <- (raw_vals - mean(raw_vals, na.rm = TRUE)) / feat_sd
        names(z_vals) <- val_names

        extracted_data[[paste0(feat_id, "_", target_sex, "_", i)]] <- tibble::tibble(
          feature_ID   = feat_id,
          Sample       = names(z_vals),
          Z_Score      = as.numeric(z_vals),
          Direction    = factor_features$Direction[i],
          Factor_Order = factor_features$Factor_Order[i],
          Sex_Assigned = target_sex
        )
      }
    }
  }

  # --- 5. Downstream integration and profile compilations ---
  plot_df <- dplyr::bind_rows(extracted_data) %>%
    dplyr::inner_join(meta_clean, by = "Sample") %>%
    dplyr::filter(Sex == Sex_Assigned)

  # Compute feature tracks
  feature_profiles <- plot_df %>%
    dplyr::group_by(feature_ID, weeks_numeric, Direction, Factor_Order, Sex) %>%
    dplyr::summarise(Feature_Mean_Z = mean(Z_Score, na.rm = TRUE), .groups = "drop")

  # Compute central consensus trajectories
  consensus_summary <- feature_profiles %>%
    dplyr::group_by(weeks_numeric, Direction, Factor_Order, Sex) %>%
    dplyr::summarise(
      Consensus_Mean = mean(Feature_Mean_Z, na.rm = TRUE),
      Consensus_SD = sd(Feature_Mean_Z, na.rm = TRUE),
      .groups = "drop"
    )

  # Compute feature-level distance from the matched consensus trend
  feature_distance <- feature_profiles %>%
    dplyr::left_join(
      consensus_summary %>%
        dplyr::select(weeks_numeric, Direction, Factor_Order, Sex, Consensus_Mean),
      by = c("weeks_numeric", "Direction", "Factor_Order", "Sex")
    ) %>%
    dplyr::group_by(feature_ID, Direction, Factor_Order, Sex) %>%
    dplyr::summarise(
      Trend_Distance = sqrt(mean((Feature_Mean_Z - Consensus_Mean)^2, na.rm = TRUE)),
      .groups = "drop"
    ) %>%
    dplyr::group_by(Direction, Factor_Order, Sex) %>%
    dplyr::mutate(
      Distance_Rank = dplyr::percent_rank(Trend_Distance),
      Feature_Alpha = 0.16 * (1 - Distance_Rank)^3 + 0.004
    ) %>%
    dplyr::ungroup()

  feature_profiles <- feature_profiles %>%
    dplyr::left_join(
      feature_distance %>%
        dplyr::select(feature_ID, Direction, Factor_Order, Sex, Feature_Alpha),
      by = c("feature_ID", "Direction", "Factor_Order", "Sex")
    )

  # Compute statistical n-counts for labels
  count_labels <- feature_profiles %>%
    dplyr::group_by(Factor_Order, Direction, Sex) %>%
    dplyr::summarise(n_features = dplyr::n_distinct(feature_ID), .groups = "drop") %>%
    dplyr::mutate(
      label_text = paste0(Direction, " n = ", n_features),
      x_pos = 3.5,
      y_pos = dplyr::if_else(Direction == "(+)", 2.0, 1.65)
    )

  # Export the individual manuscript panels only.
  if (!dir.exists(individual_plot_folder)) {
    dir.create(individual_plot_folder, recursive = TRUE)
  }

  individual_panels <- feature_profiles %>%
    dplyr::distinct(Factor_Order, Sex) %>%
    dplyr::arrange(Factor_Order, Sex)

  for (i in 1:nrow(individual_panels)) {
    current_factor <- individual_panels$Factor_Order[i]
    current_sex <- individual_panels$Sex[i]
    sex_label <- dplyr::if_else(current_sex == "female", "F", "M")
    output_path <- file.path(individual_plot_folder, paste0(current_factor, "_", sex_label, ".png"))
    if (!isTRUE(overwrite) && file.exists(output_path)) next

    feature_i <- feature_profiles %>%
      dplyr::filter(Factor_Order == current_factor, Sex == current_sex)

    consensus_i <- consensus_summary %>%
      dplyr::filter(Factor_Order == current_factor, Sex == current_sex)

    labels_i <- count_labels %>%
      dplyr::filter(Factor_Order == current_factor, Sex == current_sex)

    p_i <- ggplot2::ggplot() +
      ggplot2::geom_vline(xintercept = c(0, 1, 2, 4, 8), linetype = "dashed", color = "grey90", linewidth = 0.4) +
      ggplot2::geom_hline(yintercept = 0, linetype = "dashed", color = "grey75", alpha = 0.7) +
      ggplot2::geom_line(
        data = feature_i,
        ggplot2::aes(
          x = weeks_numeric, y = Feature_Mean_Z,
          group = interaction(feature_ID, Direction),
          alpha = Feature_Alpha
        ),
        color = "#6F6F6F", linewidth = 0.22, na.rm = TRUE
      ) +
      ggplot2::geom_ribbon(
        data = consensus_i,
        ggplot2::aes(
          x = weeks_numeric,
          ymin = Consensus_Mean - Consensus_SD,
          ymax = Consensus_Mean + Consensus_SD,
          fill = Sex,
          group = interaction(Sex, Direction)
        ),
        alpha = 0.07, color = NA, na.rm = TRUE
      ) +
      ggplot2::geom_line(
        data = consensus_i,
        ggplot2::aes(
          x = weeks_numeric, y = Consensus_Mean,
          color = Sex, linetype = Direction,
          group = interaction(Sex, Direction)
        ),
        linewidth = 1.15, na.rm = TRUE
      ) +
      ggplot2::geom_point(
        data = consensus_i,
        ggplot2::aes(
          x = weeks_numeric, y = Consensus_Mean,
          color = Sex, shape = Direction
        ),
        size = 1.8, na.rm = TRUE
      ) +
      ggplot2::geom_text(
        data = labels_i,
        ggplot2::aes(x = x_pos, y = y_pos, label = label_text),
        color = "#353535", size = count_label_size, fontface = "italic",
        hjust = 1, vjust = 1, inherit.aes = FALSE
      ) +
      ggplot2::scale_x_continuous(breaks = c(0, 1, 2, 4, 8), labels = c("SED", "1w", "2w", "4w", "8w")) +
      ggplot2::scale_color_manual(values = c("female" = female_color, "male" = male_color)) +
      ggplot2::scale_fill_manual(values = c("female" = female_color, "male" = male_color)) +
      ggplot2::scale_linetype_manual(values = c("(+)" = "solid", "(-)" = "dashed"), name = "Feature weight") +
      ggplot2::scale_shape_manual(values = c("(+)" = 16, "(-)" = 17), name = "Feature weight") +
      ggplot2::scale_alpha_identity() +
      ggplot2::labs(
        title = paste0(current_factor, " (", sex_label, ")"),
        x = "Weeks of training",
        y = "Normalized expression (Z-score)"
      ) +
      ggplot2::theme_bw() +
      ggplot2::theme(
        plot.title = ggplot2::element_text(face = "bold", size = 12, hjust = 0.5),
        panel.grid.major = ggplot2::element_blank(),
        panel.grid.minor = ggplot2::element_blank(),
        panel.border = ggplot2::element_rect(color = "grey80", fill = NA),
        axis.text = ggplot2::element_text(color = "black"),
        axis.text.x = ggplot2::element_text(size = 10, angle = 45, hjust = 1, vjust = 1),
        legend.position = "none"
      ) +
      ggplot2::guides(
        color = "none",
        fill = "none"
      )

    ggplot2::ggsave(
      filename = output_path,
      plot = p_i,
      width = individual_fig_width,
      height = individual_fig_height,
      dpi = 600,
      units = "in"
    )
  }

  invisible(file.path(
    individual_plot_folder,
    paste0(individual_panels$Factor_Order, "_",
           ifelse(individual_panels$Sex == "female", "F", "M"), ".png")
  ))
}

#' Extract Variance Explained by Factor, Omic, and Sex
#'
#' @description
#' Calculate MOFA variance explained and reshape the female and male factor-view
#' matrices into a table using the configured omic names and order.
#'
#' @param model Trained MOFA object with female and male groups.
#'
#' @return A data frame with `Factor`, `Omic`, `Sex`, and percent variance explained in `R2`.
#' @md
get_variance_long <- function(model) {
  # 1. Calculate Variance Explained
  vx <- calculate_variance_explained(model)

  # Helper to convert wide matrix to long data.frame
  to_long <- function(mat, sex_label) {
    # mat: rows = Factors, cols = Omics
    df <- as.data.frame(mat)
    df$Factor <- rownames(df)

    reshape2::melt(df,
      id.vars = "Factor",
      variable.name = "Omic_Raw",
      value.name = "R2"
    ) %>%
      mutate(Sex = sex_label)
  }

  # 2. Process both sexes
  df_F <- to_long(as.matrix(vx$r2_per_factor$female), "Female")
  df_M <- to_long(as.matrix(vx$r2_per_factor$male), "Male")

  # 3. Combine and Clean
  df_long <- rbind(df_F, df_M) %>%
    # Map raw omic names to clean names from PARAM
    mutate(Omic = PARAM.OMIC_NAME[as.character(Omic_Raw)]) %>%
    # Filter for omics defined in your order and set as factor for sorting
    filter(Omic %in% PARAM.OMIC_ORDER) %>%
    mutate(Omic = factor(Omic, levels = PARAM.OMIC_ORDER)) %>%
    dplyr::select(Factor, Omic, Sex, R2)

  return(df_long)
}

#' Plot Stacked Variance Bars in a Horizontal Factor Layout
#'
#' @description
#' Display the contribution of each omic to variance explained for both sexes,
#' with factors arranged side by side.
#'
#' @param df_long Variance table from `get_variance_long()`.
#' @param plot_path PNG filename for the exported plot.
#'
#' @return A ggplot object; also writes a PNG.
#' @md
plot_variance_barplot_horizontal <- function(df_long, plot_path) {
  # 1. Pre-processing
  df_plot <- df_long %>%
    dplyr::mutate(
      Sex = factor(Sex, levels = c("Female", "Male")),
      Omic = factor(Omic, levels = PARAM.OMIC_ORDER)
    )

  # 2. Build the Plot
  p <- ggplot(df_plot, aes(x = Sex, y = R2, fill = Omic)) +
    geom_col(width = 0.7, position = position_stack(reverse = TRUE)) +
    facet_wrap(
      ~Factor,
      nrow = 1,
      strip.position = "top"
    ) +
    scale_fill_manual(
      values = PARAM.OMIC_COLOR,
      breaks = PARAM.OMIC_ORDER,
      drop = FALSE
    ) +
    labs(
      y = "Explained variance (%)",
      x = NULL,
      fill = NULL
    ) +
    theme_minimal(base_size = 18) +
    theme(
      panel.grid.major.x = element_blank(),
      panel.grid.minor = element_blank(),
      strip.placement = "outside",
      strip.text.x = element_text(face = "bold", margin = margin(b = 10)),
      strip.background = element_blank(),
      panel.border = element_rect(color = "black", fill = NA, linewidth = 0.6),
      legend.position = "bottom",
      legend.direction = "horizontal",

      # 1. Rotate x-axis labels (45 degrees is standard for readability)
      axis.text.x = element_text(angle = 45, vjust = 1, hjust = 1)
    ) +
    guides(
      # 2. Change ncol to nrow to force a specific number of rows
      fill = guide_legend(nrow = 2, byrow = TRUE)
    )

  # 3. Save and Return
  # Adjusted dimensions for a landscape, side-by-side layout
  ggplot2::ggsave(
    filename = plot_path,
    plot = p,
    device = "png",
    width = 8,
    height = 5,
    dpi = 600,
    units = "in"
  )

  return(p)
}
