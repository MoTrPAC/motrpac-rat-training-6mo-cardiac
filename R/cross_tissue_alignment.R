# Cross Tissue Alignment
# Reusable calculations and plotting; display selections are supplied by analysis callers.

#' Fit cardiac-selected features against all cardiac factor trends
#'
#' @description
#' Selects cardiac features associated with at least one factor in at least one
#' sex, then tests each measured feature against every cardiac factor trajectory
#' in each requested peripheral tissue and sex.
#'
#' Cardiac factor templates are defined as the median cardiac MOFA loading for
#' each factor, sex, and training group. Each peripheral feature is modeled as:
#'
#'   normalized abundance ~ cardiac factor template
#'
#' Results remain interpretation-neutral. Later functions can determine whether
#' the original cardiac factor is conserved or whether another cardiac factor
#' trajectory provides a stronger match.
#'
#' One shareable TSV file is saved per tissue. Existing fits are required
#' and loaded before biological inputs are read unless rerun is TRUE.
#'
#' @param selected_features_heart Data frame containing cardiac feature-factor
#'   assignments, sex-specific cardiac correlations, and significance values.
#' @param factor_loadings_path Cardiac MOFA sample-loadings TSV file.
#' @param tissues Character vector of peripheral tissues to process.
#' @param normalized_data_dir Directory containing tissue-specific normalized
#'   data `.qs` files.
#' @param cor_cutoff Numeric. Minimum absolute cardiac correlation required for
#'   selecting a cardiac feature.
#' @param p_cutoff Numeric. Maximum raw or adjusted cardiac p-value required for
#'   selecting a cardiac feature.
#' @param use_adj_p Logical. If TRUE, select cardiac features using female_padj
#'   and male_padj. If FALSE, use female_pvalue and male_pvalue.
#' @param min_n Integer. Minimum number of observations required for fitting.
#' @param min_groups Integer. Minimum number of represented training groups.
#' @param rerun Logical. If FALSE, existing tissue TSV files are loaded.
#'
#' @return Named list of data frames, one per requested tissue.

fit_all_cardiac_factor_trends <- function(
    selected_features_heart,
    factor_loadings_path,
    tissues = c("SKMGN", "SKMVL", "LIVER", "BLOOD", "WATSC"),
    normalized_data_dir = "../00.Data/Rn7_data/",
    output_folder,
    cor_cutoff = 0.4,
    p_cutoff = 0.05,
    use_adj_p = TRUE,
    min_n = 10,
    min_groups = 4,
    rerun = FALSE
) {

  if (!isTRUE(rerun)) {
    paths <- stats::setNames(
      file.path(output_folder, paste0(toupper(tissues), "_cardiac_factor_template_fits.tsv")),
      toupper(tissues)
    )
    require_saved_tables(paths)
    return(lapply(paths, utils::read.table, sep = "\t", header = TRUE,
                  stringsAsFactors = FALSE, check.names = FALSE))
  }

  # ---------------------------------------------------------------------------
  # Validate inputs
  # ---------------------------------------------------------------------------

  significance_columns <- if (use_adj_p) {
    c("female_padj", "male_padj")
  } else {
    c("female_pvalue", "male_pvalue")
  }

  required_columns <- c(
    "feature_ID", "factor", "view_raw", "female_correlation", "male_correlation",
    significance_columns
  )

  missing_columns <- setdiff(
    required_columns,
    colnames(selected_features_heart)
  )

  if (length(missing_columns) > 0) {
    stop(
      "selected_features_heart is missing columns required when use_adj_p = ", use_adj_p, ": ",
      paste(missing_columns, collapse = ", ")
    )
  }

  if (!dir.exists(output_folder)) {
    dir.create(
      output_folder,
      recursive = TRUE,
      showWarnings = FALSE
    )
  }

  significance_method <- if (use_adj_p) {
    "padj"
  } else {
    "raw_p"
  }

  female_significance_column <- if (use_adj_p) {
    "female_padj"
  } else {
    "female_pvalue"
  }

  male_significance_column <- if (use_adj_p) {
    "male_padj"
  } else {
    "male_pvalue"
  }

  # Add absent optional significance columns so both can be exported.
  if (!"female_pvalue" %in% colnames(selected_features_heart)) {
    selected_features_heart$female_pvalue <- NA_real_
  }

  if (!"male_pvalue" %in% colnames(selected_features_heart)) {
    selected_features_heart$male_pvalue <- NA_real_
  }

  if (!"female_padj" %in% colnames(selected_features_heart)) {
    selected_features_heart$female_padj <- NA_real_
  }

  if (!"male_padj" %in% colnames(selected_features_heart)) {
    selected_features_heart$male_padj <- NA_real_
  }

  # ---------------------------------------------------------------------------
  # Prepare cardiac factor templates and sample metadata
  # ---------------------------------------------------------------------------

  factor_loadings <- utils::read.table(
    factor_loadings_path,
    sep = "\t",
    header = TRUE,
    stringsAsFactors = FALSE,
    check.names = FALSE
  ) %>%
    dplyr::transmute(
      Sample = sub("^x", "", as.character(Sample)),
      tested_factor = as.character(factor),
      sex = tolower(as.character(Sex)),
      group = as.character(group),
      factor_loading = as.numeric(value)
    )

  sample_metadata <- factor_loadings %>%
    dplyr::select(Sample, sex, group) %>%
    dplyr::distinct()

  cardiac_templates <- factor_loadings %>%
    dplyr::group_by(tested_factor, sex, group) %>%
    dplyr::summarise(
      template_value = stats::median(
        factor_loading,
        na.rm = TRUE
      ),
      .groups = "drop"
    )

  tested_factors <- sort(unique(cardiac_templates$tested_factor))

  # ---------------------------------------------------------------------------
  # Select cardiac features associated in at least one sex
  # ---------------------------------------------------------------------------

  selected_assignments <- selected_features_heart %>%
    dplyr::mutate(
      female_significance = .data[[female_significance_column]],
      male_significance = .data[[male_significance_column]],

      selected_female =
        !is.na(female_correlation) &
        !is.na(female_significance) &
        abs(female_correlation) >= cor_cutoff &
        female_significance <= p_cutoff,

      selected_male =
        !is.na(male_correlation) &
        !is.na(male_significance) &
        abs(male_correlation) >= cor_cutoff &
        male_significance <= p_cutoff
    ) %>%
    dplyr::filter(selected_female | selected_male) %>%
    dplyr::transmute(
      feature_ID = as.character(feature_ID),
      original_factor = as.character(factor),
      Omic = as.character(view_raw),

      female_correlation = as.numeric(female_correlation),
      female_pvalue = as.numeric(female_pvalue),
      female_padj = as.numeric(female_padj),
      female_significance = as.numeric(female_significance),
      female_selected = selected_female,

      male_correlation = as.numeric(male_correlation),
      male_pvalue = as.numeric(male_pvalue),
      male_padj = as.numeric(male_padj),
      male_significance = as.numeric(male_significance),
      male_selected = selected_male
    ) %>%
    dplyr::distinct()

  if (nrow(selected_assignments) == 0) {
    stop(
      "No cardiac features passed the requested correlation and significance ",
      "thresholds."
    )
  }

  message(
    "Selected ",
    dplyr::n_distinct(selected_assignments$feature_ID),
    " cardiac features using ", significance_method, " <= ", p_cutoff, " and |correlation| >= ",
    cor_cutoff,
    "."
  )

  # Explicitly create one row per cardiac assignment and sex.
  assignment_long <- dplyr::bind_rows(

    selected_assignments %>%
      dplyr::transmute(
        feature_ID, original_factor, Omic,
        sex = "female",
        heart_correlation = female_correlation,
        heart_pvalue = female_pvalue,
        heart_padj = female_padj,
        heart_significance = female_significance,
        heart_selected_sex = female_selected
      ),

    selected_assignments %>%
      dplyr::transmute(
        feature_ID, original_factor, Omic,
        sex = "male",
        heart_correlation = male_correlation,
        heart_pvalue = male_pvalue,
        heart_padj = male_padj,
        heart_significance = male_significance,
        heart_selected_sex = male_selected
      )
  ) %>%
    dplyr::mutate(
      heart_significance_type = significance_method
    )

  # Fit each unique feature only once per tested factor and sex.
  unique_features <- selected_assignments %>%
    dplyr::select(feature_ID, Omic) %>%
    dplyr::distinct()

  # ---------------------------------------------------------------------------
  # Fit one feature against one cardiac factor template
  # ---------------------------------------------------------------------------

  fit_one_template <- function(
      expression_values, sample_ids, current_sex,
      current_factor
  ) {

    expression_df <- tibble::tibble(
      Sample = sub("^x", "", as.character(sample_ids)),
      expression = as.numeric(expression_values)
    )

    template_df <- cardiac_templates %>%
      dplyr::filter(
        sex == current_sex,
        tested_factor == current_factor
      ) %>%
      dplyr::select(group, template_value)

    model_df <- sample_metadata %>%
      dplyr::filter(sex == current_sex) %>%
      dplyr::inner_join(
        expression_df,
        by = "Sample"
      ) %>%
      dplyr::left_join(
        template_df,
        by = "group"
      ) %>%
      dplyr::filter(
        is.finite(expression),
        is.finite(template_value)
      )

    n_used <- nrow(model_df)
    n_groups_used <- dplyr::n_distinct(model_df$group)

    valid_expression_sd <- if (n_used > 1) {
      stats::sd(model_df$expression)
    } else {
      NA_real_
    }

    valid_template_sd <- if (n_used > 1) {
      stats::sd(model_df$template_value)
    } else {
      NA_real_
    }

    if (
      n_used < min_n ||
      n_groups_used < min_groups ||
      !is.finite(valid_expression_sd) ||
      !is.finite(valid_template_sd) ||
      valid_expression_sd == 0 ||
      valid_template_sd == 0
    ) {
      return(
        tibble::tibble(
          tested_factor = current_factor,
          sex = current_sex,
          n = n_used,
          tissue_correlation = NA_real_,
          tissue_pvalue = NA_real_
        )
      )
    }

    model <- stats::lm(
      expression ~ template_value,
      data = model_df
    )

    model_summary <- summary(model)

    tibble::tibble(
      tested_factor = current_factor,
      sex = current_sex,
      n = n_used,

      tissue_correlation = stats::cor(
        model_df$expression,
        model_df$template_value,
        method = "pearson"
      ),

      tissue_pvalue = unname(
        model_summary$coefficients[
          "template_value",
          "Pr(>|t|)"
        ]
      )
    )
  }

  # ---------------------------------------------------------------------------
  # Process one tissue
  # ---------------------------------------------------------------------------

  process_tissue <- function(tissue_name) {

    tissue_name <- toupper(tissue_name)

    output_file <- file.path(
      output_folder,
      paste0(
        tissue_name,
        "_cardiac_factor_template_fits.tsv"
      )
    )

    normalized_file <- file.path(
      normalized_data_dir,
      paste0(
        tissue_name,
        "_Normalized_data_Rn7.qs"
      )
    )

    if (!file.exists(normalized_file)) {
      warning(
        "Normalized data file unavailable for ",
        tissue_name
      )

      return(NULL)
    }

    message("Processing tissue: ", tissue_name)

    normalized_data <- qread_once(normalized_file)

    available_omics <- intersect(
      unique_features$Omic,
      names(normalized_data)
    )

    tissue_test_results <- purrr::map_dfr(
      available_omics,
      function(current_omic) {

        matrix_data <- as.matrix(
          normalized_data[[current_omic]]
        )

        storage.mode(matrix_data) <- "numeric"

        available_features <- unique_features %>%
          dplyr::filter(
            Omic == current_omic,
            feature_ID %in% rownames(matrix_data)
          )

        if (nrow(available_features) == 0) {
          return(NULL)
        }

        purrr::map_dfr(
          available_features$feature_ID,
          function(current_feature) {

            feature_values <- matrix_data[
              current_feature,
              ,
              drop = TRUE
            ]

            purrr::map_dfr(
              c("female", "male"),
              function(current_sex) {

                purrr::map_dfr(
                  tested_factors,
                  function(current_factor) {

                    fit_one_template(
                      expression_values = feature_values,
                      sample_ids = colnames(matrix_data),
                      current_sex = current_sex,
                      current_factor = current_factor
                    )
                  }
                )
              }
            ) %>%
              dplyr::mutate(
                feature_ID = current_feature,
                Omic = current_omic,
                tissue = tissue_name,
                .before = 1
              )
          }
        )
      }
    )

    if (nrow(tissue_test_results) == 0) {
      warning(
        "No matching cardiac-selected features were available in ",
        tissue_name,
        "."
      )

      return(NULL)
    }

    # BH correction separately within tissue, omic, sex, and tested factor.
    tissue_test_results <- tissue_test_results %>%
      dplyr::group_by(
        tissue, Omic, sex,
        tested_factor
      ) %>%
      dplyr::mutate(
        tissue_padj = stats::p.adjust(
          tissue_pvalue,
          method = "BH"
        )
      ) %>%
      dplyr::ungroup()

    # Attach original cardiac assignment and cardiac statistics.
    final_results <- assignment_long %>%
      dplyr::inner_join(
        tissue_test_results,
        by = c("feature_ID", "Omic", "sex")
      ) %>%
      dplyr::select(
        tissue, feature_ID, original_factor, tested_factor, Omic, sex, heart_correlation,
        heart_pvalue, heart_padj, heart_significance, heart_significance_type, heart_selected_sex,
        tissue_correlation, tissue_pvalue, tissue_padj,
        n
      ) %>%
      dplyr::arrange(
        original_factor, tested_factor, Omic, sex, tissue_padj, tissue_pvalue,
        feature_ID
      )

    utils::write.table(
      final_results,
      file = output_file,
      sep = "\t",
      row.names = FALSE,
      quote = FALSE,
      na = "NA"
    )

    message(
      "Saved ",
      nrow(final_results),
      " fits for ", tissue_name, ": ",
      output_file
    )

    final_results
  }

  results <- purrr::map(
    tissues,
    process_tissue
  )

  names(results) <- toupper(tissues)

  results
}

#' Plot Cross Tissue Trend Fit Qc
#'
#' @description
#' Generates a compact QC figure showing observed peripheral trajectories for
#' features significantly fitted to cardiac Early or Sustained trends.
#'
#' Positive and negative fitted responses are displayed separately. Fine grey
#' lines represent individual peripheral feature trajectories. Colored lines and
#' ribbons represent the peripheral median and interquartile range. Dashed black
#' lines represent the corresponding assignment-weighted cardiac trajectories.
#'
#' @param trajectory_fit_results Named list of cross-tissue trajectory-fit tables.
#' @param trend_table Data frame containing factor, sex, and trend assignments.
#' @param tissues Character vector of peripheral tissues to include.
#' @param excluded_omics Character vector of omics to exclude.
#' @param cor_cutoff Minimum absolute peripheral trajectory correlation.
#' @param p_cutoff Maximum peripheral p-value or adjusted p-value.
#' @param use_adj_p If TRUE, use tissue_padj; otherwise use tissue_pvalue.
#' @param min_features Minimum distinct feature-factor assignments per tissue,
#'   sex, trend and direction group required for the QC summary.
#' @param positive_color Color for positive fits; defaults to the shared QC palette.
#' @param negative_color Color for negative fits; defaults to the shared QC palette.
#' @param feature_line_color Individual trajectory color from the shared QC palette.
#' @param feature_line_alpha Opacity of individual feature trajectories.
#' @param panel_layout Place sex/trend panels vertically or horizontally; tissue
#'   facets occupy the other dimension.
#'
#' @return Invisibly returns assignments, profiles, summaries, and plot.
plot_cross_tissue_trend_fit_qc <- function(
    trajectory_fit_results, trend_table, factor_loadings_path, normalized_data_dir, output_filepath,
    tissues = names(trajectory_fit_results),
    excluded_omics = c("RRBS", "ATAC_seq", "Ubiquitination"),
    cor_cutoff = 0.4,
    p_cutoff = 0.05,
    use_adj_p = TRUE,
    min_features = 3,
    positive_color = unname(PARAM.CROSS_TISSUE_TRAJECTORY_QC_COLORS["positive"]),
    negative_color = unname(PARAM.CROSS_TISSUE_TRAJECTORY_QC_COLORS["negative"]),
    feature_line_color = unname(PARAM.CROSS_TISSUE_TRAJECTORY_QC_COLORS["feature"]),
    feature_line_alpha = 0.07,
    output_width = 8,
    output_height = 7,
    panel_layout = c("vertical", "horizontal")
) {
  panel_layout <- match.arg(panel_layout)

  # -------------------------------------------------------------------------
  # 1. Prepare trend map
  # -------------------------------------------------------------------------

  trend_map <- trend_table %>%
    dplyr::transmute(
      tested_factor = as.character(.data$factor),
      sex = tolower(as.character(.data$sex)),
      trend = tools::toTitleCase(tolower(as.character(.data$trend)))
    ) %>%
    dplyr::filter(.data$trend %in% c("Early", "Sustained")) %>%
    dplyr::distinct()

  significance_column <- if (use_adj_p) "tissue_padj" else "tissue_pvalue"

  # -------------------------------------------------------------------------
  # 2. Select best significant peripheral fit per cardiac assignment
  # -------------------------------------------------------------------------

  fit_data <- purrr::imap_dfr(
    trajectory_fit_results[tissues],
    ~dplyr::mutate(.x, tissue = .y)
  )

  if (!significance_column %in% colnames(fit_data)) {
    stop("Missing fit-result column: ", significance_column)
  }

  best_assignments <- fit_data %>%
    dplyr::mutate(
      sex = tolower(as.character(.data$sex)),
      original_factor = as.character(.data$original_factor),
      tested_factor = as.character(.data$tested_factor),
      tissue_significance = .data[[significance_column]]
    ) %>%
    dplyr::filter(
      .data$tissue %in% tissues,
      !.data$Omic %in% excluded_omics,
      !is.na(.data$tissue_correlation),
      !is.na(.data$tissue_significance),
      abs(.data$tissue_correlation) >= cor_cutoff,
      .data$tissue_significance <= p_cutoff
    )

  if ("heart_selected_sex" %in% colnames(best_assignments)) {
    best_assignments <- best_assignments %>%
      dplyr::filter(.data$heart_selected_sex)
  }

  best_assignments <- best_assignments %>%
    dplyr::inner_join(trend_map, by = c("tested_factor", "sex")) %>%
    dplyr::arrange(
      .data$tissue, .data$feature_ID, .data$original_factor, .data$Omic, .data$sex,
      .data$tissue_significance,
      dplyr::desc(abs(.data$tissue_correlation))
    ) %>%
    dplyr::group_by(
      .data$tissue, .data$feature_ID, .data$original_factor, .data$Omic,
      .data$sex
    ) %>%
    dplyr::slice_head(n = 1) %>%
    dplyr::ungroup() %>%
    dplyr::mutate(
      assignment_id = paste(
        .data$tissue, .data$feature_ID, .data$original_factor, .data$Omic, .data$sex,
        sep = "___"
      )
    )

  if (nrow(best_assignments) == 0) {
    stop("No significant trajectory assignments passed the thresholds.")
  }

  # -------------------------------------------------------------------------
  # 3. Prepare cardiac factor templates
  # -------------------------------------------------------------------------

  loadings <- utils::read.table(
    factor_loadings_path,
    header = TRUE,
    sep = "\t",
    stringsAsFactors = FALSE
  )

  sample_metadata <- loadings %>%
    dplyr::transmute(
      Sample = as.character(.data$Sample),
      sex = tolower(as.character(.data$Sex)),
      group = as.character(.data$group)
    ) %>%
    dplyr::distinct(.data$Sample, .keep_all = TRUE)

  factor_templates_raw <- loadings %>%
    dplyr::transmute(
      factor = as.character(.data$factor),
      sex = tolower(as.character(.data$Sex)),
      group = as.character(.data$group),
      template_value = as.numeric(.data$value)
    ) %>%
    dplyr::group_by(.data$factor, .data$sex, .data$group) %>%
    dplyr::summarise(
      template_value = mean(.data$template_value, na.rm = TRUE),
      .groups = "drop"
    ) %>%
    dplyr::inner_join(
      trend_map %>% dplyr::rename(factor = .data$tested_factor),
      by = c("factor", "sex")
    ) %>%
    dplyr::mutate(
      week = suppressWarnings(as.numeric(gsub("[^0-9.-]", "", .data$group)))
    ) %>%
    dplyr::filter(!is.na(.data$week))

  template_groups <- split(
    factor_templates_raw,
    interaction(
      factor_templates_raw$factor,
      factor_templates_raw$sex,
      factor_templates_raw$trend,
      drop = TRUE
    )
  )

  template_profiles <- purrr::map_dfr(template_groups, function(template_df) {

    template_df <- dplyr::arrange(template_df, .data$week)

    values <- as.numeric(template_df$template_value)
    weeks <- as.numeric(template_df$week)
    current_trend <- as.character(template_df$trend[[1]])

    baseline <- if (any(weeks == 0)) {
      mean(values[weeks == 0], na.rm = TRUE)
    } else {
      values[[which.min(weeks)]]
    }

    orientation_value <- if (current_trend == "Sustained") {
      values[[which.max(weeks)]] - baseline
    } else {
      early_indices <- which(weeks %in% c(1, 2))

      if (length(early_indices) == 0) {
        1
      } else {
        deviations <- values[early_indices] - baseline
        deviations[[which.max(abs(deviations))]]
      }
    }

    template_orientation <- sign(orientation_value)

    if (is.na(template_orientation) || template_orientation == 0) {
      template_orientation <- 1
    }

    template_sd <- stats::sd(values, na.rm = TRUE)

    template_z <- if (is.na(template_sd) || template_sd == 0) {
      rep(0, length(values))
    } else {
      (values - mean(values, na.rm = TRUE)) / template_sd
    }

    template_df %>%
      dplyr::mutate(
        template_orientation = template_orientation,
        template_z = template_z
      )
  })

  assignment_directions <- best_assignments %>%
    dplyr::inner_join(
      template_profiles %>%
        dplyr::select(
          tested_factor = .data$factor,
          .data$sex,
          .data$trend,
          .data$template_orientation
        ) %>%
        dplyr::distinct(),
      by = c("tested_factor", "sex", "trend")
    ) %>%
    dplyr::mutate(
      correlation_sign = dplyr::if_else(
        .data$tissue_correlation >= 0,
        1,
        -1
      ),
      fitted_orientation = .data$template_orientation * .data$correlation_sign,
      direction = dplyr::if_else(
        .data$fitted_orientation >= 0,
        "Positive",
        "Negative"
      )
    )

  # Expected cardiac trajectory for each fitted peripheral assignment.
  assignment_templates <- assignment_directions %>%
    dplyr::select(
      .data$assignment_id, .data$tissue, .data$sex, .data$trend, .data$direction,
      .data$tested_factor,
      .data$correlation_sign
    ) %>%
    dplyr::inner_join(
      template_profiles %>%
        dplyr::select(
          tested_factor = .data$factor,
          .data$sex, .data$trend, .data$group, .data$week,
          .data$template_z
        ),
      by = c("tested_factor", "sex", "trend"),
      relationship = "many-to-many"
    ) %>%
    dplyr::mutate(
      expected_template_z = .data$template_z * .data$correlation_sign
    )

  # -------------------------------------------------------------------------
  # 4. Extract observed peripheral feature trajectories
  # -------------------------------------------------------------------------

  expected_groups <- c("0", "1", "2", "4", "8")
  observed_profile_list <- list()
  profile_index <- 1L

  for (tissue_name in tissues) {

    tissue_assignments <- assignment_directions %>%
      dplyr::filter(.data$tissue == tissue_name)

    if (nrow(tissue_assignments) == 0) {
      next
    }

    normalized_file <- file.path(
      normalized_data_dir,
      paste0(tissue_name, "_Normalized_data_Rn7.qs")
    )

    if (!file.exists(normalized_file)) {
      warning("Normalized file not found: ", normalized_file)
      next
    }

    message("Extracting compact trajectories for ", tissue_name)

    normalized_data <- qread_once(normalized_file)

    for (omic_name in intersect(
      unique(tissue_assignments$Omic),
      names(normalized_data)
    )) {

      omic_assignments <- tissue_assignments %>%
        dplyr::filter(.data$Omic == omic_name)

      expression_matrix <- normalized_data[[omic_name]]

      feature_ids <- unique(omic_assignments$feature_ID)
      feature_indices <- match(feature_ids, rownames(expression_matrix))

      valid <- !is.na(feature_indices)
      feature_ids <- feature_ids[valid]
      feature_indices <- feature_indices[valid]

      if (length(feature_ids) == 0) {
        next
      }

      common_samples <- intersect(
        colnames(expression_matrix),
        sample_metadata$Sample
      )

      if (length(common_samples) == 0) {
        next
      }

      expression_matrix <- expression_matrix[
        feature_indices,
        common_samples,
        drop = FALSE
      ]

      rownames(expression_matrix) <- feature_ids

      # Match the cardiac plotting strategy: Z-score each feature across samples.
      row_means <- rowMeans(expression_matrix, na.rm = TRUE)
      row_sd <- apply(expression_matrix, 1, stats::sd, na.rm = TRUE)
      row_sd[is.na(row_sd) | row_sd == 0] <- 1

      z_matrix <- sweep(expression_matrix, 1, row_means, FUN = "-")
      z_matrix <- sweep(z_matrix, 1, row_sd, FUN = "/")

      for (current_sex in unique(omic_assignments$sex)) {

        sex_metadata <- sample_metadata %>%
          dplyr::filter(
            .data$sex == current_sex,
            .data$Sample %in% common_samples
          )

        group_mean_matrix <- matrix(
          NA_real_,
          nrow = nrow(z_matrix),
          ncol = length(expected_groups),
          dimnames = list(rownames(z_matrix), expected_groups)
        )

        for (current_group in expected_groups) {

          group_samples <- sex_metadata$Sample[
            sex_metadata$group == current_group
          ]

          group_samples <- intersect(group_samples, colnames(z_matrix))

          if (length(group_samples) > 0) {
            group_mean_matrix[, current_group] <- rowMeans(
              z_matrix[, group_samples, drop = FALSE],
              na.rm = TRUE
            )
          }
        }

        profile_df <- as.data.frame(group_mean_matrix) %>%
          tibble::rownames_to_column("feature_ID") %>%
          tidyr::pivot_longer(
            cols = -dplyr::all_of("feature_ID"),
            names_to = "group",
            values_to = "observed_z"
          ) %>%
          dplyr::mutate(
            tissue = tissue_name,
            Omic = omic_name,
            sex = current_sex,
            week = as.numeric(.data$group)
          ) %>%
          dplyr::inner_join(
            omic_assignments %>%
              dplyr::filter(.data$sex == current_sex) %>%
              dplyr::select(
                .data$assignment_id, .data$feature_ID, .data$Omic, .data$sex, .data$trend,
                .data$direction
              ),
            by = c("feature_ID", "Omic", "sex"),
            relationship = "many-to-many"
          )

        observed_profile_list[[profile_index]] <- profile_df
        profile_index <- profile_index + 1L
      }

      rm(expression_matrix, z_matrix)
      gc(verbose = FALSE)
    }

    rm(normalized_data)
    gc(verbose = FALSE)
  }

  observed_profiles <- dplyr::bind_rows(observed_profile_list)

  if (nrow(observed_profiles) == 0) {
    stop("No peripheral feature trajectories could be extracted.")
  }

  # -------------------------------------------------------------------------
  # 5. Filter groups and compute summaries
  # -------------------------------------------------------------------------

  valid_groups <- observed_profiles %>%
    dplyr::group_by(
      .data$tissue, .data$sex, .data$trend,
      .data$direction
    ) %>%
    dplyr::summarise(
      n_features = dplyr::n_distinct(.data$assignment_id),
      .groups = "drop"
    ) %>%
    dplyr::filter(.data$n_features >= min_features)

  observed_profiles <- observed_profiles %>%
    dplyr::inner_join(
      valid_groups,
      by = c("tissue", "sex", "trend", "direction")
    )

  observed_summary <- observed_profiles %>%
    dplyr::group_by(
      .data$tissue, .data$sex, .data$trend, .data$direction, .data$group,
      .data$week
    ) %>%
    dplyr::summarise(
      median_z = stats::median(.data$observed_z, na.rm = TRUE),
      q25_z = stats::quantile(
        .data$observed_z, 0.25,
        na.rm = TRUE, names = FALSE
      )[[1]],
      q75_z = stats::quantile(
        .data$observed_z, 0.75,
        na.rm = TRUE, names = FALSE
      )[[1]],
      .groups = "drop"
    )

  template_summary <- assignment_templates %>%
    dplyr::inner_join(
      valid_groups,
      by = c("tissue", "sex", "trend", "direction")
    ) %>%
    dplyr::group_by(
      .data$tissue, .data$sex, .data$trend, .data$direction, .data$group,
      .data$week
    ) %>%
    dplyr::summarise(
      cardiac_median_z = stats::median(
        .data$expected_template_z,
        na.rm = TRUE
      ),
      .groups = "drop"
    )

  # -------------------------------------------------------------------------
  # 6. Prepare panel labels
  # -------------------------------------------------------------------------

  panel_levels <- c(
    "Female — Sustained", "Female — Early", "Male — Sustained",
    "Male — Early"
  )

  prepare_panels <- function(df) {
    df %>%
      dplyr::mutate(
        tissue = factor(.data$tissue, levels = tissues),
        direction = factor(
          .data$direction,
          levels = c("Positive", "Negative")
        ),
        panel = factor(
          paste(tools::toTitleCase(.data$sex), .data$trend, sep = " — "),
          levels = panel_levels
        )
      )
  }

  observed_profiles <- prepare_panels(observed_profiles)
  observed_summary <- prepare_panels(observed_summary)
  template_summary <- prepare_panels(template_summary)
  valid_groups <- prepare_panels(valid_groups)

  count_labels <- valid_groups %>%
    dplyr::mutate(
      week = dplyr::if_else(.data$direction == "Positive", 0, 3.2),
      label_y = 2.05,
      label = paste0(
        ifelse(.data$direction == "Positive", "(+) n=", "(-) n="),
        .data$n_features
      )
    )

  empty_grid <- expand.grid(
    tissue = factor(tissues, levels = tissues),
    panel = factor(panel_levels, levels = panel_levels)
  )

  direction_colors <- c(
    "Positive" = positive_color,
    "Negative" = negative_color
  )

  # -------------------------------------------------------------------------
  # 7. Plot
  # -------------------------------------------------------------------------

  p <- ggplot2::ggplot() +
    ggplot2::geom_blank(
      data = empty_grid,
      ggplot2::aes(x = 0, y = 0)
    ) +
    ggplot2::geom_vline(
      xintercept = c(0, 1, 2, 4, 8),
      linetype = "dashed",
      color = "grey90",
      linewidth = 0.3
    ) +
    ggplot2::geom_hline(
      yintercept = 0,
      linetype = "dashed",
      color = "grey75",
      linewidth = 0.35
    ) +

    # Individual observed peripheral trajectories
    ggplot2::geom_line(
      data = observed_profiles,
      ggplot2::aes(
        x = .data$week,
        y = .data$observed_z,
        group = .data$assignment_id
      ),
      color = feature_line_color,
      alpha = feature_line_alpha,
      linewidth = 0.18,
      na.rm = TRUE
    ) +

    # Peripheral IQR
    ggplot2::geom_ribbon(
      data = observed_summary,
      ggplot2::aes(
        x = .data$week,
        ymin = .data$q25_z,
        ymax = .data$q75_z,
        fill = .data$direction,
        group = .data$direction
      ),
      alpha = 0.14,
      color = NA,
      na.rm = TRUE
    ) +

    # Cardiac expected trajectory
    ggplot2::geom_line(
      data = template_summary,
      ggplot2::aes(
        x = .data$week,
        y = .data$cardiac_median_z,
        group = .data$direction
      ),
      color = "black",
      linewidth = 0.75,
      linetype = "dashed",
      na.rm = TRUE
    ) +

    # Peripheral median trajectory
    ggplot2::geom_line(
      data = observed_summary,
      ggplot2::aes(
        x = .data$week,
        y = .data$median_z,
        color = .data$direction,
        group = .data$direction
      ),
      linewidth = 0.95,
      na.rm = TRUE
    ) +
    ggplot2::geom_point(
      data = observed_summary,
      ggplot2::aes(
        x = .data$week,
        y = .data$median_z,
        color = .data$direction,
        shape = .data$direction
      ),
      size = 1.6,
      na.rm = TRUE
    ) +
    ggplot2::geom_text(
      data = count_labels,
      ggplot2::aes(
        x = .data$week,
        y = .data$label_y,
        label = .data$label,
        color = .data$direction
      ),
      hjust = 0,
      vjust = 1,
      size = 2.4,
      fontface = "italic",
      show.legend = FALSE
    ) +
    ggplot2::facet_grid(
      rows = if (panel_layout == "horizontal") ggplot2::vars(.data$tissue) else ggplot2::vars(.data$panel),
      cols = if (panel_layout == "horizontal") ggplot2::vars(.data$panel) else ggplot2::vars(.data$tissue),
      drop = FALSE
    ) +
    ggplot2::scale_x_continuous(
      breaks = c(0, 1, 2, 4, 8),
      labels = c("SED", "1w", "2w", "4w", "8w")
    ) +
    ggplot2::scale_color_manual(
      values = direction_colors,
      name = "Fitted peripheral direction"
    ) +
    ggplot2::scale_fill_manual(
      values = direction_colors,
      name = "Fitted peripheral direction"
    ) +
    ggplot2::scale_shape_manual(
      values = c("Positive" = 16, "Negative" = 17),
      name = "Fitted peripheral direction"
    ) +
    ggplot2::coord_cartesian(ylim = c(-2.2, 2.2)) +
    ggplot2::labs(
      title = "QC of Cross-Tissue Cardiac Trend Fits",
      subtitle = paste0(
        "Fine grey lines: individual peripheral features; ",
        "colored lines and ribbons: peripheral median and IQR; ",
        "dashed black lines: corresponding cardiac trajectories"
      ),
      x = "Training duration",
      y = "Feature Z-score"
    ) +
    ggplot2::theme_bw(base_size = 9) +
    ggplot2::theme(
      plot.title = ggplot2::element_text(face = "bold", size = 13),
      plot.subtitle = ggplot2::element_text(color = "grey35", size = 8),
      strip.text = ggplot2::element_text(face = "bold", size = 9),
      strip.background = ggplot2::element_rect(fill = "grey95"),
      panel.grid.major = ggplot2::element_blank(),
      panel.grid.minor = ggplot2::element_blank(),
      panel.spacing = grid::unit(2, "mm"),
      axis.text.x = ggplot2::element_text(angle = 45, hjust = 1),
      legend.position = "bottom"
    ) +
    ggplot2::guides(
      fill = "none",
      shape = "none"
    )

  if (!dir.exists(dirname(output_filepath))) {
    dir.create(dirname(output_filepath), recursive = TRUE)
  }

  if (panel_layout == "horizontal") {
    p <- p + ggplot2::labs(subtitle = paste(strwrap(p$labels$subtitle, width = 120), collapse = "\n"))
  }

  ggplot2::ggsave(
    filename = output_filepath,
    plot = p,
    width = output_width,
    height = output_height,
    dpi = 600
  )

  invisible(list(
    best_assignments = assignment_directions,
    observed_profiles = observed_profiles,
    observed_summary = observed_summary,
    template_summary = template_summary,
    plot = p
  ))
}

#' Prepare Factor Trend Compatibility
#'
#' @description
#' Defines whether two MOFA factors can be considered part of the same temporal
#' trend class across sexes. Two different factors are compatible only if their
#' trend labels match in every sex represented in `trend_table`.
#'
#' @param trend_table Data frame containing factor, sex, and trend.
#'
#' @return Data frame with original_factor, tested_factor, and
#' same_trend_all_sexes.
prepare_factor_trend_compatibility <- function(trend_table) {


  trend_clean <- trend_table %>%
    dplyr::transmute(
      factor = as.character(.data$factor),
      sex = tolower(as.character(.data$sex)),
      trend = tools::toTitleCase(tolower(as.character(.data$trend)))
    ) %>%
    dplyr::distinct()

  if (anyDuplicated(trend_clean[c("factor", "sex")]) > 0) {
    stop("trend_table must contain only one trend per factor and sex.")
  }

  expected_sexes <- sort(unique(trend_clean$sex))

  trend_clean %>%
    dplyr::rename(
      original_factor = "factor",
      original_trend_global = "trend"
    ) %>%
    dplyr::inner_join(
      trend_clean %>%
        dplyr::rename(
          tested_factor = "factor",
          tested_trend_global = "trend"
        ),
      by = "sex",
      relationship = "many-to-many"
    ) %>%
    dplyr::group_by(.data$original_factor, .data$tested_factor) %>%
    dplyr::summarise(
      n_compared_sexes = dplyr::n_distinct(.data$sex),
      n_mismatched_sexes = sum(
        .data$original_trend_global != .data$tested_trend_global,
        na.rm = TRUE
      ),
      mismatched_sexes = paste(
        sort(unique(.data$sex[.data$original_trend_global != .data$tested_trend_global])),
        collapse = ","
      ),
      .groups = "drop"
    ) %>%
    dplyr::mutate(
      same_trend_all_sexes =
        .data$n_compared_sexes == length(expected_sexes) &
        .data$n_mismatched_sexes == 0
    )
}

#' Draw One Sex of the Cross-Tissue Alluvial with Explicit Shared Settings
.build_trajectory_alluvial_side <- function(
    data, selected_sex, plotted_omics, trend_colors, relationship_levels,
    relationship_labels, shared_theme, text_size_multiplier,
    stratum_padding_width, external_omic_count_max_fraction, external_omic_count_label_gap_fraction
) {

  side_data <- data %>%
    dplyr::filter(sex == selected_sex)

  side_omics <- plotted_omics[
    plotted_omics %in% as.character(side_data$Omic_Label)
  ]

  side_data <- side_data %>%
    dplyr::mutate(
      Omic_Label = factor(
        Omic_Label,
        levels = side_omics
      )
    )

  omic_count_table <- side_data %>%
    dplyr::distinct(
      Omic_Label,
      n_unique_features
    ) %>%
    dplyr::mutate(
      Omic_Label = as.character(Omic_Label)
    )

  omic_count_lookup <- stats::setNames(
    as.character(omic_count_table$n_unique_features),
    omic_count_table$Omic_Label
  )

  omic_label_positions <- side_data %>%
    dplyr::group_by(Omic_Label) %>%
    dplyr::summarise(
      flow_height = sum(flow_weight, na.rm = TRUE),
      label = dplyr::first(omic_count_lookup[as.character(Omic_Label)]),
      .groups = "drop"
    ) %>%
    dplyr::mutate(
      Omic_Label = factor(Omic_Label, levels = side_omics)
    ) %>%
    dplyr::arrange(Omic_Label) %>%
    dplyr::mutate(
      total_flow_height = sum(flow_height, na.rm = TRUE),
      cumulative_flow_above = dplyr::lag(cumsum(flow_height), default = 0),
      y = total_flow_height - cumulative_flow_above - flow_height / 2,
      use_external_label = flow_height / total_flow_height <= external_omic_count_max_fraction,
      external_label_index = cumsum(use_external_label),
      external_label_count = sum(use_external_label),
      label_y_offset = dplyr::case_when(
        !use_external_label ~ 0,
        external_label_count == 1 ~
          total_flow_height * external_omic_count_label_gap_fraction,
        TRUE ~
          (
            (external_label_count + 1) / 2 - external_label_index
          ) * total_flow_height * external_omic_count_label_gap_fraction * 1.7
      ),
      label_y_offset = dplyr::if_else(
        use_external_label & abs(label_y_offset) < 1e-8,
        -total_flow_height * external_omic_count_label_gap_fraction,
        label_y_offset
      ),
      label_y = y + label_y_offset,
      label_x = 3.22,
      segment_x = 3.14,
      segment_xend = 2.99
    )

  tissue_colors <- stats::setNames(
    rep(
      "#F5F5F5",
      length(unique(side_data$tissue_node))
    ),
    unique(as.character(side_data$tissue_node))
  )

  omic_colors <- PARAM.OMIC_COLOR[side_omics]

  node_colors <- c(
    tissue_colors,
    trend_colors,
    omic_colors
  )

  if (selected_sex == "female") {
    tissue_axis_label <- "Female tissues"
  } else {
    tissue_axis_label <- "Male tissues"
  }

  base_plot <- ggplot2::ggplot(
    side_data,
    ggplot2::aes(
      axis1 = tissue_node,
      axis2 = relationship,
      axis3 = Omic_Label,
      y = flow_weight
    )
  )

  axis_labels <- c(
    tissue_axis_label,
    "Outcome",
    "Omics"
  )

  tissue_axis <- 1
  omic_axis <- 3

  base_plot +

    ggalluvial::geom_alluvium(
      ggplot2::aes(fill = relationship),
      width = 0.15,
      alpha = 0.60,
      knot.pos = 0.42,
      color = NA,
      lode.guidance = "forward"
    ) +

    ggplot2::scale_fill_manual(
      values = trend_colors,
      limits = relationship_levels,
      breaks = relationship_levels,
      labels = relationship_labels[relationship_levels],
      drop = FALSE,
      name = "Outcome",

      guide = if (selected_sex == "female") {
        ggplot2::guide_legend(
          title.position = "top",
          nrow = 1,
          byrow = TRUE
        )
      } else {
        "none"
      }
    ) +

    ggnewscale::new_scale_fill() +

    ggalluvial::geom_stratum(
      ggplot2::aes(
        fill = ggplot2::after_stat(stratum)
      ),
      width = 0.15,
      color = "white",
      linewidth = stratum_padding_width
    ) +

    ggplot2::scale_fill_manual(
      values = node_colors,
      breaks = side_omics,
      labels = side_omics,
      drop = FALSE,
      name = "Omics",

      guide = if (selected_sex == "female") {
        ggplot2::guide_legend(
          title.position = "top",
          nrow = 2,
          byrow = TRUE
        )
      } else {
        "none"
      }
    ) +

    ggalluvial::stat_stratum(
      geom = "label",

      ggplot2::aes(
        label = ggplot2::after_stat(
          ifelse(
            x == tissue_axis,
            as.character(stratum),
            NA_character_
          )
        )
      ),

      fill = "#F7F7F7",
      color = "grey15",
      size = 2.9 * text_size_multiplier,
      fontface = "bold",
      lineheight = 0.90,
      linewidth = 0.30,
      label.padding = grid::unit(0.16, "lines"),
      label.r = grid::unit(0.06, "lines"),
      show.legend = FALSE
    ) +

    ggalluvial::stat_stratum(
      geom = "label",

      ggplot2::aes(
        label = ggplot2::after_stat(
          ifelse(
            x == 2,
            ifelse(
              as.character(stratum) == "Different trend",
              "Different\ntrend",
              as.character(stratum)
            ),
            NA_character_
          )
        ),

        fill = ggplot2::after_stat(stratum)
      ),

      color = "white",
      size = 3.0 * text_size_multiplier,
      fontface = "bold",
      lineheight = 0.86,
      linewidth = 0,
      label.padding = grid::unit(0.14, "lines"),
      label.r = grid::unit(0.06, "lines"),
      show.legend = FALSE
    ) +

    ggplot2::geom_text(
      data = omic_label_positions %>%
        dplyr::filter(!use_external_label),
      ggplot2::aes(
        x = omic_axis,
        y = y,
        label = label
      ),
      inherit.aes = FALSE,
      color = "white",
      size = 3.4 * text_size_multiplier,
      fontface = "bold",
      show.legend = FALSE
    ) +

    ggplot2::geom_segment(
      data = omic_label_positions %>%
        dplyr::filter(use_external_label),
      ggplot2::aes(
        x = segment_x,
        xend = segment_xend,
        y = label_y,
        yend = y
      ),
      inherit.aes = FALSE,
      color = "grey30",
      linewidth = 0.35,
      arrow = grid::arrow(
        length = grid::unit(0.055, "inches"),
        type = "closed"
      ),
      show.legend = FALSE
    ) +

    ggplot2::geom_label(
      data = omic_label_positions %>%
        dplyr::filter(use_external_label),
      ggplot2::aes(
        x = label_x,
        y = label_y,
        label = label
      ),
      inherit.aes = FALSE,
      fill = "white",
      color = "grey15",
      size = 3.0 * text_size_multiplier,
      fontface = "bold",
      linewidth = 0.25,
      label.padding = grid::unit(0.10, "lines"),
      label.r = grid::unit(0.04, "lines"),
      show.legend = FALSE
    ) +

    ggplot2::scale_x_discrete(
      limits = axis_labels,
      position = "top",
      expand = ggplot2::expansion(
        add = c(0.12, 0.75)
      )
    ) +

    ggplot2::labs(
      x = NULL,
      y = NULL
    ) +

    ggplot2::coord_cartesian(clip = "off") +
    shared_theme
}

#' Plot Cross Tissue Trajectory Alluvial
#'
#' @description
#' Classifies the best peripheral-tissue trajectory match for each available
#' cardiac feature-factor assignment and generates female and male alluvial
#' plots with the same left-to-right structure:
#'
#' Tissues -> Trend relationship -> Omics
#'
#' For each cardiac assignment, the best significant peripheral match is chosen
#' using either the lowest raw p-value or adjusted p-value, followed by the
#' strongest absolute correlation.
#'
#' Relationships are classified as:
#' - Conserved: original factor with the same direction, or another factor from
#'   the same temporal trend across all sexes.
#' - Opposed: original factor with the opposite direction.
#' - Different trend: best match belongs to another temporal trend.
#' - Unaligned: no significant match; retained for denominators but not plotted.
#'
#' @param trajectory_fit_results Named list of tissue-level trajectory-fit tables.
#' @param trend_table Data frame containing columns: factor, sex, trend.
#' @param trend_colors Named Conserved/Opposed/Different trend palette; defaults
#'   to `PARAM.CROSS_TISSUE_TRAJECTORY_RELATIONSHIP_COLORS` in config/display.R.
#' @param tissues Tissue display order.
#' @param excluded_omics Raw omics excluded from the figure.
#' @param cor_cutoff Minimum absolute tissue-template correlation.
#' @param p_cutoff Maximum raw or adjusted tissue-template p-value.
#' @param use_adj_p Logical. If TRUE, use tissue_padj; otherwise use
#'   tissue_pvalue.
#' @param text_size_multiplier Numeric multiplier applied to all text in the
#'   alluvial plot.
#' @param external_omic_count_max_fraction Omic-count labels are drawn outside
#'   the stratum when the stratum occupies this fraction or less of the panel's
#'   total omic-axis flow height.
#' @param external_omic_count_label_gap_fraction Vertical gap between an external
#'   omic-count label and the center of its thin stratum, expressed as a
#'   fraction of the panel's total omic-axis flow height.
#'
#' @return Invisibly returns classification tables, summaries, and plot objects.
plot_cross_tissue_trajectory_alluvial <- function(
    trajectory_fit_results, trend_table, output_filepath,
    trend_colors = PARAM.CROSS_TISSUE_TRAJECTORY_RELATIONSHIP_COLORS,
    tissues = names(trajectory_fit_results),
    excluded_omics = c("RRBS", "ATAC_seq", "Ubiquitination"),
    cor_cutoff = 0.4,
    p_cutoff = 0.05,
    use_adj_p = TRUE,
    stratum_padding_width = 0.8,
    text_size_multiplier = 1,
    external_omic_count_max_fraction = 0.08,
    external_omic_count_label_gap_fraction = 0.04,
    output_width = 14,
    output_height = 7
) {


  relationship_levels <- c(
    "Conserved",
    "Different trend",
    "Opposed"
  )

  relationship_labels <- c(
    "Conserved" = "Conserved",
    "Different trend" = "Different trend",
    "Opposed" = "Opposed"
  )

  if (!all(relationship_levels %in% names(trend_colors))) {
    stop(
      "trend_colors must contain: ",
      paste(relationship_levels, collapse = ", ")
    )
  }

  significance_column <- if (use_adj_p) {
    "tissue_padj"
  } else {
    "tissue_pvalue"
  }

  significance_type <- if (use_adj_p) {
    "padj"
  } else {
    "raw_p"
  }

  significance_label <- if (use_adj_p) {
    "adjusted p-value"
  } else {
    "raw p-value"
  }

  # -------------------------------------------------------------------------
  # Validate and prepare the factor-trend table
  # -------------------------------------------------------------------------

  required_trend_columns <- c(
    "factor",
    "sex",
    "trend"
  )

  missing_trend_columns <- setdiff(
    required_trend_columns,
    colnames(trend_table)
  )

  if (length(missing_trend_columns) > 0) {
    stop(
      "trend_table is missing: ",
      paste(missing_trend_columns, collapse = ", ")
    )
  }

  trend_table <- trend_table %>%
    dplyr::transmute(
      factor = as.character(factor),
      sex = tolower(as.character(sex)),
      trend = as.character(trend)
    ) %>%
    dplyr::distinct()

  if (anyDuplicated(trend_table[c("factor", "sex")]) > 0) {
    stop("trend_table must contain only one trend per factor and sex.")
  }

  tissues <- toupper(tissues)

  # -------------------------------------------------------------------------
  # Combine and validate trajectory-fit results
  # -------------------------------------------------------------------------

  fit_data <- dplyr::bind_rows(
    trajectory_fit_results,
    .id = ".list_tissue"
  )

  required_fit_columns <- c(
    "feature_ID", "original_factor", "tested_factor", "Omic", "sex", "heart_correlation",
    "heart_selected_sex", "tissue_correlation",
    significance_column
  )

  missing_fit_columns <- setdiff(
    required_fit_columns,
    colnames(fit_data)
  )

  if (length(missing_fit_columns) > 0) {
    stop(
      "trajectory_fit_results is missing columns required when use_adj_p = ", use_adj_p, ": ",
      paste(missing_fit_columns, collapse = ", ")
    )
  }

  # Check that cached fit results used the corresponding cardiac selection.
  if ("heart_significance_type" %in% colnames(fit_data)) {

    existing_significance_types <- unique(
      stats::na.omit(as.character(fit_data$heart_significance_type))
    )

    if (
      length(existing_significance_types) > 0 &&
      any(existing_significance_types != significance_type)
    ) {
      stop(
        "trajectory_fit_results was generated using ",
        paste(existing_significance_types, collapse = ", "),
        " cardiac feature selection, but use_adj_p = ", use_adj_p, " requests ", significance_type,
        ". Re-run fit_all_cardiac_factor_trends() with the matching setting."
      )
    }
  }

  if (!"tissue" %in% colnames(fit_data)) {
    fit_data$tissue <- fit_data$.list_tissue
  } else {
    fit_data$tissue <- dplyr::coalesce(
      as.character(fit_data$tissue),
      fit_data$.list_tissue
    )
  }

  fit_data <- fit_data %>%
    dplyr::mutate(
      tissue = toupper(as.character(tissue)),
      feature_ID = as.character(feature_ID),
      original_factor = as.character(original_factor),
      tested_factor = as.character(tested_factor),
      Omic = as.character(Omic),
      sex = tolower(as.character(sex)),
      tissue_significance = .data[[significance_column]]
    ) %>%
    dplyr::filter(
      tissue %in% tissues,
      !Omic %in% excluded_omics,
      heart_selected_sex
    )

  # -------------------------------------------------------------------------
  # Define available cardiac feature-factor assignments
  # -------------------------------------------------------------------------

  available_assignments <- fit_data %>%
    dplyr::distinct(
      tissue, feature_ID, original_factor, Omic, sex,
      heart_correlation
    )

  # -------------------------------------------------------------------------
  # Select best significant tested-factor match per cardiac assignment
  # -------------------------------------------------------------------------

  best_matches <- fit_data %>%
    dplyr::filter(
      !is.na(tissue_correlation),
      !is.na(tissue_significance),
      abs(tissue_correlation) >= cor_cutoff,
      tissue_significance <= p_cutoff
    ) %>%
    dplyr::group_by(
      tissue, feature_ID, original_factor, Omic,
      sex
    ) %>%
    dplyr::arrange(
      tissue_significance,
      dplyr::desc(abs(tissue_correlation)),
      tested_factor,
      .by_group = TRUE
    ) %>%
    dplyr::slice_head(n = 1) %>%
    dplyr::ungroup() %>%
    dplyr::select(
      tissue, feature_ID, original_factor, Omic, sex, tested_factor, tissue_correlation,
      tissue_pvalue, tissue_padj,
      tissue_significance
    )

  # -------------------------------------------------------------------------
  # Attach original and tested temporal trends
  # -------------------------------------------------------------------------

  original_trend_map <- trend_table %>%
    dplyr::rename(
      original_factor = factor,
      original_trend = trend
    )

  tested_trend_map <- trend_table %>%
    dplyr::rename(
      tested_factor = factor,
      tested_trend = trend
    )

  factor_trend_compatibility <- prepare_factor_trend_compatibility(trend_table)

  classified_assignments <- available_assignments %>%
    dplyr::left_join(
      best_matches,
      by = c(
        "tissue", "feature_ID", "original_factor", "Omic",
        "sex"
      )
    ) %>%
    dplyr::left_join(
      original_trend_map,
      by = c("original_factor", "sex")
    ) %>%
    dplyr::left_join(
      tested_trend_map,
      by = c("tested_factor", "sex")
    ) %>%
    dplyr::left_join(
      factor_trend_compatibility,
      by = c("original_factor", "tested_factor")
    )

  missing_original_trends <- classified_assignments %>%
    dplyr::filter(is.na(original_trend)) %>%
    dplyr::distinct(original_factor, sex)

  if (nrow(missing_original_trends) > 0) {
    stop(
      "Missing original-factor mappings in trend_table: ",
      paste(
        paste(
          missing_original_trends$original_factor,
          missing_original_trends$sex,
          sep = "/"
        ),
        collapse = ", "
      )
    )
  }

  missing_tested_trends <- classified_assignments %>%
    dplyr::filter(
      !is.na(tested_factor),
      is.na(tested_trend)
    ) %>%
    dplyr::distinct(tested_factor, sex)

  if (nrow(missing_tested_trends) > 0) {
    stop(
      "Missing tested-factor mappings in trend_table: ",
      paste(
        paste(
          missing_tested_trends$tested_factor,
          missing_tested_trends$sex,
          sep = "/"
        ),
        collapse = ", "
      )
    )
  }

  classified_assignments <- classified_assignments %>%
    dplyr::mutate(
      same_factor =
        !is.na(.data$tested_factor) &
        .data$tested_factor == .data$original_factor,

      same_direction =
        .data$same_factor &
        !is.na(.data$heart_correlation) &
        !is.na(.data$tissue_correlation) &
        sign(.data$heart_correlation) == sign(.data$tissue_correlation),

      globally_same_trend =
        !.data$same_factor &
        !is.na(.data$same_trend_all_sexes) &
        .data$same_trend_all_sexes,

      relationship = dplyr::case_when(
        is.na(.data$tested_factor) ~ "Unaligned",

        .data$same_factor & .data$same_direction ~ "Conserved",
        .data$same_factor & !.data$same_direction ~ "Opposed",

        .data$globally_same_trend ~ "Conserved",

        TRUE ~ "Different trend"
      )
    )

  # -------------------------------------------------------------------------
  # Calculate tissue-level alignment prevalence
  # -------------------------------------------------------------------------

  tissue_availability <- classified_assignments %>%
    dplyr::group_by(tissue, sex) %>%
    dplyr::summarise(
      n_available = dplyr::n(),
      n_aligned = sum(relationship != "Unaligned"),
      fraction_aligned = n_aligned / n_available,
      .groups = "drop"
    ) %>%
    dplyr::mutate(
      tissue_node = paste0(
        tissue,
        "\n",
        scales::percent(
          fraction_aligned,
          accuracy = 0.1
        ),
        " aligned"
      )
    )

  # -------------------------------------------------------------------------
  # Count unique aligned features represented by each omic
  # -------------------------------------------------------------------------

  omic_feature_counts <- classified_assignments %>%
    dplyr::filter(relationship != "Unaligned") %>%
    dplyr::group_by(sex, Omic) %>%
    dplyr::summarise(
      n_unique_features = dplyr::n_distinct(feature_ID),
      .groups = "drop"
    )

  # -------------------------------------------------------------------------
  # Summarize plotted flows
  # -------------------------------------------------------------------------

  flow_data <- classified_assignments %>%
    dplyr::filter(relationship != "Unaligned") %>%
    dplyr::count(
      tissue, sex, relationship, Omic,
      name = "n_assignments"
    ) %>%
    dplyr::left_join(
      tissue_availability,
      by = c("tissue", "sex")
    ) %>%
    dplyr::left_join(
      omic_feature_counts,
      by = c("sex", "Omic")
    ) %>%
    dplyr::mutate(
      flow_weight = n_assignments / n_available,

      relationship = factor(
        relationship,
        levels = relationship_levels
      ),

      Omic_Label = unname(PARAM.OMIC_NAME[Omic])
    ) %>%
    dplyr::filter(!is.na(Omic_Label))

  if (nrow(flow_data) == 0) {
    stop(
      "No aligned assignments remain using ", significance_label, " <= ", p_cutoff,
      " and |correlation| >= ", cor_cutoff,
      "."
    )
  }

  # -------------------------------------------------------------------------
  # Establish consistent ordering
  # -------------------------------------------------------------------------

  plotted_omics <- PARAM.OMIC_ORDER[
    PARAM.OMIC_ORDER %in%
      unique(flow_data$Omic_Label)
  ]

  female_tissues <- tissue_availability %>%
    dplyr::filter(sex == "female") %>%
    dplyr::mutate(
      tissue = factor(tissue, levels = tissues)
    ) %>%
    dplyr::arrange(tissue) %>%
    dplyr::pull(tissue_node)

  male_tissues <- tissue_availability %>%
    dplyr::filter(sex == "male") %>%
    dplyr::mutate(
      tissue = factor(tissue, levels = tissues)
    ) %>%
    dplyr::arrange(tissue) %>%
    dplyr::pull(tissue_node)

  flow_data <- flow_data %>%
    dplyr::mutate(
      tissue_node = factor(
        tissue_node,
        levels = unique(c(female_tissues, male_tissues))
      ),

      Omic_Label = factor(
        Omic_Label,
        levels = plotted_omics
      )
    )

  # -------------------------------------------------------------------------
  # Shared plotting theme
  # -------------------------------------------------------------------------

  shared_theme <- ggplot2::theme_minimal(base_size = 10 * text_size_multiplier) +
    ggplot2::theme(
      axis.text.x = ggplot2::element_text(
        face = "bold",
        color = "grey20",
        size = 10 * text_size_multiplier,
        margin = ggplot2::margin(t = 7)
      ),

      axis.text.y = ggplot2::element_blank(),
      axis.ticks = ggplot2::element_blank(),
      panel.grid = ggplot2::element_blank(),

      legend.position = "bottom",
      legend.box = "horizontal",
      legend.box.just = "center",

      legend.title = ggplot2::element_text(
        face = "bold",
        size = 9 * text_size_multiplier
      ),

      legend.text = ggplot2::element_text(size = 8 * text_size_multiplier),

      plot.margin = ggplot2::margin(
        t = 5,
        r = 15,
        b = 5,
        l = 15
      )
    )

  # -------------------------------------------------------------------------
  # Build and combine plots
  # -------------------------------------------------------------------------

  female_plot <- .build_trajectory_alluvial_side(
    flow_data, "female", plotted_omics, trend_colors, relationship_levels,
    relationship_labels, shared_theme, text_size_multiplier,
    stratum_padding_width, external_omic_count_max_fraction, external_omic_count_label_gap_fraction
  )

  male_plot <- .build_trajectory_alluvial_side(
    flow_data, "male", plotted_omics, trend_colors, relationship_levels,
    relationship_labels, shared_theme, text_size_multiplier,
    stratum_padding_width, external_omic_count_max_fraction, external_omic_count_label_gap_fraction
  )

  combined_plot <- patchwork::wrap_plots(
    female_plot,
    male_plot,
    nrow = 1,
    widths = c(1, 1),
    guides = "collect"
  ) +

    patchwork::plot_annotation(
      title = paste0(
        "Cross-Tissue Alignment of Cardiac Temporal Programs"
      ),

      subtitle = paste0(
        "Flow widths represent aligned cardiac assignments relative to every ",
        "assignment available within each tissue and sex; matches defined ", "using ",
        significance_label, " <= ", p_cutoff, " and |r| >= ",
        cor_cutoff
      ),

      theme = ggplot2::theme(
        plot.title = ggplot2::element_text(
          face = "bold",
          size = 15 * text_size_multiplier
        ),

        plot.subtitle = ggplot2::element_text(
          color = "grey30",
          size = 10 * text_size_multiplier
        )
      )
    )

  combined_plot <- combined_plot &
    ggplot2::theme(
      legend.position = "bottom"
    )

  # -------------------------------------------------------------------------
  # Save
  # -------------------------------------------------------------------------

  dir.create(
    dirname(output_filepath),
    recursive = TRUE,
    showWarnings = FALSE
  )

  ggplot2::ggsave(
    filename = output_filepath,
    plot = combined_plot,
    width = output_width,
    height = output_height,
    dpi = 600
  )

  invisible(
    list(
      significance_type = significance_type,
      significance_column = significance_column,
      classified_assignments = classified_assignments,
      best_matches = best_matches,
      tissue_availability = tissue_availability,
      omic_feature_counts = omic_feature_counts,
      flow_data = flow_data,
      female_plot = female_plot,
      male_plot = male_plot,
      combined_plot = combined_plot
    )
  )
}
