# Cross Tissue Pathways
# Reusable calculations and plotting; display selections are supplied by analysis callers.

#' Prepare Cardiac Ora Tables
#'
#' @description
#' Reads only `*_ORA_factor_quantified.tsv` files and returns one standardized
#' ORA table with the columns required by `map_cardiac_enrichment_cross_sex()`.
#'
#' @param enrichment_cutoff Maximum enrichment p-value.
#' @param excluded_omics Character vector of omics to exclude.
#'
#' @return Standardized ORA data frame.
prepare_cardiac_ora_tables <- function(
    ora_folder,
    enrichment_cutoff = 0.05,
    excluded_omics = c("RRBS", "ATAC_seq", "Ubiquitination")
) {


  ora_files <- list.files(
    ora_folder,
    pattern = "_ORA_factor_quantified\\.tsv$",
    full.names = TRUE
  )

  if (length(ora_files) == 0) {
    stop("No *_ORA_factor_quantified.tsv files found in: ", ora_folder, call. = FALSE)
  }

  read_one_ora <- function(path) {

    source_name <- sub("_ORA_factor_quantified\\.tsv$", "", basename(path))

    df <- utils::read.table(
      path,
      header = TRUE,
      sep = "\t",
      quote = "",
      stringsAsFactors = FALSE,
      check.names = FALSE
    )

    enrichment_candidates <- c(
      "p_value", "p.adjust", "pvalue",
      "adj_p_value"
    )

    enrichment_column <- enrichment_candidates[
      enrichment_candidates %in% colnames(df)
    ][1]

    if (is.na(enrichment_column)) {
      stop("No enrichment p-value column found in: ", path, call. = FALSE)
    }

    required_columns <- c(
      "factor", "view", "direction", "term_id", "term_name",
      "intersection"
    )

    missing_columns <- setdiff(required_columns, colnames(df))

    if (length(missing_columns) > 0) {
      stop(
        "ORA file is missing required columns: ",
        basename(path),
        " | missing: ",
        paste(missing_columns, collapse = ", "),
        call. = FALSE
      )
    }

    if (!"source_db" %in% colnames(df)) {
      df$source_db <- source_name
    }

    df %>%
      dplyr::transmute(
        factor = as.character(.data$factor),
        view = as.character(.data$view),
        direction = as.character(.data$direction),
        term_id = as.character(.data$term_id),
        term_name = as.character(.data$term_name),
        source_db = as.character(.data$source_db),
        intersection = as.character(.data$intersection),
        enrichment_pvalue = as.numeric(.data[[enrichment_column]])
      ) %>%
      dplyr::filter(
        !.data$view %in% excluded_omics,
        !is.na(.data$enrichment_pvalue),
        .data$enrichment_pvalue <= enrichment_cutoff,
        !is.na(.data$intersection),
        .data$intersection != ""
      )
  }

  dplyr::bind_rows(lapply(ora_files, read_one_ora)) %>%
    dplyr::distinct()
}

#' Map Cardiac Enrichment Cross Sex
#'
#' @description
#' Tests whether exact features contributing to cardiac-enriched terms
#' preferentially exhibit Conserved, Opposed, or Different trend outcomes in
#' peripheral tissues.
#'
#' Cardiac and peripheral evidence are combined across sexes for the primary
#' analysis. Female- and male-specific counts and feature/gene lists are retained
#' as annotations.
#'
#' Exact feature IDs are used as the statistical unit, preserving PTM-site
#' specificity. Peripheral factor and trend assignments are reported
#' descriptively but do not define separate Fisher tests.
#'
#' Only term/tissue/outcome combinations with at least one aligned feature are
#' reported.
#'
#' @param selected_features_heart Cardiac selected-feature correlation table.
#' @param features_weights Cardiac MOFA feature-weight table.
#' @param trajectory_fit_results Named list of peripheral trajectory-fit tables.
#' @param trend_table Data frame containing factor, sex, and trend assignments.
#' @param feature_to_gene Feature-to-gene mapping table.
#' @param tissues Character vector of peripheral tissues.
#' @param excluded_omics Character vector of omics to exclude.
#' @param cor_cutoff Minimum absolute cardiac/peripheral correlation.
#' @param p_cutoff Maximum cardiac/peripheral significance threshold.
#' @param use_adj_p If TRUE, use adjusted p-values; otherwise raw p-values.
#' @param enrichment_cutoff Maximum cardiac enrichment p-value.
#' @param rerun If FALSE and all expected files exist, read existing results.
#'
#' @details
#' Saves only `All_tissues_cardiac_term_outcome_detail.tsv`, the pathway
#' statistics and gene/feature lists consumed by the category plot. Feature
#' assignments remain internal to the calculation. Cached loading requires
#' only this detail table; a missing cache stops unless rerun is TRUE.
#'
#' @return List containing `combined_detail`.
#' @md
map_cardiac_enrichment_cross_sex <- function(
    ora_folder, selected_features_heart, features_weights, trajectory_fit_results, trend_table,
    feature_to_gene,
    tissues = names(trajectory_fit_results),
    excluded_omics = c("RRBS", "ATAC_seq", "Ubiquitination"),
    cor_cutoff = 0.4,
    p_cutoff = 0.05,
    use_adj_p = TRUE,
    enrichment_cutoff = 0.05,
    output_folder,
    rerun = FALSE
) {

  # =========================================================================
  # 0. Output paths and cache
  # =========================================================================

  if (!dir.exists(output_folder)) {
    dir.create(output_folder, recursive = TRUE)
  }

  combined_detail_path <- file.path(
    output_folder, "All_tissues_cardiac_term_outcome_detail.tsv"
  )

  read_tsv <- function(path) {
    utils::read.table(
      path,
      header = TRUE,
      sep = "\t",
      quote = "",
      stringsAsFactors = FALSE,
      check.names = FALSE
    )
  }

  if (!isTRUE(rerun)) {
    require_saved_tables(combined_detail_path)
    return(list(combined_detail = read_tsv(combined_detail_path) %>%
                  dplyr::filter(.data$tissue %in% tissues)))
  }

  # =========================================================================
  # Helpers
  # =========================================================================

  collapse_values <- function(x) {

    values <- sort(unique(as.character(
      x[!is.na(x) & x != ""]
    )))

    if (length(values) == 0) {
      return("")
    }

    paste(values, collapse = ",")
  }

  safe_ratio <- function(numerator, denominator) {
    dplyr::if_else(
      denominator > 0,
      numerator / denominator,
      0
    )
  }

  # =========================================================================
  # 1. Standardize mappings
  # =========================================================================

  feature_gene_map <- feature_to_gene %>%
    dplyr::transmute(
      feature_ID = as.character(.data$feature_ID),
      mapped_gene = as.character(.data$rat_gene_name)
    ) %>%
    dplyr::filter(
      !is.na(.data$mapped_gene),
      .data$mapped_gene != ""
    ) %>%
    dplyr::distinct()

  weight_view_column <- if ("view" %in% colnames(features_weights)) {
    "view"
  } else if ("view_raw" %in% colnames(features_weights)) {
    "view_raw"
  } else {
    stop("features_weights must contain `view` or `view_raw`.")
  }

  weight_map <- features_weights %>%
    dplyr::transmute(
      feature_ID = as.character(.data$feature_ID),
      factor_heart = as.character(.data$factor),
      omic = as.character(.data[[weight_view_column]]),
      weight = as.numeric(.data$value),
      direction_heart = dplyr::if_else(.data$weight > 0, "Up", "Down")
    ) %>%
    dplyr::filter(!.data$omic %in% excluded_omics) %>%
    dplyr::distinct()

  trend_map <- trend_table %>%
    dplyr::transmute(
      factor = as.character(.data$factor),
      sex = tolower(as.character(.data$sex)),
      trend = tools::toTitleCase(tolower(as.character(.data$trend)))
    ) %>%
    dplyr::distinct()

  factor_trend_compatibility <- prepare_factor_trend_compatibility(trend_map)

  # =========================================================================
  # 2. Select cardiac features by sex
  # =========================================================================

  heart_p_columns <- if (use_adj_p) {
    c(female = "female_padj", male = "male_padj")
  } else {
    c(female = "female_pvalue", male = "male_pvalue")
  }

  missing_heart_columns <- setdiff(
    unname(heart_p_columns),
    colnames(selected_features_heart)
  )

  if (length(missing_heart_columns) > 0) {
    stop(
      "Missing cardiac significance columns: ",
      paste(missing_heart_columns, collapse = ", ")
    )
  }

  heart_features <- selected_features_heart %>%
    dplyr::transmute(
      feature_ID = as.character(.data$feature_ID),
      factor_heart = as.character(.data$factor),
      omic = as.character(.data$view_raw),

      existing_gene = if ("rat_gene_name" %in% colnames(.)) {
        as.character(.data$rat_gene_name)
      } else {
        NA_character_
      },

      female_correlation = as.numeric(.data$female_correlation),
      male_correlation = as.numeric(.data$male_correlation),

      female_significance =
        as.numeric(.data[[heart_p_columns[["female"]]]]),

      male_significance =
        as.numeric(.data[[heart_p_columns[["male"]]]])
    ) %>%
    dplyr::filter(!.data$omic %in% excluded_omics) %>%
    dplyr::left_join(feature_gene_map, by = "feature_ID") %>%
    dplyr::mutate(
      gene = dplyr::coalesce(.data$existing_gene, .data$mapped_gene)
    ) %>%
    dplyr::select(-dplyr::any_of(c("existing_gene", "mapped_gene"))) %>%
    dplyr::inner_join(
      weight_map,
      by = c("feature_ID", "factor_heart", "omic")
    ) %>%
    dplyr::filter(!is.na(.data$gene), .data$gene != "")

  selected_heart_features <- dplyr::bind_rows(

    heart_features %>%
      dplyr::filter(
        !is.na(.data$female_significance),
        .data$female_significance <= p_cutoff,
        !is.na(.data$female_correlation),
        abs(.data$female_correlation) >= cor_cutoff
      ) %>%
      dplyr::mutate(sex = "female"),

    heart_features %>%
      dplyr::filter(
        !is.na(.data$male_significance),
        .data$male_significance <= p_cutoff,
        !is.na(.data$male_correlation),
        abs(.data$male_correlation) >= cor_cutoff
      ) %>%
      dplyr::mutate(sex = "male")
  ) %>%
    dplyr::select(
      .data$feature_ID, .data$gene, .data$factor_heart, .data$omic, .data$direction_heart,
      .data$sex
    ) %>%
    dplyr::distinct() %>%
    dplyr::left_join(
      trend_map %>%
        dplyr::rename(
          factor_heart = .data$factor,
          trend_heart = .data$trend
        ),
      by = c("factor_heart", "sex")
    )

  # =========================================================================
  # 3. Expand cardiac enrichment terms to exact selected features
  # =========================================================================

  ora_results <- prepare_cardiac_ora_tables(
    ora_folder = ora_folder,
    enrichment_cutoff = enrichment_cutoff,
    excluded_omics = excluded_omics
  )

  term_genes <- ora_results %>%
    dplyr::transmute(
      term_id = as.character(.data$term_id),
      term_name = as.character(.data$term_name),
      source_db = as.character(.data$source_db),
      omic = as.character(.data$view),
      factor_heart = as.character(.data$factor),
      direction_heart = as.character(.data$direction),
      enrichment_pvalue = .data$enrichment_pvalue,
      gene = as.character(.data$intersection)
    ) %>%
    dplyr::filter(!.data$omic %in% excluded_omics) %>%
    tidyr::separate_rows(.data$gene, sep = "[/,;]") %>%
    dplyr::mutate(gene = trimws(.data$gene)) %>%
    dplyr::filter(!is.na(.data$gene), .data$gene != "") %>%
    dplyr::distinct()

  term_heart_features <- term_genes %>%
    dplyr::inner_join(
      selected_heart_features,
      by = c(
        "gene", "factor_heart", "omic",
        "direction_heart"
      )
    ) %>%
    dplyr::distinct()

  # =========================================================================
  # 4. Classify sex-specific peripheral feature outcomes
  # =========================================================================

  tissue_p_column <- if (use_adj_p) {
    "tissue_padj"
  } else {
    "tissue_pvalue"
  }

  trajectory_data <- purrr::imap_dfr(
    trajectory_fit_results[tissues],
    function(df, tissue_name) {
      df %>% dplyr::mutate(tissue = tissue_name)
    }
  )

  if (!tissue_p_column %in% colnames(trajectory_data)) {
    stop("Missing peripheral significance column: ", tissue_p_column)
  }

  trajectory_data <- trajectory_data %>%
    dplyr::transmute(
      tissue = as.character(.data$tissue),
      feature_ID = as.character(.data$feature_ID),
      factor_heart = as.character(.data$original_factor),
      factor_tissue = as.character(.data$tested_factor),
      omic = as.character(.data$Omic),
      sex = tolower(as.character(.data$sex)),
      tissue_correlation = as.numeric(.data$tissue_correlation),
      tissue_significance = as.numeric(.data[[tissue_p_column]])
    ) %>%
    dplyr::filter(!.data$omic %in% excluded_omics) %>%
    dplyr::left_join(
      trend_map %>%
        dplyr::rename(
          factor_heart = .data$factor,
          trend_heart = .data$trend
        ),
      by = c("factor_heart", "sex")
    ) %>%
    dplyr::left_join(
      trend_map %>%
        dplyr::rename(
          factor_tissue = .data$factor,
          trend_tissue = .data$trend
        ),
      by = c("factor_tissue", "sex")
    ) %>%
    dplyr::left_join(
      factor_trend_compatibility,
      by = c(
        "factor_heart" = "original_factor",
        "factor_tissue" = "tested_factor"
      )
    ) %>%
    dplyr::mutate(
      significant_fit =
        !is.na(.data$tissue_significance) &
        .data$tissue_significance <= p_cutoff &
        !is.na(.data$tissue_correlation) &
        abs(.data$tissue_correlation) >= cor_cutoff,

      globally_same_trend =
        !is.na(.data$same_trend_all_sexes) &
        .data$same_trend_all_sexes,

      outcome = dplyr::case_when(
        is.na(.data$factor_tissue) |
          is.na(.data$trend_tissue) |
          is.na(.data$trend_heart) ~ "Unaligned",

        .data$globally_same_trend &
          .data$tissue_correlation >= 0 ~ "Conserved",

        .data$globally_same_trend &
          .data$tissue_correlation < 0 ~ "Opposed",

        TRUE ~ "Different trend"
      )
    )

  eligible_features <- trajectory_data %>%
    dplyr::distinct(
      .data$tissue, .data$sex, .data$factor_heart, .data$omic,
      .data$feature_ID
    ) %>%
    dplyr::inner_join(
      selected_heart_features,
      by = c("feature_ID", "factor_heart", "omic", "sex")
    ) %>%
    dplyr::distinct()

  best_fits <- trajectory_data %>%
    dplyr::filter(.data$significant_fit) %>%
    dplyr::arrange(
      .data$tissue, .data$sex, .data$factor_heart, .data$omic, .data$feature_ID,
      .data$tissue_significance,
      dplyr::desc(abs(.data$tissue_correlation))
    ) %>%
    dplyr::group_by(
      .data$tissue, .data$sex, .data$factor_heart, .data$omic,
      .data$feature_ID
    ) %>%
    dplyr::slice_head(n = 1) %>%
    dplyr::ungroup() %>%
    dplyr::select(
      .data$tissue, .data$sex, .data$factor_heart, .data$omic, .data$feature_ID,
      .data$factor_tissue, .data$trend_tissue, .data$tissue_correlation, .data$tissue_significance,
      .data$outcome
    )

  feature_outcomes <- eligible_features %>%
    dplyr::left_join(
      best_fits,
      by = c(
        "tissue", "sex", "factor_heart", "omic",
        "feature_ID"
      )
    ) %>%
    dplyr::mutate(
      outcome = dplyr::coalesce(.data$outcome, "Unaligned")
    )

  # =========================================================================
  # 5. Keep aligned term-feature details only
  # =========================================================================

  term_feature_detail <- term_heart_features %>%
    dplyr::inner_join(
      feature_outcomes,
      by = c(
        "feature_ID", "gene", "factor_heart", "omic", "direction_heart", "sex",
        "trend_heart"
      ),
      relationship = "many-to-many"
    ) %>%
    dplyr::filter(
      .data$outcome %in% c(
        "Conserved",
        "Opposed",
        "Different trend"
      )
    ) %>%
    dplyr::distinct()

  # =========================================================================
  # 6. Summarize cardiac term features across sexes
  # =========================================================================

  heart_term_summary <- term_heart_features %>%
    dplyr::group_by(
      .data$term_id, .data$term_name, .data$source_db, .data$omic, .data$factor_heart,
      .data$direction_heart,
      .data$enrichment_pvalue
    ) %>%
    dplyr::summarise(
      trend_heart = collapse_values(.data$trend_heart),

      n_features_heart = dplyr::n_distinct(.data$feature_ID),

      n_features_female_heart = dplyr::n_distinct(
        .data$feature_ID[.data$sex == "female"]
      ),

      n_features_male_heart = dplyr::n_distinct(
        .data$feature_ID[.data$sex == "male"]
      ),

      n_genes_heart = dplyr::n_distinct(.data$gene),

      n_genes_female_heart = dplyr::n_distinct(
        .data$gene[.data$sex == "female"]
      ),

      n_genes_male_heart = dplyr::n_distinct(
        .data$gene[.data$sex == "male"]
      ),

      all_feature_ID_heart = collapse_values(.data$feature_ID),

      female_feature_ID_heart = collapse_values(
        .data$feature_ID[.data$sex == "female"]
      ),

      male_feature_ID_heart = collapse_values(
        .data$feature_ID[.data$sex == "male"]
      ),

      all_genes_heart = collapse_values(.data$gene),

      female_genes_heart = collapse_values(
        .data$gene[.data$sex == "female"]
      ),

      male_genes_heart = collapse_values(
        .data$gene[.data$sex == "male"]
      ),

      .groups = "drop"
    )

  # =========================================================================
  # 7. Summarize aligned tissue features across sexes
  # =========================================================================

  tissue_outcome_summary <- term_feature_detail %>%
    dplyr::group_by(
      .data$term_id, .data$term_name, .data$source_db, .data$omic, .data$factor_heart,
      .data$direction_heart, .data$enrichment_pvalue, .data$tissue,
      .data$outcome
    ) %>%
    dplyr::summarise(
      factor_tissue = collapse_values(.data$factor_tissue),
      trend_tissue = collapse_values(.data$trend_tissue),

      n_features_tissue = dplyr::n_distinct(.data$feature_ID),

      n_features_female_tissue = dplyr::n_distinct(
        .data$feature_ID[.data$sex == "female"]
      ),

      n_features_male_tissue = dplyr::n_distinct(
        .data$feature_ID[.data$sex == "male"]
      ),

      n_genes_tissue = dplyr::n_distinct(.data$gene),

      n_genes_female_tissue = dplyr::n_distinct(
        .data$gene[.data$sex == "female"]
      ),

      n_genes_male_tissue = dplyr::n_distinct(
        .data$gene[.data$sex == "male"]
      ),

      all_feature_ID_tissue = collapse_values(.data$feature_ID),

      female_feature_ID_tissue = collapse_values(
        .data$feature_ID[.data$sex == "female"]
      ),

      male_feature_ID_tissue = collapse_values(
        .data$feature_ID[.data$sex == "male"]
      ),

      all_genes_tissue = collapse_values(.data$gene),

      female_genes_tissue = collapse_values(
        .data$gene[.data$sex == "female"]
      ),

      male_genes_tissue = collapse_values(
        .data$gene[.data$sex == "male"]
      ),

      .groups = "drop"
    ) %>%
    dplyr::left_join(
      heart_term_summary,
      by = c(
        "term_id", "term_name", "source_db", "omic", "factor_heart", "direction_heart",
        "enrichment_pvalue"
      )
    ) %>%
    dplyr::mutate(
      ratio_overlap = safe_ratio(
        .data$n_features_tissue,
        .data$n_features_heart
      ),

      ratio_overlap_female = safe_ratio(
        .data$n_features_female_tissue,
        .data$n_features_female_heart
      ),

      ratio_overlap_male = safe_ratio(
        .data$n_features_male_tissue,
        .data$n_features_male_heart
      )
    )

  # =========================================================================
  # 8. Cross-sex Fisher tests
  # =========================================================================

  fisher_results <- lapply(
    seq_len(nrow(tissue_outcome_summary)),
    function(i) {

      current <- tissue_outcome_summary[i, , drop = FALSE]

      current_term_features <- term_heart_features %>%
        dplyr::filter(
          .data$term_id == current$term_id,
          .data$source_db == current$source_db,
          .data$omic == current$omic,
          .data$factor_heart == current$factor_heart,
          .data$direction_heart == current$direction_heart
        ) %>%
        dplyr::pull(.data$feature_ID) %>%
        unique()

      current_universe <- feature_outcomes %>%
        dplyr::filter(
          .data$tissue == current$tissue,
          .data$omic == current$omic,
          .data$factor_heart == current$factor_heart,
          .data$direction_heart == current$direction_heart
        ) %>%
        dplyr::pull(.data$feature_ID) %>%
        unique()

      current_outcome_features <- feature_outcomes %>%
        dplyr::filter(
          .data$tissue == current$tissue,
          .data$omic == current$omic,
          .data$factor_heart == current$factor_heart,
          .data$direction_heart == current$direction_heart,
          .data$outcome == current$outcome
        ) %>%
        dplyr::pull(.data$feature_ID) %>%
        unique()

      current_term_features <- intersect(
        current_term_features,
        current_universe
      )

      non_term_features <- setdiff(
        current_universe,
        current_term_features
      )

      a <- length(intersect(
        current_term_features,
        current_outcome_features
      ))

      b <- length(setdiff(
        current_term_features,
        current_outcome_features
      ))

      c <- length(intersect(
        non_term_features,
        current_outcome_features
      ))

      d <- length(setdiff(
        non_term_features,
        current_outcome_features
      ))

      fisher_test <- tryCatch(
        stats::fisher.test(
          matrix(c(a, b, c, d), nrow = 2, byrow = TRUE),
          alternative = "greater"
        ),
        error = function(e) NULL
      )

      data.frame(
        row_id = i,

        fisher_pvalue = if (is.null(fisher_test)) {
          1
        } else {
          fisher_test$p.value
        },

        fisher_odds_ratio = if (
          is.null(fisher_test) ||
          length(fisher_test$estimate) == 0
        ) {
          0
        } else {
          unname(fisher_test$estimate)
        }
      )
    }
  ) %>%
    dplyr::bind_rows()

  tissue_outcome_summary <- tissue_outcome_summary %>%
    dplyr::mutate(row_id = dplyr::row_number()) %>%
    dplyr::left_join(fisher_results, by = "row_id") %>%
    dplyr::select(-.data$row_id) %>%
    dplyr::group_by(.data$tissue, .data$omic, .data$outcome) %>%
    dplyr::mutate(
      fisher_padj = stats::p.adjust(
        .data$fisher_pvalue,
        method = "BH"
      )
    ) %>%
    dplyr::ungroup()

  # =========================================================================
  # 9. Create the retained detailed result table
  # =========================================================================

  detailed_results <- tissue_outcome_summary %>%
    dplyr::select(
      .data$term_id, .data$term_name, .data$source_db, .data$omic,

      .data$factor_heart, .data$trend_heart, .data$direction_heart,

      .data$n_features_heart, .data$n_features_female_heart, .data$n_features_male_heart,

      .data$n_genes_heart, .data$n_genes_female_heart, .data$n_genes_male_heart,

      .data$enrichment_pvalue,

      .data$outcome, .data$tissue, .data$factor_tissue, .data$trend_tissue,

      .data$n_features_tissue, .data$n_features_female_tissue, .data$n_features_male_tissue,

      .data$n_genes_tissue, .data$n_genes_female_tissue, .data$n_genes_male_tissue,

      .data$fisher_pvalue, .data$fisher_padj, .data$fisher_odds_ratio,

      .data$ratio_overlap, .data$ratio_overlap_female, .data$ratio_overlap_male,

      .data$all_feature_ID_heart, .data$female_feature_ID_heart, .data$male_feature_ID_heart,

      .data$all_genes_heart, .data$female_genes_heart, .data$male_genes_heart,

      .data$all_feature_ID_tissue, .data$female_feature_ID_tissue, .data$male_feature_ID_tissue,

      .data$all_genes_tissue,
      .data$female_genes_tissue,
      .data$male_genes_tissue
    )

  # =========================================================================
  # 10. Save the reusable pathway-detail table
  # =========================================================================

  write_result <- function(df, path) {
    utils::write.table(
      df,
      path,
      sep = "\t",
      row.names = FALSE,
      quote = FALSE,
      na = ""
    )
  }

  write_result(detailed_results, combined_detail_path)

  return(list(
    combined_detail = detailed_results
  ))
}

#' Plot Single-Tissue Cardiac-Program Category Outcomes
#'
#' @description
#' Summarizes conserved, different-trend and opposed cardiac-program evidence in
#' one peripheral tissue, with Transcripts, Proteins, Metabolites and PTM columns.
#' Transcript/protein/PTM cells count unique genes; metabolite cells count unique
#' feature IDs. Repeated genes across pathway terms or sexes are counted once
#' within each category, molecular layer and outcome.
#'
#' @param detail_table Detailed pathway results from `map_cardiac_enrichment_cross_sex()`.
#' @param tissues One peripheral tissue; defaults to SKMGN.
#' @param category_order Category display order from config/display.R.
#' @param outcome_colors Named Conserved/Different trend/Opposed colors from config.
#' @param combine_sexes Pool sexes in the gene-only `summary_table` when TRUE.
#'   The figure and evidence summary always pool sexes; gene-only sex-specific
#'   summaries remain available in memory.
#' @param trajectory_fit_results Peripheral trajectory fits used for metabolites.
#' @param selected_features_heart Cardiac feature assignments used for metabolites.
#' @param trend_table Sex-specific factor/trend map used for metabolite classification.
#' @param metabolite_class_map Optional RefMet mapping for metabolite category assignment.
#' @param cor_cutoff Inclusive absolute correlation cutoff for metabolite selection/fits.
#' @param p_cutoff Inclusive metabolite cardiac/peripheral significance cutoff.
#' @param use_adj_p Use adjusted p-values for metabolite selection/fits when TRUE.
#' @param show_sex_markers Add compact F/M support labels in plotted cells.
#' @param evidence_group_order Raw layer keys in plot order: Transcriptomic,
#'   Proteomic, Metabolites and PTM by default.
#' @param evidence_group_labels Named display labels matching the layer keys.
#' @param output_dir Optional output directory; NULL returns results without saving.
#' @param output_prefix Filename prefix for the PNG.
#' @param width,height PNG dimensions in inches; exported at 400 dpi.
#'
#' @details
#' Only the PNG is saved. Counts and supporting tables are rebuilt on each call
#' and returned in memory. The evidence summary includes metabolites.
#' The feature-support table records the contributing gene symbols/metabolite
#' IDs, source layers, sexes and terms. The gene table omits metabolites; its
#' pooled and sex-specific summaries also collapse molecular layers. Category
#' counts do not apply an additional Fisher p-value filter to the pathway results.
#' PTM genes combine Acetylation and Phosphorylation and are not PTM-site counts.
#'
#' @return Invisibly returns `plot`, gene-only `summary_table` and
#'   `summary_table_by_sex`, plotted `evidence_summary_table`, `feature_table`,
#'   `gene_table`, `plot_table` and saved `output_files`.
#' @md
plot_cross_tissue_cardiac_category_outcomes <- function(
    detail_table,
    tissues = "SKMGN",
    category_order = PARAM.CROSS_TISSUE_CARDIAC_CATEGORY_ORDER,
    outcome_colors = PARAM.CROSS_TISSUE_TRAJECTORY_RELATIONSHIP_COLORS,
    combine_sexes = TRUE,
    trajectory_fit_results = NULL,
    selected_features_heart = NULL,
    trend_table = NULL,
    metabolite_class_map = NULL,
    cor_cutoff = 0.4,
    p_cutoff = 0.05,
    use_adj_p = TRUE,
    show_sex_markers = FALSE,
    evidence_group_order = names(PARAM.CROSS_TISSUE_CARDIAC_EVIDENCE_LABELS),
    evidence_group_labels = PARAM.CROSS_TISSUE_CARDIAC_EVIDENCE_LABELS,
    output_dir = NULL,
    output_prefix = "Cross_tissue_cardiac_category_outcomes",
    width = 6,
    height = 3.5
) {

  # 1. Validate the selected tissue and display groups.
  tissues <- unique(toupper(tissues))
  if (length(tissues) != 1L) {
    stop("Select one peripheral tissue for the four-layer category panel.", call. = FALSE)
  }
  if (!all(evidence_group_order %in% names(evidence_group_labels))) {
    stop("evidence_group_labels must name every displayed layer.", call. = FALSE)
  }
  required_columns <- c(
    "term_name", "omic", "outcome", "tissue", "female_genes_tissue",
    "male_genes_tissue"
  )

  missing_columns <- setdiff(required_columns, colnames(detail_table))
  if (length(missing_columns) > 0) {
    stop(
      "detail_table is missing required columns: ",
      paste(missing_columns, collapse = ", "),
      call. = FALSE
    )
  }

  # 2. Retain the existing pathway and RefMet category-assignment rules.
  classify_category <- function(term_name) {

    term <- tolower(term_name)

    dplyr::case_when(
      stringr::str_detect(
        term,
        "cardiomyopathy|heart failure|myocardial ischemia|ischemic"
      ) ~ "Cardiomyopathy",

      stringr::str_detect(
        term,
        paste(
          c(
            "contract", "cardiac conduction", "cardiac muscle", "cytoskeleton in muscle",
            "sarcomere", "myofibril", "actin", "focal adhesion", "integrin", "extracellular matrix",
            "extracellular structure", "external encapsulating", "cell-substrate adhesion",
            "cell adhesion",
            "igsf cam"
          ),
          collapse = "|"
        )
      ) ~ "Cardiac structure/function",

      stringr::str_detect(
        term,
        paste(
          c(
            "respiration", "electron transport", "oxidative phosphorylation", "mitochond",
            "atp synthesis", "precursor metabolites and energy", "energy derivation", "tca cycle",
            "citric acid cycle", "complex i", "alzheimer", "parkinson", "huntington", "prion",
            "amyotrophic lateral sclerosis"
          ),
          collapse = "|"
        )
      ) ~ "Mitochondrial energy",

      stringr::str_detect(
        term,
        paste(
          c(
            "fatty acid", "lipid", "ppar", "peroxisome", "acyl-coa", "branched", "bcaa",
            "amino acid", "oxoacid", "organic acid", "carboxylic acid", "pyruvate", "glucose",
            "glucagon", "butanoate", "glyoxylate", "2-oxocarboxylic", "valine", "leucine",
            "isoleucine"
          ),
          collapse = "|"
        )
      ) ~ "Lipid/fuel metabolism",

      stringr::str_detect(
        term,
        "ribosom|translation|mrna|cap-binding|protein turnover|proteasome|protein degradation"
      ) ~ "Translation/protein turnover",

      stringr::str_detect(
        term,
        "immune|complement|coagulation|humoral|cytokine|interferon|inflamm"
      ) ~ "Immune/coagulation",

      TRUE ~ NA_character_
    )
  }


  classify_metabolite_category <- function(feature_id, metabolite_super_class, metabolite_class) {

    text <- paste(
      clean_metabolite_name(feature_id),
      metabolite_super_class,
      metabolite_class
    ) %>%
      tolower()

    dplyr::case_when(
      stringr::str_detect(
        text,
        paste(
          c(
            "tca acid", "citrate", "isocitrate", "succinate", "fumarate", "malate", "oxoglutarate",
            "ketoglutarate", "nadh",
            "nad\\+",
            "fad", "flavin", "atp", "adp", "gtp", "ctp", "utp", "udp", "cdp", "purine",
            "pyrimidine", "monosaccharide", "organic phosphoric", "nicotinamide",
            "phosphoenolpyruvate", "pyruvate", "lactate", "glycerol 3-phosphate",
            "dihydroxyacetone", "fructose 6-phosphate",
            "glucose"
          ),
          collapse = "|"
        )
      ) ~ "Mitochondrial energy",

      stringr::str_detect(
        text,
        paste(
          c(
            "lipid", "fatty", "glycerolipid", "glycerophospholipid", "sphingolipid", "sterol",
            "triacylglycerol", "triradylglycerol", "diacylglycerol", "diradylglycerol", "ceramide",
            "phosphocholine", "phosphoethanolamine", "phosphoglycerol", "phosphoserine",
            "bile acid", "acyl",
            "car\\(",
            "coa\\(",
            "amino acids and peptides", "short-chain", "keto acid", "branched", "valine", "leucine",
            "isoleucine", "arginine", "serine",
            "lysine"
          ),
          collapse = "|"
        )
      ) ~ "Lipid/fuel metabolism",

      TRUE ~ NA_character_
    )
  }

  normalize_metabolite_class_map <- function(class_map) {

    if (is.null(class_map)) {
      return(tibble::tibble(
        feature_ID = character(),
        metabolite = character(),
        metabolite_super_class = character(),
        metabolite_class = character()
      ))
    }

    class_map <- tibble::as_tibble(class_map)


    feature_col <- first_existing_col(c("feature_ID", "metabolite", "metabolite_name", "name"), names(class_map))
    if (is.na(feature_col)) {
      stop(
        "`metabolite_class_map` must contain a feature_ID or metabolite name column.",
        call. = FALSE
      )
    }

    super_col <- first_existing_col(c("metabolite_super_class", "refmet_super_class", "super_class"), names(class_map))
    class_col <- first_existing_col(c("metabolite_class", "refmet_main_class", "main_class", "class"), names(class_map))
    metabolite_col <- first_existing_col(c("metabolite", "refmet_name", "metabolite_name", "name"), names(class_map))

    out <- class_map %>%
      dplyr::transmute(
        feature_ID = as.character(.data[[feature_col]]),
        metabolite = if (!is.na(metabolite_col)) {
          as.character(.data[[metabolite_col]])
        } else {
          clean_metabolite_name(.data[[feature_col]])
        },
        metabolite_super_class = if (!is.na(super_col)) {
          as.character(.data[[super_col]])
        } else {
          NA_character_
        },
        metabolite_class = if (!is.na(class_col)) {
          as.character(.data[[class_col]])
        } else {
          NA_character_
        }
      ) %>%
      dplyr::mutate(
        feature_ID_clean = clean_metabolite_name(.data$feature_ID)
      ) %>%
      dplyr::distinct(.data$feature_ID, .keep_all = TRUE)

    out
  }

  build_metabolite_feature_outcomes <- function() {

    if (
      is.null(trajectory_fit_results) ||
        is.null(selected_features_heart) ||
        is.null(trend_table)
    ) {
      return(tibble::tibble())
    }

    selected_omics <- selected_features_heart %>%
      dplyr::filter(.data$view_raw == "Metabolites")

    if (nrow(selected_omics) == 0) {
      return(tibble::tibble())
    }

    heart_p_columns <- if (use_adj_p) {
      c(female = "female_padj", male = "male_padj")
    } else {
      c(female = "female_pvalue", male = "male_pvalue")
    }

    missing_heart_columns <- setdiff(
      unname(heart_p_columns),
      colnames(selected_omics)
    )

    if (length(missing_heart_columns) > 0) {
      stop(
        "selected_features_heart is missing metabolite significance columns: ",
        paste(missing_heart_columns, collapse = ", "),
        call. = FALSE
      )
    }

    trend_map <- trend_table %>%
      dplyr::transmute(
        factor = as.character(.data$factor),
        sex = tolower(as.character(.data$sex)),
        trend = tools::toTitleCase(tolower(as.character(.data$trend)))
      ) %>%
      dplyr::distinct()

    factor_trend_compatibility <- prepare_factor_trend_compatibility(trend_map)

    selected_metabolites <- dplyr::bind_rows(
      selected_omics %>%
        dplyr::filter(
          !is.na(.data[[heart_p_columns[["female"]]]]),
          .data[[heart_p_columns[["female"]]]] <= p_cutoff,
          !is.na(.data$female_correlation),
          abs(.data$female_correlation) >= cor_cutoff
        ) %>%
        dplyr::mutate(sex = "female"),

      selected_omics %>%
        dplyr::filter(
          !is.na(.data[[heart_p_columns[["male"]]]]),
          .data[[heart_p_columns[["male"]]]] <= p_cutoff,
          !is.na(.data$male_correlation),
          abs(.data$male_correlation) >= cor_cutoff
        ) %>%
        dplyr::mutate(sex = "male")
    ) %>%
      dplyr::transmute(
        feature_ID = as.character(.data$feature_ID),
        factor_heart = as.character(.data$factor),
        omic = as.character(.data$view_raw),
        sex = as.character(.data$sex)
      ) %>%
      dplyr::distinct() %>%
      dplyr::left_join(
        trend_map %>%
          dplyr::rename(
            factor_heart = "factor",
            trend_heart = "trend"
          ),
        by = c("factor_heart", "sex")
      )

    trajectory_data <- purrr::imap_dfr(
      trajectory_fit_results[tissues],
      function(df, tissue_name) {
        df %>% dplyr::mutate(tissue = tissue_name)
      }
    )

    if (nrow(trajectory_data) == 0) {
      return(tibble::tibble())
    }

    tissue_p_column <- if (use_adj_p) {
      "tissue_padj"
    } else {
      "tissue_pvalue"
    }

    if (!tissue_p_column %in% colnames(trajectory_data)) {
      stop("Missing peripheral metabolite significance column: ", tissue_p_column)
    }

    trajectory_data <- trajectory_data %>%
      dplyr::transmute(
        tissue = as.character(.data$tissue),
        feature_ID = as.character(.data$feature_ID),
        factor_heart = as.character(.data$original_factor),
        factor_tissue = as.character(.data$tested_factor),
        omic = as.character(.data$Omic),
        sex = tolower(as.character(.data$sex)),
        tissue_correlation = as.numeric(.data$tissue_correlation),
        tissue_significance = as.numeric(.data[[tissue_p_column]])
      ) %>%
      dplyr::filter(.data$omic == "Metabolites") %>%
      dplyr::left_join(
        trend_map %>%
          dplyr::rename(
            factor_heart = "factor",
            trend_heart = "trend"
          ),
        by = c("factor_heart", "sex")
      ) %>%
      dplyr::left_join(
        trend_map %>%
          dplyr::rename(
            factor_tissue = "factor",
            trend_tissue = "trend"
          ),
        by = c("factor_tissue", "sex")
      ) %>%
      dplyr::left_join(
        factor_trend_compatibility,
        by = c(
          "factor_heart" = "original_factor",
          "factor_tissue" = "tested_factor"
        )
      ) %>%
      dplyr::mutate(
        significant_fit =
          !is.na(.data$tissue_significance) &
            .data$tissue_significance <= p_cutoff &
            !is.na(.data$tissue_correlation) &
            abs(.data$tissue_correlation) >= cor_cutoff,

        globally_same_trend =
          !is.na(.data$same_trend_all_sexes) &
            .data$same_trend_all_sexes,

        outcome = dplyr::case_when(
          is.na(.data$factor_tissue) |
            is.na(.data$trend_tissue) |
            is.na(.data$trend_heart) ~ "Unaligned",

          .data$globally_same_trend &
            .data$tissue_correlation >= 0 ~ "Conserved",

          .data$globally_same_trend &
            .data$tissue_correlation < 0 ~ "Opposed",

          TRUE ~ "Different trend"
        )
      )

    if (nrow(trajectory_data) == 0) {
      return(tibble::tibble())
    }

    eligible_features <- trajectory_data %>%
      dplyr::distinct(
        .data$tissue, .data$sex, .data$factor_heart, .data$omic,
        .data$feature_ID
      ) %>%
      dplyr::inner_join(
        selected_metabolites,
        by = c("feature_ID", "factor_heart", "omic", "sex")
      ) %>%
      dplyr::distinct()

    best_fits <- trajectory_data %>%
      dplyr::filter(.data$significant_fit) %>%
      dplyr::arrange(
        .data$tissue, .data$sex, .data$factor_heart, .data$omic, .data$feature_ID,
        .data$tissue_significance,
        dplyr::desc(abs(.data$tissue_correlation))
      ) %>%
      dplyr::group_by(
        .data$tissue, .data$sex, .data$factor_heart, .data$omic,
        .data$feature_ID
      ) %>%
      dplyr::slice_head(n = 1) %>%
      dplyr::ungroup() %>%
      dplyr::select(
        "tissue", "sex", "factor_heart", "omic", "feature_ID", "factor_tissue", "trend_tissue",
        "tissue_correlation", "tissue_significance",
        "outcome"
      )

    class_map <- normalize_metabolite_class_map(metabolite_class_map)

    eligible_features %>%
      dplyr::left_join(
        best_fits,
        by = c(
          "tissue", "sex", "factor_heart", "omic",
          "feature_ID"
        )
      ) %>%
      dplyr::mutate(
        outcome_label = dplyr::coalesce(.data$outcome, "Unaligned")
      ) %>%
      dplyr::filter(
        .data$outcome_label %in% c("Conserved", "Opposed", "Different trend")
      ) %>%
      dplyr::mutate(
        feature_ID_clean = clean_metabolite_name(.data$feature_ID)
      ) %>%
      dplyr::left_join(
        class_map,
        by = "feature_ID"
      ) %>%
      dplyr::mutate(
        metabolite = dplyr::coalesce(
          .data$metabolite,
          clean_metabolite_name(.data$feature_ID)
        ),
        biological_category = classify_metabolite_category(
          .data$feature_ID,
          .data$metabolite_super_class,
          .data$metabolite_class
        ),
        evidence_group = "Metabolites",
        sex = dplyr::case_when(
          .data$sex == "female" ~ "Female",
          .data$sex == "male" ~ "Male",
          TRUE ~ as.character(.data$sex)
        ),
        feature_key = .data$feature_ID,
        feature_label = .data$metabolite,
        count_unit = "metabolite feature_ID",
        source_omic = "Metabolites",
        term_name = NA_character_
      ) %>%
      dplyr::filter(!is.na(.data$biological_category)) %>%
      dplyr::select(
        "biological_category", "tissue", "sex", "outcome_label", "feature_key", "feature_label",
        "count_unit", "source_omic", "term_name", "evidence_group", "metabolite_super_class",
        "metabolite_class"
      ) %>%
      dplyr::distinct()
  }

  outcome_order <- c("Conserved", "Different trend", "Opposed")
  outcome_display_labels <- c(
    "Conserved" = "Conserved",
    "Different trend" = "Different trend",
    "Opposed" = "Opposed"
  )

  sex_order <- c("Female", "Male")

  # 3. Expand gene support and retain the gene-only summaries for review.
  gene_table <- detail_table %>%
    dplyr::filter(
      .data$tissue %in% tissues,
      .data$outcome %in% c("Conserved", "Opposed", "Different trend")
    ) %>%
    dplyr::mutate(
      biological_category = classify_category(.data$term_name),
      outcome_label = dplyr::recode(
        .data$outcome,
        "Conserved" = "Conserved",
        "Different trend" = "Different trend",
        "Opposed" = "Opposed"
      )
    ) %>%
    dplyr::filter(!is.na(.data$biological_category)) %>%
    dplyr::select(
      "biological_category", "tissue", "outcome_label", "term_name", "omic", "female_genes_tissue",
      "male_genes_tissue"
    ) %>%
    tidyr::pivot_longer(
      cols = c("female_genes_tissue", "male_genes_tissue"),
      names_to = "sex",
      values_to = "genes"
    ) %>%
    dplyr::mutate(
      sex = dplyr::case_when(
        .data$sex == "female_genes_tissue" ~ "Female",
        .data$sex == "male_genes_tissue" ~ "Male",
        TRUE ~ .data$sex
      )
    ) %>%
    dplyr::filter(!is.na(.data$genes), .data$genes != "") %>%
    tidyr::separate_rows("genes", sep = ",") %>%
    dplyr::mutate(
      gene = trimws(.data$genes),
      biological_category = factor(.data$biological_category, levels = category_order),
      tissue = factor(.data$tissue, levels = tissues),
      sex = factor(.data$sex, levels = sex_order),
      outcome_label = factor(.data$outcome_label, levels = outcome_order)
    ) %>%
    dplyr::filter(!is.na(.data$gene), .data$gene != "") %>%
    dplyr::distinct(
      .data$biological_category, .data$tissue, .data$sex, .data$outcome_label, .data$gene,
      .data$omic,
      .data$term_name
    )

  summary_table_by_sex <- gene_table %>%
    dplyr::group_by(
      .data$biological_category, .data$tissue, .data$sex,
      .data$outcome_label
    ) %>%
    dplyr::summarise(
      n_genes = dplyr::n_distinct(.data$gene),
      n_terms = dplyr::n_distinct(.data$term_name),
      omics = paste(sort(unique(.data$omic)), collapse = ","),
      genes = paste(sort(unique(.data$gene)), collapse = ","),
      .groups = "drop"
    ) %>%
    tidyr::complete(
      biological_category = factor(category_order, levels = category_order),
      tissue = factor(tissues, levels = tissues),
      sex = factor(sex_order, levels = sex_order),
      outcome_label = factor(outcome_order, levels = outcome_order),
      fill = list(n_genes = 0, n_terms = 0, omics = "", genes = "")
    ) %>%
    dplyr::arrange(
      .data$sex, .data$tissue, .data$biological_category,
      .data$outcome_label
    )

  if (combine_sexes) {

    summary_table <- gene_table %>%
      dplyr::group_by(
        .data$biological_category,
        .data$tissue,
        .data$outcome_label
      ) %>%
      dplyr::summarise(
        n_genes = dplyr::n_distinct(.data$gene),
        n_terms = dplyr::n_distinct(.data$term_name),
        sexes = paste(sort(unique(.data$sex)), collapse = ","),
        omics = paste(sort(unique(.data$omic)), collapse = ","),
        genes = paste(sort(unique(.data$gene)), collapse = ","),
        .groups = "drop"
      ) %>%
      tidyr::complete(
        biological_category = factor(category_order, levels = category_order),
        tissue = factor(tissues, levels = tissues),
        outcome_label = factor(outcome_order, levels = outcome_order),
        fill = list(
          n_genes = 0,
          n_terms = 0,
          sexes = "",
          omics = "",
          genes = ""
        )
      ) %>%
      dplyr::arrange(
        .data$tissue,
        .data$biological_category,
        .data$outcome_label
      )

  } else {

    summary_table <- summary_table_by_sex
  }

  # 4. Combine gene evidence with metabolite IDs and count each layer separately.
  feature_table <- gene_table %>%
    dplyr::mutate(
      evidence_group = dplyr::case_when(
        as.character(.data$omic) == "Transcriptomic" ~ "Transcriptomic",
        as.character(.data$omic) == "Proteomic" ~ "Proteomic",
        as.character(.data$omic) %in% c("Acetylation", "Phosphorylation") ~ "PTM",
        TRUE ~ NA_character_
      ),
      feature_key = as.character(.data$gene),
      feature_label = as.character(.data$gene),
      count_unit = "gene symbol",
      source_omic = as.character(.data$omic),
      metabolite_super_class = NA_character_,
      metabolite_class = NA_character_
    ) %>%
    dplyr::select(
      "biological_category", "tissue", "sex", "outcome_label", "feature_key", "feature_label",
      "count_unit", "source_omic", "term_name", "evidence_group", "metabolite_super_class",
      "metabolite_class"
    ) %>%
    dplyr::filter(!is.na(.data$evidence_group)) %>%
    dplyr::bind_rows(build_metabolite_feature_outcomes())

  evidence_summary_table <- feature_table %>%
    dplyr::group_by(
      .data$biological_category,
      .data$evidence_group,
      .data$outcome_label
    ) %>%
    dplyr::summarise(
      n_features = dplyr::n_distinct(.data$feature_key),
      n_terms = dplyr::n_distinct(.data$term_name[!is.na(.data$term_name)]),
      female = any(as.character(.data$sex) == "Female"),
      male = any(as.character(.data$sex) == "Male"),
      count_units = paste(sort(unique(.data$count_unit)), collapse = ","),
      omics = paste(sort(unique(.data$source_omic)), collapse = ","),
      features = paste(sort(unique(.data$feature_key)), collapse = ","),
      .groups = "drop"
    ) %>%
    tidyr::complete(
      biological_category = factor(category_order, levels = category_order),
      evidence_group = factor(evidence_group_order, levels = evidence_group_order),
      outcome_label = factor(outcome_order, levels = outcome_order),
      fill = list(
        n_features = 0,
        n_terms = 0,
        female = FALSE,
        male = FALSE,
        count_units = "",
        omics = "",
        features = ""
      )
    ) %>%
    dplyr::arrange(
      .data$evidence_group,
      .data$biological_category,
      .data$outcome_label
    )

  # 5. Build four molecular columns, with one tile per outcome/category.
  plot_table <- evidence_summary_table %>%
    dplyr::mutate(
      biological_category = factor(
        as.character(.data$biological_category),
        levels = rev(category_order)
      ),
      evidence_group = factor(
        as.character(.data$evidence_group),
        levels = evidence_group_order
      ),
      outcome_label = factor(
        as.character(.data$outcome_label),
        levels = outcome_order
      ),
      evidence_x = as.numeric(.data$evidence_group),
      outcome_x = .data$evidence_x + dplyr::case_when(
        as.character(.data$outcome_label) == "Conserved" ~ -0.25,
        as.character(.data$outcome_label) == "Different trend" ~ 0,
        as.character(.data$outcome_label) == "Opposed" ~ 0.25,
        TRUE ~ 0
      ),
      count_label = dplyr::if_else(
        .data$n_features > 0,
        as.character(.data$n_features),
        ""
      ),
      sex_label = if (show_sex_markers) {
        dplyr::case_when(
          .data$female & .data$male ~ "F/M",
          .data$female ~ "F",
          .data$male ~ "M",
          TRUE ~ ""
        )
      } else {
        ""
      },
      label_color = dplyr::case_when(
        .data$n_features == 0 ~ NA_character_,
        as.character(.data$outcome_label) == "Different trend" ~ "black",
        TRUE ~ "white"
      )
    )

  evidence_headers <- data.frame(
    evidence_group = factor(evidence_group_order, levels = evidence_group_order),
    x = seq_along(evidence_group_order),
    y = length(category_order) + 0.78,
    label = unname(evidence_group_labels[evidence_group_order])
  )

  p <- ggplot2::ggplot(
    plot_table,
    ggplot2::aes(y = .data$biological_category)
  ) +
    ggplot2::geom_vline(
      xintercept = seq(1.5, length(evidence_group_order) - 0.5, by = 1),
      color = "#E1E5EA",
      linewidth = 0.35
    ) +
    ggplot2::geom_tile(
      ggplot2::aes(
        x = .data$outcome_x,
        fill = .data$outcome_label,
        alpha = .data$n_features > 0
      ),
      color = "#B7C0C8",
      linewidth = 0.42,
      width = 0.20,
      height = 0.66
    ) +
    ggplot2::geom_text(
      ggplot2::aes(
        x = .data$outcome_x,
        label = .data$count_label,
        color = .data$label_color
      ),
      size = 3,
      fontface = "bold",
      show.legend = FALSE
    ) +
    ggplot2::geom_text(
      ggplot2::aes(
        x = .data$outcome_x,
        label = .data$sex_label
      ),
      nudge_y = -0.25,
      size = 1.65,
      color = "#2F3A43",
      show.legend = FALSE
    ) +
    ggplot2::geom_text(
      data = evidence_headers,
      ggplot2::aes(
        x = .data$x,
        y = .data$y,
        label = .data$label
      ),
      inherit.aes = FALSE,
      fontface = "bold",
      size = 3.4,
      color = "#202A33"
    ) +
    ggplot2::scale_fill_manual(
      values = outcome_colors,
      breaks = outcome_order,
      labels = outcome_display_labels[outcome_order],
      drop = FALSE
    ) +
    ggplot2::scale_alpha_manual(
      values = c("TRUE" = 1, "FALSE" = 0.09),
      guide = "none"
    ) +
    ggplot2::scale_color_identity() +
    ggplot2::scale_x_continuous(
      limits = c(0.55, length(evidence_group_order) + 0.45),
      breaks = seq_along(evidence_group_order),
      labels = NULL,
      expand = ggplot2::expansion(mult = c(0, 0.01))
    ) +
    ggplot2::scale_y_discrete(
      drop = FALSE,
      expand = ggplot2::expansion(add = c(0.85, 0.95))
    ) +
    ggplot2::coord_cartesian(clip = "off") +
    ggplot2::theme_minimal(base_size = 9) +
    ggplot2::theme(
      panel.grid.major = ggplot2::element_blank(),
      panel.grid.minor = ggplot2::element_blank(),
      axis.title.y = ggplot2::element_blank(),
      axis.title.x = ggplot2::element_blank(),
      axis.text.y = ggplot2::element_text(size = 8.7, color = "#1F2937"),
      axis.text.x = ggplot2::element_blank(),
      axis.ticks.x = ggplot2::element_blank(),
      legend.position = "bottom",
      legend.box = "horizontal",
      legend.title = ggplot2::element_text(face = "bold", size = 8.5),
      legend.text = ggplot2::element_text(size = 8.5),
      plot.title = ggplot2::element_text(face = "bold", size = 10.5),
      plot.subtitle = ggplot2::element_text(
        size = 7.8,
        color = "grey35",
        margin = ggplot2::margin(b = 6)
      ),
      plot.margin = ggplot2::margin(8, 10, 8, 8)
    ) +
    ggplot2::labs(
      title = paste0("Cardiac-program alignment in ", tissues),
      subtitle = paste(
        "Unique genes per molecular layer; metabolites counted by feature ID"
      ),
      fill = "Outcome"
    )

  # 6. Save only the PNG; return rebuilt counts and supporting tables in memory.
  output_files <- list()
  if (!is.null(output_dir)) {
    dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
    output_files$plot <- file.path(output_dir, paste0(output_prefix, ".png"))
    ggplot2::ggsave(output_files$plot, p, width = width, height = height, dpi = 400)
  }

  invisible(list(
    plot = p,
    summary_table = summary_table,
    summary_table_by_sex = summary_table_by_sex,
    evidence_summary_table = evidence_summary_table,
    feature_table = feature_table,
    gene_table = gene_table,
    plot_table = plot_table,
    output_files = output_files
  ))
}
