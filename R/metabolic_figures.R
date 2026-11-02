# Metabolic Figures
# Reusable calculations and plotting; display selections are supplied by analysis callers.

#' Plot Enrichment Term Z Trend
#'
#' @description
#' This helper extracts the gene intersections from selected ORA enrichment
#' terms, maps those genes back to quantified feature IDs in the requested omics,
#' links each feature to its sex-specific MOFA direction, and plots a compact
#' module-level expression trajectory.
#'
#' It was designed for the metabolism summary figure: the x-axis can either use
#' equal spacing to align visually with mini-heatmap columns, or actual week
#' spacing for standalone interpretation. The `rerun_plot` argument allows the
#' function to reuse an existing figure when only downstream assembly is being
#' tested.
#'
#' @param term_names Optional character vector of enrichment term names to
#'   extract. If NULL, `selected_gene_names` must be provided and the function
#'   skips enrichment-table matching.
#' @param omics Character vector of omics to keep after gene-to-feature mapping.
#' @param plot_name Character. Output filename without extension.
#' @param enrichment_tables Optional named list of enrichment result tables.
#' @param feature_to_gene_tbl Optional feature-to-gene mapping table.
#' @param selected_features_tbl Selected MOFA feature table with sex correlations.
#' @param cor_cutoff Numeric. Minimum absolute correlation for feature inclusion.
#' @param padj_cutoff Numeric. Maximum adjusted p-value for feature inclusion.
#' @param selected_gene_names Optional character vector. If provided with
#'   `term_names`, these genes replace the enrichment-intersection gene set after
#'   term matching. If provided while `term_names = NULL`, these genes are used
#'   directly without reading or matching enrichment tables.
#' @param gene_selection_mode Character. `"union"` uses the same selected
#'   feature/gene universe for both sexes; `"sex_specific"` keeps the historical
#'   sex-specific feature selection.
#' @param split_by_direction Logical. If TRUE, separate positive and negative
#'   MOFA-associated features using solid/dashed trends. If FALSE, collapse
#'   them into one trend per sex.
#' @param norm_data_list Optional list of normalized omic matrices.
#' @param metadata_tbl Optional sample metadata table.
#' @param omic_name_map Named vector mapping raw omic names to display labels.
#' @param female_color,male_color Character. Main sex colors for consensus trends.
#' @param female_feature_line_color,male_feature_line_color Character. Pale colors
#'   used for optional individual feature lines.
#' @param show_feature_lines Logical. Whether to draw individual feature profiles.
#' @param count_label_size Numeric. Text size for the top-left gene count.
#' @param timepoint_colors Named vector retained for consistency with heatmaps.
#' @param timepoint_levels Character vector defining the timepoint order used for summaries and plots.
#' @param timepoint_spacing Character. `"equal"` aligns columns; `"actual"` uses
#'   week distances.
#' @param y_axis_breaks Numeric vector of y-axis breaks. Defaults to `-1`, `0`,
#'   and `1` so all trend panels use consistent non-decimal tick labels.
#' @param y_axis_limits Numeric vector or NULL. Display limits for the y-axis.
#'   Defaults to `c(-1, 1)` to keep all trend panels on the same scale.
#' @param sexes Character vector defining sex order.
#' @param significant_only Logical. Keep only enrichment rows marked significant.
#' @param exact_match Logical. Match term names exactly or by regular expression.
#' @param zscore_within_feature Logical. Z-score each feature across samples.
#' @param zscore_by_sex Logical. If TRUE, compute each feature z-score using
#'   only samples from the target sex; otherwise use all samples.
#' @param title Character or NULL. Plot title.
#' @param width,height Numeric. Saved figure size in inches.
#' @param rerun_plot Logical. If FALSE and the output file exists, skip plotting.
#'
#' @return Invisibly returns matched terms, extracted genes, mapped features,
#'   sex-specific feature directions, plotting data, feature profiles, consensus
#'   summaries, and the output path. If skipped, returns the existing path with
#'   `skipped = TRUE`.
plot_enrichment_term_z_trend <- function(
    term_names = NULL,
    omics = c("Transcriptomic", "Proteomic"),
    plot_name = "Enrichment_term_z_trend",
    output_dir = NULL,
    enrichment_tables = NULL,
    enrichment_paths = c(
      GO_BP = file.path(PATH.MULTI_OMIC_GLOBAL_ORA, "GO_BP_ORA_factor_quantified.tsv"),
      KEGG = file.path(PATH.MULTI_OMIC_GLOBAL_ORA, "KEGG_ORA_factor_quantified.tsv"),
      REAC = file.path(PATH.MULTI_OMIC_GLOBAL_ORA, "REAC_ORA_factor_quantified.tsv")
    ),
    feature_to_gene_tbl = NULL,
    path_feature_to_gene = PATH.FEATURE_TO_GENE_FILE,
    selected_features_tbl = NULL,
    cor_cutoff = 0.4,
    padj_cutoff = 0.05,
    selected_gene_names = NULL,
    gene_selection_mode = c("union", "sex_specific"),
    split_by_direction = TRUE,
    norm_data_list = NULL,
    path_list_norm_data = paste(PATH.QC_NORM_FILES, "Normalized_data_Rn7.qs", sep = ""),
    metadata_tbl = NULL,
    omic_name_map = PARAM.OMIC_NAME,
    female_color = PARAM.FEMALE_COLOR,
    male_color = PARAM.MALE_COLOR,
    female_feature_line_color = "#F3C5E6",
    male_feature_line_color = "#BFD7EE",
    show_feature_lines = TRUE,
    feature_line_alpha = 0.22,
    feature_line_width = 0.22,
    count_label_size = 2.7,
    timepoint_colors = PARAM.TIMEPOINT_COLOR,
    timepoint_levels = c("SED", "1w", "2w", "4w", "8w"),
    timepoint_spacing = c("equal", "actual"),
    y_axis_breaks = c(-1, 0, 1),
    y_axis_limits = c(-1, 1),
    sexes = c("female", "male"),
    significant_only = TRUE,
    exact_match = TRUE,
    zscore_within_feature = TRUE,
    zscore_by_sex = FALSE,
    min_features = 2,
    title = NULL,
    width = 3.6,
    height = 2.8,
    output_format = c("png", "pdf"),
    dpi = 600,
    rerun_plot = TRUE
) {
  # --- 1. ARGUMENT CHECKS & OPTIONAL PLOT CACHE ---
  output_format <- match.arg(output_format)
  timepoint_spacing <- match.arg(timepoint_spacing)
  gene_selection_mode <- match.arg(gene_selection_mode)

  has_term_names <- !is.null(term_names) && length(term_names) > 0
  has_selected_gene_names <- !is.null(selected_gene_names) && length(selected_gene_names) > 0

  if (!has_term_names && !has_selected_gene_names) {
    stop("Provide either term_names or selected_gene_names.")
  }

  output_file <- NULL
  if (!is.null(output_dir)) {
    output_file <- file.path(output_dir, paste0(plot_name, ".", output_format))
    if (!rerun_plot && file.exists(output_file)) {
      message("Using existing plot: ", output_file)
      return(invisible(list(
        plot = NULL,
        selected_terms = NULL,
        term_genes = NULL,
        feature_map = NULL,
        feature_direction = NULL,
        feature_map_plot = NULL,
        plot_data = NULL,
        feature_profiles = NULL,
        consensus_summary = NULL,
        output_file = output_file,
        skipped = TRUE
      )))
    }
  }

  # --- 2. NORMALIZED DATA LOADING ---
  if (is.null(norm_data_list)) {
    if (!file.exists(path_list_norm_data)) {
      stop("Normalized data file not found: ", path_list_norm_data)
    }
    if (!requireNamespace("qs", quietly = TRUE)) {
      stop("Package 'qs' is required to read path_list_norm_data.")
    }
    norm_data_list <- qread_once(path_list_norm_data)
  }

  # --- 3. ENRICHMENT TABLE READER ---


  read_enrichment_table <- function(x, db_name = NA_character_) {
    if (is.character(x) && length(x) == 1 && file.exists(x)) {
      x <- read.table(x, sep = "\t", header = TRUE, quote = "\"", check.names = FALSE)
    }
    x %>%
      dplyr::mutate(source_file = db_name)
  }

  # --- 4. ORA TERM MATCHING & GENE SET DEFINITION ---
  selected_terms <- tibble::tibble()
  term_genes <- tibble::tibble()

  if (has_term_names) {
    if (is.null(enrichment_tables)) {
      if (all(c("go_enrichment", "kegg_enrichment", "reac_enrichment") %in% ls(envir = parent.frame()))) {
        enrichment_tables <- list(
          GO_BP = get("go_enrichment", envir = parent.frame()),
          KEGG = get("kegg_enrichment", envir = parent.frame()),
          REAC = get("reac_enrichment", envir = parent.frame())
        )
      } else {
        enrichment_tables <- as.list(enrichment_paths)
      }
    }

    enrichment_df <- purrr::imap_dfr(enrichment_tables, read_enrichment_table)

    if (!all(c("term_name", "intersection") %in% colnames(enrichment_df))) {
      stop("Enrichment tables must contain at least 'term_name' and 'intersection' columns.")
    }

    selected_terms <- enrichment_df %>%
      dplyr::mutate(term_name = as.character(.data$term_name))

    if (exact_match) {
      selected_terms <- selected_terms %>%
        dplyr::filter(.data$term_name %in% term_names)
    } else {
      term_pattern <- paste(term_names, collapse = "|")
      selected_terms <- selected_terms %>%
        dplyr::filter(grepl(term_pattern, .data$term_name, ignore.case = TRUE))
    }

    if (significant_only && "significant" %in% colnames(selected_terms)) {
      selected_terms <- selected_terms %>%
        dplyr::filter(.data$significant %in% TRUE)
    }

    if (nrow(selected_terms) == 0) {
      stop("No enrichment rows matched the requested term_names.")
    }

    term_genes <- selected_terms %>%
      dplyr::mutate(intersection = as.character(.data$intersection)) %>%
      dplyr::filter(!is.na(.data$intersection), .data$intersection != "") %>%
      tidyr::separate_rows("intersection", sep = "/") %>%
      dplyr::transmute(
        term_name = .data$term_name,
        gene_name = trimws(.data$intersection)
      ) %>%
      dplyr::filter(!is.na(.data$gene_name), .data$gene_name != "") %>%
      dplyr::distinct()

    if (nrow(term_genes) == 0) {
      stop("Matched terms did not contain any genes in the intersection column.")
    }
  }

  if (!is.null(selected_gene_names)) {
    selected_gene_names <- unique(as.character(selected_gene_names))
    selected_gene_names <- selected_gene_names[!is.na(selected_gene_names) & selected_gene_names != ""]

    if (length(selected_gene_names) == 0) {
      stop("selected_gene_names was provided but did not contain any usable gene names.")
    }

    term_genes <- tibble::tibble(
      term_name = "curated_gene_selection",
      gene_name = selected_gene_names
    )
  }

  requested_raw_omics <- unique(resolve_omic_names(omics, omic_name_map, "sites"))

  # --- 5. GENE-TO-FEATURE MAPPING IN REQUESTED OMICS ---
  if (is.null(feature_to_gene_tbl)) {
    if (exists("feature_to_gene", inherits = TRUE)) {
      feature_to_gene_tbl <- get("feature_to_gene", inherits = TRUE)
    } else {
      if (!file.exists(path_feature_to_gene)) {
        stop("feature_to_gene_tbl was not provided and path_feature_to_gene was not found: ", path_feature_to_gene)
      }
      if (!requireNamespace("data.table", quietly = TRUE)) {
        stop("Package 'data.table' is required to read path_feature_to_gene when feature_to_gene_tbl is not provided.")
      }
      feature_to_gene_tbl <- data.table::fread(
        path_feature_to_gene,
        sep = "\t",
        select = c("feature_ID", "Omic", "rat_gene_name", "human_gene_name", "mapping_priority"),
        data.table = FALSE
      )
    }
  }

  feature_to_gene_clean <- feature_to_gene_tbl
  if (!"mapping_priority" %in% colnames(feature_to_gene_clean)) {
    feature_to_gene_clean$mapping_priority <- Inf
  }
  if (!"rat_gene_name" %in% colnames(feature_to_gene_clean)) {
    feature_to_gene_clean$rat_gene_name <- NA_character_
  }
  if (!"human_gene_name" %in% colnames(feature_to_gene_clean)) {
    feature_to_gene_clean$human_gene_name <- NA_character_
  }

  feature_map <- feature_to_gene_clean %>%
    dplyr::mutate(
      feature_ID = as.character(.data$feature_ID),
      raw_omic = resolve_omic_names(as.character(.data$Omic), omic_name_map, "sites"),
      rat_gene_name = as.character(.data$rat_gene_name),
      human_gene_name = as.character(.data$human_gene_name),
      gene_name = dplyr::case_when(
        !is.na(.data$rat_gene_name) & .data$rat_gene_name != "" ~ .data$rat_gene_name,
        !is.na(.data$human_gene_name) & .data$human_gene_name != "" ~ .data$human_gene_name,
        TRUE ~ .data$feature_ID
      )
    ) %>%
    dplyr::filter(
      .data$raw_omic %in% requested_raw_omics,
      .data$gene_name %in% term_genes$gene_name
    ) %>%
    dplyr::arrange(.data$feature_ID, .data$raw_omic, .data$mapping_priority) %>%
    dplyr::select(feature_ID, raw_omic, gene_name) %>%
    dplyr::distinct(.data$feature_ID, .data$raw_omic, .keep_all = TRUE)

  if (nrow(feature_map) == 0) {
    stop("No feature IDs were found for the selected enrichment genes and omics.")
  }

  list_omic_lookup <- stats::setNames(names(norm_data_list), normalize_omic_name(names(norm_data_list)))
  feature_map <- feature_map %>%
    dplyr::mutate(
      norm_omic = unname(list_omic_lookup[normalize_omic_name(.data$raw_omic)])
    ) %>%
    dplyr::filter(!is.na(.data$norm_omic))

  if (nrow(feature_map) == 0) {
    stop("No selected omics were found in norm_data_list.")
  }

  # --- 6. SEX-SPECIFIC MOFA DIRECTION ASSIGNMENT ---
  feature_direction <- NULL

  if (is.null(selected_features_tbl) && split_by_direction) {
    if (exists("selected_features", inherits = TRUE) && inherits(get("selected_features", inherits = TRUE), "data.frame")) {
      selected_features_tbl <- get("selected_features", inherits = TRUE)
    } else {
      stop("selected_features_tbl is required when split_by_direction = TRUE.")
    }
  }

  if (!is.null(selected_features_tbl)) {
    selected_feature_cols <- colnames(selected_features_tbl)
    required_selected_cols <- c(
      "feature_ID", "female_correlation", "female_padj", "male_correlation",
      "male_padj"
    )
    missing_selected_cols <- setdiff(required_selected_cols, selected_feature_cols)
    if (length(missing_selected_cols) > 0) {
      stop("selected_features_tbl is missing columns: ", paste(missing_selected_cols, collapse = ", "))
    }

    selected_term_factors <- if ("factor" %in% colnames(selected_terms)) {
      unique(as.character(selected_terms$factor))
    } else {
      character(0)
    }

    selected_feature_clean <- selected_features_tbl %>%
      dplyr::mutate(
        feature_ID = as.character(.data$feature_ID),
        raw_omic = if ("view_raw" %in% selected_feature_cols) {
          resolve_omic_names(as.character(.data$view_raw), omic_name_map, "sites")
        } else if ("view" %in% selected_feature_cols) {
          resolve_omic_names(as.character(.data$view), omic_name_map, "sites")
        } else {
          NA_character_
        },
        selected_factor = if ("factor" %in% selected_feature_cols) {
          as.character(.data$factor)
        } else {
          NA_character_
        }
      ) %>%
      dplyr::filter(
        .data$feature_ID %in% feature_map$feature_ID,
        .data$raw_omic %in% requested_raw_omics
      )

    if (length(selected_term_factors) > 0 && any(!is.na(selected_feature_clean$selected_factor))) {
      selected_feature_clean <- selected_feature_clean %>%
        dplyr::filter(.data$selected_factor %in% selected_term_factors)
    }

    feature_direction_candidates <- dplyr::bind_rows(
      selected_feature_clean %>%
        dplyr::transmute(
          feature_ID = .data$feature_ID,
          raw_omic = .data$raw_omic,
          selected_factor = .data$selected_factor,
          Sex = "female",
          correlation = as.numeric(.data$female_correlation),
          padj = as.numeric(.data$female_padj)
        ),
      selected_feature_clean %>%
        dplyr::transmute(
          feature_ID = .data$feature_ID,
          raw_omic = .data$raw_omic,
          selected_factor = .data$selected_factor,
          Sex = "male",
          correlation = as.numeric(.data$male_correlation),
          padj = as.numeric(.data$male_padj)
        )
    ) %>%
      dplyr::filter(
        .data$Sex %in% sexes,
        !is.na(.data$correlation),
        !is.na(.data$padj),
        abs(.data$correlation) >= cor_cutoff,
        .data$padj <= padj_cutoff
      ) %>%
      dplyr::mutate(
        Direction = dplyr::if_else(.data$correlation >= 0, "(+)", "(-)"),
        Direction = factor(.data$Direction, levels = c("(+)", "(-)"))
      )

    if (gene_selection_mode == "sex_specific") {
      feature_direction <- feature_direction_candidates %>%
        dplyr::arrange(.data$feature_ID, .data$raw_omic, .data$Sex, .data$padj) %>%
        dplyr::distinct(.data$feature_ID, .data$raw_omic, .data$Sex, .data$Direction, .keep_all = TRUE)
    } else {
      feature_direction <- feature_direction_candidates %>%
        dplyr::arrange(.data$feature_ID, .data$raw_omic, .data$padj, dplyr::desc(abs(.data$correlation))) %>%
        dplyr::group_by(.data$feature_ID, .data$raw_omic) %>%
        dplyr::slice(1) %>%
        dplyr::ungroup() %>%
        dplyr::rename(selected_in_sex = Sex) %>%
        tidyr::crossing(Sex = sexes)
    }

    feature_direction <- feature_direction %>%
      dplyr::arrange(.data$feature_ID, .data$raw_omic, .data$Sex, .data$padj) %>%
      dplyr::distinct(.data$feature_ID, .data$raw_omic, .data$Sex, .data$Direction, .keep_all = TRUE)

    if (nrow(feature_direction) == 0) {
      stop("No selected features passed the sex-specific correlation/padj thresholds for these terms.")
    }

    feature_map_plot <- feature_map %>%
      dplyr::inner_join(
        feature_direction,
        by = c("feature_ID", "raw_omic")
      )
  } else {
    feature_map_plot <- tidyr::expand_grid(
      feature_map,
      Sex = sexes
    ) %>%
      dplyr::mutate(
        Direction = factor("(+)", levels = c("(+)", "(-)")),
        correlation = NA_real_,
        padj = NA_real_,
        selected_factor = NA_character_
    )
  }

  # --- 7. SAMPLE METADATA & FEATURE-LEVEL VALUE EXTRACTION ---
  if (is.null(metadata_tbl)) {
    metadata_candidate <- if (exists("metadata", inherits = TRUE)) {
      get("metadata", inherits = TRUE)
    } else {
      NULL
    }

    if (inherits(metadata_candidate, "data.frame")) {
      metadata_tbl <- metadata_candidate
    } else if (exists("PHENO", inherits = TRUE) && inherits(get("PHENO", inherits = TRUE), "data.frame")) {
      all_samples <- unique(unlist(lapply(norm_data_list, colnames)))
      pheno_tbl <- get("PHENO", inherits = TRUE)
      metadata_tbl <- tibble::tibble(Sample = as.character(all_samples)) %>%
        dplyr::mutate(
          Sex = dplyr::if_else(
            .data$Sample %in% as.character(pheno_tbl$bid[pheno_tbl$sex == "male"]),
            "male",
            "female"
          )
        ) %>%
        dplyr::left_join(
          pheno_tbl %>%
            dplyr::transmute(Sample = as.character(.data$bid), group = as.character(.data$group)),
          by = "Sample"
        )
    } else {
      stop("Provide metadata_tbl, or make an object named metadata or PHENO available.")
    }
  }

  metadata_plot <- metadata_tbl %>%
    dplyr::rename_with(~ "Sample", dplyr::any_of(c("Sample", "sample", "bid"))) %>%
    dplyr::rename_with(~ "Sex", dplyr::any_of(c("Sex", "sex"))) %>%
    dplyr::rename_with(~ "group", dplyr::any_of(c("group", "Group", "timepoint", "Timepoint"))) %>%
    dplyr::mutate(
      Sample = as.character(.data$Sample),
      Sex = as.character(.data$Sex),
      group = as.character(.data$group),
      group = dplyr::if_else(.data$group == "control", "SED", .data$group),
      group = factor(.data$group, levels = timepoint_levels),
      weeks_numeric = dplyr::case_when(
        as.character(.data$group) == "SED" ~ 0,
        as.character(.data$group) == "1w" ~ 1,
        as.character(.data$group) == "2w" ~ 2,
        as.character(.data$group) == "4w" ~ 4,
        as.character(.data$group) == "8w" ~ 8,
        TRUE ~ suppressWarnings(as.numeric(gsub("w", "", as.character(.data$group))))
      ),
      x_position = if (timepoint_spacing == "equal") {
        as.numeric(.data$group) - 1
      } else {
        .data$weeks_numeric
      }
    ) %>%
    dplyr::filter(.data$Sex %in% sexes, !is.na(.data$group)) %>%
    dplyr::distinct(.data$Sample, .keep_all = TRUE)

  extracted_data <- purrr::pmap_dfr(feature_map_plot, function(feature_ID, raw_omic, gene_name, norm_omic, Sex, Direction, correlation, padj, selected_factor, ...) {
    mat <- norm_data_list[[norm_omic]]
    if (is.null(mat) || is.null(rownames(mat)) || !feature_ID %in% rownames(mat)) {
      return(tibble::tibble())
    }

    values <- as.numeric(mat[feature_ID, , drop = TRUE])
    if (all(is.na(values))) {
      return(tibble::tibble())
    }

    if (zscore_within_feature) {
      zscore_idx <- rep(TRUE, length(values))
      if (zscore_by_sex) {
        sample_sex <- metadata_plot$Sex[match(colnames(mat), metadata_plot$Sample)]
        zscore_idx <- sample_sex == Sex
        zscore_idx[is.na(zscore_idx)] <- FALSE
      }

      zscore_values <- values[zscore_idx]
      feature_sd <- stats::sd(zscore_values, na.rm = TRUE)
      values <- if (!is.na(feature_sd) && feature_sd > 0) {
        (values - mean(zscore_values, na.rm = TRUE)) / feature_sd
      } else {
        rep(NA_real_, length(values))
      }
    }

    tibble::tibble(
      feature_ID = feature_ID,
      gene_name = gene_name,
      raw_omic = raw_omic,
      Target_Sex = Sex,
      Direction = Direction,
      correlation = correlation,
      padj = padj,
      selected_factor = selected_factor,
      Sample = colnames(mat),
      value = values
    )
  })

  plot_df <- extracted_data %>%
    dplyr::inner_join(metadata_plot, by = "Sample") %>%
    dplyr::filter(.data$Sex == .data$Target_Sex) %>%
    dplyr::filter(!is.na(.data$value)) %>%
    dplyr::mutate(
      Trend_direction = factor(
        if (split_by_direction) as.character(.data$Direction) else "All",
        levels = if (split_by_direction) c("(+)", "(-)") else "All"
      )
    )

  if (dplyr::n_distinct(plot_df$feature_ID) < min_features) {
    stop("Only ", dplyr::n_distinct(plot_df$feature_ID), " feature(s) were available; min_features = ", min_features, ".")
  }

  # --- 8. FEATURE TRAJECTORIES & MODULE CONSENSUS SUMMARY ---
  feature_profiles <- plot_df %>%
    dplyr::group_by(.data$feature_ID, .data$gene_name, .data$raw_omic, .data$Sex, .data$Trend_direction, .data$group, .data$weeks_numeric, .data$x_position) %>%
    dplyr::summarise(
      feature_mean_z = mean(.data$value, na.rm = TRUE),
      .groups = "drop"
    )

  consensus_summary <- feature_profiles %>%
    dplyr::group_by(.data$Sex, .data$Trend_direction, .data$group, .data$weeks_numeric, .data$x_position) %>%
    dplyr::summarise(
      consensus_mean = mean(.data$feature_mean_z, na.rm = TRUE),
      consensus_q25 = stats::quantile(.data$feature_mean_z, 0.25, na.rm = TRUE),
      consensus_q75 = stats::quantile(.data$feature_mean_z, 0.75, na.rm = TRUE),
      n_features = dplyr::n_distinct(.data$feature_ID),
      n_genes = dplyr::n_distinct(.data$gene_name),
      .groups = "drop"
    )

  x_breaks <- if (timepoint_spacing == "equal") {
    seq_along(timepoint_levels) - 1
  } else {
    dplyr::case_when(
      timepoint_levels == "SED" ~ 0,
      TRUE ~ suppressWarnings(as.numeric(gsub("w", "", timepoint_levels)))
    )
  }

  gene_count_label <- paste0("N = ", dplyr::n_distinct(feature_profiles$gene_name))
  count_label_x_min <- min(x_breaks, na.rm = TRUE)

  sex_count_label <- tibble::tibble(
    label = gene_count_label,
    x_pos = count_label_x_min
  )

  # --- 9. TREND PLOT COMPOSITION ---
  p <- ggplot2::ggplot() +
    ggplot2::geom_vline(
      xintercept = x_breaks,
      linetype = "dashed",
      color = "grey90",
      linewidth = 0.35
    ) +
    ggplot2::geom_hline(
      yintercept = 0,
      linetype = "dashed",
      color = "grey75",
      linewidth = 0.35
    ) +
    ggplot2::geom_line(
      data = feature_profiles %>% dplyr::filter(.data$Sex == "female"),
      ggplot2::aes(
        x = .data$x_position,
        y = .data$feature_mean_z,
        group = interaction(.data$feature_ID, .data$raw_omic, .data$Trend_direction)
      ),
      color = female_feature_line_color,
      linewidth = feature_line_width,
      alpha = ifelse(show_feature_lines, feature_line_alpha, 0),
      na.rm = TRUE
    ) +
    ggplot2::geom_line(
      data = feature_profiles %>% dplyr::filter(.data$Sex == "male"),
      ggplot2::aes(
        x = .data$x_position,
        y = .data$feature_mean_z,
        group = interaction(.data$feature_ID, .data$raw_omic, .data$Trend_direction)
      ),
      color = male_feature_line_color,
      linewidth = feature_line_width,
      alpha = ifelse(show_feature_lines, feature_line_alpha, 0),
      na.rm = TRUE
    ) +
    ggplot2::geom_ribbon(
      data = consensus_summary,
      ggplot2::aes(
        x = .data$x_position,
        ymin = .data$consensus_q25,
        ymax = .data$consensus_q75,
        fill = .data$Sex,
        group = interaction(.data$Sex, .data$Trend_direction)
      ),
      alpha = 0.12,
      color = NA,
      na.rm = TRUE
    ) +
    ggplot2::geom_line(
      data = consensus_summary,
      ggplot2::aes(
        x = .data$x_position,
        y = .data$consensus_mean,
        color = .data$Sex,
        linetype = .data$Trend_direction,
        group = interaction(.data$Sex, .data$Trend_direction)
      ),
      linewidth = 1.05,
      na.rm = TRUE
    ) +
    ggplot2::geom_point(
      data = consensus_summary,
      ggplot2::aes(
        x = .data$x_position,
        y = .data$consensus_mean,
        color = .data$Sex,
        shape = .data$Trend_direction
      ),
      size = 1.9,
      na.rm = TRUE
    ) +
    ggplot2::geom_text(
      data = sex_count_label,
      ggplot2::aes(x = .data$x_pos, y = Inf, label = .data$label),
      color = "grey20",
      hjust = 0,
      vjust = 1.35,
      size = count_label_size,
      fontface = "italic",
      show.legend = FALSE
    ) +
    ggplot2::scale_x_continuous(
      breaks = x_breaks,
      labels = timepoint_levels
    ) +
    ggplot2::scale_y_continuous(
      breaks = y_axis_breaks,
      labels = scales::label_number(accuracy = 1)
    ) +
    ggplot2::coord_cartesian(ylim = y_axis_limits) +
    ggplot2::scale_color_manual(values = c(female = female_color, male = male_color)) +
    ggplot2::scale_fill_manual(values = c(female = female_color, male = male_color)) +
    ggplot2::scale_linetype_manual(values = c("(+)" = "solid", "(-)" = "dashed", All = "solid")) +
    ggplot2::scale_shape_manual(values = c("(+)" = 16, "(-)" = 17, All = 16)) +
    ggplot2::labs(
      #title = title,
      x = "",
      #y = ifelse(zscore_within_feature, "Normalized expression (Z-score)", "Normalized expression")
      y = ""
    ) +
    ggplot2::theme_classic(base_size = 9) +
    ggplot2::theme(
      plot.title = ggplot2::element_text(face = "bold", size = 10, hjust = 0),
      axis.text = ggplot2::element_text(color = "black"),
      axis.text.x = ggplot2::element_text(angle = 45, hjust = 1, vjust = 1, size = 12),
      axis.text.y = ggplot2::element_text(size = 12),
      axis.title = ggplot2::element_text(color = "black"),
      legend.position = "none",
      panel.border = ggplot2::element_rect(color = "grey80", fill = NA, linewidth = 0.35)
    )

  # --- 10. SAVE FIGURE & RETURN QC OBJECTS ---
  if (!is.null(output_dir)) {
    if (!dir.exists(output_dir)) {
      dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
    }
    output_file <- file.path(output_dir, paste0(plot_name, ".", output_format))
    ggplot2::ggsave(
      filename = output_file,
      plot = p,
      width = width,
      height = height,
      units = "in",
      dpi = dpi
    )
  }

  invisible(list(
    plot = p,
    selected_terms = selected_terms,
    term_genes = term_genes,
    feature_map = feature_map,
    feature_direction = feature_direction,
    feature_map_plot = feature_map_plot,
    plot_data = plot_df,
    feature_profiles = feature_profiles,
    consensus_summary = consensus_summary,
    output_file = output_file
  ))
}

#' Plot Curated Metabolism Trends for Selected Tissues
#'
#' @description
#' Generates one transcript/protein trend panel per curated metabolism module
#' and requested tissue using `plot_enrichment_term_z_trend()`. Shared cardiac
#' ORA tables are read once; tissue-normalized matrices reuse the project cache.
#'
#' @param tissues Character vector of tissue codes, such as `c("HEART", "SKMGN")`.
#'   Codes are uppercased and duplicates removed.
#' @param modules Named list of pathway definitions from curated biology config,
#'   containing `terms`, `title`, `plot_stub` and optional `trend_selected_genes`.
#' @param output_dir Directory for `pathway_tissue.png` panels.
#' @param selected_features_tbl Cardiac MOFA-selected feature table with sex-specific
#'   correlations and adjusted p-values; used for all tissues.
#' @param norm_data_by_tissue Optional named list of normalized omic lists keyed by
#'   tissue code. NULL calls `load_norm_data_once()` for each requested tissue.
#' @param metadata_by_tissue Optional named list of sample metadata tables keyed
#'   by tissue code. NULL derives each table from its matrices and shared `PHENO`.
#' @param enrichment_tables Optional named list of shared cardiac ORA tables.
#' @param enrichment_paths Optional named vector of ORA TSV paths; NULL uses the
#'   configured global GO_BP, KEGG and Reactome files.
#' @param omics Molecular layers to include; defaults to transcripts and proteins.
#' @param feature_to_gene_tbl Optional shared feature annotation table.
#' @param width,height Panel dimensions in inches.
#' @param output_format File format: `"png"` or `"pdf"`.
#' @param rerun_plot Regenerate panels when TRUE; FALSE reuses existing files.
#'
#' @details
#' Biological definitions stay in `PARAM.METABOLISM_TREND_TERMS`. Each panel
#' uses the same cardiac-selected gene universe across sexes, z-scores features
#' within each sex, pools MOFA directions and uses actual training-week spacing.
#' Plots share the existing trend helper's colors, cutoffs and summary calculation.
#' Only explicitly requested tissues are loaded.
#'
#' @return Invisibly returns a named list by tissue, then module. Each module
#'   contains the shared trend helper's plot, supporting tables and `output_file`.
#' @md
plot_metabolic_pathway_trends <- function(
    tissues = c("HEART", "SKMGN"),
    modules, output_dir, selected_features_tbl,
    norm_data_by_tissue = NULL,
    metadata_by_tissue = NULL,
    enrichment_tables = NULL,
    enrichment_paths = NULL,
    omics = c("Transcriptomic", "Proteomic"),
    feature_to_gene_tbl = NULL,
    width = 3.6,
    height = 2,
    output_format = "png",
    rerun_plot = TRUE
) {
  # 1. Validate tissue inputs and initialize the dedicated output folder.
  if (!is.character(tissues) || !length(tissues) || anyNA(tissues) || any(!nzchar(tissues))) {
    stop("tissues must be a nonempty character vector of tissue codes.", call. = FALSE)
  }
  tissues <- unique(toupper(tissues))
  if (missing(output_dir) || is.null(output_dir)) stop("output_dir is required.", call. = FALSE)
  if (missing(selected_features_tbl) || is.null(selected_features_tbl)) {
    stop("selected_features_tbl is required.", call. = FALSE)
  }
  for (input in list(norm_data_by_tissue, metadata_by_tissue)) {
    if (!is.null(input) && !all(tissues %in% names(input))) {
      stop("Tissue-keyed input lists must include every requested tissue.", call. = FALSE)
    }
  }
  dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

  # 2. Read shared cardiac enrichment evidence once for all tissue/module panels.
  if (is.null(enrichment_paths)) {
    enrichment_paths <- stats::setNames(file.path(
      PATH.MULTI_OMIC_GLOBAL_ORA,
      c("GO_BP_ORA_factor_quantified.tsv", "KEGG_ORA_factor_quantified.tsv", "REAC_ORA_factor_quantified.tsv")
    ), c("GO_BP", "KEGG", "REAC"))
  }
  if (is.null(enrichment_tables)) {
    enrichment_tables <- lapply(enrichment_paths, function(path) {
      if (!file.exists(path)) stop("Enrichment table not found: ", path, call. = FALSE)
      utils::read.table(path, sep = "\t", header = TRUE, quote = "\"", check.names = FALSE)
    })
  }

  # 3. Reuse each requested tissue's normalized data and prepare its own metadata.
  results <- lapply(tissues, function(tissue) {
    norm <- if (is.null(norm_data_by_tissue)) load_norm_data_once(tissue) else norm_data_by_tissue[[tissue]]
    metadata <- if (is.null(metadata_by_tissue)) {
      build_project_metadata(norm, PHENO)
    } else metadata_by_tissue[[tissue]]

    # 4. Keep the shared trend calculation and save one pathway_tissue panel.
    lapply(modules, function(module) {
      plot_enrichment_term_z_trend(
        term_names = module$terms, omics = omics,
        plot_name = paste(module$plot_stub, tissue, sep = "_"),
        output_dir = output_dir, enrichment_tables = enrichment_tables,
        enrichment_paths = enrichment_paths, feature_to_gene_tbl = feature_to_gene_tbl,
        selected_features_tbl = selected_features_tbl,
        selected_gene_names = module$trend_selected_genes,
        gene_selection_mode = "union", split_by_direction = FALSE,
        norm_data_list = norm, metadata_tbl = metadata, title = module$title,
        show_feature_lines = FALSE, female_feature_line_color = "#F3C5E6",
        male_feature_line_color = "#BFD7EE", feature_line_alpha = 0.25,
        timepoint_spacing = "actual", count_label_size = 4,
        width = width, height = height, output_format = output_format,
        rerun_plot = rerun_plot, zscore_by_sex = TRUE
      )
    })
  })
  invisible(stats::setNames(results, tissues))
}

#' Prepare Metabolic Heatmap Rows with the Original Representative Ranking
.prepare_metabolism_heatmap_rows <- function(
    modules, feature_to_gene_tbl, de_lists, tissues, omics, omic_name_map,
    omic_order, function_colors, timepoints, sexes, p_cutoff
) {
  # 3. Resolve flat curated modules to measured transcript/protein candidates.

  requested_raw_omics <- unique(resolve_omic_names(omics, omic_name_map, "metabolism"))
  get_heatmap_genes <- function(module) {
    gene_vector <- module$example_genes
    if (is.null(gene_vector)) {
      gene_vector <- module$representative_genes
    }
    if (is.null(gene_vector)) {
      gene_vector <- module$module_genes
    }
    unique(as.character(gene_vector))
  }
  module_tbl <- purrr::imap_dfr(modules, function(module, module_id) {
    module_title <- if (is.null(module$title)) module_id else module$title
    module_genes <- get_heatmap_genes(module)
    tibble::tibble(
      function_id = module_id,
      function_name = as.character(module_title),
      gene_name = module_genes,
      gene_order_within_function = seq_along(module_genes)
    )
  }) %>%
    dplyr::mutate(
      function_order = match(.data$function_id, names(modules)),
      gene_key = tolower(.data$gene_name)
    ) %>%
    dplyr::filter(!is.na(.data$gene_name), .data$gene_name != "") %>%
    dplyr::arrange(.data$function_order, .data$gene_order_within_function) %>%
    dplyr::distinct(.data$gene_key, .keep_all = TRUE)

  function_levels <- module_tbl %>%
    dplyr::arrange(.data$function_order) %>%
    dplyr::pull(.data$function_name) %>%
    unique()
  if (is.null(function_colors)) {
    function_colors <- stats::setNames(
      grDevices::hcl.colors(length(function_levels), "Set 3"),
      function_levels
    )
  } else {
    missing_function_colors <- setdiff(function_levels, names(function_colors))
    if (length(missing_function_colors) > 0) {
      function_colors <- c(
        function_colors,
        stats::setNames(
          grDevices::hcl.colors(length(missing_function_colors), "Set 3"),
          missing_function_colors
        )
      )
    }
  }

  feature_candidates <- prepare_feature_annotations(feature_to_gene_tbl, omic_name_map, "metabolism") %>%
    dplyr::mutate(gene_key = tolower(.data$gene_name)) %>%
    dplyr::inner_join(module_tbl, by = "gene_key", suffix = c("", "_module")) %>%
    dplyr::filter(.data$raw_omic %in% requested_raw_omics) %>%
    dplyr::select(
      feature_ID, raw_omic, omic_pretty,
      gene_name = gene_name_module,
      function_id, function_name, function_order, gene_order_within_function,
      mapping_priority
    ) %>%
    dplyr::distinct(.data$feature_ID, .data$raw_omic, .keep_all = TRUE)

  missing_genes <- module_tbl$gene_name[!module_tbl$gene_key %in% tolower(feature_candidates$gene_name)]
  if (length(missing_genes) > 0) {
    warning("No feature-to-gene rows found for configured metabolism genes: ", paste(missing_genes, collapse = ", "))
  }
  if (nrow(feature_candidates) == 0) {
    stop("No feature IDs were found for the configured metabolism genes and requested omics.", call. = FALSE)
  }

  # 4. Extract tissue DE values and choose one representative feature per gene/layer.
  de_long <- purrr::imap_dfr(de_lists[tissues], function(current_de_list, tissue_name) {
    extract_timewise_de(current_de_list, feature_candidates, timepoints, sexes, tissue = tissue_name)
  })

  feature_scores <- de_long %>%
    dplyr::group_by(.data$feature_ID, .data$raw_omic) %>%
    dplyr::summarise(
      n_measured_cells = sum(!is.na(.data$logFC)),
      n_significant_cells = sum(!is.na(.data$p_value) & .data$p_value <= p_cutoff),
      max_abs_logFC = max(abs(.data$logFC), na.rm = TRUE),
      min_p_value = min(.data$p_value, na.rm = TRUE),
      .groups = "drop"
    ) %>%
    dplyr::mutate(
      max_abs_logFC = dplyr::if_else(is.infinite(.data$max_abs_logFC), NA_real_, .data$max_abs_logFC),
      min_p_value = dplyr::if_else(is.infinite(.data$min_p_value), NA_real_, .data$min_p_value)
    )

  row_meta <- feature_candidates %>%
    dplyr::left_join(feature_scores, by = c("feature_ID", "raw_omic")) %>%
    dplyr::mutate(
      n_measured_cells = dplyr::coalesce(.data$n_measured_cells, 0L),
      n_significant_cells = dplyr::coalesce(.data$n_significant_cells, 0L),
      max_abs_logFC = dplyr::coalesce(.data$max_abs_logFC, 0),
      min_p_value = dplyr::coalesce(.data$min_p_value, Inf),
      omic_pretty = factor(.data$omic_pretty, levels = omic_order)
    ) %>%
    dplyr::arrange(
      .data$function_order, .data$gene_order_within_function, .data$omic_pretty,
      dplyr::desc(.data$n_significant_cells),
      dplyr::desc(.data$n_measured_cells),
      dplyr::desc(.data$max_abs_logFC),
      .data$min_p_value,
      .data$mapping_priority,
      .data$feature_ID
    ) %>%
    dplyr::group_by(.data$gene_name, .data$raw_omic) %>%
    dplyr::slice(1) %>%
    dplyr::ungroup() %>%
    dplyr::arrange(.data$function_order, .data$gene_order_within_function, .data$omic_pretty) %>%
    dplyr::mutate(
      row_id = paste(.data$feature_ID, .data$raw_omic, sep = "___"),
      function_name = factor(.data$function_name, levels = function_levels),
      omic_pretty = factor(as.character(.data$omic_pretty), levels = omic_order)
    ) %>%
    dplyr::group_by(.data$gene_name) %>%
    dplyr::mutate(display_name = dplyr::if_else(dplyr::row_number() == 1, .data$gene_name, "")) %>%
    dplyr::ungroup()

  list(de_long = de_long, row_meta = row_meta, function_colors = function_colors)
}

#' Plot Curated Multi-Tissue Metabolism Heatmap Summaries
#'
#' @description
#' Draws transcript/protein timewise log2FC for curated biological modules across
#' requested tissues. Nested pathway groups are exported separately, using
#' their subgroups as row annotations and one shared subgroup color palette.
#' Flat modules also support the cardiac remodeling panels in the multi-omics/cross-tissue callers.
#'
#' @param tissues Tissue codes in column order; converted to uppercase.
#' @param modules Named flat modules containing `title` and `example_genes`
#'   (or `representative_genes`/`module_genes`), or nested pathways containing
#'   `title`, `plot_stub` and `subgroups`. Defaults to curated biology config.
#' @param output_dir Directory for heatmap PNG/PDF files.
#' @param de_lists Named tissue DE lists containing omic `timewise` tables with
#'   `feature_ID`, `sex`, `comparison_group`, `logFC` and raw `p_value` columns.
#' @param feature_to_gene_tbl Feature annotation table with gene symbols and omics.
#' @param selected_features_tbl Retained for compatibility; does not filter rows.
#'   The configured module genes define the selection.
#' @param omics Omic layers to include, using raw or display names.
#' @param plot_name Filename stem; nested pathways prepend their `plot_stub`.
#'   Use joined tissue codes for `pathway_tissues.png` names.
#' @param timepoints,sexes Training-week and sex ordering within each tissue.
#' @param p_cutoff Raw p-value threshold for significance stars.
#' @param color_limits Ordered log2FC color anchors; values are clipped to the
#'   first/last anchor for display, while original values remain in the return.
#' @param color_palette Colors matching the log2FC anchors.
#' @param timepoint_colors,tissue_colors,sex_colors Named column-annotation palettes.
#' @param function_colors Optional named subgroup palette; NULL generates a
#'   common palette across nested pathways.
#' @param omic_name_map,omic_colors,omic_order Shared omic labels, colors and row order.
#' @param title Optional column-slice title; grouped pathways use their own titles.
#' @param text_size Font size for row and column labels.
#' @param star_size Star font size; NULL uses `text_size + 2`.
#' @param star_y_nudge_fraction Vertical star offset as a fraction of cell height.
#' @param width,height Export dimensions in inches; NULL height adapts to row count.
#' @param heatmap_cell_width_mm,heatmap_cell_height_mm Cell dimensions in mm;
#'   NULL lets the layout determine the corresponding body dimension.
#' @param column_gap_mm Sex/tissue gaps in mm; tissue-only slicing uses the tissue gap.
#' @param split_by_sex Split columns by tissue/sex when TRUE; defaults to tissue slices.
#' @param row_gap_mm Gap between biological row groups in mm.
#' @param gene_separator_col,gene_separator_lwd Color/line width for gene separators;
#'   NULL color or zero width disables them.
#' @param sex_separator_col,sex_separator_lwd Color/line width for sex dividers
#'   within tissue-only column slices.
#' @param tissue_border_col,tissue_border_lwd Color/line width for heatmap slice borders.
#' @param output_format Export format: `"png"` or `"pdf"`.
#' @param dpi PNG resolution.
#' @param show_omic_annotation Display the standard omic row strip when TRUE.
#' @param show_function_annotation,show_tissue_annotation Display the function
#'   row strip and tissue column strip. Both default to TRUE.
#' @param compact Use thin annotation strips, horizontal week labels, hidden
#'   annotation legends and a small logFC legend for mini panels. Default FALSE.
#' @param center_gene_labels Center each gene name vertically across its
#'   contiguous omic rows instead of labeling only the first row. Default FALSE.
#' @param gene_label_size Gene-label font size; NULL uses text_size.
#' @param row_annotations_tbl Optional additional row strips keyed by unique
#'   `gene_name`; gene matching is case-insensitive.
#' @param row_annotation_colors Named palettes for the additional row strips.
#' @param row_annotation_legend_param Named options passed to row-annotation legends.
#' @param row_annotation_show_legend Single flag or named flags for additional strip legends.
#'
#' @details
#' One feature is chosen per gene/omic by significant-cell count, measured-cell
#' count, maximum absolute logFC, minimum raw p-value and mapping priority.
#' Curated gene/subgroup order is retained; rows and columns are not clustered.
#' Missing cells remain NA. Only figures are exported; supporting tables and
#' original/clipped matrices are returned in memory.
#'
#' @return For grouped pathways, invisibly returns `panels`, `output_files` and
#'   `function_colors`. Each flat panel returns `heatmap`, row/column metadata,
#'   `plot_data`, `logfc_raw_matrix`, `logfc_matrix`, `pvalue_matrix`,
#'   `function_colors` and `output_file`.
#' @md
plot_cross_tissue_metabolism_heatmaps <- function(
    tissues = c("HEART", "SKMGN", "LIVER"),
    modules, output_dir, de_lists, feature_to_gene_tbl,
    selected_features_tbl = NULL,
    omics = c("transcriptomic", "proteomic"),
    plot_name = "Cross_tissue_metabolism_timewise_heatmap",
    timepoints = c("1w", "2w", "4w", "8w"),
    sexes = c("female", "male"),
    p_cutoff = 0.01,
    color_limits = c(-1, 0, 1),
    color_palette = c("dodgerblue4", "white", "firebrick3"),
    timepoint_colors = PARAM.TIMEPOINT_COLOR,
    tissue_colors = PARAM.TISSUE_COLORS,
    sex_colors = c("Female" = PARAM.FEMALE_COLOR, "Male" = PARAM.MALE_COLOR),
    function_colors = NULL,
    omic_name_map = PARAM.OMIC_NAME,
    omic_colors = PARAM.OMIC_COLOR,
    omic_order = PARAM.OMIC_ORDER,
    title = NULL,
    text_size = 10,
    star_size = NULL,
    star_y_nudge_fraction = 0.16,
    width = 10.5,
    height = NULL,
    heatmap_cell_width_mm = 3,
    heatmap_cell_height_mm = 3.2,
    column_gap_mm = c(1, 4),
    row_gap_mm = 1.2,
    gene_separator_col = "black",
    gene_separator_lwd = 0.35,
    sex_separator_col = "black",
    sex_separator_lwd = 0.5,
    tissue_border_col = "black",
    tissue_border_lwd = 0.6,
    output_format = c("png", "pdf"),
    dpi = 600,
    split_by_sex = FALSE,
    show_omic_annotation = TRUE,
    row_annotations_tbl = NULL,
    row_annotation_colors = list(),
    row_annotation_legend_param = list(),
    row_annotation_show_legend = TRUE,
    show_function_annotation = TRUE,
    show_tissue_annotation = TRUE,
    compact = FALSE,
    center_gene_labels = FALSE,
    gene_label_size = NULL
) {
  # 1. Validate tissue inputs, annotation palettes and export options.
  output_format <- match.arg(output_format)
  tissues <- unique(toupper(as.character(tissues)))
  if (is.null(star_size)) {
    star_size <- text_size + 2
  }
  if (is.null(gene_label_size)) gene_label_size <- text_size
  if (missing(output_dir) || is.null(output_dir)) {
    stop("output_dir is required.", call. = FALSE)
  }
  if (missing(de_lists) || is.null(de_lists)) {
    stop("de_lists is required and must be a named list of tissue DE lists.", call. = FALSE)
  }
  if (missing(feature_to_gene_tbl) || is.null(feature_to_gene_tbl)) {
    stop("feature_to_gene_tbl is required.", call. = FALSE)
  }
  if (is.null(names(de_lists)) || any(names(de_lists) == "")) {
    stop("de_lists must be named by tissue, e.g. HEART, SKMGN, LIVER.", call. = FALSE)
  }
  names(de_lists) <- toupper(names(de_lists))
  missing_tissues <- setdiff(tissues, names(de_lists))
  if (length(missing_tissues) > 0) {
    stop("de_lists is missing: ", paste(missing_tissues, collapse = ", "), call. = FALSE)
  }
  if (!dir.exists(output_dir)) {
    dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
  }
  if (is.null(names(timepoint_colors))) {
    stop("timepoint_colors must be named.", call. = FALSE)
  }
  if (!all(timepoints %in% names(timepoint_colors))) {
    stop("timepoint_colors is missing: ", paste(setdiff(timepoints, names(timepoint_colors)), collapse = ", "), call. = FALSE)
  }
  if (!all(tissues %in% names(tissue_colors))) {
    missing_tissue_colors <- setdiff(tissues, names(tissue_colors))
    tissue_colors <- c(
      tissue_colors,
      stats::setNames(grDevices::hcl.colors(length(missing_tissue_colors), "Dark 3"), missing_tissue_colors)
    )
  }
  # 2. Render nested pathway groups separately with a shared subgroup palette.
  is_grouped_modules <- length(modules) > 0 &&
    all(vapply(modules, function(module) is.list(module) && !is.null(module$subgroups), logical(1)))
  if (is_grouped_modules) {
    global_function_levels <- purrr::map(modules, "subgroups") %>%
      unlist(recursive = FALSE) %>%
      purrr::imap_chr(function(module, module_id) {
        if (is.null(module$title)) module_id else as.character(module$title)
      }) %>%
      unique()
    if (is.null(function_colors)) {
      function_colors <- stats::setNames(
        grDevices::hcl.colors(length(global_function_levels), "Set 3"),
        global_function_levels
      )
    } else {
      missing_function_colors <- setdiff(global_function_levels, names(function_colors))
      if (length(missing_function_colors) > 0) {
        function_colors <- c(
          function_colors,
          stats::setNames(
            grDevices::hcl.colors(length(missing_function_colors), "Set 3"),
            missing_function_colors
          )
        )
      }
    }
    panel_results <- purrr::imap(modules, function(panel, panel_id) {
      panel_plot_stub <- if (is.null(panel$plot_stub)) panel_id else panel$plot_stub
      panel_plot_name <- paste(panel_plot_stub, plot_name, sep = "_")
      plot_cross_tissue_metabolism_heatmaps(
        tissues = tissues,
        modules = panel$subgroups,
        output_dir = output_dir,
        de_lists = de_lists,
        feature_to_gene_tbl = feature_to_gene_tbl,
        selected_features_tbl = selected_features_tbl,
        omics = omics,
        plot_name = panel_plot_name,
        timepoints = timepoints,
        sexes = sexes,
        p_cutoff = p_cutoff,
        color_limits = color_limits,
        color_palette = color_palette,
        timepoint_colors = timepoint_colors,
        tissue_colors = tissue_colors,
        sex_colors = sex_colors,
        function_colors = function_colors,
        omic_name_map = omic_name_map,
        omic_colors = omic_colors,
        omic_order = omic_order,
        title = panel$title,
        text_size = text_size,
        star_size = star_size,
        star_y_nudge_fraction = star_y_nudge_fraction,
        width = width,
        height = height,
        heatmap_cell_width_mm = heatmap_cell_width_mm,
        heatmap_cell_height_mm = heatmap_cell_height_mm,
        column_gap_mm = column_gap_mm,
        row_gap_mm = row_gap_mm,
        split_by_sex = split_by_sex,
        show_omic_annotation = show_omic_annotation,
        show_function_annotation = show_function_annotation,
        show_tissue_annotation = show_tissue_annotation,
        compact = compact,
        center_gene_labels = center_gene_labels,
        gene_label_size = gene_label_size,
        row_annotations_tbl = row_annotations_tbl,
        row_annotation_colors = row_annotation_colors,
        row_annotation_legend_param = row_annotation_legend_param,
        row_annotation_show_legend = row_annotation_show_legend,
        gene_separator_col = gene_separator_col,
        gene_separator_lwd = gene_separator_lwd,
        sex_separator_col = sex_separator_col,
        sex_separator_lwd = sex_separator_lwd,
        tissue_border_col = tissue_border_col,
        tissue_border_lwd = tissue_border_lwd,
        output_format = output_format,
        dpi = dpi
      )
    })
    names(panel_results) <- names(modules)
    output_files <- vapply(panel_results, function(result) result$output_file, character(1))
    return(invisible(list(
      panels = panel_results,
      output_files = output_files,
      function_colors = function_colors
    )))
  }

  # 3–4. Prepare mapped DE rows and representative features before drawing.
  prepared <- .prepare_metabolism_heatmap_rows(
    modules, feature_to_gene_tbl, de_lists, tissues, omics, omic_name_map,
    omic_order, function_colors, timepoints, sexes, p_cutoff
  )
  de_long <- prepared$de_long
  row_meta <- prepared$row_meta
  function_colors <- prepared$function_colors

  # 5. Build aligned tissue/sex/week matrices, clip display values and mark raw p-values.
  col_meta <- make_tissue_sex_timepoint_col_meta(
    tissues = tissues,
    sexes = sexes,
    timepoints = timepoints,
    col_id_sep = "___",
    sex_display = "title"
  )

  plot_df <- de_long %>%
    dplyr::mutate(
      row_id = paste(.data$feature_ID, .data$raw_omic, sep = "___"),
      col_id = paste(.data$tissue, .data$sex, .data$comparison_group, sep = "___")
    ) %>%
    dplyr::filter(.data$row_id %in% row_meta$row_id, .data$col_id %in% col_meta$col_id) %>%
    dplyr::group_by(.data$row_id, .data$col_id) %>%
    dplyr::slice_min(order_by = .data$p_value, n = 1, with_ties = FALSE) %>%
    dplyr::ungroup() %>%
    dplyr::select(row_id, col_id, logFC, p_value)

  complete_plot_df <- tidyr::expand_grid(
    row_id = row_meta$row_id,
    col_id = col_meta$col_id
  ) %>%
    dplyr::left_join(plot_df, by = c("row_id", "col_id"))

  mat_logfc_raw <- timewise_plot_matrix(complete_plot_df, "logFC")
  mat_p <- timewise_plot_matrix(complete_plot_df, "p_value")

  mat_logfc_raw <- mat_logfc_raw[row_meta$row_id, col_meta$col_id, drop = FALSE]
  mat_p <- mat_p[row_meta$row_id, col_meta$col_id, drop = FALSE]
  mat_logfc <- clip_matrix_values(mat_logfc_raw, color_limits)

  mat_stars <- make_star_matrix(mat_p, p_cutoff = p_cutoff)

  # 6. Add shared column annotations and aligned biological row strips.
  column_annotation_builder <- if (show_tissue_annotation)
    make_tissue_sex_timepoint_annotation else make_sex_timepoint_annotation
  column_annotation_args <- list(
    col_meta = col_meta,
    sex_colors = sex_colors,
    timepoint_colors = timepoint_colors,
    show_annotation_name = FALSE,
    show_legend = !compact,
    simple_anno_size_mm = if (compact) 1.5 else 2.5
  )
  if (show_tissue_annotation) {
    column_annotation_args$tissue_colors <- tissue_colors
  } else {
    column_annotation_args$annotation_order <- c("Sex", "Timepoint")
  }
  top_ann <- do.call(column_annotation_builder, column_annotation_args)

  row_omic <- droplevels(row_meta$omic_pretty)
  row_function <- droplevels(row_meta$function_name)
  gene_group_ends <- c(
    row_meta$gene_name[-1] != row_meta$gene_name[-nrow(row_meta)],
    TRUE
  )
  # Optional biological evidence strips replace/add to the usual omic strip.
  # Align by symbol, never by the incidental input-table order.
  row_annotations <- if (show_function_annotation) list(Function = row_function) else list()
  row_colors <- if (show_function_annotation) list(Function = function_colors[levels(row_function)]) else list()
  row_legends <- if (show_function_annotation) TRUE else logical(0)
  if (center_gene_labels) {
    # Measure text on an in-memory device when called from a headless R script.
    temporary_label_device <- grDevices::dev.cur() == 1L
    if (temporary_label_device) grDevices::pdf(NULL)
    gene_label_width <- tryCatch(
      ComplexHeatmap::max_text_width(unique(row_meta$gene_name),
        gp = grid::gpar(fontsize = gene_label_size, fontface = "italic")) + grid::unit(2, "mm"),
      finally = { if (temporary_label_device) grDevices::dev.off() }
    )
    row_annotations <- c(list(Gene = ComplexHeatmap::anno_empty(
      which = "row", border = FALSE, width = gene_label_width)), row_annotations)
    row_legends <- c(FALSE, row_legends)
  }
  if (show_omic_annotation) {
    row_annotations$Omic <- row_omic
    row_colors$Omic <- omic_colors[levels(row_omic)]
    row_legends <- c(row_legends, TRUE)
  }
  if (!is.null(row_annotations_tbl)) {
    if (!"gene_name" %in% names(row_annotations_tbl) ||
        anyDuplicated(tolower(row_annotations_tbl$gene_name))) {
      stop("row_annotations_tbl requires unique gene_name keys.", call. = FALSE)
    }
    annotation_names <- setdiff(names(row_annotations_tbl), "gene_name")
    if (any(annotation_names %in% names(row_annotations)) ||
        !all(annotation_names %in% names(row_annotation_colors))) {
      stop("Extra row strips require unique names and matching palettes.", call. = FALSE)
    }
    annotation_index <- match(tolower(row_meta$gene_name), tolower(row_annotations_tbl$gene_name))
    for (annotation_name in annotation_names) {
      values <- row_annotations_tbl[[annotation_name]][annotation_index]
      palette <- row_annotation_colors[[annotation_name]]
      if (!all(as.character(values[!is.na(values)]) %in% names(palette))) {
        stop("Extra row annotation palette is missing observed categories.", call. = FALSE)
      }
      row_annotations[[annotation_name]] <- factor(values, levels = names(palette))
      row_colors[[annotation_name]] <- palette
    }
    extra_legends <- if (length(row_annotation_show_legend) == 1) {
      rep(row_annotation_show_legend, length(annotation_names))
    } else {
      row_annotation_show_legend[annotation_names]
    }
    if (anyNA(extra_legends)) stop("Missing extra row legend flags.", call. = FALSE)
    row_legends <- c(row_legends, unname(extra_legends))
  }
  row_ann <- if (length(row_annotations)) do.call(ComplexHeatmap::rowAnnotation, c(
    row_annotations,
    list(col = row_colors, show_annotation_name = !compact,
         show_legend = if (compact) FALSE else row_legends,
         annotation_legend_param = row_annotation_legend_param,
         simple_anno_size = grid::unit(if (compact) 1.5 else 3, "mm"))
  )) else NULL

  # Preserve tissue-only slices by default; optional sex slices make the first
  # configured gap visible without changing the common tissue/sex/TP ordering.
  tissue_gap_mm <- if (length(column_gap_mm) > 1) column_gap_mm[[2]] else column_gap_mm[[1]]
  if (split_by_sex) {
    slice_keys <- paste(col_meta$Tissue, col_meta$Sex, sep = "___")
    column_split <- factor(slice_keys, levels = unique(slice_keys))
    slice_tissues <- as.character(col_meta$Tissue[!duplicated(slice_keys)])
    split_gap <- if (length(slice_tissues) > 1) {
      ifelse(slice_tissues[-1] == slice_tissues[-length(slice_tissues)],
             column_gap_mm[[1]], tissue_gap_mm)
    } else numeric(0)
  } else {
    column_split <- col_meta$Tissue
    split_gap <- rep(tissue_gap_mm, max(nlevels(column_split) - 1, 0))
  }
  split_levels <- levels(column_split)
  if (is.null(height)) {
    height <- if (is.null(heatmap_cell_height_mm)) {
      max(7, 1.8 + 0.13 * nrow(row_meta))
    } else {
      max(5.5, 2.4 + (heatmap_cell_height_mm * nrow(row_meta) / 25.4))
    }
  }
  heatmap_body_width <- if (is.null(heatmap_cell_width_mm)) {
    NULL
  } else {
    grid::unit(ncol(mat_logfc) * heatmap_cell_width_mm, "mm")
  }
  heatmap_body_height <- if (is.null(heatmap_cell_height_mm)) {
    NULL
  } else {
    grid::unit(nrow(mat_logfc) * heatmap_cell_height_mm, "mm")
  }

  # 7. Preserve curated row order and tissue/sex/week column order.
  metric_legend <- list(at = color_limits, labels = as.character(color_limits))
  if (compact) {
    metric_legend <- c(metric_legend, list(
      legend_height = grid::unit(12, "mm"), grid_width = grid::unit(2, "mm"),
      title_gp = grid::gpar(fontsize = 7), labels_gp = grid::gpar(fontsize = 6.5)
    ))
  }
  ht <- ComplexHeatmap::Heatmap(
    mat_logfc,
    name = "log2FC",
    col = make_logfc_color_fun(color_limits, color_palette),
    width = heatmap_body_width,
    height = heatmap_body_height,
    na_col = "grey95",
    left_annotation = row_ann,
    top_annotation = top_ann,
    column_split = column_split,
    column_gap = grid::unit(split_gap, "mm"),
    row_split = row_function,
    row_gap = grid::unit(row_gap_mm, "mm"),
    cluster_rows = FALSE,
    cluster_row_slices = FALSE,
    cluster_columns = FALSE,
    cluster_column_slices = FALSE,
    show_row_names = !center_gene_labels,
    row_labels = row_meta$display_name,
    row_names_side = "left",
    row_names_gp = grid::gpar(fontsize = text_size, fontface = "italic"),
    show_column_names = TRUE,
    column_labels = as.character(col_meta$Timepoint),
    column_names_gp = grid::gpar(fontsize = text_size),
    column_names_rot = if (compact) 0 else 90,
    column_title = title,
    column_title_gp = grid::gpar(fontsize = text_size + 1, fontface = "bold"),
    row_title = NULL,
    rect_gp = grid::gpar(col = "grey90", lwd = 0.4),
    heatmap_legend_param = metric_legend,
    cell_fun = function(j, i, x, y, width, height, fill) {
      if (mat_stars[i, j] != "") {
        grid::grid.text(
          mat_stars[i, j],
          x,
          y - height * star_y_nudge_fraction,
          just = "centre",
          gp = grid::gpar(fontsize = star_size, fontface = "bold", col = "black")
        )
      }
      if (!is.null(gene_separator_col) && gene_separator_lwd > 0 && gene_group_ends[[i]]) {
        grid::grid.lines(
          x = grid::unit.c(x - width * 0.5, x + width * 0.5),
          y = grid::unit.c(y - height * 0.5, y - height * 0.5),
          gp = grid::gpar(col = gene_separator_col, lwd = gene_separator_lwd)
        )
      }
      if (
        !split_by_sex &&
          !is.null(sex_separator_col) &&
          sex_separator_lwd > 0 &&
          as.character(col_meta$sex[[j]]) == sexes[[1]] &&
          as.character(col_meta$comparison_group[[j]]) == timepoints[[length(timepoints)]]
      ) {
        grid::grid.lines(
          x = grid::unit.c(x + width * 0.5, x + width * 0.5),
          y = grid::unit.c(y - height * 0.5, y + height * 0.5),
          gp = grid::gpar(col = sex_separator_col, lwd = sex_separator_lwd)
        )
      }
    }
  )

  # 8. Export through the shared heatmap saver; return matrices and metadata in memory.
  output_file <- file.path(output_dir, paste0(plot_name, ".", output_format))
  save_complex_heatmap(
    ht,
    output_file = output_file,
    width = width,
    height = height,
    output_format = output_format,
    dpi = dpi,
    draw_args = if (compact) list(heatmap_legend_side = "right", annotation_legend_side = "right",
                                  padding = grid::unit(rep(1.5, 4), "mm")) else
      list(heatmap_legend_side = "right", annotation_legend_side = "right"),
    after_draw = function(...) {
      if (center_gene_labels) {
        for (row_slice_i in seq_along(levels(row_function))) {
          slice_genes <- row_meta$gene_name[row_function == levels(row_function)[[row_slice_i]]]
          ComplexHeatmap::decorate_annotation("Gene", slice = row_slice_i, {
            for (gene in unique(slice_genes)) {
              y <- 1 - (mean(which(slice_genes == gene)) - 0.5) / length(slice_genes)
              grid::grid.text(gene, x = grid::unit(1, "npc") - grid::unit(1, "mm"), y = y,
                just = "right", gp = grid::gpar(fontsize = gene_label_size, fontface = "italic"))
            }
          })
        }
      }
      if (!is.null(tissue_border_col) && tissue_border_lwd > 0) {
        for (row_slice_i in seq_along(levels(row_function))) {
          for (column_slice_i in seq_along(split_levels)) {
            ComplexHeatmap::decorate_heatmap_body(
              "log2FC",
              row_slice = row_slice_i,
              column_slice = column_slice_i,
              {
                grid::grid.rect(
                  gp = grid::gpar(
                    fill = NA,
                    col = tissue_border_col,
                    lwd = tissue_border_lwd
                  )
                )
              }
            )
          }
        }
      }
    }
  )

  invisible(list(
    heatmap = ht,
    row_metadata = row_meta,
    column_metadata = col_meta,
    plot_data = complete_plot_df,
    logfc_raw_matrix = mat_logfc_raw,
    logfc_matrix = mat_logfc,
    pvalue_matrix = mat_p,
    function_colors = function_colors,
    output_file = output_file
  ))
}

#' Plot HEART-Only Representative Metabolism Mini Heatmaps
#'
#' @description Save one small transcript/protein logFC heatmap per configured
#' process. Reuse the metabolism heatmap's feature matching, row ordering,
#' blue-white-red scale and nominal significance stars. Display Female then
#' Male at 1/2/4/8 weeks, without function or tissue annotation strips.
#' @details Each gene has adjacent transcript/protein rows, distinguished by
#' the standard omic colors, with its name centered across those rows. All
#' curated representatives are retained regardless
#' of significance; stars indicate raw p <= 0.01. Feature selection for genes
#' with multiple measurements follows the shared helper's ranking. Only the
#' process PNGs are exported, at 600 dpi by default; metadata remain in memory.
#' @param list_de_test HEART differential-analysis list with timewise results.
#' @param feature_to_gene_tbl Project feature-to-gene annotations.
#' @param output_dir Subfolder for the final process PNGs.
#' @param modules Named process definitions containing title and example_genes.
#' @param width,height PNG dimensions in inches; defaults are 2.5 and 1.2.
#' @param dpi PNG resolution in dots per inch; default is 600.
#' @return Invisibly, a list of panel results and named output_files.
#' @md
plot_heart_metabolism_mini_heatmaps <- function(
  list_de_test, feature_to_gene_tbl, output_dir,
  modules,
  width = 2.5, height = 1.2, dpi = 600
) {
  panels <- purrr::imap(modules, function(module, process_id) {
    plot_cross_tissue_metabolism_heatmaps(
      tissues = "HEART", modules = stats::setNames(list(module), process_id),
      output_dir = output_dir, de_lists = list(HEART = list_de_test),
      feature_to_gene_tbl = feature_to_gene_tbl,
      omics = c("Transcriptomic", "Proteomic"), plot_name = paste0(process_id, "_HEART"),
      timepoints = c("1w", "2w", "4w", "8w"), sexes = c("female", "male"),
      p_cutoff = 0.01, color_limits = c(-1, 0, 1),
      title = c("Female", "Male"), split_by_sex = TRUE,
      show_function_annotation = FALSE, show_tissue_annotation = FALSE,
      show_omic_annotation = TRUE, compact = TRUE,
      center_gene_labels = TRUE, gene_label_size = 8.5,
      text_size = 7, star_size = 8, star_y_nudge_fraction = 0.12,
      heatmap_cell_width_mm = 4, heatmap_cell_height_mm = 3.2,
      column_gap_mm = c(1, 4), row_gap_mm = 0,
      width = width, height = height, output_format = "png", dpi = dpi
    )
  })
  invisible(list(panels = panels,
                 output_files = vapply(panels, function(panel) panel$output_file, character(1))))
}

#' Plot Complete Curated Metabolism Metabolite Summaries
#'
#' @description Saves two PNG heatmaps: HEART alone and HEART followed by the
#' requested peripheral tissues. Category memberships and display order come
#' from curated biology configuration. A row is included when at least one
#' HEART sex/timepoint has raw p <= `include_p_cutoff`. Both figures use those
#' same rows; missing tissue measurements remain grey. Duplicate measurements
#' prefer targeted assays, then the smallest raw p-value within that assay type.
#' Colours show logFC with a separate symmetric 98th-percentile range for each
#' figure (minimum 0.5, rounded up to a tenth); stars mark raw p <= `star_p_cutoff`.
#' Only the two complete PNGs are written, with no per-category plots or tables.
#'
#' @param de_lists Named tissue list containing `Metabolites$timewise` tables with
#'   feature_ID, sex, comparison_group, logFC and p_value; is_targeted is optional.
#' @param output_dir Directory for the two PNGs.
#' @param tissues Ordered tissue codes, including HEART and at least one other
#'   tissue. HEART is placed first in the combined figure.
#' @param schema_feature_ids Named list of ordered metabolite IDs per category.
#' @param schema_labels Named display labels matching the category IDs.
#' @param include_p_cutoff Maximum raw HEART p-value for row inclusion.
#' @param star_p_cutoff Maximum raw p-value for a significance star in either plot.
#' @param timepoints Ordered training timepoints; both sexes are shown per tissue.
#' @param heart_width,combined_width Figure widths in inches.
#' @param row_height_mm,cell_width_mm Heatmap cell dimensions in millimetres.
#' @param dpi PNG resolution in dots per inch, default 600.
#' @return Invisibly, a list containing named `output_files`, `selected_rows`,
#'   deduplicated `plot_data`, and each figure's logFC and p-value matrices.
#' @md
plot_metabolism_metabolite_summary_heatmaps <- function(
    de_lists,
    output_dir,
    tissues = c("HEART", "SKMGN", "LIVER"),
    schema_feature_ids,
    schema_labels,
    include_p_cutoff = 0.01,
    star_p_cutoff = 0.01,
    timepoints = c("1w", "2w", "4w", "8w"),
    heart_width = 8.8,
    combined_width = 12.5,
    row_height_mm = 4.2,
    cell_width_mm = 3.8,
    dpi = 600,
    scope = c("both", "heart", "cross_tissue")
) {
  scope <- match.arg(scope)
  tissues <- unique(toupper(as.character(tissues)))
  names(de_lists) <- toupper(names(de_lists))
  if (!"HEART" %in% tissues || (scope != "heart" && length(tissues) < 2L)) {
    stop("tissues must include HEART and at least one peripheral tissue.", call. = FALSE)
  }
  tissues <- c("HEART", setdiff(tissues, "HEART"))
  missing_tissues <- setdiff(tissues, names(de_lists))
  if (length(missing_tissues)) {
    stop("de_lists is missing: ", paste(missing_tissues, collapse = ", "), call. = FALSE)
  }
  if (is.null(names(schema_feature_ids)) || anyDuplicated(names(schema_feature_ids)) ||
      !all(names(schema_feature_ids) %in% names(schema_labels)) ||
      anyNA(schema_labels[names(schema_feature_ids)]) ||
      anyDuplicated(unname(schema_labels[names(schema_feature_ids)]))) {
    stop("Each curated category needs a unique ID and display label.", call. = FALSE)
  }
  selection_tissue <- "HEART"
  sexes <- c("female", "male")
  # 1. Match curated IDs and resolve duplicate assays: targeted first, then lowest p.
  schema_order <- names(schema_feature_ids)
  schema_tbl <- purrr::imap_dfr(
    schema_feature_ids,
    ~ tibble::tibble(
      function_id = .y,
      feature_ID = .x,
      feature_order = seq_along(.x)
    )
  ) %>%
    dplyr::mutate(
      function_id = factor(.data$function_id, levels = schema_order),
      function_label = dplyr::coalesce(
        unname(schema_labels[as.character(.data$function_id)]),
        as.character(.data$function_id)
      )
    ) %>%
    dplyr::distinct(
      .data$function_id, .data$function_label, .data$feature_ID,
      .data$feature_order
    )

  read_tissue_metabolites <- function(current_de_list, tissue_name) {
    if (!"Metabolites" %in% names(current_de_list) ||
        !"timewise" %in% names(current_de_list$Metabolites)) {
      return(tibble::tibble())
    }

    de_tbl <- current_de_list$Metabolites$timewise %>%
      tibble::as_tibble()
    if (!"is_targeted" %in% names(de_tbl)) {
      de_tbl$is_targeted <- FALSE
    }

    de_tbl %>%
      dplyr::mutate(
        tissue = tissue_name,
        feature_ID = as.character(.data$feature_ID),
        sex = tolower(as.character(.data$sex)),
        timepoint = as.character(.data$comparison_group),
        is_targeted = dplyr::coalesce(as.logical(.data$is_targeted), FALSE),
        logFC = as.numeric(.data$logFC),
        p_value = as.numeric(.data$p_value),
        col_id = paste(.data$tissue, .data$sex, .data$timepoint, sep = "___")
      ) %>%
      dplyr::filter(
        .data$sex %in% sexes,
        .data$timepoint %in% timepoints
      ) %>%
      dplyr::inner_join(schema_tbl, by = "feature_ID", relationship = "many-to-many") %>%
      dplyr::group_by(
        .data$tissue, .data$function_id, .data$function_label, .data$feature_ID, .data$sex,
        .data$timepoint,
        .data$col_id
      ) %>%
      dplyr::arrange(dplyr::desc(.data$is_targeted), .data$p_value, .by_group = TRUE) %>%
      dplyr::slice(1) %>%
      dplyr::ungroup()
  }

  de_long <- purrr::imap_dfr(de_lists[tissues], read_tissue_metabolites)
  if (nrow(de_long) == 0) {
    stop("No metabolite timewise data found for the requested schema.", call. = FALSE)
  }

  # 2. Select and order rows once from HEART evidence for both versions.
  row_keep <- de_long %>%
    dplyr::filter(.data$tissue == selection_tissue) %>%
    dplyr::group_by(.data$function_id, .data$function_label, .data$feature_ID) %>%
    dplyr::summarise(
      feature_order = min(.data$feature_order, na.rm = TRUE),
      min_selection_p = if (all(is.na(.data$p_value))) NA_real_ else min(.data$p_value, na.rm = TRUE),
      max_abs_selection_logFC = if (all(is.na(.data$logFC))) NA_real_ else max(abs(.data$logFC), na.rm = TRUE),
      n_selection_star_cells = sum(.data$p_value <= star_p_cutoff, na.rm = TRUE),
      .groups = "drop"
    ) %>%
    dplyr::mutate(
      min_selection_p = dplyr::if_else(is.infinite(.data$min_selection_p), NA_real_, .data$min_selection_p),
      max_abs_selection_logFC = dplyr::if_else(
        is.infinite(.data$max_abs_selection_logFC),
        NA_real_,
        .data$max_abs_selection_logFC
      )
    ) %>%
    dplyr::filter(!is.na(.data$min_selection_p), .data$min_selection_p <= include_p_cutoff) %>%
    dplyr::arrange(
      .data$function_id,
      .data$feature_order,
      .data$feature_ID
    ) %>%
    dplyr::mutate(
      row_id = paste(.data$function_id, .data$feature_ID, sep = "___"),
      function_label = factor(.data$function_label, levels = unique(schema_labels[schema_order]))
    )

  if (nrow(row_keep) == 0) {
    stop("No Heart-selected schema metabolites passed include_p_cutoff.", call. = FALSE)
  }

  de_plot <- de_long %>%
    dplyr::mutate(row_id = paste(.data$function_id, .data$feature_ID, sep = "___")) %>%
    dplyr::filter(.data$row_id %in% row_keep$row_id)

  function_levels <- row_keep %>%
    dplyr::arrange(.data$function_id) %>%
    dplyr::pull(.data$function_label) %>%
    as.character() %>%
    unique()

  function_colors <- stats::setNames(
    grDevices::hcl.colors(length(function_levels), "Set 3"),
    function_levels
  )

  # 3. Assemble each complete matrix using shared annotation/export helpers.
  # Only tissue columns and the colour range differ between the two figures.
  render_summary <- function(plot_tissues, width) {
    col_meta <- make_tissue_sex_timepoint_col_meta(plot_tissues, sexes, timepoints)
    plot_tbl <- tidyr::expand_grid(row_id = row_keep$row_id, col_id = col_meta$col_id) %>%
      dplyr::left_join(
        dplyr::select(de_plot, "row_id", "col_id", "logFC", "p_value"),
        by = c("row_id", "col_id")
      )
    to_matrix <- function(values) {
      matrix(values, nrow = nrow(row_keep), byrow = TRUE,
             dimnames = list(row_keep$feature_ID, as.character(col_meta$Timepoint)))
    }
    mat_logfc <- to_matrix(plot_tbl$logFC)
    mat_p <- to_matrix(plot_tbl$p_value)
    stars <- make_star_matrix(mat_p, p_cutoff = star_p_cutoff)
    max_abs <- max(0.5, as.numeric(stats::quantile(abs(mat_logfc), 0.98, na.rm = TRUE)))
    if (!is.finite(max_abs)) max_abs <- 0.5
    max_abs <- ceiling(max_abs * 10) / 10

    extra_annotations <- if (length(plot_tissues) > 1L) list(Tissue = col_meta$Tissue) else list()
    extra_colors <- if (length(plot_tissues) > 1L) list(Tissue = PARAM.TISSUE_COLORS) else list()
    top_ann <- make_sex_timepoint_annotation(
      col_meta, timepoint_annotation_name = "Time", show_legend = TRUE,
      simple_anno_size_mm = 2.8, extra_annotations = extra_annotations,
      extra_colors = extra_colors,
      annotation_order = c(names(extra_annotations), "Sex", "Time")
    )
    row_function <- factor(as.character(row_keep$function_label), levels = function_levels)
    present_function_levels <- unique(as.character(row_function))
    row_ann <- ComplexHeatmap::rowAnnotation(
      Function = row_function, col = list(Function = function_colors),
      show_annotation_name = FALSE, simple_anno_size = grid::unit(3, "mm")
    )
    sex_divider_cols <- which(col_meta$sex == "female" & col_meta$timepoint == tail(timepoints, 1))
    tissue_left_cols <- which(col_meta$sex == "female" & col_meta$timepoint == timepoints[1])
    tissue_right_cols <- which(col_meta$sex == "male" & col_meta$timepoint == tail(timepoints, 1))
    ht <- ComplexHeatmap::Heatmap(
      mat_logfc,
      name = "logFC",
      col = make_logfc_color_fun(c(-max_abs, 0, max_abs), c("#2166AC", "white", "#B2182B")),
      na_col = "grey94",
      top_annotation = top_ann,
      left_annotation = row_ann,
      row_split = row_function,
      column_split = col_meta$Tissue,
      column_gap = grid::unit(4, "mm"),
      row_gap = grid::unit(1.2, "mm"),
      cluster_rows = FALSE,
      cluster_row_slices = FALSE,
      cluster_columns = FALSE,
      cluster_column_slices = FALSE,
      row_names_side = "left",
      row_names_gp = grid::gpar(fontsize = 7.5),
      row_title = rep("", length(present_function_levels)),
      row_title_gp = grid::gpar(fontsize = 0),
      column_labels = as.character(col_meta$Timepoint),
      column_names_side = "top",
      column_names_gp = grid::gpar(fontsize = 7.5, fontface = "bold"),
      column_names_rot = 45,
      column_title = plot_tissues,
      column_title_gp = grid::gpar(fontsize = 11, fontface = "bold"),
      rect_gp = grid::gpar(col = "white", lwd = 0.6),
      width = grid::unit(ncol(mat_logfc) * cell_width_mm, "mm"),
      height = grid::unit(nrow(mat_logfc) * row_height_mm, "mm"),
      cell_fun = function(j, i, x, y, width, height, fill) {
        if (j %in% tissue_left_cols) {
          grid::grid.lines(
            x = grid::unit.c(x - width / 2, x - width / 2),
            y = grid::unit.c(y - height / 2, y + height / 2),
            gp = grid::gpar(col = "black", lwd = 1.1)
          )
        }
        if (j %in% sex_divider_cols) {
          grid::grid.lines(
            x = grid::unit.c(x + width / 2, x + width / 2),
            y = grid::unit.c(y - height / 2, y + height / 2),
            gp = grid::gpar(col = "black", lwd = 0.55)
          )
        }
        if (j %in% tissue_right_cols) {
          grid::grid.lines(
            x = grid::unit.c(x + width / 2, x + width / 2),
            y = grid::unit.c(y - height / 2, y + height / 2),
            gp = grid::gpar(col = "black", lwd = 1.1)
          )
        }
        if (stars[i, j] != "") {
          grid::grid.text(
            "*",
            x = x,
            y = y,
            gp = grid::gpar(fontsize = 10, fontface = "bold", col = "black")
          )
        }
      },
      heatmap_legend_param = list(
        title = "logFC",
        at = c(-max_abs, 0, max_abs),
        labels = c(paste0("-", max_abs), "0", as.character(max_abs))
      )
    )

    output_file <- file.path(
      output_dir, paste0(paste(plot_tissues, collapse = "_"),
                         "_metabolism_schema_metabolites_all_functions.png")
    )
    save_complex_heatmap(
      ht, output_file = output_file, width = width,
      height = max(4.8, 3.2 + nrow(mat_logfc) * row_height_mm / 25.4),
      output_format = "png", dpi = dpi
    )
    list(output_file = output_file, logFC = mat_logfc, p_value = mat_p)
  }

  figures <- list()
  if (scope %in% c("both", "heart")) figures$HEART <- render_summary("HEART", heart_width)
  if (scope %in% c("both", "cross_tissue")) figures$cross_tissue <- render_summary(tissues, combined_width)
  invisible(list(
    output_files = vapply(figures, `[[`, character(1), "output_file"),
    selected_rows = row_keep,
    plot_data = de_plot,
    matrices = lapply(figures, function(x) x[c("logFC", "p_value")])
  ))
}

#' Plot HEART and LIVER Triglyceride Abundance Trends
#'
#' @description Writes one vertical, two-panel PNG using all quantified TG
#' features (`feature_ID` starts with `TG(`), without MOFA or DE filtering.
#' Each feature is standardized within tissue and sex across SED and all four
#' training groups, using its mean and sample standard deviation. Constant or
#' wholly missing features do not contribute. Each animal's score is the median
#' of its available feature z-scores; curves show the group median, with the
#' 25th-75th percentiles across animals as ribbons. Both panels share a y-axis.
#' Zero is the feature standardization centre, rather than a SED fold change.
#' Ribbons describe animal variation, not confidence intervals. No tables or
#' additional figures are saved; all calculations use the supplied session data.
#'
#' @param norm_data_by_tissue Named list with HEART and LIVER normalized-data
#'   bundles; each must contain a numeric feature-by-sample `Metabolites` matrix
#'   with feature IDs as row names and phenotype BIDs as column names.
#' @param pheno_tbl Prepared phenotype table with bid, sex (female/male) and
#'   group (control or SED, 1w, 2w, 4w, 8w), normally the shared `PHENO` object.
#' @param output_dir Directory for `TG_heart_liver_all_features_zscore_vertical.png`.
#' @param width,height Figure dimensions in inches; defaults reproduce the
#'   original 3 by 6.2 inch supplementary panel.
#' @param dpi PNG resolution in dots per inch, default 600.
#' @return Invisibly, a list with `plot`, `output_file`, and the animal-level
#'   `sample_scores` and group `summary` used for the plot, retained in memory.
#' @md
plot_heart_liver_triglyceride_trends <- function(
    norm_data_by_tissue, pheno_tbl, output_dir,
    width = 3,
    height = 6.2,
    dpi = 600
) {
  tissues <- c(HEART = "Heart", LIVER = "Liver")
  timepoints <- c("SED", "1w", "2w", "4w", "8w")
  names(norm_data_by_tissue) <- toupper(names(norm_data_by_tissue))
  if (!all(names(tissues) %in% names(norm_data_by_tissue))) {
    stop("norm_data_by_tissue must contain HEART and LIVER.", call. = FALSE)
  }
  if (!all(c("bid", "sex", "group") %in% names(pheno_tbl))) {
    stop("pheno_tbl must contain bid, sex and group.", call. = FALSE)
  }

  # 1. Match phenotype BIDs once, retaining the five training groups and both sexes.
  sample_metadata <- tibble::as_tibble(pheno_tbl) |>
    dplyr::transmute(
      Sample = as.character(.data$bid), Sex = tolower(as.character(.data$sex)),
      group = dplyr::recode(as.character(.data$group), control = "SED")
    ) |>
    dplyr::filter(.data$Sex %in% c("female", "male"), .data$group %in% timepoints) |>
    dplyr::distinct()
  if (anyDuplicated(sample_metadata$Sample)) {
    stop("Phenotype BIDs must have one sex and training group each.", call. = FALSE)
  }

  # 2. Standardize every TG feature within tissue/sex, then take each animal's median.
  scores <- purrr::imap_dfr(tissues, function(tissue_label, tissue_code) {
    mat <- norm_data_by_tissue[[tissue_code]]$Metabolites
    if (is.null(mat) || is.null(rownames(mat)) || is.null(colnames(mat))) {
      stop("Missing named Metabolites matrix for ", tissue_code, ".", call. = FALSE)
    }
    mat <- as.matrix(mat[grepl("^TG\\(", rownames(mat)), , drop = FALSE])
    storage.mode(mat) <- "numeric"
    if (!nrow(mat)) stop("No TG features found in ", tissue_code, ".", call. = FALSE)
    as.data.frame(mat, check.names = FALSE) |>
      tibble::rownames_to_column("feature_ID") |>
      tidyr::pivot_longer(-feature_ID, names_to = "Sample", values_to = "normalized_value") |>
      dplyr::inner_join(sample_metadata, by = "Sample", relationship = "many-to-one") |>
      dplyr::group_by(.data$feature_ID, .data$Sex) |>
      dplyr::mutate(z_score = {
        feature_sd <- stats::sd(.data$normalized_value, na.rm = TRUE)
        if (is.na(feature_sd) || feature_sd == 0) NA_real_ else
          (.data$normalized_value - mean(.data$normalized_value, na.rm = TRUE)) / feature_sd
      }) |>
      dplyr::group_by(.data$Sample, .data$Sex, .data$group) |>
      dplyr::summarise(
        sample_median_z = stats::median(.data$z_score, na.rm = TRUE),
        n_features = dplyr::n_distinct(.data$feature_ID[is.finite(.data$z_score)]),
        .groups = "drop"
      ) |>
      dplyr::filter(is.finite(.data$sample_median_z)) |>
      dplyr::mutate(tissue = tissue_label)
  }) |>
    dplyr::mutate(
      Sex = factor(.data$Sex, levels = c("female", "male")),
      group = factor(.data$group, levels = timepoints),
      weeks_numeric = c(0, 1, 2, 4, 8)[match(.data$group, timepoints)],
      panel = factor(.data$tissue, levels = unname(tissues))
    )
  missing_tissues <- setdiff(unname(tissues), scores$tissue)
  if (length(missing_tissues)) {
    stop("No usable TG animal scores for: ", paste(missing_tissues, collapse = ", "), call. = FALSE)
  }

  # 3. Summarize animals, with IQR ribbons and the usable feature count per panel.
  summary <- scores |>
    dplyr::group_by(.data$tissue, .data$panel, .data$Sex, .data$group, .data$weeks_numeric) |>
    dplyr::summarise(
      median_z = stats::median(.data$sample_median_z),
      q25_z = stats::quantile(.data$sample_median_z, 0.25),
      q75_z = stats::quantile(.data$sample_median_z, 0.75),
      n_animals = dplyr::n_distinct(.data$Sample),
      min_features = min(.data$n_features), max_features = max(.data$n_features),
      .groups = "drop"
    )
  feature_counts <- scores |>
    dplyr::group_by(.data$panel) |>
    dplyr::summarise(
      min_features = min(.data$n_features), max_features = max(.data$n_features), .groups = "drop"
    ) |>
    dplyr::mutate(label = paste0(
      "n features = ",
      dplyr::if_else(.data$min_features == .data$max_features, as.character(.data$max_features),
                    paste0(.data$min_features, "-", .data$max_features))
    ))

  # 4. Keep the original two-panel layout, shared sex colours and PNG export helper.
  value_range <- range(c(summary$q25_z, summary$q75_z))
  y_limits <- c(floor(value_range[1] * 2) / 2 - 0.1,
                ceiling(value_range[2] * 2) / 2 + 0.25)
  sex_colors <- make_sex_colors()
  p <- ggplot2::ggplot() +
    ggplot2::geom_hline(yintercept = 0, color = "grey75", linewidth = 0.3, linetype = "dashed") +
    ggplot2::geom_ribbon(
      data = summary,
      ggplot2::aes(x = .data$weeks_numeric, ymin = .data$q25_z, ymax = .data$q75_z,
                   fill = .data$Sex, group = .data$Sex),
      alpha = 0.12, show.legend = FALSE
    ) +
    ggplot2::geom_line(
      data = summary,
      ggplot2::aes(x = .data$weeks_numeric, y = .data$median_z, color = .data$Sex, group = .data$Sex),
      linewidth = 0.8
    ) +
    ggplot2::geom_text(
      data = feature_counts, ggplot2::aes(x = Inf, y = Inf, label = .data$label),
      hjust = 1.05, vjust = 1.45, size = 3.3, color = "grey35"
    ) +
    ggplot2::facet_wrap(~panel, ncol = 1) +
    ggplot2::scale_x_continuous(breaks = c(0, 1, 2, 4, 8), labels = timepoints,
                               expand = ggplot2::expansion(mult = c(0.045, 0.045))) +
    ggplot2::scale_y_continuous(breaks = seq(floor(y_limits[1]), ceiling(y_limits[2]), by = 1)) +
    ggplot2::coord_cartesian(ylim = y_limits) +
    ggplot2::scale_color_manual(values = sex_colors, labels = c("Female", "Male"), name = NULL) +
    ggplot2::scale_fill_manual(values = sex_colors) +
    ggplot2::labs(x = "Training duration", y = "TG abundance (z-score)") +
    theme_timecourse_classic(base_size = 10, legend_position = "top", x_angle = 45) +
    ggplot2::theme(
      strip.background = ggplot2::element_rect(fill = "grey97", color = "grey80", linewidth = 0.3),
      strip.text = ggplot2::element_text(size = 8.5, face = "bold", margin = ggplot2::margin(6, 3, 6, 3)),
      legend.margin = ggplot2::margin(0, 0, 4, 0),
      panel.spacing = grid::unit(4, "mm"),
      plot.margin = ggplot2::margin(5, 6, 5, 5)
    )
  output_file <- file.path(output_dir, "TG_heart_liver_all_features_zscore_vertical.png")
  save_ggplot(
    p, output_file = output_file, width = width, height = height, dpi = dpi,
    device = function(filename, width, height, bg, res, ...) {
      grDevices::png(
        filename, width = width, height = height, units = "in", res = res, bg = bg,
        type = if (capabilities("cairo")) "cairo" else getOption("bitmapType"), ...
      )
    }
  )
  invisible(list(plot = p, output_file = output_file, sample_scores = scores, summary = summary))
}

#' Plot Curated Metabolic Gene/Protein Responses with Cardiac Disease Evidence
#'
#' @description Saves one PNG comparing exercise log2FC in HEART, SKMGN and
#' LIVER for the configured metabolic genes. Rows follow curated gene order,
#' with transcript before protein when both layers have saved CVD direction
#' evidence and mapped exercise measurements. Each cell shows the median log2FC
#' across mapped feature/annotation records; a star marks their minimum raw
#' p-value <= `p_cutoff`, rather than a new test of the gene-level median.
#' Missing measurements are grey; displayed log2FC is clipped to [-1, 1].
#'
#' @details The cardiac-disease strip collapses saved HEART evidence over all
#' disease, sex and factor contexts for each gene/layer: Opposed, Similar or
#' Mixed when both directions occur. It is shared across tissue columns and is
#' not a test of individual exercise cells. Gene labels, tissue/sex/week tracks,
#' colour scales, stars and PNG export reuse the generic heatmap helpers.
#' The complete legend is included in the PNG; no tables or separate legends
#' are written. Prepare shared evidence with `prepare_cvd_remodeling_inputs()`
#' before calling; the plotting helper does not run the CVD analysis.
#'
#' @param cvd_direction_tbl Shared HEART-CVD table containing human_gene_name,
#'   view_raw and direction_relation (Same as CVD or Opposite to CVD).
#' @param de_lists Named tissue list with Transcriptomic/Proteomic timewise DE
#'   tables containing feature_ID, sex, comparison_group, logFC and p_value.
#' @param feature_to_gene_tbl Annotation with feature_ID, Omic and
#'   human_gene_name; rat_gene_name and mapping_priority are optional.
#' @param output_dir Directory for the complete PNG.
#' @param gene_function_map Ordered named vector of human gene symbols and
#'   biological category labels, normally the curated biology configuration.
#' @param tissues Tissue codes in display order; default HEART, SKMGN, LIVER.
#' @param p_cutoff Inclusive raw feature p-value threshold for stars.
#' @param width Figure width in inches; height scales with the number of rows.
#' @param row_height_mm,cell_width_mm Heatmap cell dimensions in millimetres.
#' @param text_size Gene/column/legend font size in points.
#' @param dpi PNG resolution in dots per inch, default 600.
#' @return Invisibly, a list with the heatmap, row/column metadata, plot data,
#'   raw and clipped logFC matrices, p-value matrix and `output_file`.
#' @md
plot_metabolism_cardiac_disease_heatmap <- function(
    cvd_direction_tbl, de_lists, feature_to_gene_tbl, output_dir, gene_function_map,
    tissues = c("HEART", "SKMGN", "LIVER"),
    p_cutoff = 0.01,
    width = 4.9,
    row_height_mm = 3.5,
    cell_width_mm = 3.2,
    text_size = 7,
    dpi = 600
) {
  tissues <- unique(toupper(as.character(tissues)))
  names(de_lists) <- toupper(names(de_lists))
  missing_tissues <- setdiff(tissues, names(de_lists))
  if (!length(tissues) || length(missing_tissues)) {
    stop("de_lists must contain each requested tissue: ", paste(tissues, collapse = ", "), call. = FALSE)
  }
  if (!all(c("human_gene_name", "view_raw", "direction_relation") %in% names(cvd_direction_tbl))) {
    stop("CVD direction evidence requires human_gene_name, view_raw and direction_relation.", call. = FALSE)
  }
  gene_order <- toupper(names(gene_function_map))
  if (!length(gene_order) || anyNA(gene_order) || any(gene_order == "") ||
      anyDuplicated(gene_order) || anyNA(gene_function_map)) {
    stop("gene_function_map needs unique gene symbols and non-missing category labels.", call. = FALSE)
  }
  names(gene_function_map) <- gene_order
  available_views <- PARAM.CVD_ABUNDANCE_VIEWS
  view_to_feature_omic <- c(Transcriptomic = "transcriptomic", Proteomic = "proteomic")
  layer_labels <- c(Transcriptomic = "Transcript", Proteomic = "Protein")
  timepoints <- c("1w", "2w", "4w", "8w")
  sexes <- c("female", "male")
  color_limits <- c(-1, 0, 1)
  color_palette <- c("dodgerblue4", "white", "firebrick3")
  tissue_colors <- PARAM.TISSUE_COLORS
  sex_colors <- make_sex_colors(labels = c("Female", "Male"))
  timepoint_colors <- PARAM.TIMEPOINT_COLOR
  row_name_fontsize <- column_name_fontsize <- text_size
  star_fontsize <- text_size + 2

  # 1. Retain curated genes and collapse saved CVD contexts independently per layer.
  row_context <- tibble::as_tibble(cvd_direction_tbl) %>%
    dplyr::mutate(human_gene_name = toupper(as.character(.data$human_gene_name))) %>%
    dplyr::filter(
      .data$human_gene_name %in% gene_order, .data$view_raw %in% available_views,
      .data$direction_relation %in% names(PARAM.CVD_DIRECTION_COLORS)
    ) %>%
    dplyr::group_by(.data$human_gene_name, .data$view_raw) %>%
    dplyr::summarise(
      opposed = any(.data$direction_relation == "Opposite to CVD"),
      similar = any(.data$direction_relation == "Same as CVD"), .groups = "drop"
    ) %>%
    dplyr::mutate(
      cvd_pattern = dplyr::case_when(.data$opposed & .data$similar ~ "Mixed",
                                    .data$opposed ~ "Opposed", TRUE ~ "Similar"),
      row_id = paste(.data$human_gene_name, .data$view_raw, sep = "__")
    )
  if (!nrow(row_context)) stop("No CVD direction evidence for the curated gene/layers.", call. = FALSE)

  # 2. Map annotation records to genes, then aggregate exercise DE within each cell.
  feature_map <- feature_to_gene_tbl %>%
    tibble::as_tibble() %>%
    dplyr::mutate(
      feature_ID = as.character(.data$feature_ID),
      Omic = as.character(.data$Omic),
      human_gene_name = toupper(as.character(.data$human_gene_name)),
      rat_gene_name = if ("rat_gene_name" %in% names(.)) as.character(.data$rat_gene_name) else NA_character_,
      mapping_priority = if ("mapping_priority" %in% names(.)) suppressWarnings(as.numeric(.data$mapping_priority)) else Inf
    ) %>%
    dplyr::filter(
      .data$human_gene_name %in% row_context$human_gene_name,
      .data$Omic %in% unname(view_to_feature_omic[available_views])
    ) %>%
    dplyr::mutate(
      view_raw = names(view_to_feature_omic)[match(.data$Omic, unname(view_to_feature_omic))]
    ) %>%
    dplyr::filter(.data$view_raw %in% available_views) %>%
    dplyr::select(
      "feature_ID", "Omic", "view_raw", "human_gene_name", "rat_gene_name",
      "mapping_priority"
    ) %>%
    dplyr::distinct()

  if (nrow(feature_map) == 0) {
    stop("No feature-to-gene mappings found for the CVD direction genes.", call. = FALSE)
  }

  de_long <- purrr::imap_dfr(de_lists[tissues], function(current_de_list, tissue_name) {
    purrr::map_dfr(available_views, function(view_i) {
      if (!view_i %in% names(current_de_list) ||
          !is.list(current_de_list[[view_i]]) ||
          !"timewise" %in% names(current_de_list[[view_i]])) {
        return(tibble::tibble())
      }

      feature_ids <- feature_map$feature_ID[feature_map$view_raw == view_i]
      current_de_list[[view_i]]$timewise %>%
        dplyr::filter(
          as.character(.data$feature_ID) %in% feature_ids,
          as.character(.data$comparison_group) %in% timepoints,
          tolower(as.character(.data$sex)) %in% sexes
        ) %>%
        dplyr::transmute(
          tissue = tissue_name,
          view_raw = view_i,
          feature_ID = as.character(.data$feature_ID),
          sex = tolower(as.character(.data$sex)),
          comparison_group = as.character(.data$comparison_group),
          logFC = as.numeric(.data$logFC),
          p_value = as.numeric(.data$p_value)
        )
    })
  })

  if (nrow(de_long) == 0) {
    stop("No timewise DE rows found for mapped CVD direction genes.", call. = FALSE)
  }

  de_gene_long <- de_long %>%
    dplyr::inner_join(feature_map, by = c("feature_ID", "view_raw"), relationship = "many-to-many") %>%
    dplyr::mutate(
      row_id = paste(.data$human_gene_name, .data$view_raw, sep = "__"),
      col_id = paste(.data$tissue, .data$sex, .data$comparison_group, sep = "___")
    ) %>%
    dplyr::filter(.data$row_id %in% row_context$row_id) %>%
    dplyr::group_by(.data$row_id, .data$col_id) %>%
    dplyr::summarise(
      logFC = stats::median(.data$logFC, na.rm = TRUE),
      p_value = if (all(is.na(.data$p_value))) NA_real_ else min(.data$p_value, na.rm = TRUE),
      n_features = dplyr::n_distinct(.data$feature_ID), .groups = "drop"
    ) %>%
    dplyr::mutate(logFC = dplyr::if_else(is.nan(.data$logFC), NA_real_, .data$logFC))

  # 3. Keep measured gene/layers in curated order and align every tissue/sex/week cell.
  row_meta <- row_context %>%
    dplyr::semi_join(de_gene_long, by = "row_id") %>%
    dplyr::mutate(
      cvd_pattern = factor(.data$cvd_pattern, levels = c("Opposed", "Mixed", "Similar")),
      view_raw = factor(.data$view_raw, levels = available_views),
      layer_label = factor(unname(layer_labels[as.character(.data$view_raw)]), levels = unname(layer_labels[available_views])),
      function_category = factor(unname(gene_function_map[.data$human_gene_name]), levels = unique(unname(gene_function_map))),
      gene_order_index = match(.data$human_gene_name, gene_order)
    ) %>%
    dplyr::arrange(.data$gene_order_index, .data$human_gene_name, .data$view_raw) %>%
    dplyr::group_by(.data$human_gene_name) %>%
    dplyr::mutate(row_label = dplyr::if_else(dplyr::row_number() == 1, .data$human_gene_name, "")) %>%
    dplyr::ungroup()
  if (!nrow(row_meta)) stop("No exercise DE measurements for the curated CVD gene/layers.", call. = FALSE)
  col_meta <- make_tissue_sex_timepoint_col_meta(tissues, sexes, timepoints)
  complete_plot_df <- tidyr::expand_grid(row_id = row_meta$row_id, col_id = col_meta$col_id) %>%
    dplyr::left_join(de_gene_long, by = c("row_id", "col_id")) %>%
    dplyr::left_join(dplyr::select(row_meta, "row_id", "human_gene_name", "view_raw", "layer_label", "cvd_pattern"), by = "row_id") %>%
    dplyr::left_join(dplyr::select(col_meta, "col_id", "tissue", "sex", "comparison_group"), by = "col_id")
  mat_logfc_raw <- matrix(complete_plot_df$logFC, nrow = nrow(row_meta), byrow = TRUE)
  mat_p <- matrix(complete_plot_df$p_value, nrow = nrow(row_meta), byrow = TRUE)
  mat_logfc <- clip_matrix_values(mat_logfc_raw, color_limits)

  mat_stars <- make_star_matrix(mat_p, p_cutoff = p_cutoff)

  rownames(mat_logfc) <- row_meta$row_label
  rownames(mat_logfc_raw) <- row_meta$row_label
  rownames(mat_p) <- row_meta$row_label
  rownames(mat_stars) <- row_meta$row_label
  colnames(mat_logfc) <- as.character(col_meta$Timepoint)
  colnames(mat_logfc_raw) <- as.character(col_meta$Timepoint)
  colnames(mat_p) <- as.character(col_meta$Timepoint)
  colnames(mat_stars) <- as.character(col_meta$Timepoint)

  pattern_colors <- PARAM.METABOLISM_CVD_PATTERN_COLORS
  row_function <- droplevels(row_meta$function_category)
  function_levels <- levels(row_function)
  function_colors <- align_named_palette(
    PARAM.METABOLISM_CVD_FUNCTION_COLORS, function_levels, "metabolic CVD function colours"
  )
  # 4. Reuse shared annotations, centred gene labels and the original complete legend.
  layer_color_values <- PARAM.OMIC_COLOR[unname(PARAM.OMIC_NAME[available_views])]
  names(layer_color_values) <- unname(layer_labels[available_views])
  layer_color_values <- layer_color_values[!is.na(names(layer_color_values))]

  top_ann <- make_tissue_sex_timepoint_annotation(
    col_meta = col_meta,
    tissue_colors = tissue_colors,
    sex_colors = sex_colors,
    timepoint_colors = timepoint_colors,
    show_annotation_name = FALSE,
    show_legend = FALSE
  )

  gene_labels <- make_timewise_gene_labels(
    row_meta$human_gene_name, text_size = row_name_fontsize
  )
  row_ann <- ComplexHeatmap::rowAnnotation(
    Gene = gene_labels$annotation,
    Function = row_function,
    `Cardiac disease` = row_meta$cvd_pattern,
    Layer = row_meta$layer_label,
    col = list(
      Function = function_colors[function_levels],
      `Cardiac disease` = pattern_colors[levels(row_meta$cvd_pattern)],
      Layer = layer_color_values[levels(row_meta$layer_label)]
    ),
    show_annotation_name = FALSE,
    show_legend = FALSE,
    simple_anno_size = grid::unit(3, "mm")
  )

  height <- 2.8 + (nrow(row_meta) * row_height_mm +
      max(0, length(unique(row_meta$human_gene_name)) - 1) * 0.8 +
      max(0, length(function_levels) - 1) * 1.4) / 25.4

  split_levels <- levels(col_meta$Tissue)
  gene_functions <- as.character(row_function[!duplicated(row_meta$human_gene_name)])
  gene_gaps <- rep(0.8, max(1, length(gene_functions) - 1))
  if (length(gene_functions) > 1) {
    gene_gaps[gene_functions[-1] != gene_functions[-length(gene_functions)]] <- 2.2
  }
  ht <- ComplexHeatmap::Heatmap(
    mat_logfc,
    name = "log2FC",
    col = make_logfc_color_fun(color_limits, color_palette),
    na_col = "grey95",
    left_annotation = row_ann,
    top_annotation = top_ann,
    row_split = gene_labels$row_split,
    row_gap = grid::unit(gene_gaps, "mm"),
    row_title = NULL,
    column_split = col_meta$Tissue,
    column_gap = grid::unit(rep(4, max(length(split_levels) - 1, 0)), "mm"),
    cluster_rows = FALSE,
    cluster_row_slices = FALSE,
    cluster_columns = FALSE,
    cluster_column_slices = FALSE,
    show_row_names = FALSE,
    row_names_side = "left",
    row_names_gp = grid::gpar(fontsize = row_name_fontsize, fontface = "italic"),
    show_column_names = TRUE,
    show_heatmap_legend = FALSE,
    column_names_rot = 90,
    column_labels = as.character(col_meta$Timepoint),
    column_names_gp = grid::gpar(fontsize = column_name_fontsize),
    column_title = tissues,
    column_title_gp = grid::gpar(fontsize = column_name_fontsize + 2, fontface = "bold"),
    rect_gp = grid::gpar(col = "grey90", lwd = 0.25),
    width = grid::unit(ncol(mat_logfc) * cell_width_mm, "mm"),
    height = grid::unit(nrow(mat_logfc) * row_height_mm, "mm"),
    heatmap_legend_param = list(
      at = color_limits,
      labels = as.character(color_limits)
    ),
    layer_fun = function(j, i, x, y, width, height, fill) {
      star_idx <- mat_stars[cbind(i, j)] != ""
      if (any(star_idx)) {
        grid::grid.text(
          mat_stars[cbind(i, j)][star_idx],
          x[star_idx],
          y[star_idx] - height[star_idx] * 0.08,
          gp = grid::gpar(fontsize = star_fontsize, fontface = "bold", col = "black")
        )
      }
      sex_line_idx <- col_meta$sex[j] == sexes[[1]] &
        col_meta$comparison_group[j] == timepoints[[length(timepoints)]]
      if (any(sex_line_idx)) {
        grid::grid.segments(
          x0 = x[sex_line_idx] + width[sex_line_idx] * 0.5,
          x1 = x[sex_line_idx] + width[sex_line_idx] * 0.5,
          y0 = y[sex_line_idx] - height[sex_line_idx] * 0.5,
          y1 = y[sex_line_idx] + height[sex_line_idx] * 0.5,
          gp = grid::gpar(col = "black", lwd = 0.5)
        )
      }
    }
  )

  legend_text <- grid::gpar(fontsize = row_name_fontsize)
  legend_title <- grid::gpar(fontsize = row_name_fontsize, fontface = "bold")
  discrete_legend <- function(title, colors, nrow = 1, labels = names(colors)) {
    ComplexHeatmap::Legend(
      title = title, labels = labels, legend_gp = grid::gpar(fill = unname(colors)),
      nrow = nrow, title_gp = legend_title, labels_gp = legend_text,
      grid_height = grid::unit(3, "mm"), grid_width = grid::unit(3, "mm")
    )
  }
  global_legend <- ComplexHeatmap::packLegend(
    discrete_legend("Function", function_colors[function_levels], nrow = length(function_levels)),
    discrete_legend("Cardiac disease", pattern_colors[levels(droplevels(row_meta$cvd_pattern))]),
    discrete_legend("Tissue", tissue_colors[tissues]),
    discrete_legend("Layer", layer_color_values[levels(droplevels(row_meta$layer_label))]),
    discrete_legend("Sex", sex_colors),
    discrete_legend("Week", timepoint_colors[timepoints]),
    ComplexHeatmap::Legend(
      title = "log2FC", col_fun = make_logfc_color_fun(color_limits, color_palette),
      at = color_limits, direction = "horizontal", legend_width = grid::unit(30, "mm"),
      title_gp = legend_title, labels_gp = legend_text
    ),
    ComplexHeatmap::Legend(
      title = "Significance", labels = paste0("p <= ", p_cutoff), type = "points", pch = "*",
      legend_gp = grid::gpar(col = "black", fontsize = star_fontsize),
      title_gp = legend_title, labels_gp = legend_text
    ),
    direction = "horizontal", max_width = grid::unit(width * 25.4 - 10, "mm"),
    gap = grid::unit(4, "mm")
  )

  # 5. Write only the complete PNG; retain numerical inputs in memory for inspection.
  output_file <- file.path(
    output_dir, paste0(paste(tissues, collapse = "_"), "_CVD_direction_genes_all_timepoints.png")
  )
  save_complex_heatmap(
    ht, output_file = output_file, width = width, height = height,
    output_format = "png", dpi = dpi, after_draw = gene_labels$after_draw,
    draw_args = list(
      heatmap_legend_side = "bottom", annotation_legend_side = "bottom",
      annotation_legend_list = list(global_legend), merge_legends = TRUE
    )
  )
  invisible(list(
    heatmap = ht, row_metadata = row_meta, column_metadata = col_meta,
    plot_data = complete_plot_df, logfc_raw_matrix = mat_logfc_raw,
    logfc_matrix = mat_logfc, pvalue_matrix = mat_p, output_file = output_file
  ))
}
