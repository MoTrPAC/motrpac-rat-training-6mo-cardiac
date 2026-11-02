# Cardiac Genetics
# Reusable calculations and plotting; display selections are supplied by analysis callers.

#' Plot Gene Transcript Protein Profiles
#'
#' This helper extracts transcriptomic and proteomic normalized values for one
#' or more genes, summarizes replicate samples over training time, and writes one
#' combined boxplot/line plot per gene. If multiple features map to the same gene
#' and layer, the function keeps the best mapping-priority tier and collapses the
#' selected features per sample with the median.
#'
#' @param gene_names Character vector of rat or human gene symbols to plot.
#' @param list_norm_data Named list of normalized omic matrices.
#' @param feature_to_gene Feature annotation table containing `feature_ID`,
#'   `Omic`, and at least one of `human_gene_name` or `rat_gene_name`.
#' @param metadata Sample metadata table containing sample, sex, and timepoint
#'   columns. If `NULL`, the function looks for `metadata` or `PHENO` in the
#'   calling environment.
#' @param view_names Omic layers to extract from `list_norm_data`.
#' @param view_to_feature_omic Named vector mapping `view_names` to
#'   `feature_to_gene$Omic` values.
#' @param layer_labels Display labels for the omic layers.
#' @param layer_linetypes Named vector of linetypes for `layer_labels`.
#' @param timepoint_order Ordered timepoints to show on the x axis.
#' @param timepoint_map Named vector used to recode metadata timepoint labels.
#' @param timepoint_values Named numeric vector used for proportional x-axis
#'   spacing. The default places SED at 0 and training groups at 1, 2, 4, and 8
#'   weeks.
#' @param sample_col,sex_col,timepoint_col Column names in `metadata`.
#' @param sex_order Ordered sex values after lower-casing.
#' @param sex_labels Display labels for `sex_order`.
#' @param female_color,male_color Sex colors.
#' @param scale_features Z-score each feature before collapsing across features
#'   so RNA and protein can share one y axis.
#' @param save_outputs Logical. Save PNG files when `TRUE`.
#'
#' @return A named list containing plots, sample data, summary data, selected
#'   features, output files, and any requested genes that could not be mapped.
plot_gene_transcript_protein_profiles <- function(gene_names,
                                                  list_norm_data,
                                                  feature_to_gene,
                                                  metadata = NULL,
                                                  output_dir,
                                                  view_names = c("Transcriptomic", "Proteomic"),
                                                  view_to_feature_omic = c(
                                                    Transcriptomic = "transcriptomic",
                                                    Proteomic = "proteomic"
                                                  ),
                                                  layer_labels = c(
                                                    Transcriptomic = "RNA",
                                                    Proteomic = "Protein"
                                                  ),
                                                  layer_linetypes = c(RNA = "dashed", Protein = "solid"),
                                                  timepoint_order = c("SED", "1w", "2w", "4w", "8w"),
                                                  timepoint_map = c(
                                                    "0" = "SED",
                                                    "1" = "1w",
                                                    "2" = "2w",
                                                    "4" = "4w",
                                                    "8" = "8w",
                                                    control = "SED",
                                                    Control = "SED",
                                                    sed = "SED"
                                                  ),
                                                  timepoint_values = c(SED = 0, "1w" = 1, "2w" = 2, "4w" = 4, "8w" = 8),
                                                  sample_col = "Sample",
                                                  sex_col = "Sex",
                                                  timepoint_col = "group",
                                                  sex_order = c("female", "male"),
                                                  sex_labels = c(female = "Female", male = "Male"),
                                                  female_color = "#D957B3",
                                                  male_color = "#2166A5",
                                                  scale_features = TRUE,
                                                  save_outputs = TRUE,
                                                  width = 6,
                                                  height = 3.8,
                                                  dpi = 600,
                                                  point_size = 1.15,
                                                  point_alpha = 0.62,
                                                  line_width = 0.85,
                                                  box_width = 0.46) {
  if (length(gene_names) == 0) {
    stop("Provide at least one gene name.", call. = FALSE)
  }
  if (!all(timepoint_order %in% names(timepoint_values))) {
    stop("timepoint_values must be named for every entry in timepoint_order.", call. = FALSE)
  }
  if (save_outputs && (missing(output_dir) || is.null(output_dir))) {
    stop("Provide `output_dir` when `save_outputs = TRUE`.", call. = FALSE)
  }
  if (save_outputs) {
    dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
  }

  if (is.null(metadata)) {
    caller_env <- parent.frame()
    if (exists("metadata", envir = caller_env, inherits = TRUE) &&
        inherits(get("metadata", envir = caller_env, inherits = TRUE), "data.frame")) {
      metadata <- get("metadata", envir = caller_env, inherits = TRUE)
    } else if (exists("PHENO", envir = caller_env, inherits = TRUE) &&
               inherits(get("PHENO", envir = caller_env, inherits = TRUE), "data.frame")) {
      pheno_tbl <- get("PHENO", envir = caller_env, inherits = TRUE)
      metadata <- pheno_tbl
      sample_col <- "bid"
      sex_col <- "sex"
      timepoint_col <- "group"
    } else {
      stop("Provide metadata, or make an object named metadata or PHENO available.", call. = FALSE)
    }
  }

  missing_meta_cols <- setdiff(c(sample_col, sex_col, timepoint_col), colnames(metadata))
  if (length(missing_meta_cols) > 0) {
    stop("metadata is missing required column(s): ", paste(missing_meta_cols, collapse = ", "), call. = FALSE)
  }

  feature_tbl <- feature_to_gene
  for (col_i in c("rat_gene_name", "human_gene_name", "mapping_priority")) {
    if (!col_i %in% colnames(feature_tbl)) {
      feature_tbl[[col_i]] <- NA
    }
  }
  missing_feature_cols <- setdiff(c("feature_ID", "Omic"), colnames(feature_tbl))
  if (length(missing_feature_cols) > 0) {
    stop("feature_to_gene is missing required column(s): ", paste(missing_feature_cols, collapse = ", "), call. = FALSE)
  }

  available_views <- intersect(view_names, names(view_to_feature_omic))
  available_views <- intersect(available_views, names(layer_labels))
  available_views <- intersect(available_views, names(list_norm_data))
  if (length(available_views) == 0) {
    stop("None of the requested views are available in list_norm_data.", call. = FALSE)
  }

  clean_gene_tbl <- tibble::tibble(input_gene = as.character(gene_names)) |>
    dplyr::mutate(
      input_gene = stringr::str_squish(.data$input_gene),
      gene_key = toupper(.data$input_gene)
    ) |>
    dplyr::filter(!is.na(.data$gene_key), .data$gene_key != "") |>
    dplyr::distinct(.data$gene_key, .keep_all = TRUE)

  if (nrow(clean_gene_tbl) == 0) {
    stop("No non-empty gene names were provided.", call. = FALSE)
  }

  feature_map_all <- feature_tbl |>
    dplyr::mutate(
      feature_ID = as.character(.data$feature_ID),
      Omic = as.character(.data$Omic),
      human_gene_name = as.character(.data$human_gene_name),
      rat_gene_name = as.character(.data$rat_gene_name),
      human_gene_key = toupper(.data$human_gene_name),
      rat_gene_key = toupper(.data$rat_gene_name),
      mapping_priority = suppressWarnings(as.numeric(.data$mapping_priority)),
      mapping_priority = dplyr::if_else(
        is.na(.data$mapping_priority),
        Inf,
        .data$mapping_priority
      )
    ) |>
    dplyr::filter(
      .data$Omic %in% unname(view_to_feature_omic[available_views]),
      .data$human_gene_key %in% clean_gene_tbl$gene_key |
        .data$rat_gene_key %in% clean_gene_tbl$gene_key
    ) |>
    dplyr::mutate(
      gene_key = dplyr::case_when(
        .data$human_gene_key %in% clean_gene_tbl$gene_key ~ .data$human_gene_key,
        .data$rat_gene_key %in% clean_gene_tbl$gene_key ~ .data$rat_gene_key,
        TRUE ~ NA_character_
      )
    ) |>
    dplyr::left_join(clean_gene_tbl, by = "gene_key") |>
    dplyr::select(
      "input_gene", "gene_key", "feature_ID", "Omic", "human_gene_name", "rat_gene_name",
      "mapping_priority"
    ) |>
    dplyr::distinct()

  selected_features <- purrr::map_dfr(
    available_views,
    function(view_i) {
      feature_omic_i <- unname(view_to_feature_omic[view_i])
      present_features_i <- rownames(list_norm_data[[view_i]])

      feature_map_all |>
        dplyr::filter(
          .data$Omic == feature_omic_i,
          .data$feature_ID %in% present_features_i
        ) |>
        dplyr::mutate(
          view_raw = view_i,
          layer_label = unname(layer_labels[view_i])
        )
    }
  ) |>
    dplyr::group_by(.data$input_gene, .data$gene_key, .data$view_raw) |>
    dplyr::filter(.data$mapping_priority == min(.data$mapping_priority, na.rm = TRUE)) |>
    dplyr::ungroup() |>
    dplyr::distinct()

  if (nrow(selected_features) == 0) {
    stop("No requested genes were found in the normalized transcript/protein matrices.", call. = FALSE)
  }

  missing_genes <- setdiff(clean_gene_tbl$input_gene, unique(selected_features$input_gene))
  if (length(missing_genes) > 0) {
    warning(
      "No transcript/protein feature was found for gene(s): ",
      paste(missing_genes, collapse = ", "),
      call. = FALSE
    )
  }

  meta_tbl <- metadata |>
    tibble::as_tibble() |>
    dplyr::transmute(
      Sample = as.character(.data[[sample_col]]),
      sex = tolower(as.character(.data[[sex_col]])),
      timepoint = as.character(.data[[timepoint_col]])
    ) |>
    dplyr::mutate(
      timepoint = dplyr::recode(
        .data$timepoint,
        !!!as.list(timepoint_map),
        .default = .data$timepoint
      )
    ) |>
    dplyr::filter(
      .data$sex %in% sex_order,
      .data$timepoint %in% timepoint_order
    ) |>
    dplyr::distinct(.data$Sample, .keep_all = TRUE)


  feature_groups <- selected_features |>
    dplyr::distinct(.data$input_gene, .data$gene_key, .data$view_raw, .data$layer_label)

  sample_data <- purrr::map_dfr(
    seq_len(nrow(feature_groups)),
    function(i) {
      group_i <- feature_groups[i, , drop = FALSE]

      features_i <- selected_features |>
        dplyr::filter(
          .data$input_gene == group_i$input_gene,
          .data$view_raw == group_i$view_raw
        ) |>
        dplyr::pull(.data$feature_ID) |>
        unique()

      mat_i <- list_norm_data[[group_i$view_raw]][features_i, , drop = FALSE]
      mat_i <- as.matrix(mat_i)
      storage.mode(mat_i) <- "numeric"

      if (scale_features) {
        mat_i <- t(apply(mat_i, 1, zscore_feature_vector))
        colnames(mat_i) <- colnames(list_norm_data[[group_i$view_raw]])
      }

      sample_values <- apply(mat_i, 2, numeric_median, finite_only = TRUE)

      tibble::tibble(
        input_gene = group_i$input_gene,
        gene_key = group_i$gene_key,
        view_raw = group_i$view_raw,
        layer_label = group_i$layer_label,
        Sample = names(sample_values),
        normalized_value = as.numeric(sample_values),
        n_features = length(features_i)
      )
    }
  ) |>
    dplyr::inner_join(meta_tbl, by = "Sample") |>
    dplyr::filter(is.finite(.data$normalized_value)) |>
    dplyr::mutate(
      layer_label = factor(.data$layer_label, levels = unname(layer_labels[available_views])),
      sex = factor(.data$sex, levels = sex_order),
      Sex = factor(unname(sex_labels[as.character(.data$sex)]), levels = unname(sex_labels[sex_order])),
      timepoint = factor(.data$timepoint, levels = timepoint_order),
      timepoint_week = unname(timepoint_values[as.character(.data$timepoint)])
    )

  if (nrow(sample_data) == 0) {
    stop("No samples remained after joining normalized values to metadata.", call. = FALSE)
  }

  summary_data <- sample_data |>
    dplyr::group_by(.data$input_gene, .data$gene_key, .data$view_raw, .data$layer_label, .data$sex, .data$Sex, .data$timepoint) |>
    dplyr::summarise(
      n = dplyr::n(),
      mean_value = mean(.data$normalized_value, na.rm = TRUE),
      median_value = stats::median(.data$normalized_value, na.rm = TRUE),
      sem_value = sem(as.numeric(.data$normalized_value)),
      n_features = dplyr::first(.data$n_features),
      .groups = "drop"
    ) |>
    dplyr::mutate(timepoint_week = unname(timepoint_values[as.character(.data$timepoint)]))

  sex_colors <- c(
    Female = female_color,
    Male = male_color
  )
  sex_colors <- sex_colors[intersect(names(sex_colors), levels(sample_data$Sex))]
  y_label <- if (scale_features) {
    "Normalized abundance (feature z-score)"
  } else {
    "Normalized abundance"
  }
  layer_linetypes <- layer_linetypes[levels(sample_data$layer_label)]
  layer_offsets <- stats::setNames(
    seq(
      from = -0.12,
      to = 0.12,
      length.out = length(levels(sample_data$layer_label))
    ),
    levels(sample_data$layer_label)
  )
  x_breaks <- unname(timepoint_values[timepoint_order])
  x_labels <- timepoint_order

  make_plot <- function(gene_i) {
    plot_sample_data <- sample_data |>
      dplyr::filter(.data$input_gene == gene_i) |>
      dplyr::mutate(x_layer = .data$timepoint_week + unname(layer_offsets[as.character(.data$layer_label)]))
    plot_summary_data <- summary_data |>
      dplyr::filter(.data$input_gene == gene_i) |>
      dplyr::mutate(x_layer = .data$timepoint_week + unname(layer_offsets[as.character(.data$layer_label)]))

    ggplot2::ggplot(
      plot_sample_data,
      ggplot2::aes(
        x = .data$x_layer,
        y = .data$normalized_value,
        color = .data$Sex,
        fill = .data$Sex
      )
    ) +
      ggplot2::geom_hline(yintercept = 0, color = "grey88", linewidth = 0.35) +
      ggplot2::geom_boxplot(
        ggplot2::aes(
          group = interaction(.data$timepoint, .data$layer_label),
          linetype = .data$layer_label
        ),
        width = min(box_width, 0.28),
        outlier.shape = NA,
        alpha = 0.25,
        linewidth = 0.35,
        na.rm = TRUE
      ) +
      ggplot2::geom_point(
        ggplot2::aes(group = .data$layer_label),
        position = ggplot2::position_jitter(width = 0.035, height = 0),
        size = point_size,
        alpha = point_alpha,
        stroke = 0,
        na.rm = TRUE
      ) +
      ggplot2::geom_errorbar(
        data = plot_summary_data,
        ggplot2::aes(
          x = .data$x_layer,
          y = .data$mean_value,
          ymin = .data$mean_value - .data$sem_value,
          ymax = .data$mean_value + .data$sem_value,
          group = .data$layer_label,
          linetype = .data$layer_label
        ),
        width = 0.08,
        linewidth = 0.35,
        na.rm = TRUE
      ) +
      ggplot2::geom_line(
        data = plot_summary_data,
        ggplot2::aes(
          x = .data$x_layer,
          y = .data$mean_value,
          group = .data$layer_label,
          linetype = .data$layer_label
        ),
        linewidth = line_width,
        na.rm = TRUE
      ) +
      ggplot2::geom_point(
        data = plot_summary_data,
        ggplot2::aes(
          x = .data$x_layer,
          y = .data$mean_value,
          group = .data$layer_label,
          shape = .data$layer_label
        ),
        size = 2.3,
        stroke = 0.65,
        fill = "white",
        na.rm = TRUE
      ) +
      ggplot2::facet_wrap(ggplot2::vars(.data$Sex), nrow = 1) +
      ggplot2::scale_color_manual(values = sex_colors, drop = FALSE) +
      ggplot2::scale_fill_manual(values = sex_colors, drop = FALSE) +
      ggplot2::scale_linetype_manual(values = layer_linetypes, name = "Molecular layer", drop = FALSE) +
      ggplot2::scale_shape_manual(values = c(RNA = 21, Protein = 24), name = "Molecular layer", drop = FALSE) +
      ggplot2::scale_x_continuous(
        breaks = x_breaks,
        labels = x_labels,
        limits = range(x_breaks) + c(-0.45, 0.45),
        expand = ggplot2::expansion(mult = c(0.02, 0.04))
      ) +
      ggplot2::labs(
        x = NULL,
        y = y_label,
        color = NULL,
        fill = NULL,
        title = gene_i
      ) +
      ggplot2::theme_classic(base_size = 9.5) +
      ggplot2::theme(
        legend.position = "top",
        legend.key.size = grid::unit(0.32, "cm"),
        plot.title = ggplot2::element_text(face = "bold", hjust = 0.5, size = 12),
        axis.text.x = ggplot2::element_text(angle = 45, hjust = 1, color = "grey25"),
        axis.text.y = ggplot2::element_text(color = "grey25"),
        axis.title.y = ggplot2::element_text(size = 9, margin = ggplot2::margin(r = 6)),
        strip.background = ggplot2::element_rect(fill = "grey92", color = NA),
        strip.text = ggplot2::element_text(face = "bold", size = 9),
        panel.grid.major.y = ggplot2::element_line(color = "grey92", linewidth = 0.25),
        plot.margin = ggplot2::margin(4, 6, 4, 4)
      )
  }

  plotted_genes <- unique(sample_data$input_gene)
  plots <- stats::setNames(
    lapply(plotted_genes, make_plot),
    plotted_genes
  )

  output_files <- stats::setNames(rep(NA_character_, length(plots)), names(plots))
  if (save_outputs) {
    for (gene_i in names(plots)) {
      safe_gene <- gene_i |>
        stringr::str_replace_all("[^A-Za-z0-9._-]+", "_") |>
        stringr::str_replace_all("^_+|_+$", "")
      output_files[gene_i] <- file.path(output_dir, paste0(safe_gene, ".png"))
      ggplot2::ggsave(
        filename = output_files[gene_i],
        plot = plots[[gene_i]],
        width = width,
        height = height,
        units = "in",
        dpi = dpi
      )
    }
  }

  list(
    plots = plots,
    sample_data = sample_data,
    summary_data = summary_data,
    selected_features = selected_features,
    output_files = output_files,
    missing_genes = missing_genes
  )
}

#' Download And Prepare Gene2pheno Dataset
#'
#' This helper owns the clinical Gene2Phenotype (G2P) cardiac-panel dataset
#' preparation used downstream for clinical-gene comparisons. It downloads the
#' official panel, normalizes column names, creates manuscript-level mechanism,
#' allelic, confidence, consequence, and dosage groups, and saves both source
#' and cleaned tables.
#'
#' @param g2p_url Official Gene2Phenotype panel download URL.
#' @param save_outputs Logical. Write output tables when `TRUE`.
#' @param raw_file,normalized_file,annotated_file,clean_file,summary_file,rules_file
#'   Output file names.
#'
#' @return A named list containing raw, normalized, annotated, clean, summary,
#'   cleaning-rule, and output-file tables.
download_and_prepare_gene2pheno_dataset <- function(g2p_url = "https://www.ebi.ac.uk/gene2phenotype/api/panel/Cardiac/download/",
                                                    output_dir = file.path(
                                                      "..", "02.Results", "03.Cardiac_comparisons",
                                                      "02.Inherited_disease",
                                                      "01.Reference_data"
                                                    ),
                                                    save_outputs = TRUE,
                                                    raw_file = "gene2pheno_cardiac_raw.tsv",
                                                    normalized_file = "gene2pheno_cardiac_normalized.tsv",
                                                    annotated_file = "gene2pheno_cardiac_mechanism_annotated.tsv",
                                                    clean_file = "gene2pheno_cardiac_clean.tsv",
                                                    summary_file = "gene2pheno_cardiac_dataset_summary.tsv",
                                                    rules_file = "gene2pheno_cardiac_cleaning_rules.tsv") {

  if (save_outputs) {
    dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
  }

  clean_colnames <- function(x) {
    x |>
      stringr::str_to_lower() |>
      stringr::str_replace_all("[^a-z0-9]+", "_") |>
      stringr::str_replace_all("^_|_$", "")
  }

  clean_empty <- function(x) {
    x <- as.character(x)
    x <- stringr::str_squish(x)
    dplyr::na_if(x, "")
  }


  required_cols <- c(
    "gene_symbol", "disease_name", "allelic_requirement", "confidence", "variant_consequence",
    "variant_types", "molecular_mechanism", "molecular_mechanism_support",
    "molecular_mechanism_categorisation", "molecular_mechanism_evidence", "phenotypes",
    "publications", "comments",
    "date_of_last_review"
  )

  gene2pheno_raw <- readr::read_csv(
    g2p_url,
    show_col_types = FALSE,
    progress = FALSE
  ) |>
    as.data.frame()

  gene2pheno_normalized <- gene2pheno_raw |>
    dplyr::rename_with(clean_colnames)

  if (!"gene_symbol" %in% colnames(gene2pheno_normalized)) {
    stop("Gene2Phenotype table is missing `gene_symbol` after column normalization.", call. = FALSE)
  }

  gene2pheno_normalized <- gene2pheno_normalized |>
    add_missing_columns(required_cols, fill = NA_character_)

  gene2pheno_annotated <- gene2pheno_normalized |>
    dplyr::mutate(
      variant_consequence = dplyr::coalesce(.data$variant_consequence, ""),
      variant_types = dplyr::coalesce(.data$variant_types, ""),
      molecular_mechanism = dplyr::coalesce(.data$molecular_mechanism, ""),
      molecular_mechanism_categorisation = dplyr::coalesce(
        .data$molecular_mechanism_categorisation,
        ""
      ),
      mechanism_text = stringr::str_to_lower(paste(
        .data$variant_consequence,
        .data$molecular_mechanism,
        .data$molecular_mechanism_categorisation
      )),
      mechanism_group = dplyr::case_when(
        stringr::str_detect(
          .data$mechanism_text,
          "loss of function|absent gene product|decreased gene product|haploinsuff"
        ) ~ "Dosage / reduced product",
        stringr::str_detect(
          .data$mechanism_text,
          "gain of function|increased activity|increased gene product"
        ) ~ "Gain of function / increased activity",
        stringr::str_detect(
          .data$mechanism_text,
          "dominant negative|altered gene product|altered protein|altered gene product sequence"
        ) ~ "Altered protein sequence",
        stringr::str_detect(
          stringr::str_to_lower(.data$variant_types),
          "nonsense|frameshift|splice|stop"
        ) ~ "Likely LoF-relevant variant classes",
        TRUE ~ "Not specified / variant-specific"
      )
    ) |>
    dplyr::select(
      "gene_symbol", "disease_name", "allelic_requirement", "confidence", "variant_consequence",
      "variant_types", "molecular_mechanism", "molecular_mechanism_support",
      "molecular_mechanism_categorisation", "molecular_mechanism_evidence", "mechanism_group",
      "phenotypes", "publications", "comments",
      "date_of_last_review"
    ) |>
    dplyr::arrange(.data$gene_symbol, .data$disease_name)

  gene2pheno_clean <- gene2pheno_annotated |>
    dplyr::mutate(
      g2p_record_id = dplyr::row_number(),
      gene_symbol = toupper(clean_empty(.data$gene_symbol)),
      disease_name = clean_empty(.data$disease_name),
      allelic_requirement = clean_empty(.data$allelic_requirement),
      confidence = clean_empty(.data$confidence),
      variant_consequence = clean_empty(.data$variant_consequence),
      variant_types = clean_empty(.data$variant_types),
      molecular_mechanism = clean_empty(.data$molecular_mechanism),
      molecular_mechanism_support = clean_empty(.data$molecular_mechanism_support),
      molecular_mechanism_categorisation = clean_empty(.data$molecular_mechanism_categorisation),
      molecular_mechanism_evidence = clean_empty(.data$molecular_mechanism_evidence),
      mechanism_group = clean_empty(.data$mechanism_group),
      phenotypes = clean_empty(.data$phenotypes),
      publications = clean_empty(.data$publications),
      comments = clean_empty(.data$comments),
      date_of_last_review = clean_empty(.data$date_of_last_review)
    ) |>
    dplyr::mutate(
      variant_consequence = tidyr::replace_na(.data$variant_consequence, "uncertain"),
      molecular_mechanism = tidyr::replace_na(.data$molecular_mechanism, "undetermined"),
      mechanism_group = tidyr::replace_na(
        .data$mechanism_group,
        "Not specified / variant-specific"
      ),
      confidence = tidyr::replace_na(.data$confidence, "uncertain"),
      allelic_class = dplyr::case_when(
        stringr::str_detect(stringr::str_to_lower(.data$allelic_requirement), "monoallelic") ~ "Monoallelic",
        stringr::str_detect(stringr::str_to_lower(.data$allelic_requirement), "biallelic") ~ "Biallelic",
        is.na(.data$allelic_requirement) ~ "Not specified",
        TRUE ~ "Other / complex"
      ),
      confidence_group = dplyr::case_when(
        .data$confidence %in% c("definitive", "strong") ~ "High confidence",
        .data$confidence %in% "moderate" ~ "Moderate confidence",
        .data$confidence %in% "limited" ~ "Limited confidence",
        TRUE ~ "Uncertain / other"
      ),
      consequence_class = dplyr::case_when(
        .data$variant_consequence == "altered gene product structure" ~
          "Altered structure",
        .data$variant_consequence == "uncertain" ~
          "Uncertain",
        .data$variant_consequence == "altered gene product level; decreased gene product level" ~
          "Reduced product level",
        .data$variant_consequence == "decreased gene product level" ~
          "Reduced product level",
        .data$variant_consequence == "altered gene product structure; decreased gene product level" ~
          "Altered structure + reduced product",
        .data$variant_consequence == "absent gene product; altered gene product structure" ~
          "Altered structure + absent product",
        .data$variant_consequence == "altered gene product structure; increased gene product level" ~
          "Altered structure + increased product",
        .data$variant_consequence == "absent gene product; altered gene product structure; decreased gene product level" ~
          "Altered structure + absent/reduced product",
        TRUE ~ "Other / unparsed"
      ),
      dosage_relevance = dplyr::case_when(
        .data$consequence_class == "Reduced product level" ~
          "Reduced/absent product",
        .data$consequence_class %in% c(
          "Altered structure + reduced product",
          "Altered structure + absent product",
          "Altered structure + absent/reduced product"
        ) ~ "Reduced/absent product with structure",
        .data$consequence_class == "Altered structure + increased product" ~
          "Increased product with structure",
        .data$consequence_class == "Altered structure" ~
          "Structure only",
        .data$consequence_class == "Uncertain" ~
          "Uncertain",
        TRUE ~ "Other / unparsed"
      ),
      consequence_class = factor(
        .data$consequence_class,
        levels = c(
          "Reduced product level", "Altered structure + reduced product",
          "Altered structure + absent product", "Altered structure + absent/reduced product",
          "Altered structure + increased product", "Altered structure", "Uncertain",
          "Other / unparsed"
        )
      ),
      dosage_relevance = factor(
        .data$dosage_relevance,
        levels = c(
          "Reduced/absent product", "Reduced/absent product with structure",
          "Increased product with structure", "Structure only", "Uncertain",
          "Other / unparsed"
        )
      )
    ) |>
    dplyr::select(
      "g2p_record_id", "gene_symbol", "disease_name", "allelic_requirement", "allelic_class",
      "confidence", "confidence_group", "variant_consequence", "variant_types",
      "molecular_mechanism", "molecular_mechanism_support", "molecular_mechanism_categorisation",
      "molecular_mechanism_evidence", "mechanism_group", "consequence_class", "dosage_relevance",
      "phenotypes", "publications", "comments",
      "date_of_last_review"
    ) |>
    dplyr::arrange(.data$gene_symbol, .data$disease_name, .data$allelic_class)

  gene2pheno_summary <- gene2pheno_clean |>
    dplyr::summarise(
      n_g2p_records = dplyr::n(),
      n_genes = dplyr::n_distinct(.data$gene_symbol),
      n_diseases = dplyr::n_distinct(.data$disease_name),
      n_allelic_requirements = dplyr::n_distinct(.data$allelic_requirement),
      n_consequence_classes = dplyr::n_distinct(.data$consequence_class),
      n_mechanism_groups = dplyr::n_distinct(.data$mechanism_group),
      n_high_confidence_records = sum(.data$confidence_group == "High confidence", na.rm = TRUE),
      n_high_confidence_genes = dplyr::n_distinct(.data$gene_symbol[.data$confidence_group == "High confidence"])
    )

  cleaning_rules <- tibble::tribble(
    ~rule_family, ~input_pattern_or_value, ~output_group,
    "mechanism_group", "loss of function|absent gene product|decreased gene product|haploinsuff", "Dosage / reduced product",
    "mechanism_group", "gain of function|increased activity|increased gene product", "Gain of function / increased activity",
    "mechanism_group", "dominant negative|altered gene product|altered protein|altered gene product sequence", "Altered protein sequence",
    "mechanism_group", "nonsense|frameshift|splice|stop", "Likely LoF-relevant variant classes",
    "mechanism_group", "otherwise", "Not specified / variant-specific",
    "allelic_class", "monoallelic", "Monoallelic",
    "allelic_class", "biallelic", "Biallelic",
    "allelic_class", "missing", "Not specified",
    "confidence_group", "definitive|strong", "High confidence",
    "confidence_group", "moderate", "Moderate confidence",
    "confidence_group", "limited", "Limited confidence",
    "confidence_group", "otherwise", "Uncertain / other",
    "consequence_class", "altered gene product structure", "Altered structure",
    "consequence_class", "uncertain", "Uncertain",
    "consequence_class", "altered gene product level; decreased gene product level", "Reduced product level",
    "consequence_class", "decreased gene product level", "Reduced product level",
    "consequence_class", "altered gene product structure; decreased gene product level", "Altered structure + reduced product",
    "consequence_class", "absent gene product; altered gene product structure", "Altered structure + absent product",
    "consequence_class", "altered gene product structure; increased gene product level", "Altered structure + increased product",
    "consequence_class", "absent gene product; altered gene product structure; decreased gene product level", "Altered structure + absent/reduced product",
    "consequence_class", "otherwise", "Other / unparsed",
    "dosage_relevance", "Reduced product level", "Reduced/absent product",
    "dosage_relevance", "Altered structure + reduced product|Altered structure + absent product|Altered structure + absent/reduced product", "Reduced/absent product with structure",
    "dosage_relevance", "Altered structure + increased product", "Increased product with structure",
    "dosage_relevance", "Altered structure", "Structure only",
    "dosage_relevance", "Uncertain", "Uncertain",
    "dosage_relevance", "otherwise", "Other / unparsed"
  )

  output_files <- list()

  if (save_outputs) {
    output_files <- list(
      raw = file.path(output_dir, raw_file),
      normalized = file.path(output_dir, normalized_file),
      annotated = file.path(output_dir, annotated_file),
      clean = file.path(output_dir, clean_file),
      summary = file.path(output_dir, summary_file),
      cleaning_rules = file.path(output_dir, rules_file)
    )

    data.table::fwrite(gene2pheno_raw, output_files$raw, sep = "\t")
    data.table::fwrite(gene2pheno_normalized, output_files$normalized, sep = "\t")
    data.table::fwrite(gene2pheno_annotated, output_files$annotated, sep = "\t")
    data.table::fwrite(gene2pheno_clean, output_files$clean, sep = "\t")
    data.table::fwrite(gene2pheno_summary, output_files$summary, sep = "\t")
    data.table::fwrite(cleaning_rules, output_files$cleaning_rules, sep = "\t")
  }

  list(
    gene2pheno_raw = gene2pheno_raw,
    gene2pheno_normalized = gene2pheno_normalized,
    clinical_g2p_annot = gene2pheno_annotated,
    clinical_g2p_clean = gene2pheno_clean,
    clinical_g2p_dataset_summary = gene2pheno_summary,
    cleaning_rules = cleaning_rules,
    output_files = output_files
  )
}

#' Run Gene2pheno Exercise De Summary Step
#'
#' This helper maps the cleaned Gene2Phenotype (G2P) cardiac-panel genes onto
#' project features, joins the matching exercise differential-expression tables,
#' collapses feature-level results to gene-level sex/omic/timepoint summaries,
#' and writes QC tables for downstream clinical cardiac gene visualizations.
#'
#' @param clinical_g2p_clean Clean G2P table from
#'   `download_and_prepare_gene2pheno_dataset()`.
#' @param feature_to_gene Project feature-to-gene annotation table.
#' @param list_de_test Differential analysis list containing `timewise` tables.
#' @param omic_levels Omic layers to include, in display order.
#' @param view_to_feature_omic Named vector mapping display names to
#'   `feature_to_gene$Omic` labels.
#' @param sex_levels Sex labels to retain, in display order.
#' @param time_levels Timepoints to retain, in display order.
#' @param p_cutoff Nominal P-value cutoff used to flag exercise-responsive genes.
#' @param save_outputs Logical. Write output tables when `TRUE`.
#'
#' @return A named list containing the clinical feature map, gene-level
#'   differential-expression table, summary tables, and output paths.
run_gene2pheno_exercise_de_summary_step <- function(clinical_g2p_clean,
                                                    feature_to_gene,
                                                    list_de_test,
                                                    output_dir = file.path(
                                                      "..", "02.Results", "03.Cardiac_comparisons",
                                                      "02.Inherited_disease",
                                                      "02.Inherited_disease_exercise_DE_summary"
                                                    ),
                                                    omic_levels = c(
                                                      "Transcriptomic", "RRBS", "ATAC_seq",
                                                      "Proteomic", "Acetylation", "Phosphorylation",
                                                      "Ubiquitination"
                                                    ),
                                                    view_to_feature_omic = c(
                                                      Transcriptomic = "transcriptomic",
                                                      RRBS = "rrbs",
                                                      ATAC_seq = "atac-seq",
                                                      Proteomic = "proteomic",
                                                      Acetylation = "prot-ac",
                                                      Phosphorylation = "prot-ph",
                                                      Ubiquitination = "prot-ub"
                                                    ),
                                                    sex_levels = c("Female", "Male"),
                                                    time_levels = c("1w", "2w", "4w", "8w"),
                                                    p_cutoff = 0.05,
                                                    save_outputs = TRUE,
                                                    clinical_feature_map_file = "gene2pheno_cardiac_clinical_feature_map.tsv",
                                                    de_gene_file = "gene2pheno_cardiac_de_gene_time_all.tsv",
                                                    summary_file = "gene2pheno_cardiac_de_any_8w_summary.tsv") {
  if (save_outputs) {
    dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
  }

  required_g2p_cols <- c("gene_symbol")
  missing_g2p_cols <- setdiff(required_g2p_cols, colnames(clinical_g2p_clean))
  if (length(missing_g2p_cols) > 0) {
    stop(
      "clinical_g2p_clean is missing required column(s): ",
      paste(missing_g2p_cols, collapse = ", "),
      call. = FALSE
    )
  }

  required_feature_cols <- c("feature_ID", "Omic", "human_gene_name")
  missing_feature_cols <- setdiff(required_feature_cols, colnames(feature_to_gene))
  if (length(missing_feature_cols) > 0) {
    stop(
      "feature_to_gene is missing required column(s): ",
      paste(missing_feature_cols, collapse = ", "),
      call. = FALSE
    )
  }


  clinical_g2p_genes <- clinical_g2p_clean |>
    dplyr::transmute(gene_symbol = toupper(as.character(.data$gene_symbol))) |>
    dplyr::filter(!is.na(.data$gene_symbol), .data$gene_symbol != "") |>
    dplyr::distinct() |>
    dplyr::pull(.data$gene_symbol)

  optional_feature_cols <- c(
    "rat_ensembl_id", "rat_gene_name", "rgd_id", "rgd_symbol", "rgd_refseq_status",
    "rgd_nomenclature_status", "rgd_gene_type", "human_rat_symbol_match", "protein_accession_class",
    "mapping_priority"
  )

  feature_to_gene_prepped <- feature_to_gene |>
    add_missing_columns(optional_feature_cols)

  feature_gene_map_all <- feature_to_gene_prepped |>
    dplyr::mutate(
      feature_ID = as.character(.data$feature_ID),
      feature_to_gene_omic = as.character(.data$Omic),
      human_gene_name = toupper(as.character(.data$human_gene_name)),
      view_raw = names(view_to_feature_omic)[match(
        .data$feature_to_gene_omic,
        unname(view_to_feature_omic)
      )],
      human_rat_symbol_match = tidyr::replace_na(
        as.logical(.data$human_rat_symbol_match),
        FALSE
      ),
      protein_accession_root = stringr::str_extract(
        .data$feature_ID,
        "^[A-Z]{2}_[0-9]+\\.[0-9]+"
      ),
      protein_accession_class = dplyr::case_when(
        !is.na(.data$protein_accession_class) &
          .data$protein_accession_class != "" ~ as.character(.data$protein_accession_class),
        .data$view_raw %in% c("Proteomic", "Acetylation", "Phosphorylation", "Ubiquitination") &
          stringr::str_detect(.data$protein_accession_root, "^NP_") ~
          "Curated RefSeq protein",
        .data$view_raw %in% c("Proteomic", "Acetylation", "Phosphorylation", "Ubiquitination") &
          stringr::str_detect(.data$protein_accession_root, "^XP_") ~
          "Predicted RefSeq protein",
        .data$view_raw %in% c("Proteomic", "Acetylation", "Phosphorylation", "Ubiquitination") &
          !is.na(.data$protein_accession_root) ~
          "Other protein accession",
        TRUE ~ NA_character_
      )
    ) |>
    dplyr::filter(
      !is.na(.data$view_raw),
      !is.na(.data$feature_ID),
      !is.na(.data$human_gene_name),
      .data$human_gene_name != ""
    ) |>
    dplyr::mutate(
      rgd_mapping_priority = dplyr::case_when(
        .data$human_rat_symbol_match &
          .data$rgd_refseq_status == "VALIDATED" &
          .data$rgd_nomenclature_status == "APPROVED" ~ 1,
        .data$human_rat_symbol_match &
          .data$rgd_nomenclature_status == "APPROVED" ~ 2,
        .data$rgd_refseq_status == "VALIDATED" &
          .data$rgd_nomenclature_status == "APPROVED" ~ 3,
        .data$rgd_nomenclature_status == "APPROVED" ~ 4,
        .data$rgd_refseq_status == "MODEL" ~ 7,
        is.na(.data$rgd_id) ~ 8,
        TRUE ~ 6
      ),
      protein_mapping_priority = dplyr::case_when(
        .data$protein_accession_class == "Curated RefSeq protein" ~ 1,
        .data$protein_accession_class == "Other protein accession" ~ 2,
        .data$protein_accession_class == "Predicted RefSeq protein" ~ 3,
        TRUE ~ NA_real_
      ),
      existing_mapping_priority = suppressWarnings(as.numeric(.data$mapping_priority)),
      mapping_priority_for_collapse = dplyr::case_when(
        .data$view_raw %in% c("Transcriptomic", "RRBS", "ATAC_seq") ~
          dplyr::coalesce(.data$existing_mapping_priority, .data$rgd_mapping_priority),
        .data$view_raw %in% c("Proteomic", "Acetylation", "Phosphorylation", "Ubiquitination") ~
          dplyr::coalesce(.data$protein_mapping_priority, .data$existing_mapping_priority),
        TRUE ~ dplyr::coalesce(.data$existing_mapping_priority, 9)
      )
    ) |>
    dplyr::select(
      "view_raw", "feature_ID", "human_gene_name", "rat_ensembl_id", "rat_gene_name", "rgd_symbol",
      "rgd_refseq_status", "rgd_nomenclature_status", "rgd_gene_type", "human_rat_symbol_match",
      "protein_accession_root", "protein_accession_class",
      "mapping_priority_for_collapse"
    ) |>
    dplyr::distinct()

  clinical_gene_feature_map <- feature_gene_map_all |>
    dplyr::filter(.data$human_gene_name %in% clinical_g2p_genes) |>
    dplyr::arrange(
      factor(.data$view_raw, levels = omic_levels),
      .data$feature_ID,
      .data$mapping_priority_for_collapse
    ) |>
    dplyr::group_by(.data$view_raw, .data$feature_ID) |>
    dplyr::slice(1) |>
    dplyr::ungroup()

  available_views <- intersect(omic_levels, names(list_de_test))
  available_views <- intersect(available_views, unique(clinical_gene_feature_map$view_raw))

  clinical_g2p_de_tbl_all <- purrr::imap_dfr(
    list_de_test[available_views],
    function(omic_obj, omic_name) {
      if (is.null(omic_obj$timewise)) {
        return(tibble::tibble())
      }

      de_tbl <- omic_obj$timewise
      required_de_cols <- c("feature_ID", "sex", "comparison_group", "logFC", "p_value")
      missing_de_cols <- setdiff(required_de_cols, colnames(de_tbl))
      if (length(missing_de_cols) > 0) {
        stop(
          "The `timewise` table for ", omic_name, " is missing required column(s): ",
          paste(missing_de_cols, collapse = ", "),
          call. = FALSE
        )
      }

      clinical_features_this_omic <- clinical_gene_feature_map |>
        dplyr::filter(.data$view_raw == omic_name) |>
        dplyr::pull(.data$feature_ID) |>
        unique()

      de_tbl |>
        dplyr::mutate(
          view_raw = omic_name,
          feature_ID = as.character(.data$feature_ID)
        ) |>
        dplyr::filter(.data$feature_ID %in% clinical_features_this_omic)
    }
  )

  if (nrow(clinical_g2p_de_tbl_all) == 0) {
    stop("No exercise DE rows matched the mapped Gene2Phenotype cardiac genes.", call. = FALSE)
  }

  clinical_g2p_de_tbl_all <- clinical_g2p_de_tbl_all |>
    dplyr::rename(
      Sex = "sex",
      Time = "comparison_group"
    ) |>
    dplyr::mutate(
      Sex = stringr::str_to_title(as.character(.data$Sex)),
      Time = factor(as.character(.data$Time), levels = time_levels),
      logFC = suppressWarnings(as.numeric(.data$logFC)),
      p_value = suppressWarnings(as.numeric(.data$p_value))
    ) |>
    dplyr::filter(
      .data$Sex %in% sex_levels,
      .data$Time %in% time_levels
    ) |>
    dplyr::left_join(
      clinical_gene_feature_map,
      by = c("view_raw", "feature_ID"),
      relationship = "many-to-one"
    )

  clinical_g2p_de_tbl_bestmap <- clinical_g2p_de_tbl_all |>
    dplyr::group_by(.data$human_gene_name, .data$Sex, .data$view_raw, .data$Time) |>
    dplyr::mutate(
      best_mapping_priority = min(.data$mapping_priority_for_collapse, na.rm = TRUE),
      best_mapping_priority = dplyr::if_else(
        is.infinite(.data$best_mapping_priority),
        NA_real_,
        .data$best_mapping_priority
      )
    ) |>
    dplyr::ungroup() |>
    dplyr::filter(
      is.na(.data$best_mapping_priority) |
        .data$mapping_priority_for_collapse == .data$best_mapping_priority
    )

  clinical_g2p_de_gene_time_all <- clinical_g2p_de_tbl_bestmap |>
    dplyr::group_by(.data$human_gene_name, .data$Sex, .data$view_raw, .data$Time) |>
    dplyr::summarise(
      n_features_used = dplyr::n_distinct(.data$feature_ID),
      feature_IDs_used = paste(sort(unique(.data$feature_ID)), collapse = "; "),
      logFC = numeric_median(.data$logFC),
      p_value = numeric_min(.data$p_value),
      .groups = "drop"
    ) |>
    dplyr::mutate(
      significant = !is.na(.data$p_value) & .data$p_value <= p_cutoff,
      direction = dplyr::case_when(
        .data$significant & .data$logFC > 0 ~ "Up",
        .data$significant & .data$logFC < 0 ~ "Down",
        TRUE ~ "Not significant"
      ),
      Sex = factor(.data$Sex, levels = sex_levels),
      view_raw = factor(.data$view_raw, levels = omic_levels),
      Time = factor(.data$Time, levels = time_levels)
    ) |>
    dplyr::arrange(.data$view_raw, .data$Sex, .data$Time, .data$human_gene_name)

  clinical_g2p_de_any_8w_summary_all <- clinical_g2p_de_gene_time_all |>
    dplyr::group_by(.data$Sex, .data$view_raw) |>
    dplyr::summarise(
      detected_genes = dplyr::n_distinct(.data$human_gene_name),
      de_any_timepoint = dplyr::n_distinct(.data$human_gene_name[.data$significant]),
      de_any_timepoint_up = dplyr::n_distinct(.data$human_gene_name[.data$direction == "Up"]),
      de_any_timepoint_down = dplyr::n_distinct(.data$human_gene_name[.data$direction == "Down"]),
      de_8w = dplyr::n_distinct(.data$human_gene_name[.data$Time == "8w" & .data$significant]),
      de_8w_up = dplyr::n_distinct(.data$human_gene_name[.data$Time == "8w" & .data$direction == "Up"]),
      de_8w_down = dplyr::n_distinct(.data$human_gene_name[.data$Time == "8w" & .data$direction == "Down"]),
      .groups = "drop"
    ) |>
    dplyr::mutate(
      Sex = factor(.data$Sex, levels = sex_levels),
      view_raw = factor(.data$view_raw, levels = omic_levels)
    ) |>
    dplyr::arrange(.data$view_raw, .data$Sex)

  clinical_g2p_de_any_8w_summary_all_pretty <- clinical_g2p_de_any_8w_summary_all |>
    dplyr::mutate(
      any_timepoint_label = paste0(.data$de_any_timepoint, "/", .data$detected_genes),
      week8_label = paste0(.data$de_8w, "/", .data$detected_genes)
    ) |>
    dplyr::select(
      "Sex", "view_raw", "detected_genes", "any_timepoint_label", "de_any_timepoint_up",
      "de_any_timepoint_down", "week8_label", "de_8w_up",
      "de_8w_down"
    )

  output_files <- list()

  if (save_outputs) {
    output_files <- list(
      clinical_gene_feature_map = file.path(output_dir, clinical_feature_map_file),
      clinical_g2p_de_gene_time_all = file.path(output_dir, de_gene_file),
      clinical_g2p_de_any_8w_summary_all = file.path(output_dir, summary_file)
    )

    data.table::fwrite(clinical_gene_feature_map, output_files$clinical_gene_feature_map, sep = "\t")
    data.table::fwrite(clinical_g2p_de_gene_time_all, output_files$clinical_g2p_de_gene_time_all, sep = "\t")
    data.table::fwrite(clinical_g2p_de_any_8w_summary_all, output_files$clinical_g2p_de_any_8w_summary_all, sep = "\t")
  }

  list(
    clinical_g2p_genes = clinical_g2p_genes,
    clinical_gene_feature_map = clinical_gene_feature_map,
    clinical_g2p_de_gene_time_all = clinical_g2p_de_gene_time_all,
    clinical_g2p_de_any_8w_summary_all = clinical_g2p_de_any_8w_summary_all,
    clinical_g2p_de_any_8w_summary_all_pretty = clinical_g2p_de_any_8w_summary_all_pretty,
    output_files = output_files
  )
}

#' Run Gene2pheno Clingen Latest Response Heatmap Step
#'
#' This helper builds the final clinical Gene2Phenotype (G2P) cardiac-gene
#' heatmap used in the manuscript-facing CVD comparison section. It keeps only
#' high/moderate-confidence G2P rows with interpretable product-level
#' mechanisms, joins ClinGen dosage-sensitivity annotations, classifies each row
#' by its latest significant exercise response, and writes only the final
#' clinically ordered heatmap.
#'
#' @param clinical_g2p_clean Clean G2P table from
#'   `download_and_prepare_gene2pheno_dataset()`.
#' @param clinical_g2p_de_gene_time_all Gene-level exercise DE table from
#'   `run_gene2pheno_exercise_de_summary_step()`.
#' @param view_names Omic layers to display.
#' @param view_labels Display labels for the omic column slices.
#' @param sex_levels Sex labels to display, in order.
#' @param time_levels Timepoints to display, in order.
#' @param alignment_p_cutoff P-value cutoff used to define significant exercise
#'   responses and draw stars.
#' @param consequence_order,allelic_order,clingen_hi_order Row annotation levels.
#' @param interpretation_levels Clinical interpretation row-group order.
#' @param reduced_product_classes,increased_product_classes G2P consequence
#'   classes retained as interpretable product-level rows.
#' @param logfc_breaks,logfc_colors Exercise response (log2FC) heatmap color scale.
#' @param sex_colors,sex_fill_colors,omic_colors,time_colors Top annotation
#'   colors.
#' @param consequence_colors,allelic_colors,clingen_hi_colors Row annotation
#'   colors.
#' @param na_color Missing-value cell color.
#' @param save_outputs Logical. Write the heatmap when `TRUE`.
#'
#' @return A named list containing the heatmap object, final metadata, matrices,
#'   ClinGen table, diagnostics, and output path.
run_gene2pheno_clingen_latest_response_heatmap_step <- function(
    clinical_g2p_clean, clinical_g2p_de_gene_time_all, clingen_file, output_dir,
    view_names = c("Transcriptomic", "Proteomic"),
    view_labels = c(Transcriptomic = "RNA", Proteomic = "Protein"),
    sex_levels = c("Female", "Male"),
    time_levels = c("1w", "2w", "4w", "8w"),
    alignment_p_cutoff = 0.05,
    consequence_order = c(
      "Reduced product level", "Altered structure + reduced product",
      "Altered structure + absent/reduced product", "Altered structure + absent product",
      "Altered structure + increased product"
    ),
    allelic_order = c(
      "Monoallelic", "Monoallelic + biallelic", "Biallelic",
      "Other / unspecified"
    ),
    clingen_hi_order = c(
      "Established HI", "Emerging HI evidence", "Autosomal-recessive phenotype", "No HI evidence",
      "Not curated / other"
    ),
    interpretation_levels = c(
      "High compensatory potential", "Moderate compensatory potential",
      "Mixed or context-dependent", "No significant response", "Moderate adverse potential",
      "High adverse potential"
    ),
    reduced_product_classes = c(
      "Reduced product level", "Altered structure + reduced product",
      "Altered structure + absent product",
      "Altered structure + absent/reduced product"
    ),
    increased_product_classes = c("Altered structure + increased product"),
    logfc_breaks = c(-1, 0, 1),
    logfc_colors = c("#2166AC", "white", "#B2182B"),
    sex_colors = c(Female = "#D957B3", Male = "#2166A5"),
    sex_fill_colors = c(Female = "#F8E8F4", Male = "#E8F0F7"),
    omic_colors = c(Transcriptomic = "#D7191C", Proteomic = "#7570B3"),
    time_colors = c(
      "1w" = "#C7E9C0",
      "2w" = "#74C476",
      "4w" = "#31A354",
      "8w" = "#006D2C"
    ),
    consequence_colors = c(
      "Reduced product level" = "#B9D8EA",
      "Altered structure + reduced product" = "#69A9CF",
      "Altered structure + absent/reduced product" = "#277DA1",
      "Altered structure + absent product" = "#084C7F",
      "Altered structure + increased product" = "#D73027"
    ),
    allelic_colors = c(
      "Monoallelic" = "#DCC7E8",
      "Monoallelic + biallelic" = "#9E77B9",
      "Biallelic" = "#542788",
      "Other / unspecified" = "#BDBDBD"
    ),
    clingen_hi_colors = c(
      "Established HI" = "#006D2C",
      "Emerging HI evidence" = "#74C476",
      "Autosomal-recessive phenotype" = "#E9C46A",
      "No HI evidence" = "#F4A261",
      "Not curated / other" = "#D9D9D9"
    ),
    na_color = "grey85",
    plot_file = "Clinical_CVD_G2P_ClinGen_final_latest_response_heatmap.png",
    save_outputs = TRUE,
    width = 14,
    height = 8,
    dpi = 600) {
  if (save_outputs) {
    dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
  }

  required_g2p_cols <- c(
    "gene_symbol", "consequence_class", "dosage_relevance", "mechanism_group", "allelic_class",
    "confidence_group"
  )
  missing_g2p_cols <- setdiff(required_g2p_cols, colnames(clinical_g2p_clean))
  if (length(missing_g2p_cols) > 0) {
    stop(
      "clinical_g2p_clean is missing required column(s): ",
      paste(missing_g2p_cols, collapse = ", "),
      call. = FALSE
    )
  }

  required_de_cols <- c("human_gene_name", "Sex", "view_raw", "Time", "logFC", "p_value")
  missing_de_cols <- setdiff(required_de_cols, colnames(clinical_g2p_de_gene_time_all))
  if (length(missing_de_cols) > 0) {
    stop(
      "clinical_g2p_de_gene_time_all is missing required column(s): ",
      paste(missing_de_cols, collapse = ", "),
      call. = FALSE
    )
  }

  if (!file.exists(clingen_file)) {
    stop("ClinGen dosage-sensitivity file does not exist: ", clingen_file, call. = FALSE)
  }

  collapse_mechanism_group <- function(x) {
    x <- unique(as.character(x[!is.na(x) & x != ""]))
    if (length(x) == 0) {
      return("Not specified / variant-specific")
    }
    if (length(x) == 1) {
      return(x)
    }
    "Multiple mechanisms"
  }

  product_level_consequence_classes <- c(reduced_product_classes, increased_product_classes)

  clingen_raw <- readr::read_csv(
    clingen_file,
    skip = 6,
    col_names = c(
      "gene_symbol", "hgnc_id", "haploinsufficiency_raw", "triplosensitivity_raw", "online_report",
      "curation_date"
    ),
    col_types = readr::cols(.default = readr::col_character()),
    trim_ws = TRUE,
    show_col_types = FALSE
  )

  clingen_clean <- clingen_raw |>
    dplyr::filter(!is.na(.data$gene_symbol), .data$gene_symbol != "") |>
    dplyr::mutate(
      gene_symbol = toupper(stringr::str_squish(.data$gene_symbol)),
      clingen_hi = dplyr::case_when(
        stringr::str_detect(
          .data$haploinsufficiency_raw,
          stringr::regex("Sufficient Evidence", ignore_case = TRUE)
        ) ~ "Established HI",
        stringr::str_detect(
          .data$haploinsufficiency_raw,
          stringr::regex("Moderate Evidence|Little Evidence", ignore_case = TRUE)
        ) ~ "Emerging HI evidence",
        stringr::str_detect(
          .data$haploinsufficiency_raw,
          stringr::regex("Autosomal Recessive", ignore_case = TRUE)
        ) ~ "Autosomal-recessive phenotype",
        stringr::str_detect(
          .data$haploinsufficiency_raw,
          stringr::regex("No Evidence|Unlikely", ignore_case = TRUE)
        ) ~ "No HI evidence",
        TRUE ~ "Not curated / other"
      ),
      clingen_ts = dplyr::case_when(
        stringr::str_detect(
          .data$triplosensitivity_raw,
          stringr::regex("Sufficient Evidence", ignore_case = TRUE)
        ) ~ "Established TS",
        stringr::str_detect(
          .data$triplosensitivity_raw,
          stringr::regex("Moderate Evidence|Little Evidence", ignore_case = TRUE)
        ) ~ "Emerging TS evidence",
        stringr::str_detect(
          .data$triplosensitivity_raw,
          stringr::regex("No Evidence|Unlikely", ignore_case = TRUE)
        ) ~ "No TS evidence",
        TRUE ~ "Not curated / other"
      )
    ) |>
    dplyr::distinct(.data$gene_symbol, .keep_all = TRUE)

  g2p_gene_consequence_rows <- clinical_g2p_clean |>
    dplyr::select(
      "gene_symbol", "consequence_class", "dosage_relevance", "mechanism_group", "allelic_class",
      "confidence_group"
    ) |>
    dplyr::mutate(
      gene_symbol = toupper(as.character(.data$gene_symbol)),
      consequence_class = as.character(.data$consequence_class),
      dosage_relevance = as.character(.data$dosage_relevance)
    ) |>
    dplyr::group_by(.data$gene_symbol, .data$consequence_class, .data$dosage_relevance) |>
    dplyr::summarise(
      mechanism_group = collapse_mechanism_group(.data$mechanism_group),
      allelic_class = paste(
        sort(unique(.data$allelic_class[!is.na(.data$allelic_class)])),
        collapse = "; "
      ),
      confidence_group = dplyr::case_when(
        any(.data$confidence_group == "High confidence") ~ "High confidence",
        any(.data$confidence_group == "Moderate confidence") ~ "Moderate confidence",
        any(.data$confidence_group == "Limited confidence") ~ "Limited confidence",
        TRUE ~ "Uncertain / other"
      ),
      .groups = "drop"
    ) |>
    dplyr::mutate(row_id = paste(.data$consequence_class, .data$gene_symbol, sep = " | "))

  gene_prot_de_tbl <- clinical_g2p_de_gene_time_all |>
    dplyr::filter(.data$view_raw %in% view_names) |>
    dplyr::mutate(
      human_gene_name = toupper(as.character(.data$human_gene_name)),
      Sex = factor(as.character(.data$Sex), levels = sex_levels),
      view_raw = factor(as.character(.data$view_raw), levels = view_names),
      Time = factor(as.character(.data$Time), levels = time_levels),
      logFC = suppressWarnings(as.numeric(.data$logFC)),
      p_value = suppressWarnings(as.numeric(.data$p_value)),
      col_id = paste(.data$Sex, .data$view_raw, .data$Time, sep = " | ")
    ) |>
    dplyr::filter(!is.na(.data$Sex), !is.na(.data$view_raw), !is.na(.data$Time))

  heatmap_tbl <- g2p_gene_consequence_rows |>
    dplyr::left_join(
      gene_prot_de_tbl,
      by = c("gene_symbol" = "human_gene_name"),
      relationship = "many-to-many"
    )

  col_levels <- tidyr::expand_grid(
    Sex = sex_levels,
    view_raw = view_names,
    Time = factor(time_levels, levels = time_levels)
  ) |>
    dplyr::mutate(col_id = paste(.data$Sex, .data$view_raw, .data$Time, sep = " | ")) |>
    dplyr::pull(.data$col_id)

  row_meta <- g2p_gene_consequence_rows |>
    dplyr::mutate(
      consequence_class = factor(
        as.character(.data$consequence_class),
        levels = unique(c(product_level_consequence_classes, "Uncertain", "Other / unparsed"))
      )
    ) |>
    dplyr::arrange(.data$consequence_class, .data$gene_symbol)

  row_levels <- row_meta$row_id

  heatmap_tbl_collapsed <- heatmap_tbl |>
    dplyr::filter(!is.na(.data$col_id)) |>
    dplyr::group_by(.data$row_id, .data$col_id) |>
    dplyr::summarise(
      logFC = numeric_median(.data$logFC),
      p_value = numeric_min(.data$p_value),
      .groups = "drop"
    )

  mat_logFC <- heatmap_tbl_collapsed |>
    dplyr::select("row_id", "col_id", "logFC") |>
    tidyr::pivot_wider(
      names_from = "col_id",
      values_from = "logFC",
      values_fill = list(logFC = NA_real_)
    ) |>
    as.data.frame()

  rownames(mat_logFC) <- mat_logFC$row_id
  mat_logFC$row_id <- NULL
  mat_logFC <- as.matrix(mat_logFC)
  mat_logFC <- cvd_add_missing_mat_dim(
    mat_logFC,
    target_rows = row_levels,
    target_cols = col_levels,
    fill_value = NA_real_
  )

  mat_p <- heatmap_tbl_collapsed |>
    dplyr::select("row_id", "col_id", "p_value") |>
    tidyr::pivot_wider(
      names_from = "col_id",
      values_from = "p_value",
      values_fill = list(p_value = NA_real_)
    ) |>
    as.data.frame()

  rownames(mat_p) <- mat_p$row_id
  mat_p$row_id <- NULL
  mat_p <- as.matrix(mat_p)
  mat_p <- cvd_add_missing_mat_dim(
    mat_p,
    target_rows = row_levels,
    target_cols = col_levels,
    fill_value = NA_real_
  )

  mat_logFC[!is.finite(mat_logFC)] <- NA_real_
  mat_p[!is.finite(mat_p)] <- NA_real_

  keep_rows <- rowSums(!is.na(mat_logFC)) > 0
  mat_logFC <- mat_logFC[keep_rows, , drop = FALSE]
  mat_p <- mat_p[keep_rows, , drop = FALSE]

  row_meta_ordered <- row_meta |>
    dplyr::slice(match(rownames(mat_logFC), .data$row_id))

  safe_row_meta_ordered <- row_meta_ordered |>
    dplyr::mutate(
      consequence_class = as.character(.data$consequence_class),
      mechanism_group = as.character(.data$mechanism_group),
      confidence_group = as.character(.data$confidence_group),
      allelic_class = as.character(.data$allelic_class),
      allelic_display = dplyr::case_when(
        stringr::str_detect(.data$allelic_class, "Monoallelic") &
          stringr::str_detect(.data$allelic_class, "Biallelic") ~
          "Monoallelic + biallelic",
        stringr::str_detect(.data$allelic_class, "Monoallelic") ~ "Monoallelic",
        stringr::str_detect(.data$allelic_class, "Biallelic") ~ "Biallelic",
        TRUE ~ "Other / unspecified"
      ),
      mechanism_display = dplyr::case_when(
        .data$mechanism_group == "Dosage / reduced product" ~ "Reduced dosage",
        .data$mechanism_group == "Gain of function / increased activity" ~ "Increased activity",
        TRUE ~ NA_character_
      )
    ) |>
    dplyr::filter(
      .data$consequence_class %in% product_level_consequence_classes,
      .data$confidence_group %in% c("High confidence", "Moderate confidence"),
      (
        .data$consequence_class %in% reduced_product_classes &
          .data$mechanism_group == "Dosage / reduced product"
      ) |
        (
          .data$consequence_class %in% increased_product_classes &
            .data$mechanism_group == "Gain of function / increased activity"
        )
    ) |>
    dplyr::left_join(
      clingen_clean,
      by = "gene_symbol",
      relationship = "many-to-one"
    ) |>
    dplyr::mutate(
      clingen_hi = dplyr::coalesce(.data$clingen_hi, "Not curated / other"),
      clingen_ts = dplyr::coalesce(.data$clingen_ts, "Not curated / other"),
      consequence_class = factor(.data$consequence_class, levels = product_level_consequence_classes),
      mechanism_display = factor(.data$mechanism_display, levels = c("Reduced dosage", "Increased activity")),
      allelic_display = factor(.data$allelic_display, levels = allelic_order),
      clingen_hi = factor(.data$clingen_hi, levels = clingen_hi_order)
    )

  safe_row_ids <- safe_row_meta_ordered$row_id
  if (length(safe_row_ids) == 0) {
    stop("No interpretable product-level G2P rows remain after filtering.", call. = FALSE)
  }

  safe_mat_logFC <- mat_logFC[safe_row_ids, , drop = FALSE]
  safe_mat_p <- mat_p[safe_row_ids, , drop = FALSE]
  safe_mat_logFC[!is.finite(safe_mat_logFC)] <- NA_real_
  safe_mat_p[!is.finite(safe_mat_p)] <- NA_real_

  safe_keep_rows <- rowSums(!is.na(safe_mat_logFC)) > 0
  safe_mat_logFC <- safe_mat_logFC[safe_keep_rows, , drop = FALSE]
  safe_mat_p <- safe_mat_p[safe_keep_rows, , drop = FALSE]
  safe_row_meta_ordered <- safe_row_meta_ordered |>
    dplyr::slice(match(rownames(safe_mat_logFC), .data$row_id))

  safe_effect_long <- as.data.frame(safe_mat_logFC, check.names = FALSE) |>
    tibble::rownames_to_column("row_id") |>
    tidyr::pivot_longer(
      cols = -"row_id",
      names_to = "col_id",
      values_to = "logFC"
    ) |>
    dplyr::left_join(
      as.data.frame(safe_mat_p, check.names = FALSE) |>
        tibble::rownames_to_column("row_id") |>
        tidyr::pivot_longer(
          cols = -"row_id",
          names_to = "col_id",
          values_to = "p_value"
        ),
      by = c("row_id", "col_id")
    ) |>
    tidyr::separate(
      .data$col_id,
      into = c("Sex", "Omic", "Time"),
      sep = " \\| ",
      remove = FALSE
    ) |>
    dplyr::left_join(
      safe_row_meta_ordered |>
        dplyr::select(
          "row_id", "gene_symbol", "consequence_class", "mechanism_display", "allelic_display",
          "clingen_hi"
        ),
      by = "row_id",
      relationship = "many-to-one"
    ) |>
    dplyr::mutate(
      time_rank = match(as.character(.data$Time), time_levels),
      significant = !is.na(.data$p_value) & .data$p_value <= alignment_p_cutoff,
      alignment_value = dplyr::case_when(
        !.data$significant ~ NA_real_,
        .data$mechanism_display == "Reduced dosage" & .data$logFC > 0 ~ 1,
        .data$mechanism_display == "Reduced dosage" & .data$logFC < 0 ~ -1,
        .data$mechanism_display == "Increased activity" & .data$logFC < 0 ~ 1,
        .data$mechanism_display == "Increased activity" & .data$logFC > 0 ~ -1,
        TRUE ~ NA_real_
      )
    )

  latest_significant_time <- safe_effect_long |>
    dplyr::filter(.data$significant) |>
    dplyr::group_by(.data$row_id) |>
    dplyr::summarise(
      latest_time_rank = max(.data$time_rank),
      latest_timepoint = .data$Time[which.max(.data$time_rank)],
      .groups = "drop"
    )

  latest_row_effects <- safe_effect_long |>
    dplyr::filter(.data$significant) |>
    dplyr::inner_join(
      latest_significant_time,
      by = "row_id",
      relationship = "many-to-one"
    ) |>
    dplyr::filter(.data$time_rank == .data$latest_time_rank)

  safe_row_interpretation <- latest_row_effects |>
    dplyr::group_by(.data$row_id) |>
    dplyr::summarise(
      latest_timepoint = dplyr::first(.data$latest_timepoint),
      n_latest_significant = dplyr::n(),
      n_compensatory_latest = sum(.data$alignment_value == 1, na.rm = TRUE),
      n_adverse_latest = sum(.data$alignment_value == -1, na.rm = TRUE),
      latest_alignment_score =
        (.data$n_compensatory_latest - .data$n_adverse_latest) /
          .data$n_latest_significant,
      latest_response_contexts = paste(
        paste(.data$Sex, .data$Omic, sep = " | "),
        collapse = "; "
      ),
      .groups = "drop"
    )

  safe_row_meta_clinical <- safe_row_meta_ordered |>
    dplyr::left_join(
      safe_row_interpretation,
      by = "row_id",
      relationship = "one-to-one"
    ) |>
    dplyr::mutate(
      n_latest_significant = dplyr::coalesce(.data$n_latest_significant, 0L),
      n_compensatory_latest = dplyr::coalesce(.data$n_compensatory_latest, 0L),
      n_adverse_latest = dplyr::coalesce(.data$n_adverse_latest, 0L),
      strong_dosage_evidence =
        .data$mechanism_display == "Reduced dosage" &
          .data$allelic_display == "Monoallelic" &
          .data$clingen_hi == "Established HI",
      strong_mechanistic_evidence =
        .data$strong_dosage_evidence |
          .data$mechanism_display == "Increased activity",
      interpretation_group = dplyr::case_when(
        .data$n_latest_significant == 0 ~ "No significant response",
        .data$n_compensatory_latest > 0 & .data$n_adverse_latest > 0 ~
          "Mixed or context-dependent",
        .data$strong_mechanistic_evidence &
          .data$n_compensatory_latest > 0 &
          .data$n_adverse_latest == 0 ~
          "High compensatory potential",
        .data$n_compensatory_latest > 0 & .data$n_adverse_latest == 0 ~
          "Moderate compensatory potential",
        .data$strong_mechanistic_evidence &
          .data$n_adverse_latest > 0 &
          .data$n_compensatory_latest == 0 ~
          "High adverse potential",
        .data$n_adverse_latest > 0 & .data$n_compensatory_latest == 0 ~
          "Moderate adverse potential",
        TRUE ~ "Mixed or context-dependent"
      ),
      interpretation_group = factor(.data$interpretation_group, levels = interpretation_levels),
      consequence_class = factor(as.character(.data$consequence_class), levels = consequence_order),
      allelic_display = factor(as.character(.data$allelic_display), levels = allelic_order),
      clingen_hi = factor(as.character(.data$clingen_hi), levels = clingen_hi_order)
    ) |>
    dplyr::arrange(
      .data$interpretation_group, .data$consequence_class, .data$allelic_display, .data$clingen_hi,
      .data$gene_symbol
    )

  clinical_row_order <- safe_row_meta_clinical$row_id
  clinical_mat_logFC <- safe_mat_logFC[clinical_row_order, , drop = FALSE]
  clinical_mat_p <- safe_mat_p[clinical_row_order, , drop = FALSE]

  desired_column_order <- tidyr::expand_grid(
    Sex = sex_levels,
    Omic = view_names,
    Time = time_levels
  ) |>
    dplyr::mutate(col_id = paste(.data$Sex, .data$Omic, .data$Time, sep = " | ")) |>
    dplyr::pull(.data$col_id)

  desired_column_order <- desired_column_order[desired_column_order %in% colnames(clinical_mat_logFC)]
  clinical_mat_logFC <- clinical_mat_logFC[, desired_column_order, drop = FALSE]
  clinical_mat_p <- clinical_mat_p[, desired_column_order, drop = FALSE]

  clinical_col_tbl <- tibble::tibble(col_id = desired_column_order) |>
    tidyr::separate(
      .data$col_id,
      into = c("Sex", "Omic", "Time"),
      sep = " \\| ",
      remove = FALSE
    ) |>
    dplyr::mutate(
      molecular_layer = unname(view_labels[as.character(.data$Omic)]),
      molecular_layer = factor(.data$molecular_layer, levels = unname(view_labels[view_names])),
      Time = factor(.data$Time, levels = time_levels)
    )

  sex_block_indices <- stats::setNames(
    lapply(sex_levels, function(sex_i) which(clinical_col_tbl$Sex == sex_i)),
    sex_levels
  )

  molecular_layer_colors <- stats::setNames(
    unname(omic_colors[view_names]),
    unname(view_labels[view_names])
  )

  clinical_top_ha <- ComplexHeatmap::HeatmapAnnotation(
    `Sex group` = ComplexHeatmap::anno_block(
      align_to = sex_block_indices,
      panel_fun = function(index, nm) {
        grid::grid.rect(
          gp = grid::gpar(
            fill = unname(sex_fill_colors[nm]),
            col = unname(sex_colors[nm]),
            lwd = 1.5
          )
        )
        grid::grid.text(
          nm,
          gp = grid::gpar(
            fontsize = 9,
            fontface = "bold",
            col = unname(sex_colors[nm])
          )
        )
      },
      height = grid::unit(6, "mm")
    ),
    `Molecular layer` = clinical_col_tbl$molecular_layer,
    `Training duration` = clinical_col_tbl$Time,
    col = list(
      `Molecular layer` = molecular_layer_colors,
      `Training duration` = time_colors
    ),
    show_annotation_name = c(`Sex group` = FALSE, `Molecular layer` = TRUE, `Training duration` = TRUE),
    annotation_name_gp = grid::gpar(fontsize = 8, fontface = "bold"),
    simple_anno_size = grid::unit(3, "mm")
  )

  clinical_row_ha <- ComplexHeatmap::rowAnnotation(
    Consequence = safe_row_meta_clinical$consequence_class,
    Allelic = safe_row_meta_clinical$allelic_display,
    `ClinGen HI` = safe_row_meta_clinical$clingen_hi,
    col = list(
      Consequence = consequence_colors,
      Allelic = allelic_colors,
      `ClinGen HI` = clingen_hi_colors
    ),
    annotation_name_gp = grid::gpar(fontsize = 8, fontface = "bold"),
    annotation_legend_param = list(
      Consequence = list(title = "G2P molecular consequence"),
      Allelic = list(title = "G2P allelic requirement"),
      `ClinGen HI` = list(title = "ClinGen HI evidence")
    ),
    simple_anno_size = grid::unit(3, "mm")
  )

  clinical_column_split <- factor(
    paste(clinical_col_tbl$Sex, clinical_col_tbl$Omic, sep = " | "),
    levels = as.vector(outer(sex_levels, view_names, paste, sep = " | "))
  )

  exercise_logfc_col_fun <- make_logfc_color_fun(logfc_breaks, logfc_colors)
  clinical_stars <- make_star_matrix(clinical_mat_p, p_cutoff = alignment_p_cutoff)

  heatmap <- ComplexHeatmap::Heatmap(
    clinical_mat_logFC,
    name = "Exercise response (log2FC)",
    col = exercise_logfc_col_fun,
    na_col = na_color,
    top_annotation = clinical_top_ha,
    left_annotation = clinical_row_ha,
    row_split = safe_row_meta_clinical$interpretation_group,
    row_labels = safe_row_meta_clinical$gene_symbol,
    cluster_rows = FALSE,
    cluster_row_slices = FALSE,
    width = grid::unit(ncol(clinical_mat_logFC) * 3.5, "mm"),
    row_title_rot = 0,
    row_title_gp = grid::gpar(fontsize = 14, fontface = "bold"),
    cluster_columns = FALSE,
    column_split = clinical_column_split,
    column_title = rep(unname(view_labels[view_names]), times = length(sex_levels)),
    column_title_gp = grid::gpar(fontsize = 8, fontface = "bold"),
    show_column_names = FALSE,
    show_column_dend = FALSE,
    column_gap = grid::unit(c(1.5, 3.5, 1.5, 0), "mm"),
    row_gap = grid::unit(3, "mm"),
    row_names_gp = grid::gpar(fontsize = 9),
    rect_gp = grid::gpar(col = "grey92", lwd = 0.25),
    cell_fun = function(j, i, x, y, width, height, fill) {
      if (nzchar(clinical_stars[i, j])) {
        grid::grid.text(
          clinical_stars[i, j],
          x,
          y,
          gp = grid::gpar(fontsize = 10, fontface = "bold", col = "grey10")
        )
      }
    },
    heatmap_legend_param = list(
      title = expression("Exercise response (log"[2] * "FC)"),
      title_gp = grid::gpar(fontsize = 10, fontface = "bold"),
      labels_gp = grid::gpar(fontsize = 10)
    )
  )

  output_files <- list()

  if (save_outputs) {
    output_files$heatmap <- file.path(output_dir, plot_file)
    save_complex_heatmap(
      heatmap = heatmap, output_file = output_files$heatmap,
      width = width, height = height, dpi = dpi,
      draw_args = list(
        heatmap_legend_side = "right",
        annotation_legend_side = "right",
        merge_legends = FALSE
      )
    )
  }

  list(
    heatmap = heatmap,
    clingen_raw = clingen_raw,
    clingen_clean = clingen_clean,
    safe_row_meta_ordered = safe_row_meta_ordered,
    safe_row_meta_clinical = safe_row_meta_clinical,
    safe_effect_long = safe_effect_long,
    latest_row_effects = latest_row_effects,
    safe_row_interpretation = safe_row_interpretation,
    clinical_mat_logFC = clinical_mat_logFC,
    clinical_mat_p = clinical_mat_p,
    clinical_col_tbl = clinical_col_tbl,
    output_files = output_files
  )
}
