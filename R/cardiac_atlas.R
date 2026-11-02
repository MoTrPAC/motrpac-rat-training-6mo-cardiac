# Cardiac Atlas
# Reusable calculations and plotting; display selections are supplied by analysis callers.

#' Prepare Cvd Datasets For Rat
#'
#' This is the first CVD-comparison analysis step. It reads the CVD Atlas export,
#' selects cardiac disease datasets, builds transcript/protein disease-gene
#' tables and rat-mapping counts, and preserves the ortholog-mapping figure.
#'
#' @param cvd_atlas_dir Directory containing the Atlas input files, including
#'   `ID_deg_dataset.txt`, and `DEP.csv`.
#' @param feature_to_gene Project feature-to-gene annotation table.
#' @param cardiac_tissues CVD Atlas tissue labels to retain.
#' @param disease_standards CVD Atlas standardized disease labels to retain.
#' @param save_outputs Logical. Write tables/plot when `TRUE`.
#' @param mapping_label_x X-position for total-feature labels in the plot.
#' @param rerun Explicitly refresh Atlas tables and the mapping figure.
#' @return Selected disease-gene tables, mapping summary, output filenames and
#'   the plot when drawn. Existing files are required and reused by default.
prepare_cvd_datasets_for_rat <- function(cvd_atlas_dir,
                                         feature_to_gene, cardiac_tissues, disease_standards,
                                         output_dir = NULL,
                                         save_outputs = !is.null(output_dir),
                                         mapping_plot_file = "rat_orthologous_available_features.png",
                                         mapping_label_x = 5,
                                         rerun = FALSE, redraw = FALSE)
{
  output_files <- if (!is.null(output_dir)) list(
    cvd_genes = file.path(output_dir, "cvd_atlas_transcriptomic_genes.tsv"),
    cvd_proteins = file.path(output_dir, "cvd_atlas_proteomic_genes.tsv"),
    mapping_summary = file.path(output_dir, "cvd_atlas_rat_mapping_summary.tsv"),
    mapping_plot = file.path(output_dir, mapping_plot_file)
  ) else list()
  if (!isTRUE(rerun)) {
    if (is.null(output_dir)) stop("Provide output_dir to reuse saved Atlas tables.", call. = FALSE)
    require_saved_tables(unlist(output_files[c("cvd_genes", "cvd_proteins", "mapping_summary")]))
    cvd_genes <- as.data.frame(data.table::fread(output_files$cvd_genes))
    cvd_proteins <- as.data.frame(data.table::fread(output_files$cvd_proteins))
    mapping_summary <- as.data.frame(data.table::fread(output_files$mapping_summary))
  } else {
    cvd_omic_order <- c("Transcriptomic", "Proteomic")

    required_files <- file.path(
      cvd_atlas_dir,
      c("merged_dataset_info.csv", "ID_deg_dataset.txt", "DEP.csv")
    )
    missing_files <- required_files[!file.exists(required_files)]

    if (length(missing_files) > 0) {
      stop(
        "Missing CVD Atlas input file(s):\n",
        paste(missing_files, collapse = "\n"),
        call. = FALSE
      )
    }

    if (save_outputs) {
      dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
    }

    dataset_info <- data.table::fread(
      file.path(cvd_atlas_dir, "merged_dataset_info.csv")
    ) |>
      as.data.frame()

    selected_datasets <- dataset_info |>
      dplyr::filter(Tissue %in% cardiac_tissues) |>
      dplyr::filter(Standard %in% disease_standards)

    selected_dataset_ids <- unique(selected_datasets$Dataset_ID)

    gene_raw <- data.table::fread(
      file.path(cvd_atlas_dir, "ID_deg_dataset.txt"),
      sep = "\t",
      header = TRUE
    ) |>
      as.data.frame()

    protein_raw <- data.table::fread(
      file.path(cvd_atlas_dir, "DEP.csv"),
      sep = ",",
      header = TRUE,
      check.names = TRUE
    ) |>
      as.data.frame()

    cvd_genes <- gene_raw |>
      dplyr::filter(CVDS %in% selected_dataset_ids) |>
      dplyr::transmute(
        CVD_omic = "Transcriptomic",
        disease = Standard,
        dataset = CVDS,
        tissue = Tissue,
        human_gene_name = toupper(Gene),
        cvd_logFC = log2FC,
        cvd_pvalue = Pvalue,
        cvd_padj = adjPvalue
      ) |>
      dplyr::filter(!is.na(human_gene_name), human_gene_name != "") |>
      dplyr::distinct()

    cvd_proteins <- protein_raw |>
      dplyr::filter(Dataset %in% selected_dataset_ids) |>
      dplyr::transmute(
        CVD_omic = "Proteomic",
        disease = Mapped.disease,
        dataset = Dataset,
        tissue = NA_character_,
        human_gene_name = toupper(Gene),
        cvd_logFC = Average.log2FC,
        cvd_pvalue = P.value,
        cvd_padj = NA_real_
      ) |>
      dplyr::filter(!is.na(human_gene_name), human_gene_name != "") |>
      dplyr::distinct()

    rat_human_map <- feature_to_gene |>
      dplyr::transmute(
        human_gene_name = toupper(human_gene_name),
        rat_ensembl_id = rat_ensembl_id,
        rat_gene_name = rat_gene_name,
        rat_entrez_id = rat_entrez_id
      ) |>
      dplyr::filter(!is.na(human_gene_name), human_gene_name != "") |>
      dplyr::distinct(human_gene_name, .keep_all = TRUE)

    mapped_genes <- dplyr::bind_rows(cvd_genes, cvd_proteins) |>
      dplyr::left_join(rat_human_map, by = "human_gene_name") |>
      dplyr::mutate(
        rat_mapping_status = dplyr::if_else(
          !is.na(rat_gene_name) |
            !is.na(rat_ensembl_id) |
            !is.na(rat_entrez_id),
          "Mapped to rat",
          "Unmapped to rat"
        )
      )

    mapping_summary <- mapped_genes |>
      dplyr::distinct(CVD_omic, disease, human_gene_name, rat_mapping_status) |>
      dplyr::count(CVD_omic, disease, rat_mapping_status, name = "n_genes") |>
      dplyr::group_by(CVD_omic, disease) |>
      dplyr::mutate(
        total_cvd_genes = sum(n_genes),
        pct = 100 * n_genes / total_cvd_genes,
        CVD_omic = factor(CVD_omic, levels = cvd_omic_order)
      ) |>
      dplyr::ungroup() |>
      dplyr::arrange(CVD_omic, disease, rat_mapping_status)

    if (save_outputs) {
      data.table::fwrite(cvd_genes, output_files$cvd_genes, sep = "\t")
      data.table::fwrite(cvd_proteins, output_files$cvd_proteins, sep = "\t")
      data.table::fwrite(mapping_summary, output_files$mapping_summary, sep = "\t")
    }
  }

  mapping_plot <- NULL
  if (save_outputs && (isTRUE(rerun) || isTRUE(redraw) || !file.exists(output_files$mapping_plot))) {
    disease_order <- mapping_summary |>
      dplyr::group_by(disease) |>
      dplyr::summarise(total_cvd_genes = sum(n_genes), .groups = "drop") |>
      dplyr::arrange(total_cvd_genes) |>
      dplyr::pull(disease)

    mapping_plot <- build_cvd_rat_mapping_plot(
      mapping_summary = mapping_summary,
      disease_order = disease_order,
      mapping_label_x = mapping_label_x
    )

    ggplot2::ggsave(output_files$mapping_plot, mapping_plot, width = 8, height = 4, dpi = 600)
  }

  list(cvd_genes = cvd_genes, cvd_proteins = cvd_proteins,
       mapping_summary = mapping_summary, mapping_plot = mapping_plot,
       output_files = output_files)
}

#' Prepare Cached Heart–CVD Evidence for Remodeling Panels
#'
#' @description
#' Reads the three CVD tables shared by the metabolic disease-focus and stress
#' remodeling panels in the multi-omics/cross-tissue callers, or builds them from the local
#' Atlas export and HEART inputs only on an explicit rerun. Uses the existing
#' CVD dataset, overlap and direction helpers without running the report pipeline.
#'
#' @param selected_features MOFA feature table with gene annotations, raw views,
#'   factors, and female/male correlations and adjusted p-values.
#' @param list_norm_data HEART normalized matrices, used for the measured universe.
#' @param feature_to_gene Rat-to-human feature annotation table.
#' @param list_de_test HEART differential results with abundance-layer timewise DE.
#' @param cvd_atlas_dir Local Atlas directory containing `merged_dataset_info.csv`,
#'   `ID_deg_dataset.txt` and `DEP.csv`.
#' @param cardiac_tissues,disease_standards Configured Atlas tissue/disease selections.
#' @param output_files Named paths `direction`, `Proteomic` and `Transcriptomic`.
#'   Parent directories are created before the three TSV tables are written.
#' @param cor_cutoff,padj_cutoff Inclusive MOFA selection thresholds.
#' @param factor_trend_map Configured sex-specific MOFA trend assignments.
#' @param abundance_views Exercise abundance views used for direction comparisons.
#' @param rerun Rebuild all three tables even if they exist; use after changing inputs.
#'
#' @details
#' Only abundance views are tested. BH adjustment is performed independently per
#' view by the shared overlap helper, preserving the full CVD step's abundance
#' results and its requirement for significant overlap before assigning direction.
#' All disease genes and the full measured background are retained. No enrichment
#' heatmaps, recovery analyses, candidate plots or QC outputs are saved.
#'
#' @return List with `direction` and `disease_tables` (Proteomic/Transcriptomic),
#'   read from the saved TSV files and ready for `plot_cardiac_remodeling_heatmap()`.
#' @md
prepare_cvd_remodeling_inputs <- function(
    selected_features, list_norm_data, feature_to_gene, list_de_test,
    cvd_atlas_dir = PATH.CVD_ATLAS_DIR,
    cardiac_tissues = PARAM.CVD_CARDIAC_CORE_TISSUES,
    disease_standards = PARAM.CVD_PRIMARY_DISEASE_STANDARDS,
    output_files = list(
      direction = CVD_ATLAS_DIRECTION_GENES_FILE,
      Proteomic = CVD_ATLAS_PROTEOMIC_GENES_FILE,
      Transcriptomic = CVD_ATLAS_TRANSCRIPTOMIC_GENES_FILE
    ),
    cor_cutoff = PARAM.CVD_SELECTED_FEATURE_COR_CUTOFF,
    padj_cutoff = PARAM.CVD_SELECTED_FEATURE_PADJ_CUTOFF,
    factor_trend_map = PARAM.MOFA_FACTOR_TREND_CATEGORIES,
    abundance_views = PARAM.CVD_ABUNDANCE_VIEWS,
    rerun = FALSE
) {
  # 1. Require the complete cache unless explicitly refreshing all three tables.
  required <- c("direction", "Proteomic", "Transcriptomic")
  if (!all(required %in% names(output_files))) {
    stop("output_files requires direction, Proteomic and Transcriptomic paths.", call. = FALSE)
  }
  output_files <- output_files[required]
  if (!isTRUE(rerun)) {
    require_saved_tables(unlist(output_files))
  } else {
    # 2. Select the same cardiac Atlas datasets as the full CVD comparison.
    cvd <- prepare_cvd_datasets_for_rat(
      cvd_atlas_dir = cvd_atlas_dir, feature_to_gene = feature_to_gene,
      cardiac_tissues = cardiac_tissues, disease_standards = disease_standards,
      save_outputs = FALSE, rerun = TRUE
    )
    cvd_long <- dplyr::bind_rows(cvd$cvd_genes, cvd$cvd_proteins) |>
      dplyr::select(CVD_omic, disease, dataset, human_gene_name, cvd_logFC) |>
      dplyr::distinct()

    # 3. Test abundance-layer overlaps against the full measured gene universe.
    omic_map <- cvd_default_omic_name_map()[abundance_views]
    universe <- cvd_build_rat_universe_by_omic(
      list_norm_data, feature_to_gene, omic_name_map = omic_map
    )
    gene_universe <- dplyr::distinct(universe, view_raw, human_gene_name)
    disease_sets <- cvd_project_sets_to_omics(cvd_long, gene_universe, abundance_views)
    selected <- cvd_selected_mofa_by_sex_omic_trend(
      selected_features, universe, cor_cutoff, padj_cutoff, factor_trend_map
    )
    enrichment <- cvd_run_overlap_enrichment(selected, disease_sets, gene_universe)
    direction <- cvd_prepare_exercise_direction(
      cvd_long, enrichment, selected, gene_universe, feature_to_gene, list_de_test,
      omic_name_map = omic_map, abundance_views = abundance_views
    )$cvd_exercise_direction

    # 4. Save only the three shared inputs at their configured CVD locations.
    tables <- list(direction = direction, Proteomic = cvd$cvd_proteins,
                   Transcriptomic = cvd$cvd_genes)
    for (name in required) {
      dir.create(dirname(output_files[[name]]), recursive = TRUE, showWarnings = FALSE)
      data.table::fwrite(tables[[name]], output_files[[name]], sep = "\t")
    }
  }
  tables <- lapply(output_files, data.table::fread)
  list(direction = tables$direction,
       disease_tables = tables[c("Proteomic", "Transcriptomic")])
}

#' Build Cvd Rat Mapping Plot
#'
#' This helper is intentionally plot-only; `prepare_cvd_datasets_for_rat()` owns
#' saving it as part of the first analysis step.
#'
#' @param mapping_summary Mapping summary table from
#'   `prepare_cvd_datasets_for_rat()`.
#' @param disease_order Character vector defining the disease display order.
#' @param mapping_label_x X-position for total-feature labels in the plot.
#' @return A `ggplot` object showing rat ortholog mapping coverage by CVD Atlas
#'   omic and disease.
build_cvd_rat_mapping_plot <- function(mapping_summary,
                                       disease_order,
                                       mapping_label_x = 5)
{

  mapping_total_labels <- mapping_summary |>
    dplyr::distinct(CVD_omic, disease, total_cvd_genes) |>
    dplyr::mutate(
      CVD_omic = factor(CVD_omic, levels = c("Transcriptomic", "Proteomic")),
      disease = factor(disease, levels = disease_order),
      label = paste0("n=", total_cvd_genes),
      x_label = mapping_label_x
    )

  mapping_summary |>
    dplyr::mutate(
      CVD_omic = factor(CVD_omic, levels = c("Transcriptomic", "Proteomic")),
      disease = factor(disease, levels = disease_order),
      rat_mapping_status = factor(
        rat_mapping_status,
        levels = c("Mapped to rat", "Unmapped to rat")
      )
    ) |>
    ggplot2::ggplot(ggplot2::aes(x = pct, y = disease, fill = rat_mapping_status)) +
    ggplot2::geom_col(width = 0.72, color = "white", linewidth = 0.2,
                      position = ggplot2::position_stack(reverse = TRUE)) +
    ggplot2::geom_text(
      data = mapping_total_labels,
      ggplot2::aes(x = x_label, y = disease, label = label),
      inherit.aes = FALSE,
      hjust = 0,
      size = 2.8,
      fontface = "bold",
      color = "white"
    ) +
    ggplot2::facet_wrap(~ CVD_omic, nrow = 1) +
    ggplot2::scale_fill_manual(
      values = c("Mapped to rat" = "#3B7EA1", "Unmapped to rat" = "grey78")
    ) +
    ggplot2::scale_x_continuous(
      labels = function(x) paste0(x, "%"),
      limits = c(0, 100),
      oob = scales::squish,
      expand = ggplot2::expansion(mult = c(0, 0.02))
    ) +
    ggplot2::labs(
      x = "CVD Atlas genes with rat ortholog",
      y = NULL,
      fill = NULL
    ) +
    ggplot2::theme_classic(base_size = 11) +
    ggplot2::theme(
      axis.text.y = ggplot2::element_text(size = 8.5),
      axis.ticks.y = ggplot2::element_blank(),
      axis.line.y = ggplot2::element_blank(),
      panel.grid.major.x = ggplot2::element_line(color = "grey88", linewidth = 0.35),
      strip.background = ggplot2::element_rect(fill = "grey92", color = NA),
      strip.text = ggplot2::element_text(face = "bold"),
      legend.position = "bottom"
    )
}

#' Reuse or Explicitly Refresh CVD Atlas Enrichment and Direction
#' @description Preserves the original quantified backgrounds, per-layer Fisher
#'   tests/BH adjustment and sex/trend-specific gene direction calls. Default
#'   execution reads saved statistics and direction genes, and reuses the PNG.
#'   Only the two canonical tables and retained heatmap are exported.
#' @param cvd_genes,cvd_proteins Saved Atlas transcript/protein effect tables.
#' @param selected_features MOFA-selected feature associations.
#' @param list_norm_data Quantified HEART matrices defining gene backgrounds.
#' @param feature_to_gene Feature-to-gene annotation table.
#' @param list_de_test HEART differential results.
#' @param output_dir Directory containing saved tables and the retained PNG.
#' @param cor_cutoff,padj_cutoff Inclusive MOFA feature-selection thresholds.
#' @param factor_trend_map Sex-specific cardiac factor/trend assignments.
#' @param omic_name_map Mapping of raw views to annotation molecular layers.
#' @param abundance_views Views with abundance direction comparisons.
#' @param omic_name,omic_order,omic_colors Molecular-layer labels/order/palette.
#' @param heatmap_max_color High-end enrichment color.
#' @param female_color,male_color Sex annotation colors.
#' @param direction_colors Direction comparison palette.
#' @param output_file Retained heatmap filename.
#' @param save_outputs Save the canonical tables/figure when TRUE.
#' @param width,height,res Figure dimensions and PNG resolution.
#' @param disease_labels Optional display abbreviations.
#' @param rerun Explicitly recompute and replace the saved enrichment/direction.
#' @return Heatmap when drawn, saved statistics, direction genes/summary and paths.
run_cvd_overlap_enrichment_direction_step <- function(cvd_genes,
                                                      cvd_proteins, selected_features,
                                                      list_norm_data, feature_to_gene, list_de_test,
                                                      output_dir,
                                                      cor_cutoff = 0.4,
                                                      padj_cutoff = 0.05,
                                                      factor_trend_map = NULL,
                                                      omic_name_map = cvd_default_omic_name_map(),
                                                      abundance_views = c("Transcriptomic", "Proteomic"),
                                                      omic_name, omic_order, omic_colors,
                                                      heatmap_max_color, female_color, male_color,
                                                      direction_colors = c(
                                                        "Same as CVD" = "#B2182B",
                                                        "Opposite to CVD" = "#2166AC"
                                                      ),
                                                      output_file = "CVD_enrichment_and_direction_aligned_heatmap.png",
                                                      save_outputs = TRUE,
                                                      width = 12,
                                                      height = 4.7,
                                                      res = 600,
                                                      disease_labels = NULL,
                                                      rerun = FALSE, redraw = FALSE)
{
  output_files <- list(
    enrichment_stats = file.path(output_dir, "cvd_overlap_enrichment_stats.tsv"),
    cvd_exercise_direction = file.path(output_dir, "cvd_exercise_direction_genes.tsv"),
    heatmap = file.path(output_dir, output_file)
  )
  if (!isTRUE(rerun)) {
    require_saved_tables(unlist(output_files[c("enrichment_stats", "cvd_exercise_direction")]))
    enrichment_stats <- as.data.frame(data.table::fread(output_files$enrichment_stats))
    cvd_exercise_direction <- as.data.frame(data.table::fread(output_files$cvd_exercise_direction))
  } else {
    rat_universe_by_omic <- cvd_build_rat_universe_by_omic(
      list_norm_data = list_norm_data,
      feature_to_gene = feature_to_gene,
      omic_name_map = omic_name_map
    )

    rat_universe_gene_by_omic <- rat_universe_by_omic |>
      dplyr::distinct(view_raw, human_gene_name)

    cvd_long <- dplyr::bind_rows(cvd_genes, cvd_proteins) |>
      dplyr::select(CVD_omic, disease, dataset, human_gene_name, cvd_logFC) |>
      dplyr::distinct()

    cvd_sets_by_omic <- cvd_project_sets_to_omics(
      cvd_long = cvd_long,
      rat_universe_gene_by_omic = rat_universe_gene_by_omic,
      view_names = names(omic_name_map)
    )

    mofa_selected_by_sex_omic_trend <- cvd_selected_mofa_by_sex_omic_trend(
      selected_features = selected_features,
      rat_universe_by_omic = rat_universe_by_omic,
      cor_cutoff = cor_cutoff,
      padj_cutoff = padj_cutoff,
      factor_trend_map = factor_trend_map
    )

    enrichment_stats <- cvd_run_overlap_enrichment(
      mofa_selected_by_sex_omic_trend = mofa_selected_by_sex_omic_trend,
      cvd_sets_by_omic = cvd_sets_by_omic,
      rat_universe_gene_by_omic = rat_universe_gene_by_omic
    )

    direction_data <- cvd_prepare_exercise_direction(
      cvd_long = cvd_long,
      enrichment_stats = enrichment_stats,
      mofa_selected_by_sex_omic_trend = mofa_selected_by_sex_omic_trend,
      rat_universe_gene_by_omic = rat_universe_gene_by_omic,
      feature_to_gene = feature_to_gene,
      list_de_test = list_de_test,
      omic_name_map = omic_name_map,
      abundance_views = abundance_views
    )

    cvd_exercise_direction <- direction_data$cvd_exercise_direction
    if (save_outputs) {
      safe_mkdir(output_dir)
      data.table::fwrite(enrichment_stats, output_files$enrichment_stats, sep = "\t")
      data.table::fwrite(cvd_exercise_direction, output_files$cvd_exercise_direction, sep = "\t")
    }
  }
  direction_data <- list(direction_tile = cvd_summarize_exercise_direction(cvd_exercise_direction))
  heatmap <- NULL
  if (!save_outputs || isTRUE(rerun) || isTRUE(redraw) || !file.exists(output_files$heatmap)) {
    enrichment_heatmap_data <- cvd_prepare_enrichment_heatmap_data(
      enrichment_stats = enrichment_stats,
      omic_name = omic_name,
      omic_order = omic_order
    )

    direction_heatmap_data <- cvd_prepare_direction_heatmap_data(
      direction_tile = direction_data$direction_tile,
      col_info = enrichment_heatmap_data$col_info,
      disease_order = enrichment_heatmap_data$disease_order,
      abundance_views = abundance_views,
      omic_name = omic_name,
      omic_order = omic_order
    )

    heatmap <- build_cvd_enrichment_direction_heatmap(
      mat_signal = enrichment_heatmap_data$mat_signal,
      mat_overlap = enrichment_heatmap_data$mat_overlap,
      mat_direction = direction_heatmap_data$mat_direction,
      mat_direction_n = direction_heatmap_data$mat_direction_n,
      col_info = enrichment_heatmap_data$col_info,
      direction_col_info = direction_heatmap_data$direction_col_info,
      omic_colors = omic_colors,
      heatmap_max_color = heatmap_max_color,
      female_color = female_color,
      male_color = male_color,
      direction_colors = direction_colors,
      disease_labels = disease_labels
    )

    if (save_outputs) {
      save_complex_heatmap(
        heatmap = heatmap, output_file = output_files$heatmap,
        width = width, height = height, dpi = res,
        draw_args = list(
          heatmap_legend_side = "right",
          annotation_legend_side = "right",
          merge_legends = TRUE,
          padding = grid::unit(c(4, 28, 4, 4), "mm")
        )
      )
    }
  }
  list(heatmap = heatmap, enrichment_stats = enrichment_stats,
       cvd_exercise_direction = cvd_exercise_direction,
       direction_summary = direction_data$direction_tile, output_files = output_files)
}

#' Export the Manuscript CVD Atlas Gene-Pattern Summary
#' @description One row per significant-overlap disease/gene/omic/trend/sex
#'   context. Gene symbols are human Atlas ortholog names. Sustained is the saved
#'   Continuous program. Abundance patterns reuse saved direction calls;
#'   phosphorylation patterns remain NA. Sex is retained because calls can differ.
#' @param enrichment_stats Saved overlap Fisher/BH statistics with overlap_genes.
#' @param cvd_exercise_direction Saved abundance gene-direction calls.
#' @param output_file Manuscript TSV filename.
#' @param overwrite Refresh the summary from saved inputs when TRUE.
#' @return The manuscript table, reused from disk when already present.
export_cvd_atlas_gene_summary <- function(
    enrichment_stats, cvd_exercise_direction, output_file, overwrite = FALSE
) {
  if (!isTRUE(overwrite) && file.exists(output_file)) {
    return(as.data.frame(data.table::fread(output_file, na.strings = "NA")))
  }
  overlap <- enrichment_stats |>
    dplyr::filter(.data$significant,
      .data$view_raw %in% c("Transcriptomic", "Proteomic", "Phosphorylation")) |>
    dplyr::select("disease", "Sex", "view_raw", "Trend", "overlap_genes") |>
    tidyr::separate_rows("overlap_genes", sep = ",") |>
    dplyr::mutate(human_gene_name = trimws(.data$overlap_genes)) |>
    dplyr::filter(!is.na(.data$human_gene_name), .data$human_gene_name != "") |>
    dplyr::select(-"overlap_genes") |>
    dplyr::distinct()
  direction <- cvd_exercise_direction |>
    dplyr::select("disease", "Sex", "view_raw", "Trend", "human_gene_name", "direction_relation") |>
    dplyr::distinct()
  summary <- overlap |>
    dplyr::left_join(direction,
      by = c("disease", "Sex", "view_raw", "Trend", "human_gene_name"), relationship = "one-to-one") |>
    dplyr::transmute(
      disease, gene_name = .data$human_gene_name, omic = .data$view_raw,
      trend = dplyr::recode(.data$Trend, Continuous = "Sustained", Transient = "Transient"),
      pattern = dplyr::case_when(
        .data$view_raw == "Phosphorylation" ~ NA_character_,
        .data$direction_relation == "Same as CVD" ~ "Similar",
        .data$direction_relation == "Opposite to CVD" ~ "Opposed",
        TRUE ~ NA_character_
      ),
      sex = .data$Sex
    ) |>
    dplyr::arrange(.data$disease, .data$omic, .data$trend, .data$sex, .data$gene_name)
  safe_mkdir(dirname(output_file))
  data.table::fwrite(summary, output_file, sep = "\t", na = "NA")
  as.data.frame(summary)
}

#' Cvd Default Bio Category Levels
#'
#' @param include_other Logical. Include the unclassified category when `TRUE`.
#' @return Character vector of biological category levels.
cvd_default_bio_category_levels <- function(include_other = FALSE) {

  levels <- c(
    "Cardiac structure / function", "Cardiomyopathy", "Mitochondrial energy",
    "Lipid / fuel metabolism", "Translation / protein turnover",
    "Immune / coagulation"
  )

  if (include_other) {
    levels <- c(levels, "Other / not classified")
  }

  levels
}

#' Cvd Classify Bio Terms
#'
#' @param term_name Character vector of pathway or GO term names.
#' @param source_db Character vector naming the source database.
#' @return Character vector of biological category labels, or `NA` when no
#'   category rule matches.
cvd_classify_bio_terms <- function(term_name, source_db = NA_character_) {

  term_lower <- tolower(term_name)
  source_db <- as.character(source_db)

  dplyr::case_when(
    grepl("cardiomyopathy", term_lower) ~ "Cardiomyopathy",
    grepl(
      paste(
        c(
          "immune", "immun", "complement", "coagulat", "cytokine",
          "chemokine", "interferon", "inflamm", "leukocyte",
          "lymphocyte", "myeloid", "neutrophil", "macrophage",
          "antigen", "humoral", "platelet", "hemostasis",
          "defense response"
        ),
        collapse = "|"
      ),
      term_lower
    ) ~ "Immune / coagulation",
    grepl(
      paste(
        c(
          "ribosome", "translation", "translational", "protein turnover",
          "proteasome", "ubiquitin", "protein folding", "protein catabolic",
          "protein stabilization", "chaperone"
        ),
        collapse = "|"
      ),
      term_lower
    ) ~ "Translation / protein turnover",
    grepl(
      paste(
        c(
          "mitochond", "respiratory electron", "electron transport",
          "oxidative phosphorylation", "respiratory chain",
          "aerobic respiration", "tricarboxylic", "nadh",
          "atp synthesis", "mitochondrial membrane", "mitochondrial matrix"
        ),
        collapse = "|"
      ),
      term_lower
    ) | source_db == "MitoCarta" ~ "Mitochondrial energy",
    grepl(
      paste(
        c(
          "lipid", "fatty acid", "ppar", "peroxisome", "acyl-coa",
          "acyl coa", "glucagon", "cholesterol", "steroid",
          "triglyceride", "glycerolipid", "beta-oxidation", "pyruvate",
          "oxoacid", "amino acid catabolic", "branched-chain amino acid",
          "valine", "leucine", "isoleucine", "acetyl-coa", "acetyl coa",
          "glycolysis", "glucose", "carbohydrate metabolic",
          "organic acid metabolic"
        ),
        collapse = "|"
      ),
      term_lower
    ) ~ "Lipid / fuel metabolism",
    grepl(
      paste(
        c(
          "muscle", "cardiac", "heart", "sarcomere", "cytoskeleton",
          "actin", "myofibril", "contract", "conduction", "calcium ion",
          "ion transport", "extracellular matrix", "collagen", "integrin",
          "adhesion", "cell junction", "membrane depolarization",
          "action potential", "voltage-gated"
        ),
        collapse = "|"
      ),
      term_lower
    ) ~ "Cardiac structure / function",
    TRUE ~ NA_character_
  )
}

#' Cvd Collapse Terms
#'
#' @param x Character vector of terms.
#' @param max_terms Maximum number of unique terms to show before adding a
#'   summary suffix.
#' @return Character scalar, or `NA_character_` when no terms are available.
cvd_collapse_terms <- function(x, max_terms = 12) {

  x <- sort(unique(stats::na.omit(as.character(x))))
  if (length(x) == 0) {
    return(NA_character_)
  }

  shown <- head(x, max_terms)
  suffix <- if (length(x) > max_terms) {
    paste0("; ... +", length(x) - max_terms, " more")
  } else {
    ""
  }

  paste0(paste(shown, collapse = "; "), suffix)
}

#' Cvd Build Significant Ora Gene Function Map
#'
#' @param padj_cutoff Adjusted p-value cutoff used when a `significant` column
#'   is not available.
#' @return A tibble mapping human genes to biological categories and supporting
#'   enrichment evidence.
cvd_build_significant_ora_gene_function_map <- function(enrichment_dir,
                                                        enrichment_files = c(
                                                          KEGG = "KEGG_ORA_factor_quantified.tsv",
                                                          REAC = "REAC_ORA_factor_quantified.tsv",
                                                          GO_BP = "GO_BP_ORA_factor_quantified.tsv",
                                                          MitoCarta = "MitoCarta_ORA_factor_quantified.tsv"
                                                        ),
                                                        padj_cutoff = 0.05) {

  if (is.null(enrichment_dir) || !dir.exists(enrichment_dir)) {
    stop("Provide a readable enrichment_dir containing the ORA enrichment tables.", call. = FALSE)
  }

  enrichment_paths <- file.path(enrichment_dir, enrichment_files)
  existing_paths <- enrichment_paths[file.exists(enrichment_paths)]

  if (length(existing_paths) == 0) {
    stop("No enrichment files were found in enrichment_dir.", call. = FALSE)
  }

  purrr::imap_dfr(
    existing_paths,
    function(path_i, db_i) {
      enrichment_i <- data.table::fread(path_i) |>
        as.data.frame() |>
        dplyr::mutate(enrichment_db = db_i)

      if ("significant" %in% colnames(enrichment_i)) {
        enrichment_i$significant_for_map <- as.logical(enrichment_i$significant)
      } else if ("p.adjust" %in% colnames(enrichment_i)) {
        enrichment_i$significant_for_map <- enrichment_i$p.adjust <= padj_cutoff
      } else if ("p_value" %in% colnames(enrichment_i)) {
        enrichment_i$significant_for_map <- enrichment_i$p_value <= padj_cutoff
      } else {
        enrichment_i$significant_for_map <- FALSE
      }

      enrichment_i
    }
  ) |>
    dplyr::filter(.data$significant_for_map) |>
    dplyr::mutate(
      term_name = as.character(.data$term_name),
      intersection = as.character(.data$intersection),
      bio_category = cvd_classify_bio_terms(.data$term_name, .data$enrichment_db)
    ) |>
    dplyr::filter(!is.na(.data$bio_category),
                  !is.na(.data$intersection),
                  .data$intersection != "") |>
    tidyr::separate_rows("intersection", sep = "[/,]") |>
    dplyr::mutate(human_gene_name = toupper(trimws(.data$intersection))) |>
    dplyr::filter(!is.na(.data$human_gene_name), .data$human_gene_name != "") |>
    dplyr::group_by(.data$human_gene_name, .data$bio_category) |>
    dplyr::summarise(
      classification_sources = "Significant ORA term",
      support_terms = cvd_collapse_terms(.data$term_name),
      support_dbs = cvd_collapse_terms(.data$enrichment_db),
      .groups = "drop"
    )
}

#' Cvd Build Go Gene Function Map
#'
#' @param human_gene_names Human gene symbols to classify.
#' @return A tibble mapping human genes to biological categories and supporting
#'   GO evidence. Returns an empty tibble when annotation packages are absent.
cvd_build_go_gene_function_map <- function(human_gene_names) {

  if (!requireNamespace("AnnotationDbi", quietly = TRUE) ||
      !requireNamespace("org.Hs.eg.db", quietly = TRUE) ||
      !requireNamespace("GO.db", quietly = TRUE)) {
    return(tibble::tibble(
      human_gene_name = character(),
      bio_category = character(),
      classification_sources = character(),
      support_terms = character(),
      support_dbs = character()
    ))
  }

  human_gene_names <- sort(unique(stats::na.omit(toupper(human_gene_names))))

  if (length(human_gene_names) == 0) {
    return(tibble::tibble(
      human_gene_name = character(),
      bio_category = character(),
      classification_sources = character(),
      support_terms = character(),
      support_dbs = character()
    ))
  }

  go_raw <- suppressMessages(
    AnnotationDbi::select(
      org.Hs.eg.db::org.Hs.eg.db,
      keys = human_gene_names,
      keytype = "SYMBOL",
      columns = c("SYMBOL", "GOALL", "ONTOLOGYALL", "EVIDENCEALL")
    )
  ) |>
    tibble::as_tibble()

  go_terms <- suppressMessages(
    AnnotationDbi::select(
      GO.db::GO.db,
      keys = unique(stats::na.omit(go_raw$GOALL)),
      keytype = "GOID",
      columns = c("GOID", "TERM", "ONTOLOGY")
    )
  ) |>
    tibble::as_tibble()

  go_raw |>
    dplyr::filter(!is.na(.data$GOALL)) |>
    dplyr::left_join(go_terms, by = c("GOALL" = "GOID")) |>
    dplyr::mutate(
      human_gene_name = toupper(.data$SYMBOL),
      bio_category = cvd_classify_bio_terms(.data$TERM, "GO")
    ) |>
    dplyr::filter(!is.na(.data$bio_category)) |>
    dplyr::group_by(.data$human_gene_name, .data$bio_category) |>
    dplyr::summarise(
      classification_sources = "GO annotation",
      support_terms = cvd_collapse_terms(.data$TERM),
      support_dbs = "GO",
      .groups = "drop"
    )
}

#' Cvd Build Gene Function Category Map
#'
#' @param human_gene_names Human gene symbols to classify.
#' @param include_enrichment_terms Logical. Include significant ORA term evidence.
#' @param include_go_annotations Logical. Include GO annotation evidence.
#' @param include_other Logical. Add an unclassified category for genes without
#'   mapped evidence.
#' @return A tibble mapping genes to biological categories, evidence sources,
#'   supporting terms, and supporting databases.
cvd_build_gene_function_category_map <- function(human_gene_names,
                                                 enrichment_dir = NULL,
                                                 enrichment_files = c(
                                                   KEGG = "KEGG_ORA_factor_quantified.tsv",
                                                   REAC = "REAC_ORA_factor_quantified.tsv",
                                                   GO_BP = "GO_BP_ORA_factor_quantified.tsv",
                                                   MitoCarta = "MitoCarta_ORA_factor_quantified.tsv"
                                                 ),
                                                 include_enrichment_terms = TRUE,
                                                 include_go_annotations = TRUE,
                                                 include_other = TRUE) {

  human_gene_names <- sort(unique(stats::na.omit(toupper(human_gene_names))))

  maps <- list()

  if (include_enrichment_terms && !is.null(enrichment_dir) && dir.exists(enrichment_dir)) {
    maps$ora <- cvd_build_significant_ora_gene_function_map(
      enrichment_dir = enrichment_dir,
      enrichment_files = enrichment_files
    )
  }

  if (include_go_annotations) {
    maps$go <- cvd_build_go_gene_function_map(human_gene_names)
  }

  gene_function_map <- dplyr::bind_rows(maps) |>
    dplyr::filter(.data$human_gene_name %in% human_gene_names) |>
    dplyr::group_by(.data$human_gene_name, .data$bio_category) |>
    dplyr::summarise(
      classification_sources = cvd_collapse_terms(.data$classification_sources),
      support_terms = cvd_collapse_terms(.data$support_terms),
      support_dbs = cvd_collapse_terms(.data$support_dbs),
      .groups = "drop"
    )

  if (include_other) {
    other_genes <- setdiff(human_gene_names, unique(gene_function_map$human_gene_name))
    gene_function_map <- dplyr::bind_rows(
      gene_function_map,
      tibble::tibble(
        human_gene_name = other_genes,
        bio_category = "Other / not classified",
        classification_sources = "No mapped category",
        support_terms = NA_character_,
        support_dbs = NA_character_
      )
    )
  }

  gene_function_map |>
    dplyr::mutate(
      bio_category = factor(
        .data$bio_category,
        levels = cvd_default_bio_category_levels(include_other = TRUE)
      )
    ) |>
    dplyr::arrange(.data$bio_category, .data$human_gene_name)
}

#' Summarize CVD Gene Patterns by Biological Category
#' @description Reuses the saved gene/category assignments and retained sustained
#'   diverging-count PNG. Annotation rebuilding is explicit; the unused QC plot
#'   and its percentage summaries are no longer constructed or exported.
#' @param cvd_exercise_direction Saved gene-level disease direction calls.
#' @param selected_features Saved MOFA-selected feature associations.
#' @param output_dir Directory containing the category cache and PNG.
#' @param enrichment_dir,enrichment_files Retained global ORA tables.
#' @param cor_cutoff,padj_cutoff Inclusive feature-selection thresholds.
#' @param factor_trend_map Sex-specific factor/trend assignments.
#' @param include_enrichment_terms,include_go_annotations Annotation sources used on a rerun.
#' @param direction_colors Direction comparison palette.
#' @param summary_file Existing gene/category cache filename, retained for reuse.
#' @param diverging_plot_file Retained PNG filename.
#' @param diverging_trend_filter,diverging_categories Displayed trend/categories.
#' @param save_outputs Save the refreshed category cache and PNG when TRUE.
#' @param height,dpi,diverging_width Figure dimensions/resolution.
#' @param compact_diverging Wrap category labels and axis title.
#' @param rerun Explicitly rebuild category annotations and redraw the figure.
#' @return Category assignments, diverging plot/counts when drawn and filenames.
run_cvd_enrichment_category_summary_step <- function(
    cvd_exercise_direction, selected_features, output_dir, enrichment_dir,
    cor_cutoff = 0.4, padj_cutoff = 0.05, factor_trend_map = NULL,
    enrichment_files = c(KEGG = "KEGG_ORA_factor_quantified.tsv",
      REAC = "REAC_ORA_factor_quantified.tsv", GO_BP = "GO_BP_ORA_factor_quantified.tsv",
      MitoCarta = "MitoCarta_ORA_factor_quantified.tsv"),
    include_enrichment_terms = TRUE, include_go_annotations = TRUE,
    direction_colors = c("Same as CVD" = "#B2182B", "Opposite to CVD" = "#2166AC"),
    summary_file = "cvd_enrichment_category_qc.tsv",
    diverging_plot_file = "CVD_enrichment_category_diverging_counts_continuous.png",
    diverging_trend_filter = "Continuous",
    diverging_categories = c("Cardiac structure / function", "Immune / coagulation",
      "Lipid / fuel metabolism", "Mitochondrial energy", "Translation / protein turnover"),
    save_outputs = TRUE, height = 3.4, dpi = 600, diverging_width = 6,
    compact_diverging = FALSE, rerun = FALSE, redraw = FALSE
) {
  output_files <- list(
    category_summary = file.path(output_dir, summary_file),
    category_diverging_plot = file.path(output_dir, diverging_plot_file)
  )
  if (!isTRUE(rerun)) {
    require_saved_tables(output_files$category_summary)
    category_gene_direction <- as.data.frame(data.table::fread(output_files$category_summary))
  } else {
    selected_feature_factors <- selected_features |>
      dplyr::mutate(
        human_gene_name = toupper(.data$human_gene_name),
        factor = as.character(.data$factor),
        female_selected = !is.na(.data$female_correlation) &
          !is.na(.data$female_padj) &
          abs(.data$female_correlation) >= cor_cutoff &
          .data$female_padj <= padj_cutoff,
        male_selected = !is.na(.data$male_correlation) &
          !is.na(.data$male_padj) &
          abs(.data$male_correlation) >= cor_cutoff &
          .data$male_padj <= padj_cutoff
      ) |>
      dplyr::filter(!is.na(.data$human_gene_name), .data$human_gene_name != "") |>
      dplyr::select(
        human_gene_name, factor, view_raw, female_selected,
        male_selected
      ) |>
      tidyr::pivot_longer(
        cols = c("female_selected", "male_selected"),
        names_to = "Sex",
        values_to = "is_selected"
      ) |>
      dplyr::mutate(
        Sex = dplyr::recode(.data$Sex, female_selected = "Female", male_selected = "Male"),
        Trend = cvd_classify_mofa_trend(.data$factor, .data$Sex, factor_trend_map)
      ) |>
      dplyr::filter(.data$is_selected) |>
      dplyr::distinct(.data$Sex, .data$view_raw, .data$Trend, .data$human_gene_name, .data$factor)

    cvd_direction_with_factors <- cvd_exercise_direction |>
      dplyr::mutate(human_gene_name = toupper(.data$human_gene_name)) |>
      dplyr::filter(.data$direction_relation %in% names(direction_colors)) |>
      dplyr::inner_join(
        selected_feature_factors,
        by = c("Sex", "view_raw", "Trend", "human_gene_name"),
        relationship = "many-to-many"
      ) |>
      dplyr::distinct(
        .data$Sex, .data$Trend, .data$view_raw, .data$disease, .data$human_gene_name,
        .data$direction_relation,
        .data$factor
      )

    gene_category_map <- cvd_build_gene_function_category_map(
      human_gene_names = cvd_direction_with_factors$human_gene_name,
      enrichment_dir = enrichment_dir,
      enrichment_files = enrichment_files,
      include_enrichment_terms = include_enrichment_terms,
      include_go_annotations = include_go_annotations,
      include_other = TRUE
    )

    category_contexts <- cvd_direction_with_factors |>
      dplyr::left_join(
        gene_category_map,
        by = "human_gene_name",
        relationship = "many-to-many"
      ) |>
      dplyr::distinct(
        .data$Sex, .data$Trend, .data$view_raw, .data$disease, .data$human_gene_name,
        .data$direction_relation, .data$factor, .data$bio_category, .data$classification_sources,
        .data$support_terms,
        .data$support_dbs
      )

    category_gene_direction <- category_contexts |>
      dplyr::group_by(.data$Sex, .data$Trend, .data$bio_category, .data$human_gene_name) |>
      dplyr::summarise(
        n_similar_contexts = sum(.data$direction_relation == "Same as CVD"),
        n_opposed_contexts = sum(.data$direction_relation == "Opposite to CVD"),
        n_overlap_contexts = .data$n_similar_contexts + .data$n_opposed_contexts,
        n_diseases = dplyr::n_distinct(.data$disease),
        classification_sources = cvd_collapse_terms(.data$classification_sources),
        support_terms = cvd_collapse_terms(.data$support_terms),
        support_dbs = cvd_collapse_terms(.data$support_dbs),
        .groups = "drop"
      ) |>
      dplyr::mutate(
        direction_class = dplyr::case_when(
          .data$n_similar_contexts > 0 & .data$n_opposed_contexts > 0 ~ "Mixed",
          .data$n_opposed_contexts > 0 ~ "Opposed",
          .data$n_similar_contexts > 0 ~ "Similar",
          TRUE ~ NA_character_
        )
      ) |>
      dplyr::filter(!is.na(.data$direction_class))

    if (save_outputs) {
      safe_mkdir(output_dir)
      data.table::fwrite(category_gene_direction, output_files$category_summary, sep = "\t")
    }
  }
  if (save_outputs && !isTRUE(rerun) && !isTRUE(redraw) && file.exists(output_files$category_diverging_plot)) {
    return(list(category_summary = category_gene_direction, output_files = output_files))
  }
  diverging_gene_direction <- category_gene_direction |>
    dplyr::filter(
      .data$Trend %in% diverging_trend_filter,
      .data$bio_category %in% diverging_categories
    ) |>
    dplyr::group_by(.data$bio_category, .data$human_gene_name) |>
    dplyr::summarise(
      n_similar_contexts = sum(.data$n_similar_contexts, na.rm = TRUE),
      n_opposed_contexts = sum(.data$n_opposed_contexts, na.rm = TRUE),
      .groups = "drop"
    ) |>
    dplyr::mutate(
      direction_class = dplyr::case_when(
        .data$n_similar_contexts > 0 & .data$n_opposed_contexts > 0 ~ "Mixed",
        .data$n_opposed_contexts > 0 ~ "Opposed",
        .data$n_similar_contexts > 0 ~ "Similar",
        TRUE ~ NA_character_
      )
    ) |>
    dplyr::filter(!is.na(.data$direction_class))

  diverging_plot_summary <- diverging_gene_direction |>
    dplyr::count(.data$bio_category, .data$direction_class, name = "n_genes") |>
    tidyr::complete(
      bio_category = diverging_categories,
      direction_class = c("Opposed", "Mixed", "Similar"),
      fill = list(n_genes = 0L)
    )

  diverging_totals <- diverging_plot_summary |>
    dplyr::group_by(.data$bio_category) |>
    dplyr::summarise(
      total = sum(.data$n_genes),
      opposed = sum(.data$n_genes[.data$direction_class == "Opposed"]),
      mixed = sum(.data$n_genes[.data$direction_class == "Mixed"]),
      similar = sum(.data$n_genes[.data$direction_class == "Similar"]),
      .groups = "drop"
    ) |>
    dplyr::arrange(dplyr::desc(.data$total))

  diverging_category_order <- diverging_totals$bio_category

  diverging_plot_summary <- diverging_plot_summary |>
    dplyr::mutate(
      bio_category = factor(.data$bio_category, levels = rev(diverging_category_order)),
      signed_n = dplyr::case_when(
        .data$direction_class == "Opposed" ~ -.data$n_genes,
        .data$direction_class == "Similar" ~ .data$n_genes,
        TRUE ~ 0L
      )
    )

  diverging_totals <- diverging_totals |>
    dplyr::mutate(
      bio_category = factor(.data$bio_category, levels = rev(diverging_category_order)),
      opposed_label = dplyr::if_else(.data$opposed > 0, as.character(.data$opposed), ""),
      mixed_label = dplyr::if_else(.data$mixed > 0, as.character(.data$mixed), ""),
      similar_label = dplyr::if_else(.data$similar > 0, as.character(.data$similar), "")
    )

  diverging_mixed_rects <- diverging_totals |>
    dplyr::filter(.data$mixed > 0) |>
    dplyr::mutate(
      xmin = -.data$mixed / 2,
      xmax = .data$mixed / 2
    )

  diverging_max_abs <- max(
    abs(diverging_plot_summary$signed_n),
    diverging_mixed_rects$xmax,
    na.rm = TRUE
  )
  diverging_x_lim <- diverging_max_abs + 34

  category_diverging_plot <- ggplot2::ggplot() +
    ggplot2::geom_vline(xintercept = 0, color = "grey25", linewidth = 0.5) +
    ggplot2::geom_col(
      data = dplyr::filter(
        diverging_plot_summary,
        .data$direction_class %in% c("Opposed", "Similar")
      ),
      ggplot2::aes(
        x = .data$signed_n,
        y = .data$bio_category,
        fill = .data$direction_class
      ),
      width = 0.64,
      color = "white",
      linewidth = 0.25
    ) +
    ggplot2::geom_rect(
      data = diverging_mixed_rects,
      ggplot2::aes(
        xmin = .data$xmin,
        xmax = .data$xmax,
        ymin = as.numeric(.data$bio_category) - 0.32,
        ymax = as.numeric(.data$bio_category) + 0.32,
        fill = "Mixed"
      ),
      color = "white",
      linewidth = 0.25
    ) +
    ggplot2::geom_text(
      data = diverging_totals,
      ggplot2::aes(
        x = -.data$opposed - 5,
        y = .data$bio_category,
        label = .data$opposed_label
      ),
      hjust = 1,
      size = 2.9,
      fontface = "bold",
      color = unname(direction_colors["Opposite to CVD"])
    ) +
    ggplot2::geom_text(
      data = diverging_totals,
      ggplot2::aes(x = 0, y = .data$bio_category, label = .data$mixed_label),
      size = 2.7,
      fontface = "bold",
      color = "white"
    ) +
    ggplot2::geom_text(
      data = diverging_totals,
      ggplot2::aes(
        x = .data$similar + 5,
        y = .data$bio_category,
        label = .data$similar_label
      ),
      hjust = 0,
      size = 2.9,
      fontface = "bold",
      color = unname(direction_colors["Same as CVD"])
    ) +
    ggplot2::annotate(
      "text",
      x = -diverging_max_abs * 0.68,
      y = length(diverging_category_order) + 0.55,
      label = "Disease-opposing",
      color = unname(direction_colors["Opposite to CVD"]),
      fontface = "bold",
      size = 3.1
    ) +
    ggplot2::annotate(
      "text",
      x = diverging_max_abs * 0.68,
      y = length(diverging_category_order) + 0.55,
      label = "Disease-aligned",
      color = unname(direction_colors["Same as CVD"]),
      fontface = "bold",
      size = 3.1
    ) +
    ggplot2::scale_fill_manual(
      values = c(
        "Opposed" = unname(direction_colors["Opposite to CVD"]),
        "Mixed" = "grey62",
        "Similar" = unname(direction_colors["Same as CVD"])
      ),
      breaks = c("Opposed", "Mixed", "Similar"),
      labels = c("Opposed", "Mixed across diseases", "Aligned")
    ) +
    ggplot2::scale_x_continuous(
      labels = function(x) abs(x),
      limits = c(-diverging_x_lim, diverging_x_lim),
      breaks = seq(-150, 150, by = 50),
      expand = ggplot2::expansion(mult = c(0, 0))
    ) +
    ggplot2::labs(
      x = if (compact_diverging) paste0(
        "Number of unique cardiac disease-overlap\ngenes in sustained programs\n",
        "within each functional category"
      ) else paste0(
        "Number of unique cardiac disease-overlap genes in sustained programs\n",
        "within each functional category"
      ),
      y = NULL,
      fill = NULL
    ) +
    ggplot2::coord_cartesian(clip = "off") +
    ggplot2::theme_classic(base_size = 10) +
    ggplot2::theme(
      axis.text.y = ggplot2::element_text(color = "grey18", face = "bold", size = 9.2),
      axis.text.x = ggplot2::element_text(size = 8.5, color = "grey25"),
      axis.title.x = ggplot2::element_text(
        size = 9.1,
        lineheight = 1.05,
        margin = ggplot2::margin(t = 7)
      ),
      axis.line.y = ggplot2::element_blank(),
      axis.ticks.y = ggplot2::element_blank(),
      panel.grid.major.x = ggplot2::element_line(color = "grey90", linewidth = 0.3),
      legend.position = "bottom",
      legend.key.size = grid::unit(0.4, "cm"),
      legend.text = ggplot2::element_text(size = 8.4),
      plot.margin = ggplot2::margin(16, 12, 8, 8)
    )

  if (compact_diverging) {
    category_diverging_plot <- category_diverging_plot +
      ggplot2::scale_y_discrete(labels = function(x) gsub(" / ", " /\n", x, fixed = TRUE))
  }

  if (save_outputs) {
    ggplot2::ggsave(output_files$category_diverging_plot, category_diverging_plot,
                    width = diverging_width, height = height, dpi = dpi)
  }
  list(category_summary = category_gene_direction,
       category_diverging_plot_summary = diverging_plot_summary,
       category_diverging_plot = category_diverging_plot, output_files = output_files)
}

#' Run Cvd Candidate Direction Heatmap Step
#'
#' This manuscript-facing helper turns a short biological example list into a
#' paired gene/protein heatmap. Rows are split by gene with a small visual gap,
#' and separate RNA/protein rows are shown when the corresponding layer is
#' supported by the exercise-cardiac disease overlap.
#'
#' @param cvd_genes CVD Atlas transcriptomic disease-gene table from
#'   `prepare_cvd_datasets_for_rat()`.
#' @param cvd_proteins CVD Atlas proteomic disease-gene table from
#'   `prepare_cvd_datasets_for_rat()`.
#' @param cvd_exercise_direction Gene-level direction table from
#'   `run_cvd_overlap_enrichment_direction_step()`.
#' @param list_de_test Differential analysis list containing abundance
#'   `timewise` tables.
#' @param feature_to_gene Project feature-to-gene annotation table.
#' @param selected_features Optional MOFA-selected feature table; matching
#'   features are flagged in the output summaries.
#' @param candidate_genes Ordered human gene symbols to display.
#' @param category_summary Optional gene/function table from
#'   `run_cvd_enrichment_category_summary_step()`.
#' @param candidate_categories Optional named vector assigning candidate genes
#'   to primary biological categories.
#' @param candidate_patterns Optional named vector assigning `"Similar"` or
#'   `"Opposed"` to each candidate. Unspecified genes default to `"Opposed"`.
#'   Each gene/layer must have a supporting context for its requested pattern.
#' @param endpoint_p_cutoff Optional raw p-value cutoff for retaining a gene/layer
#'   at `exercise_timepoint` in at least one sex; `NULL` skips this filter.
#' @param gene_label_format Display human symbols or rat symbols from the feature
#'   annotation. This changes row titles only; matching uses human symbols.
#' @param trend_filter Exercise trend(s) to keep when defining direction examples.
#'   Use `NULL` to keep all trends.
#' @param exercise_timepoint Endpoint used for the exercise log2FC columns.
#' @param view_names Abundance omic layers to include.
#' @param view_to_feature_omic Named vector mapping view names to
#'   `feature_to_gene$Omic`.
#' @param layer_labels Display labels for omic layers.
#' @param disease_order Optional order for cardiac disease columns.
#' @param disease_order_by Column ordering strategy. `"direction_patterns"`
#'   orders diseases from left to right by the number of same/opposed
#'   exercise-CVD direction contexts in the displayed candidate rows;
#'   `"opposed_patterns"` prioritizes opposed contexts; `"provided"` keeps
#'   `disease_order`.
#' @param disease_labels Optional display labels for cardiac disease columns.
#' @param direction_colors Direction colors for same/opposite CVD direction.
#' @param logfc_limits Symmetric color scale limits for log2FC values.
#' @param star_p_cutoff P-value cutoff used to add a star to exercise cells.
#' @param x_label_size Font size for the cardiac disease column labels.
#' @param exercise_cell_width_mm,disease_cell_width_mm Optional fixed heatmap
#'   cell widths in millimeters. If NULL, cell widths are scaled from `width`.
#' @param save_outputs Logical. Write table/plot when `TRUE`.
#'
#' @param overwrite Explicitly redraw an existing PNG when TRUE.
#' @return A named list containing the heatmap object, matrices, row metadata,
#'   source summaries, and output paths.
run_cvd_candidate_opposition_heatmap_step <- function(cvd_genes,
                                                       cvd_proteins, cvd_exercise_direction,
                                                       list_de_test, feature_to_gene,
                                                       selected_features = NULL,
                                                       output_dir,
                                                       candidate_genes = c(
                                                         "ITIH5", "COL14A1", "KLHL40",
                                                         "NCAM1", "ENO3", "GPD1", "AMBP"
                                                       ),
                                                       category_summary = NULL,
                                                       candidate_categories = c(
                                                         ITIH5 = "Cardiac structure / function",
                                                         COL14A1 = "Cardiac structure / function",
                                                         KLHL40 = "Cardiac structure / function",
                                                         NCAM1 = "Cardiac structure / function",
                                                         ENO3 = "Lipid / fuel metabolism",
                                                         GPD1 = "Lipid / fuel metabolism",
                                                         AMBP = "Immune / coagulation"
                                                       ),
                                                       trend_filter = "Continuous",
                                                       exercise_timepoint = "8w",
                                                       view_names = c("Transcriptomic", "Proteomic"),
                                                       view_to_feature_omic = c(
                                                         Transcriptomic = "transcriptomic",
                                                         Proteomic = "proteomic"
                                                       ),
                                                       layer_labels = c(
                                                         Transcriptomic = "RNA",
                                                         Proteomic = "Protein"
                                                       ),
                                                       disease_order = c(
                                                         "Biventricular heart failure",
                                                         "Dilated cardiomyopathy", "Heart failure",
                                                         "Heart failure with preserved ejection fraction",
                                                         "Heart failure with reduced ejection fraction",
                                                         "Hypertrophic cardiomyopathy",
                                                         "Ischemic cardiomyopathy",
                                                         "Left ventricle heart failure",
                                                         "Myocardial ischemia",
                                                         "Compensated hypertrophy"
                                                       ),
                                                       disease_labels = c(
                                                         "Biventricular heart failure" = "BiV HF",
                                                         "Dilated cardiomyopathy" = "DCM",
                                                         "Heart failure" = "HF",
                                                         "Heart failure with preserved ejection fraction" = "HFpEF",
                                                         "Heart failure with reduced ejection fraction" = "HFrEF",
                                                         "Hypertrophic cardiomyopathy" = "HCM",
                                                         "Ischemic cardiomyopathy" = "ICM",
                                                         "Left ventricle heart failure" = "LV HF",
                                                         "Myocardial ischemia" = "Ischemia",
                                                         "Compensated hypertrophy" = "Comp. hyp."
                                                       ),
                                                       disease_order_by = c(
                                                         "direction_patterns",
                                                         "opposed_patterns",
                                                         "provided"
                                                       ),
                                                       direction_colors = c(
                                                         "Same as CVD" = "#B2182B",
                                                         "Opposite to CVD" = "#2166AC"
                                                       ),
                                                       logfc_limits = c(-2, 0, 2),
                                                       star_p_cutoff = 0.05,
                                                       x_label_size = 6,
                                                       exercise_cell_width_mm = NULL,
                                                       disease_cell_width_mm = NULL,
                                                       plot_file = "CVD_candidate_opposed_heatmap.png",
                                                       save_outputs = TRUE,
                                                       width = 6,
                                                       height = 4,
                                                       dpi = 600,
                                                       candidate_patterns = NULL,
                                                       endpoint_p_cutoff = NULL,
                                                       gene_label_format = c("human", "rat"),
                                                       overwrite = FALSE)
{
  if (save_outputs && !isTRUE(overwrite) && file.exists(file.path(output_dir, plot_file))) {
    return(list(heatmap = NULL, output_files = list(heatmap_plot = file.path(output_dir, plot_file))))
  }

  disease_order_by <- match.arg(disease_order_by)
  gene_label_format <- match.arg(gene_label_format)

  if (save_outputs) {
    dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
  }

  candidate_genes <- unique(toupper(candidate_genes))
  if (!is.null(candidate_patterns)) {
    names(candidate_patterns) <- toupper(names(candidate_patterns))
    if (any(!candidate_patterns %in% c("Similar", "Opposed"))) {
      stop("candidate_patterns must contain only Similar or Opposed.", call. = FALSE)
    }
  }
  exercise_timepoint <- as.character(exercise_timepoint)[1]
  available_views <- intersect(view_names, names(view_to_feature_omic))
  available_views <- intersect(available_views, names(list_de_test))

  if (length(available_views) == 0) {
    stop("None of the requested abundance views are available in list_de_test.", call. = FALSE)
  }

  feature_map <- feature_to_gene |>
    dplyr::mutate(
      feature_ID = as.character(.data$feature_ID),
      Omic = as.character(.data$Omic),
      human_gene_name = toupper(as.character(.data$human_gene_name)),
      rat_gene_name = if ("rat_gene_name" %in% colnames(feature_to_gene)) {
        as.character(.data$rat_gene_name)
      } else {
        NA_character_
      },
      mapping_priority = if ("mapping_priority" %in% colnames(feature_to_gene)) {
        as.numeric(.data$mapping_priority)
      } else {
        Inf
      }
    ) |>
    dplyr::filter(
      .data$human_gene_name %in% candidate_genes,
      .data$Omic %in% unname(view_to_feature_omic[available_views])
    ) |>
    dplyr::select("feature_ID", "Omic", "human_gene_name", "rat_gene_name", "mapping_priority") |>
    dplyr::distinct()

  selected_feature_ids <- NULL
  if (!is.null(selected_features)) {
    selected_feature_ids <- selected_features |>
      dplyr::transmute(
        feature_ID = as.character(.data$feature_ID),
        selected_view = as.character(.data$view_raw)
      ) |>
      dplyr::distinct()
  }

  if (!is.null(selected_feature_ids)) {
    feature_map <- feature_map |>
      dplyr::left_join(
        selected_feature_ids,
        by = "feature_ID"
      ) |>
      dplyr::mutate(
        expected_view = names(view_to_feature_omic)[match(.data$Omic, unname(view_to_feature_omic))],
        is_mofa_selected = .data$selected_view == .data$expected_view,
        is_mofa_selected = tidyr::replace_na(.data$is_mofa_selected, FALSE)
      ) |>
      dplyr::select(-"selected_view", -"expected_view") |>
      dplyr::distinct()
  } else {
    feature_map$is_mofa_selected <- FALSE
  }

  direction_tbl <- cvd_exercise_direction |>
    dplyr::mutate(
      human_gene_name = toupper(as.character(.data$human_gene_name)),
      view_raw = as.character(.data$view_raw),
      Trend = as.character(.data$Trend),
      disease = as.character(.data$disease),
      direction_relation = as.character(.data$direction_relation)
    ) |>
    dplyr::filter(
      .data$human_gene_name %in% candidate_genes,
      .data$view_raw %in% available_views
    )

  if (!is.null(trend_filter)) {
    direction_tbl <- direction_tbl |>
      dplyr::filter(.data$Trend %in% trend_filter)
  }

  direction_summary <- direction_tbl |>
    dplyr::group_by(.data$human_gene_name, .data$view_raw) |>
    dplyr::summarise(
      n_opposed_contexts = sum(.data$direction_relation == "Opposite to CVD", na.rm = TRUE),
      n_aligned_contexts = sum(.data$direction_relation == "Same as CVD", na.rm = TRUE),
      n_total_contexts = dplyr::n_distinct(.data$Sex, .data$Trend, .data$disease),
      diseases_opposed = cvd_collapse_terms(
        .data$disease[.data$direction_relation == "Opposite to CVD"],
        max_terms = 20
      ),
      .groups = "drop"
    ) |>
    dplyr::mutate(
      direction_pattern = dplyr::coalesce(
        unname(candidate_patterns[.data$human_gene_name]), "Opposed"
      )
    ) |>
    dplyr::filter(
      (.data$direction_pattern == "Opposed" & .data$n_opposed_contexts > 0) |
        (.data$direction_pattern == "Similar" & .data$n_aligned_contexts > 0)
    )

  if (nrow(direction_summary) == 0) {
    stop("No candidate gene/layer rows support the requested cardiac disease direction patterns.", call. = FALSE)
  }

  category_levels <- cvd_default_bio_category_levels(include_other = TRUE)
  category_map <- tibble::tibble(
    human_gene_name = candidate_genes,
    bio_category = NA_character_
  )

  if (!is.null(category_summary) && nrow(category_summary) > 0) {
    category_from_summary <- category_summary |>
      dplyr::mutate(
        human_gene_name = toupper(as.character(.data$human_gene_name)),
        bio_category = as.character(.data$bio_category),
        bio_category_rank = match(.data$bio_category, category_levels)
      ) |>
      dplyr::filter(
        .data$human_gene_name %in% candidate_genes,
        !is.na(.data$bio_category)
      ) |>
      dplyr::arrange(.data$human_gene_name, .data$bio_category_rank) |>
      dplyr::distinct(.data$human_gene_name, .keep_all = TRUE) |>
      dplyr::select("human_gene_name", "bio_category")

    category_map <- category_map |>
      dplyr::left_join(
        category_from_summary,
        by = "human_gene_name",
        suffix = c("", "_summary")
      ) |>
      dplyr::mutate(bio_category = dplyr::coalesce(.data$bio_category_summary, .data$bio_category)) |>
      dplyr::select("human_gene_name", "bio_category")
  }

  if (!is.null(candidate_categories) && length(candidate_categories) > 0) {
    manual_category_map <- tibble::tibble(
      human_gene_name = toupper(names(candidate_categories)),
      manual_bio_category = unname(as.character(candidate_categories))
    )

    category_map <- category_map |>
      dplyr::left_join(manual_category_map, by = "human_gene_name") |>
      dplyr::mutate(
        bio_category = dplyr::coalesce(.data$manual_bio_category, .data$bio_category)
      ) |>
      dplyr::select("human_gene_name", "bio_category")
  }

  category_map <- category_map |>
    dplyr::mutate(
      bio_category = dplyr::coalesce(.data$bio_category, "Other / not classified")
    )

  row_info <- direction_summary |>
    dplyr::mutate(
      gene_order = match(.data$human_gene_name, candidate_genes),
      layer_order = match(.data$view_raw, available_views),
      layer_label = dplyr::if_else(
        .data$view_raw %in% names(layer_labels),
        unname(layer_labels[.data$view_raw]),
        .data$view_raw
      ),
      row_id = paste(.data$human_gene_name, .data$view_raw, sep = "__")
    ) |>
    dplyr::left_join(category_map, by = "human_gene_name") |>
    dplyr::arrange(.data$gene_order, .data$layer_order) |>
    dplyr::mutate(
      row_id = factor(.data$row_id, levels = .data$row_id),
      gene_split = factor(.data$human_gene_name, levels = unique(.data$human_gene_name)),
      bio_category = factor(.data$bio_category, levels = category_levels)
    )

  exercise_summary <- purrr::map_dfr(
    available_views,
    function(view_i) {
      de_tbl <- list_de_test[[view_i]]$timewise
      omic_i <- unname(view_to_feature_omic[view_i])

      if (is.null(de_tbl)) {
        return(tibble::tibble())
      }

      de_tbl |>
        dplyr::filter(
          .data$comparison_group == exercise_timepoint,
          .data$feature_ID %in% feature_map$feature_ID
        ) |>
        dplyr::transmute(
          feature_ID = as.character(.data$feature_ID),
          sex = as.character(.data$sex),
          exercise_logFC = as.numeric(.data$logFC),
          exercise_pvalue = as.numeric(.data$p_value),
          view_raw = view_i,
          Omic = omic_i
        ) |>
        dplyr::inner_join(
          feature_map |> dplyr::filter(.data$Omic == omic_i),
          by = c("feature_ID", "Omic"),
          relationship = "many-to-many"
        )
    }
  ) |>
    dplyr::mutate(
      Sex = dplyr::case_when(
        tolower(.data$sex) == "female" ~ "Female",
        tolower(.data$sex) == "male" ~ "Male",
        TRUE ~ as.character(.data$sex)
      ),
      row_id = paste(.data$human_gene_name, .data$view_raw, sep = "__")
    ) |>
    dplyr::filter(as.character(.data$row_id) %in% as.character(row_info$row_id)) |>
    dplyr::group_by(.data$row_id, .data$human_gene_name, .data$view_raw, .data$Sex) |>
    dplyr::summarise(
      exercise_logFC = stats::median(.data$exercise_logFC, na.rm = TRUE),
      exercise_pvalue = suppressWarnings(min(.data$exercise_pvalue, na.rm = TRUE)),
      n_features = dplyr::n_distinct(.data$feature_ID),
      n_selected_features = dplyr::n_distinct(.data$feature_ID[.data$is_mofa_selected]),
      .groups = "drop"
    ) |>
    dplyr::mutate(
      exercise_pvalue = dplyr::if_else(is.infinite(.data$exercise_pvalue), NA_real_, .data$exercise_pvalue)
    )

  if (!is.null(endpoint_p_cutoff)) {
    significant_rows <- exercise_summary |>
      dplyr::filter(.data$exercise_pvalue <= endpoint_p_cutoff) |>
      dplyr::distinct(.data$row_id)
    row_info <- row_info |>
      dplyr::semi_join(significant_rows, by = "row_id") |>
      dplyr::mutate(
        row_id = droplevels(.data$row_id),
        gene_split = droplevels(.data$gene_split),
        bio_category = droplevels(.data$bio_category)
      )
    exercise_summary <- exercise_summary |>
      dplyr::semi_join(significant_rows, by = "row_id")
    if (nrow(row_info) == 0) {
      stop("No candidate gene/layer rows meet the endpoint significance cutoff.", call. = FALSE)
    }
  }

  cvd_summary <- dplyr::bind_rows(cvd_genes, cvd_proteins) |>
    dplyr::mutate(
      human_gene_name = toupper(as.character(.data$human_gene_name)),
      CVD_omic = as.character(.data$CVD_omic),
      disease = as.character(.data$disease),
      cvd_logFC = as.numeric(.data$cvd_logFC),
      cvd_pvalue = as.numeric(.data$cvd_pvalue),
      row_id = paste(.data$human_gene_name, .data$CVD_omic, sep = "__")
    ) |>
    dplyr::filter(
      .data$human_gene_name %in% candidate_genes,
      .data$CVD_omic %in% available_views,
      as.character(.data$row_id) %in% as.character(row_info$row_id)
    ) |>
    dplyr::group_by(.data$row_id, .data$human_gene_name, .data$CVD_omic, .data$disease) |>
    dplyr::summarise(
      cardiac_disease_logFC = stats::median(.data$cvd_logFC, na.rm = TRUE),
      cardiac_disease_pvalue = suppressWarnings(min(.data$cvd_pvalue, na.rm = TRUE)),
      n_cardiac_disease_datasets = dplyr::n_distinct(.data$dataset),
      .groups = "drop"
    ) |>
    dplyr::mutate(
      cardiac_disease_pvalue = dplyr::if_else(
        is.infinite(.data$cardiac_disease_pvalue),
        NA_real_,
        .data$cardiac_disease_pvalue
      )
    )

  exercise_cols <- c("Female", "Male")
  disease_cols <- intersect(disease_order, unique(cvd_summary$disease))
  disease_cols <- c(disease_cols, setdiff(unique(cvd_summary$disease), disease_cols))

  disease_order_summary <- direction_tbl |>
    dplyr::mutate(
      row_id = paste(.data$human_gene_name, .data$view_raw, sep = "__"),
      disease_base_order = match(.data$disease, disease_order)
    ) |>
    dplyr::filter(
      as.character(.data$row_id) %in% as.character(row_info$row_id),
      .data$disease %in% disease_cols,
      .data$direction_relation %in% c("Same as CVD", "Opposite to CVD")
    ) |>
    dplyr::distinct(
      .data$human_gene_name, .data$view_raw, .data$Sex, .data$Trend, .data$disease,
      .data$direction_relation,
      .keep_all = TRUE
    ) |>
    dplyr::group_by(.data$disease) |>
    dplyr::summarise(
      n_direction_patterns = dplyr::n(),
      n_opposed_patterns = sum(.data$direction_relation == "Opposite to CVD", na.rm = TRUE),
      n_aligned_patterns = sum(.data$direction_relation == "Same as CVD", na.rm = TRUE),
      disease_base_order = suppressWarnings(min(.data$disease_base_order, na.rm = TRUE)),
      .groups = "drop"
    ) |>
    dplyr::mutate(
      disease_base_order = dplyr::if_else(
        is.infinite(.data$disease_base_order),
        length(disease_order) + match(.data$disease, setdiff(.data$disease, disease_order)),
        .data$disease_base_order
      )
    )

  if (disease_order_by != "provided" && nrow(disease_order_summary) > 0) {
    disease_cols <- disease_order_summary |>
      dplyr::arrange(
        dplyr::desc(.data[[if (disease_order_by == "opposed_patterns") "n_opposed_patterns" else "n_direction_patterns"]]),
        dplyr::desc(.data$n_opposed_patterns),
        dplyr::desc(.data$n_aligned_patterns),
        .data$disease_base_order,
        .data$disease
      ) |>
      dplyr::pull(.data$disease)
    disease_cols <- c(disease_cols, setdiff(unique(cvd_summary$disease), disease_cols))
  }

  exercise_matrix <- matrix(
    NA_real_,
    nrow = nrow(row_info),
    ncol = length(exercise_cols),
    dimnames = list(as.character(row_info$row_id), exercise_cols)
  )
  exercise_p_matrix <- exercise_matrix

  if (nrow(exercise_summary) > 0) {
    exercise_idx <- cbind(
      match(exercise_summary$row_id, rownames(exercise_matrix)),
      match(exercise_summary$Sex, colnames(exercise_matrix))
    )
    exercise_matrix[exercise_idx] <- exercise_summary$exercise_logFC
    exercise_p_matrix[exercise_idx] <- exercise_summary$exercise_pvalue
  }

  disease_matrix <- matrix(
    NA_real_,
    nrow = nrow(row_info),
    ncol = length(disease_cols),
    dimnames = list(as.character(row_info$row_id), disease_cols)
  )

  if (nrow(cvd_summary) > 0 && length(disease_cols) > 0) {
    disease_idx <- cbind(
      match(cvd_summary$row_id, rownames(disease_matrix)),
      match(cvd_summary$disease, colnames(disease_matrix))
    )
    disease_matrix[disease_idx] <- cvd_summary$cardiac_disease_logFC
  }

  if (ncol(disease_matrix) == 0) {
    stop("No cardiac disease log2FC values were found for the selected candidate rows.", call. = FALSE)
  }

  category_colors <- c(
    "Cardiac structure / function" = "#984EA3",
    "Cardiomyopathy" = "#B2182B",
    "Mitochondrial energy" = "#2166AC",
    "Lipid / fuel metabolism" = "#4DAF4A",
    "Translation / protein turnover" = "#E69F00",
    "Immune / coagulation" = "#ac6731",
    "Other / not classified" = "grey65"
  )

  layer_colors <- c(
    "RNA" = "#D7191C",
    "Protein" = "#7570B3"
  )
  category_colors_present <- category_colors[as.character(stats::na.omit(unique(row_info$bio_category)))]
  layer_colors_present <- layer_colors[as.character(stats::na.omit(unique(row_info$layer_label)))]
  disease_display_labels <- dplyr::if_else(
    disease_cols %in% names(disease_labels),
    unname(disease_labels[disease_cols]),
    disease_cols
  )

  row_ha <- ComplexHeatmap::rowAnnotation(
    Category = row_info$bio_category,
    Layer = row_info$layer_label,
    Pattern = row_info$direction_pattern,
    col = list(
      Category = category_colors_present,
      Layer = layer_colors_present,
      Pattern = c(
        Similar = unname(direction_colors["Same as CVD"]),
        Opposed = unname(direction_colors["Opposite to CVD"])
      )
    ),
    show_annotation_name = FALSE,
    annotation_name_gp = grid::gpar(fontsize = 8, fontface = "bold"),
    annotation_legend_param = list(
      Category = list(
        title_gp = grid::gpar(fontsize = 7.5, fontface = "bold"),
        labels_gp = grid::gpar(fontsize = 7.2)
      ),
      Layer = list(
        title_gp = grid::gpar(fontsize = 7.5, fontface = "bold"),
        labels_gp = grid::gpar(fontsize = 7.2)
      ),
      Pattern = list(
        title_gp = grid::gpar(fontsize = 7.5, fontface = "bold"),
        labels_gp = grid::gpar(fontsize = 7.2)
      )
    ),
    simple_anno_size = grid::unit(3, "mm")
  )

  exercise_top_ha <- ComplexHeatmap::HeatmapAnnotation(
    Sex = exercise_cols,
    col = list(
      Sex = c(Female = "#D957B3", Male = "#2166A5")
    ),
    annotation_name_gp = grid::gpar(fontsize = 8, fontface = "bold"),
    annotation_legend_param = list(
      Sex = list(
        title_gp = grid::gpar(fontsize = 7.5, fontface = "bold"),
        labels_gp = grid::gpar(fontsize = 7.2)
      )
    ),
    simple_anno_size = grid::unit(3, "mm")
  )

  logfc_col_fun <- make_logfc_color_fun(
    logfc_limits,
    c(unname(direction_colors["Opposite to CVD"]), "white", unname(direction_colors["Same as CVD"]))
  )

  default_cell_width_mm <- max(
    2.2,
    min(
      4.2,
      ((width * 25.4) - 60) / (length(exercise_cols) + length(disease_cols))
    )
  )
  if (is.null(exercise_cell_width_mm)) {
    exercise_cell_width_mm <- max(2.5, min(5, default_cell_width_mm))
  }
  if (is.null(disease_cell_width_mm)) {
    disease_cell_width_mm <- default_cell_width_mm
  }

  # Share the inclusive significance rule with the other timewise heatmaps.
  exercise_stars <- make_star_matrix(exercise_p_matrix, p_cutoff = star_p_cutoff)
  gene_row_titles <- levels(row_info$gene_split)
  if (gene_label_format == "rat") {
    rat_labels <- feature_map |>
      dplyr::filter(!is.na(.data$rat_gene_name), .data$rat_gene_name != "") |>
      dplyr::arrange(.data$mapping_priority) |>
      dplyr::distinct(.data$human_gene_name, .keep_all = TRUE)
    label_idx <- match(gene_row_titles, rat_labels$human_gene_name)
    if (anyNA(label_idx)) {
      stop("Rat gene labels are missing for: ",
           paste(gene_row_titles[is.na(label_idx)], collapse = ", "), call. = FALSE)
    }
    gene_row_titles <- rat_labels$rat_gene_name[label_idx]
  }
  exercise_heatmap <- ComplexHeatmap::Heatmap(
    exercise_matrix,
    name = paste0("Exercise\n", exercise_timepoint, "\nlog2FC"),
    col = logfc_col_fun,
    na_col = "grey88",
    column_title = paste0("Exercise\n", exercise_timepoint),
    column_title_gp = grid::gpar(fontsize = 8.5, fontface = "bold"),
    heatmap_legend_param = list(
      title_gp = grid::gpar(fontsize = 7.5, fontface = "bold"),
      labels_gp = grid::gpar(fontsize = 7.2)
    ),
    top_annotation = exercise_top_ha,
    left_annotation = row_ha,
    row_split = row_info$gene_split,
    row_gap = grid::unit(1.6, "mm"),
    cluster_rows = FALSE,
    cluster_columns = FALSE,
    show_column_names = TRUE,
    column_labels = rep(exercise_timepoint, length(exercise_cols)),
    column_names_rot = 90,
    column_names_gp = grid::gpar(fontsize = x_label_size),
    row_labels = row_info$layer_label,
    row_names_gp = grid::gpar(fontsize = 7.5, fontface = "bold"),
    row_title = gene_row_titles,
    row_title_gp = grid::gpar(
      fontsize = x_label_size,
      fontface = if (gene_label_format == "rat") "bold.italic" else "bold"
    ),
    row_title_side = "left",
    row_title_rot = 0,
    width = grid::unit(ncol(exercise_matrix) * exercise_cell_width_mm, "mm"),
    rect_gp = grid::gpar(col = "grey92", lwd = 0.25),
    cell_fun = function(j, i, x, y, width, height, fill) {
      if (nzchar(exercise_stars[i, j])) {
        grid::grid.text(exercise_stars[i, j], x, y, gp = grid::gpar(fontsize = 7.5, fontface = "bold"))
      }
    }
  )

  disease_heatmap <- ComplexHeatmap::Heatmap(
    disease_matrix,
    name = "Cardiac\ndisease\nlog2FC",
    col = logfc_col_fun,
    na_col = "grey88",
    column_title = "Cardiac\ndiseases",
    column_title_gp = grid::gpar(fontsize = 8.5, fontface = "bold"),
    heatmap_legend_param = list(
      title_gp = grid::gpar(fontsize = 7.5, fontface = "bold"),
      labels_gp = grid::gpar(fontsize = 7.2)
    ),
    row_split = row_info$gene_split,
    row_gap = grid::unit(1.6, "mm"),
    cluster_rows = FALSE,
    cluster_columns = FALSE,
    show_row_names = FALSE,
    show_column_names = TRUE,
    column_labels = disease_display_labels,
    column_names_rot = 90,
    column_names_gp = grid::gpar(fontsize = x_label_size),
    width = grid::unit(ncol(disease_matrix) * disease_cell_width_mm, "mm"),
    rect_gp = grid::gpar(col = "grey92", lwd = 0.25)
  )

  heatmap <- exercise_heatmap + disease_heatmap

  output_files <- list()

  if (save_outputs) {
    output_files <- list(
      heatmap_plot = file.path(output_dir, plot_file)
    )

    save_complex_heatmap(
      heatmap = heatmap, output_file = output_files$heatmap_plot,
      width = width, height = height, dpi = dpi,
      draw_args = list(
        heatmap_legend_side = "right",
        annotation_legend_side = "right",
        merge_legends = TRUE
      )
    )
  }

  list(
    heatmap = heatmap,
    row_info = row_info,
    exercise_summary = exercise_summary,
    cardiac_disease_summary = cvd_summary,
    exercise_matrix = exercise_matrix,
    exercise_p_matrix = exercise_p_matrix,
    cardiac_disease_matrix = disease_matrix,
    disease_order_summary = disease_order_summary,
    heatmap_cell_widths_mm = c(
      exercise = exercise_cell_width_mm,
      cardiac_disease = disease_cell_width_mm
    ),
    output_files = output_files
  )
}

#' Run Cvd Candidate Exercise Trend Step
#'
#' This helper displays gene-level normalized abundance trajectories for a short
#' set of candidate genes. When multiple features map to the same gene/layer,
#' features are z-scored first and then summarized at the sample level, so RNA
#' and protein panels can be compared without a single feature dominating scale.
#'
#' @param candidate_genes Ordered human gene symbols to display.
#' @param list_norm_data Named list of normalized omic matrices.
#' @param list_de_test Differential analysis list containing abundance
#'   `timewise` tables.
#' @param feature_to_gene Project feature-to-gene annotation table.
#' @param metadata Sample metadata containing sample, sex, and timepoint columns.
#'   If `NULL`, an object named `metadata` or `PHENO` is searched in the parent
#'   environment.
#' @param selected_features Optional MOFA-selected feature table; matching
#'   features are preferred when choosing candidate features.
#' @param view_names Abundance omic layers to include.
#' @param view_to_feature_omic Named vector mapping view names to
#'   `feature_to_gene$Omic`.
#' @param layer_labels Display labels for omic layers.
#' @param timepoint_order Ordered timepoints to display.
#' @param timepoint_map Named recoding vector. The default supports the saved
#'   MOFA metadata (`0`, `1`, `2`, `4`, `8`) and the older `control` label.
#' @param sex_order Ordered sex labels in lower case.
#' @param sample_col,sex_col,timepoint_col Metadata column names.
#' @param p_cutoff P-value cutoff for larger, sex-colored filled points;
#'   nonsignificant timepoints use smaller hollow points.
#' @param p_col DE p-value column used for significance.
#' @param female_color,male_color Sex colors.
#' @param save_outputs Logical. Write table/plot when `TRUE`.
#'
#' @param overwrite Explicitly redraw an existing PNG when TRUE.
#' @return A named list containing the trend plot, sample-level data, summary
#'   data, feature table, and output paths.
run_cvd_candidate_exercise_trend_step <- function(candidate_genes = c("KLHL40", "ENO3"),
                                                  list_norm_data, list_de_test, feature_to_gene,
                                                  metadata = NULL,
                                                  selected_features = NULL,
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
                                                  timepoint_order = c("SED", "1w", "2w", "4w", "8w"),
                                                  timepoint_map = c(
                                                    "0" = "SED",
                                                    "1" = "1w",
                                                    "2" = "2w",
                                                    "4" = "4w",
                                                    "8" = "8w",
                                                    control = "SED"
                                                  ),
                                                  sex_order = c("female", "male"),
                                                  sample_col = "Sample",
                                                  sex_col = "Sex",
                                                  timepoint_col = "group",
                                                  p_cutoff = 0.05,
                                                  p_col = c("p_value", "adj_p_value"),
                                                  female_color = "#D957B3",
                                                  male_color = "#2166A5",
                                                  plot_file = "CVD_candidate_exercise_trends.png",
                                                  save_outputs = TRUE,
                                                  width = 5.8,
                                                  height = 3.6,
                                                  dpi = 600,
                                                  overwrite = FALSE)
{
  if (save_outputs && !isTRUE(overwrite) && file.exists(file.path(output_dir, plot_file))) {
    return(list(trend_plot = NULL, output_files = list(trend_plot = file.path(output_dir, plot_file))))
  }

  p_col <- match.arg(p_col)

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
      sample_col <- "bid"
      sex_col <- "sex"
      timepoint_col <- "group"
      metadata <- pheno_tbl
    } else {
      stop("Provide metadata, or make an object named metadata or PHENO available.", call. = FALSE)
    }
  }


  candidate_genes <- unique(toupper(candidate_genes))
  available_views <- intersect(view_names, names(view_to_feature_omic))
  available_views <- intersect(available_views, names(list_norm_data))
  available_views <- intersect(available_views, names(list_de_test))

  if (length(available_views) == 0) {
    stop("None of the requested abundance views are available in list_norm_data and list_de_test.", call. = FALSE)
  }

  feature_map <- feature_to_gene |>
    dplyr::mutate(
      feature_ID = as.character(.data$feature_ID),
      Omic = as.character(.data$Omic),
      human_gene_name = toupper(as.character(.data$human_gene_name)),
      mapping_priority = if ("mapping_priority" %in% colnames(feature_to_gene)) {
        as.numeric(.data$mapping_priority)
      } else {
        Inf
      }
    ) |>
    dplyr::filter(
      .data$human_gene_name %in% candidate_genes,
      .data$Omic %in% unname(view_to_feature_omic[available_views])
    ) |>
    dplyr::select("feature_ID", "Omic", "human_gene_name", "mapping_priority") |>
    dplyr::distinct()

  if (!is.null(selected_features)) {
    selected_feature_ids <- selected_features |>
      dplyr::transmute(
        feature_ID = as.character(.data$feature_ID),
        selected_view = as.character(.data$view_raw)
      ) |>
      dplyr::distinct()

    feature_map <- feature_map |>
      dplyr::left_join(selected_feature_ids, by = "feature_ID") |>
      dplyr::mutate(
        expected_view = names(view_to_feature_omic)[match(.data$Omic, unname(view_to_feature_omic))],
        is_mofa_selected = .data$selected_view == .data$expected_view,
        is_mofa_selected = tidyr::replace_na(.data$is_mofa_selected, FALSE)
      ) |>
      dplyr::select(-"selected_view", -"expected_view") |>
      dplyr::distinct()
  } else {
    feature_map$is_mofa_selected <- FALSE
  }

  candidate_feature_tbl <- purrr::map_dfr(
    available_views,
    function(view_i) {
      omic_i <- unname(view_to_feature_omic[view_i])
      present_features <- rownames(list_norm_data[[view_i]])

      feature_map |>
        dplyr::filter(
          .data$Omic == omic_i,
          .data$feature_ID %in% present_features
        ) |>
        dplyr::mutate(
          view_raw = view_i,
          layer_label = dplyr::if_else(
            view_i %in% names(layer_labels),
            unname(layer_labels[view_i]),
            view_i
          )
        )
    }
  ) |>
    dplyr::group_by(.data$human_gene_name, .data$view_raw) |>
    dplyr::filter(
      if (any(.data$is_mofa_selected, na.rm = TRUE)) {
        .data$is_mofa_selected
      } else {
        .data$mapping_priority == min(.data$mapping_priority, na.rm = TRUE)
      }
    ) |>
    dplyr::ungroup() |>
    dplyr::distinct()

  if (nrow(candidate_feature_tbl) == 0) {
    stop("No candidate features were found in the normalized abundance matrices.", call. = FALSE)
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
    )

  candidate_pairs <- candidate_feature_tbl |>
    dplyr::distinct(.data$human_gene_name, .data$view_raw, .data$layer_label)

  sample_data <- purrr::map_dfr(
    seq_len(nrow(candidate_pairs)),
    function(i) {
      human_gene_name <- as.character(candidate_pairs$human_gene_name[i])
      view_raw <- as.character(candidate_pairs$view_raw[i])
      layer_label <- as.character(candidate_pairs$layer_label[i])

      features_i <- candidate_feature_tbl |>
        dplyr::filter(
          .data$human_gene_name == !!human_gene_name,
          .data$view_raw == !!view_raw
        ) |>
        dplyr::pull(.data$feature_ID) |>
        unique()

      mat_i <- list_norm_data[[view_raw]][features_i, , drop = FALSE]
      z_mat_i <- t(apply(mat_i, 1, zscore_feature_vector))
      colnames(z_mat_i) <- colnames(mat_i)
      sample_values <- apply(z_mat_i, 2, stats::median, na.rm = TRUE)
      sample_ids <- colnames(z_mat_i)

      tibble::tibble(
        human_gene_name = human_gene_name,
        view_raw = view_raw,
        layer_label = layer_label,
        Sample = as.character(sample_ids),
        normalized_zscore = as.numeric(sample_values),
        n_features = length(features_i)
      )
    }
  ) |>
    dplyr::inner_join(meta_tbl, by = "Sample") |>
    dplyr::filter(!is.na(.data$normalized_zscore)) |>
    dplyr::mutate(
      human_gene_name = factor(.data$human_gene_name, levels = candidate_genes),
      layer_label = factor(.data$layer_label, levels = unname(layer_labels[available_views])),
      sex = factor(.data$sex, levels = sex_order),
      timepoint = factor(.data$timepoint, levels = timepoint_order)
    )

  if (nrow(sample_data) == 0) {
    stop("No samples remained after joining candidate values to metadata.", call. = FALSE)
  }

  de_summary <- purrr::map_dfr(
    available_views,
    function(view_i) {
      de_tbl <- list_de_test[[view_i]]$timewise

      if (is.null(de_tbl)) {
        return(tibble::tibble())
      }

      feature_ids_i <- candidate_feature_tbl |>
        dplyr::filter(.data$view_raw == view_i) |>
        dplyr::pull(.data$feature_ID) |>
        unique()

      de_tbl |>
        dplyr::filter(.data$feature_ID %in% feature_ids_i) |>
        dplyr::transmute(
          feature_ID = as.character(.data$feature_ID),
          sex = tolower(as.character(.data$sex)),
          timepoint = as.character(.data$comparison_group),
          exercise_logFC = as.numeric(.data$logFC),
          p_value = as.numeric(.data$p_value),
          adj_p_value = if ("adj_p_value" %in% colnames(de_tbl)) {
            as.numeric(.data$adj_p_value)
          } else {
            NA_real_
          },
          view_raw = view_i
        ) |>
        dplyr::inner_join(
          candidate_feature_tbl |>
            dplyr::filter(.data$view_raw == view_i) |>
            dplyr::select("feature_ID", "human_gene_name", "view_raw", "layer_label"),
          by = c("feature_ID", "view_raw"),
          relationship = "many-to-many"
        )
    }
  ) |>
    dplyr::group_by(.data$human_gene_name, .data$view_raw, .data$layer_label, .data$sex, .data$timepoint) |>
    dplyr::summarise(
      exercise_logFC = stats::median(.data$exercise_logFC, na.rm = TRUE),
      p_value = suppressWarnings(min(.data$p_value, na.rm = TRUE)),
      adj_p_value = suppressWarnings(min(.data$adj_p_value, na.rm = TRUE)),
      .groups = "drop"
    ) |>
    dplyr::mutate(
      p_value = dplyr::if_else(is.infinite(.data$p_value), NA_real_, .data$p_value),
      adj_p_value = dplyr::if_else(is.infinite(.data$adj_p_value), NA_real_, .data$adj_p_value)
    )

  trend_summary <- sample_data |>
    dplyr::group_by(.data$human_gene_name, .data$view_raw, .data$layer_label, .data$sex, .data$timepoint) |>
    dplyr::summarise(
      n = dplyr::n(),
      mean_zscore = mean(.data$normalized_zscore, na.rm = TRUE),
      sem_zscore = sem(.data$normalized_zscore),
      n_features = dplyr::first(.data$n_features),
      .groups = "drop"
    ) |>
    dplyr::mutate(timepoint_chr = as.character(.data$timepoint)) |>
    dplyr::left_join(
      de_summary,
      by = c(
        "human_gene_name", "view_raw", "layer_label", "sex",
        "timepoint_chr" = "timepoint"
      )
    ) |>
    dplyr::mutate(
      p_for_point = .data[[p_col]],
      significant = !is.na(.data$p_for_point) & .data$p_for_point <= p_cutoff,
      point_fill = dplyr::if_else(
        .data$significant,
        dplyr::case_when(
          .data$sex == "female" ~ female_color,
          .data$sex == "male" ~ male_color,
          TRUE ~ "grey50"
        ),
        "white"
      ),
      human_gene_name = factor(.data$human_gene_name, levels = candidate_genes),
      layer_label = factor(.data$layer_label, levels = unname(layer_labels[available_views])),
      sex = factor(.data$sex, levels = sex_order),
      timepoint = factor(.data$timepoint, levels = timepoint_order)
    )

  trend_plot <- ggplot2::ggplot(
    trend_summary,
    ggplot2::aes(
      x = .data$timepoint,
      y = .data$mean_zscore,
      color = .data$sex,
      group = .data$sex
    )
  ) +
    ggplot2::geom_hline(yintercept = 0, color = "grey88", linewidth = 0.35) +
    ggplot2::geom_line(linewidth = 0.85) +
    ggplot2::geom_errorbar(
      ggplot2::aes(
        ymin = .data$mean_zscore - .data$sem_zscore,
        ymax = .data$mean_zscore + .data$sem_zscore
      ),
      width = 0.12,
      linewidth = 0.45,
      na.rm = TRUE
    ) +
    ggplot2::geom_point(
      ggplot2::aes(size = .data$significant, fill = .data$point_fill),
      shape = 21,
      stroke = 1.05
    ) +
    ggplot2::facet_grid(
      rows = ggplot2::vars(.data$human_gene_name),
      cols = ggplot2::vars(.data$layer_label),
      scales = "free_y"
    ) +
    ggplot2::scale_color_manual(
      values = c(female = female_color, male = male_color),
      labels = c(female = "Female", male = "Male"),
      drop = FALSE
    ) +
    ggplot2::scale_fill_identity() +
    ggplot2::scale_size_manual(values = c(`FALSE` = 2.25, `TRUE` = 4.1), guide = "none") +
    ggplot2::guides(color = ggplot2::guide_legend(
      override.aes = list(fill = c(female_color, male_color), size = 3)
    )) +
    ggplot2::scale_x_discrete(drop = FALSE) +
    ggplot2::labs(
      x = NULL,
      y = "Normalized abundance z-score",
      color = NULL
    ) +
    ggplot2::theme_classic(base_size = 10) +
    ggplot2::theme(
      legend.position = "top",
      legend.key.size = grid::unit(0.3, "cm"),
      axis.text.x = ggplot2::element_text(angle = 45, hjust = 1, color = "grey25"),
      axis.text.y = ggplot2::element_text(color = "grey25"),
      axis.title.y = ggplot2::element_text(size = 9, margin = ggplot2::margin(r = 6)),
      strip.background = ggplot2::element_rect(fill = "grey92", color = NA),
      strip.text = ggplot2::element_text(face = "bold", size = 8.6),
      panel.grid.major.y = ggplot2::element_line(color = "grey92", linewidth = 0.25),
      plot.margin = ggplot2::margin(4, 6, 4, 4)
    )

  output_files <- list()

  if (save_outputs) {
    output_files <- list(
      trend_plot = file.path(output_dir, plot_file)
    )

    ggplot2::ggsave(
      filename = output_files$trend_plot,
      plot = trend_plot,
      width = width,
      height = height,
      dpi = dpi
    )
  }

  list(
    trend_plot = trend_plot,
    sample_data = sample_data,
    trend_summary = trend_summary,
    candidate_features = candidate_feature_tbl,
    differential_summary = de_summary,
    output_files = output_files
  )
}


#' Cvd Add Missing Mat Dim
#'
#' @param mat Matrix-like object to complete.
#' @param target_rows,target_cols Desired final row and column names.
#' @param fill_value Value used for added cells.
#'
#' @return Matrix ordered to `target_rows` and `target_cols`.
cvd_add_missing_mat_dim <- function(mat, target_rows, target_cols, fill_value = NA_real_) {

  mat <- as.matrix(mat)

  missing_rows <- setdiff(target_rows, rownames(mat))
  missing_cols <- setdiff(target_cols, colnames(mat))

  if (length(missing_rows) > 0) {
    mat <- rbind(
      mat,
      matrix(
        fill_value,
        nrow = length(missing_rows),
        ncol = ncol(mat),
        dimnames = list(missing_rows, colnames(mat))
      )
    )
  }

  if (length(missing_cols) > 0) {
    mat <- cbind(
      mat,
      matrix(
        fill_value,
        nrow = nrow(mat),
        ncol = length(missing_cols),
        dimnames = list(rownames(mat), missing_cols)
      )
    )
  }

  mat[target_rows, target_cols, drop = FALSE]
}

#' Cvd Default Omic Name Map
#'
#' @return Named character vector mapping normalized data views to
#'   `feature_to_gene$Omic` labels.
cvd_default_omic_name_map <- function() {

  c(
    "Transcriptomic" = "transcriptomic",
    "RRBS" = "rrbs",
    "ATAC_seq" = "atac-seq",
    "Proteomic" = "proteomic",
    "Acetylation" = "prot-ac",
    "Phosphorylation" = "prot-ph",
    "Ubiquitination" = "prot-ub"
  )
}

#' Cvd Build Rat Universe By Omic
#'
#' @param list_norm_data Named list of normalized feature matrices.
#' @param feature_to_gene Project feature-to-gene annotation table.
#' @param omic_name_map Named mapping from raw view names to feature annotation
#'   omic labels.
#' @return A tibble of measured features and human gene names by raw omic view.
cvd_build_rat_universe_by_omic <- function(list_norm_data,
                                           feature_to_gene,
                                           omic_name_map = cvd_default_omic_name_map()) {

  purrr::imap_dfr(
    list_norm_data[names(omic_name_map)],
    function(mat, view_raw_i) {
      tibble::tibble(
        feature_ID = rownames(mat),
        view_raw = view_raw_i,
        Omic = unname(omic_name_map[view_raw_i])
      )
    }
  ) |>
    dplyr::left_join(feature_to_gene, by = c("feature_ID", "Omic")) |>
    dplyr::mutate(human_gene_name = toupper(human_gene_name)) |>
    dplyr::filter(!is.na(human_gene_name), human_gene_name != "") |>
    dplyr::select(view_raw, Omic, feature_ID, human_gene_name) |>
    dplyr::distinct()
}

#' Cvd Project Sets To Omics
#'
#' @param cvd_long Long CVD Atlas disease-gene table.
#' @param rat_universe_gene_by_omic Measured rat gene universe by omic.
#' @param view_names Raw omic views to project onto.
#' @return A tibble of disease-gene memberships available in each measured omic.
cvd_project_sets_to_omics <- function(cvd_long,
                                      rat_universe_gene_by_omic,
                                      view_names) {

  cvd_long |>
    tidyr::crossing(view_raw = view_names) |>
    dplyr::inner_join(
      rat_universe_gene_by_omic,
      by = c("view_raw", "human_gene_name"),
      relationship = "many-to-many"
    ) |>
    dplyr::distinct(view_raw, disease, dataset, human_gene_name)
}

#' Cvd Classify Mofa Trend
#'
#' @param factor Character vector of MOFA factor names.
#' @param sex Character vector of sex labels.
#' @param factor_trend_map Optional table with `factor`, `sex`, and `trend`
#'   columns.
#' @return Factor vector with levels `Continuous` and `Transient`.
cvd_classify_mofa_trend <- function(factor, sex, factor_trend_map = NULL) {

  fallback <- dplyr::case_when(
    factor == "Factor2" ~ "Continuous",
    factor == "Factor7" & sex %in% c("Female", "female") ~ "Continuous",
    TRUE ~ "Transient"
  )

  if (is.null(factor_trend_map) ||
      !all(c("factor", "sex", "trend") %in% colnames(factor_trend_map))) {
    return(factor(fallback, levels = c("Continuous", "Transient")))
  }

  trend_lookup <- factor_trend_map |>
    dplyr::mutate(
      sex_clean = dplyr::case_when(
        sex %in% c("female", "Female") ~ "Female",
        sex %in% c("male", "Male") ~ "Male",
        TRUE ~ as.character(sex)
      ),
      trend_clean = dplyr::case_when(
        trend %in% c("Sustained", "Continuous") ~ "Continuous",
        trend %in% c("Early", "Mid", "Transient") ~ "Transient",
        TRUE ~ as.character(trend)
      )
    ) |>
    dplyr::select(factor, sex = sex_clean, trend = trend_clean)

  query <- tibble::tibble(factor = factor, sex = sex) |>
    dplyr::mutate(
      sex = dplyr::case_when(
        sex %in% c("female", "Female") ~ "Female",
        sex %in% c("male", "Male") ~ "Male",
        TRUE ~ as.character(sex)
      ),
      row_id = dplyr::row_number()
    ) |>
    dplyr::left_join(trend_lookup, by = c("factor", "sex")) |>
    dplyr::arrange(row_id)

  factor(dplyr::coalesce(query$trend, fallback), levels = c("Continuous", "Transient"))
}

#' Cvd Selected Mofa By Sex Omic Trend
#'
#' @param rat_universe_by_omic Measured rat gene universe by omic.
#' @param cor_cutoff Absolute MOFA correlation cutoff.
#' @param padj_cutoff MOFA adjusted p-value cutoff.
#' @param factor_trend_map Optional table assigning MOFA factors to trend
#'   categories.
#' @return A tibble of selected genes by sex, omic view, and trend.
cvd_selected_mofa_by_sex_omic_trend <- function(selected_features,
                                                rat_universe_by_omic,
                                                cor_cutoff = 0.4,
                                                padj_cutoff = 0.05,
                                                factor_trend_map = NULL) {

  selected_features |>
    dplyr::mutate(
      human_gene_name = toupper(human_gene_name),
      female_selected = !is.na(female_correlation) &
        !is.na(female_padj) &
        abs(female_correlation) >= cor_cutoff &
        female_padj <= padj_cutoff,
      male_selected = !is.na(male_correlation) &
        !is.na(male_padj) &
        abs(male_correlation) >= cor_cutoff &
        male_padj <= padj_cutoff
    ) |>
    dplyr::filter(!is.na(human_gene_name), human_gene_name != "") |>
    dplyr::select(feature_ID, human_gene_name, factor,
                  view_raw, female_selected, male_selected) |>
    tidyr::pivot_longer(
      cols = c("female_selected", "male_selected"),
      names_to = "Sex",
      values_to = "is_selected"
    ) |>
    dplyr::mutate(
      Sex = dplyr::recode(Sex, female_selected = "Female", male_selected = "Male"),
      Trend = cvd_classify_mofa_trend(factor, Sex, factor_trend_map)
    ) |>
    dplyr::filter(is_selected) |>
    dplyr::inner_join(
      rat_universe_by_omic |>
        dplyr::distinct(view_raw, feature_ID, human_gene_name),
      by = c("view_raw", "feature_ID", "human_gene_name")
    ) |>
    dplyr::distinct(Sex, view_raw, Trend, human_gene_name)
}

#' Cvd Run Overlap Fisher
#'
#' @param query_genes Query gene set.
#' @param disease_genes CVD disease-gene set.
#' @param background_genes Background gene universe.
#' @return One-row tibble containing overlap counts, odds ratio, p-value, and
#'   overlap gene labels.
cvd_run_overlap_fisher <- function(query_genes, disease_genes, background_genes) {

  query_genes <- intersect(unique(query_genes), background_genes)
  disease_genes <- intersect(unique(disease_genes), background_genes)
  overlap_genes <- intersect(query_genes, disease_genes)

  a <- length(overlap_genes)
  b <- length(setdiff(query_genes, disease_genes))
  c <- length(setdiff(disease_genes, query_genes))
  d <- length(setdiff(background_genes, union(query_genes, disease_genes)))

  ft <- stats::fisher.test(matrix(c(a, b, c, d), nrow = 2), alternative = "greater")

  tibble::tibble(
    overlap_n = a,
    query_n = length(query_genes),
    disease_n = length(disease_genes),
    background_n = length(background_genes),
    odds_ratio = unname(ft$estimate),
    p_value = ft$p.value,
    overlap_genes = paste(sort(overlap_genes), collapse = ",")
  )
}

#' Cvd Run Overlap Enrichment
#'
#' @param mofa_selected_by_sex_omic_trend Selected MOFA genes by sex, omic, and
#'   trend.
#' @param cvd_sets_by_omic Projected CVD disease-gene sets by omic.
#' @param rat_universe_gene_by_omic Measured rat gene universe by omic.
#' @param sexes Sex labels to test.
#' @param trends Trend categories to test.
#' @return A tibble of Fisher overlap statistics with per-omic adjusted p-values.
cvd_run_overlap_enrichment <- function(mofa_selected_by_sex_omic_trend,
                                       cvd_sets_by_omic,
                                       rat_universe_gene_by_omic,
                                       sexes = c("Female", "Male"),
                                       trends = c("Continuous", "Transient")) {

  tidyr::expand_grid(
    Sex_i = sexes,
    view_raw_i = sort(unique(mofa_selected_by_sex_omic_trend$view_raw)),
    Trend_i = trends,
    disease_i = sort(unique(cvd_sets_by_omic$disease))
  ) |>
    dplyr::filter(
      purrr::map2_lgl(
        view_raw_i,
        disease_i,
        ~ any(cvd_sets_by_omic$view_raw == .x & cvd_sets_by_omic$disease == .y)
      )
    ) |>
    dplyr::mutate(
      stats = purrr::pmap(
        list(Sex_i, view_raw_i, Trend_i, disease_i),
        function(Sex_i, view_raw_i, Trend_i, disease_i) {
          background_i <- rat_universe_gene_by_omic |>
            dplyr::filter(view_raw == view_raw_i) |>
            dplyr::pull(human_gene_name)

          query_i <- mofa_selected_by_sex_omic_trend |>
            dplyr::filter(Sex == Sex_i, view_raw == view_raw_i, Trend == Trend_i) |>
            dplyr::pull(human_gene_name)

          disease_i_genes <- cvd_sets_by_omic |>
            dplyr::filter(view_raw == view_raw_i, disease == disease_i) |>
            dplyr::pull(human_gene_name)

          cvd_run_overlap_fisher(query_i, disease_i_genes, background_i)
        }
      )
    ) |>
    tidyr::unnest(stats) |>
    dplyr::rename(Sex = Sex_i, view_raw = view_raw_i,
                  Trend = Trend_i, disease = disease_i) |>
    dplyr::group_by(view_raw) |>
    dplyr::mutate(padj = stats::p.adjust(p_value, method = "BH")) |>
    dplyr::ungroup() |>
    dplyr::mutate(
      neg_log10_padj = -log10(padj),
      significant = padj <= 0.05
    )
}

#' Cvd Prepare Enrichment Heatmap Data
#'
#' @param enrichment_stats Overlap enrichment statistics.
#' @param omic_name Named mapping from raw omic views to display labels.
#' @param omic_order Display order for omic labels.
#' @return A named list containing plot statistics, column metadata, disease
#'   order, signal matrix, and overlap-count matrix.
cvd_prepare_enrichment_heatmap_data <- function(enrichment_stats,
                                                omic_name,
                                                omic_order) {

  sig_omics <- enrichment_stats |>
    dplyr::filter(significant) |>
    dplyr::distinct(view_raw) |>
    dplyr::pull(view_raw)

  sig_diseases <- enrichment_stats |>
    dplyr::filter(significant) |>
    dplyr::distinct(disease) |>
    dplyr::pull(disease)

  plot_stats <- enrichment_stats |>
    dplyr::filter(
      overlap_n > 0,
      view_raw %in% sig_omics,
      disease %in% sig_diseases
    ) |>
    dplyr::mutate(
      view_raw = factor(view_raw, levels = names(omic_name)),
      omic_pretty = omic_name[as.character(view_raw)],
      omic_pretty = factor(omic_pretty, levels = omic_order),
      Sex = factor(Sex, levels = c("Female", "Male")),
      Trend = factor(Trend, levels = c("Continuous", "Transient")),
      disease = as.character(disease),
      neg_log10_padj = pmax(neg_log10_padj, 0),
      col_id = paste(Trend, omic_pretty, Sex, sep = " | ")
    ) |>
    dplyr::filter(!is.na(omic_pretty), !is.na(neg_log10_padj))

  col_info <- plot_stats |>
    dplyr::distinct(col_id, Trend, view_raw, omic_pretty, Sex) |>
    dplyr::arrange(Trend, omic_pretty, Sex)

  disease_order <- plot_stats |>
    dplyr::group_by(disease) |>
    dplyr::summarise(max_signal = max(neg_log10_padj, na.rm = TRUE),
                     .groups = "drop") |>
    dplyr::arrange(dplyr::desc(max_signal)) |>
    dplyr::pull(disease)

  mat_signal <- plot_stats |>
    dplyr::select(disease, col_id, neg_log10_padj) |>
    dplyr::group_by(disease, col_id) |>
    dplyr::summarise(neg_log10_padj = max(neg_log10_padj, na.rm = TRUE),
                     .groups = "drop") |>
    tidyr::pivot_wider(names_from = col_id, values_from = neg_log10_padj,
                       values_fill = 0) |>
    as.data.frame()

  rownames(mat_signal) <- mat_signal$disease
  mat_signal$disease <- NULL
  mat_signal <- as.matrix(mat_signal)[disease_order, col_info$col_id, drop = FALSE]

  mat_overlap <- plot_stats |>
    dplyr::select(disease, col_id, overlap_n) |>
    dplyr::group_by(disease, col_id) |>
    dplyr::summarise(overlap_n = max(overlap_n, na.rm = TRUE), .groups = "drop") |>
    tidyr::pivot_wider(names_from = col_id, values_from = overlap_n,
                       values_fill = 0) |>
    as.data.frame()

  rownames(mat_overlap) <- mat_overlap$disease
  mat_overlap$disease <- NULL
  mat_overlap <- as.matrix(mat_overlap)[disease_order, col_info$col_id, drop = FALSE]

  list(
    sig_omics = sig_omics,
    sig_diseases = sig_diseases,
    plot_stats = plot_stats,
    col_info = col_info,
    disease_order = disease_order,
    mat_signal = mat_signal,
    mat_overlap = mat_overlap
  )
}

#' Summarize Saved Gene-Level CVD Direction Calls
#' @param cvd_exercise_direction Canonical sex/view/trend/disease/gene calls.
#' @return Direction counts and percent opposite per context; no statistical tests.
cvd_summarize_exercise_direction <- function(cvd_exercise_direction) {
  direction_tile <- cvd_exercise_direction |>
    dplyr::count(Sex, view_raw, Trend, disease, direction_relation, name = "n_genes") |>
    tidyr::complete(
      Sex, view_raw, Trend, disease,
      direction_relation = c("Same as CVD", "Opposite to CVD"),
      fill = list(n_genes = 0)
    ) |>
    dplyr::group_by(Sex, view_raw, Trend, disease) |>
    dplyr::summarise(
      n_same = sum(n_genes[direction_relation == "Same as CVD"]),
      n_opposite = sum(n_genes[direction_relation == "Opposite to CVD"]),
      n_total = n_same + n_opposite,
      pct_opposite = 100 * n_opposite / n_total,
      .groups = "drop"
    ) |>
    dplyr::filter(n_total > 0)

  direction_tile
}

#' Cvd Prepare Exercise Direction
#'
#' @param cvd_long Long CVD Atlas disease-gene table.
#' @param enrichment_stats Overlap enrichment statistics.
#' @param mofa_selected_by_sex_omic_trend Selected MOFA genes by sex, omic, and
#'   trend.
#' @param rat_universe_gene_by_omic Measured rat gene universe by omic.
#' @param feature_to_gene Project feature-to-gene annotation table.
#' @param list_de_test Differential analysis results by omic.
#' @param omic_name_map Named mapping from raw omic views to feature annotation
#'   omic labels.
#' @param abundance_views Abundance omic views used for direction comparisons.
#' @return A named list containing CVD effects, exercise effects, gene-level
#'   direction calls, and summary tiles.
cvd_prepare_exercise_direction <- function(cvd_long,
                                           enrichment_stats, mofa_selected_by_sex_omic_trend,
                                           rat_universe_gene_by_omic, feature_to_gene, list_de_test,
                                           omic_name_map,
                                           abundance_views = c("Transcriptomic", "Proteomic")) {

  cvd_effect_by_gene <- cvd_long |>
    tidyr::crossing(view_raw = abundance_views) |>
    dplyr::semi_join(
      rat_universe_gene_by_omic,
      by = c("view_raw", "human_gene_name")
    ) |>
    dplyr::group_by(view_raw, disease, human_gene_name) |>
    dplyr::summarise(
      cvd_logFC = mean(cvd_logFC, na.rm = TRUE),
      cvd_sources = paste(sort(unique(CVD_omic)), collapse = ","),
      n_cvd_sources = dplyr::n_distinct(CVD_omic),
      .groups = "drop"
    )

  sig_trend_tests_abundance <- enrichment_stats |>
    dplyr::filter(significant, view_raw %in% abundance_views) |>
    dplyr::select(Sex, view_raw, Trend, disease, padj, neg_log10_padj, overlap_n)

  overlap_gene_keys <- sig_trend_tests_abundance |>
    dplyr::inner_join(
      mofa_selected_by_sex_omic_trend,
      by = c("Sex", "view_raw", "Trend"),
      relationship = "many-to-many"
    ) |>
    dplyr::inner_join(
      cvd_effect_by_gene,
      by = c("view_raw", "disease", "human_gene_name")
    ) |>
    dplyr::distinct(
      Sex, view_raw, Trend, disease, human_gene_name,
      cvd_logFC, cvd_sources, n_cvd_sources,
      padj, neg_log10_padj, overlap_n
    )

  feature_to_gene_min <- feature_to_gene |>
    dplyr::mutate(human_gene_name = toupper(human_gene_name)) |>
    dplyr::filter(!is.na(human_gene_name), human_gene_name != "") |>
    dplyr::select(feature_ID, Omic, human_gene_name) |>
    dplyr::distinct()

  needed_gene_omic <- overlap_gene_keys |>
    dplyr::distinct(view_raw, human_gene_name)

  exercise_de_effect <- purrr::imap_dfr(
    list_de_test[abundance_views],
    function(de_list, view_raw_i) {
      omic_i <- unname(omic_name_map[view_raw_i])

      de_list$timewise |>
        dplyr::filter(comparison_group %in% c("1w", "2w", "4w", "8w")) |>
        dplyr::transmute(
          feature_ID = feature_ID,
          sex = sex,
          comparison_group = as.character(comparison_group),
          logFC = logFC,
          view_raw = view_raw_i,
          Omic = omic_i
        ) |>
        dplyr::inner_join(
          feature_to_gene_min |> dplyr::filter(Omic == omic_i),
          by = c("feature_ID", "Omic"),
          relationship = "many-to-many"
        ) |>
        dplyr::semi_join(needed_gene_omic, by = c("view_raw", "human_gene_name"))
    }
  ) |>
    dplyr::mutate(
      Sex = dplyr::case_when(
        sex == "female" ~ "Female",
        sex == "male" ~ "Male",
        TRUE ~ as.character(sex)
      ),
      Trend = dplyr::case_when(
        comparison_group == "8w" ~ "Continuous",
        comparison_group %in% c("1w", "2w", "4w") ~ "Transient",
        TRUE ~ NA_character_
      )
    ) |>
    dplyr::filter(!is.na(Trend)) |>
    dplyr::group_by(view_raw, Sex, Trend, human_gene_name) |>
    dplyr::summarise(exercise_logFC = mean(logFC, na.rm = TRUE), .groups = "drop")

  cvd_exercise_direction <- overlap_gene_keys |>
    dplyr::inner_join(
      exercise_de_effect,
      by = c("view_raw", "Sex", "Trend", "human_gene_name")
    ) |>
    dplyr::mutate(
      direction_relation = dplyr::case_when(
        sign(exercise_logFC) == 0 | sign(cvd_logFC) == 0 ~ "Neutral",
        sign(exercise_logFC) == sign(cvd_logFC) ~ "Same as CVD",
        sign(exercise_logFC) == -sign(cvd_logFC) ~ "Opposite to CVD",
        TRUE ~ "Unknown"
      )
    ) |>
    dplyr::filter(direction_relation %in% c("Same as CVD", "Opposite to CVD")) |>
    dplyr::distinct(Sex, view_raw, Trend, disease, human_gene_name, direction_relation)

  direction_tile <- cvd_summarize_exercise_direction(cvd_exercise_direction)

  list(
    cvd_effect_by_gene = cvd_effect_by_gene,
    sig_trend_tests_abundance = sig_trend_tests_abundance,
    overlap_gene_keys = overlap_gene_keys,
    feature_to_gene_min = feature_to_gene_min,
    needed_gene_omic = needed_gene_omic,
    exercise_de_effect = exercise_de_effect,
    cvd_exercise_direction = cvd_exercise_direction,
    direction_tile = direction_tile
  )
}

#' Cvd Prepare Direction Heatmap Data
#'
#' @param direction_tile Direction summary table from
#'   `cvd_prepare_exercise_direction()`.
#' @param col_info Enrichment heatmap column metadata.
#' @param disease_order Disease row order.
#' @param abundance_views Abundance omic views used for direction comparisons.
#' @param omic_name Named mapping from raw omic views to display labels.
#' @param omic_order Display order for omic labels.
#' @return A named list containing direction metadata and direction matrices.
cvd_prepare_direction_heatmap_data <- function(direction_tile,
                                               col_info,
                                               disease_order,
                                               abundance_views = c("Transcriptomic", "Proteomic"),
                                               omic_name,
                                               omic_order) {

  direction_tile <- direction_tile |>
    dplyr::mutate(
      view_raw = factor(view_raw, levels = names(omic_name)),
      omic_pretty = omic_name[as.character(view_raw)],
      omic_pretty = factor(omic_pretty, levels = omic_order),
      Sex = factor(Sex, levels = c("Female", "Male")),
      Trend = factor(Trend, levels = c("Continuous", "Transient")),
      disease = as.character(disease),
      col_id = paste(Trend, omic_pretty, Sex, sep = " | ")
    )

  direction_col_info <- col_info |>
    dplyr::filter(as.character(view_raw) %in% abundance_views)

  mat_direction <- direction_tile |>
    dplyr::select(disease, col_id, pct_opposite) |>
    dplyr::group_by(disease, col_id) |>
    dplyr::summarise(pct_opposite = mean(pct_opposite, na.rm = TRUE),
                     .groups = "drop") |>
    tidyr::pivot_wider(names_from = col_id, values_from = pct_opposite,
                       values_fill = NA_real_) |>
    as.data.frame()

  rownames(mat_direction) <- mat_direction$disease
  mat_direction$disease <- NULL
  mat_direction <- as.matrix(mat_direction)

  mat_direction_n <- direction_tile |>
    dplyr::select(disease, col_id, n_total) |>
    dplyr::group_by(disease, col_id) |>
    dplyr::summarise(n_total = max(n_total, na.rm = TRUE), .groups = "drop") |>
    tidyr::pivot_wider(names_from = col_id, values_from = n_total,
                       values_fill = 0) |>
    as.data.frame()

  rownames(mat_direction_n) <- mat_direction_n$disease
  mat_direction_n$disease <- NULL
  mat_direction_n <- as.matrix(mat_direction_n)

  mat_direction <- cvd_add_missing_mat_dim(
    mat_direction,
    disease_order,
    direction_col_info$col_id,
    NA_real_
  )
  mat_direction_n <- cvd_add_missing_mat_dim(
    mat_direction_n,
    disease_order,
    direction_col_info$col_id,
    0
  )

  list(
    direction_tile = direction_tile,
    direction_col_info = direction_col_info,
    mat_direction = mat_direction,
    mat_direction_n = mat_direction_n
  )
}

#' Build Cvd Enrichment Direction Heatmap
#'
#' @param mat_signal Matrix of enrichment signal values.
#' @param mat_overlap Matrix of overlap counts.
#' @param mat_direction Matrix of percent disease-opposing direction.
#' @param mat_direction_n Matrix of direction-call counts.
#' @param col_info Enrichment heatmap column metadata.
#' @param direction_col_info Direction heatmap column metadata.
#' @param omic_colors Named colors for omic display labels.
#' @param heatmap_max_color High-end color for enrichment signal.
#' @param female_color,male_color Sex annotation colors.
#' @param direction_colors Direction colors for same/opposite disease direction.
#' @param trend_colors Trend annotation colors.
#' @param disease_labels Optional named vector mapping full disease names to display labels; unmatched names remain unchanged.
#'
#' @return A `ComplexHeatmap` object combining enrichment and direction panels.
build_cvd_enrichment_direction_heatmap <- function(mat_signal,
                                                   mat_overlap, mat_direction, mat_direction_n,
                                                   col_info, direction_col_info, omic_colors,
                                                   heatmap_max_color, female_color, male_color,
                                                   direction_colors = c(
                                                     "Same as CVD" = "#B2182B",
                                                     "Opposite to CVD" = "#2166AC"
                                                   ),
                                                   trend_colors = c(
                                                     "Continuous" = "#2C7FB8",
                                                     "Transient" = "#F0A202"
                                                   ),
                                                   disease_labels = NULL) {

  sex_colors <- c("Female" = female_color, "Male" = male_color)

  make_top_ha <- function(info) {
    ComplexHeatmap::HeatmapAnnotation(
      Trend = info$Trend,
      Omic = info$omic_pretty,
      Sex = info$Sex,
      col = list(
        Trend = trend_colors,
        Omic = omic_colors[levels(droplevels(info$omic_pretty))],
        Sex = sex_colors
      ),
      annotation_name_gp = grid::gpar(fontsize = 7),
      simple_anno_size = grid::unit(2.6, "mm")
    )
  }

  column_labels <- ifelse(col_info$Sex == "Female", "F", "M")
  direction_column_labels <- ifelse(direction_col_info$Sex == "Female", "F", "M")

  disease_row_labels <- rownames(mat_signal)
  if (!is.null(disease_labels)) {
    label_idx <- match(disease_row_labels, names(disease_labels))
    matched <- !is.na(label_idx)
    disease_row_labels[matched] <- unname(disease_labels[label_idx[matched]])
  }

  col_fun <- circlize::colorRamp2(
    c(0, -log10(0.05), 3, 6, max(8, max(mat_signal, na.rm = TRUE))),
    c("grey96", "grey88", "#F4A3A3", "#C43C39", heatmap_max_color)
  )

  direction_col_fun <- circlize::colorRamp2(
    c(0, 50, 100),
    c(direction_colors["Same as CVD"], "grey92", direction_colors["Opposite to CVD"])
  )

  ht_cvd_enrichment <- ComplexHeatmap::Heatmap(
    mat_signal,
    name = "-log10(FDR)",
    col = col_fun,
    top_annotation = make_top_ha(col_info),
    column_split = col_info$Trend,
    cluster_rows = FALSE,
    cluster_columns = FALSE,
    row_names_side = "left",
    row_labels = disease_row_labels,
    row_names_gp = grid::gpar(fontsize = 10, fontface = "bold"),
    column_labels = column_labels,
    column_names_gp = grid::gpar(fontsize = 8),
    column_names_rot = 0,
    column_title = "Enrichment",
    column_title_gp = grid::gpar(fontsize = 12, fontface = "bold"),
    row_title = NULL,
    rect_gp = grid::gpar(col = "white", lwd = 0.4),
    heatmap_legend_param = list(
      title = "-log10(FDR)",
      title_gp = grid::gpar(fontsize = 10, fontface = "bold"),
      labels_gp = grid::gpar(fontsize = 9),
      legend_height = grid::unit(32, "mm")
    ),
    cell_fun = function(j, i, x, y, width, height, fill) {
      val <- mat_signal[i, j]
      n <- mat_overlap[i, j]

      if (!is.na(val) && val >= -log10(0.05) && n > 0) {
        grid::grid.text(
          n,
          x = x,
          y = y,
          gp = grid::gpar(
            fontsize = 9,
            col = ifelse(val >= 4, "white", "grey20")
          )
        )
      }
    }
  )

  ht_cvd_direction <- ComplexHeatmap::Heatmap(
    mat_direction,
    name = "Disease-opposing",
    col = direction_col_fun,
    top_annotation = make_top_ha(direction_col_info),
    column_split = direction_col_info$Trend,
    cluster_rows = FALSE,
    cluster_columns = FALSE,
    show_row_names = FALSE,
    column_labels = direction_column_labels,
    column_names_gp = grid::gpar(fontsize = 8),
    column_names_rot = 0,
    column_title = "Exercise direction",
    column_title_gp = grid::gpar(fontsize = 12, fontface = "bold"),
    row_title = NULL,
    rect_gp = grid::gpar(col = "white", lwd = 0.4),
    heatmap_legend_param = list(
      title = "Disease-opposing",
      at = c(0, 50, 100),
      labels = c("0%", "50%", "100%"),
      title_gp = grid::gpar(fontsize = 10, fontface = "bold"),
      labels_gp = grid::gpar(fontsize = 9),
      legend_height = grid::unit(32, "mm")
    ),
    cell_fun = function(j, i, x, y, width, height, fill) {
      val <- mat_direction[i, j]
      n <- mat_direction_n[i, j]

      if (!is.na(val) && n > 0) {
        grid::grid.text(
          paste0(round(val), "%"),
          x = x,
          y = y,
          gp = grid::gpar(
            fontsize = 9,
            col = ifelse(val >= 70, "white", "grey15")
          )
        )
      }
    }
  )

  ht_cvd_enrichment + ht_cvd_direction
}
