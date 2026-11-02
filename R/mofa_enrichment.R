# Mofa Enrichment
# Reusable calculations and plotting; display selections are supplied by analysis callers.

#' Run Global Gene-Level ORA Against Quantified-Layer Backgrounds
#' @description Select genes associated with either sex within factor, layer and
#' MOFA weight sign. Test KEGG, Reactome, GO:BP and MitoCarta against all quantified
#' genes in the corresponding layer. No MOFA-background or temporal-cluster modes remain.
#' @details Gene selection, database requests, exported statistics and annotations
#' follow the retained global analysis. Existing tables are reused without queries;
#' a missing table stops execution unless rerun is explicitly requested.
#' @param df_correlations Annotated sex-specific feature-factor association table.
#' @param df_weights MOFA weights used to attach weight sign when absent from the input.
#' @param path_feature_to_gene Feature-to-gene annotation TSV path.
#' @param output_folder Directory containing *_ORA_factor_quantified.tsv files.
#' @param rerun Logical; explicitly recalculate and replace requested database exports.
#' @param mitocarta_gmx_path MitoCarta pathway GMX file for the custom ORA.
#' @param sources Databases to use: KEGG, REAC, GO:BP and MitoCarta.
#' @param padj_cutoff,cor_cutoff Adjusted P and absolute-correlation feature thresholds.
#' @param path_list_norm_data Normalized-data QS cache defining quantified backgrounds.
#' @return Invisibly, the global ORA export filenames.
run_global_ora_multiomic <- function(
    df_correlations, df_weights, path_feature_to_gene, output_folder,
    rerun = FALSE, mitocarta_gmx_path = NULL,
    sources = c("KEGG", "REAC", "GO:BP", "MitoCarta"),
    padj_cutoff = 0.05, cor_cutoff = 0.4, path_list_norm_data = NULL) {
  db_files <- data.frame(source = sources) %>%
    dplyr::mutate(
      clean_name = gsub(":", "_", source),
      file_path = file.path(output_folder, paste0(clean_name, "_ORA_factor_quantified.tsv"))
    )
  if (!isTRUE(rerun)) {
    missing <- db_files$file_path[!file.exists(db_files$file_path)]
    if (length(missing)) {
      stop(
        "Saved global ORA tables are missing:\n  - ",
        paste(missing, collapse = "\n  - "),
        "\nRestore the saved tables, or explicitly request rerun = TRUE to recompute.",
        call. = FALSE
      )
    }
    return(invisible(db_files$file_path))
  }
  safe_mkdir(output_folder)

  # --- 2. Setup Background & Gene Selection ---
  message(">>> Loading mapping...")
  feature_to_gene <- read.table(path_feature_to_gene, header = TRUE, sep = '\t', stringsAsFactors = FALSE)

  message(">>> Building quantified-layer gene backgrounds...")

  if (is.null(path_list_norm_data)) stop("Error: `path_list_norm_data` required for 'quantified' background.")
  list_norm_data <- qread_once(path_list_norm_data)
  bg_list <- purrr::imap(list_norm_data, function(mat, view_name) {
    f_ids <- rownames(mat)
    feature_to_gene %>%
      dplyr::filter(feature_ID %in% f_ids, !is.na(rat_ensembl_id)) %>%
      dplyr::pull(rat_ensembl_id) %>% unique() %>% as.character()
  })

  # Prepare correlation data with significance flags
  df_proc <- if("value" %in% colnames(df_correlations)) {
    df_correlations
  } else {
    weight_sub <- df_weights %>% dplyr::select(feature_ID, factor, value) %>% dplyr::distinct()
    df_correlations %>% dplyr::inner_join(weight_sub, by = c("feature_ID", "factor"))
  }

  df_proc <- df_proc %>%
    dplyr::mutate(
      view = view_raw,
      direction = ifelse(value > 0, "Up", "Down"),
      is_m_selected = (!is.na(male_padj) & male_padj <= padj_cutoff & !is.na(male_correlation) & abs(male_correlation) >= cor_cutoff),
      is_f_selected = (!is.na(female_padj) & female_padj <= padj_cutoff & !is.na(female_correlation) & abs(female_correlation) >= cor_cutoff)
    )

  # Selected genes are grouped by factor, molecular layer and weight sign.
  df_final_selection <- df_proc %>% dplyr::filter(is_m_selected | is_f_selected)
  grouping_cols <- c("factor", "view", "direction")

  # Build Queries (Union of unique genes per group)
  queries <- df_final_selection %>%
    dplyr::group_by(across(all_of(grouping_cols))) %>%
    dplyr::summarise(
      query_genes = list(unique(rat_ensembl_id)),
      n_query = length(unique(rat_ensembl_id)),
      .groups = "drop"
    ) %>%
    dplyr::filter(n_query >= 5)

  if(nrow(queries) == 0) {
    message(">>> No groups met the selection criteria. Stopping."); return(invisible(NULL))
  }

  ensembl_to_name <- df_proc %>%
    dplyr::filter(!is.na(rat_ensembl_id), !is.na(rat_gene_name)) %>%
    dplyr::distinct(rat_ensembl_id, rat_gene_name) %>%
    tibble::deframe()

  # --- 3. Iterate through Databases ---
  for (i in 1:nrow(db_files)) {
    curr_source <- db_files$source[i]
    curr_path   <- db_files$file_path[i]
    message(">>> Processing Database: ", curr_source)

    res_raw <- NULL

    if (curr_source == "MitoCarta") {
      if (is.null(mitocarta_gmx_path)) { message("! Skipping MitoCarta: No GMX path."); next }
      gmx <- read.table(mitocarta_gmx_path, sep = "\t", header = TRUE, fill = TRUE)[-1,]
      m_t2g <- tidyr::pivot_longer(gmx, everything(), names_to = "term", values_to = "human_gene_name") %>%
        dplyr::filter(human_gene_name != "") %>%
        dplyr::left_join(feature_to_gene %>% dplyr::select(human_gene_name, rat_ensembl_id), by = "human_gene_name") %>%
        dplyr::filter(!is.na(rat_ensembl_id)) %>%
        dplyr::select(term, gene = rat_ensembl_id) %>% dplyr::distinct()

      res_raw <- queries %>%
        dplyr::mutate(
          ora = purrr::map2(query_genes, view, ~ {
            bg_v <- bg_list[[.y]]
            r <- clusterProfiler::enricher(.x, universe = bg_v, TERM2GENE = m_t2g)
            if(!is.null(r)) as.data.frame(r) else NULL
          })
        ) %>% tidyr::unnest(ora) %>%
        dplyr::mutate(source_db = "MitoCarta", geneID = gsub("/", ",", geneID)) %>%
        dplyr::rename(term_id = ID, term_name = Description, intersection = geneID)

    } else {
      res_raw <- queries %>%
        dplyr::mutate(
          custom_bg = purrr::map(view, ~ if(.x %in% names(bg_list)) bg_list[[.x]] else NULL),
          gost = purrr::map2(query_genes, custom_bg, ~ {
            tryCatch(gprofiler2::gost(query = .x, organism = "rnorvegicus", sources = curr_source,
                                     custom_bg = .y, evcodes = TRUE, significant = FALSE)$result,
                     error = function(e) NULL)
          })
        ) %>%
        tidyr::unnest(gost) %>%
        dplyr::rename(source_db = source)
    }

    if (is.null(res_raw) || nrow(res_raw) == 0) {
      message("! No enrichment found for ", curr_source); next
    }

    # --- 4. Final Stats ---
    message(">>> Finalizing detailed stats for: ", curr_source)

    final_tab <- res_raw %>%
      dplyr::rowwise() %>%
      dplyr::mutate(
        hit_ensembl = list(unlist(strsplit(as.character(intersection), "[,/]"))),

        hit_data = list(
          df_final_selection %>%
            dplyr::filter(rat_ensembl_id %in% hit_ensembl,
                          view == .data$view,
                          factor == .data$factor)
        ),

        intersection_names = paste(na.omit(ensembl_to_name[hit_ensembl]), collapse = "/"),

        n_male   = sum(hit_data$is_m_selected),
        n_female = sum(hit_data$is_f_selected),
        n_shared = sum(hit_data$is_m_selected & hit_data$is_f_selected)
      ) %>%
      dplyr::ungroup() %>%
      dplyr::mutate(intersection = intersection_names) %>%
      dplyr::select(where(~ !is.list(.x))) %>%
      dplyr::select(-any_of(c("intersection_names", "custom_bg")))

    write.table(final_tab, curr_path, sep = "\t", row.names = FALSE, quote = FALSE)
    message(">>> Saved detailed results: ", basename(curr_path))
  }
  invisible(db_files$file_path)
}

#' Build a Curated Kinetic Enrichment Summary
#'
#' @description
#' Reads ORA tables, retains significant results for the curated factor/term
#' pairs, and assembles one dot plot per kinetic class with separate legends.
#' Saves only the combined figure and both legends. Kinetic-class panels are
#' assembled in memory for the combined figure and are not exported separately.
#'
#' @details
#' Display defaults are defined in `config/display.R`; the curated pathway
#' selection is defined in `the selection block beside the caller`. Terms are matched by
#' exact `factor` and `term_name`. Within each panel, rows are ordered by
#' biological category, the selection's `factor_order`, and term name. When
#' multiple results match an omic/direction combination, the smallest p-value
#' is retained. This function summarizes existing ORA results.
#'
#' @param enrichment_dir Directory containing the ORA tables.
#' @param selected_pathways Data frame with `factor`, `term_name`,
#'   `kinetic_class`, `factor_order`, and `bio_category` columns.
#' @param output_dir Directory for the exported figures; created if needed.
#' @param plot_name Base filename for the combined figure and related exports.
#' @param enrichment_files Named character vector of ORA filenames relative to
#'   `enrichment_dir`; names identify the enrichment databases.
#' @param omic_colors Named character vector of colors keyed by display omic name.
#' @param omic_order Character vector defining omic display and legend order.
#' @param factor_levels Character vector defining factor levels in the plot data.
#'   Panel axes follow the selection's `factor_order` column.
#' @param kinetic_class_order Character vector defining kinetic panel order.
#' @param category_levels Character vector defining biological row and legend order.
#' @param category_colors Named character vector of colors keyed by biological category.
#' @param size_limits Numeric vector of two limits for the -log10(p) size scale.
#' @param size_breaks Numeric vector of breaks for the -log10(p) size legend.
#' @param p_cap Numeric maximum for displayed -log10(p) values.
#' @param combined_width,combined_height Combined figure dimensions in inches.
#' @param legend_width,legend_height Dimensions of each separate legend in inches.
#' @param dpi Export resolution in dots per inch for raster formats.
#' @param output_format Figure extension accepted by `ggplot2::ggsave()`.
#' @param overwrite Logical; refresh existing figures only when TRUE.
#'
#' @return Invisibly, saved file paths; a fresh build also returns the filtered
#'   data, combined plot and legend objects.
#' @md
build_kinetic_enrichment_summary <- function(
    enrichment_dir, selected_pathways, output_dir,
    plot_name = "Enrichment_summary",
    enrichment_files = c(
      KEGG = "KEGG_ORA_factor_quantified.tsv",
      REAC = "REAC_ORA_factor_quantified.tsv",
      GO_BP = "GO_BP_ORA_factor_quantified.tsv"
    ),
    omic_colors = PARAM.OMIC_COLOR,
    omic_order = PARAM.OMIC_ORDER,
    factor_levels = PARAM.MOFA_ENRICHMENT_FACTOR_ORDER,
    kinetic_class_order = PARAM.MOFA_ENRICHMENT_KINETIC_CLASS_ORDER,
    category_levels = PARAM.MOFA_ENRICHMENT_CATEGORY_ORDER,
    category_colors = PARAM.MOFA_ENRICHMENT_CATEGORY_COLORS,
    size_limits = c(0, 30),
    size_breaks = c(2, 5, 10, 20, 30),
    p_cap = 30,
    combined_width = 12,
    combined_height = 6,
    legend_width = 6,
    legend_height = 2,
    dpi = 600,
    output_format = "png",
    overwrite = FALSE
) {
  # --- 1. READ ENRICHMENT TABLES ---
  if (!dir.exists(output_dir)) {
    dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
  }

  saved_files <- list(
    combined = file.path(output_dir, paste0(plot_name, ".", output_format)),
    legend_part1 = file.path(output_dir, paste0(plot_name, "_legend_omic_direction.", output_format)),
    legend_part2 = file.path(output_dir, paste0(plot_name, "_legend_biological_category.", output_format))
  )
  if (!isTRUE(overwrite) && all(file.exists(unlist(saved_files)))) {
    return(invisible(list(saved_files = saved_files)))
  }

  enrichment_paths <- file.path(enrichment_dir, enrichment_files)

  missing_files <- enrichment_paths[!file.exists(enrichment_paths)]
  if (length(missing_files) > 0) {
    stop("Missing enrichment file(s): ", paste(missing_files, collapse = ", "))
  }

  all_enrichment <- purrr::imap_dfr(
    enrichment_paths,
    ~ read.table(.x, sep = "\t", header = TRUE, quote = "\"", check.names = FALSE) %>%
      dplyr::mutate(enrichment_db = .y)
  )

  # --- 2. PREPARE PLOT DATA ---
  plot_df <- all_enrichment %>%
    dplyr::filter(.data$significant == TRUE) %>%
    dplyr::inner_join(selected_pathways, by = c("factor", "term_name")) %>%
    dplyr::mutate(
      factor = factor(.data$factor, levels = factor_levels),
      kinetic_class = factor(.data$kinetic_class, levels = kinetic_class_order),
      omic = PARAM.OMIC_NAME[.data$view],
      omic = factor(.data$omic, levels = omic_order),
      bio_category = factor(.data$bio_category, levels = category_levels),
      neg_log10_p = pmin(-log10(.data$p_value), p_cap),
      direction = factor(.data$direction, levels = c("Up", "Down"))
    ) %>%
    dplyr::group_by(.data$kinetic_class, .data$factor_order, .data$factor,
                    .data$bio_category, .data$term_name, .data$omic, .data$direction) %>%
    dplyr::slice_min(.data$p_value, n = 1, with_ties = FALSE) %>%
    dplyr::ungroup()

  # --- 3. INTERNAL PLOTTER FOR ONE KINETIC CLASS ---
  make_one_plot <- function(df_class) {
    factor_levels_class <- df_class %>%
      dplyr::distinct(.data$factor_order, .data$factor) %>%
      dplyr::arrange(.data$factor_order) %>%
      dplyr::pull(.data$factor) %>%
      as.character()

    selected_rows <- df_class %>%
      dplyr::distinct(.data$bio_category, .data$factor_order, .data$factor, .data$term_name) %>%
      dplyr::arrange(.data$bio_category, .data$factor_order, .data$term_name)

    row_info <- selected_rows %>%
      dplyr::distinct(.data$term_name, .keep_all = TRUE) %>%
      dplyr::mutate(
        term_plot = factor(.data$term_name, levels = rev(unique(selected_rows$term_name))),
        category_color = category_colors[as.character(.data$bio_category)]
      )

    dodge_width <- 0.34

    df_plot <- df_class %>%
      dplyr::left_join(row_info %>% dplyr::select(dplyr::all_of(c("term_name", "term_plot"))),
                       by = "term_name") %>%
      dplyr::mutate(
        factor_chr = as.character(.data$factor),
        x_base = match(.data$factor_chr, factor_levels_class)
      ) %>%
      dplyr::arrange(.data$term_name, .data$factor_order, .data$omic, .data$direction) %>%
      dplyr::group_by(.data$term_name, .data$factor_chr) %>%
      dplyr::mutate(
        n_dots = dplyr::n(),
        x_offset = if (dplyr::n() == 1) 0 else seq(-dodge_width / 2, dodge_width / 2, length.out = dplyr::n()),
        x_plot = .data$x_base + .data$x_offset
      ) %>%
      dplyr::ungroup()

    ggplot2::ggplot() +
      ggplot2::geom_tile(
        data = row_info,
        ggplot2::aes(x = 0.42, y = .data$term_plot),
        fill = row_info$category_color,
        width = 0.08,
        height = 0.75
      ) +
      ggplot2::geom_point(
        data = df_plot,
        ggplot2::aes(
          x = .data$x_plot,
          y = .data$term_plot,
          size = .data$neg_log10_p,
          color = .data$omic,
          fill = .data$omic,
          shape = .data$direction
        ),
        alpha = 0.9,
        stroke = 0.5
      ) +
      ggplot2::scale_x_continuous(
        breaks = seq_along(factor_levels_class),
        labels = factor_levels_class,
        limits = c(0.30, length(factor_levels_class) + 0.50),
        expand = c(0, 0)
      ) +
      ggplot2::scale_y_discrete(drop = FALSE) +
      ggplot2::scale_color_manual(values = omic_colors, limits = omic_order, drop = FALSE, name = "Omic") +
      ggplot2::scale_fill_manual(values = omic_colors, limits = omic_order, drop = FALSE, name = "Omic") +
      ggplot2::scale_shape_manual(values = c(Up = 24, Down = 25), name = "Direction") +
      ggplot2::scale_size_continuous(
        limits = size_limits,
        breaks = size_breaks,
        range = c(1.8, 8),
        name = expression(-log[10](p))
      ) +
      ggplot2::labs(x = NULL, y = NULL, title = unique(as.character(df_class$kinetic_class))) +
      ggplot2::theme_classic(base_size = 10) +
      ggplot2::theme(
        plot.title = ggplot2::element_text(face = "bold", size = 12, hjust = 0),
        axis.text.x = ggplot2::element_text(face = "bold", color = "black", size = 12, angle = 45, vjust = 1, hjust = 1),
        axis.text.y = ggplot2::element_text(color = "black", size = 10),
        axis.line = ggplot2::element_blank(),
        axis.ticks = ggplot2::element_blank(),
        panel.grid.major.x = ggplot2::element_line(color = "grey90", linewidth = 0.3),
        panel.grid.major.y = ggplot2::element_line(color = "grey94", linewidth = 0.3),
        legend.position = "none",
        plot.margin = ggplot2::margin(5.5, 8, 5.5, 5.5)
      )
  }

  # --- 4. COMPONENT PANELS FOR THE COMBINED FIGURE ---
  plots <- plot_df %>%
    dplyr::filter(!is.na(.data$kinetic_class)) %>%
    split(.$kinetic_class) %>%
    purrr::map(make_one_plot)

  plots <- plots[kinetic_class_order[kinetic_class_order %in% names(plots)]]

  # --- 5. LEGENDS ---
  legend_plot <- ggplot2::ggplot(
    plot_df,
    ggplot2::aes(
      x = .data$factor,
      y = .data$term_name,
      size = .data$neg_log10_p,
      color = .data$omic,
      fill = .data$omic,
      shape = .data$direction
    )
  ) +
    ggplot2::geom_point(alpha = 0.9, stroke = 0.5) +
    ggplot2::scale_color_manual(values = omic_colors, limits = omic_order, drop = FALSE, name = "Omic") +
    ggplot2::scale_fill_manual(values = omic_colors, limits = omic_order, drop = FALSE, name = "Omic") +
    ggplot2::scale_shape_manual(values = c(Up = 24, Down = 25), name = "Direction") +
    ggplot2::scale_size_continuous(
      limits = size_limits,
      breaks = size_breaks,
      range = c(1.8, 8),
      name = expression(-log[10](p))
    ) +
    ggplot2::theme_void(base_size = 10) +
    ggplot2::theme(legend.position = "bottom", legend.box = "vertical")

  category_legend_plot <- tibble::tibble(
    bio_category = factor(category_levels, levels = category_levels),
    x = 1
  ) %>%
    ggplot2::ggplot(ggplot2::aes(x = .data$x, y = .data$bio_category, fill = .data$bio_category)) +
    ggplot2::geom_tile(width = 0.25, height = 0.65) +
    ggplot2::scale_fill_manual(
      values = category_colors[category_levels],
      limits = category_levels,
      breaks = category_levels,
      name = "Biological category",
      guide = ggplot2::guide_legend(nrow = 3, byrow = TRUE)
    ) +
    ggplot2::theme_void(base_size = 10) +
    ggplot2::theme(legend.position = "bottom")

  legend_part1 <- cowplot::get_legend(legend_plot)
  legend_part2 <- cowplot::get_legend(category_legend_plot)

  # --- 6. ALIGNED COMBINED PLOT ---
  plot_heights <- plot_df %>%
    dplyr::distinct(.data$kinetic_class, .data$bio_category, .data$factor_order, .data$factor, .data$term_name) %>%
    dplyr::arrange(.data$kinetic_class, .data$bio_category, .data$factor_order, .data$term_name) %>%
    dplyr::distinct(.data$kinetic_class, .data$term_name, .keep_all = TRUE) %>%
    dplyr::count(.data$kinetic_class, name = "n_terms") %>%
    dplyr::mutate(plot_height = pmax(.data$n_terms, 1)) %>%
    dplyr::select(dplyr::all_of(c("kinetic_class", "plot_height"))) %>%
    tibble::deframe()

  max_height <- max(plot_heights[names(plots)], na.rm = TRUE)

  aligned_plots <- purrr::imap(plots, function(p, class_name) {
    current_height <- plot_heights[[class_name]]
    spacer_height <- max_height - current_height

    if (spacer_height > 0) {
      p + patchwork::plot_spacer() +
        patchwork::plot_layout(heights = c(current_height, spacer_height))
    } else {
      p
    }
  })

  combined <- purrr::reduce(aligned_plots, `|`)

  # Save only the combined manuscript figure and its two legends.
  if (isTRUE(overwrite) || !file.exists(saved_files$combined)) {
    ggplot2::ggsave(saved_files$combined, combined, width = combined_width, height = combined_height, units = "in", dpi = dpi)
  }
  if (isTRUE(overwrite) || !file.exists(saved_files$legend_part1)) {
    ggplot2::ggsave(saved_files$legend_part1, legend_part1, width = legend_width, height = legend_height, units = "in", dpi = dpi)
  }
  if (isTRUE(overwrite) || !file.exists(saved_files$legend_part2)) {
    ggplot2::ggsave(saved_files$legend_part2, legend_part2, width = legend_width, height = legend_height, units = "in", dpi = dpi)
  }

  # Return the combined figure, legends and saved paths.
  invisible(list(
    data = plot_df,
    combined = combined,
    legend_part1 = legend_part1,
    legend_part2 = legend_part2,
    saved_files = saved_files
  ))
}

#' Summarize Metabolite Factor Classes
#'
#' @description
#' Metabolomic class overview for the multi-omics/cross-tissue callers and cross-tissue follow-up. It
#' maps all metabolite feature IDs available in `list_de_test$Metabolites$timewise`
#' to metabolite classes, identifies metabolites associated with each MOFA factor
#' in `top_features_correlation`, and reports class counts relative to the full
#' metabolite background available in the dataset.
#'
#' @param list_de_test Nested list of DE results. Must contain
#'   `list_de_test$Metabolites$timewise` with a `feature_ID` column.
#' @param top_features_correlation Data frame of MOFA feature-factor
#'   correlations. Must contain metabolite rows and the columns `feature_ID`,
#'   `factor`, `female_correlation`, `female_pvalue`, `female_padj`,
#'   `male_correlation`, `male_pvalue`, and `male_padj`.
#' @param output_dir Directory containing the three saved summary TSV tables.
#' @param output_prefix Prefix used for output table filenames.
#' @param metabolite_class_map Optional RefMet class table. If supplied,
#'   it should contain a metabolite identifier column (`feature_ID`,
#'   `metabolite`, `metabolite_name`, `name`, `api_query_name`, or
#'   `refmet_name`) and RefMet class columns (`main_class`, `super_class`,
#'   etc.). If omitted, RefMet classes are queried from Metabolomics Workbench.
#' @param correlation_cutoff Inclusive minimum absolute feature-factor correlation.
#' @param padj_cutoff Inclusive maximum adjusted feature-factor correlation p-value.
#' @param query_refmet Logical. If `TRUE` and `metabolite_class_map` is `NULL`,
#'   query the Metabolomics Workbench RefMet API.
#' @param refmet_sleep Seconds to wait between RefMet API requests.
#' @param rerun Logical. If `FALSE` and all expected output files exist, tables
#'   are read from disk instead of recomputed.
#'
#' @details
#' The background includes every metabolite feature in the DE table, without a
#' DE significance filter. Existing feature-factor correlations determine the
#' associated sets; this function reports class counts and percentages without
#' testing class enrichment. The union counts each metabolite once per factor.
#' When `rerun = FALSE`, compatible saved RefMet tables are reused; otherwise
#' the supplied mapping or RefMet API provides the metabolite classes.
#'
#' @return A named list containing:
#'   - `available_metabolites`: all metabolite features in the DE background
#'   - `associated_metabolites`: factor-associated metabolite details by sex
#'   - `class_summary`: class counts and percentages for background, union,
#'     female, and male sets
#'   - `output_files`: paths to the saved tables
#'
#' @export
#' @md
summarize_metabolite_factor_classes <- function(
  list_de_test, top_features_correlation, output_dir,
  output_prefix = "Metabolite_factor_class_summary",
  metabolite_class_map = NULL,
  correlation_cutoff = 0.4,
  padj_cutoff = 0.05,
  query_refmet = is.null(metabolite_class_map),
  refmet_sleep = 0.1,
  rerun = FALSE
) {
  # --- 0. Define output files and reuse existing results when requested ----
  dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

  output_files <- list(
    available_metabolites = file.path(output_dir, paste0(output_prefix, "_available_metabolites.tsv")),
    associated_metabolites = file.path(output_dir, paste0(output_prefix, "_associated_metabolites.tsv")),
    class_summary = file.path(output_dir, paste0(output_prefix, "_class_summary.tsv"))
  )

  if (!rerun && all(file.exists(unlist(output_files)))) {
    cached_available_metabolites <- readr::read_tsv(
      output_files$available_metabolites,
      show_col_types = FALSE
    )
    cached_associated_metabolites <- readr::read_tsv(
      output_files$associated_metabolites,
      show_col_types = FALSE
    )
    cached_class_summary <- readr::read_tsv(
      output_files$class_summary,
      show_col_types = FALSE
    )

    cache_has_refmet_classes <- all(c(
      "refmet_super_class", "refmet_main_class",
      "metabolite_super_class", "metabolite_class"
    ) %in% names(cached_available_metabolites)) &&
      !"metabolite_curated_class" %in% names(cached_available_metabolites)

    if (!cache_has_refmet_classes) {
      message("Cached metabolite class files use deprecated curated classes; recomputing with RefMet classes.")
    } else {
      return(list(
        available_metabolites = cached_available_metabolites,
        associated_metabolites = cached_associated_metabolites,
        class_summary = cached_class_summary,
        output_files = output_files
      ))
    }
  }

  # --- 1. Small internal helpers -------------------------------------------


  normalize_refmet_value <- function(x) {
    x <- as.character(x)
    x <- stringr::str_squish(x)
    dplyr::na_if(x, "") %>%
      dplyr::na_if("-") %>%
      dplyr::na_if("NA") %>%
      dplyr::na_if("NULL")
  }

  get_refmet_data <- function(name) {
    if (!requireNamespace("httr", quietly = TRUE) ||
      !requireNamespace("jsonlite", quietly = TRUE)) {
      stop("Install `httr` and `jsonlite`, or pass `metabolite_class_map` with RefMet classes.", call. = FALSE)
    }

    url <- paste0(
      "https://www.metabolomicsworkbench.org/rest/refmet/match/",
      utils::URLencode(name, reserved = TRUE),
      "/json"
    )

    response <- httr::GET(url)
    empty_result <- tibble::tibble(
      api_query_name = name,
      refmet_name = NA_character_,
      refmet_super_class = NA_character_,
      refmet_main_class = NA_character_
    )

    if (httr::status_code(response) != 200) {
      return(empty_result)
    }

    response_text <- httr::content(response, "text", encoding = "UTF-8")
    response_data <- tryCatch(
      jsonlite::fromJSON(response_text, flatten = TRUE),
      error = function(e) NULL
    )

    if (is.null(response_data) || length(response_data) == 0) {
      return(empty_result)
    }

    response_tbl <- tryCatch(
      tibble::as_tibble(response_data),
      error = function(e) tibble::as_tibble_row(response_data)
    )

    if (nrow(response_tbl) == 0) {
      return(empty_result)
    }

    refmet_name_col <- first_existing_col(c("refmet_name", "name"), names(response_tbl))
    super_col <- first_existing_col(c("super_class", "metabolite_super_class"), names(response_tbl))
    main_col <- first_existing_col(c("main_class", "metabolite_class", "class"), names(response_tbl))

    tibble::tibble(
      api_query_name = name,
      refmet_name = if (!is.na(refmet_name_col)) as.character(response_tbl[[refmet_name_col]][[1]]) else NA_character_,
      refmet_super_class = if (!is.na(super_col)) as.character(response_tbl[[super_col]][[1]]) else NA_character_,
      refmet_main_class = if (!is.na(main_col)) as.character(response_tbl[[main_col]][[1]]) else NA_character_
    )
  }

  query_refmet_class_map <- function(feature_ids) {
    message("Mapping metabolites to RefMet classes via Metabolomics Workbench...")

    tibble::tibble(feature_ID = unique(as.character(feature_ids))) %>%
      dplyr::mutate(api_query_name = clean_metabolite_name(.data$feature_ID)) %>%
      dplyr::mutate(refmet_data = purrr::map(.data$api_query_name, function(query_name) {
        Sys.sleep(refmet_sleep)
        get_refmet_data(query_name) %>%
          dplyr::select(-api_query_name)
      })) %>%
      tidyr::unnest(refmet_data)
  }

  normalize_class_map <- function(class_map) {
    if (is.null(class_map)) {
      return(tibble::tibble(
        join_key = character(),
        refmet_query_name = character(),
        refmet_name = character(),
        refmet_super_class = character(),
        refmet_main_class = character()
      ))
    }

    class_map <- tibble::as_tibble(class_map)
    id_col <- first_existing_col(
      c("feature_ID", "metabolite", "metabolite_name", "name", "api_query_name", "refmet_name"),
      names(class_map)
    )
    main_col <- first_existing_col(
      c("refmet_main_class", "main_class", "metabolite_class", "Class", "class", "refmet_class"),
      names(class_map)
    )
    super_col <- first_existing_col(
      c("refmet_super_class", "super_class", "metabolite_super_class", "Super_class", "superclass"),
      names(class_map)
    )
    refmet_name_col <- first_existing_col(c("refmet_name"), names(class_map))
    query_col <- first_existing_col(c("api_query_name", "query_name"), names(class_map))

    if (is.na(id_col)) {
      stop("`metabolite_class_map` must contain a metabolite identifier column.", call. = FALSE)
    }

    out <- class_map %>%
      dplyr::mutate(join_key = clean_metabolite_name(.data[[id_col]]))

    if (!is.na(main_col)) {
      out <- out %>%
        dplyr::mutate(refmet_main_class = normalize_refmet_value(.data[[main_col]]))
    } else {
      out <- out %>%
        dplyr::mutate(refmet_main_class = NA_character_)
    }

    if (!is.na(super_col)) {
      out <- out %>%
        dplyr::mutate(refmet_super_class = normalize_refmet_value(.data[[super_col]]))
    } else {
      out <- out %>%
        dplyr::mutate(refmet_super_class = NA_character_)
    }

    if (!is.na(refmet_name_col)) {
      out <- out %>%
        dplyr::mutate(refmet_name = normalize_refmet_value(.data[[refmet_name_col]]))
    } else {
      out <- out %>%
        dplyr::mutate(refmet_name = NA_character_)
    }

    if (!is.na(query_col)) {
      out <- out %>%
        dplyr::mutate(refmet_query_name = clean_metabolite_name(.data[[query_col]]))
    } else {
      out <- out %>%
        dplyr::mutate(refmet_query_name = .data$join_key)
    }

    out %>%
      dplyr::select(join_key, refmet_query_name, refmet_name, refmet_super_class, refmet_main_class) %>%
      dplyr::distinct(join_key, .keep_all = TRUE)
  }

  # --- 2. Build the full metabolite background ------------------------------
  metabolite_de <- list_de_test[["Metabolites"]][["timewise"]]
  if (is.null(metabolite_de) || !"feature_ID" %in% names(metabolite_de)) {
    stop("`list_de_test$Metabolites$timewise` must exist and contain `feature_ID`.", call. = FALSE)
  }

  metabolite_feature_ids <- metabolite_de %>%
    dplyr::mutate(feature_ID = as.character(.data$feature_ID)) %>%
    dplyr::distinct(feature_ID) %>%
    dplyr::pull(.data$feature_ID)

  if (is.null(metabolite_class_map) && query_refmet) {
    metabolite_class_map <- query_refmet_class_map(metabolite_feature_ids)
  }

  class_map <- normalize_class_map(metabolite_class_map)

  available_metabolites <- tibble::tibble(feature_ID = metabolite_feature_ids) %>%
    dplyr::mutate(
      metabolite = clean_metabolite_name(.data$feature_ID),
      join_key = clean_metabolite_name(.data$feature_ID)
    ) %>%
    dplyr::left_join(class_map, by = "join_key") %>%
    dplyr::mutate(
      metabolite_super_class = dplyr::coalesce(.data$refmet_super_class, "Unmapped RefMet super class"),
      metabolite_class = dplyr::coalesce(.data$refmet_main_class, "Unmapped RefMet class")
    ) %>%
    dplyr::select(
      feature_ID, metabolite,
      refmet_query_name, refmet_name,
      refmet_super_class, refmet_main_class
    ) %>%
    dplyr::mutate(
      metabolite_super_class = dplyr::coalesce(.data$refmet_super_class, "Unmapped RefMet super class"),
      metabolite_class = dplyr::coalesce(.data$refmet_main_class, "Unmapped RefMet class")
    ) %>%
    dplyr::select(
      feature_ID, metabolite, refmet_query_name, refmet_name,
      metabolite_super_class, metabolite_class,
      refmet_super_class, refmet_main_class
    ) %>%
    dplyr::arrange(metabolite_super_class, metabolite_class, metabolite)

  n_available_total <- dplyr::n_distinct(available_metabolites$feature_ID)

  # --- 3. Extract factor-associated metabolites by sex ----------------------
  metabolite_ids <- available_metabolites$feature_ID

  metabolite_features <- top_features_correlation %>%
    dplyr::mutate(feature_ID = as.character(.data$feature_ID))

  metabolite_feature_flag <- metabolite_features$feature_ID %in% metabolite_ids

  if ("view" %in% names(metabolite_features)) {
    metabolite_feature_flag <- metabolite_feature_flag |
      metabolite_features$view %in% "Metabolites"
  }

  if ("view_raw" %in% names(metabolite_features)) {
    metabolite_feature_flag <- metabolite_feature_flag |
      metabolite_features$view_raw %in% "Metabolites"
  }

  if ("Omic" %in% names(metabolite_features)) {
    metabolite_feature_flag <- metabolite_feature_flag |
      metabolite_features$Omic %in% c("metabolites", "Metabolites")
  }

  metabolite_features <- metabolite_features[metabolite_feature_flag, , drop = FALSE] %>%
    dplyr::filter(.data$feature_ID %in% metabolite_ids)

  female_metabolites <- metabolite_features %>%
    dplyr::transmute(
      feature_ID,
      factor = .data$factor,
      sex = "female",
      correlation = .data$female_correlation,
      pvalue = .data$female_pvalue,
      padj = .data$female_padj
    )

  male_metabolites <- metabolite_features %>%
    dplyr::transmute(
      feature_ID,
      factor = .data$factor,
      sex = "male",
      correlation = .data$male_correlation,
      pvalue = .data$male_pvalue,
      padj = .data$male_padj
    )

  associated_metabolites <- dplyr::bind_rows(female_metabolites, male_metabolites) %>%
    dplyr::filter(
      !is.na(.data$correlation),
      !is.na(.data$padj),
      abs(.data$correlation) >= correlation_cutoff,
      .data$padj <= padj_cutoff
    ) %>%
    dplyr::mutate(
      direction = dplyr::if_else(.data$correlation >= 0, "positive", "negative")
    ) %>%
    dplyr::left_join(available_metabolites, by = "feature_ID") %>%
    dplyr::select(
      metabolite, feature_ID, factor, sex, correlation, pvalue, padj, direction,
      refmet_query_name, refmet_name,
      metabolite_super_class, metabolite_class,
      refmet_super_class, refmet_main_class
    ) %>%
    dplyr::arrange(factor, sex, metabolite_class, metabolite)

  # --- 4. Summarize classes versus the full metabolite background ------------
  background_counts <- available_metabolites %>%
    dplyr::count(
      metabolite_super_class, metabolite_class,
      name = "n_available_class"
    )

  available_summary <- background_counts %>%
    dplyr::transmute(
      factor = "all_available_metabolites",
      association_set = "background",
      metabolite_super_class,
      metabolite_class,
      n_metabolites = .data$n_available_class,
      n_available_class,
      n_associated_total = n_available_total,
      n_available_total = n_available_total,
      pct_of_association_set = 100 * .data$n_available_class / n_available_total,
      pct_of_available_class = 100,
      pct_of_all_available_metabolites = 100 * .data$n_available_class / n_available_total
    )

  if (nrow(associated_metabolites) > 0) {
    summary_source <- dplyr::bind_rows(
      associated_metabolites %>%
        dplyr::mutate(association_set = .data$sex),
      associated_metabolites %>%
        dplyr::group_by(
          factor, feature_ID, metabolite, metabolite_super_class,
          metabolite_class, refmet_query_name, refmet_name,
          refmet_super_class, refmet_main_class
        ) %>%
        dplyr::summarise(
          sex = "union",
          correlation = .data$correlation[which.max(abs(.data$correlation))],
          pvalue = min(.data$pvalue, na.rm = TRUE),
          padj = min(.data$padj, na.rm = TRUE),
          direction = paste(sort(unique(.data$direction)), collapse = "/"),
          .groups = "drop"
        ) %>%
        dplyr::mutate(association_set = "union")
    )

    associated_summary <- summary_source %>%
      dplyr::distinct(
        factor, association_set, feature_ID,
        metabolite_super_class, metabolite_class
      ) %>%
      dplyr::count(
        factor, association_set, metabolite_super_class, metabolite_class,
        name = "n_metabolites"
      ) %>%
      dplyr::left_join(
        background_counts,
        by = c("metabolite_super_class", "metabolite_class")
      ) %>%
      dplyr::group_by(factor, association_set) %>%
      dplyr::mutate(
        n_associated_total = sum(.data$n_metabolites),
        pct_of_association_set = 100 * .data$n_metabolites / .data$n_associated_total
      ) %>%
      dplyr::ungroup() %>%
      dplyr::mutate(
        n_available_total = n_available_total,
        pct_of_available_class = 100 * .data$n_metabolites / .data$n_available_class,
        pct_of_all_available_metabolites = 100 * .data$n_metabolites / n_available_total
      )
  } else {
    associated_summary <- tibble::tibble(
      factor = character(),
      association_set = character(),
      metabolite_super_class = character(),
      metabolite_class = character(),
      n_metabolites = integer(),
      n_available_class = integer(),
      n_associated_total = integer(),
      pct_of_association_set = numeric(),
      n_available_total = integer(),
      pct_of_available_class = numeric(),
      pct_of_all_available_metabolites = numeric()
    )
  }

  class_summary <- dplyr::bind_rows(available_summary, associated_summary) %>%
    dplyr::arrange(factor, association_set, dplyr::desc(n_metabolites), metabolite_class)

  # --- 5. Save and return all tables ----------------------------------------
  readr::write_tsv(available_metabolites, output_files$available_metabolites)
  readr::write_tsv(associated_metabolites, output_files$associated_metabolites)
  readr::write_tsv(class_summary, output_files$class_summary)

  list(
    available_metabolites = available_metabolites,
    associated_metabolites = associated_metabolites,
    class_summary = class_summary,
    output_files = output_files
  )
}
