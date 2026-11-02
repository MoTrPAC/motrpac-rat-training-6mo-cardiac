# Feature Heatmaps
# Reusable calculations and plotting; display selections are supplied by analysis callers.

#' Plot Curated MOFA-Selected ATAC Peaks
#'
#' @description
#' Plots normalized accessibility by sex and training timepoint for ATAC peaks
#' mapped to curated genes. Saves a faceted boxplot with LOESS trends and raw
#' timewise DE p-value stars; does not calculate new statistical tests.
#'
#' @details
#' All matching peaks in the feature-correlation table are kept, with one panel
#' per distinct feature ID. Gene-group order sets panel order; peaks within each
#' gene are ranked by the larger absolute female/male correlation. No additional
#' correlation or p-value filter is applied. Accessibility is taken directly
#' from the normalized matrix, without z-scoring. Stars denote timepoint-versus-
#' sedentary raw p-values: <= 0.05 (*), <= 0.01 (**), and <= 0.001 (***).
#'
#' @param top_features_correlation Data frame with `view_raw`, `feature_ID`,
#'   `rat_gene_name`, `female_correlation`, and `male_correlation` columns.
#' @param list_norm_data Named list containing the feature-by-sample `ATAC_seq` matrix.
#' @param list_de_test Nested DE list containing `ATAC_seq$timewise` with
#'   `feature_ID`, `sex`, `comparison_group`, and raw `p_value` columns.
#' @param metadata Data frame with `Sample`, `Sex`, and `group` columns.
#' @param gene_groups Named list of rat gene-symbol vectors in display order.
#' @param output_file PNG path. Set to `NULL` to return the plot without saving.
#' @param width,height Export dimensions in inches.
#' @param dpi Raster export resolution in dots per inch.
#'
#' @return Invisibly, a list with `plot`, `data`, `selected_peaks`,
#'   `star_positions`, `missing_genes`, `missing_features`, and `output_file`.
#'   If no peaks are available, `plot` and `output_file` are `NULL`.
#' @md
plot_atac_peak_examples <- function(top_features_correlation, list_norm_data,
                                    list_de_test, metadata, gene_groups,
                                    output_file = NULL, width = 12, height = 6.5,
                                    dpi = 600) {
  # 1. Select annotated peaks and rank them within the configured gene order.
  gene_order <- unname(unlist(gene_groups))
  lookup <- tibble::enframe(gene_groups, name = "candidate_group", value = "rat_gene_name") |>
    tidyr::unnest("rat_gene_name")
  selected <- top_features_correlation |>
    dplyr::filter(.data$view_raw == "ATAC_seq", .data$rat_gene_name %in% gene_order) |>
    dplyr::left_join(lookup, by = "rat_gene_name") |>
    dplyr::mutate(
      gene_order = match(.data$rat_gene_name, gene_order),
      strongest_abs_correlation = pmax(abs(.data$female_correlation), abs(.data$male_correlation), na.rm = TRUE)
    ) |>
    dplyr::arrange(.data$gene_order, .data$candidate_group, dplyr::desc(.data$strongest_abs_correlation), .data$feature_ID)
  missing_genes <- setdiff(gene_order, selected$rat_gene_name)
  mat <- list_norm_data$ATAC_seq
  feature_ids <- intersect(unique(selected$feature_ID), rownames(mat))
  missing_features <- setdiff(selected$feature_ID, feature_ids)
  if (length(missing_genes)) message("No MOFA-selected ATAC peak found for: ", paste(missing_genes, collapse = ", "))
  if (length(missing_features)) message("ATAC peaks missing from normalized data: ", paste(missing_features, collapse = ", "))
  if (!length(feature_ids)) {
    return(invisible(list(plot = NULL, data = tibble::tibble(), selected_peaks = selected[0, ],
                          star_positions = tibble::tibble(), missing_genes = missing_genes,
                          missing_features = missing_features, output_file = NULL)))
  }
  peaks <- selected |>
    dplyr::filter(.data$feature_ID %in% feature_ids) |>
    dplyr::distinct(.data$feature_ID, .keep_all = TRUE) |>
    dplyr::group_by(.data$rat_gene_name) |>
    dplyr::mutate(feature_label = if (dplyr::n() > 1) paste0(.data$rat_gene_name, " peak ", dplyr::row_number()) else .data$rat_gene_name) |>
    dplyr::ungroup() |>
    dplyr::mutate(feature_label = factor(.data$feature_label, levels = unique(.data$feature_label)))

  # 2. Align sample metadata; share the same timepoint coding with the DE table.
  timepoints <- c("SED", "1w", "2w", "4w", "8w")
  sexes <- c("female", "male")
  normalize_timepoint <- function(x) {
    dplyr::recode(as.character(x), control = "SED", `0` = "SED", `1` = "1w", `2` = "2w", `4` = "4w", `8` = "8w")
  }
  sample_meta <- metadata |>
    dplyr::transmute(Sample = sub("^x", "", as.character(.data$Sample)),
                     sex = factor(tolower(as.character(.data$Sex)), levels = sexes),
                     timepoint = factor(normalize_timepoint(.data$group), levels = timepoints)) |>
    dplyr::filter(!is.na(.data$sex), !is.na(.data$timepoint))
  plot_data <- mat[feature_ids, , drop = FALSE] |>
    as.data.frame(check.names = FALSE) |>
    tibble::rownames_to_column("feature_ID") |>
    tidyr::pivot_longer(-"feature_ID", names_to = "Sample", values_to = "normalized_accessibility") |>
    dplyr::inner_join(sample_meta, by = "Sample") |>
    dplyr::inner_join(dplyr::select(peaks, "feature_ID", "rat_gene_name", "candidate_group", "feature_label", "strongest_abs_correlation"), by = "feature_ID") |>
    dplyr::filter(!is.na(.data$normalized_accessibility)) |>
    dplyr::mutate(x_pos = match(.data$timepoint, timepoints) + ifelse(.data$sex == "male", 6, 0))

  # 3. Position existing raw DE significance stars above each sex/timepoint box.
  timewise_p <- list_de_test$ATAC_seq$timewise |>
    dplyr::filter(.data$feature_ID %in% feature_ids) |>
    dplyr::transmute(feature_ID = .data$feature_ID,
                     sex = factor(tolower(as.character(.data$sex)), levels = sexes),
                     timepoint = factor(normalize_timepoint(.data$comparison_group), levels = timepoints),
                     p_value = as.numeric(.data$p_value),
                     significance_label = dplyr::case_when(
                       .data$p_value <= 0.001 ~ "***", .data$p_value <= 0.01 ~ "**",
                       .data$p_value <= 0.05 ~ "*", TRUE ~ "")) |>
    dplyr::filter(!is.na(.data$sex), .data$timepoint %in% timepoints[-1])
  stars <- plot_data |>
    dplyr::group_by(.data$feature_ID, .data$feature_label) |>
    dplyr::mutate(panel_range = diff(range(.data$normalized_accessibility))) |>
    dplyr::group_by(.data$feature_ID, .data$feature_label, .data$sex, .data$timepoint, .data$x_pos) |>
    dplyr::summarise(ymax = max(.data$normalized_accessibility), panel_range = dplyr::first(.data$panel_range), .groups = "drop") |>
    dplyr::left_join(timewise_p, by = c("feature_ID", "sex", "timepoint")) |>
    dplyr::mutate(
      significance_label = dplyr::coalesce(.data$significance_label, ""),
      star_y = .data$ymax + 0.08 * ifelse(.data$panel_range == 0, 1, .data$panel_range)
    )

  # 4. Build the original boxplot/LOESS layout and delegate export to the shared helper.
  plot <- ggplot2::ggplot(plot_data, ggplot2::aes(.data$x_pos, .data$normalized_accessibility,
                                               fill = .data$timepoint, group = interaction(.data$sex, .data$timepoint))) +
    ggplot2::geom_smooth(ggplot2::aes(group = .data$sex), method = "loess", formula = y ~ x,
                        se = TRUE, level = 0.5, span = 0.9, colour = "grey35", fill = "grey55",
                        linewidth = 0.3, alpha = 0.16) +
    ggplot2::geom_boxplot(width = 0.62, outlier.shape = NA, linewidth = 0.35) +
    ggplot2::geom_text(data = stars, ggplot2::aes(.data$x_pos, .data$star_y, label = .data$significance_label),
                      inherit.aes = FALSE, size = 5.6, colour = "black", fontface = "bold", vjust = 0.4, show.legend = FALSE) +
    ggplot2::facet_wrap(~feature_label, ncol = 4, scales = "free_y") +
    ggplot2::scale_x_continuous(breaks = c(3, 9), labels = c("Female", "Male"), minor_breaks = NULL,
                              expand = ggplot2::expansion(mult = c(0.03, 0.03))) +
    ggplot2::scale_fill_manual(values = PARAM.TIMEPOINT_COLOR[timepoints]) +
    ggplot2::labs(title = "MOFA-selected metabolic ATAC-seq regions", subtitle = "Normalized accessibility by training timepoint and sex",
                  x = NULL, y = "Normalized ATAC accessibility", fill = "Timepoint") +
    ggplot2::theme_bw(base_size = 14) +
    ggplot2::theme(
      legend.position = "top", legend.justification = "left",
      plot.title = ggplot2::element_text(face = "bold", size = 18), plot.subtitle = ggplot2::element_text(size = 15),
      legend.title = ggplot2::element_text(size = 14), legend.text = ggplot2::element_text(size = 13),
      strip.text = ggplot2::element_text(face = "bold", size = 13), axis.title.y = ggplot2::element_text(size = 15),
      axis.text.x = ggplot2::element_text(angle = 0, hjust = 0.5, size = 13), axis.text.y = ggplot2::element_text(size = 12),
      panel.grid.major.x = ggplot2::element_blank(), panel.grid.minor = ggplot2::element_blank()
    )
  if (!is.null(output_file)) save_ggplot(plot, output_file, width, height, dpi)
  invisible(list(plot = plot, data = plot_data, selected_peaks = peaks, star_positions = stars,
                 missing_genes = missing_genes, missing_features = missing_features, output_file = output_file))
}

#' Draw Protein Labels Beside a Curated PTM Heatmap
#'
#' @description Adds centred protein names and grouping bars to the empty
#' `Protein` annotation after drawing a heatmap split by function.
#' @param sites Data frame in heatmap row order, with factor `function_step`
#'   and character `human_gene_name` columns. Each protein's rows must be contiguous.
#' @return Invisibly, `NULL`; labels are drawn on the active graphics device.
#' @md
.draw_curated_ptm_protein_labels <- function(sites) {
  # Locate each protein within its function slice and centre its label/bar.
  groups <- levels(sites$function_step)
  for (slice_i in seq_along(groups)) {
    slice <- sites[sites$function_step == groups[[slice_i]], , drop = FALSE] |>
      dplyr::mutate(slice_row = dplyr::row_number())
    runs <- slice |>
      dplyr::group_by(.data$human_gene_name) |>
      dplyr::summarise(first_row = min(.data$slice_row), last_row = max(.data$slice_row), .groups = "drop")
    n_rows <- nrow(slice)
    ComplexHeatmap::decorate_annotation("Protein", slice = slice_i, {
      for (i in seq_len(nrow(runs))) {
        first <- runs$first_row[[i]]
        last <- runs$last_row[[i]]
        y_top <- 1 - (first - 1 + 0.08) / n_rows
        y_bottom <- 1 - (last - 0.08) / n_rows
        y_mid <- 1 - ((first + last) / 2 - 0.5) / n_rows
        grid::grid.lines(x = grid::unit(c(1.2, 1.2), "mm"), y = grid::unit(c(y_bottom, y_top), "npc"),
                         gp = grid::gpar(col = "black", lwd = 0.55))
        grid::grid.text(runs$human_gene_name[[i]], x = grid::unit(3.2, "mm"), y = grid::unit(y_mid, "npc"),
                        just = "left", gp = grid::gpar(fontsize = 8))
      }
    })
  }
  invisible(NULL)
}

#' Plot a Curated Regulatory PTM Heatmap and Export Timewise Results
#'
#' @description Matches curated sites to timewise DE results, retains every
#' site/sex/timepoint combination, and saves exactly one PNG and one TSV table.
#' Uses the project's shared ComplexHeatmap annotations, colour scale, stars,
#' and device exporter. Does not run enrichment or recalculate DE statistics.
#'
#' @details
#' Site order defines the heatmap rows and function blocks. Protein-adjusted
#' log2FC and p-values are copied from the supplied DE tables; missing results
#' remain `NA` and are shown in grey. Colour limits affect display only, never
#' the exported values. Stars use raw p-values, while the table also retains
#' the input adjusted p-values. Protein names are the curated human gene symbols.
#'
#' @param list_de_test Nested DE list with `<ptm_type>$timewise` tables containing
#'   `feature_ID`, `sex`, `comparison_group`, `logFC`, `p_value`, and `adj_p_value`.
#'   Supply protein-abundance-adjusted PTM results.
#' @param selected_sites Data frame with `function_step`, `human_gene_name`,
#'   `site_label`, `ptm_type`, and unique `feature_ID` columns in plot order.
#'   Keep sites of each protein contiguous within each function block.
#' @param output_dir Directory for the two outputs; created if needed.
#' @param output_prefix Shared basename for the heatmap PNG and timewise TSV.
#' @param function_colors Named colours keyed by the selected function labels.
#' @param color_limits Three increasing log2FC colour breaks: low, zero, high.
#' @param star_p_cutoff Maximum raw p-value receiving a significance star.
#' @param width,height PNG dimensions in inches.
#' @param dpi PNG resolution in dots per inch; defaults to 600.
#'
#' @return Invisibly, a list with `heatmap`, `table`, `log2fc_matrix`,
#'   `pvalue_matrix`, and `output_files`. The table columns are `PTM_id`,
#'   `protein_name`, `sex`, `tp`, `log2FC`, `pvalue`, and `padj`.
#' @md
plot_curated_ptm_heatmap <- function(
    list_de_test, selected_sites, output_dir,
    output_prefix = "Curated_metabolism_PTM",
    function_colors = PARAM.METABOLISM_PTM_FUNCTION_COLORS,
    color_limits = c(-0.6, 0, 0.6), star_p_cutoff = 0.01,
    width = 8.5, height = 8.4, dpi = 600
) {
  # 1. Preserve the curated row order and build the complete sex/timepoint grid.
  if (!nrow(selected_sites) || anyDuplicated(selected_sites$feature_ID)) {
    stop("selected_sites must contain at least one site, with unique feature_IDs.", call. = FALSE)
  }
  sites <- selected_sites |>
    dplyr::mutate(
      function_step = factor(.data$function_step, levels = unique(as.character(.data$function_step))),
      ptm_type = factor(.data$ptm_type, levels = names(PARAM.OMIC_COLOR_CODE)),
      site_label_clean = stringr::str_remove(.data$site_label, "[a-z]$")
    )
  columns <- make_sex_timepoint_col_meta(sex_display = "input", timepoint_col = "Time")
  if (anyNA(sites$ptm_type) || !all(levels(sites$function_step) %in% names(function_colors))) {
    stop("Each PTM type and function block must have a configured colour.", call. = FALSE)
  }

  # 2. Copy existing DE values; complete missing cells without filtering by significance.
  de <- purrr::map_dfr(unique(as.character(sites$ptm_type)), function(type) {
    list_de_test[[type]]$timewise |>
      dplyr::filter(.data$feature_ID %in% sites$feature_ID[as.character(sites$ptm_type) == type]) |>
      dplyr::transmute(
        feature_ID = as.character(.data$feature_ID),
        sex = tolower(as.character(.data$sex)), tp = as.character(.data$comparison_group),
        log2FC = as.numeric(.data$logFC), pvalue = as.numeric(.data$p_value), padj = as.numeric(.data$adj_p_value)
      ) |>
      dplyr::filter(.data$sex %in% c("female", "male"), .data$tp %in% c("1w", "2w", "4w", "8w"))
  })
  if (anyDuplicated(de[c("feature_ID", "sex", "tp")])) {
    stop("Expected one DE result per PTM site, sex, and timepoint.", call. = FALSE)
  }
  table <- tidyr::expand_grid(feature_ID = as.character(sites$feature_ID), col_id = columns$col_id) |>
    dplyr::left_join(dplyr::select(columns, "col_id", "sex", tp = "timepoint"), by = "col_id") |>
    dplyr::left_join(dplyr::select(sites, "feature_ID", protein_name = "human_gene_name"), by = "feature_ID") |>
    dplyr::left_join(de, by = c("feature_ID", "sex", "tp")) |>
    dplyr::transmute(PTM_id = .data$feature_ID, protein_name = .data$protein_name,
                     sex = .data$sex, tp = .data$tp, log2FC = .data$log2FC, pvalue = .data$pvalue, padj = .data$padj)
  dim_names <- list(as.character(sites$feature_ID), as.character(columns$timepoint))
  logfc <- matrix(table$log2FC, nrow = nrow(sites), byrow = TRUE, dimnames = dim_names)
  pvalues <- matrix(table$pvalue, nrow = nrow(sites), byrow = TRUE, dimnames = dim_names)
  stars <- make_star_matrix(pvalues, p_cutoff = star_p_cutoff)
  boundaries <- c(FALSE, head(sites$function_step, -1) == tail(sites$function_step, -1) &
                         head(sites$human_gene_name, -1) != tail(sites$human_gene_name, -1))

  # 3. Recreate the function/PTM/site annotations and the grouped protein labels.
  row_annotation <- ComplexHeatmap::rowAnnotation(
    Function = sites$function_step, PTM = droplevels(sites$ptm_type),
    Site = ComplexHeatmap::anno_text(sites$site_label_clean, location = grid::unit(1, "npc"), just = "right",
                                    gp = grid::gpar(fontsize = 8), width = grid::unit(9, "mm")),
    col = list(Function = function_colors, PTM = PARAM.OMIC_COLOR_CODE[levels(droplevels(sites$ptm_type))]),
    show_annotation_name = FALSE, simple_anno_size = grid::unit(3, "mm")
  )
  protein_annotation <- ComplexHeatmap::rowAnnotation(
    Protein = ComplexHeatmap::anno_empty(border = FALSE, width = grid::unit(21, "mm")),
    show_annotation_name = FALSE, gap = grid::unit(0, "mm")
  )
  top_annotation <- make_sex_timepoint_annotation(
    columns, timepoint_col = "Time", sex_col = "Sex", timepoint_annotation_name = "Time",
    sex_colors = c(female = PARAM.FEMALE_COLOR, male = PARAM.MALE_COLOR),
    show_annotation_name = TRUE, show_legend = TRUE, simple_anno_size_mm = 5,
    annotation_order = c("Sex", "Time"), annotation_name_side = "left",
    annotation_name_gp = grid::gpar(fontsize = 9, fontface = "bold")
  )
  heatmap <- ComplexHeatmap::Heatmap(
    logfc, name = "logFC", col = make_logfc_color_fun(color_limits, c("#2166AC", "white", "#B2182B")),
    na_col = "grey94", top_annotation = top_annotation, left_annotation = row_annotation,
    right_annotation = protein_annotation, row_split = sites$function_step, column_split = columns$Sex,
    cluster_rows = FALSE, cluster_columns = FALSE, cluster_row_slices = FALSE, cluster_column_slices = FALSE,
    row_gap = grid::unit(1.5, "mm"), column_gap = grid::unit(4, "mm"),
    rect_gp = grid::gpar(col = "white", lwd = 0.8), row_title_rot = 0,
    row_title_gp = grid::gpar(fontsize = 10, fontface = "bold"), column_title_gp = grid::gpar(fontsize = 10, fontface = "bold"),
    show_row_names = FALSE, column_names_side = "top", column_names_rot = 0,
    column_names_gp = grid::gpar(fontsize = 9, fontface = "bold"),
    width = grid::unit(ncol(logfc) * 8, "mm"), height = grid::unit(nrow(logfc) * 4.2, "mm"),
    cell_fun = function(j, i, x, y, width, height, fill) {
      if (isTRUE(boundaries[i])) {
        grid::grid.lines(x = grid::unit.c(x - width * 0.5, x + width * 0.5),
                         y = grid::unit.c(y + height * 0.5, y + height * 0.5), gp = grid::gpar(col = "black", lwd = 0.45))
      }
      if (stars[i, j] != "") grid::grid.text(stars[i, j], x, y, gp = grid::gpar(fontsize = 11, fontface = "bold", col = "black"))
    },
    heatmap_legend_param = list(title = "PTM logFC", at = color_limits)
  )

  # 4. Save only the requested heatmap PNG and the seven-column timewise table.
  output_files <- list(
    heatmap = file.path(output_dir, paste0(output_prefix, "_heatmap.png")),
    table = file.path(output_dir, paste0(output_prefix, "_timewise.tsv"))
  )
  save_complex_heatmap(heatmap, output_files$heatmap, width = width, height = height, dpi = dpi,
                       output_format = "png", draw_args = list(heatmap_legend_side = "bottom", annotation_legend_side = "bottom"),
                       after_draw = function(...) .draw_curated_ptm_protein_labels(sites))
  readr::write_tsv(table, output_files$table)
  invisible(list(heatmap = heatmap, table = table, log2fc_matrix = logfc,
                 pvalue_matrix = pvalues, output_files = output_files))
}

#' Rank Duplicate Gene/Omic Features Using the Existing Heatmap Selection Rule
.collapse_gene_omic_features <- function(plot_df, feature_ids, p_cutoff) {
  dropped_duplicate_gene_omics <- tibble::tibble()
  duplicate_feature_scores <- plot_df %>%
    dplyr::group_by(.data$row_id, .data$feature_ID, .data$raw_omic, .data$omic_pretty, .data$gene_name) %>%
    dplyr::summarise(
      n_significant_cells = sum(!is.na(.data$p_value) & .data$p_value <= p_cutoff),
      max_abs_logFC = max(abs(.data$logFC), na.rm = TRUE),
      min_p_value = min(.data$p_value, na.rm = TRUE),
      feature_order = match(dplyr::first(.data$feature_ID), feature_ids),
      .groups = "drop"
    ) %>%
    dplyr::mutate(
      max_abs_logFC = dplyr::if_else(is.infinite(.data$max_abs_logFC), NA_real_, .data$max_abs_logFC),
      min_p_value = dplyr::if_else(is.infinite(.data$min_p_value), NA_real_, .data$min_p_value)
    )

  duplicate_gene_omic_groups <- duplicate_feature_scores %>%
    dplyr::count(.data$gene_name, .data$raw_omic, name = "n_features") %>%
    dplyr::filter(.data$n_features > 1)

  if (nrow(duplicate_gene_omic_groups) > 0) {
    kept_duplicate_rows <- duplicate_feature_scores %>%
      dplyr::semi_join(duplicate_gene_omic_groups, by = c("gene_name", "raw_omic")) %>%
      dplyr::arrange(
        .data$gene_name,
        .data$raw_omic,
        dplyr::desc(.data$n_significant_cells),
        dplyr::desc(.data$max_abs_logFC),
        .data$min_p_value,
        .data$feature_order,
        .data$feature_ID
      ) %>%
      dplyr::group_by(.data$gene_name, .data$raw_omic) %>%
      dplyr::slice(1) %>%
      dplyr::ungroup()

    dropped_duplicate_gene_omics <- duplicate_feature_scores %>%
      dplyr::semi_join(duplicate_gene_omic_groups, by = c("gene_name", "raw_omic")) %>%
      dplyr::anti_join(
        kept_duplicate_rows %>% dplyr::select("row_id"),
        by = "row_id"
      )

    if (nrow(dropped_duplicate_gene_omics) > 0) {
      message(
        "Collapsed duplicate gene/omic feature rows: ",
        paste(
          paste0(dropped_duplicate_gene_omics$gene_name, " / ", dropped_duplicate_gene_omics$omic_pretty,
                 " / ", dropped_duplicate_gene_omics$feature_ID),
          collapse = "; "
        )
      )
    }

    plot_df <- plot_df %>%
      dplyr::filter(!.data$row_id %in% dropped_duplicate_gene_omics$row_id)
  }
  list(plot_data = plot_df, dropped = dropped_duplicate_gene_omics)
}

#' Plot Curated Feature Log2FC Heatmaps by Sex and Timepoint
#'
#' @description Extracts timewise DE results for requested features, groups rows
#' by gene and omic, and saves a compact heatmap plus an optional shared legend.
#' The same helper supports HEART and other tissues by supplying their DE lists.
#'
#' @details
#' When requested, restricts feature IDs to the selected MOFA feature table;
#' explicitly forced genes bypass that restriction. Mapping priority selects
#' one gene annotation per feature/omic, preferring rat then human gene symbols.
#' If several results exist for one feature/sex/timepoint, the smallest raw
#' p-value is retained. Duplicate features for one gene/omic can be collapsed
#' using the number of significant cells, maximum absolute log2FC, minimum
#' p-value, then input feature order (with feature ID as the final tie-breaker).
#'
#' Gene groups follow `gene_order`, or their first requested feature when no
#' order is supplied; rows within each group follow `omic_order`. Stars use raw
#' DE p-values, without recalculating tests or multiple-testing correction.
#' Colour limits clip the displayed matrix only; raw log2FC remains available
#' in the return value and is used for optional column summaries. Missing cells
#' are grey; sex/timepoint columns absent from all results are omitted.
#'
#' @param feature_ids Character vector of requested feature IDs.
#' @param plot_name Output filename stem, without extension.
#' @param output_dir Directory for the heatmap and legend; created if needed.
#' @param de_list Named list of omic DE results, each containing a `timewise`
#'   table with `feature_ID`, `sex`, `comparison_group`, `logFC`, and `p_value`.
#' @param feature_to_gene_tbl Mapping table with `feature_ID`, `Omic`,
#'   `rat_gene_name`, `human_gene_name`, and `mapping_priority`. Gene names and
#'   priority are optional; unmapped features use their feature ID as the label.
#' @param selected_features_tbl Optional data frame with `feature_ID` identifying
#'   selected MOFA features. If `NULL`, uses global `selected_features` if present.
#' @param restrict_to_selected_features Logical; restrict to selected IDs when
#'   a valid selection table is available. If unavailable, keep requested IDs.
#' @param gene_order Optional gene-symbol vector defining row-group order;
#'   matched without regard to case. Unlisted genes follow in input order.
#' @param force_include_gene_names Optional rat/human gene symbols whose mapped
#'   features are added and retained even when absent from the selection table.
#' @param force_include_omics Omic names to search for explicitly forced genes.
#' @param collapse_duplicate_gene_omics Logical; retain one feature per gene/omic
#'   using the ranking described above. Different omics remain separate rows.
#' @param omic_name_map Named vector mapping raw omic names to display labels.
#' @param omic_colors Named colours keyed by displayed omic labels.
#' @param omic_order Displayed omic-label order within each gene group.
#' @param timepoints,sexes Character vectors defining column order.
#' @param timepoint_colors Named colours keyed by `timepoints`.
#' @param p_cutoff Maximum raw p-value receiving a single significance star.
#' @param color_limits Three increasing log2FC colour breaks: low, zero, high.
#' @param color_palette Three corresponding colours.
#' @param width,height Export dimensions in inches. When `height = NULL`, size
#'   the figure from the row count, cell height, gene gaps and annotation space.
#' @param cell_width_mm,cell_height_mm Optional cell dimensions in millimetres;
#'   set heatmap body size from the column/row counts without changing export size.
#' @param text_size Label and legend font size in points.
#' @param star_size Star font size in points; `NULL` uses `text_size + 2`.
#' @param star_x_nudge_fraction,star_y_nudge_fraction Star offsets as fractions
#'   of cell width/height. A small negative vertical offset optically centers
#'   the raised asterisk glyph; zero places its text anchor at the cell centre.
#' @param show_column_trend Logical; add a line annotation summarising each column.
#' @param column_trend_stat Summary of raw log2FC: `"median"` or `"mean"`.
#' @param column_trend_ylim Optional trend-axis limits; defaults to colour limits.
#' @param column_trend_height_mm Trend annotation height in millimetres.
#' @param gene_label_width_mm Gene-label annotation width in millimetres.
#' @param gene_group_bar_width Line width for the bar linking a gene's omic rows.
#' @param row_gap_mm Gap between gene groups in millimetres.
#' @param column_gap_mm Gap between sex blocks in millimetres. Zero joins the
#'   blocks with a thin black divider; outer edges use heavier black rules.
#' @param cluster_rows Logical; cluster rows within each gene group.
#' @param save_global_legend Logical; also save a standalone log2FC/sex/week/omic/
#'   significance legend. Legends are hidden in the main heatmap.
#' @param global_legend_file Legend filename relative to `output_dir`; `NULL`
#'   uses `<plot_name>_global_legend.<output_format>`.
#' @param global_legend_width,global_legend_height Legend dimensions in inches.
#' @param output_format Export format: `"pdf"` or `"png"`.
#' @param dpi Raster export resolution in dots per inch.
#'
#' @return Invisibly, a list with `heatmap`, `plot_data`, `row_metadata`,
#'   `trend_data`, `trend_values`, `logfc_raw_matrix`, `logfc_matrix`,
#'   `pvalue_matrix`, `force_included_features`, `dropped_unselected_features`,
#'   `dropped_duplicate_gene_omics`, `global_legend`, `output_file`, and
#'   `global_legend_file`. Trend entries are `NULL` when disabled; the legend
#'   path is `NULL` when no standalone legend is exported.
#' @md
plot_feature_timewise_heatmap <- function(
    feature_ids, plot_name, output_dir,
    de_list = list_de_test,
    feature_to_gene_tbl = feature_to_gene,
    selected_features_tbl = NULL,
    restrict_to_selected_features = TRUE,
    gene_order = NULL,
    force_include_gene_names = NULL,
    force_include_omics = c("Transcriptomic", "Proteomic"),
    collapse_duplicate_gene_omics = TRUE,
    omic_name_map = PARAM.OMIC_NAME,
    omic_colors = PARAM.OMIC_COLOR,
    omic_order = PARAM.OMIC_ORDER,
    timepoints = c("1w", "2w", "4w", "8w"),
    timepoint_colors = PARAM.TIMEPOINT_COLOR,
    sexes = c("female", "male"),
    p_cutoff = 0.01,
    color_limits = c(-1, 0, 1),
    color_palette = c("dodgerblue4", "white", "firebrick3"),
    width = 5,
    height = 4,
    cell_width_mm = NULL,
    cell_height_mm = NULL,
    text_size = 9,
    star_size = NULL,
    star_x_nudge_fraction = 0,
    star_y_nudge_fraction = -0.16,
    show_column_trend = FALSE,
    column_trend_stat = c("median", "mean"),
    column_trend_ylim = NULL,
    column_trend_height_mm = 7,
    gene_label_width_mm = 18,
    gene_group_bar_width = 1.2,
    row_gap_mm = 1.2,
    column_gap_mm = 0,
    cluster_rows = FALSE,
    save_global_legend = TRUE,
    global_legend_file = NULL,
    global_legend_width = 12,
    global_legend_height = 1.4,
    output_format = c("pdf", "png"),
    dpi = 600
) {
  # --- 1. ARGUMENT CHECKS & OUTPUT SETTINGS ---
  output_format <- match.arg(output_format)
  column_trend_stat <- match.arg(column_trend_stat)
  if (is.null(star_size)) {
    star_size <- text_size + 2
  }
  if (is.null(column_trend_ylim)) {
    column_trend_ylim <- range(color_limits, na.rm = TRUE)
  }

  if (length(feature_ids) == 0) {
    stop("feature_ids must contain at least one feature_ID.")
  }
  feature_ids <- unique(as.character(feature_ids))
  if (!is.null(gene_order)) {
    gene_order <- unique(as.character(gene_order))
    gene_order_key <- tolower(gene_order)
  } else {
    gene_order_key <- NULL
  }

  if (!dir.exists(output_dir)) {
    dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
  }
  if (is.null(names(timepoint_colors))) {
    if (length(timepoint_colors) == length(timepoints)) {
      timepoint_colors <- stats::setNames(timepoint_colors, timepoints)
    } else {
      stop("timepoint_colors must be named with all values in timepoints, or have the same length as timepoints.")
    }
  }
  if (!all(timepoints %in% names(timepoint_colors))) {
    stop("timepoint_colors is missing colors for: ", paste(setdiff(timepoints, names(timepoint_colors)), collapse = ", "))
  }
  timepoint_colors <- timepoint_colors[timepoints]

  # --- 2. OPTIONAL BIOLOGY-FIRST GENE EXCEPTIONS ---
  force_include_feature_ids <- character(0)
  if (!is.null(force_include_gene_names) && length(force_include_gene_names) > 0) {
    force_gene_names_input <- unique(as.character(force_include_gene_names))
    force_gene_names_key <- tolower(force_gene_names_input)
    force_include_omics <- unique(resolve_omic_names(as.character(force_include_omics), omic_name_map, "feature"))

    force_feature_map <- add_missing_columns(
      feature_to_gene_tbl, c("Omic", "rat_gene_name", "human_gene_name"), NA_character_
    )

    force_feature_map <- force_feature_map %>%
      dplyr::mutate(
        feature_ID = as.character(.data$feature_ID),
        raw_omic = resolve_omic_names(as.character(.data$Omic), omic_name_map, "feature"),
        rat_gene_key = tolower(as.character(.data$rat_gene_name)),
        human_gene_key = tolower(as.character(.data$human_gene_name))
      ) %>%
      dplyr::filter(
        .data$raw_omic %in% force_include_omics,
        .data$raw_omic %in% names(de_list),
        .data$rat_gene_key %in% force_gene_names_key |
          .data$human_gene_key %in% force_gene_names_key
      )

    force_include_feature_ids <- force_feature_map %>%
      dplyr::pull("feature_ID") %>%
      unique()

    found_force_genes <- unique(c(
      force_feature_map$rat_gene_key,
      force_feature_map$human_gene_key
    ))
    found_force_genes <- found_force_genes[!is.na(found_force_genes)]
    missing_force_genes <- force_gene_names_input[!force_gene_names_key %in% found_force_genes]

    if (length(missing_force_genes) > 0) {
      warning(
        "No transcriptomic/proteomic feature_ID found for force_include_gene_names: ",
        paste(missing_force_genes, collapse = ", ")
      )
    }

    if (length(force_include_feature_ids) > 0) {
      feature_ids <- unique(c(feature_ids, force_include_feature_ids))
    }
  }

  # --- 3. OPTIONAL MOFA-SELECTED FEATURE FILTER ---
  dropped_unselected <- character(0)
  if (isTRUE(restrict_to_selected_features)) {
    if (is.null(selected_features_tbl) &&
        exists("selected_features", inherits = TRUE) &&
        inherits(get("selected_features", inherits = TRUE), "data.frame")) {
      selected_features_tbl <- get("selected_features", inherits = TRUE)
    }

    if (!is.null(selected_features_tbl) && "feature_ID" %in% colnames(selected_features_tbl)) {
      selected_feature_ids <- selected_features_tbl %>%
        dplyr::mutate(feature_ID = as.character(.data$feature_ID)) %>%
        dplyr::pull("feature_ID") %>%
        unique()

      allowed_feature_ids <- union(selected_feature_ids, force_include_feature_ids)
      dropped_unselected <- setdiff(feature_ids, allowed_feature_ids)
      feature_ids <- intersect(feature_ids, allowed_feature_ids)

      if (length(dropped_unselected) > 0) {
        warning(
          "Dropped feature_IDs not present in selected_features_tbl/global selected_features: ",
          paste(dropped_unselected, collapse = ", ")
        )
      }

      if (length(feature_ids) == 0) {
        stop("No requested feature_ID remains after restricting to selected MOFA-associated features.")
      }
    }
  }

  # --- 4. FEATURE-TO-GENE MAPPING ---
  feature_map <- prepare_feature_annotations(feature_to_gene_tbl, omic_name_map, "feature") %>%
    dplyr::filter(.data$feature_ID %in% feature_ids) %>%
    dplyr::arrange(.data$feature_ID, .data$raw_omic, .data$mapping_priority) %>%
    dplyr::select(feature_ID, raw_omic, omic_pretty, gene_name) %>%
    dplyr::distinct(.data$feature_ID, .data$raw_omic, .keep_all = TRUE)

  missing_from_map <- setdiff(feature_ids, feature_map$feature_ID)
  if (length(missing_from_map) > 0) {
    warning(
      "Some feature_IDs were not found in feature_to_gene and will be searched across de_list without gene labels: ",
      paste(missing_from_map, collapse = ", ")
    )
  }

  # --- 5. TARGET OMICS & TIMEWISE DE EXTRACTION ---
  feature_omic_targets <- feature_map %>%
    dplyr::filter(!is.na(.data$raw_omic), .data$raw_omic %in% names(de_list)) %>%
    dplyr::select(feature_ID, raw_omic) %>%
    dplyr::distinct()

  if (length(missing_from_map) > 0) {
    feature_omic_targets <- dplyr::bind_rows(
      feature_omic_targets,
      tidyr::expand_grid(
        feature_ID = missing_from_map,
        raw_omic = names(de_list)
      )
    ) %>%
      dplyr::distinct()
  }

  if (nrow(feature_omic_targets) == 0) {
    stop("No provided feature_ID could be assigned to an omic present in de_list.")
  }

  de_long <- extract_timewise_de(de_list, feature_omic_targets, timepoints, sexes)

  if (nrow(de_long) == 0) {
    stop("No matching rows found in de_list$<omic>$timewise for the provided feature_ids.")
  }

  # --- 6. PLOT DATA, ROW ORDER & MATRIX CONSTRUCTION ---
  plot_df <- de_long %>%
    dplyr::left_join(feature_map, by = c("feature_ID", "raw_omic")) %>%
    dplyr::mutate(
      logFC = as.numeric(.data$logFC),
      p_value = as.numeric(.data$p_value),
      omic_pretty = dplyr::coalesce(.data$omic_pretty, unname(omic_name_map[.data$raw_omic]), .data$raw_omic),
      gene_name = dplyr::coalesce(.data$gene_name, .data$feature_ID),
      sex = factor(.data$sex, levels = sexes),
      comparison_group = factor(.data$comparison_group, levels = timepoints),
      col_id = paste(.data$sex, .data$comparison_group, sep = "_"),
      row_id = paste(.data$feature_ID, .data$raw_omic, sep = "___")
    ) %>%
    dplyr::group_by(.data$row_id, .data$col_id) %>%
    dplyr::slice_min(order_by = .data$p_value, n = 1, with_ties = FALSE) %>%
    dplyr::ungroup()

  # Rank duplicate gene/omic features before constructing the display matrices.
  dropped_duplicate_gene_omics <- tibble::tibble()
  if (isTRUE(collapse_duplicate_gene_omics)) {
    collapsed <- .collapse_gene_omic_features(plot_df, feature_ids, p_cutoff)
    plot_df <- collapsed$plot_data
    dropped_duplicate_gene_omics <- collapsed$dropped
  }

  row_meta <- plot_df %>%
    dplyr::select(row_id, feature_ID, raw_omic, omic_pretty, gene_name) %>%
    dplyr::distinct(.data$row_id, .keep_all = TRUE) %>%
    dplyr::mutate(
      feature_order = match(.data$feature_ID, feature_ids),
      requested_gene_order = if (!is.null(gene_order_key)) {
        match(tolower(as.character(.data$gene_name)), gene_order_key)
      } else {
        NA_integer_
      },
      omic_pretty = factor(.data$omic_pretty, levels = omic_order)
    ) %>%
    dplyr::group_by(.data$gene_name) %>%
    dplyr::mutate(
      gene_order = if (!is.null(gene_order_key)) {
        if (any(!is.na(.data$requested_gene_order))) {
          min(.data$requested_gene_order, na.rm = TRUE)
        } else {
          length(gene_order_key) + min(.data$feature_order, na.rm = TRUE)
        }
      } else {
        min(.data$feature_order, na.rm = TRUE)
      }
    ) %>%
    dplyr::ungroup() %>%
    dplyr::arrange(.data$gene_order, .data$gene_name, .data$omic_pretty, .data$feature_order)

  if (!is.null(gene_order)) {
    plotted_gene_names <- unique(row_meta$gene_name)
    missing_gene_order <- gene_order[!tolower(gene_order) %in% tolower(plotted_gene_names)]
    if (length(missing_gene_order) > 0) {
      warning(
        "Some genes in gene_order are not plotted after filtering/mapping: ",
        paste(missing_gene_order, collapse = ", ")
      )
    }
  }

  row_meta <- row_meta %>%
    dplyr::add_count(.data$gene_name, name = "gene_name_n") %>%
    dplyr::group_by(.data$gene_name) %>%
    dplyr::mutate(
      display_name = dplyr::if_else(dplyr::row_number() == 1, .data$gene_name, "")
    ) %>%
    dplyr::ungroup()

  col_order <- unlist(lapply(sexes, function(current_sex) paste(current_sex, timepoints, sep = "_")))
  col_labels <- rep(timepoints, length(sexes))
  names(col_labels) <- col_order

  mat_logfc_raw <- timewise_plot_matrix(plot_df, "logFC")

  mat_p <- timewise_plot_matrix(plot_df, "p_value")

  mat_logfc_raw <- mat_logfc_raw[row_meta$row_id, intersect(col_order, colnames(mat_logfc_raw)), drop = FALSE]
  mat_logfc <- clip_matrix_values(mat_logfc_raw, color_limits)
  mat_logfc <- mat_logfc[row_meta$row_id, intersect(col_order, colnames(mat_logfc)), drop = FALSE]
  mat_p <- mat_p[row_meta$row_id, colnames(mat_logfc), drop = FALSE]

  rownames(mat_logfc_raw) <- row_meta$row_id
  rownames(mat_logfc) <- row_meta$row_id
  rownames(mat_p) <- row_meta$row_id

  mat_stars <- make_star_matrix(mat_p, p_cutoff = p_cutoff)

  col_meta <- make_sex_timepoint_col_meta(
    sexes = sexes,
    timepoints = timepoints,
    col_id_sep = "_",
    sex_display = "title"
  ) %>%
    dplyr::filter(.data$col_id %in% colnames(mat_logfc)) %>%
    dplyr::arrange(match(.data$col_id, colnames(mat_logfc)))
  column_sex <- col_meta$Sex
  column_timepoint <- col_meta$Timepoint
  n_sex_blocks <- nlevels(droplevels(column_sex))

  row_omic <- droplevels(factor(as.character(row_meta$omic_pretty), levels = omic_order))
  row_omic_colors <- omic_colors[levels(droplevels(row_omic))]
  row_gene_split <- factor(row_meta$gene_name, levels = unique(row_meta$gene_name))
  gene_gap_height_mm <- max(0, nlevels(row_gene_split) - 1) * row_gap_mm
  if (is.null(height)) {
    row_height_mm <- if (is.null(cell_height_mm)) 4 else cell_height_mm
    height <- (nrow(mat_logfc) * row_height_mm + gene_gap_height_mm + 22 +
      if (isTRUE(show_column_trend)) column_trend_height_mm else 0) / 25.4
  }

  column_trend_values <- NULL
  column_trend_df <- NULL
  if (isTRUE(show_column_trend)) {
    column_trend_values <- apply(mat_logfc_raw[, colnames(mat_logfc), drop = FALSE], 2, function(x) {
      if (all(is.na(x))) {
        return(NA_real_)
      }
      if (column_trend_stat == "median") {
        stats::median(x, na.rm = TRUE)
      } else {
        mean(x, na.rm = TRUE)
      }
    })

    trend_col_ids <- names(column_trend_values)
    trend_n_features <- colSums(!is.na(mat_logfc_raw[, trend_col_ids, drop = FALSE]))
    trend_n_significant <- colSums(!is.na(mat_p[, trend_col_ids, drop = FALSE]) & mat_p[, trend_col_ids, drop = FALSE] <= p_cutoff)
    column_trend_df <- tibble::tibble(
      col_id = trend_col_ids,
      sex = sub("_.*$", "", trend_col_ids),
      comparison_group = sub("^[^_]+_", "", trend_col_ids),
      trend_logFC = as.numeric(column_trend_values),
      n_features = as.integer(trend_n_features[trend_col_ids]),
      n_significant = as.integer(trend_n_significant[trend_col_ids])
    ) %>%
      dplyr::mutate(
        sex = factor(.data$sex, levels = sexes),
        comparison_group = factor(.data$comparison_group, levels = timepoints),
        frac_significant = dplyr::if_else(.data$n_features > 0, .data$n_significant / .data$n_features, NA_real_),
        sig_label = paste0(.data$n_significant, "/", .data$n_features)
      )
  }

  # --- 7. HEATMAP ANNOTATIONS ---
  row_ann <- ComplexHeatmap::rowAnnotation(
    Gene = ComplexHeatmap::anno_empty(
      border = FALSE,
      width = grid::unit(gene_label_width_mm, "mm")
    ),
    Omic = row_omic,
    col = list(Omic = row_omic_colors),
    show_annotation_name = FALSE,
    show_legend = FALSE,
    simple_anno_size = grid::unit(3, "mm")
  )

  if (isTRUE(show_column_trend)) {
    top_ann <- make_sex_timepoint_annotation(
      col_meta = col_meta,
      timepoint_colors = timepoint_colors,
      show_annotation_name = FALSE,
      show_legend = FALSE,
      annotation_order = c("Trend", "Sex", "Timepoint"),
      extra_annotations = list(
        Trend = ComplexHeatmap::anno_lines(
          column_trend_values,
          ylim = column_trend_ylim,
          axis = FALSE,
          add_points = FALSE,
          gp = grid::gpar(col = "black", lwd = 0.8),
          height = grid::unit(column_trend_height_mm, "mm")
        )
      )
    )
  } else {
    top_ann <- make_sex_timepoint_annotation(
      col_meta = col_meta,
      timepoint_colors = timepoint_colors,
      show_annotation_name = FALSE,
      show_legend = FALSE,
      annotation_order = c("Sex", "Timepoint")
    )
  }

  # --- 8. HEATMAP BODY & SIGNIFICANCE STARS ---
  ht <- ComplexHeatmap::Heatmap(
    mat_logfc,
    name = "log2FC",
    col = make_logfc_color_fun(color_limits, color_palette),
    na_col = "grey95",
    left_annotation = row_ann,
    top_annotation = top_ann,
    column_split = column_sex,
    column_gap = grid::unit(column_gap_mm, "mm"),
    row_split = row_gene_split,
    row_gap = grid::unit(row_gap_mm, "mm"),
    cluster_rows = cluster_rows,
    cluster_row_slices = FALSE,
    cluster_columns = FALSE,
    cluster_column_slices = FALSE,
    show_row_names = FALSE,
    show_column_names = TRUE,
    show_heatmap_legend = FALSE,
    column_names_side = "top",
    column_names_rot = 45,
    column_names_gp = grid::gpar(fontsize = text_size, fontface = "bold"),
    column_labels = unname(col_labels[colnames(mat_logfc)]),
    column_title = NULL,
    row_title = NULL,
    width = if (!is.null(cell_width_mm)) {
      grid::unit(ncol(mat_logfc) * cell_width_mm +
                   max(0, n_sex_blocks - 1) * column_gap_mm, "mm")
    } else {
      NULL
    },
    height = if (!is.null(cell_height_mm)) {
      grid::unit(nrow(mat_logfc) * cell_height_mm + gene_gap_height_mm, "mm")
    } else {
      NULL
    },
    rect_gp = grid::gpar(col = "white", lwd = 0.6),
    cell_fun = function(j, i, x, y, width, height, fill) {
      if (mat_stars[i, j] != "") {
        grid::grid.text(
          mat_stars[i, j],
          x + width * star_x_nudge_fraction,
          y + height * star_y_nudge_fraction,
          just = "centre",
          gp = grid::gpar(fontsize = star_size, fontface = "bold", col = "black")
        )
      }
    }
  )

  # --- 9. CUSTOM GENE LABELS FOR MULTI-OMIC DUPLICATES ---
  draw_gene_labels <- function(gene) {
    n_gene_rows <- sum(row_meta$gene_name == gene, na.rm = TRUE)

    grid::grid.text(
      gene,
      x = grid::unit(0.80, "npc"),
      y = grid::unit(0.50, "npc"),
      just = "right",
      gp = grid::gpar(fontsize = text_size, fontface = "italic", col = "black")
    )

    if (n_gene_rows > 1) {
      grid::grid.lines(
        x = grid::unit(c(0.92, 0.92), "npc"),
        y = grid::unit(c(0.12, 0.88), "npc"),
        gp = grid::gpar(col = "black", lwd = gene_group_bar_width, lineend = "round")
      )
    }
  }

  decorate_gene_labels <- function() {
    gene_levels <- levels(row_gene_split)
    for (slice_i in seq_along(gene_levels)) {
      ComplexHeatmap::decorate_annotation("Gene", slice = slice_i, {
        draw_gene_labels(gene_levels[slice_i])
      })
    }
  }

  # Draw rules after all cells so white cell borders cannot cover them. Rules
  # stop at each gene gap, preserving the transcript/protein row grouping.
  decorate_body_rules <- function() {
    for (slice_i in seq_len(nlevels(row_gene_split))) {
      for (sex_i in seq_len(n_sex_blocks)) {
        ComplexHeatmap::decorate_heatmap_body(
          "log2FC", row_slice = slice_i, column_slice = sex_i, {
            if (sex_i == 1L || column_gap_mm > 0) {
              grid::grid.lines(
                x = c(0, 0), y = c(0, 1),
                gp = grid::gpar(col = "black", lwd = 1.1)
              )
            }
            grid::grid.lines(
              x = c(1, 1), y = c(0, 1),
              gp = grid::gpar(col = "black", lwd = if (
                sex_i == n_sex_blocks || column_gap_mm > 0
              ) 1.1 else 0.55)
            )
          }
        )
      }
    }
  }

  # --- 10. STANDALONE GLOBAL LEGEND ---
  logfc_legend <- ComplexHeatmap::Legend(
    title = "log2FC",
    col_fun = make_logfc_color_fun(color_limits, color_palette),
    at = color_limits,
    direction = "horizontal",
    legend_width = grid::unit(30, "mm"),
    title_gp = grid::gpar(fontsize = text_size, fontface = "bold"),
    labels_gp = grid::gpar(fontsize = text_size)
  )

  sex_legend <- ComplexHeatmap::Legend(
    title = "Sex",
    labels = c("Female", "Male"),
    legend_gp = grid::gpar(fill = c(PARAM.FEMALE_COLOR, PARAM.MALE_COLOR)),
    title_gp = grid::gpar(fontsize = text_size, fontface = "bold"),
    labels_gp = grid::gpar(fontsize = text_size),
    nrow = 1
  )

  timepoint_levels_present <- intersect(timepoints, as.character(stats::na.omit(unique(column_timepoint))))
  timepoint_legend <- ComplexHeatmap::Legend(
    title = "Week",
    labels = timepoint_levels_present,
    legend_gp = grid::gpar(fill = unname(timepoint_colors[timepoint_levels_present])),
    title_gp = grid::gpar(fontsize = text_size, fontface = "bold"),
    labels_gp = grid::gpar(fontsize = text_size),
    nrow = 1
  )

  omic_levels_present <- levels(droplevels(row_omic))
  omic_legend <- ComplexHeatmap::Legend(
    title = "Omic",
    labels = omic_levels_present,
    legend_gp = grid::gpar(fill = unname(row_omic_colors[omic_levels_present])),
    title_gp = grid::gpar(fontsize = text_size, fontface = "bold"),
    labels_gp = grid::gpar(fontsize = text_size),
    nrow = 1
  )

  star_legend <- ComplexHeatmap::Legend(
    title = "Significance",
    labels = paste0("p <= ", p_cutoff),
    type = "points",
    pch = "*",
    size = grid::unit(4, "mm"),
    legend_gp = grid::gpar(col = "black", fontsize = star_size, fontface = "bold"),
    title_gp = grid::gpar(fontsize = text_size, fontface = "bold"),
    labels_gp = grid::gpar(fontsize = text_size)
  )

  global_legend <- ComplexHeatmap::packLegend(
    logfc_legend, sex_legend, timepoint_legend, omic_legend, star_legend,
    direction = "horizontal",
    gap = grid::unit(5, "mm")
  )

  # --- 11. SAVE FIGURE & RETURN PLOTTING DATA ---
  output_file <- file.path(output_dir, paste0(plot_name, ".", output_format))
  if (is.null(global_legend_file)) {
    global_legend_file <- paste0(plot_name, "_global_legend.", output_format)
  }
  global_legend_path <- file.path(output_dir, global_legend_file)

  save_complex_heatmap(
    ht,
    output_file = output_file,
    width = width,
    height = height,
    output_format = output_format,
    dpi = dpi,
    after_draw = function(...) {
      decorate_gene_labels()
      decorate_body_rules()
    }
  )

  if (isTRUE(save_global_legend)) {
    save_complex_legend(
      global_legend,
      output_file = global_legend_path,
      width = global_legend_width,
      height = global_legend_height,
      output_format = output_format,
      dpi = dpi
    )
  }

  invisible(list(
    heatmap = ht,
    plot_data = plot_df,
    row_metadata = row_meta,
    trend_data = column_trend_df,
    trend_values = column_trend_values,
    logfc_raw_matrix = mat_logfc_raw,
    logfc_matrix = mat_logfc,
    pvalue_matrix = mat_p,
    force_included_features = force_include_feature_ids,
    dropped_unselected_features = dropped_unselected,
    dropped_duplicate_gene_omics = dropped_duplicate_gene_omics,
    global_legend = global_legend,
    output_file = output_file,
    global_legend_file = if (isTRUE(save_global_legend)) global_legend_path else NULL
  ))
}

#' Plot Curated Cardiac PTM Sites by Sex and Training Timepoint
#'
#' @description Matches curated gene/site patterns to quantified PTM features
#' and saves a log2FC heatmap, a candidate-matching table, and timewise statistics.
#' Uses the shared colour, clipping, significance, annotation and export helpers.
#'
#' @details
#' Genes match rat symbols without regard to case. Site regexes match the raw
#' feature-ID suffix or its cleaned form (for example, `S164sS165s` becomes
#' `S164/S165`). Every distinct matching peptide is retained in candidate order;
#' unmatched candidates remain in the matching table but are omitted from the
#' heatmap. If one candidate matches several features, labels show each peptide.
#'
#' The smallest raw p-value resolves duplicate feature/sex/timepoint results.
#' Stars mark raw p-values <= `p_cutoff`; no tests, enrichment, significance
#' filtering or MOFA-selection restriction are performed. Supply the intended
#' PTM DE results (including protein-adjusted results when appropriate).
#' Missing cells remain `NA` and appear grey. Colour limits clip display values
#' only; returned/exported statistics retain the original log2FC and p-values.
#'
#' @param candidate_sites Data frame in row order with `gene`, `ptm_omic`,
#'   `site_label`, and `compartment` (or `functional_annotation`). Optional
#'   `site_regex` defaults to the site label; `biology_note` and `why_retain`
#'   are carried into QC tables without affecting selection.
#' @param list_de_test Named DE list with `<ptm_omic>$timewise` tables containing
#'   `feature_ID`, `sex`, `comparison_group`, `logFC`, and raw `p_value`.
#'   Optional `adj_p_value`, `tscore`, and `selection_fdr` are retained.
#' @param feature_to_gene Mapping table with `feature_ID`, `Omic`,
#'   `rat_gene_name`, and optional `human_gene_name`.
#' @param output_dir Output directory; created if needed.
#' @param p_cutoff Maximum raw p-value receiving a single significance star.
#' @param ptm_omic_map Named vector mapping DE omic names to annotation `Omic` codes.
#' @param timepoints,sexes Character vectors defining column order.
#' @param plot_name Shared filename stem for the heatmap and two TSV tables.
#' @param color_limits Three increasing log2FC colour breaks: low, zero, high.
#' @param color_palette Three corresponding colours.
#' @param timepoint_colors Named colours keyed by `timepoints`.
#' @param sex_colors Named colours keyed by title-case sex labels.
#' @param compartment_colors Optional named compartment colours; `NULL` uses
#'   configured cardiac colours and generates colours for additional labels.
#' @param row_label_width_mm Width of the gene/site annotation in millimetres.
#' @param width,height Export dimensions in inches.
#' @param output_format Heatmap format: `"png"` or `"pdf"`.
#' @param dpi Raster export resolution in dots per inch.
#'
#' @return A list with `heatmap`, `matched_features`, `plot_data`, `row_metadata`,
#'   `logfc_raw_matrix`, `logfc_matrix`, `pvalue_matrix`, and `output_files`.
#'   Output paths are named `heatmap`, `matched_features`, and `timewise_statistics`.
#' @md
plot_cardiac_candidate_ptm_site_heatmap <- function(
    candidate_sites, list_de_test, feature_to_gene, output_dir,
    p_cutoff = 0.01,
    ptm_omic_map = c(
      Acetylation = "prot-ac",
      Phosphorylation = "prot-ph",
      Ubiquitination = "prot-ub"
    ),
    timepoints = c("1w", "2w", "4w", "8w"),
    sexes = c("female", "male"),
    plot_name = "candidate_cardiac_ptm_site_heatmap",
    color_limits = c(-1, 0, 1),
    color_palette = c("dodgerblue4", "white", "firebrick3"),
    timepoint_colors = PARAM.TIMEPOINT_COLOR,
    sex_colors = c(Female = PARAM.FEMALE_COLOR, Male = PARAM.MALE_COLOR),
    compartment_colors = NULL,
    row_label_width_mm = 28,
    width = 5.4,
    height = 3.8,
    output_format = c("png", "pdf"),
    dpi = 600
) {
  # 1. Validate inputs and define optional candidate annotations.
  output_format <- match.arg(output_format)
  if (!dir.exists(output_dir)) {
    dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
  }

  required_candidate_cols <- c("gene", "ptm_omic", "site_label")
  missing_candidate_cols <- setdiff(required_candidate_cols, colnames(candidate_sites))
  if (length(missing_candidate_cols) > 0) {
    stop(
      "candidate_sites is missing required columns: ",
      paste(missing_candidate_cols, collapse = ", ")
    )
  }
  if (!any(c("compartment", "functional_annotation") %in% colnames(candidate_sites))) {
    stop("candidate_sites must contain `compartment` or `functional_annotation`.", call. = FALSE)
  }

  required_feature_cols <- c("feature_ID", "Omic", "rat_gene_name")
  missing_feature_cols <- setdiff(required_feature_cols, colnames(feature_to_gene))
  if (length(missing_feature_cols) > 0) {
    stop(
      "feature_to_gene is missing required columns: ",
      paste(missing_feature_cols, collapse = ", ")
    )
  }

  clean_site_label <- function(site) {
    site <- as.character(site)
    site <- gsub("([A-Z][0-9]+)[a-z]", "\\1", site, perl = TRUE)
    site <- gsub("(?<=[0-9])(?=[A-Z])", "/", site, perl = TRUE)
    site
  }

  if (!"site_regex" %in% colnames(candidate_sites)) {
    candidate_sites$site_regex <- NA_character_
  }
  if (!"why_retain" %in% colnames(candidate_sites)) {
    candidate_sites$why_retain <- NA_character_
  }
  if (!"biology_note" %in% colnames(candidate_sites)) {
    candidate_sites$biology_note <- NA_character_
  }
  if (!"compartment" %in% colnames(candidate_sites)) {
    candidate_sites$compartment <- candidate_sites$functional_annotation
  }

  # 2. Preserve the curated order and normalize gene/site labels for matching.
  candidate_tbl <- candidate_sites |>
    dplyr::mutate(
      candidate_order = dplyr::row_number(),
      gene = as.character(.data$gene),
      gene_upper = toupper(.data$gene),
      ptm_omic = as.character(.data$ptm_omic),
      site_label = as.character(.data$site_label),
      site_regex = dplyr::if_else(
        !is.na(.data$site_regex) & .data$site_regex != "",
        as.character(.data$site_regex),
        as.character(.data$site_label)
      ),
      compartment = as.character(.data$compartment),
      biology_note = as.character(.data$biology_note),
      why_retain = as.character(.data$why_retain),
      candidate_id = paste(.data$gene_upper, .data$ptm_omic, .data$site_label, sep = "__")
    )

  available_ptm_omics <- intersect(unique(candidate_tbl$ptm_omic), names(list_de_test))
  if (length(available_ptm_omics) == 0) {
    stop("None of the requested PTM omics are available in list_de_test.")
  }

  feature_map <- feature_to_gene |>
    dplyr::mutate(
      feature_ID = as.character(.data$feature_ID),
      Omic = as.character(.data$Omic),
      rat_gene_name = as.character(.data$rat_gene_name),
      human_gene_name = if ("human_gene_name" %in% colnames(feature_to_gene)) {
        as.character(.data$human_gene_name)
      } else {
        NA_character_
      },
      gene_upper = toupper(.data$rat_gene_name),
      ptm_site_raw = vapply(
        strsplit(as.character(.data$feature_ID), "_", fixed = TRUE),
        function(x) utils::tail(x, 1),
        character(1)
      ),
      ptm_site = clean_site_label(.data$ptm_site_raw)
    ) |>
    dplyr::filter(.data$Omic %in% unname(ptm_omic_map[available_ptm_omics]))

  # 3. Match candidate regexes to peptide suffixes; retain unmatched candidates
  # in the QC table and keep every distinct hit rather than choosing one site.
  matched_features <- dplyr::bind_rows(lapply(seq_len(nrow(candidate_tbl)), function(i) {
    candidate <- candidate_tbl[i, ]
    target_omic <- unname(ptm_omic_map[candidate$ptm_omic])
    hits <- feature_map |>
      dplyr::filter(
        .data$gene_upper == candidate$gene_upper,
        .data$Omic == target_omic,
        grepl(candidate$site_regex, .data$ptm_site_raw, ignore.case = TRUE) |
          grepl(candidate$site_regex, .data$ptm_site, ignore.case = TRUE)
      ) |>
      dplyr::select("feature_ID", "rat_gene_name", "human_gene_name", "ptm_site", "ptm_site_raw") |>
      dplyr::distinct()
    if (!nrow(hits)) {
      return(dplyr::bind_cols(
        dplyr::select(candidate, "candidate_order", "candidate_id", "gene", "ptm_omic",
                       "site_label", "site_regex", "compartment", "biology_note", "why_retain"),
        tibble::as_tibble(hits[NA_integer_, ]), matched = FALSE
      ))
    }
    hits |>
      dplyr::mutate(
        candidate_order = candidate$candidate_order,
        candidate_id = candidate$candidate_id,
        gene = candidate$gene,
        ptm_omic = candidate$ptm_omic,
        site_label = candidate$site_label,
        site_regex = candidate$site_regex,
        compartment = candidate$compartment,
        biology_note = candidate$biology_note,
        why_retain = candidate$why_retain,
        matched = TRUE,
        .before = "feature_ID"
      )
  }))

  matched_plot_features <- matched_features |>
    dplyr::filter(.data$matched, !is.na(.data$feature_ID))
  if (nrow(matched_plot_features) == 0) {
    stop("None of the candidate PTM sites matched feature_to_gene.")
  }

  # 4. Copy existing timewise DE results; stars use raw p-values.
  timewise_rows <- dplyr::bind_rows(lapply(available_ptm_omics, function(omic_name) {
    timewise_tbl <- list_de_test[[omic_name]]$timewise
    if (is.null(timewise_tbl)) {
      return(NULL)
    }

    required_da_cols <- c("feature_ID", "sex", "comparison_group", "logFC", "p_value")
    missing_da_cols <- setdiff(required_da_cols, colnames(timewise_tbl))
    if (length(missing_da_cols) > 0) {
      stop(
        omic_name,
        " timewise table is missing required columns: ",
        paste(missing_da_cols, collapse = ", ")
      )
    }

    timewise_tbl |>
      dplyr::mutate(
        feature_ID = as.character(.data$feature_ID),
        ptm_omic = omic_name,
        sex = tolower(as.character(.data$sex)),
        comparison_group = as.character(.data$comparison_group)
      ) |>
      dplyr::select(
        dplyr::all_of(c("feature_ID", "ptm_omic", "sex", "comparison_group", "logFC", "p_value")),
        adj_p_value = dplyr::any_of("adj_p_value"),
        tscore = dplyr::any_of("tscore"),
        selection_fdr = dplyr::any_of("selection_fdr")
      )
  }))

  plot_data <- timewise_rows |>
    dplyr::inner_join(
      matched_plot_features,
      by = c("feature_ID", "ptm_omic"),
      relationship = "many-to-many"
    ) |>
    dplyr::filter(
      .data$sex %in% sexes,
      .data$comparison_group %in% timepoints
    ) |>
    dplyr::mutate(
      sex = factor(.data$sex, levels = sexes),
      comparison_group = factor(.data$comparison_group, levels = timepoints),
      col_id = paste(.data$sex, .data$comparison_group, sep = "_"),
      row_id = paste(.data$candidate_id, .data$feature_ID, sep = "___"),
      logFC = as.numeric(.data$logFC),
      p_value = as.numeric(.data$p_value)
    ) |>
    dplyr::group_by(.data$row_id, .data$col_id) |>
    dplyr::slice_min(order_by = .data$p_value, n = 1, with_ties = FALSE) |>
    dplyr::ungroup()

  if (nrow(plot_data) == 0) {
    stop("No matching timewise PTM rows were found for the candidate sites.")
  }

  # 5. Order rows by candidate then feature; disambiguate multiple peptide hits.
  row_meta <- plot_data |>
    dplyr::select(
      "row_id", "candidate_order", "candidate_id", "gene", "ptm_omic", "site_label", "compartment",
      "biology_note", "why_retain", "feature_ID",
      "ptm_site"
    ) |>
    dplyr::distinct(.data$row_id, .keep_all = TRUE) |>
    dplyr::arrange(.data$candidate_order, .data$feature_ID) |>
    dplyr::add_count(.data$candidate_id, name = "n_matched_candidate_features") |>
    dplyr::mutate(
      row_label_gene = .data$gene,
      row_label_site = .data$site_label,
      row_label_site = dplyr::if_else(
        .data$n_matched_candidate_features > 1 & !is.na(.data$ptm_site),
        paste0(.data$row_label_site, " (", .data$ptm_site, ")"),
        .data$row_label_site
      ),
      row_label = paste(.data$row_label_gene, .data$row_label_site)
    )

  # 6. Complete the sex/timepoint grid; clip display values only, retaining raw FC.
  col_order <- unlist(lapply(sexes, function(current_sex) paste(current_sex, timepoints, sep = "_")))
  col_meta <- make_sex_timepoint_col_meta(
    sexes = sexes,
    timepoints = timepoints,
    col_id_sep = "_",
    sex_display = "title"
  ) |>
    dplyr::filter(.data$col_id %in% col_order)

  plot_grid <- tidyr::expand_grid(
    row_id = row_meta$row_id,
    col_id = col_order
  ) |>
    dplyr::left_join(
      plot_data |> dplyr::select("row_id", "col_id", "logFC", "p_value"),
      by = c("row_id", "col_id")
    )

  mat_logfc_raw <- plot_grid |>
    dplyr::select("row_id", "col_id", "logFC") |>
    tidyr::pivot_wider(names_from = "col_id", values_from = "logFC") |>
    tibble::column_to_rownames("row_id") |>
    as.matrix()
  mat_p <- plot_grid |>
    dplyr::select("row_id", "col_id", "p_value") |>
    tidyr::pivot_wider(names_from = "col_id", values_from = "p_value") |>
    tibble::column_to_rownames("row_id") |>
    as.matrix()

  mat_logfc_raw <- mat_logfc_raw[row_meta$row_id, col_order, drop = FALSE]
  mat_logfc <- clip_matrix_values(mat_logfc_raw, color_limits)
  mat_p <- mat_p[row_meta$row_id, col_order, drop = FALSE]
  mat_stars <- make_star_matrix(mat_p, p_cutoff = p_cutoff)

  col_meta <- col_meta |>
    dplyr::arrange(match(.data$col_id, col_order))
  row_compartment <- factor(row_meta$compartment, levels = unique(row_meta$compartment))

  # 7. Use configured compartment colours and the shared sex/time annotations.
  if (is.null(compartment_colors)) {
    default_compartment_colors <- PARAM.CARDIAC_PTM_COMPARTMENT_COLORS
    missing_default_colors <- setdiff(levels(row_compartment), names(default_compartment_colors))
    if (length(missing_default_colors) > 0) {
      fallback_colors <- grDevices::hcl.colors(
        max(length(missing_default_colors), 3),
        palette = "Set 3"
      )[seq_along(missing_default_colors)]
      default_compartment_colors <- c(
        default_compartment_colors,
        stats::setNames(fallback_colors, missing_default_colors)
      )
    }
    compartment_colors <- default_compartment_colors[levels(row_compartment)]
  } else {
    missing_compartment_colors <- setdiff(levels(row_compartment), names(compartment_colors))
    if (length(missing_compartment_colors) > 0) {
      stop(
        "compartment_colors is missing colors for: ",
        paste(missing_compartment_colors, collapse = ", ")
      )
    }
    compartment_colors <- compartment_colors[levels(row_compartment)]
  }

  top_ann <- make_sex_timepoint_annotation(
    col_meta = col_meta,
    sex_colors = sex_colors,
    timepoint_colors = timepoint_colors,
    show_annotation_name = FALSE,
    show_legend = FALSE
  )

  row_ann <- ComplexHeatmap::rowAnnotation(
    Feature = ComplexHeatmap::anno_empty(
      border = FALSE,
      width = grid::unit(row_label_width_mm, "mm")
    ),
    Compartment = row_compartment,
    col = list(
      Compartment = compartment_colors
    ),
    show_annotation_name = FALSE,
    simple_anno_size = grid::unit(3, "mm"),
    annotation_legend_param = list(
      Compartment = list(
        title = "Compartment",
        title_gp = grid::gpar(fontsize = 8, fontface = "bold"),
        labels_gp = grid::gpar(fontsize = 7)
      )
    )
  )

  # 8. Add the original two-line gene/site labels after the heatmap is drawn.
  draw_feature_labels <- function() {
    n_rows <- nrow(row_meta)
    ComplexHeatmap::decorate_annotation("Feature", {
      for (row_i in seq_len(n_rows)) {
        grid::grid.text(
          row_meta$row_label_gene[[row_i]],
          x = grid::unit(0.98, "npc"),
          y = grid::unit(1 - (row_i - 0.62) / n_rows, "npc"),
          just = "right",
          gp = grid::gpar(fontsize = 8, fontface = "bold", col = "black")
        )
        grid::grid.text(
          row_meta$row_label_site[[row_i]],
          x = grid::unit(0.98, "npc"),
          y = grid::unit(1 - (row_i - 0.33) / n_rows, "npc"),
          just = "right",
          gp = grid::gpar(fontsize = 7.5, fontface = "italic", col = "black")
        )
      }
    })
  }

  # 9. Build the heatmap with the shared FC colour scale and significance stars.
  ht <- ComplexHeatmap::Heatmap(
    mat_logfc,
    name = "log2FC",
    col = make_logfc_color_fun(color_limits, color_palette),
    na_col = "grey95",
    left_annotation = row_ann,
    top_annotation = top_ann,
    column_split = col_meta$Sex,
    column_gap = grid::unit(4, "mm"),
    cluster_rows = FALSE,
    cluster_columns = FALSE,
    show_row_names = FALSE,
    show_column_names = TRUE,
    column_names_gp = grid::gpar(fontsize = 8),
    column_labels = rep(timepoints, length(sexes)),
    column_title = NULL,
    row_title = NULL,
    rect_gp = grid::gpar(col = "grey90", lwd = 0.4),
    heatmap_legend_param = list(
      title = "log2FC",
      at = color_limits,
      title_gp = grid::gpar(fontsize = 8, fontface = "bold"),
      labels_gp = grid::gpar(fontsize = 8)
    ),
    cell_fun = function(j, i, x, y, width, height, fill) {
      if (mat_stars[i, j] != "") {
        grid::grid.text(
          mat_stars[i, j],
          x,
          y - height * 0.08,
          just = "centre",
          gp = grid::gpar(fontsize = 10, fontface = "bold", col = "black")
        )
      }
    }
  )

  # 10. Export one heatmap and two QC tables through the shared device helper.
  output_file <- file.path(output_dir, paste0(plot_name, ".", output_format))
  matched_file <- file.path(output_dir, paste0(plot_name, "_matched_features.tsv"))
  statistics_file <- file.path(output_dir, paste0(plot_name, "_timewise_statistics.tsv"))

  save_complex_heatmap(
    ht,
    output_file = output_file,
    width = width,
    height = height,
    output_format = output_format,
    dpi = dpi,
    draw_args = list(
      heatmap_legend_side = "right",
      annotation_legend_side = "right",
      merge_legends = TRUE
    ),
    after_draw = function(...) draw_feature_labels()
  )

  utils::write.table(
    matched_features,
    file = matched_file,
    sep = "\t",
    row.names = FALSE,
    quote = FALSE
  )
  utils::write.table(
    plot_data |>
      dplyr::arrange(.data$candidate_order, .data$feature_ID, .data$sex, .data$comparison_group),
    file = statistics_file,
    sep = "\t",
    row.names = FALSE,
    quote = FALSE
  )

  list(
    heatmap = ht,
    matched_features = matched_features,
    plot_data = plot_data,
    row_metadata = row_meta,
    logfc_raw_matrix = mat_logfc_raw,
    logfc_matrix = mat_logfc,
    pvalue_matrix = mat_p,
    output_files = list(
      heatmap = output_file,
      matched_features = matched_file,
      timewise_statistics = statistics_file
    )
  )
}
