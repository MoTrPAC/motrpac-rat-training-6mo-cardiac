# Single Omics
# Reusable calculations and plotting; display selections are supplied by analysis callers.

#' Save a Plot Expression as PNG
#'
#' @description
#' Open a PNG device, evaluate the supplied drawing expression, and close the device even
#' if plotting fails.
#'
#' @param filename Full path of the PNG to create.
#' @param plot_expr Expression evaluated after opening the PNG device; it must draw its
#'   plot explicitly.
#' @param width Output width in inches.
#' @param height Output height in inches.
#' @param res PNG resolution in dots per inch.
#'
#' @return
#' The value returned by `plot_expr`; the PNG is written as a side effect.
#' @md
save_png <- function(filename, plot_expr, width = 12, height = 6, res = 600) {
  # Open the output device before evaluating the drawing expression.

  png(filename, units = "in", width = width, height = height, res = res)
  on.exit(dev.off(), add = TRUE)
  force(plot_expr)
}

#' Build the Single-Omics Summary Configuration
#'
#' @description
#' Collect omic labels, plotting order, palettes, and four significance-cutoff definitions
#' into a shared list for DE feature summaries.
#'
#' @param timepoints Character vector of training comparisons present in the `timewise`
#'   tables.
#' @param tp_levels Character vector of displayed timepoints; include Training to append
#'   the overall training contrasts.
#' @param sex_levels Character vector defining accepted sex labels and their factor order.
#' @param omic_renaming Named character vector mapping raw omic names to display labels.
#' @param omic_order Character vector defining the order of omic display labels.
#' @param omic_colors Named character vector mapping omic display labels to colors.
#' @param heatmap_max_red_color Color at the high end of the DE percentage heatmap scale.
#' @param male_color Color used for male observations.
#' @param female_color Color used for female observations.
#'
#' @return
#' A list with timepoint and sex levels, palettes, omic mappings, cutoff definitions,
#' cutoff ordering, and cutoff labels.
#' @md
make_singleomics_cfg <- function(
  timepoints,
  tp_levels      = timepoints,
  sex_levels     = c("Female","Male","Shared"),
  omic_renaming, omic_order, omic_colors,
  heatmap_max_red_color = "#8C1515",
  male_color   = "#1F78B4",
  female_color = "#E377C2"
) {
  # Package the display settings and four DE cutoff definitions for reuse.

  tp_palette <- c(
    `1w` = "#E5F5E0",
    `2w` = "#98BA9E",
    `4w` = "#4C7F5C",
    `8w` = "#00441B",
    Training = "#08519c"
  )
  missing_tp <- setdiff(tp_levels, names(tp_palette))
  if (length(missing_tp) > 0) {
    tp_palette <- c(
      tp_palette,
      setNames(colorRampPalette(c("#e5f5e0", "#00441b"))(length(missing_tp)), missing_tp)
    )
  }
  tp_colors <- tp_palette[tp_levels]

  list(
    timepoints = timepoints,
    tp_levels  = tp_levels,
    tp_colors  = tp_colors,
    sex_levels = sex_levels,
    omic_renaming = omic_renaming,
    omic_order    = omic_order,
    omic_colors   = omic_colors,
    heatmap_max_red_color = heatmap_max_red_color,
    sex_cols = c(Male = male_color, Female = female_color, Shared = "grey50"),
    cutoff_defs = tibble::tribble(
      ~cutoff_key,       ~tw_pcol,      ~tr_m_col,            ~tr_f_col,              ~thr,
      "Adj_p_value_0.05", "adj_p_value", "adj_p_value_male",   "adj_p_value_female",   0.05,
      "Adj_p_value_0.1",  "adj_p_value", "adj_p_value_male",   "adj_p_value_female",   0.10,
      "p_value_0.01",     "p_value",     "p_value_male",       "p_value_female",       0.01,
      "p_value_0.05",     "p_value",     "p_value_male",       "p_value_female",       0.05
    ),
    cutoff_levels = c("Adj_p_value_0.05","Adj_p_value_0.1","p_value_0.01","p_value_0.05"),
    cutoff_labels = c("adj p<0.05","adj p<0.1","p<0.01","p<0.05")
  )
}

#' Count Differential Features by Omic, Timepoint, and Sex
#'
#' @description
#' Select features passing one cutoff and count male, female, and shared responses.
#' Percentages use the total unique features in the omic timewise table as the denominator.
#'
#' @details
#' Male and female counts each include shared features. Shared is the intersection of the
#' two sex-specific feature sets. Overall training contrasts are appended only when
#' Training is in `cfg$tp_levels` and the omic has a training table.
#'
#' @param list_de_test Named list of differential-analysis results from
#'   `prepare_da_data()`, with a `timewise` table per omic and optional `training` tables.
#' @param cfg Configuration list returned by `make_singleomics_cfg()`.
#' @param cutoff_row One-row slice of `cfg$cutoff_defs` with `tw_pcol`, `tr_m_col`,
#'   `tr_f_col`, and `thr`.
#'
#' @return
#' A tibble with `Omic`, `Timepoint`, `Sex`, `Count`, and `Percent` columns.
#' @md
compute_de_feature_stats <- function(list_de_test, cfg, cutoff_row) {
  # Count unique passing features and their female-male intersections.

  timepoints <- cfg$timepoints
  include_training <- "Training" %in% cfg$tp_levels

  purrr::map_dfr(names(list_de_test), function(omic) {
    tw <- list_de_test[[omic]]$timewise

    # denominator: total unique features in timewise table
    nb_feat <- length(unique(tw$feature_ID))

    # ---- timewise ----
    # Exclude missing p-values before subsetting; NA rows otherwise inflate counts.
    tw_p <- tw[[cutoff_row$tw_pcol]]
    sig_tw <- tw[is.finite(tw_p) & tw_p <= cutoff_row$thr, , drop = FALSE]

    tp_rows <- purrr::map_dfr(timepoints, function(tp) {
      male   <- unique(sig_tw$feature_ID[sig_tw$sex == "male"   & sig_tw$comparison_group == tp])
      female <- unique(sig_tw$feature_ID[sig_tw$sex == "female" & sig_tw$comparison_group == tp])
      shared <- intersect(male, female)

      tibble(
        Omic      = omic,
        Timepoint = tp,
        Sex       = c("Male","Female","Shared"),
        Count     = c(length(male), length(female), length(shared)),
        Percent   = c(length(male), length(female), length(shared)) * 100 / nb_feat
      )
    })

    if (!include_training) {
      return(tp_rows)
    }

    tr <- list_de_test[[omic]]$training
    if (is.null(tr)) {
      return(tp_rows)
    }

    male_p <- tr[[cutoff_row$tr_m_col]]
    female_p <- tr[[cutoff_row$tr_f_col]]
    male_tr <- unique(tr$feature_ID[is.finite(male_p) & male_p <= cutoff_row$thr])
    female_tr <- unique(tr$feature_ID[is.finite(female_p) & female_p <= cutoff_row$thr])
    shared_tr <- intersect(male_tr, female_tr)

    bind_rows(
      tp_rows,
      tibble(
        Omic      = omic,
        Timepoint = "Training",
        Sex       = c("Male","Female","Shared"),
        Count     = c(length(male_tr), length(female_tr), length(shared_tr)),
        Percent   = c(length(male_tr), length(female_tr), length(shared_tr)) * 100 / nb_feat
      )
    )
  })
}

#' Draw and Save the DE Percentage and Count Heatmap
#'
#' @description
#' Draw two omic blocks with percentage-based fill and feature counts inside cells, using
#' the configured timepoint, sex, and omic order.
#'
#' @param stats_df DE feature summary with `Omic`, `Timepoint`, `Sex`, `Count`, and
#'   `Percent` columns.
#' @param cfg Configuration list returned by `make_singleomics_cfg()`.
#' @param out_png Full path to the output PNG file.
#' @param split_n Number of omics per heatmap block; the implementation draws two blocks.
#'
#' @return
#' Invisibly, a list of pheatmap objects named `p1` and `p2`; the combined PNG is also
#' saved.
#' @md
plot_de_heatmap_percent_with_counts <- function(stats_df, cfg, out_png, split_n = 4) {
  # Build aligned count/percentage matrices and draw two omic blocks.

  sex_order  <- cfg$sex_levels
  tp_levels  <- cfg$tp_levels
  omic_order <- cfg$omic_order

  prep <- stats_df %>%
    mutate(
      Omic      = recode(Omic, !!!cfg$omic_renaming),
      Timepoint = factor(Timepoint, levels = tp_levels),
      Sex       = factor(Sex, levels = sex_order),
      col_key   = paste(Omic, Timepoint, sep = "_")
    )

  col_order <- unlist(lapply(omic_order, \(o) paste0(o, "_", tp_levels)))

  to_mat <- function(df, value_col) {
    m <- df %>%
      dplyr::select(Sex, col_key, !!sym(value_col)) %>%
      pivot_wider(names_from = col_key, values_from = !!sym(value_col)) %>%
      column_to_rownames("Sex") %>%
      as.matrix()

    missing_cols <- setdiff(col_order, colnames(m))
    if (length(missing_cols)) {
      add <- matrix(NA_real_, nrow = nrow(m), ncol = length(missing_cols),
                    dimnames = list(rownames(m), missing_cols))
      m <- cbind(m, add)
    }
    m[sex_order, col_order, drop = FALSE]
  }

  counts_mat  <- to_mat(prep %>% transmute(Sex, col_key, Nb_features = Count),   "Nb_features")
  percent_mat <- to_mat(prep %>% transmute(Sex, col_key, Nb_features = Percent), "Nb_features")

  ann <- data.frame(
    Timepoint = sub(".*_(\\d+w|Training)$", "\\1", colnames(percent_mat)),
    Omic      = sub("^(.*?)_.*$", "\\1", colnames(percent_mat)),
    row.names = colnames(percent_mat)
  )
  ann_colors <- list(Timepoint = cfg$tp_colors, Omic = cfg$omic_colors)

  make_heatmap <- function(fill_mat, num_mat, ann_sub) {
    num_lab <- matrix(
      ifelse(is.na(num_mat), "", as.character(as.integer(round(num_mat, 0)))),
      nrow = nrow(num_mat), dimnames = dimnames(num_mat)
    )

    pheatmap::pheatmap(
      fill_mat,
      color             = colorRampPalette(c("white", cfg$heatmap_max_red_color))(100),
      cluster_rows      = FALSE,
      cluster_cols      = FALSE,
      annotation_col    = ann_sub,
      annotation_colors = ann_colors,
      display_numbers   = num_lab,
      number_color      = "black",
      na_col            = "grey90",
      border_color      = "grey70",
      cellwidth         = 28,
      cellheight        = 25,
      legend_breaks     = c(0,1,2,5,10,15),
      angle_col         = 45,
      fontsize          = 10,
      fontsize_number   = 8,
      show_colnames     = FALSE
    )
  }

  # split columns into 2 rows
  blocks <- split(omic_order, ceiling(seq_along(omic_order) / split_n))
  cols1 <- intersect(unlist(lapply(blocks[[1]], \(o) paste0(o, "_", tp_levels))), colnames(percent_mat))
  cols2 <- intersect(unlist(lapply(blocks[[2]], \(o) paste0(o, "_", tp_levels))), colnames(percent_mat))

  p1 <- make_heatmap(percent_mat[, cols1, drop = FALSE], counts_mat[, cols1, drop = FALSE], ann[cols1, , drop = FALSE])
  p2 <- make_heatmap(percent_mat[, cols2, drop = FALSE], counts_mat[, cols2, drop = FALSE], ann[cols2, , drop = FALSE])

  safe_mkdir(dirname(out_png))
  save_png(out_png, gridExtra::grid.arrange(p1[[4]], p2[[4]], ncol = 1), width = 12, height = 6)
  invisible(list(p1 = p1, p2 = p2))
}

#' Plot Grouped Cutoff-Relaxing Feature Summaries
#'
#' @description
#' Builds the supplementary sensitivity plots used to assess how feature-level
#' sex differences change when the DE threshold is relaxed. Individual omics are
#' collapsed into five molecular classes: transcriptomic, epigenetic
#' (methylation + chromatin accessibility), proteomic, PTM (acetylation +
#' phosphorylation + ubiquitination), and metabolomic. The first plot shows
#' feature counts for male, female, and shared responses across thresholds and
#' timepoints. The second plot shows female-male Jaccard overlap,
#' \code{|M intersect F| / |M union F|}, using the same grouped counts.
#'
#' @param list_de_test Nested DA result list returned by \code{prepare_da_data()}.
#' @param cfg Single-omics plotting configuration from \code{make_singleomics_cfg()}.
#' @param out_dir Directory where the PNG files are written.
#' @param counts_png Filename for the grouped feature-count trend plot.
#' @param jaccard_png Filename for the Jaccard overlap heatmap.
#' @param counts_width Numeric width, in inches, for the trend plot.
#' @param counts_height Numeric height, in inches, for the trend plot.
#' @param jaccard_width Numeric width, in inches, for the overlap heatmap.
#' @param jaccard_height Numeric height, in inches, for the overlap heatmap.
#' @param png_res Numeric PNG resolution.
#'
#' @return Invisibly returns a list containing the grouped count data, Jaccard
#'   data, ggplot objects, and saved PNG paths.
plot_cutoff_relaxing_grouped_summary <- function(
  list_de_test, cfg, out_dir,
  counts_png = "Cutoff_relaxing_nb_features.png",
  jaccard_png = "Cutoff_relaxing_jaccard_overlap.png",
  counts_width = 12,
  counts_height = 8.8,
  jaccard_width = 13,
  jaccard_height = 4.8,
  png_res = 600
) {
  safe_mkdir(out_dir)

  cutoff_display <- c(
    "Adj_p_value_0.05" = "FDR <= 0.05",
    "Adj_p_value_0.1"  = "FDR <= 0.10",
    "p_value_0.01"     = "P <= 0.01",
    "p_value_0.05"     = "P <= 0.05"
  )
  cutoff_display_levels <- unname(cutoff_display[cfg$cutoff_levels])

  # Count significant features for each omic, timepoint, sex group, and cutoff.
  all_stats <- purrr::map_dfr(seq_len(nrow(cfg$cutoff_defs)), function(i) {
    row <- cfg$cutoff_defs[i, ]
    compute_de_feature_stats(list_de_test, cfg, row) %>%
      transmute(
        Omic, Timepoint, Sex,
        Cutoff = row$cutoff_key,
        Nb_features = Count
      )
  }) %>%
    mutate(
      OmicPretty = recode(.data$Omic, !!!cfg$omic_renaming),
      OmicPretty = factor(
        .data$OmicPretty,
        levels = c(cfg$omic_order, setdiff(sort(unique(as.character(.data$OmicPretty))), cfg$omic_order))
      ),
      Cutoff = factor(.data$Cutoff, levels = cfg$cutoff_levels),
      CutoffDisplay = factor(cutoff_display[as.character(.data$Cutoff)], levels = cutoff_display_levels),
      Timepoint = factor(.data$Timepoint, levels = cfg$tp_levels),
      Sex = factor(.data$Sex, levels = c("Male", "Female", "Shared"))
    )

  sex_cols <- cfg$sex_cols[c("Male", "Female", "Shared")]

  make_omic_group <- function(omic_pretty) {
    dplyr::case_when(
      omic_pretty == "Transcripts" ~ "Transcriptomic",
      omic_pretty %in% c("Methylation sites", "Chromatin peaks") ~ "Epigenetic",
      omic_pretty == "Proteins" ~ "Proteomic",
      omic_pretty %in% c("Acetylation sites", "Phosphosites", "Ubiquitination sites") ~ "PTM",
      omic_pretty == "Metabolites" ~ "Metabolomic",
      TRUE ~ as.character(omic_pretty)
    )
  }
  omic_group_levels <- c("Transcriptomic", "Epigenetic", "Proteomic", "PTM", "Metabolomic")

  # Collapse related omics into the five molecular classes used in the figure.
  grouped_counts <- all_stats %>%
    mutate(
      OmicGroup = factor(make_omic_group(as.character(.data$OmicPretty)), levels = omic_group_levels)
    ) %>%
    group_by(.data$OmicGroup, .data$Timepoint, .data$CutoffDisplay, .data$Sex) %>%
    summarise(Nb_features = sum(.data$Nb_features, na.rm = TRUE), .groups = "drop") %>%
    filter(!is.na(.data$OmicGroup)) %>%
    mutate(
      OmicGroup = factor(.data$OmicGroup, levels = omic_group_levels),
      CutoffDisplay = factor(.data$CutoffDisplay, levels = cutoff_display_levels)
    )

  # Panel A: actual count trends, with free y-scales to keep strict cutoffs readable.
  p_counts <- ggplot2::ggplot(
    grouped_counts,
    ggplot2::aes(x = Timepoint, y = Nb_features, color = Sex, group = Sex)
  ) +
    ggplot2::geom_line(linewidth = 0.9) +
    ggplot2::geom_point(size = 2.2) +
    ggplot2::facet_wrap(
      ~ OmicGroup + CutoffDisplay,
      ncol = length(cutoff_display_levels),
      scales = "free_y",
      labeller = ggplot2::labeller(.multi_line = TRUE)
    ) +
    ggplot2::scale_color_manual(values = sex_cols, drop = FALSE) +
    ggplot2::scale_y_continuous(labels = scales::label_number()) +
    ggplot2::labs(
      x = NULL,
      y = "# DE features",
      title = "DE feature counts across relaxed statistical thresholds"
    ) +
    ggplot2::theme_minimal(base_size = 12) +
    ggplot2::theme(
      strip.text = ggplot2::element_text(face = "bold"),
      panel.grid.minor = ggplot2::element_blank(),
      axis.text.x = ggplot2::element_text(angle = 35, hjust = 1),
      plot.title = ggplot2::element_text(face = "bold"),
      legend.position = "right"
    )

  # Panel B: shared features normalized by the female-male union.
  jaccard_df <- grouped_counts %>%
    tidyr::pivot_wider(
      names_from = "Sex",
      values_from = "Nb_features",
      values_fill = 0
    ) %>%
    mutate(
      Union = .data$Male + .data$Female - .data$Shared,
      Jaccard = dplyr::if_else(.data$Union > 0, .data$Shared / .data$Union, NA_real_),
      OmicGroupPlot = factor(as.character(.data$OmicGroup), levels = rev(omic_group_levels)),
      CutoffIndex = as.integer(.data$CutoffDisplay),
      TimepointIndex = as.integer(.data$Timepoint),
      PlotX = (.data$CutoffIndex - 1) * (length(cfg$tp_levels) + 0.75) + .data$TimepointIndex,
      JaccardLabel = dplyr::case_when(
        !is.finite(.data$Jaccard) | .data$Jaccard == 0 ~ "",
        .data$Jaccard < 0.005 ~ "<1%",
        TRUE ~ scales::percent(.data$Jaccard, accuracy = 1)
      )
    )
  finite_jaccard <- jaccard_df$Jaccard[is.finite(jaccard_df$Jaccard)]
  jaccard_scale_max <- if (length(finite_jaccard) > 0) {
    max(0.10, ceiling(max(finite_jaccard) * 20) / 20)
  } else {
    0.10
  }
  n_timepoints <- length(cfg$tp_levels)
  n_groups <- length(omic_group_levels)
  cutoff_index <- seq_along(cutoff_display_levels)
  cutoff_blocks <- tibble::tibble(
    CutoffDisplay = factor(cutoff_display_levels, levels = cutoff_display_levels),
    CutoffIndex = cutoff_index,
    xmin = (cutoff_index - 1) * (n_timepoints + 0.75) + 0.5,
    xmax = (cutoff_index - 1) * (n_timepoints + 0.75) + n_timepoints + 0.5
  ) %>%
    mutate(
      xmid = (.data$xmin + .data$xmax) / 2
    )
  row_rules <- tidyr::crossing(
    cutoff_blocks %>% dplyr::select("xmin", "xmax"),
    y = seq(1.5, n_groups - 0.5, by = 1)
  )

  p_jaccard <- ggplot2::ggplot(
    jaccard_df,
    ggplot2::aes(x = .data$PlotX, y = .data$OmicGroupPlot, fill = .data$Jaccard)
  ) +
    ggplot2::geom_tile(width = 0.94, height = 0.88, color = "white", linewidth = 0.55) +
    ggplot2::geom_segment(
      data = row_rules,
      ggplot2::aes(x = .data$xmin, xend = .data$xmax, y = .data$y, yend = .data$y),
      inherit.aes = FALSE,
      color = "grey82",
      linewidth = 0.35
    ) +
    ggplot2::geom_rect(
      data = cutoff_blocks,
      ggplot2::aes(xmin = .data$xmin, xmax = .data$xmax, ymin = 0.5, ymax = n_groups + 0.5),
      inherit.aes = FALSE,
      fill = NA,
      color = "grey35",
      linewidth = 0.45
    ) +
    ggplot2::geom_text(
      data = cutoff_blocks,
      ggplot2::aes(x = .data$xmid, y = n_groups + 0.78, label = .data$CutoffDisplay),
      inherit.aes = FALSE,
      fontface = "bold",
      size = 5
    ) +
    ggplot2::geom_text(
      ggplot2::aes(label = .data$JaccardLabel),
      color = "grey18",
      size = 3.4,
      fontface = "bold"
    ) +
    ggplot2::scale_x_continuous(
      breaks = sort(unique(jaccard_df$PlotX)),
      labels = rep(cfg$tp_levels, times = length(cutoff_display_levels)),
      expand = ggplot2::expansion(add = c(0.25, 0.25))
    ) +
    ggplot2::scale_y_discrete(expand = ggplot2::expansion(add = c(0.08, 0.72))) +
    ggplot2::scale_fill_gradientn(
      colors = c("#fbf7f4", "#efcec5", "#d88b7f", cfg$heatmap_max_red_color),
      limits = c(0, jaccard_scale_max),
      breaks = seq(0, jaccard_scale_max, length.out = 6),
      labels = scales::label_percent(accuracy = 1),
      na.value = "#f2f2f2",
      name = "Jaccard\noverlap"
    ) +
    ggplot2::labs(
      x = "Timepoint",
      y = NULL,
      title = "Female-male overlap across relaxed statistical thresholds"
    ) +
    ggplot2::coord_cartesian(clip = "off") +
    ggplot2::guides(
      fill = ggplot2::guide_colorbar(
        barheight = grid::unit(3.2, "cm"),
        barwidth = grid::unit(0.45, "cm"),
        ticks.colour = "white",
        frame.colour = "grey45"
      )
    ) +
    ggplot2::theme_minimal(base_size = 15) +
    ggplot2::theme(
      panel.grid = ggplot2::element_blank(),
      axis.text.x = ggplot2::element_text(angle = 35, hjust = 1, size = 13, color = "grey25"),
      axis.text.y = ggplot2::element_text(face = "bold", size = 14),
      axis.title.x = ggplot2::element_text(margin = ggplot2::margin(t = 8), size = 16),
      plot.title = ggplot2::element_text(face = "bold", size = 18, margin = ggplot2::margin(b = 18)),
      legend.position = "right",
      legend.title = ggplot2::element_text(face = "bold", size = 14),
      legend.text = ggplot2::element_text(size = 12),
      plot.margin = ggplot2::margin(t = 18, r = 18, b = 8, l = 8)
    )

  counts_path <- file.path(out_dir, counts_png)
  jaccard_path <- file.path(out_dir, jaccard_png)
  ggplot2::ggsave(counts_path, p_counts, width = counts_width, height = counts_height, dpi = png_res)
  ggplot2::ggsave(jaccard_path, p_jaccard, width = jaccard_width, height = jaccard_height, dpi = png_res)

  invisible(list(
    grouped_counts = grouped_counts,
    jaccard = jaccard_df,
    plot_counts = p_counts,
    plot_jaccard = p_jaccard,
    counts_file = counts_path,
    jaccard_file = jaccard_path
  ))
}

#' Summarize Matched Female-Male Training Effects
#'
#' @description Match measurements within each timepoint and select the union
#' with nominal `p_value <= p_cutoff` in either sex. Calculate Spearman logFC
#' correlation, sign agreement, the ratio of median absolute effects, and the
#' median paired standard-error ratio on that same selected feature set.
#' @details Uses exported unshrunken effects. Matching includes dataset, assay
#' and site when available, preserving distinct metabolite measurements.
#' Effects must be finite in both sexes; SE ratios additionally require finite,
#' positive SEs in both sexes. Duplicate keys raise an error. Correlation is
#' undefined for fewer than three pairs or constant effects; effect ratios are
#' undefined for a zero male median. Sign agreement compares `sign()` exactly.
#' These descriptive summaries are conditional on significance selection and
#' do not test a sex interaction. SEs describe model precision, not biological
#' heterogeneity; some source models share residual variance across timepoints.
#' @param list_de_test Named nested DA list with timewise tables containing
#'   feature_ID, sex, comparison_group, logFC, logFC_se and p_value.
#' @param cfg Configuration returned by `make_singleomics_cfg()`.
#' @param p_cutoff Nominal P-value threshold in either sex. Default is 0.01.
#' @param exclude_omics Raw assay names to exclude; defaults omit RRBS and ATAC.
#' @return Named list of aligned omic-by-timepoint matrices: correlation,
#'   sign_agreement (percent), effect_ratio, se_ratio, n_features and n_se_pairs.
#'   No files are written.
#' @md
summarize_logfc_sex_comparison <- function(
  list_de_test, cfg, p_cutoff = 0.01, exclude_omics = c("RRBS", "ATAC_seq")
) {
  if (length(p_cutoff) != 1L || !is.finite(p_cutoff) || p_cutoff <= 0 || p_cutoff > 1) {
    stop("p_cutoff must be a single value in (0, 1].", call. = FALSE)
  }
  omics <- setdiff(names(list_de_test), exclude_omics)
  display_names <- unname(cfg$omic_renaming[omics])
  if (!length(omics) || anyNA(display_names) || anyDuplicated(display_names)) {
    stop("Each included omic needs a unique configured display name.", call. = FALSE)
  }
  row_order <- c(intersect(cfg$omic_order, display_names), setdiff(display_names, cfg$omic_order))
  required <- c("feature_ID", "sex", "comparison_group", "logFC", "logFC_se", "p_value")
  cells <- lapply(seq_along(omics), function(i) {
    tw <- list_de_test[[omics[i]]]$timewise
    if (is.null(tw) || !all(required %in% names(tw))) {
      stop("Missing required timewise columns for ", omics[i], ".", call. = FALSE)
    }
    keys <- c("feature_ID", "comparison_group", intersect(c("dataset", "assay", "site"), names(tw)))
    tw <- as.data.frame(tw)[, unique(c(required, keys)), drop = FALSE]
    tw <- tw[!is.na(tw$feature_ID) & tw$sex %in% c("female", "male") &
               tw$comparison_group %in% cfg$timepoints & is.finite(tw$logFC), , drop = FALSE]
    if (anyDuplicated(tw[c(keys, "sex")])) {
      stop("Duplicate measurement keys within sex/timepoint for ", omics[i], ".", call. = FALSE)
    }
    columns <- c(keys, "logFC", "logFC_se", "p_value")
    paired <- dplyr::inner_join(
      tw[tw$sex == "female", columns, drop = FALSE],
      tw[tw$sex == "male", columns, drop = FALSE],
      by = keys, suffix = c("_female", "_male")
    )
    selected <- (is.finite(paired$p_value_female) & paired$p_value_female <= p_cutoff) |
                (is.finite(paired$p_value_male) & paired$p_value_male <= p_cutoff)
    paired <- paired[selected, , drop = FALSE]
    do.call(rbind, lapply(cfg$timepoints, function(tp) {
      d <- paired[paired$comparison_group == tp, , drop = FALSE]
      n <- nrow(d)
      correlation <- if (n >= 3L && stats::sd(d$logFC_female) > 0 && stats::sd(d$logFC_male) > 0)
        stats::cor(d$logFC_female, d$logFC_male, method = "spearman") else NA_real_
      male_magnitude <- if (n) stats::median(abs(d$logFC_male)) else NA_real_
      effect_ratio <- if (is.finite(male_magnitude) && male_magnitude > 0)
        stats::median(abs(d$logFC_female)) / male_magnitude else NA_real_
      valid_se <- is.finite(d$logFC_se_female) & d$logFC_se_female > 0 &
                  is.finite(d$logFC_se_male) & d$logFC_se_male > 0
      se_ratios <- d$logFC_se_female[valid_se] / d$logFC_se_male[valid_se]
      se_ratios <- se_ratios[is.finite(se_ratios)]
      data.frame(Omic = display_names[i], Timepoint = tp,
        correlation = correlation,
        sign_agreement = if (n) 100 * mean(sign(d$logFC_female) == sign(d$logFC_male)) else NA_real_,
        effect_ratio = effect_ratio,
        se_ratio = if (length(se_ratios)) stats::median(se_ratios) else NA_real_,
        n_features = n, n_se_pairs = length(se_ratios))
    }))
  })
  cells <- do.call(rbind, cells)
  metrics <- c("correlation", "sign_agreement", "effect_ratio", "se_ratio", "n_features", "n_se_pairs")
  stats::setNames(lapply(metrics, function(metric) {
    m <- matrix(NA_real_, length(row_order), length(cfg$timepoints),
                dimnames = list(row_order, cfg$timepoints))
    m[cbind(match(cells$Omic, row_order), match(cells$Timepoint, cfg$timepoints))] <- cells[[metric]]
    m
  }), metrics)
}

#' Draw a Compact Omic-by-Timepoint Metric Heatmap
#'
#' @description Use shared ComplexHeatmap annotations and export settings, with
#' cells fixed at 14 mm wide and 6 mm high to avoid excess empty space.
#' @param values Named numeric matrix of displayed omics by timepoint.
#' @param cfg Configuration returned by `make_singleomics_cfg()`.
#' @param out_png Path to the final PNG.
#' @param title,legend_title Plot and color-legend titles.
#' @param color_limits Three increasing breakpoints; the middle maps to white.
#' @param legend_at Numeric legend breaks.
#' @param legend_labels Labels for the breaks, or NULL for numeric labels.
#' @param cell_labels Aligned character matrix, or NULL for two-decimal values.
#' @param label_note Optional short explanation below the heatmap.
#' @param width,height PNG dimensions in inches; defaults are 5.8 and 2.6.
#' @param png_res PNG resolution in dpi; default is 600.
#' @return Invisibly, the ComplexHeatmap object, drawn and saved to out_png.
#' @md
plot_omic_timepoint_metric_heatmap <- function(
  values, cfg, out_png, title, legend_title,
  color_limits = c(-1, 0, 1), legend_at = seq(-1, 1, .5), legend_labels = NULL,
  cell_labels = NULL, label_note = NULL, width = 5.8, height = 2.6, png_res = 600
) {
  if (!is.matrix(values) || !is.numeric(values) || is.null(rownames(values)) ||
      is.null(colnames(values)) || anyDuplicated(rownames(values)) ||
      !all(cfg$timepoints %in% colnames(values))) {
    stop("values must be a named numeric matrix with unique omics and configured timepoints.", call. = FALSE)
  }
  if (length(color_limits) != 3L || any(!is.finite(color_limits)) || any(diff(color_limits) <= 0)) {
    stop("color_limits must contain three increasing finite breakpoints.", call. = FALSE)
  }
  row_order <- c(intersect(cfg$omic_order, rownames(values)), setdiff(rownames(values), cfg$omic_order))
  if (anyNA(cfg$omic_colors[row_order]) || anyNA(cfg$tp_colors[cfg$timepoints])) {
    stop("Every displayed omic and timepoint needs a configured color.", call. = FALSE)
  }
  if (is.null(cell_labels)) {
    cell_labels <- matrix(ifelse(is.finite(values), sprintf("%.2f", values), "NA"),
                           nrow(values), ncol(values), dimnames = dimnames(values))
  }
  if (!identical(dimnames(cell_labels), dimnames(values))) {
    stop("cell_labels must have the same dimensions and names as values.", call. = FALSE)
  }
  values <- values[row_order, cfg$timepoints, drop = FALSE]
  cell_labels <- cell_labels[row_order, cfg$timepoints, drop = FALSE]
  row_annotation <- ComplexHeatmap::rowAnnotation(
    Omic = factor(row_order, levels = row_order), col = list(Omic = cfg$omic_colors[row_order]),
    show_annotation_name = FALSE, show_legend = FALSE, simple_anno_size = grid::unit(2, "mm")
  )
  top_annotation <- ComplexHeatmap::HeatmapAnnotation(
    Timepoint = factor(cfg$timepoints, levels = cfg$timepoints),
    col = list(Timepoint = cfg$tp_colors[cfg$timepoints]),
    show_annotation_name = FALSE, show_legend = FALSE, simple_anno_size = grid::unit(2, "mm")
  )
  legend <- list(title = legend_title, at = legend_at, legend_height = grid::unit(28, "mm"),
    title_gp = grid::gpar(fontsize = 9, fontface = "bold"), labels_gp = grid::gpar(fontsize = 8))
  if (!is.null(legend_labels)) legend$labels <- legend_labels
  heatmap <- ComplexHeatmap::Heatmap(
    values, name = "sex_comparison_metric", col = make_logfc_color_fun(color_limits), na_col = "grey95",
    width = grid::unit(14 * ncol(values), "mm"), height = grid::unit(6 * nrow(values), "mm"),
    left_annotation = row_annotation, top_annotation = top_annotation,
    cluster_rows = FALSE, cluster_columns = FALSE,
    row_names_side = "left", row_names_gp = grid::gpar(fontsize = 9),
    row_names_max_width = grid::unit(45, "mm"),
    column_names_side = "top", column_names_rot = 0,
    column_names_gp = grid::gpar(fontsize = 9, fontface = "bold"),
    column_title = title, column_title_gp = grid::gpar(fontsize = 10, fontface = "bold"),
    rect_gp = grid::gpar(col = "grey90", lwd = .5), border = TRUE,
    heatmap_legend_param = legend,
    cell_fun = function(j, i, x, y, w, h, fill) {
      rgb <- grDevices::col2rgb(fill) / 255
      luminance <- sum(c(.2126, .7152, .0722) * rgb[, 1])
      grid::grid.text(cell_labels[i, j], x, y,
        gp = grid::gpar(fontsize = 9, fontface = "bold", col = if (luminance < .5) "white" else "black"))
    }
  )
  draw_args <- list(heatmap_legend_side = "right", annotation_legend_side = "right",
    padding = grid::unit(c(if (is.null(label_note)) 3 else 8, 3, 3, 3), "mm"))
  add_label_note <- if (is.null(label_note)) NULL else function(...) {
    grid::grid.text(label_note, x = grid::unit(.5, "npc"), y = grid::unit(2.5, "mm"),
                    gp = grid::gpar(fontsize = 8, col = "grey30"))
  }
  save_complex_heatmap(heatmap, out_png, width = width, height = height, dpi = png_res,
                       output_format = "png", draw_args = draw_args, after_draw = add_label_note)
  do.call(ComplexHeatmap::draw, c(list(heatmap), draw_args))
  if (is.function(add_label_note)) add_label_note()
  invisible(heatmap)
}

#' Plot Female-Male Correlation, Effect Magnitude and Precision Heatmaps
#'
#' @description Summarize the same selected feature pairs once, then save three
#' compact heatmaps. Correlation colors show Spearman rho and labels show sign
#' agreement (%). The other panels show female/male ratios as colors and labels.
#' @details Epigenetic assays are excluded by default. Ratio colors are centered
#' at one and saturate below 0.5 or above 1.5, as indicated on their legends;
#' cell labels retain the actual values. Only the three final PNGs are exported.
#' @param list_de_test,cfg Inputs to `summarize_logfc_sex_comparison()`.
#' @param correlation_out_png,effect_out_png,se_out_png Final PNG paths.
#' @param p_cutoff Nominal P-value threshold in either sex; default is 0.01.
#' @param exclude_omics Raw assay names to exclude; defaults omit RRBS and ATAC.
#' @param width,height PNG dimensions in inches; defaults are 5.8 and 2.6.
#' @param png_res PNG resolution in dpi; default is 600.
#' @return Invisibly, the metric/count matrices from the summarizer. Each
#'   heatmap is also drawn in the current graphics device.
#' @md
plot_logfc_sex_comparison_heatmaps <- function(
  list_de_test, cfg, correlation_out_png, effect_out_png, se_out_png,
  p_cutoff = 0.01, exclude_omics = c("RRBS", "ATAC_seq"),
  width = 5.8, height = 2.6, png_res = 600
) {
  metrics <- summarize_logfc_sex_comparison(list_de_test, cfg, p_cutoff, exclude_omics)
  selection_label <- sprintf("Raw P ≤ %s in either sex", format(p_cutoff))
  agreement <- metrics$sign_agreement
  agreement_labels <- matrix(ifelse(is.finite(agreement), sprintf("%.1f%%", agreement), "NA"),
                             nrow(agreement), ncol(agreement), dimnames = dimnames(agreement))
  plot_omic_timepoint_metric_heatmap(
    metrics$correlation, cfg, correlation_out_png,
    title = "Female–male log₂FC correlation", legend_title = "Spearman ρ",
    cell_labels = agreement_labels,
    label_note = paste0(selection_label, "; labels: same-sign features (%)"),
    width = width, height = height, png_res = png_res
  )
  ratio_limits <- c(.5, 1, 1.5)
  ratio_breaks <- seq(.5, 1.5, .25)
  ratio_labels <- c("≤0.5", "0.75", "1", "1.25", "≥1.5")
  plot_omic_timepoint_metric_heatmap(
    metrics$effect_ratio, cfg, effect_out_png,
    title = "Median absolute log₂FC ratio", legend_title = "Female / male",
    color_limits = ratio_limits, legend_at = ratio_breaks, legend_labels = ratio_labels,
    label_note = paste0(selection_label, "; 1 = equal effect magnitudes"),
    width = width, height = height, png_res = png_res
  )
  plot_omic_timepoint_metric_heatmap(
    metrics$se_ratio, cfg, se_out_png,
    title = "Median paired SE ratio", legend_title = "Female / male",
    color_limits = ratio_limits, legend_at = ratio_breaks, legend_labels = ratio_labels,
    label_note = paste0(selection_label, "; above 1 = larger female SEs"),
    width = width, height = height, png_res = png_res
  )
  invisible(metrics)
}

#' Assemble Physiological Covariables
#'
#' @description
#' Load VO2MAX, NMR, and ANALYTES from MotrpacRatTrainingPhysiologyData, retain the
#' selected age group, and combine pre/post VO2max and body composition with post-training
#' circulating analytes.
#'
#' @param age_keep Age label to retain from the MoTrPAC physiology datasets (6M by
#'   default).
#' @param timepoint_levels Character vector defining accepted timepoint labels and their
#'   factor order.
#' @param sex_levels Character vector defining accepted sex labels and their factor order.
#'
#' @return
#' A long tibble with `pid`, `sex`, `timepoint`, `stage`, `metric`, and `value` columns;
#' sex, timepoint, and stage are factors.
#' @md
build_phys_covariables <- function(
  age_keep = "6M",
  timepoint_levels = c("SED","1W","2W","4W","8W"),
  sex_levels = c("Male","Female")
) {
  # Reshape the three physiology datasets into one long pre/post table.

  data("VO2MAX",   package = "MotrpacRatTrainingPhysiologyData")
  data("NMR",      package = "MotrpacRatTrainingPhysiologyData")
  data("ANALYTES", package = "MotrpacRatTrainingPhysiologyData")

  # --- VO2 max (pre/post) ---
  vo2 <- VO2MAX %>%
    filter(age == age_keep) %>%
    dplyr::select(pid, sex, timepoint = group, pre_vo2max_ml_kg_min, post_vo2max_ml_kg_min) %>%
    pivot_longer(c(pre_vo2max_ml_kg_min, post_vo2max_ml_kg_min),
                 names_to = "stage", values_to = "value", values_drop_na = TRUE) %>%
    mutate(
      stage = ifelse(grepl("^pre", stage), "pre", "post"),
      metric = "VO2max"
    ) %>%
    dplyr::select(pid, sex, timepoint, stage, metric, value)

  # --- body mass (pre/post) ---
  mass <- NMR %>%
    filter(age == age_keep) %>%
    dplyr::select(pid, sex, timepoint = group, pre_body_mass, post_body_mass) %>%
    pivot_longer(c(pre_body_mass, post_body_mass),
                 names_to = "stage", values_to = "value", values_drop_na = TRUE) %>%
    mutate(
      stage = ifelse(grepl("^pre", stage), "pre", "post"),
      metric = "Body_mass"
    ) %>%
    dplyr::select(pid, sex, timepoint, stage, metric, value)

  # --- fat % (pre/post) ---
  fatpct <- NMR %>%
    filter(age == age_keep) %>%
    dplyr::select(pid, sex, timepoint = group, pre_fat_pct, post_fat_pct) %>%
    pivot_longer(c(pre_fat_pct, post_fat_pct),
                 names_to = "stage", values_to = "value", values_drop_na = TRUE) %>%
    mutate(
      stage = ifelse(grepl("^pre", stage), "pre", "post"),
      metric = "%fat"
    ) %>%
    dplyr::select(pid, sex, timepoint, stage, metric, value)

  # --- analytes (post only) ---
  an_long <- ANALYTES %>%
    filter(age == age_keep, group %in% timepoint_levels) %>%
    transmute(
      pid,
      sex,
      timepoint = group,
      stage = "post",
      insulin, nefa, ketones, corticosterone, glucose, leptin, lactate
    ) %>%
    pivot_longer(cols = c(insulin, nefa, ketones, corticosterone, glucose, leptin, lactate),
                 names_to = "metric", values_to = "value") %>%
    mutate(
      metric = recode(metric,
                      insulin = "Insulin",
                      nefa = "NEFA",
                      ketones = "Ketones",
                      corticosterone = "Corticosterone",
                      glucose = "Glucose",
                      leptin = "Leptin",
                      lactate = "Lactate")
    ) %>%
    dplyr::select(pid, sex, timepoint, stage, metric, value)

  phys_covariables <- bind_rows(vo2, mass, fatpct, an_long) %>%
    filter(!is.na(value)) %>%
    mutate(
      sex       = factor(sex, levels = sex_levels),
      timepoint = factor(timepoint, levels = timepoint_levels),
      stage     = factor(stage, levels = c("pre","post"))
    ) %>%
    arrange(metric, timepoint, sex, pid)

  phys_covariables
}

#' Build Covariable Significance Legend
#'
#' @description
#' Builds the compact visual legend used below covariable boxplots.
#'
#' @param sex_cols Named character vector with one color per sex.
#' @param p_cutoff Numeric significance threshold shown in the legend labels.
#' @param use_fdr Logical. If TRUE, label the threshold as FDR; otherwise label it as p-value.
#' @param base_size Numeric base text size used to scale legend text.
#'
#' @return A ggplot object containing the visual significance legend.
build_covariable_significance_legend <- function(
  sex_cols,
  p_cutoff = 0.05,
  use_fdr = TRUE,
  base_size = 10
) {

  threshold_label <- paste0(if (isTRUE(use_fdr)) "FDR" else "p", " <= ", p_cutoff)

  ggplot() +
    annotate(
      "segment",
      x = c(0.02, 0.21),
      xend = c(0.075, 0.265),
      y = 0.86,
      yend = 0.86,
      color = unname(sex_cols[c("Male", "Female")]),
      linewidth = 1.2
    ) +
    annotate(
      "point",
      x = c(0.0475, 0.2375),
      y = 0.86,
      fill = unname(sex_cols[c("Male", "Female")]),
      color = "black",
      shape = 21,
      size = 2.2,
      stroke = 0.35
    ) +
    annotate(
      "text",
      x = c(0.09, 0.28),
      y = 0.86,
      label = c("Male", "Female"),
      hjust = 0,
      vjust = 0.5,
      size = base_size * 0.22
    ) +
    annotate(
      "rect",
      xmin = c(0.02, 0.055),
      xmax = c(0.045, 0.08),
      ymin = 0.54,
      ymax = 0.70,
      fill = unname(sex_cols[c("Male", "Female")]),
      color = unname(sex_cols[c("Male", "Female")]),
      linewidth = 0.35
    ) +
    annotate(
      "text",
      x = 0.095,
      y = 0.62,
      label = paste0("filled: ", threshold_label, " vs same-sex SED"),
      hjust = 0,
      vjust = 0.5,
      size = base_size * 0.22
    ) +
    annotate(
      "rect",
      xmin = c(0.02, 0.055),
      xmax = c(0.045, 0.08),
      ymin = 0.29,
      ymax = 0.45,
      fill = "white",
      color = unname(sex_cols[c("Male", "Female")]),
      linewidth = 0.35
    ) +
    annotate(
      "text",
      x = 0.095,
      y = 0.37,
      label = "open: not significant vs same-sex SED",
      hjust = 0,
      vjust = 0.5,
      size = base_size * 0.22
    ) +
    annotate("text", x = 0.0525, y = 0.13, label = "*", size = base_size * 0.34, vjust = 0.5) +
    annotate(
      "text",
      x = 0.095,
      y = 0.13,
      label = paste0("male vs female: ", threshold_label),
      hjust = 0,
      vjust = 0.5,
      size = base_size * 0.22
    ) +
    coord_cartesian(xlim = c(0, 1), ylim = c(0, 1), clip = "off") +
    theme_void() +
    theme(plot.margin = margin(t = 0, r = 2, b = 0, l = 2))
}

#' Plot Post-Training Values for One Physiological Metric
#'
#' @description
#' Draw sex-specific boxplots and median trajectories, fill boxes significant against same-
#' sex SED, and add brackets for significant male-female comparisons.
#'
#' @param phys_covariables Long physiology table with `metric`, `timepoint`, `sex`,
#'   `stage`, and numeric `value` columns.
#' @param metric_name Single metric label to plot from `phys_covariables$metric`.
#' @param stats_fdr Table from `compute_covariable_stats()` containing raw and FDR-adjusted
#'   p-values for each metric and timepoint.
#' @param sex_cols Named character vector mapping sex labels to colors.
#' @param timepoint_levels Character vector defining accepted timepoint labels and their
#'   factor order.
#' @param log10_y Logical; transform the metric y-axis to log10.
#' @param p_cutoff Significance threshold for filled boxes and sex-difference brackets.
#' @param use_fdr Logical; annotate significance using FDR-adjusted p-values when TRUE and
#'   raw p-values otherwise.
#' @param show_significance_legend Logical; add a separate visual legend explaining box
#'   fill and sex-difference brackets.
#' @param base_size Base font size in points used to size plot text.
#'
#' @return
#' A ggplot object, or a patchwork object when the significance legend is included; an
#' empty ggplot is returned when the metric has no post-training values.
#' @md
plot_metric_post <- function(
  phys_covariables, metric_name, stats_fdr, sex_cols,
  timepoint_levels = c("SED","1W","2W","4W","8W"),
  log10_y = FALSE,
  p_cutoff = 0.05,
  use_fdr = TRUE,
  show_significance_legend = TRUE,
  base_size = 10
) {

  dd <- phys_covariables %>%
    filter(metric == metric_name, stage == "post") %>%
    mutate(tp = as.character(timepoint)) %>%
    filter(tp %in% timepoint_levels)

  if (nrow(dd) == 0) {
    return(ggplot() + theme_void() + ggtitle(metric_name))
  }

  local_levels <- timepoint_levels[timepoint_levels %in% unique(dd$tp)]
  dd <- dd %>%
    mutate(
      tp = factor(tp, levels = local_levels),
      x  = as.numeric(tp)
    )

  stat_cols <- if (isTRUE(use_fdr)) {
    c(male = "pvalue_Male_FDR", female = "pvalue_Female_FDR", sex = "Male_vs_Female_FDR")
  } else {
    c(male = "pvalue_Male", female = "pvalue_Female", sex = "Male_vs_Female")
  }

  sig_tbl <- stats_fdr %>%
    dplyr::filter(.data$Metric == metric_name) %>%
    dplyr::transmute(
      tp = factor(.data$Timepoint, levels = local_levels),
      male_sig = !is.na(.data[[stat_cols["male"]]]) & .data[[stat_cols["male"]]] <= p_cutoff,
      female_sig = !is.na(.data[[stat_cols["female"]]]) & .data[[stat_cols["female"]]] <= p_cutoff,
      sex_sig = !is.na(.data[[stat_cols["sex"]]]) & .data[[stat_cols["sex"]]] <= p_cutoff
    )

  dd <- dd %>%
    dplyr::left_join(sig_tbl, by = "tp") %>%
    dplyr::mutate(
      significant_vs_sed = dplyr::case_when(
        .data$sex == "Male" ~ dplyr::coalesce(.data$male_sig, FALSE),
        .data$sex == "Female" ~ dplyr::coalesce(.data$female_sig, FALSE),
        TRUE ~ FALSE
      ),
      fill_key = dplyr::if_else(.data$significant_vs_sed, as.character(.data$sex), "Not significant")
    )

  med <- dd %>%
    group_by(sex, x) %>%
    summarise(y = median(value, na.rm = TRUE), .groups = "drop")

  bracket_df <- dd %>%
    dplyr::distinct(tp, x, sex_sig) %>%
    dplyr::filter(.data$sex_sig %in% TRUE) %>%
    dplyr::left_join(
      dd %>%
        dplyr::group_by(tp, x) %>%
        dplyr::summarise(y_max = max(value, na.rm = TRUE), .groups = "drop"),
      by = c("tp", "x")
    )

  if (nrow(bracket_df) > 0) {
    y_range <- diff(range(dd$value, na.rm = TRUE))
    if (!is.finite(y_range) || y_range == 0) y_range <- max(abs(dd$value), na.rm = TRUE)
    if (!is.finite(y_range) || y_range == 0) y_range <- 1

    bracket_df <- bracket_df %>%
      dplyr::mutate(
        y = if (isTRUE(log10_y)) .data$y_max * 1.35 else .data$y_max + 0.16 * y_range,
        y_tick = if (isTRUE(log10_y)) .data$y / 1.08 else .data$y - 0.04 * y_range,
        x_min = .data$x - 0.18,
        x_max = .data$x + 0.18,
        x_mid = .data$x
      )
  }

  fill_cols <- c(sex_cols, "Not significant" = "white")

  p <- ggplot(dd, aes(y = value)) +
    geom_boxplot(
      aes(
        x = x,
        group = interaction(sex, x),
        color = sex,
        fill = fill_key
      ),
      position = position_dodge2(width = 0.7, preserve = "single"),
      width = 0.6,
      outlier.shape = 21,
      outlier.size  = 1.6,
      outlier.stroke = 0.2,
      linewidth = 0.3
    ) +
    geom_line(
      data = med,
      aes(x = x, y = y, color = sex, group = sex),
      linewidth = 0.9,
      inherit.aes = FALSE
    ) +
    geom_point(
      data = med,
      aes(x = x, y = y, fill = sex),
      shape = 21,
      size = 2.2,
      color = "black",
      inherit.aes = FALSE
    ) +
    scale_fill_manual(values = fill_cols, breaks = names(sex_cols), guide = "none") +
    scale_color_manual(values = sex_cols) +
    scale_x_continuous(breaks = seq_along(local_levels), labels = local_levels) +
    labs(x = NULL, y = metric_name) +
    theme_classic(base_size = base_size) +
    theme(
      legend.position = "none",
      axis.text.x = element_text(vjust = 1)
    )

  if (nrow(bracket_df) > 0) {
    p <- p +
      geom_segment(
        data = bracket_df,
        aes(x = x_min, xend = x_max, y = y, yend = y),
        inherit.aes = FALSE,
        linewidth = 0.35
      ) +
      geom_segment(
        data = bracket_df,
        aes(x = x_min, xend = x_min, y = y, yend = y_tick),
        inherit.aes = FALSE,
        linewidth = 0.35
      ) +
      geom_segment(
        data = bracket_df,
        aes(x = x_max, xend = x_max, y = y, yend = y_tick),
        inherit.aes = FALSE,
        linewidth = 0.35
      ) +
      geom_text(
        data = bracket_df,
        aes(x = x_mid, y = y, label = "*"),
        inherit.aes = FALSE,
        vjust = -0.25,
        size = 3.2
      )
  }

  y_expand <- expansion(mult = c(0.05, 0.25))
  if (log10_y) {
    p <- p + scale_y_continuous(trans = "log10", expand = y_expand)
  } else {
    p <- p + scale_y_continuous(expand = y_expand)
  }

  if (isTRUE(show_significance_legend)) {
    p <- p / build_covariable_significance_legend(
      sex_cols = sex_cols,
      p_cutoff = p_cutoff,
      use_fdr = use_fdr,
      base_size = base_size
    ) +
      patchwork::plot_layout(heights = c(1, 0.19))
  }

  p
}

#' Export Physiological Covariable Panels
#'
#' @description
#' Build, display, and save one post-training plot per selected metric using the supplied
#' statistical annotations and sex colors.
#'
#' @param phys_covariables Long physiology table with `metric`, `timepoint`, `sex`,
#'   `stage`, and numeric `value` columns.
#' @param stats_fdr Table from `compute_covariable_stats()` containing raw and FDR-adjusted
#'   p-values for each metric and timepoint.
#' @param outdir Directory where result files are written.
#' @param male_color Color used for male observations.
#' @param female_color Color used for female observations.
#' @param timepoint_levels Character vector defining accepted timepoint labels and their
#'   factor order.
#' @param metrics Optional character vector of metrics to export; NULL uses all available
#'   metrics.
#' @param log_metrics Character vector of metrics displayed on a log10 y-axis.
#' @param width Output width in inches.
#' @param height Output height in inches.
#' @param dpi Output resolution in dots per inch.
#' @param p_cutoff Significance threshold for filled boxes and sex-difference brackets.
#' @param use_fdr Logical; annotate significance using FDR-adjusted p-values when TRUE and
#'   raw p-values otherwise.
#' @param show_significance_legend Logical; add a separate visual legend explaining box
#'   fill and sex-difference brackets.
#'
#' @return
#' Invisibly, a named list of plot objects. One PNG per metric is written to `outdir`.
#' @md
save_covariables_panels <- function(
  phys_covariables, stats_fdr, outdir, male_color, female_color,
  timepoint_levels = c("SED","1W","2W","4W","8W"),
  metrics = NULL,
  log_metrics = c("Leptin", "Ketones", "NEFA", "Corticosterone"),
  width = 3.4,
  height = 3.25,
  dpi = 600,
  p_cutoff = 0.05,
  use_fdr = TRUE,
  show_significance_legend = TRUE
) {

  safe_mkdir(outdir)
  sex_cols <- c(Male = male_color, Female = female_color)

  if (is.null(metrics)) {
    metrics <- sort(unique(as.character(phys_covariables$metric)))
  }

  metric_file_stub <- function(metric) {
    stub <- gsub("%", "Percent_", metric)
    stub <- gsub("[^A-Za-z0-9]+", "_", stub)
    gsub("^_|_$", "", stub)
  }

  plots <- setNames(vector("list", length(metrics)), metrics)

  for (metric in metrics) {
    p <- plot_metric_post(
      phys_covariables = phys_covariables,
      metric_name = metric,
      stats_fdr = stats_fdr,
      sex_cols = sex_cols,
      timepoint_levels = timepoint_levels,
      log10_y = metric %in% log_metrics,
      p_cutoff = p_cutoff,
      use_fdr = use_fdr,
      show_significance_legend = show_significance_legend
    )

    plots[[metric]] <- p
    print(p)

    png(
      file.path(outdir, paste0(metric_file_stub(metric), ".png")),
      units = "in",
      width = width,
      height = height,
      res = dpi
    )
    print(p)
    dev.off()
  }

  invisible(plots)
}

#' Test Post-Training Physiology by Sex and Training Group
#'
#' @description
#' Use two-sided, unpaired Wilcoxon tests to compare each training timepoint against same-
#' sex SED and to compare male and female animals within each timepoint.
#'
#' @details
#' FDR is adjusted separately within each of the three comparison families, pooling all
#' metrics and timepoints within that family. Pre-training values are excluded.
#'
#' @param phys_covariables Long physiology table with `metric`, `timepoint`, `sex`,
#'   `stage`, and numeric `value` columns.
#' @param timepoint_levels Character vector defining accepted timepoint labels and their
#'   factor order.
#'
#' @return
#' A tibble with `Metric`, `Timepoint`, three raw p-value columns, and corresponding `_FDR`
#' columns. Same-sex SED-versus-SED tests and comparisons with fewer than two finite values
#' in either group are NA.
#' @md
compute_covariable_stats <- function(
  phys_covariables,
  timepoint_levels = c("SED","1W","2W","4W","8W")
) {
  # Test post-training groups, then adjust each comparison family separately.

  stopifnot(all(c("metric","timepoint","sex","stage","value") %in% colnames(phys_covariables)))

  df <- phys_covariables %>%
    filter(stage == "post") %>%
    mutate(timepoint = factor(timepoint, levels = timepoint_levels))

  metrics <- sort(unique(as.character(df$metric)))
  tps     <- levels(df$timepoint)

  safe_wilcox <- function(x, y) {
    x <- x[is.finite(x)]
    y <- y[is.finite(y)]
    if (length(x) < 2 || length(y) < 2) return(NA_real_)
    suppressWarnings(wilcox.test(x, y)$p.value)
  }

  stats <- purrr::map_dfr(metrics, function(m) {
    purrr::map_dfr(tps, function(tp) {
      male_tp   <- df$value[df$metric == m & df$sex == "Male"   & df$timepoint == tp]
      female_tp <- df$value[df$metric == m & df$sex == "Female" & df$timepoint == tp]

      male_sed   <- df$value[df$metric == m & df$sex == "Male"   & df$timepoint == "SED"]
      female_sed <- df$value[df$metric == m & df$sex == "Female" & df$timepoint == "SED"]

      tibble(
        Metric = m,
        Timepoint = as.character(tp),
        pvalue_Male   = if (tp == "SED") NA_real_ else safe_wilcox(male_tp,   male_sed),
        pvalue_Female = if (tp == "SED") NA_real_ else safe_wilcox(female_tp, female_sed),
        Male_vs_Female = safe_wilcox(male_tp, female_tp)
      )
    })
  })

  # Adjust across metrics/timepoints within each comparison family (excluding NA).
  stats_fdr <- stats
  for (col in c("pvalue_Male","pvalue_Female","Male_vs_Female")) {
    stats_fdr[[paste0(col, "_FDR")]] <- NA_real_
    idx <- which(!is.na(stats_fdr[[col]]))
    stats_fdr[[paste0(col, "_FDR")]][idx] <- p.adjust(stats_fdr[[col]][idx], method = "fdr")
  }

  stats_fdr
}

#' Save the Physiological Test Results
#'
#' @description
#' Create the output directory if necessary and export raw and adjusted covariable test
#' results as a tab-separated table.
#'
#' @param stats_fdr Table from `compute_covariable_stats()` containing raw and FDR-adjusted
#'   p-values for each metric and timepoint.
#' @param out_tsv Full path to the output TSV file.
#'
#' @return
#' Invisibly, the output TSV path.
#' @md
save_covariable_stats <- function(stats_fdr, out_tsv) {
  # Create the parent directory and export the complete statistics table.

  safe_mkdir(dirname(out_tsv))
  readr::write_tsv(stats_fdr, out_tsv)
  invisible(out_tsv)
}
