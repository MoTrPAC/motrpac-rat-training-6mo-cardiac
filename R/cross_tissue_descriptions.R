# Cross Tissue Descriptions
# Reusable calculations and plotting; display selections are supplied by analysis callers.

#' Summarize Timewise Cross-Tissue DE Overlap with HEART
#'
#' @description
#' Counts measured, DE and HEART-shared features at each tissue, sex and week.
#' Uses exact feature IDs and the same sex/timepoint for the overlap; creates no
#' plots or files. Missing assays/cells produce NA counts rather than zeros.
#'
#' @param list_de_heart Nested HEART DE results with `timewise` tables.
#' @param list_of_tissue_lists Peripheral DE-result lists.
#' @param tissue_names Tissue labels matching `list_of_tissue_lists`.
#' @param excluded_omics Raw omic names omitted from the timewise comparison.
#' @param p_cutoff Inclusive DE significance threshold.
#' @param use_adj_p Use `adj_p_value` when TRUE; otherwise use `p_value`.
#' @param timepoint_order Preferred shared-week order; additional shared weeks follow.
#'
#' @return Data frame with one row per tissue, sex, week and comparable omic,
#'   including measured/DE/shared counts, labels and percentages of measured
#'   features. The plotting helper computes its percentage of tissue DE separately.
#' @md
summarize_timewise_cross_tissue_de <- function(
    list_de_heart, list_of_tissue_lists, tissue_names,
    excluded_omics = character(0), p_cutoff = 0.01, use_adj_p = FALSE,
    timepoint_order = c("1w", "2w", "4w", "8w")
) {

  if (length(list_of_tissue_lists) != length(tissue_names)) {
    stop("list_of_tissue_lists and tissue_names must have identical lengths.")
  }

  names(list_of_tissue_lists) <- tissue_names

  tissue_order <- c("HEART", tissue_names)

  p_column <- if (use_adj_p) {
    "adj_p_value"
  } else {
    "p_value"
  }

  # -------------------------------------------------------------------------
  # Identify comparable omics
  # -------------------------------------------------------------------------

  peripheral_omics <- unique(unlist(lapply(
    list_of_tissue_lists,
    names
  )))

  included_raw_omics <- intersect(
    names(list_de_heart),
    peripheral_omics
  )

  included_raw_omics <- setdiff(
    included_raw_omics,
    excluded_omics
  )

  included_omic_labels <- PARAM.OMIC_ORDER[
    PARAM.OMIC_ORDER %in%
      unname(PARAM.OMIC_NAME[included_raw_omics])
  ]

  included_raw_omics <- names(PARAM.OMIC_NAME)[
    match(included_omic_labels, PARAM.OMIC_NAME)
  ]

  included_raw_omics <- included_raw_omics[
    !is.na(included_raw_omics)
  ]

  if (length(included_raw_omics) == 0) {
    stop("No comparable omics remain after filtering.")
  }

  # -------------------------------------------------------------------------
  # Identify timepoints shared with heart and at least one peripheral tissue
  # -------------------------------------------------------------------------

  extract_timepoints <- function(de_list, omics) {

    unique(unlist(lapply(omics, function(current_omic) {

      if (
        !current_omic %in% names(de_list) ||
        !"timewise" %in% names(de_list[[current_omic]])
      ) {
        return(character(0))
      }

      as.character(
        de_list[[current_omic]]$timewise$comparison_group
      )
    })))
  }

  heart_timepoints <- extract_timepoints(
    list_de_heart,
    included_raw_omics
  )

  peripheral_timepoints <- unique(unlist(lapply(
    list_of_tissue_lists,
    extract_timepoints,
    omics = included_raw_omics
  )))

  available_timepoints <- intersect(
    heart_timepoints,
    peripheral_timepoints
  )

  ordered_timepoints <- c(
    timepoint_order[
      timepoint_order %in% available_timepoints
    ],
    setdiff(
      sort(available_timepoints),
      timepoint_order
    )
  )

  if (length(ordered_timepoints) == 0) {
    stop("No shared timepoints were found.")
  }

  # -------------------------------------------------------------------------
  # Helper: extract measured and DE feature sets
  # -------------------------------------------------------------------------

  extract_feature_sets <- function(
      de_list, current_omic, current_sex,
      current_timepoint
  ) {

    if (
      !current_omic %in% names(de_list) ||
      !"timewise" %in% names(de_list[[current_omic]])
    ) {
      return(NULL)
    }

    current_df <- de_list[[current_omic]]$timewise

    if (
      !p_column %in% colnames(current_df) ||
      !"feature_ID" %in% colnames(current_df) ||
      !"sex" %in% colnames(current_df) ||
      !"comparison_group" %in% colnames(current_df)
    ) {
      return(NULL)
    }

    current_df <- current_df %>%
      dplyr::filter(
        tolower(as.character(sex)) == current_sex,
        as.character(comparison_group) == current_timepoint
      )

    if (nrow(current_df) == 0) {
      return(NULL)
    }

    measured_features <- unique(
      as.character(current_df$feature_ID)
    )

    de_features <- current_df %>%
      dplyr::filter(
        !is.na(.data[[p_column]]),
        .data[[p_column]] <= p_cutoff
      ) %>%
      dplyr::pull(feature_ID) %>%
      as.character() %>%
      unique()

    list(
      measured = measured_features,
      de = de_features
    )
  }

  # -------------------------------------------------------------------------
  # Calculate summary statistics
  # -------------------------------------------------------------------------

  summary_results <- list()
  result_index <- 1L

  for (current_sex in c("female", "male")) {

    for (current_timepoint in ordered_timepoints) {

      for (current_omic in included_raw_omics) {

        heart_sets <- extract_feature_sets(
          de_list = list_de_heart,
          current_omic = current_omic,
          current_sex = current_sex,
          current_timepoint = current_timepoint
        )

        # Heart cell
        if (is.null(heart_sets)) {

          summary_results[[result_index]] <- data.frame(
            tissue = "HEART",
            sex = current_sex,
            timepoint = current_timepoint,
            Omic = current_omic,
            n_measured = NA_integer_,
            n_de = NA_integer_,
            n_shared_with_heart = NA_integer_,
            label_count = NA_integer_,
            pct_de_within_tissue = NA_real_
          )

        } else {

          n_heart_measured <- length(heart_sets$measured)
          n_heart_de <- length(heart_sets$de)

          summary_results[[result_index]] <- data.frame(
            tissue = "HEART",
            sex = current_sex,
            timepoint = current_timepoint,
            Omic = current_omic,
            n_measured = n_heart_measured,
            n_de = n_heart_de,
            n_shared_with_heart = n_heart_de,
            label_count = n_heart_de,
            pct_de_within_tissue = if (n_heart_measured > 0) {
              100 * n_heart_de / n_heart_measured
            } else {
              NA_real_
            }
          )
        }

        result_index <- result_index + 1L

        # Peripheral-tissue cells
        for (tissue_index in seq_along(list_of_tissue_lists)) {

          current_tissue_name <- tissue_names[[tissue_index]]
          current_tissue_list <- list_of_tissue_lists[[tissue_index]]

          tissue_sets <- extract_feature_sets(
            de_list = current_tissue_list,
            current_omic = current_omic,
            current_sex = current_sex,
            current_timepoint = current_timepoint
          )

          if (is.null(tissue_sets)) {

            summary_results[[result_index]] <- data.frame(
              tissue = current_tissue_name,
              sex = current_sex,
              timepoint = current_timepoint,
              Omic = current_omic,
              n_measured = NA_integer_,
              n_de = NA_integer_,
              n_shared_with_heart = NA_integer_,
              label_count = NA_integer_,
              pct_de_within_tissue = NA_real_
            )

          } else {

            n_tissue_measured <- length(tissue_sets$measured)
            n_tissue_de <- length(tissue_sets$de)

            n_shared <- if (is.null(heart_sets)) {
              NA_integer_
            } else {
              length(intersect(
                heart_sets$de,
                tissue_sets$de
              ))
            }

            summary_results[[result_index]] <- data.frame(
              tissue = current_tissue_name,
              sex = current_sex,
              timepoint = current_timepoint,
              Omic = current_omic,
              n_measured = n_tissue_measured,
              n_de = n_tissue_de,
              n_shared_with_heart = n_shared,
              label_count = n_shared,
              pct_de_within_tissue = if (
                n_tissue_measured > 0 &&
                !is.na(n_shared)
              ) {
                100 * n_shared / n_tissue_measured
              } else {
                NA_real_
              }
            )
          }

          result_index <- result_index + 1L
        }
      }
    }
  }

  summary_df <- dplyr::bind_rows(summary_results) %>%
    dplyr::mutate(
      tissue = factor(tissue, levels = tissue_order),
      sex = factor(sex, levels = c("female", "male")),
      timepoint = factor(
        timepoint,
        levels = ordered_timepoints
      ),
      Omic_Label = unname(PARAM.OMIC_NAME[Omic]),
      Omic_Label = factor(
        Omic_Label,
        levels = included_omic_labels
      ),
      column_id = paste(
        timepoint,
        tissue,
        sep = "__"
      )
    )

  summary_df
}

#' Prepare Same-Week Cross-Tissue Overlap Counts for Plotting and Export
#' @param summary_df Tissue/sex/week/omic measured and DE counts.
#' @param tissue_order Peripheral tissues to include.
#' @param timepoint_order Training-week order.
#' @param omic_order Raw molecular layers in display order.
#' @return Validated peripheral counts and tissue-DE percentages; no files.
prepare_timewise_cross_tissue_overlap_data <- function(
    summary_df, tissue_order = c("SKMGN", "SKMVL", "LIVER"),
    timepoint_order = c("1w", "2w", "4w", "8w"),
    omic_order = c("Transcriptomic", "Proteomic", "Acetylation",
                   "Phosphorylation", "Metabolites")
) {
  # 1. Validate the summary columns and shared-count constraints.
  required <- c("tissue", "sex", "timepoint", "Omic", "Omic_Label",
                "n_de", "n_shared_with_heart")
  if (!all(required %in% names(summary_df))) {
    stop("Missing summary columns: ",
         paste(setdiff(required, names(summary_df)), collapse = ", "))
  }
  # 2. Prepare peripheral counts and percentages using tissue-DE denominators.
  tissue_order <- setdiff(tissue_order, "HEART")
  d <- summary_df |>
    dplyr::filter(.data$tissue %in% tissue_order,
                  .data$timepoint %in% timepoint_order,
                  .data$Omic %in% omic_order,
                  .data$sex %in% c("female", "male")) |>
    dplyr::mutate(
      tissue = factor(.data$tissue, levels = tissue_order),
      sex = factor(.data$sex, levels = c("female", "male"),
                   labels = c("Female", "Male")),
      timepoint = factor(.data$timepoint, levels = timepoint_order),
      pct_shared_of_tissue_de = dplyr::if_else(
        !is.na(.data$n_de) & .data$n_de > 0,
        100 * .data$n_shared_with_heart / .data$n_de, NA_real_
      ),
      cell_label = dplyr::case_when(
        is.na(.data$n_de) ~ "\u2014",
        .data$n_de == 0 ~ "0*",
        is.na(.data$n_shared_with_heart) ~ "\u2014",
        TRUE ~ as.character(.data$n_shared_with_heart)
      )
    )
  if (nrow(d) == 0) stop("No peripheral-tissue summary cells remain.")
  if (anyDuplicated(d[c("tissue", "sex", "timepoint", "Omic")])) {
    stop("Summary must contain one row per tissue, sex, week, and omic.")
  }
  if (any(d$n_shared_with_heart > d$n_de, na.rm = TRUE)) {
    stop("Shared DE counts cannot exceed tissue DE totals.")
  }
  d
}

#' Plot a compact timewise heatmap of tissue DE overlap with heart
#'
#' Numbers report exact shared DE feature counts at the same sex and week.
#' Colour is 100 * shared DE / all DE in the peripheral tissue, not the fraction
#' of measured features. Tissue panels each contain all four weeks; heart is
#' omitted. One linear percentage scale is used across all panels and omics.
#' Female/male blocks appear side by side within each tissue, with labeled sex
#' color strips above the columns and a compact percentage legend on the right.
#' @param summary_df Timewise counts from `summarize_timewise_cross_tissue_de()`.
#' @param output_filepath Output filename.
#' @param tissue_order Peripheral tissue order.
#' @param timepoint_order Week order.
#' @param omic_order Raw omic order.
#' @param color_max Optional upper limit of the common percentage scale.
#' @param omic_colors,sex_colors,timepoint_colors Annotation colours from config.
#' @param heatmap_max_color Maximum heatmap colour from config.
#' @param plot_width,plot_height Output dimensions in inches.
#' @param dpi PNG resolution.
#' @return Invisibly returns `plot`, `summary` (plotted counts/percentages),
#'   `color_max` and `heatmap`. Writes one PNG at `output_filepath`.
#' @md
plot_timewise_cross_tissue_overlap_heatmap <- function(
    summary_df, output_filepath,
    tissue_order = c("SKMGN", "SKMVL", "LIVER"),
    timepoint_order = c("1w", "2w", "4w", "8w"),
    omic_order = c("Transcriptomic", "Proteomic", "Acetylation",
                   "Phosphorylation", "Metabolites"),
    color_max = NULL,
    omic_colors = PARAM.OMIC_COLOR_CODE,
    sex_colors = c(Female = PARAM.FEMALE_COLOR, Male = PARAM.MALE_COLOR),
    timepoint_colors = PARAM.TIMEPOINT_COLOR,
    heatmap_max_color = PARAM.HEATMAP_MAX_COLOR_CODE,
    plot_width = 7.5, plot_height = 2.05, dpi = 600
) {
  tissue_order <- setdiff(tissue_order, "HEART")
  d <- prepare_timewise_cross_tissue_overlap_data(
    summary_df, tissue_order, timepoint_order, omic_order
  )
  omic_order <- omic_order[omic_order %in% as.character(d$Omic)]
  omic_labels <- vapply(omic_order, function(omic) {
    as.character(d$Omic_Label[match(omic, d$Omic)])
  }, character(1))
  d$Omic_Label <- factor(d$Omic_Label, levels = rev(omic_labels))
  observed_max <- max(c(0, d$pct_shared_of_tissue_de), na.rm = TRUE)
  if (is.null(color_max)) color_max <- max(10, ceiling(observed_max / 10) * 10)
  if (!is.finite(color_max) || color_max <= 0 || color_max < observed_max) {
    stop("color_max must be positive and at least the largest observed percentage.")
  }
  d$text_color <- ifelse(!is.na(d$pct_shared_of_tissue_de) &
                           d$pct_shared_of_tissue_de >= color_max * 0.63,
                         "white", "#302826")
  caption <- "Numbers: DE features shared with heart at the same week and sex. Grey \u2014: assay unavailable."
  if (any(d$n_de == 0, na.rm = TRUE)) {
    caption <- paste(caption, "0*: no tissue DE; percentage undefined.")
  }
  if (anyNA(omic_colors[omic_order]) || anyNA(sex_colors[c("Female", "Male")]) ||
      anyNA(timepoint_colors[timepoint_order])) {
    stop("Config colours must cover all displayed omics, sexes, and weeks.")
  }
  column_metadata <- tidyr::expand_grid(
    tissue = tissue_order, sex = c("Female", "Male"), timepoint = timepoint_order
  )
  column_metadata$column_id <- paste(column_metadata$tissue, column_metadata$sex,
                                      column_metadata$timepoint, sep = "__")
  d$column_id <- paste(d$tissue, d$sex, d$timepoint, sep = "__")
  make_matrix <- function(value_column) {
    mat <- matrix(NA_real_, nrow = length(omic_order), ncol = nrow(column_metadata),
                  dimnames = list(omic_labels, column_metadata$column_id))
    positions <- cbind(match(d$Omic, omic_order),
                       match(d$column_id, column_metadata$column_id))
    mat[positions] <- d[[value_column]]
    mat
  }
  colour_function <- circlize::colorRamp2(
    seq(0, color_max, length.out = 5),
    c("#FFF9F5", "#FDD6C4", "#F89B7E", "#DD4B39", heatmap_max_color)
  )
  # 3. Place all tissue/sex blocks in one row with the shared percentage scale.
  make_heatmap <- function() {
    percentages <- make_matrix("pct_shared_of_tissue_de")
    counts <- make_matrix("n_shared_with_heart")
    totals <- make_matrix("n_de")
    sex_blocks <- split(seq_len(nrow(column_metadata)),
                        factor(paste(column_metadata$tissue, column_metadata$sex),
                               levels = unique(paste(column_metadata$tissue, column_metadata$sex))))
    column_annotations <- ComplexHeatmap::HeatmapAnnotation(
      Sex = ComplexHeatmap::anno_block(
        align_to = sex_blocks,
        panel_fun = function(index, block_name) {
          current_sex <- column_metadata$sex[index[1]]
          grid::grid.rect(gp = grid::gpar(fill = sex_colors[current_sex], col = NA))
          grid::grid.text(current_sex,
                          gp = grid::gpar(fontsize = 10, fontface = "bold", col = "white"))
        },
        height = grid::unit(4, "mm")
      ),
      Week = column_metadata$timepoint,
      col = list(Week = timepoint_colors[timepoint_order]),
      show_annotation_name = FALSE, show_legend = FALSE,
      simple_anno_size = grid::unit(2, "mm"), gap = grid::unit(0.5, "mm"),
      border = FALSE
    )
    omic_annotation <- ComplexHeatmap::rowAnnotation(
      Omic = omic_labels,
      col = list(Omic = stats::setNames(unname(omic_colors[omic_order]), omic_labels)),
      show_annotation_name = FALSE, show_legend = FALSE,
      simple_anno_size = grid::unit(2, "mm"), gap = grid::unit(0, "mm")
    )
    ComplexHeatmap::Heatmap(
      percentages, name = "heart_overlap",
      col = colour_function, na_col = "#ECECEE",
      left_annotation = omic_annotation, top_annotation = column_annotations,
      row_names_side = "left", row_names_gp = grid::gpar(fontsize = 9, col = "#333333"),
      row_names_max_width = grid::unit(29, "mm"),
      column_split = factor(column_metadata$tissue, levels = tissue_order),
      column_gap = grid::unit(3, "mm"),
      column_title = tissue_order,
      column_title_gp = grid::gpar(fontsize = 10, fontface = "bold", col = "#333333"),
      show_column_names = TRUE, column_labels = column_metadata$timepoint,
      column_names_rot = 0, column_names_gp = grid::gpar(fontsize = 9, col = "#444444"),
      cluster_rows = FALSE, cluster_columns = FALSE, cluster_column_slices = FALSE,
      rect_gp = grid::gpar(col = "white", lwd = 0.9),
      border = "#333333", show_heatmap_legend = TRUE,
      heatmap_legend_param = list(
        title = "Shared with heart\n(% of tissue DE)",
        at = seq(0, color_max, length.out = 5),
        labels = paste0(seq(0, color_max, length.out = 5), "%"),
        direction = "vertical", title_position = "topleft",
        legend_height = grid::unit(20, "mm"), grid_width = grid::unit(2.5, "mm"),
        title_gp = grid::gpar(fontsize = 8.5), labels_gp = grid::gpar(fontsize = 8)
      ),
      cell_fun = function(j, i, x, y, width, height, fill) {
        label <- if (is.na(totals[i, j]) || is.na(counts[i, j])) "\u2014" else
          if (totals[i, j] == 0) "0*" else as.character(counts[i, j])
        text_color <- if (!is.na(percentages[i, j]) &&
                          percentages[i, j] >= color_max * 0.63) "white" else "#302826"
        grid::grid.text(label, x, y,
                        gp = grid::gpar(fontsize = 9, fontface = "bold", col = text_color))
      }
    )
  }
  heatmap <- make_heatmap()
  # 4. Capture the final layout at its physical size, then save the PNG.
  p <- grid::grid.grabExpr({
    grid::pushViewport(grid::viewport(layout = grid::grid.layout(
      3, 1, heights = grid::unit.c(grid::unit(4.5, "mm"), grid::unit(1, "null"),
                                  grid::unit(3, "mm"))
    )))
    grid::pushViewport(grid::viewport(layout.pos.row = 1))
    grid::grid.text("Tissue DE overlap with heart across training", x = grid::unit(3, "mm"),
                    just = "left", gp = grid::gpar(fontsize = 11, fontface = "bold"))
    grid::popViewport()
    grid::pushViewport(grid::viewport(layout.pos.row = 2))
    ComplexHeatmap::draw(heatmap, newpage = FALSE, merge_legends = TRUE,
                         heatmap_legend_side = "right",
                         padding = grid::unit(c(1, 2, 1, 2), "mm"))
    # A narrow white divider separates the two sex blocks in each tissue.
    for (tissue_slice in seq_along(tissue_order)) {
      ComplexHeatmap::decorate_heatmap_body("heart_overlap", {
        grid::grid.rect(x = 0.5, y = 0.5, width = grid::unit(0.8, "mm"),
                        height = grid::unit(1, "npc"),
                        gp = grid::gpar(fill = "white", col = NA))
      }, column_slice = tissue_slice)
      for (annotation_name in c("Sex", "Week")) {
        ComplexHeatmap::decorate_annotation(annotation_name, {
          grid::grid.rect(x = 0.5, y = 0.5, width = grid::unit(0.8, "mm"),
                          height = grid::unit(1, "npc"),
                          gp = grid::gpar(fill = "white", col = NA))
        }, slice = tissue_slice)
      }
    }
    grid::popViewport()
    grid::pushViewport(grid::viewport(layout.pos.row = 3))
    grid::grid.text(caption, x = grid::unit(3, "mm"), just = "left",
                    gp = grid::gpar(fontsize = 7, col = "#666666"))
    grid::popViewport(2)
  }, width = plot_width, height = plot_height)
  save_ggplot(p, output_filepath, width = plot_width, height = plot_height,
              dpi = dpi, bg = "white")
  invisible(list(plot = p, summary = d, color_max = color_max, heatmap = heatmap))
}

#' Summarize Pooled and Same-Week DE Overlap for the Retained Summary Table
#' @param list_de_heart HEART DE results.
#' @param list_of_tissue_lists Peripheral DE-result lists.
#' @param tissue_names Peripheral tissue labels matching the lists.
#' @param excluded_omics Raw molecular layers to omit.
#' @param p_cutoff Inclusive DE threshold.
#' @param use_adj_p Use adjusted p-values when TRUE.
#' @param timepoint_order Training weeks to pool/compare.
#' @return List with long and wide overlap counts; no figure or file output.
summarize_cross_tissue_de_overlap_timing <- function(
    list_de_heart, list_of_tissue_lists, tissue_names,
    excluded_omics = character(0), p_cutoff = 0.01, use_adj_p = FALSE,
    timepoint_order = c("1w", "2w", "4w", "8w")
) {
  if (length(list_of_tissue_lists) != length(tissue_names)) {
    stop("tissue_names must match the length of list_of_tissue_lists.")
  }

  names(list_of_tissue_lists) <- tissue_names

  p_col <- if (use_adj_p) {
    "adj_p_value"
  } else {
    "p_value"
  }

  # ---------------------------------------------------------------------------
  # 1. Retain every mapped Heart omic, regardless of peripheral availability
  # ---------------------------------------------------------------------------

  ordered_raw_omics <- names(PARAM.OMIC_NAME)[
    match(PARAM.OMIC_ORDER, unname(PARAM.OMIC_NAME))
  ]

  selected_omics <- ordered_raw_omics[
    ordered_raw_omics %in% names(list_de_heart) &
      !ordered_raw_omics %in% excluded_omics
  ]

  # ---------------------------------------------------------------------------
  # 2. Helpers
  # ---------------------------------------------------------------------------

  has_timewise_data <- function(de_list, omic) {

    if (!omic %in% names(de_list)) {
      return(FALSE)
    }

    if (!"timewise" %in% names(de_list[[omic]])) {
      return(FALSE)
    }

    required_columns <- c(
      "feature_ID", "sex", "comparison_group",
      p_col
    )

    all(required_columns %in% colnames(de_list[[omic]]$timewise))
  }

  extract_de_features <- function(
      de_list, omic, target_sex,
      target_tp = NULL
  ) {

    if (!has_timewise_data(de_list, omic)) {
      return(character(0))
    }

    de_df <- de_list[[omic]]$timewise %>%
      dplyr::filter(
        sex == target_sex,
        comparison_group %in% timepoint_order,
        !is.na(.data[[p_col]]),
        .data[[p_col]] <= p_cutoff
      )

    if (!is.null(target_tp)) {
      de_df <- de_df %>%
        dplyr::filter(comparison_group == target_tp)
    }

    unique(de_df$feature_ID)
  }

  # ---------------------------------------------------------------------------
  # 3. Compute overall and same-timepoint overlap
  # ---------------------------------------------------------------------------

  result_list <- list()

  for (tissue_name in tissue_names) {

    tissue_list <- list_of_tissue_lists[[tissue_name]]

    for (target_sex in c("female", "male")) {

      for (omic in selected_omics) {

        heart_overall <- extract_de_features(
          de_list = list_de_heart,
          omic = omic,
          target_sex = target_sex
        )

        n_heart_de <- length(heart_overall)
        tissue_available <- has_timewise_data(tissue_list, omic)

        if (!tissue_available) {

          overall_shared <- character(0)
          same_tp_shared <- character(0)

          n_overall_shared <- NA_integer_
          n_same_tp_shared <- NA_integer_

          pct_overall_shared <- NA_real_
          pct_same_tp_shared <- NA_real_

        } else {

          tissue_overall <- extract_de_features(
            de_list = tissue_list,
            omic = omic,
            target_sex = target_sex
          )

          overall_shared <- intersect(
            heart_overall,
            tissue_overall
          )

          same_tp_shared <- unique(unlist(
            lapply(timepoint_order, function(tp) {

              heart_tp <- extract_de_features(
                de_list = list_de_heart,
                omic = omic,
                target_sex = target_sex,
                target_tp = tp
              )

              tissue_tp <- extract_de_features(
                de_list = tissue_list,
                omic = omic,
                target_sex = target_sex,
                target_tp = tp
              )

              intersect(heart_tp, tissue_tp)
            }),
            use.names = FALSE
          ))

          # Explicitly guarantee that Same TP is a subset of Overall.
          same_tp_shared <- intersect(
            same_tp_shared,
            overall_shared
          )

          n_overall_shared <- length(overall_shared)
          n_same_tp_shared <- length(same_tp_shared)

          if (n_heart_de > 0) {

            pct_overall_shared <- (
              100 * n_overall_shared / n_heart_de
            )

            pct_same_tp_shared <- (
              100 * n_same_tp_shared / n_heart_de
            )

          } else {

            pct_overall_shared <- NA_real_
            pct_same_tp_shared <- NA_real_
          }
        }

        result_list[[length(result_list) + 1]] <- data.frame(
          tissue = tissue_name,
          sex = target_sex,
          Omic = omic,
          n_heart_de = n_heart_de,
          tissue_available = tissue_available,
          n_overall_shared = n_overall_shared,
          n_same_tp_shared = n_same_tp_shared,
          pct_overall_shared = pct_overall_shared,
          pct_same_tp_shared = pct_same_tp_shared,
          stringsAsFactors = FALSE
        )
      }
    }
  }

  summary_wide <- dplyr::bind_rows(result_list)

  # ---------------------------------------------------------------------------
  # 4. Reshape with tissue-first ordering
  # ---------------------------------------------------------------------------

  summary_df <- dplyr::bind_rows(

    summary_wide %>%
      dplyr::transmute(
        tissue, sex, Omic, n_heart_de, tissue_available,
        comparison = "Same TP",
        n = n_same_tp_shared,
        pct = pct_same_tp_shared
      ),

    summary_wide %>%
      dplyr::transmute(
        tissue, sex, Omic, n_heart_de, tissue_available,
        comparison = "Overall",
        n = n_overall_shared,
        pct = pct_overall_shared
      )

  ) %>%
    dplyr::mutate(
      tissue = factor(tissue, levels = tissue_names),
      sex = factor(sex, levels = c("female", "male")),
      comparison = factor(
        comparison,
        levels = c("Same TP", "Overall")
      ),
      Omic_label = PARAM.OMIC_NAME[Omic],
      Omic_label = factor(
        Omic_label,
        levels = PARAM.OMIC_ORDER
      ),
      column_id = paste(
        tissue, sex, comparison,
        sep = "__"
      )
    )

  list(summary = summary_df, summary_wide = summary_wide)
}

#' Reuse or Explicitly Refresh the Cross-Tissue DE Heatmap and Summary
#' @description Retains the same-week heatmap and the original summary-table
#'   schema, including pooled timing counts. Existing tables/PNGs are preserved
#'   by default; a missing summary stops before any DE counts are rebuilt.
#' @param list_de_heart HEART DE-result list; evaluated only for a refresh.
#' @param list_of_tissue_lists Peripheral DE lists, evaluated only for a refresh.
#' @param tissue_names Peripheral tissue labels in display order.
#' @param output_dir Directory containing the PNG and summary TSV.
#' @param p_cutoff Inclusive DE threshold.
#' @param use_adj_p Use adjusted p-values when TRUE.
#' @param timepoint_order Training weeks to compare.
#' @param excluded_timepoint_omics Raw layers omitted from the heatmap only.
#' @param rerun Explicitly rebuild the saved counts and redraw the figure.
#' @return Invisibly, the saved summary, output filenames and any redrawn plot.
plot_cross_tissue_de_comparison <- function(
    list_de_heart, list_of_tissue_lists, tissue_names, output_dir,
    p_cutoff = 0.01, use_adj_p = FALSE,
    timepoint_order = c("1w", "2w", "4w", "8w"),
    excluded_timepoint_omics = c("RRBS", "ATAC_seq", "Ubiquitination"),
    rerun = FALSE
) {
  output_files <- list(
    timepoint_overlap = file.path(output_dir, "Cross_tissue_DE_features_timepoint_overlap_heatmap.png"),
    summary = file.path(output_dir, "Cross_tissue_DE_features_overlap_summary.tsv")
  )
  if (!isTRUE(rerun)) {
    require_saved_tables(output_files$summary)
    summary <- utils::read.table(output_files$summary, sep = "\t", header = TRUE,
                                 stringsAsFactors = FALSE, check.names = FALSE)
  } else {
    timewise <- summarize_timewise_cross_tissue_de(
      list_de_heart, list_of_tissue_lists, tissue_names,
      excluded_omics = excluded_timepoint_omics, p_cutoff = p_cutoff,
      use_adj_p = use_adj_p, timepoint_order = timepoint_order
    )
    timepoint_counts <- prepare_timewise_cross_tissue_overlap_data(
      timewise, tissue_order = tissue_names, timepoint_order = timepoint_order
    )
    timing_counts <- summarize_cross_tissue_de_overlap_timing(
      list_de_heart, list_of_tissue_lists, tissue_names,
      excluded_omics = character(0), p_cutoff = p_cutoff, use_adj_p = use_adj_p,
      timepoint_order = timepoint_order
    )
    summary <- dplyr::bind_rows(
      dplyr::transmute(timepoint_counts,
        panel = "timepoint_overlap", tissue, sex = tolower(as.character(.data$sex)), Omic,
        Omic_label = as.character(.data$Omic_Label),
        timepoint = as.character(.data$timepoint), comparison = "Same TP",
        n_shared = .data$n_shared_with_heart, n_denominator = .data$n_de,
        denominator = "tissue_de_at_timepoint", pct_shared = .data$pct_shared_of_tissue_de,
        tissue_available = !is.na(.data$n_de)),
      dplyr::transmute(timing_counts$summary,
        panel = "overlap_timing_summary", tissue, sex = tolower(as.character(.data$sex)), Omic,
        Omic_label = as.character(.data$Omic_label), timepoint = NA_character_, comparison,
        n_shared = .data$n, n_denominator = .data$n_heart_de,
        denominator = "unique_heart_de_across_timepoints", pct_shared = .data$pct,
        tissue_available)
    )
    safe_mkdir(output_dir)
    utils::write.table(summary, output_files$summary, sep = "\t",
                       quote = FALSE, row.names = FALSE, na = "NA")
  }
  timepoint_overlap <- NULL
  if (isTRUE(rerun) || !file.exists(output_files$timepoint_overlap)) {
    plot_counts <- summary %>%
      dplyr::filter(.data$panel == "timepoint_overlap") %>%
      dplyr::transmute(tissue, sex, timepoint, Omic, Omic_Label = .data$Omic_label,
                        n_de = .data$n_denominator, n_shared_with_heart = .data$n_shared)
    timepoint_overlap <- plot_timewise_cross_tissue_overlap_heatmap(
      plot_counts, output_files$timepoint_overlap, tissue_order = tissue_names,
      timepoint_order = timepoint_order, plot_width = 7.5, plot_height = 2.05, dpi = 600
    )
  }
  invisible(list(timepoint_overlap = timepoint_overlap, summary = summary,
                 output_files = output_files))
}

#' Plot Cross Tissue Feature Timepoint Boxplot
#'
#' @description
#' Draws normalized feature abundance/expression distributions across heart and
#' selected peripheral tissues, optionally centered to the sedentary median
#' within each tissue and sex. Sexes are shown as separate facets and timepoints
#' are grouped within each tissue. Stars mark timepoints that are significantly
#' different from sedentary controls in the corresponding tissue/sex timewise DE
#' table, using one star for any p-value at or below `p_cutoff`.
#'
#' @param feature_id Feature identifier to extract from the normalized matrices.
#' @param tissues Character vector of peripheral tissues to plot with heart.
#' @param norm_data_by_tissue Named list of normalized data lists by tissue.
#' @param de_data_by_tissue Named list of DE-result lists by tissue.
#' @param PHENO Phenotype table containing `bid`, `sex`, and `group`.
#' @param feature_to_gene Optional feature-to-gene annotation table.
#' @param omic Omic name, matching names in `norm_data_by_tissue`.
#' @param gene_name Optional display/output gene name. If NULL, inferred from
#'   `feature_to_gene` when possible.
#' @param comparison_note Deprecated optional note; retained for compatibility
#'   but not displayed.
#' @param p_cutoff P-value threshold used for star annotations.
#' @param use_adj_p If TRUE, use `adj_p_value`; otherwise use `p_value`.
#' @param center_to_sed If TRUE, plot abundance change from the median SED value
#'   within each tissue and sex.
#' @param include_heart Logical. If TRUE, prepend HEART to `tissues`.
#' @param timepoint_levels Character vector defining the timepoint order used for summaries and plots.
#' @param timepoint_colors Named vector of fill colors for timepoints. If NULL,
#'   uses `PARAM.TIMEPOINT_COLOR` when available.
#' @param sex_colors Deprecated; retained for compatibility.
#' @param compact_width Tighten horizontal padding and legend keys for narrower
#'   output without changing text sizes.
#'
#'
#' @return Invisibly returns the plot, expression table, DE significance table,
#'   and output file path.
plot_cross_tissue_feature_timepoint_boxplot <- function(
    feature_id, tissues, norm_data_by_tissue, de_data_by_tissue, PHENO,
    feature_to_gene = NULL,
    omic,
    gene_name = NULL,
    comparison_note = NULL,
    p_cutoff = 0.05,
    use_adj_p = TRUE,
    center_to_sed = TRUE,
    include_heart = TRUE,
    timepoint_levels = c("SED", "1w", "2w", "4w", "8w"),
    timepoint_colors = NULL,
    sex_colors = NULL,
    output_folder = NULL,
    output_width = 6.2,
    output_height = 3.8,
    compact_width = FALSE
) {


  tissues <- unique(toupper(unlist(tissues, use.names = FALSE)))
  tissues_to_plot <- if (include_heart) {
    unique(c("HEART", tissues))
  } else {
    tissues
  }

  pheno_clean <- data.frame(
    sample_id = as.character(PHENO$bid),
    sex = tolower(as.character(PHENO$sex)),
    group = as.character(PHENO$group),
    stringsAsFactors = FALSE
  )

  pheno_clean$group_label <- dplyr::case_when(
    pheno_clean$group %in% c("control", "0", "SED", "sed") ~ "SED",
    pheno_clean$group %in% c("1w", "1") ~ "1w",
    pheno_clean$group %in% c("2w", "2") ~ "2w",
    pheno_clean$group %in% c("4w", "4") ~ "4w",
    pheno_clean$group %in% c("8w", "8") ~ "8w",
    TRUE ~ NA_character_
  )

  pheno_clean$sex <- factor(
    pheno_clean$sex,
    levels = c("female", "male"),
    labels = c("Female", "Male")
  )

  pheno_clean$group_label <- factor(
    pheno_clean$group_label,
    levels = timepoint_levels
  )

  pheno_clean <- pheno_clean[!duplicated(pheno_clean$sample_id), ]

  expression_list <- lapply(tissues_to_plot, function(tissue_name) {

    if (!tissue_name %in% names(norm_data_by_tissue)) {
      return(NULL)
    }

    if (!omic %in% names(norm_data_by_tissue[[tissue_name]])) {
      return(NULL)
    }

    mat <- norm_data_by_tissue[[tissue_name]][[omic]]

    if (!feature_id %in% rownames(mat)) {
      return(NULL)
    }

    sample_ids <- as.character(colnames(mat))
    pheno_idx <- match(sample_ids, pheno_clean$sample_id)
    keep <- !is.na(pheno_idx)

    data.frame(
      tissue = tissue_name,
      sample_id = sample_ids[keep],
      expression = as.numeric(mat[feature_id, keep, drop = TRUE]),
      sex = pheno_clean$sex[pheno_idx[keep]],
      group_label = pheno_clean$group_label[pheno_idx[keep]],
      stringsAsFactors = FALSE
    )
  })

  expression_long <- dplyr::bind_rows(expression_list) %>%
    dplyr::filter(
      !is.na(.data$expression),
      !is.na(.data$sex),
      !is.na(.data$group_label)
    ) %>%
    dplyr::mutate(
      tissue = factor(.data$tissue, levels = tissues_to_plot),
      group_label = factor(.data$group_label, levels = timepoint_levels)
    )

  if (nrow(expression_long) == 0) {
    stop("No normalized expression found for ", feature_id, " / ", omic, call. = FALSE)
  }

  if (is.null(gene_name) && !is.null(feature_to_gene) &&
      all(c("feature_ID", "rat_gene_name") %in% colnames(feature_to_gene))) {
    gene_name <- feature_to_gene %>%
      dplyr::filter(.data$feature_ID == !!feature_id) %>%
      dplyr::pull(.data$rat_gene_name) %>%
      unique()

    gene_name <- gene_name[!is.na(gene_name) & gene_name != ""]
    gene_name <- if (length(gene_name) > 0) gene_name[[1]] else NULL
  }

  if (is.null(gene_name) || is.na(gene_name) || gene_name == "") {
    gene_name <- feature_id
  }

  if (is.null(timepoint_colors)) {
    if (exists("PARAM.TIMEPOINT_COLOR", inherits = TRUE)) {
      timepoint_colors <- get("PARAM.TIMEPOINT_COLOR", inherits = TRUE)
    } else {
      timepoint_colors <- c(
        "SED" = "#F7FCF5",
        "1w" = "#E5F5E0",
        "2w" = "#98BA9E",
        "4w" = "#4C7F5C",
        "8w" = "#00441B"
      )
    }
  }

  p_column <- if (use_adj_p) {
    "adj_p_value"
  } else {
    "p_value"
  }

  de_significance_raw <- lapply(tissues_to_plot, function(tissue_name) {

    if (!tissue_name %in% names(de_data_by_tissue)) {
      return(NULL)
    }

    if (!omic %in% names(de_data_by_tissue[[tissue_name]])) {
      return(NULL)
    }

    if (!"timewise" %in% names(de_data_by_tissue[[tissue_name]][[omic]])) {
      return(NULL)
    }

    de_table <- de_data_by_tissue[[tissue_name]][[omic]]$timewise
    needed_cols <- c("feature_ID", "sex", "comparison_group", p_column)

    if (!all(needed_cols %in% colnames(de_table))) {
      return(NULL)
    }

    de_table %>%
      dplyr::filter(.data$feature_ID == feature_id) %>%
      dplyr::transmute(
        tissue = tissue_name,
        sex = factor(
          tolower(as.character(.data$sex)),
          levels = c("female", "male"),
          labels = c("Female", "Male")
        ),
        group_label = factor(
          as.character(.data$comparison_group),
          levels = timepoint_levels
        ),
        de_pvalue = as.numeric(.data[[p_column]])
      )
  }) %>%
    dplyr::bind_rows()

  if (nrow(de_significance_raw) > 0) {
    de_significance <- de_significance_raw %>%
      dplyr::filter(!is.na(.data$group_label), .data$group_label != "SED") %>%
      dplyr::group_by(.data$tissue, .data$sex, .data$group_label) %>%
      dplyr::summarise(
        de_pvalue = min(.data$de_pvalue, na.rm = TRUE),
        .groups = "drop"
      ) %>%
      dplyr::mutate(
        tissue = factor(.data$tissue, levels = tissues_to_plot),
        group_label = factor(.data$group_label, levels = timepoint_levels),
        star_label = dplyr::case_when(
          is.na(.data$de_pvalue) ~ "",
          .data$de_pvalue <= p_cutoff ~ "*",
          TRUE ~ ""
        )
      ) %>%
      dplyr::filter(.data$star_label != "")
  } else {
    de_significance <- tibble::tibble(
      tissue = factor(character(), levels = tissues_to_plot),
      sex = factor(character(), levels = c("Female", "Male")),
      group_label = factor(character(), levels = timepoint_levels),
      de_pvalue = numeric(),
      star_label = character()
    )
  }

  expression_long <- expression_long %>%
    dplyr::mutate(
      tissue = factor(.data$tissue, levels = tissues_to_plot),
      group_label = factor(.data$group_label, levels = timepoint_levels)
    ) %>%
    dplyr::group_by(.data$tissue, .data$sex) %>%
    dplyr::mutate(
      sed_median = stats::median(
        .data$expression[.data$group_label == "SED"],
        na.rm = TRUE
      ),
      plot_expression = dplyr::if_else(
        center_to_sed & is.finite(.data$sed_median),
        .data$expression - .data$sed_median,
        .data$expression
      )
    ) %>%
    dplyr::ungroup()

  y_positions <- expression_long %>%
    dplyr::group_by(.data$tissue, .data$sex) %>%
    dplyr::summarise(
      y_max = max(.data$plot_expression, na.rm = TRUE),
      y_min = min(.data$plot_expression, na.rm = TRUE),
      .groups = "drop"
    ) %>%
    dplyr::mutate(
      y_range = dplyr::if_else(.data$y_max > .data$y_min, .data$y_max - .data$y_min, 1),
      star_y = .data$y_max + 0.10 * .data$y_range
    )

  if (nrow(de_significance) > 0) {
    de_significance <- de_significance %>%
      dplyr::left_join(y_positions, by = c("tissue", "sex")) %>%
      dplyr::mutate(
        tissue = factor(.data$tissue, levels = tissues_to_plot),
        group_label = factor(.data$group_label, levels = timepoint_levels)
      )
  } else {
    de_significance <- tibble::tibble(
      tissue = factor(character(), levels = tissues_to_plot),
      sex = factor(character(), levels = c("Female", "Male")),
      group_label = factor(character(), levels = timepoint_levels),
      star_y = numeric(),
      star_label = character()
    )
  }

  dodge_width <- 0.78
  box_width <- 0.62
  p_value_label <- ifelse(use_adj_p, "adj. p", "raw p")
  star_caption <- paste0("* ", p_value_label, " <= ", p_cutoff)

  # Keep blank labels for every observed box, including SED, so dodging uses
  # the same timepoint groups and box width as the abundance layer.
  star_plot_data <- expression_long %>%
    dplyr::distinct(.data$tissue, .data$sex, .data$group_label) %>%
    dplyr::left_join(
      de_significance,
      by = c("tissue", "sex", "group_label")
    ) %>%
    dplyr::mutate(
      star_label = dplyr::coalesce(.data$star_label, ""),
      star_y = dplyr::coalesce(.data$star_y, 0)
    )

  p <- ggplot2::ggplot(
    expression_long,
    ggplot2::aes(
      x = .data$tissue,
      y = .data$plot_expression,
      fill = .data$group_label,
      group = interaction(.data$tissue, .data$group_label)
    )
  )
  p <- p +
    ggplot2::geom_boxplot(
      width = box_width,
      outlier.shape = NA,
      color = "#2F3A43",
      linewidth = 0.28,
      position = ggplot2::position_dodge2(
        width = dodge_width,
        preserve = "single"
      )
    ) +
    ggplot2::geom_text(
      data = star_plot_data,
      ggplot2::aes(
        x = .data$tissue,
        y = .data$star_y,
        label = .data$star_label,
        group = interaction(.data$tissue, .data$group_label)
      ),
      inherit.aes = FALSE,
      position = ggplot2::position_dodge2(width = box_width, preserve = "single"),
      size = 2.2,
      fontface = "bold",
      color = "#1F2937"
    ) +
    ggplot2::facet_wrap(
      ~sex,
      nrow = 1,
      scales = "free_y",
      drop = FALSE
    ) +
    ggplot2::scale_x_discrete(
      drop = FALSE,
      expand = ggplot2::expansion(add = rep(if (compact_width) 0.43 else 0.55, 2))
    ) +
    ggplot2::scale_fill_manual(
      values = timepoint_colors[timepoint_levels],
      breaks = timepoint_levels,
      drop = FALSE
    ) +
    ggplot2::theme_bw(base_size = 7) +
    ggplot2::theme(
      strip.background = ggplot2::element_blank(),
      strip.text = ggplot2::element_text(face = "bold", size = 7.5),
      legend.position = "bottom",
      legend.title = ggplot2::element_blank(),
      legend.text = ggplot2::element_text(size = 6.5),
      legend.key.size = grid::unit(0.22, "inches"),
      plot.title = ggplot2::element_text(face = "bold", size = 8.5),
      plot.caption = ggplot2::element_text(
        size = 5.8,
        color = "#4B5563",
        hjust = 1
      ),
      axis.text.x = ggplot2::element_text(
        size = 6.6,
        face = "bold",
        angle = 0
      ),
      axis.text.y = ggplot2::element_text(size = 6.5),
      axis.title.y = ggplot2::element_text(size = 7),
      panel.grid.major.x = ggplot2::element_blank(),
      panel.grid.minor = ggplot2::element_blank(),
      panel.spacing = grid::unit(0.38, "lines"),
      plot.margin = ggplot2::margin(3, 3, 3, 3)
    ) +
    ggplot2::labs(
      title = paste0(gene_name, " (", omic, ")"),
      x = NULL,
      y = ifelse(
        center_to_sed,
        "Change vs SED median",
        "Normalized abundance"
      ),
      fill = NULL,
      caption = star_caption
    )

  if (compact_width) {
    p <- p + ggplot2::theme(
      legend.key.width = grid::unit(0.14, "inches"),
      legend.key.height = grid::unit(0.16, "inches"),
      legend.spacing.x = grid::unit(0.02, "inches"),
      panel.spacing = grid::unit(0.2, "lines")
    )
  }

  output_file <- NULL

  if (!is.null(output_folder)) {
    dir.create(output_folder, recursive = TRUE, showWarnings = FALSE)

    file_stub <- paste(gene_name, omic, sep = "_")
    file_stub <- gsub("[^A-Za-z0-9_\\-]+", "_", file_stub)
    output_file <- file.path(output_folder, paste0(file_stub, ".png"))

    ggplot2::ggsave(
      filename = output_file,
      plot = p,
      width = output_width,
      height = output_height,
      dpi = 400
    )
  }

  invisible(list(
    plot = p,
    expression_long = expression_long,
    de_significance = de_significance,
    output_file = output_file
  ))
}

#' Plot Cardiac–Other-Tissue Feature Alignment Examples
#'
#' @description
#' Resolves curated gene/omic pairs to available feature IDs, then calls
#' `plot_cross_tissue_feature_timepoint_boxplot()` to save one normalized
#' abundance panel per pair. Examples can illustrate any biological program.
#' All examples compare HEART with SKMGN by default. Additional peripheral
#' tissues are included only when explicitly requested.
#'
#' @param gene_omics Data frame with `gene` and `omic` columns; curated examples
#'   are defined in `PARAM.CARDIAC_OTHER_TISSUES_FEATURES_ALIGNMENT_EXAMPLES`.
#' @param output_dir Directory for individual PNG panels.
#' @param norm_data_by_tissue Named list of normalized data lists. If NULL,
#'   uses `list_norm_data` for HEART and `list_norm_data_<TISSUE>` for requested
#'   peripheral tissues from the calling environment.
#' @param de_data_by_tissue Named list of DE-result lists. If NULL, uses
#'   `list_de_test` for HEART and `list_de_test_<TISSUE>` for requested tissues.
#' @param PHENO Phenotype table; NULL uses `PHENO` from the caller.
#' @param feature_to_gene Feature annotation table; NULL uses `feature_to_gene`
#'   from the caller.
#' @param tissues Peripheral tissues to compare with HEART.
#' @param p_cutoff Significance threshold for star annotations.
#' @param use_adj_p Use adjusted p-values when TRUE; otherwise raw p-values.
#' @param individual_width Width of each PNG in inches.
#' @param individual_height Height of each panel in inches.
#' @param compact_width Use compact horizontal spacing in the shared boxplot
#'   function, preserving text sizes.
#'
#' @details
#' When several feature IDs match a gene/omic pair, prioritizes availability
#' across the requested tissues, then mapping priority and feature ID. Warns
#' when choosing among multiple candidates. Tissue colors, significance stars
#' and plot styling are supplied by the shared boxplot function.
#'
#' @param overwrite Explicitly redraw saved examples; otherwise only missing panels are drawn.
#' @return Invisibly, `output_files` for all requested examples; includes
#'   `plot_results` and `resolved_features` when panels are drawn.
#' @md
plot_cardiac_other_tissues_features_alignment_examples <- function(
    gene_omics,
    output_dir,
    norm_data_by_tissue = NULL,
    de_data_by_tissue = NULL,
    PHENO = NULL,
    feature_to_gene = NULL,
    tissues = "SKMGN",
    p_cutoff = 0.01,
    use_adj_p = FALSE,
    individual_width = 2.4,
    individual_height = 2.35,
    compact_width = FALSE,
    overwrite = FALSE
) {
  required_gene_omic_columns <- c("gene", "omic")
  missing_gene_omic_columns <- setdiff(
    required_gene_omic_columns,
    colnames(gene_omics)
  )

  if (length(missing_gene_omic_columns) > 0) {
    stop(
      "`gene_omics` is missing required columns: ",
      paste(missing_gene_omic_columns, collapse = ", "),
      call. = FALSE
    )
  }

  canonical_omic <- function(x) {
    x <- as.character(x)
    x_lower <- tolower(x)

    dplyr::case_when(
      x %in% names(PARAM.OMIC_NAME) ~ x,
      x %in% unname(PARAM.OMIC_NAME) ~ names(PARAM.OMIC_NAME)[
        match(x, unname(PARAM.OMIC_NAME))
      ],
      x_lower %in% c("rna", "transcript", "transcripts", "transcriptomic", "transcriptomics") ~ "Transcriptomic",
      x_lower %in% c("protein", "proteins", "proteomic", "proteomics", "prot-pr") ~ "Proteomic",
      x_lower %in% c("phosphorylation", "phosphosite", "phosphosites") ~ "Phosphorylation",
      x_lower %in% c("acetylation", "acetylation site", "acetylation sites") ~ "Acetylation",
      TRUE ~ x
    )
  }

  gene_omics$omic <- canonical_omic(gene_omics$omic)

  output_files <- file.path(output_dir, paste0(
    gsub("[^A-Za-z0-9_\\-]+", "_", paste(gene_omics$gene, gene_omics$omic, sep = "_")), ".png"
  ))
  pending <- isTRUE(overwrite) | !file.exists(output_files)
  if (!any(pending)) return(invisible(list(output_files = output_files)))
  gene_omics <- gene_omics[pending, , drop = FALSE]

  # 1. Obtain normalized data, DE results and annotations from the caller.

  caller_env <- parent.frame()


  if (is.null(PHENO)) {
    PHENO <- get_required_object("PHENO", envir = caller_env)
  }

  if (is.null(feature_to_gene)) {
    feature_to_gene <- get_required_object("feature_to_gene", envir = caller_env)
  }

  # Resolve only requested tissue objects; HEART uses the unsuffixed names.
  tissues <- unique(toupper(tissues))
  requested_tissues <- unique(c("HEART", tissues))
  tissue_objects <- function(prefix) {
    stats::setNames(lapply(requested_tissues, function(tissue) {
      suffix <- if (tissue == "HEART") "" else paste0("_", tissue)
      get_required_object(paste0(prefix, suffix), envir = caller_env)
    }), requested_tissues)
  }

  if (is.null(norm_data_by_tissue)) {
    norm_data_by_tissue <- tissue_objects("list_norm_data")
  }
  if (is.null(de_data_by_tissue)) {
    de_data_by_tissue <- tissue_objects("list_de_test")
  }

  # 2. Validate feature annotations and standardize their molecular layers.
  required_feature_columns <- c("feature_ID", "rat_gene_name", "Omic")
  missing_feature_columns <- setdiff(
    required_feature_columns,
    colnames(feature_to_gene)
  )

  if (length(missing_feature_columns) > 0) {
    stop(
      "`feature_to_gene` is missing required columns: ",
      paste(missing_feature_columns, collapse = ", "),
      call. = FALSE
    )
  }

  feature_map <- feature_to_gene

  if (!"human_gene_name" %in% colnames(feature_map)) {
    feature_map$human_gene_name <- NA_character_
  }

  if (!"mapping_priority" %in% colnames(feature_map)) {
    feature_map$mapping_priority <- Inf
  }

  feature_map <- feature_map %>%
    dplyr::mutate(
      feature_ID = as.character(.data$feature_ID),
      rat_gene_name = as.character(.data$rat_gene_name),
      human_gene_name = as.character(.data$human_gene_name),
      omic = canonical_omic(.data$Omic),
      rat_gene_key = toupper(.data$rat_gene_name),
      human_gene_key = toupper(.data$human_gene_name)
    )

  # 3. Resolve each gene/omic pair to the best available feature ID.
  feature_available <- function(feature_id, omic, tissues) {
    vapply(
      tissues,
      function(tissue_name) {
        tissue_name %in% names(norm_data_by_tissue) &&
          omic %in% names(norm_data_by_tissue[[tissue_name]]) &&
          feature_id %in% rownames(norm_data_by_tissue[[tissue_name]][[omic]])
      },
      logical(1)
    )
  }

  resolve_feature <- function(gene, omic) {

    omic <- canonical_omic(omic)
    gene_key <- toupper(as.character(gene))

    peripheral_tissues <- tissues

    tissues_to_check <- unique(c("HEART", peripheral_tissues))

    candidates <- feature_map %>%
      dplyr::filter(
        .data$omic == !!omic,
        .data$rat_gene_key == !!gene_key |
          .data$human_gene_key == !!gene_key
      ) %>%
      dplyr::rowwise() %>%
      dplyr::mutate(
        available_in = paste(
          tissues_to_check[
            feature_available(.data$feature_ID, omic, tissues_to_check)
          ],
          collapse = ","
        ),
        n_available_tissues = sum(
          feature_available(.data$feature_ID, omic, tissues_to_check)
        )
      ) %>%
      dplyr::ungroup() %>%
      dplyr::filter(.data$n_available_tissues > 0) %>%
      dplyr::arrange(
        dplyr::desc(.data$n_available_tissues),
        .data$mapping_priority,
        .data$feature_ID
      ) %>%
      dplyr::distinct(.data$feature_ID, .keep_all = TRUE)

    if (nrow(candidates) == 0) {
      stop(
        "No available feature ID found for ", gene, " / ", omic, " in normalized data.",
        call. = FALSE
      )
    }

    if (nrow(candidates) > 1) {
      warning(
        "Multiple feature IDs found for ", gene, " / ", omic, "; using ",
        candidates$feature_ID[[1]],
        ".",
        call. = FALSE
      )
    }

    candidates %>%
      dplyr::slice_head(n = 1) %>%
      dplyr::transmute(
        gene = as.character(gene),
        omic = !!omic,
        feature_id = .data$feature_ID,
        rat_gene_name = .data$rat_gene_name,
        human_gene_name = .data$human_gene_name,
        peripheral_tissues = list(peripheral_tissues),
        available_in = .data$available_in
      )
  }

  resolved_features <- purrr::map2_dfr(
    gene_omics$gene,
    gene_omics$omic,
    resolve_feature
  )

  # 4. Reuse the shared timepoint boxplot for each resolved example.
  dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

  plot_results <- purrr::pmap(
    resolved_features,
    function(gene, omic, feature_id, rat_gene_name, human_gene_name,
             peripheral_tissues, available_in) {
      plot_cross_tissue_feature_timepoint_boxplot(
        feature_id = feature_id,
        tissues = peripheral_tissues,
        norm_data_by_tissue = norm_data_by_tissue,
        de_data_by_tissue = de_data_by_tissue,
        PHENO = PHENO,
        feature_to_gene = feature_to_gene,
        omic = omic,
        gene_name = gene,
        p_cutoff = p_cutoff,
        use_adj_p = use_adj_p,
        output_folder = output_dir,
        output_width = individual_width,
        output_height = individual_height,
        compact_width = compact_width
      )
    }
  )

  invisible(list(
    plot_results = plot_results,
    resolved_features = resolved_features,
    output_files = output_files
  ))
}

#' Plot Cross-Tissue ECM Endpoint Dumbbell with Omic Row Tiles
#'
#' @description
#' Resolves curated ECM genes to selected transcript/protein feature IDs and
#' compares endpoint log2FC in HEART and one peripheral tissue, faceted by sex.
#' A narrow omic-colored tile between each gene label and the first panel
#' identifies its molecular layer; gene labels omit omic suffixes.
#'
#' @param genes Explicit gene symbols in desired display order.
#' @param list_de_heart HEART DE list; NULL uses `list_de_test` from the caller.
#' @param list_de_muscle Peripheral DE list; NULL uses `list_de_test_SKMGN`.
#' @param feature_to_gene Feature annotation table; NULL uses the caller's table.
#' @param selected_features_tbl Optional selected-feature table; NULL uses
#'   `selected_features` from the caller when available.
#' @param restrict_to_selected_features Restrict to selected feature IDs when TRUE.
#' @param omic Molecular layers to include, using raw or display names.
#' @param muscle_tissue Peripheral tissue label; defaults to SKMGN.
#' @param timepoint Endpoint comparison group, such as `"8w"`.
#' @param p_cutoff Significance threshold for filled tissue points.
#' @param use_adj_p Use adjusted p-values when TRUE; otherwise raw p-values.
#' @param tissue_colors Named tissue palette for point outlines and fills.
#' @param output_dir Optional directory for the PNG; NULL returns without saving.
#' @param output_prefix PNG filename prefix.
#' @param order_by_male_average Order rows by mean male endpoint log2FC when TRUE.
#' @param show_same_direction_counts Retained sex-facet annotation option.
#' @param width,height PNG dimensions in inches; NULL height adapts to row count.
#' @param dpi PNG resolution.
#' @param omic_colors Raw-omic named palette for row tiles, from config/display.R.
#' @param gene_label_size Gene-label font size in points; NULL inherits the theme.
#'
#' @details
#' Tissue colors identify HEART and peripheral points; filled points meet the
#' selected significance cutoff. Omic tiles use a separate fill scale/legend
#' and sit outside the plotting area, leaving endpoint values and row order
#' unchanged. Repeated genes across molecular layers retain separate rows.
#'
#' @return Invisibly returns `plot`, `plot_data`, `resolved_features` and
#'   `output_files`.
#' @md
plot_cross_tissue_ecm_endpoint_dumbbell <- function(
    genes,
    list_de_heart = NULL,
    list_de_muscle = NULL,
    feature_to_gene = NULL,
    selected_features_tbl = NULL,
    restrict_to_selected_features = TRUE,
    omic = c("Transcriptomic", "Proteomic"),
    muscle_tissue = "SKMGN",
    timepoint = "8w",
    p_cutoff = 0.01,
    use_adj_p = FALSE,
    tissue_colors = PARAM.TISSUE_COLORS,
    output_dir = NULL,
    output_prefix = "ECM_8w_HEART_SKMGN_dumbbell",
    order_by_male_average = TRUE,
    show_same_direction_counts = TRUE,
    width = 4.8,
    height = NULL,
    dpi = 600,
    omic_colors = PARAM.OMIC_COLOR_CODE,
    gene_label_size = NULL
) {
  # 1. Resolve inputs and selected gene/omic feature IDs.

  caller_env <- parent.frame()


  if (is.null(list_de_heart)) {
    list_de_heart <- get_required_object("list_de_test", envir = caller_env)
  }

  if (is.null(list_de_muscle)) {
    list_de_muscle <- get_required_object("list_de_test_SKMGN", envir = caller_env)
  }

  if (is.null(feature_to_gene)) {
    feature_to_gene <- get_required_object("feature_to_gene", envir = caller_env)
  }

  if (is.null(selected_features_tbl) && exists("selected_features", envir = caller_env, inherits = TRUE)) {
    selected_features_tbl <- get("selected_features", envir = caller_env, inherits = TRUE)
  }

  canonical_omic <- function(x) {
    x <- as.character(x)
    x_lower <- tolower(x)

    dplyr::case_when(
      x %in% names(PARAM.OMIC_NAME) ~ x,
      x %in% unname(PARAM.OMIC_NAME) ~ names(PARAM.OMIC_NAME)[
        match(x, unname(PARAM.OMIC_NAME))
      ],
      x_lower %in% c("rna", "transcript", "transcripts", "transcriptomic", "transcriptomics") ~ "Transcriptomic",
      x_lower %in% c("protein", "proteins", "proteomic", "proteomics", "prot-pr") ~ "Proteomic",
      TRUE ~ x
    )
  }

  omic <- unique(vapply(omic, canonical_omic, character(1)))
  significance_column <- if (use_adj_p) {
    "adj_p_value"
  } else {
    "p_value"
  }

  required_feature_columns <- c("feature_ID", "rat_gene_name", "Omic")
  missing_feature_columns <- setdiff(
    required_feature_columns,
    colnames(feature_to_gene)
  )

  if (length(missing_feature_columns) > 0) {
    stop(
      "`feature_to_gene` is missing required columns: ",
      paste(missing_feature_columns, collapse = ", "),
      call. = FALSE
    )
  }

  feature_map <- feature_to_gene

  if (!"human_gene_name" %in% colnames(feature_map)) {
    feature_map$human_gene_name <- NA_character_
  }

  if (!"mapping_priority" %in% colnames(feature_map)) {
    feature_map$mapping_priority <- Inf
  }

  gene_table <- tibble::tibble(
    gene = as.character(genes),
    gene_order = seq_along(genes),
    gene_key = toupper(as.character(genes))
  )

  selected_feature_ids <- NULL
  if (restrict_to_selected_features) {
    if (is.null(selected_features_tbl)) {
      stop(
        "`restrict_to_selected_features = TRUE` requires `selected_features_tbl` ",
        "or a `selected_features` object in the calling environment.",
        call. = FALSE
      )
    }

    selected_feature_column <- intersect(
      c("feature_ID", "feature_id", "Feature_ID", "feature"),
      colnames(selected_features_tbl)
    )

    if (length(selected_feature_column) == 0) {
      stop(
        "`selected_features_tbl` must contain a feature ID column.",
        call. = FALSE
      )
    }

    selected_feature_ids <- unique(as.character(selected_features_tbl[[selected_feature_column[[1]]]]))
  }

  resolved_features <- feature_map %>%
    dplyr::mutate(
      feature_ID = as.character(.data$feature_ID),
      raw_omic = canonical_omic(.data$Omic),
      rat_gene_name = as.character(.data$rat_gene_name),
      human_gene_name = as.character(.data$human_gene_name),
      rat_gene_key = toupper(.data$rat_gene_name),
      human_gene_key = toupper(.data$human_gene_name)
    ) %>%
    dplyr::filter(.data$raw_omic %in% !!omic) %>%
    tidyr::pivot_longer(
      cols = c("rat_gene_key", "human_gene_key"),
      names_to = "gene_key_type",
      values_to = "gene_key"
    ) %>%
    dplyr::inner_join(gene_table, by = "gene_key") %>%
    dplyr::filter(
      is.null(selected_feature_ids) |
        .data$feature_ID %in% selected_feature_ids
    ) %>%
    dplyr::arrange(
      .data$gene_order,
      .data$mapping_priority,
      match(.data$raw_omic, omic),
      .data$feature_ID
    ) %>%
    dplyr::distinct(.data$feature_ID, .keep_all = TRUE) %>%
    dplyr::select(
      "gene", "gene_order", "feature_ID", "rat_gene_name", "human_gene_name",
      "raw_omic"
    )

  missing_genes <- setdiff(gene_table$gene, resolved_features$gene)

  if (length(missing_genes) > 0) {
    warning(
      "No ", omic, " feature ID found for: ",
      paste(missing_genes, collapse = ", "),
      ifelse(
        restrict_to_selected_features,
        " after selected-feature filtering",
        ""
      ),
      call. = FALSE
    )
  }

  if (nrow(resolved_features) == 0) {
    stop("No requested ECM features could be resolved to feature IDs.", call. = FALSE)
  }

  # 2. Extract endpoint values and significance for the paired tissues.
  extract_endpoint <- function(de_list, tissue_name) {

    dplyr::bind_rows(lapply(omic, function(omic_name) {
      if (!omic_name %in% names(de_list) || !"timewise" %in% names(de_list[[omic_name]])) {
        return(NULL)
      }

      de_table <- de_list[[omic_name]]$timewise
      required_de_columns <- c(
        "feature_ID", "sex", "comparison_group", "logFC",
        "p_value"
      )

      missing_de_columns <- setdiff(required_de_columns, colnames(de_table))
      if (length(missing_de_columns) > 0) {
        stop(
          "Missing DE columns for ", tissue_name, " / ", omic_name, ": ",
          paste(missing_de_columns, collapse = ", "),
          call. = FALSE
        )
      }

      if (!"adj_p_value" %in% colnames(de_table)) {
        de_table$adj_p_value <- NA_real_
      }

      de_table %>%
        dplyr::transmute(
          tissue = tissue_name,
          feature_ID = as.character(.data$feature_ID),
          raw_omic = omic_name,
          sex = tolower(as.character(.data$sex)),
          timepoint = as.character(.data$comparison_group),
          log2FC = as.numeric(.data$logFC),
          p_value = as.numeric(.data$p_value),
          adj_p_value = as.numeric(.data$adj_p_value)
        ) %>%
        dplyr::filter(
          .data$feature_ID %in% resolved_features$feature_ID,
          .data$timepoint == !!timepoint,
          .data$sex %in% c("female", "male"),
          !is.na(.data$log2FC)
        )
    })) %>%
      dplyr::mutate(
        significance_value = .data[[significance_column]],
        is_significant = !is.na(.data$significance_value) &
          .data$significance_value <= p_cutoff
      ) %>%
      dplyr::arrange(
        .data$feature_ID, .data$sex, .data$significance_value,
        dplyr::desc(abs(.data$log2FC))
      ) %>%
      dplyr::distinct(.data$feature_ID, .data$sex, .keep_all = TRUE)
  }

  plot_data <- dplyr::bind_rows(
    extract_endpoint(list_de_heart, "HEART"),
    extract_endpoint(list_de_muscle, muscle_tissue)
  ) %>%
    dplyr::group_by(.data$feature_ID, .data$raw_omic) %>%
    dplyr::filter(any(.data$tissue == muscle_tissue)) %>%
    dplyr::ungroup() %>%
    dplyr::inner_join(
      resolved_features,
      by = c("feature_ID", "raw_omic")
    ) %>%
    dplyr::group_by(.data$gene) %>%
    dplyr::mutate(
      has_multiple_layers = dplyr::n_distinct(.data$raw_omic) > 1,
      feature_label = dplyr::if_else(
        .data$has_multiple_layers,
        paste0(
          .data$gene,
          " (",
          dplyr::recode(
            .data$raw_omic,
            "Transcriptomic" = "RNA",
            "Proteomic" = "protein",
            .default = .data$raw_omic
          ),
          ")"
        ),
        .data$gene
      )
    ) %>%
    dplyr::ungroup() %>%
    dplyr::mutate(
      tissue = factor(.data$tissue, levels = c("HEART", muscle_tissue)),
      sex = factor(
        .data$sex,
        levels = c("female", "male"),
        labels = c("Female", "Male")
      ),
      point_fill_group = dplyr::if_else(
        .data$is_significant,
        as.character(.data$tissue),
        "Nonsignificant"
      )
    )

  if (nrow(plot_data) == 0) {
    stop("No endpoint values found for requested ECM genes.", call. = FALSE)
  }

  # 3. Preserve separate molecular-layer rows and the requested ordering.
  feature_levels <- plot_data %>%
    dplyr::distinct(
      .data$feature_label, .data$gene, .data$gene_order,
      .data$raw_omic
    ) %>%
    dplyr::arrange(
      .data$gene_order,
      match(.data$raw_omic, omic)
    ) %>%
    dplyr::pull(.data$feature_label)

  if (order_by_male_average) {
    male_feature_order <- plot_data %>%
      dplyr::filter(.data$sex == "Male") %>%
      dplyr::group_by(.data$feature_label) %>%
      dplyr::summarise(
        male_mean_log2FC = mean(.data$log2FC, na.rm = TRUE),
        .groups = "drop"
      ) %>%
      dplyr::arrange(.data$male_mean_log2FC) %>%
      dplyr::pull(.data$feature_label)

    feature_levels <- c(
      male_feature_order,
      setdiff(feature_levels, male_feature_order)
    )
  }

  plot_data <- plot_data %>%
    dplyr::mutate(
      feature_label = factor(.data$feature_label, levels = rev(feature_levels))
    )

  line_data <- plot_data %>%
    dplyr::group_by(.data$sex, .data$feature_label) %>%
    dplyr::filter(dplyr::n_distinct(.data$tissue) == 2) %>%
    dplyr::ungroup()

  same_direction_labels <- line_data %>%
    dplyr::group_by(.data$sex, .data$feature_label) %>%
    dplyr::summarise(
      same_direction = dplyr::n_distinct(sign(.data$log2FC)) == 1 &&
        !any(sign(.data$log2FC) == 0),
      .groups = "drop"
    ) %>%
    dplyr::group_by(.data$sex) %>%
    dplyr::summarise(
      n_same = sum(.data$same_direction, na.rm = TRUE),
      n_total = dplyr::n(),
      .groups = "drop"
    ) %>%
    dplyr::mutate(
      label = as.character(.data$sex)
    )

  sex_facet_labels <- stats::setNames(
    as.character(same_direction_labels$sex),
    as.character(same_direction_labels$sex)
  )

  if (show_same_direction_counts) {
    sex_facet_labels[as.character(same_direction_labels$sex)] <- same_direction_labels$label
  }

  sex_facet_levels <- unname(sex_facet_labels[c("Female", "Male")])

  plot_data <- plot_data %>%
    dplyr::mutate(
      sex_facet = factor(
        unname(sex_facet_labels[as.character(.data$sex)]),
        levels = sex_facet_levels
      )
    )

  line_data <- line_data %>%
    dplyr::mutate(
      sex_facet = factor(
        unname(sex_facet_labels[as.character(.data$sex)]),
        levels = sex_facet_levels
      )
    )

  current_tissue_colors <- tissue_colors[c("HEART", muscle_tissue)]
  missing_colors <- setdiff(c("HEART", muscle_tissue), names(current_tissue_colors))
  if (length(missing_colors) > 0) {
    current_tissue_colors <- c(
      current_tissue_colors,
      stats::setNames(scales::hue_pal()(length(missing_colors)), missing_colors)
    )
  }

  # 4. Prepare tiles outside the first panel and plain gene labels.
  row_annotation <- plot_data %>%
    dplyr::distinct(.data$feature_label, .data$gene, .data$raw_omic) %>%
    dplyr::mutate(sex_facet = factor(sex_facet_levels[1], levels = sex_facet_levels))
  shown_omics <- omic[omic %in% row_annotation$raw_omic]
  if (anyNA(omic_colors[shown_omics])) {
    stop("omic_colors must provide colors for: ", paste(shown_omics, collapse = ", "), call. = FALSE)
  }
  gene_labels <- stats::setNames(row_annotation$gene, as.character(row_annotation$feature_label))
  # Leave room for point outlines, then place tiles in the label margin.
  x_range <- range(c(0, plot_data$log2FC), na.rm = TRUE)
  x_span <- diff(x_range)
  if (x_span == 0) x_span <- 1
  x_limits <- x_range + c(-0.08, 0.08) * x_span
  tile_x <- x_limits[1] - 0.05 * x_span

  # 5. Draw the paired endpoints; use independent tissue and omic fill scales.
  p <- ggplot2::ggplot(
    plot_data,
    ggplot2::aes(x = .data$log2FC, y = .data$feature_label)
  ) +
    ggplot2::geom_vline(
      xintercept = 0,
      color = "#5A5A5A",
      linewidth = 0.35
    ) +
    ggplot2::geom_line(
      data = line_data,
      ggplot2::aes(group = interaction(.data$sex, .data$feature_label)),
      color = "#B4BAC1",
      linewidth = 0.55,
      alpha = 0.85
    ) +
    ggplot2::geom_point(
      ggplot2::aes(
        color = .data$tissue,
        fill = .data$point_fill_group
      ),
      shape = 21,
      size = 2.9,
      stroke = 0.85
    ) +
    ggplot2::scale_x_continuous(
      expand = ggplot2::expansion(mult = 0), breaks = scales::breaks_extended(n = 6)
    ) +
    ggplot2::coord_cartesian(xlim = x_limits, clip = "off") +
    ggplot2::facet_wrap(~sex_facet, nrow = 1) +
    ggplot2::scale_fill_manual(
      values = c(current_tissue_colors, "Nonsignificant" = "white"),
      drop = FALSE,
      guide = "none"
    ) +
    ggplot2::scale_color_manual(
      values = current_tissue_colors,
      breaks = c("HEART", muscle_tissue),
      drop = FALSE
    ) +
    ggnewscale::new_scale_fill() +
    ggplot2::geom_tile(
      data = row_annotation,
      ggplot2::aes(x = tile_x, y = .data$feature_label, fill = .data$raw_omic),
      width = 0.045 * x_span, height = 0.8,
      inherit.aes = FALSE
    ) +
    ggplot2::scale_fill_manual(
      name = "Omic", values = omic_colors, breaks = shown_omics,
      labels = unname(PARAM.OMIC_NAME[shown_omics])
    ) +
    ggplot2::scale_y_discrete(labels = gene_labels) +
    ggplot2::guides(
      color = ggplot2::guide_legend(order = 1),
      fill = ggplot2::guide_legend(order = 2)
    ) +
    ggplot2::theme_bw(base_size = 12) +
    ggplot2::theme(
      strip.text = ggplot2::element_text(face = "bold"),
      legend.position = "bottom",
      legend.box = "vertical",
      legend.text = ggplot2::element_text(size = 8),
      legend.key.size = grid::unit(3, "mm"),
      legend.spacing.y = grid::unit(1, "mm"),
      axis.text.y = ggplot2::element_text(
        size = gene_label_size,
        margin = ggplot2::margin(r = 3.5, unit = "mm")
      ),
      axis.ticks.y = ggplot2::element_blank(),
      legend.title = ggplot2::element_text(face = "bold", size = 8),
      panel.grid.major.y = ggplot2::element_blank(),
      panel.grid.minor = ggplot2::element_blank(),
      plot.title = ggplot2::element_text(face = "bold", size = 10.5)
    ) +
    ggplot2::labs(
      title = paste0("ECM remodeling at ", timepoint, "\nHEART–", muscle_tissue, " comparison"),
      x = paste0(timepoint, " log2FC"),
      y = NULL,
      color = "Tissue"
    )

  # 6. Save only the PNG and return the paired values for exploration.
  output_files <- list(plot = NA_character_)

  if (!is.null(output_dir)) {
    dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

    output_files$plot <- file.path(output_dir, paste0(output_prefix, ".png"))

    if (is.null(height)) {
      height <- max(3.2, 1.75 + 0.28 * dplyr::n_distinct(plot_data$feature_label))
    }

    ggplot2::ggsave(
      filename = output_files$plot,
      plot = p,
      width = width,
      height = height,
      dpi = dpi
    )
  }

  invisible(list(
    plot = p,
    plot_data = plot_data,
    resolved_features = resolved_features,
    output_files = output_files
  ))
}
