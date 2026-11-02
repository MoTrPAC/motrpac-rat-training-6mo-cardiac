# Mofa Samples
# Reusable calculations and plotting; display selections are supplied by analysis callers.

#' Extract and Orient MOFA Sample Loadings
#'
#' @description
#' Extract scaled loadings, join model sample metadata, clean sample identifiers,
#' and apply the configured factor signs. Reuse the saved table when permitted.
#'
#' @details
#' The existing TSV is reused without checking the model or factor signs; set
#' `overwrite = TRUE` after changing either. This workflow removes the leading
#' MOFA sample-ID prefix and encodes training weeks as 0, 1, 2, 4, and 8.
#'
#' @param model Trained MOFA object with sample metadata including `sample`, `group`, and `Training`.
#' @param factors_to_flip Character vector of factors whose loading signs should be inverted.
#' @param outfile TSV path used to save and reload the cleaned loadings.
#' @param overwrite Logical; recompute the loadings when TRUE; otherwise require and read the saved TSV.
#'
#' @return A data frame with cleaned sample IDs, factor loadings, sex, and training groups.
#' @md
get_samples_loadings <- function(model,
                                 factors_to_flip,
                                 outfile,
                                 overwrite = FALSE) {
  read_or_compute_analysis_table(
    path = outfile,
    overwrite = overwrite,
    compute = function() {
      # 1. Extract the samples loadings (as a tidy dataframe)
      myFactors <- get_factors(model, factors = "all", scale = TRUE, as.data.frame = TRUE)

      # 2. Join sample information
      # Accessing metadata directly ensures synchronization with the model state
      metadata <- model@samples_metadata
      myFactors <- left_join(myFactors, metadata)

      # 3. Remove the 'x' put by MOFA before the samples ID
      myFactors$sample <- substring(myFactors$sample, 2)

      # 4. Standardize column names for downstream consistency
      colnames(myFactors)[colnames(myFactors) == "sample"] <- "Sample"
      colnames(myFactors)[colnames(myFactors) == "group"] <- "Sex"
      colnames(myFactors)[colnames(myFactors) == "Training"] <- "group"

      # 5. Drop unnecessary columns (Cleaning step)
      myFactors$Training_warped <- NULL
      myFactors$group <- as.factor(as.character(myFactors$group))

      # 6. Flip the samples loadings for biological accuracy
      myFactors$value <- ifelse(myFactors$factor %in% factors_to_flip,
        -myFactors$value,
        myFactors$value
      )
      myFactors
    }
  )
}

#' Plot Sex-Specific Factor Z-Score Trajectories
#'
#' @description
#' Standardize loadings against the SED mean and SD within each factor and sex,
#' and plot median trajectories with optional interquartile ribbons.
#' A missing or zero SED SD produces missing z-scores.
#'
#' @param myFactors Sample-loading table from `get_samples_loadings()` with `Sample`, `Sex`, `factor`, `group`, and `value` columns.
#' @param female_color Color for female lines and ribbons.
#' @param male_color Color for male lines and ribbons.
#' @param factors_order Optional factor names defining facet order.
#' @param show_ribbon Logical; display interquartile ribbons.
#' @param ribbon_alpha Ribbon opacity between 0 and 1.
#' @param line_width Trajectory line width passed to `geom_line()`.
#' @param point_size Point size passed to `geom_point()`.
#' @param facet_scales Facet scale mode passed to `facet_wrap()`, usually `"fixed"` or `"free_y"`.
#' @param y_breaks Numeric vector of z-score axis breaks.
#' @param pseudo_log_base Base of the pseudo-log y-axis transformation.
#' @param output_file Optional PNG path; `NULL` skips file export.
#'
#' @return A ggplot object; optionally also writes a PNG.
#' @md
plot_factor_z_trajectories <- function(
  myFactors,
  female_color = "#E377C2",
  male_color = "#1F78B4",
  factors_order = NULL,
  show_ribbon = TRUE,
  ribbon_alpha = 0.5,
  line_width = 1.2,
  point_size = 2,
  facet_scales = "fixed",
  y_breaks = c(-50, -20, -10, -5, -2, -1, 0, 1, 2, 5, 10, 20, 50),
  pseudo_log_base = 10,
  output_file = NULL
) {
  # 1. Map groups to numeric time + labels
  # This ensures the X-axis is spaced according to actual weeks (0, 1, 2, 4, 8)

  df <- myFactors %>%
    mutate(
      Sex = as.character(Sex),
      factor = as.character(factor),
      value = as.numeric(value),
      group_chr = as.character(group),
      # Logical mapping to human-readable labels and numeric weeks
      group_lab = case_match(group_chr,
        "0" ~ "SED",
        "1" ~ "1w",
        "2" ~ "2w",
        "4" ~ "4w",
        "8" ~ "8w",
        .default = NA_character_
      ),
      group_lab = factor(group_lab, levels = c("SED", "1w", "2w", "4w", "8w")),
      x_num = case_match(as.character(group_lab),
        "SED" ~ 0,
        "1w" ~ 1,
        "2w" ~ 2,
        "4w" ~ 4,
        "8w" ~ 8,
        .default = NA_real_
      )
    ) %>%
    filter(Sex %in% c("female", "male"))

  if (!is.null(factors_order)) {
    df$factor <- factor(df$factor, levels = factors_order)
  }

  # 2. SED-anchored z-score per (sex, factor)
  # Standardize each sex independently relative to its own sedentary baseline
  df_z <- df %>%
    group_by(Sex, factor) %>%
    mutate(
      sed_mean = mean(value[group_lab == "SED"], na.rm = TRUE),
      sed_sd   = sd(value[group_lab == "SED"], na.rm = TRUE),
      # Avoid division by zero/NA for factors with no variance in SED
      sed_sd   = ifelse(is.na(sed_sd) | sed_sd == 0, NA_real_, sed_sd),
      z        = (value - sed_mean) / sed_sd
    ) %>%
    ungroup()

  # 3. Statistical Summary (Median/IQR)
  df_sum <- df_z %>%
    group_by(Sex, factor, x_num, group_lab) %>%
    summarise(
      med = median(z, na.rm = TRUE),
      q25 = quantile(z, 0.25, na.rm = TRUE),
      q75 = quantile(z, 0.75, na.rm = TRUE),
      .groups = "drop"
    ) %>%
    mutate(
      Sex = factor(Sex, levels = c("female", "male"))
    )

  # 4. Plotting
  p <- ggplot(df_sum, aes(x = x_num, y = med, group = Sex, color = Sex)) +
    geom_hline(yintercept = 0, color = "grey55", linewidth = 0.4) +
    # Conditional ribbon rendering
    {
      if (show_ribbon) {
        geom_ribbon(
          aes(ymin = q25, ymax = q75, fill = Sex),
          alpha = ribbon_alpha,
          color = NA
        )
      }
    } +
    geom_line(linewidth = line_width) +
    geom_point(size = point_size) +
    facet_wrap(~factor, nrow = 1, scales = facet_scales) +
    # Use actual weeks for chronological spacing
    scale_x_continuous(
      breaks = c(0, 1, 2, 4, 8),
      labels = c("SED", "1w", "2w", "4w", "8w")
    ) +
    scale_y_continuous(
      trans  = scales::pseudo_log_trans(base = pseudo_log_base),
      breaks = y_breaks,
      labels = function(x) format(x, trim = TRUE)
    ) +
    scale_color_manual(values = c("female" = female_color, "male" = male_color)) +
    scale_fill_manual(values = c("female" = female_color, "male" = male_color)) +
    labs(
      title = "Standardized factor trajectories (z vs SED) — female vs male",
      x = "Weeks of physical exercise",
      y = "Z-score vs SED",
      color = "Sex",
      fill = "Sex"
    ) +
    theme_classic(base_size = 14) +
    theme(
      strip.text = element_text(face = "bold"),
      strip.background = element_rect(fill = "white", color = "black", linewidth = 0.8),
      panel.grid.major.y = element_line(color = "grey92", linewidth = 0.4),
      axis.line = element_line(color = "grey50"),
      legend.position = "bottom"
    ) +
    theme(
      axis.text.x = element_text(angle = 45, hjust = 1, vjust = 1, size = 10)
    )
  if (!is.null(output_file)) {
    png(output_file, units = "in", width = 12, height = 4, res = 600)
    plot(p)
    dev.off()
  }
  return(p)
}

#' Plot Factor Loadings by Timepoint and Sex
#'
#' @description
#' Arrange female and male loading boxplots in rows and annotate nominal
#' Wilcoxon rank-sum comparisons of each exercise timepoint against SED.
#'
#' @details
#' Bracket labels use unadjusted p-values (* <= 0.05, ** <= 0.01, *** <= 0.001).
#' The separate pairwise-statistics workflow provides BH-adjusted comparisons.
#'
#' @param myFactors Sample-loading table from `get_samples_loadings()` with `Sample`, `Sex`, `factor`, `group`, and `value` columns.
#' @param factors_to_plot Ordered factor names to include in the panels.
#' @param output_path Optional PNG path; `NULL` skips file export.
#'
#' @return A patchwork object; optionally also writes a PNG.
#' @md
plot_samples_loadings_boxplot <- function(myFactors,
                                          factors_to_plot = paste0("Factor", 1:7),
                                          output_path = NULL) {
  # 1. Standardize column types and levels
  # This ensures robust matching inside the nested loops
  myFactors$group <- as.character(myFactors$group)
  all_plots <- list()

  # 2. Iterate through each factor and sex to build individual plot panels
  for (f in unique(myFactors$factor)) {
    for (s in unique(myFactors$Sex)) {
      subdf <- myFactors %>% filter(factor == f, Sex == s)
      if (nrow(subdf) == 0) next

      # 3. Perform Wilcoxon Rank Sum tests comparing each timepoint back to SED (0)
      group_levels <- sort(unique(subdf$group))
      stats_df <- lapply(group_levels[group_levels != "0"], function(g) {
        test <- wilcox.test(value ~ group, data = subdf %>% filter(group %in% c("0", g)))
        data.frame(group1 = "0", group2 = g, p = test$p.value)
      }) %>% bind_rows()

      # 4. Calculate vertical positions and labels for significance brackets
      ymax <- max(subdf$value, na.rm = TRUE)

      stats_df <- stats_df %>%
        filter(p <= 0.05) %>%
        mutate(
          label = case_when(p <= 0.001 ~ "***", p <= 0.01 ~ "**", p <= 0.05 ~ "*"),
          x = match(group1, levels(factor(subdf$group))),
          xend = match(group2, levels(factor(subdf$group))),
          rank = row_number(),
          y = ymax + 0.05 * rank * ymax
        )
      # 5. Assign sex-specific color gradients (Blue for males, Purple/Pink for females)
      if (s == "male") {
        custom_colors <- c("0" = "#dbe9f6", "1" = "#a7cbe3", "2" = "#73a9cf", "4" = "#4682b4", "8" = "#2b5d8c")
      } else {
        custom_colors <- c("0" = "#f2d7d9", "1" = "#e7bfc6", "2" = "#d1a3b0", "4" = "#b785aa", "8" = "#8c6798")
      }

      # 6. Initialize ggplot with boxplots, jittered points, and custom x-axis labels
      p <- ggplot(subdf, aes(x = group, y = value, fill = group)) +
        geom_boxplot(outlier.shape = NA, alpha = 0.7) +
        geom_jitter(width = 0.2, size = 1, alpha = 0.5) +
        scale_fill_manual(values = custom_colors) +
        scale_x_discrete(labels = c("0" = "SED", "1" = "1w", "2" = "2w", "4" = "4w", "8" = "8w")) +
        theme_minimal() +
        labs(title = paste0(f), x = "Group (timepoint)", y = "Sample loadings") +
        theme(
          legend.position = "none",
          axis.text.x = element_text(angle = 45, hjust = 1)
        )

      # 7. Add statistical segments and asterisks for p <= 0.05 results
      if (nrow(stats_df) > 0) {
        p <- p +
          geom_segment(data = stats_df, aes(x = x, xend = xend, y = y, yend = y), inherit.aes = FALSE) +
          geom_text(
            data = stats_df, aes(x = (x + xend) / 2, y = y - 0.02 * ymax, label = label),
            size = 6, vjust = 0, inherit.aes = FALSE
          )
      }

      all_plots[[paste(f, s, sep = "_")]] <- p
    }
  }
  # 8. Organize and stack plots by sex (Females top, Males bottom) using patchwork
  female_plots <- all_plots[paste0(factors_to_plot, "_female")]
  male_plots <- all_plots[paste0(factors_to_plot, "_male")]

  combined_plot <- wrap_plots(c(female_plots, male_plots), ncol = length(factors_to_plot)) +
    plot_layout(guides = "collect") +
    plot_annotation(title = "Sample weights per factor and sex", subtitle = "Top: Female, Bottom: Male")

  # 9. Export the finalized multi-panel figure to PNG if a path is provided
  if (!is.null(output_path)) {
    png(output_path, units = "in", width = 12, height = 6, res = 600)
    print(combined_plot)
    dev.off()
  }

  return(combined_plot)
}

#' Build a Matrix of Median Factor Trajectories
#'
#' @description
#' Standardize loadings relative to SED within each factor and sex, then
#' aggregate median z-scores by training timepoint. A zero SED SD uses a
#' denominator of 1; a missing SD remains missing.
#'
#' @param myFactors Sample-loading table from `get_samples_loadings()` with `Sample`, `Sex`, `factor`, `group`, and `value` columns.
#'
#' @return A numeric matrix with chronologically ordered timepoint rows and `Factor_Sex` columns.
#' @md
get_trajectory_matrix <- function(myFactors) {
  # 1. Calculate SED-anchored Z-scores for each sample loading
  # Standardizes each sex and factor independently based on the sedentary (0) group
  df_sum <- myFactors %>%
    mutate(group_chr = as.character(group)) %>%
    group_by(factor, Sex) %>%
    mutate(
      sed_mean = mean(value[group_chr == "0"], na.rm = TRUE),
      sed_sd   = sd(value[group_chr == "0"], na.rm = TRUE),
      value_z  = (value - sed_mean) / ifelse(sed_sd == 0, 1, sed_sd)
    ) %>%
    # 2. Compute median Z-scores per experimental group
    # Aggregates individual sample Z-scores into a single representative value for each condition
    group_by(Sex, factor, group) %>%
    summarise(med_z = median(value_z, na.rm = TRUE), .groups = "drop")

  # 3. Transform summarized data into a wide-format matrix
  # Timepoints are arranged numerically as rows; Factors/Sex identifiers serve as columns
  mat <- df_sum %>%
    mutate(id = paste(factor, Sex, sep = "_")) %>%
    dplyr::select(id, group, med_z) %>%
    pivot_wider(names_from = id, values_from = med_z) %>%
    arrange(as.numeric(as.character(group))) %>%
    column_to_rownames("group") %>%
    as.matrix()

  return(mat)
}

#' Cluster Temporal Factor Trajectories
#'
#' @description
#' Cluster trajectory correlations using average linkage and distance 1 - r
#' (or 1 - abs(r)), and draw a dendrogram with sex-colored leaf labels.
#'
#' @param traj_mat Numeric trajectory matrix from `get_trajectory_matrix()`.
#' @param sex_filter Sex subset: `"both_sex"`, `"female"`, or `"male"`.
#' @param female_color Color for female leaves and labels.
#' @param male_color Color for male leaves and labels.
#' @param cut_r Correlation cutoff(s) marked with dashed lines; `NULL` omits them.
#' @param corr_method Correlation method passed to `cor()`.
#' @param use_abs_r Logical; cluster absolute correlations when `TRUE`.
#' @param main_title Optional plot title; `NULL` derives a title from the sex subset.
#' @param cex_labels Base-graphics expansion factor for leaf labels.
#' @param lwd_tree Line width for branches and leaf edges.
#' @param horiz Logical; draw horizontally when `TRUE`, vertically otherwise.
#' @param show_legend Logical; show the sex legend for the combined-sex plot.
#' @param show_corr_axis Logical; label the clustering-distance axis as correlations.
#' @param r_ticks Numeric correlation values to mark on that axis.
#' @param label_offset_frac Leaf-label offset as a fraction of the clustering-distance axis range.
#' @param output_dir Optional PNG directory; filenames include the sex subset.
#' @param width,height PNG dimensions in inches; defaults are 5 and 5.
#'
#' @return Invisibly, a list with `hclust`, `dend`, and `anno`; draws on the active device.
#' @md
plot_trend_correlation_dendrogram <- function(
  traj_mat,
  sex_filter = "both_sex",
  female_color = "#E377C2",
  male_color = "#1F78B4",
  cut_r = 0.8,
  corr_method = "pearson",
  use_abs_r = FALSE,
  main_title = NULL,
  cex_labels = 0.9,
  lwd_tree = 2,
  horiz = TRUE,
  show_legend = TRUE,
  show_corr_axis = TRUE,
  r_ticks = c(0, 0.2, 0.4, 0.6, 0.8, 1.0),
  label_offset_frac = 0.03,
  output_dir = NULL,
  width = 5,
  height = 5
) {
  # 1. Internal Subsetting
  # Filters the trajectory matrix columns based on the requested sex filter
  all_ids <- colnames(traj_mat)
  selected_ids <- switch(sex_filter,
    "both_sex" = all_ids,
    "male"     = all_ids[grepl("_male$", all_ids)],
    "female"   = all_ids[grepl("_female$", all_ids)],
    stop("sex_filter must be 'both_sex', 'male', or 'female'")
  )

  if (length(selected_ids) < 2) stop("Not enough factors found for the selected sex filter.")

  # 2. Compute Correlation and Hierarchical Clustering
  # Transforms the trajectory data into a similarity-based distance matrix for clustering
  sub_mat <- traj_mat[, selected_ids, drop = FALSE]
  mat <- as.matrix(cor(sub_mat, method = corr_method))

  if (is.null(main_title)) {
    main_title <- paste("Clustered temporal signatures -", tools::toTitleCase(sex_filter))
  }

  anno_df <- tibble(ID = colnames(mat)) %>%
    tidyr::separate(ID, into = c("Factor", "Sex"), sep = "_", remove = FALSE)

  sex_cols <- c("female" = female_color, "male" = male_color)

  sim <- if (use_abs_r) abs(mat) else mat
  hc <- hclust(as.dist(1 - sim), method = "average")
  dend <- as.dendrogram(hc)

  # 3. Dendrogram Styling and Customization
  # Assigns sex-specific colors and line widths to the dendrogram branches and leaves
  leaf_order <- order.dendrogram(dend)
  anno_ord <- anno_df[leaf_order, , drop = FALSE]
  sex_vec <- tolower(anno_ord$Sex)
  factor_num <- gsub("^Factor", "", anno_ord$Factor)
  sex_short <- ifelse(sex_vec == "male", "M", "F")

  labels(dend) <- rep("", length(labels(dend)))
  dend <- dend %>% set("branches_lwd", lwd_tree)
  dend <- dendextend::assign_values_to_leaves_edgePar(dend, value = unname(sex_cols[sex_vec]), edgePar = "col")
  dend <- dendextend::assign_values_to_leaves_edgePar(dend, value = lwd_tree, edgePar = "lwd")

  # 4. Define drawing logic for axes, grids, and reference lines
  # Encapsulates the visual rendering to ensure consistency between screen and file output
  draw_internal <- function() {
    if (horiz) par(mar = c(5, 10, 4, 8)) else par(mar = c(4.8, 4, 1.8, .5))

    plot(dend,
      main = main_title, xlab = "", ylab = "", horiz = horiz,
      axes = !isTRUE(show_corr_axis), leaflab = "none",
      cex.main = if (horiz) 1.2 else 1
    )

    usr <- par("usr")

    if (isTRUE(show_corr_axis)) {
      d_ticks <- 1 - r_ticks
      distance_range <- if (horiz) usr[1:2] else usr[3:4]
      axis_side <- if (horiz) 1 else 2
      keep <- d_ticks >= min(distance_range) & d_ticks <= max(distance_range)
      axis(side = axis_side, at = d_ticks[keep], labels = r_ticks[keep])
      axis_title <- if (use_abs_r) "Absolute correlation (|r|)" else "Correlation (r)"
      mtext(axis_title, side = axis_side, line = 3)
    }

    if (!is.null(cut_r)) {
      for (r0 in sort(unique(cut_r), decreasing = TRUE)) {
        h <- 1 - r0
        if (horiz) {
          abline(v = h, lty = 2, lwd = 1.2, col = "grey40")
        } else {
          abline(h = h, lty = 2, lwd = 1.2, col = "grey40")
        }
      }
    }

    # 5. Add custom leaf labels for Factor and Sex
    # Places descriptive text at the end of each dendrogram branch
    n <- length(factor_num)
    distance_range <- if (horiz) usr[1:2] else usr[3:4]
    label_position <- min(distance_range) - label_offset_frac * diff(range(distance_range))
    for (i in seq_len(n)) {
      label <- paste0("Factor ", factor_num[i], " (", sex_short[i], ")")
      if (horiz) {
        text(label_position, i, labels = label, pos = 4,
             xpd = NA, cex = cex_labels, col = unname(sex_cols[sex_vec[i]]))
      } else {
        # Rotated labels fit the factors across a wide manuscript panel.
        text(i, label_position, labels = label, srt = 90, adj = c(1, .5),
             xpd = NA, cex = cex_labels, col = unname(sex_cols[sex_vec[i]]))
      }
    }

    if (isTRUE(show_legend) && (sex_filter == "both_sex" || sex_filter == "both")) {
      lgd_sex <- Legend(title = "Sex", labels = names(sex_cols), legend_gp = gpar(fill = unname(sex_cols)))
      pushViewport(viewport(x = unit(0.85, "npc"), y = unit(0.2, "npc"), just = c("left", "center")))
      grid.draw(lgd_sex)
      popViewport()
    }
  }

  # 6. Export to disk and/or render to active device
  # Saves the finalized dendrogram to PNG and prints it to the current plotting window
  if (!is.null(output_dir)) {
    if (!dir.exists(output_dir)) dir.create(output_dir, recursive = TRUE)
    fname <- file.path(output_dir, paste0("Samples_loadings_Factor_correlation_dendrogram_", sex_filter, ".png"))

    png(fname, width = width, height = height, units = "in", res = 600,
        type = if (capabilities("cairo")) "cairo" else getOption("bitmapType"))
    draw_internal()
    dev.off()
  }

  old_par <- par(no.readonly = TRUE)
  on.exit(par(old_par), add = TRUE)
  draw_internal()

  return(invisible(list(hclust = hc, dend = dend, anno = anno_df)))
}

#' Test All Pairs of Training Timepoints
#'
#' @description
#' Run two-sided Wilcoxon rank-sum tests for every timepoint pair within each
#' factor and sex, then apply Benjamini-Hochberg adjustment within that same
#' factor/sex group. Comparisons with fewer than two values per group return NA.
#'
#' @param myFactors Sample-loading table from `get_samples_loadings()` with `Sample`, `Sex`, `factor`, `group`, and `value` columns.
#'
#' @return A tibble with `factor`, `Sex`, `group1`, `group2`, `pvalue`, and `p_adj`.
#' @md
compute_signif_loadings_tp_vs_tp <- function(myFactors) {
  # 1. Clean data and define available timepoints
  # Ensures group identifiers are characters and identifies unique time steps (e.g., "0", "1", "2", "4", "8")
  df <- myFactors %>% mutate(group = as.character(group))
  tps <- sort(unique(df$group)) # "0", "1", "2", "4", "8"

  # 2. Generate all unique combinations of timepoint pairs
  # Creates a list of all possible pairwise comparisons (e.g., 0 vs 1, 0 vs 2, 1 vs 2, etc.)
  pairs <- combn(tps, 2, simplify = FALSE)

  # 3. Iterate over Factor, Sex, and Timepoint Pairs
  # Groups the data to perform independent statistical testing for every factor-sex combination
  full_stats <- df %>%
    group_by(factor, Sex) %>%
    group_modify(~ {
      current_data <- .x

      # 4. Map over each pair and execute Wilcoxon Rank Sum tests
      # Extracts values for both groups in a pair and computes the p-value if sample size is sufficient
      map_dfr(pairs, function(p) {
        g1 <- p[1]
        g2 <- p[2]

        v1 <- current_data$value[current_data$group == g1]
        v2 <- current_data$value[current_data$group == g2]

        p_val <- if (length(v1) >= 2 && length(v2) >= 2) {
          tryCatch(wilcox.test(v1, v2)$p.value, error = function(e) NA_real_)
        } else {
          NA_real_
        }

        tibble(group1 = g1, group2 = g2, pvalue = p_val)
      })
    }) %>%
    ungroup()

  # 5. Adjust p-values within each factor and sex (Benjamini-Hochberg).
  # Corrects for multiple testing within each factor and sex to control the False Discovery Rate (FDR)
  full_stats <- full_stats %>%
    group_by(factor, Sex) %>%
    mutate(p_adj = p.adjust(pvalue, method = "BH")) %>%
    ungroup()

  return(full_stats)
}

#' Plot Comparisons to SED and the Previous Timepoint
#'
#' @description
#' Summarize nominal and FDR significance in a wide heatmap grouped by factor
#' and sex, comparing each exercise timepoint to SED and its preceding timepoint.
#'
#' @param wilcox_res Pairwise statistics from `compute_signif_loadings_tp_vs_tp()` with `factor`, `Sex`, `group1`, `group2`, `pvalue`, and `p_adj` columns.
#' @param sex_colors Named color vector with `female` and `male` entries.
#' @param output_file Optional PNG path; `NULL` skips file export.
#' @param width,height PNG dimensions in inches.
#' @param compact Tighten gaps and margins and use horizontal sex labels without changing font sizes.
#'
#' @return A drawn ComplexHeatmap `HeatmapList`; optionally also writes a PNG.
#' @md
plot_tp_vs_sed_prev_tp_wide_heatmap <- function(wilcox_res,
                                                sex_colors = c("female" = "#E377C2", "male" = "#1F78B4"),
                                                output_file = NULL,
                                                width = 12, height = 2.5,
                                                compact = FALSE) {
  # --- 1. Data Processing ---
  df_stats <- wilcox_res %>%
    dplyr::mutate(dplyr::across(dplyr::everything(), as.character))

  # Comparison A: vs SED (0)
  df_sed <- df_stats %>%
    dplyr::filter(group1 == "0") %>%
    dplyr::select(factor, Sex, group = group2, p = pvalue, padj = p_adj) %>%
    dplyr::mutate(RowType = "TP vs SED")

  # Comparison B: vs Previous Timepoint
  group_map <- dplyr::tibble(group = c("1", "2", "4", "8"), prev = c("0", "1", "2", "4"))
  df_prev <- df_stats %>%
    dplyr::inner_join(group_map, by = c("group2" = "group", "group1" = "prev")) %>%
    dplyr::select(factor, Sex, group = group2, p = pvalue, padj = p_adj) %>%
    dplyr::mutate(RowType = "TP vs previous TP")

  # Combine and define tiers (0=NS, 1=p<=0.05, 2=padj<=0.05)
  df_all <- dplyr::bind_rows(df_sed, df_prev) %>%
    dplyr::mutate(
      tier = dplyr::case_when(
        as.numeric(padj) <= 0.05 ~ 2L,
        as.numeric(p) <= 0.05 ~ 1L,
        TRUE ~ 0L
      ),
      week = dplyr::case_match(group, "1" ~ "1w", "2" ~ "2w", "4" ~ "4w", "8" ~ "8w"),
      col_id = paste(factor, week, sep = "_"),
      row_id = paste(Sex, RowType, sep = "_")
    )

  # --- 2. Build the Matrix ---
  df_wide <- df_all %>%
    dplyr::select(row_id, col_id, tier) %>%
    tidyr::pivot_wider(names_from = col_id, values_from = tier, values_fill = 0L)

  mat <- as.matrix(df_wide[, -1])
  rownames(mat) <- df_wide$row_id

  # Natural numeric sort for columns (Factor1_1w, Factor1_2w...)
  col_order <- stringr::str_sort(colnames(mat), numeric = TRUE)
  mat <- mat[, col_order]

  # --- 3. Aesthetics & Annotations ---
  col_split <- factor(gsub("_.*", "", colnames(mat)), levels = unique(gsub("_.*", "", colnames(mat))))
  row_split_vec <- gsub("_.*", "", rownames(mat))
  row_split <- factor(row_split_vec, levels = c("female", "male"))

  f_color <- sex_colors["female"]
  m_color <- sex_colors["male"]

  # Left annotation block identifies the two sex-specific row groups.
  left_anno <- rowAnnotation(
    Sex = anno_block(
      gp = gpar(fill = c(adjustcolor(f_color, 0.35), adjustcolor(m_color, 0.35)), col = NA),
      labels = c("Female", "Male"),
      labels_gp = gpar(fontsize = 12, fontface = "bold"),
      labels_rot = if (compact) 0 else 90,
      width = unit(if (compact) 16 else 12, "mm")
    )
  )

  # --- 4. Heatmap Construction ---
  ht <- ComplexHeatmap::Heatmap(
    mat,
    name = "Significance",
    rect_gp = gpar(type = "none"),
    cluster_rows = FALSE, cluster_columns = FALSE,
    show_heatmap_legend = FALSE,

    # Sex split (Left side)
    row_split = row_split,
    row_title = NULL,
    left_annotation = left_anno,

    # Comparison Labels
    row_labels = gsub(".*_", "", rownames(mat)),
    row_names_side = "left",
    row_names_gp = gpar(fontface = "bold", fontsize = 10),
    row_gap = unit(if (compact) 2 else 6, "mm"),

    # Factor Split (Top side)
    column_split = col_split,
    column_title_gp = gpar(fontface = "bold", fontsize = 11),
    column_labels = gsub(".*_", "", colnames(mat)),
    column_names_rot = 0, column_names_centered = TRUE,
    column_names_gp = gpar(fontsize = 10, fontface = "bold"),

    # Custom Cell Rendering
    cell_fun = function(j, i, x, y, w, h, fill) {
      tier <- mat[i, j]
      curr_row <- rownames(mat)[i]
      base_col <- if (grepl("female", curr_row)) f_color else m_color

      fill_col <- "#FFFFFF"
      if (tier == 1) fill_col <- adjustcolor(base_col, alpha.f = 0.30)
      if (tier == 2) fill_col <- adjustcolor(base_col, alpha.f = 0.65)

      grid.rect(x, y, w, h, gp = gpar(fill = fill_col, col = "black", lwd = 1.3))

      if (tier == 2) {
        # Center the asterisk glyph itself within the shorter cells.
        star_y <- if (compact) y - unit(1.5, "mm") else y
        grid.text("*", x, star_y, gp = gpar(fontsize = 22, fontface = "bold"))
      }
    }
  )

  # --- 5. Drawing and Export Logic ---
  # Internal function to draw the consistent style
  draw_sig_plot <- function() {
    draw_args <- list(
      object = ht,
      column_title = "Solid = FDR \u2264 0.05 (*) | Pastel = p \u2264 0.05",
      column_title_side = "top",
      column_title_gp = gpar(fontsize = 11, fontface = "italic")
    )
    if (compact) draw_args$padding <- unit(rep(1, 4), "mm")
    do.call(ComplexHeatmap::draw, draw_args)
  }

  if (!is.null(output_file)) {
    png(output_file, units = "in", width = width, height = height, res = 600, type = "cairo")
    draw_sig_plot()
    dev.off()
  }

  return(draw_sig_plot())
}

#' Correlate MOFA Loadings with Physiological Covariables
#'
#' @description
#' Merge factor loadings with physiological changes or post-only measurements,
#' compute correlations within each factor, sex, and metric, and apply BH
#' adjustment across metrics within each factor and sex.
#'
#' @details
#' The return value retains metrics with p_raw < 0.05 in at least one association;
#' all factor/sex associations for those metrics remain available for plotting.
#' Physiology preparation follows `get_raw_mofa_covariate_data()`.
#'
#' @param myFactors Sample-loading table from `get_samples_loadings()` with `Sample`, `Sex`, `factor`, `group`, and `value` columns.
#' @param PHENO Phenotype table linking biological sample IDs (`bid`) to physiology IDs (`pid`).
#' @param factor_levels Ordered factor names used for the result factor levels.
#' @param metric_order Optional display names defining retained metric levels and order.
#' @param rename_map Optional named vector mapping raw metric names to display names.
#' @param corr_method Correlation method passed to `cor()` and `cor.test()`; defaults to `"spearman"`.
#'
#' @return A tibble with `factor`, `Sex`, `metric`, `n`, `r`, `p_raw`, and `p_adj`.
#' @md
prepare_mofa_covariate_correlations <- function(
  myFactors,
  PHENO,
  factor_levels = paste0("Factor", 1:7),
  metric_order = NULL,
  rename_map = NULL,
  corr_method = "spearman"
) {
  # 1. Merge sample loadings and physiological values using the shared preparation.
  dat <- get_raw_mofa_covariate_data(myFactors, PHENO, rename_map = rename_map)

  # 2. Compute correlations for each factor, sex, and physiological metric.
  cor_df <- dat %>%
    group_by(factor, Sex, metric) %>%
    summarize(
      n = sum(!is.na(value) & !is.na(metric_value)),
      r = suppressWarnings(cor(value, metric_value, method = corr_method, use = "pairwise.complete.obs")),
      p_raw = tryCatch(suppressWarnings(cor.test(value, metric_value, method = corr_method)$p.value),
        error = function(e) NA_real_
      ),
      .groups = "drop"
    )

  # 3. Format factors and adjust p-values across metrics within each factor and sex.
  # Applies Benjamini-Hochberg correction and reorders factor levels for downstream plotting
  cor_df <- cor_df %>%
    group_by(factor, Sex) %>%
    mutate(p_adj = p.adjust(p_raw, method = "BH")) %>%
    ungroup() %>%
    mutate(factor = factor(factor, levels = factor_levels))

  # 4. Retain metrics with a nominal association and apply the requested display order.
  # Retains only the metrics showing at least a nominal tendency (p_raw < 0.05) in any factor
  sig_metrics <- cor_df %>%
    filter(p_raw < 0.05) %>%
    pull(metric) %>%
    unique()

  cor_df_filt <- cor_df %>% filter(metric %in% sig_metrics)
  if (!is.null(metric_order)) {
    cor_df_filt <- cor_df_filt %>%
      mutate(metric = factor(metric, levels = metric_order[metric_order %in% unique(metric)]))
  }

  return(cor_df_filt)
}

#' Plot Factor–Covariable Correlation Bubbles
#'
#' @description
#' Draw correlation bubbles with a shared symmetric color scale across factors.
#' Bubble size and outline distinguish nominal and FDR significance.
#'
#' @param cor_df_filt Filtered correlation table from `prepare_mofa_covariate_correlations()`.
#' @param factors Ordered factor names to include.
#' @param metric_levels Ordered metric display names to include.
#' @param male_color Color for male column annotations.
#' @param female_color Color for female column annotations.
#' @param save_png Logical; export a PNG when `TRUE` and `png_path` is supplied.
#' @param png_path Optional PNG path; `NULL` skips file export.
#' @param size_sig Radius in mm for FDR-significant bubbles (p_adj < 0.05).
#' @param size_tendency Radius in mm for nominally significant bubbles (p_raw < 0.05).
#' @param size_bg Radius in mm for nonsignificant bubbles.
#' @param correlation_label Legend title describing the correlation method.
#' @param width,height PNG dimensions in inches; defaults are 10 and 6.
#' @param cell_width_mm,cell_height_mm Fixed cell dimensions in mm, or NULL to
#'   let the heatmap fill the device.
#' @param compact Tighten panel gaps, annotation-strip height and outer margins
#'   without changing any font sizes. Default FALSE.
#'
#' @return A drawn ComplexHeatmap `HeatmapList`, or invisibly `NULL` when no plottable associations remain.
#' @md
factor_covariable_association_heatmap <- function(
  cor_df_filt,
  factors = paste0("Factor", 1:7),
  metric_levels = if (is.factor(cor_df_filt$metric)) levels(cor_df_filt$metric) else unique(cor_df_filt$metric),
  male_color = "#1F78B4",
  female_color = "#E377C2",
  save_png = FALSE,
  png_path = NULL,
  # Size arguments for the three tiers (in mm)
  size_sig = 5.0, # padj < 0.05
  size_tendency = 3.5, # praw < 0.05
  size_bg = 1.8, # non-significant
  correlation_label = "Spearman r",
  width = 10, height = 6,
  cell_width_mm = NULL, cell_height_mm = NULL,
  compact = FALSE
) {
  # Retain requested panels and avoid drawing an empty or entirely missing heatmap.
  cor_df_filt <- cor_df_filt %>%
    filter(factor %in% factors, metric %in% metric_levels)
  if (nrow(cor_df_filt) == 0 || !any(is.finite(cor_df_filt$r))) {
    message("No covariable associations available for the requested factors and metrics.")
    return(invisible(NULL))
  }

  # 1. Calculate global color scale
  # Ensures that the color range is consistent and symmetric across all factor panels
  max_r_global <- max(abs(cor_df_filt$r), na.rm = TRUE)
  global_limit <- max(0.1, ceiling(max_r_global * 10) / 10)

  global_col_fun <- circlize::colorRamp2(
    c(-global_limit, 0, global_limit),
    c("#2c7bb6", "white", "#d7191c")
  )

  # 2. Define internal panel builder
  # A modular function to construct the sub-heatmap for each individual MOFA factor
  make_one_bubble_ht <- function(F_name, show_rows = FALSE, show_legend = FALSE) {
    sub_data <- cor_df_filt %>%
      dplyr::filter(factor == F_name) %>%
      mutate(Sex = str_to_title(as.character(Sex)))

    if (nrow(sub_data) == 0) {
      return(NULL)
    }

    to_matrix <- function(df, value_col) {
      df %>%
        dplyr::select(metric, Sex, !!sym(value_col)) %>%
        tidyr::pivot_wider(names_from = Sex, values_from = !!sym(value_col)) %>%
        tibble::column_to_rownames("metric")
    }

    mat_r <- to_matrix(sub_data, "r")
    mat_padj <- to_matrix(sub_data, "p_adj")
    mat_praw <- to_matrix(sub_data, "p_raw")

    want_cols <- c("Female", "Male")
    have_cols <- intersect(want_cols, colnames(mat_r))
    rows_to_keep <- intersect(metric_levels, rownames(mat_r))

    R_mat <- as.matrix(mat_r[rows_to_keep, have_cols, drop = FALSE])
    PADJ_mat <- as.matrix(mat_padj[rows_to_keep, have_cols, drop = FALSE])
    PRAW_mat <- as.matrix(mat_praw[rows_to_keep, have_cols, drop = FALSE])

    # 3. Create sex-specific annotations
    # Colors the column headers based on biological sex
    top_anno <- HeatmapAnnotation(
      Sex = factor(colnames(R_mat), levels = want_cols),
      col = list(Sex = c(Male = male_color, Female = female_color)),
      show_annotation_name = FALSE,
      show_legend = show_legend,
      simple_anno_size = unit(if (compact) 2 else 5, "mm")
    )

    # 4. Configure main heatmap logic
    # Handles cell borders, titles, and the custom bubble-drawing engine
    Heatmap(
      R_mat,
      col = global_col_fun,
      name = correlation_label,
      width = if (is.null(cell_width_mm)) NULL else unit(ncol(R_mat) * cell_width_mm, "mm"),
      height = if (is.null(cell_height_mm)) NULL else unit(nrow(R_mat) * cell_height_mm, "mm"),
      rect_gp = gpar(type = "none"),
      cluster_rows = FALSE, cluster_columns = FALSE,
      show_row_names = show_rows,
      row_names_side = "left",
      row_names_gp = gpar(fontsize = 18),
      top_annotation = top_anno,
      column_title = as.character(F_name),
      column_title_gp = gpar(fontsize = 16, fontface = "bold"),
      show_heatmap_legend = show_legend,
      layer_fun = function(j, i, x, y, w, h, fill) {
        grid.rect(x, y, w, h, gp = gpar(col = "#8e8d8dff", fill = NA, lwd = 1))
      },
      cell_fun = function(j, i, x, y, w, h, fill) {
        curr_padj <- PADJ_mat[i, j]
        curr_praw <- PRAW_mat[i, j]

        # 5. Execute encoding significance logic
        # Dynamically adjusts bubble size, border style, and line width based on p-value tiers
        if (!is.na(curr_padj) && curr_padj < 0.05) {
          r_size <- unit(size_sig, "mm")
          l_type <- 1
          l_width <- 2.2
          b_col <- "black"
        } else if (!is.na(curr_praw) && curr_praw < 0.05) {
          r_size <- unit(size_tendency, "mm")
          l_type <- 2
          l_width <- 1.2
          b_col <- "black"
        } else {
          r_size <- unit(size_bg, "mm")
          l_type <- 0
          l_width <- 0
          b_col <- "transparent"
        }

        grid.circle(x, y,
          r = r_size,
          gp = gpar(
            fill = global_col_fun(R_mat[i, j]),
            col = b_col, lty = l_type, lwd = l_width
          )
        )
      }
    )
  }

  # 6. Assemble final heatmap list
  # Loops through valid factors to concatenate the individual panels horizontally
  ht_list <- NULL
  valid_factors <- intersect(factors, unique(cor_df_filt$factor))
  for (i in seq_along(valid_factors)) {
    current_ht <- make_one_bubble_ht(valid_factors[i], show_rows = (i == 1), show_legend = (i == 1))
    if (!is.null(current_ht)) {
      ht_list <- if (is.null(ht_list)) current_ht else ht_list + current_ht
    }
  }

  # 7. Construct significance legend
  # Creates a custom point-based legend explaining bubble sizes and line types
  sig_lgd <- Legend(
    labels = c("padj < 0.05", "p < 0.05", "NS"),
    title = "Significance",
    type = "points",
    pch = 21,
    size = unit(c(size_sig, size_tendency, size_bg), "mm"),
    legend_gp = gpar(
      col  = c("black", "black", "transparent"),
      fill = "grey80",
      lty  = c(1, 2, 0)
    )
  )

  # 8. Render and export
  # Finalizes the visualization, merging legends and saving to disk if requested
  draw_args <- list(annotation_legend_list = list(sig_lgd), merge_legend = TRUE)
  if (compact) {
    draw_args <- c(draw_args, list(ht_gap = unit(.5, "mm"), padding = unit(rep(1, 4), "mm")))
  }
  if (save_png && !is.null(png_path)) {
    png(png_path, width = width, height = height, units = "in", res = 600,
        type = if (capabilities("cairo")) "cairo" else getOption("bitmapType"))
    do.call(ComplexHeatmap::draw, c(list(ht_list), draw_args))
    dev.off()
  }

  return(do.call(ComplexHeatmap::draw, c(list(ht_list), draw_args)))
}

#' Merge Factor Loadings and Physiological Measurements
#'
#' @description
#' Link loadings to 6M physiology data through sample IDs and phenotype IDs.
#' Aggregate repeated measurements by their median, then calculate post - pre
#' when both stages exist, or use the post-only value when pre is missing.
#' Discard records without a usable post value.
#'
#' @details
#' Uses `build_phys_covariables()` for SED, 1W, 2W, 4W, and 8W measurements.
#' Sex labels are normalized to lowercase; nonnumeric sample IDs are excluded.
#'
#' @param myFactors Sample-loading table from `get_samples_loadings()` with `Sample`, `Sex`, `factor`, `group`, and `value` columns.
#' @param PHENO Phenotype table with `bid` and `pid` columns linking sample and physiology IDs.
#' @param rename_map Optional named vector mapping raw metric names to display names.
#'
#' @return A tibble with `bid`, `factor`, `value`, `Sex`, `tp`, `metric`, and `metric_value`.
#' @md
get_raw_mofa_covariate_data <- function(myFactors, PHENO, rename_map = NULL) {
  # 1. Standardize factor data
  # Cleans sample IDs and ensures sex identifiers are uniform for downstream merging
  mf <- myFactors %>%
    mutate(
      bid = suppressWarnings(as.integer(Sample)),
      Sex = tolower(if ("Sex" %in% names(.)) as.character(Sex) else as.character(group))
    ) %>%
    filter(!is.na(bid), Sex %in% c("male", "female")) %>%
    dplyr::select(bid, factor, value, Sex)

  # 2. Build and process physiological covariates
  # Connects participant metadata with physiological measurements and calculates "Delta" values
  pheno_unique <- PHENO %>%
    dplyr::select(bid, pid) %>%
    distinct()

  pcv_raw <- build_phys_covariables(
    age_keep = "6M",
    timepoint_levels = c("SED", "1W", "2W", "4W", "8W")
  )

  pcv <- pcv_raw %>%
    mutate(pid = as.numeric(pid)) %>%
    inner_join(pheno_unique, by = "pid") %>%
    filter(bid %in% mf$bid) %>%
    mutate(
      Sex    = tolower(as.character(sex)),
      tp     = as.character(timepoint),
      stage  = tolower(as.character(stage)),
      metric = as.character(metric)
    ) %>%
    dplyr::group_by(bid, Sex, tp, stage, metric) %>%
    dplyr::summarise(v = median(value, na.rm = TRUE), .groups = "drop") %>%
    tidyr::pivot_wider(names_from = stage, values_from = v)

  # Keep both stage columns even when the selected samples have only one stage.
  for (stage_name in c("pre", "post")) {
    if (!stage_name %in% names(pcv)) pcv[[stage_name]] <- NA_real_
  }
  pcv <- pcv %>%
    dplyr::mutate(
      metric_value = dplyr::case_when(
        !is.na(pre) & !is.na(post) ~ post - pre,
        is.na(pre) & !is.na(post) ~ post,
        TRUE ~ NA_real_
      )
    ) %>%
    dplyr::filter(!is.na(metric_value)) %>%
    dplyr::select(bid, Sex, tp, metric, metric_value)

  # 3. Final merge of MOFA and phenotypic data
  # Combines factor loadings and analyte changes into a single tidy object
  dat <- inner_join(mf, pcv, by = c("bid", "Sex"))

  # 4. Optional renaming
  # Applies user-defined display names to metrics if a mapping is provided
  if (!is.null(rename_map)) {
    dat <- dat %>% mutate(metric = dplyr::recode(metric, !!!rename_map))
  }

  return(dat)
}
