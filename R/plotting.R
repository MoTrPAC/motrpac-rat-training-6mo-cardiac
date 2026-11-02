# Plotting
# Reusable calculations and plotting; display selections are supplied by analysis callers.

#' Make a Continuous logFC Colour Scale
#' @description Maps numeric breaks to colours using `circlize::colorRamp2()`.
#' @param color_limits Increasing numeric breakpoints, commonly low/zero/high.
#' @param color_palette One colour per breakpoint.
#' @return A function mapping numeric values to colours; values outside the
#'   breakpoints receive the endpoint colours.
#' @md
make_logfc_color_fun <- function(
    color_limits = c(-1, 0, 1),
    color_palette = c("dodgerblue4", "white", "firebrick3")
) {
  # Map each numeric break to its corresponding colour.

  circlize::colorRamp2(color_limits, color_palette)
}

#' Clip Heatmap Values to a Display Range
#' @description Caps non-missing values at the smallest/largest supplied limits.
#'   Preserves missing cells and leaves the original matrix unchanged.
#' @param mat Numeric matrix to prepare for display.
#' @param limits Numeric vector defining the lower and upper display bounds.
#' @return Numeric matrix with the original dimensions and dimnames.
clip_matrix_values <- function(mat, limits) {
  # Cap displayed effects while retaining matrix structure and missing cells.

  mat_clipped <- mat
  mat_clipped[!is.na(mat_clipped) & mat_clipped < min(limits, na.rm = TRUE)] <- min(limits, na.rm = TRUE)
  mat_clipped[!is.na(mat_clipped) & mat_clipped > max(limits, na.rm = TRUE)] <- max(limits, na.rm = TRUE)
  mat_clipped
}

#' Make a Significance-Star Matrix
#' @description Marks non-missing p-values at or below a cutoff without changing
#'   the input values or applying a multiple-testing correction.
#' @param p_matrix Numeric p-value matrix.
#' @param p_cutoff Largest p-value receiving a star.
#' @param star Character label for significant cells.
#' @return Character matrix with the input dimensions and dimnames; unmarked
#'   cells contain an empty string.
make_star_matrix <- function(p_matrix, p_cutoff = 0.01, star = "*") {
  # Keep missing/non-significant cells empty and preserve matrix alignment.

  star_matrix <- matrix(
    "",
    nrow = nrow(p_matrix),
    ncol = ncol(p_matrix),
    dimnames = dimnames(p_matrix)
  )
  star_matrix[!is.na(p_matrix) & p_matrix <= p_cutoff] <- star
  star_matrix
}

#' Align a Palette to Ordered Categories
#' @description Selects and orders colours by category. An unnamed palette is
#'   named when its length matches the categories; missing colours raise an error.
#' @param palette Named colour vector, or an unnamed vector matching `levels`.
#' @param levels Character vector of categories in display order.
#' @param palette_name Palette label used in validation error messages.
#' @return Named colour vector in the supplied category order.
#' @md
align_named_palette <- function(palette, levels, palette_name = "palette") {
  # Name an unlabelled palette, check coverage, and order colours by category.

  if (is.null(names(palette))) {
    if (length(palette) == length(levels)) {
      palette <- stats::setNames(palette, levels)
    } else {
      stop(palette_name, " must be named or have the same length as levels.", call. = FALSE)
    }
  }

  missing_levels <- setdiff(levels, names(palette))
  if (length(missing_levels) > 0) {
    stop(
      palette_name,
      " is missing colors for: ",
      paste(missing_levels, collapse = ", "),
      call. = FALSE
    )
  }

  palette[levels]
}

#' Format Sex Labels for Display
#' @description Converts supplied sex labels to title case without changing order.
#' @param sexes Character vector or factor of sex labels.
#' @return Character vector of display labels, such as `Female` and `Male`.
#' @md
title_case_sex <- function(sexes) {
  # Convert labels to a consistent display form.

  tools::toTitleCase(as.character(sexes))
}

#' Make Ordered Sex/Timepoint Column Metadata
#' @description Builds the sex-by-timepoint grid used to order heatmap columns.
#' @param sexes Character vector of sexes in display order.
#' @param timepoints Character vector of timepoints in display order.
#' @param col_id_sep Separator joining the raw sex and timepoint into `col_id`.
#' @param sex_display Use title-case labels or preserve the supplied labels.
#' @param timepoint_col Name of the ordered timepoint-factor column.
#' @return A tibble with raw `sex`/`timepoint`, factor `Sex`, the named timepoint
#'   factor, and `col_id`; timepoints vary within each sex.
#' @md
make_sex_timepoint_col_meta <- function(
    sexes = c("female", "male"),
    timepoints = c("1w", "2w", "4w", "8w"),
    col_id_sep = "_",
    sex_display = c("title", "input"),
    timepoint_col = "Timepoint"
) {
  # Build the ordered grid, factor labels, and stable column IDs.

  sex_display <- match.arg(sex_display)
  sex_values <- if (sex_display == "title") title_case_sex(sexes) else as.character(sexes)

  col_meta <- tidyr::expand_grid(
    sex = as.character(sexes),
    timepoint = as.character(timepoints)
  )

  col_meta$Sex <- factor(
    if (sex_display == "title") title_case_sex(col_meta$sex) else col_meta$sex,
    levels = sex_values
  )
  col_meta[[timepoint_col]] <- factor(col_meta$timepoint, levels = timepoints)
  col_meta$col_id <- paste(col_meta$sex, col_meta$timepoint, sep = col_id_sep)

  col_meta
}

#' Make Ordered Tissue/Sex/Timepoint Column Metadata
#' @description Builds the complete column grid, ordered first by tissue, then
#'   sex and timepoint. Tissue IDs are converted to uppercase.
#' @param tissues Character vector of tissue IDs in display order.
#' @param sexes Character vector of sexes in display order.
#' @param timepoints Character vector of timepoints in display order.
#' @param col_id_sep Separator joining tissue, raw sex and timepoint into `col_id`.
#' @param sex_display Use title-case sex labels or preserve the supplied labels.
#' @param timepoint_col Name of the ordered timepoint-factor column.
#' @return Tibble containing raw `tissue`, `sex`, `timepoint`, ordered `Tissue` and
#'   `Sex` factors, the named timepoint factor, `comparison_group` (the raw
#'   timepoint) and `col_id`.
#' @md
make_tissue_sex_timepoint_col_meta <- function(
    tissues,
    sexes = c("female", "male"),
    timepoints = c("1w", "2w", "4w", "8w"),
    col_id_sep = "___",
    sex_display = c("title", "input"),
    timepoint_col = "Timepoint"
) {
  # Build the ordered column grid, factor labels, and stable IDs.

  sex_display <- match.arg(sex_display)
  tissues <- toupper(as.character(tissues))
  sex_values <- if (sex_display == "title") title_case_sex(sexes) else as.character(sexes)

  col_meta <- tidyr::expand_grid(
    tissue = tissues,
    sex = as.character(sexes),
    timepoint = as.character(timepoints)
  )

  col_meta$Tissue <- factor(col_meta$tissue, levels = tissues)
  col_meta$Sex <- factor(
    if (sex_display == "title") title_case_sex(col_meta$sex) else col_meta$sex,
    levels = sex_values
  )
  col_meta[[timepoint_col]] <- factor(col_meta$timepoint, levels = timepoints)
  col_meta$comparison_group <- col_meta$timepoint
  col_meta$col_id <- paste(col_meta$tissue, col_meta$sex, col_meta$timepoint, sep = col_id_sep)

  col_meta
}

#' Make a Shared Sex/Timepoint Heatmap Annotation
#' @description Builds a `ComplexHeatmap::HeatmapAnnotation` from ordered column
#'   metadata and named palettes, with optional additional annotation tracks.
#' @param col_meta Data frame in heatmap column order.
#' @param sex_col,timepoint_col Names of factor columns containing sex/timepoint.
#' @param sex_annotation_name,timepoint_annotation_name Labels for the two tracks.
#' @param sex_colors,timepoint_colors Named colours matching the factor levels.
#' @param show_annotation_name Logical flag controlling track-label display.
#' @param show_legend Logical flag controlling annotation-legend display.
#' @param simple_anno_size_mm Height of each simple annotation track in millimetres.
#' @param annotation_name_side Side for track labels, or `NULL` for the library default.
#' @param annotation_name_gp Track-label graphical parameters, or `NULL` for default.
#' @param extra_annotations Named list of additional annotation vectors or objects.
#' @param extra_colors Named list of palettes for the additional tracks.
#' @param extra_position Put additional tracks before or after timepoint/sex.
#' @param annotation_order Optional character vector naming every track in the
#'   desired order. When `NULL`, preserve the timepoint/sex and extra-track order.
#' @return A `HeatmapAnnotation` object with aligned colours and ordered tracks.
#' @md
make_sex_timepoint_annotation <- function(
    col_meta,
    sex_col = "Sex",
    timepoint_col = "Timepoint",
    sex_annotation_name = "Sex",
    timepoint_annotation_name = "Timepoint",
    sex_colors = c("Female" = PARAM.FEMALE_COLOR, "Male" = PARAM.MALE_COLOR),
    timepoint_colors = PARAM.TIMEPOINT_COLOR,
    show_annotation_name = FALSE,
    show_legend = FALSE,
    simple_anno_size_mm = 2.5,
    annotation_name_side = NULL,
    annotation_name_gp = NULL,
    extra_annotations = list(),
    extra_colors = list(),
    extra_position = c("before", "after"),
    annotation_order = NULL
) {
  # Assemble tracks in display order, align their palettes, then build the annotation.

  extra_position <- match.arg(extra_position)
  timepoint_levels <- levels(droplevels(col_meta[[timepoint_col]]))
  sex_levels <- levels(droplevels(col_meta[[sex_col]]))

  base_annotations <- list(
    col_meta[[timepoint_col]],
    col_meta[[sex_col]]
  )
  names(base_annotations) <- c(timepoint_annotation_name, sex_annotation_name)

  annotations <- if (extra_position == "before") {
    c(extra_annotations, base_annotations)
  } else {
    c(base_annotations, extra_annotations)
  }

  if (!is.null(annotation_order)) {
    if (anyDuplicated(annotation_order) || !setequal(annotation_order, names(annotations))) {
      stop("annotation_order must name each annotation track exactly once.", call. = FALSE)
    }
    annotations <- annotations[annotation_order]
  }

  annotation_colors <- c(
    extra_colors,
    stats::setNames(
      list(
        align_named_palette(timepoint_colors, timepoint_levels, "timepoint_colors"),
        align_named_palette(sex_colors, sex_levels, "sex_colors")
      ),
      c(timepoint_annotation_name, sex_annotation_name)
    )
  )

  args <- c(
    annotations,
    list(
      col = annotation_colors,
      show_annotation_name = show_annotation_name,
      show_legend = show_legend,
      simple_anno_size = grid::unit(simple_anno_size_mm, "mm")
    )
  )
  if (!is.null(annotation_name_side)) {
    args$annotation_name_side <- annotation_name_side
  }
  if (!is.null(annotation_name_gp)) {
    args$annotation_name_gp <- annotation_name_gp
  }

  do.call(ComplexHeatmap::HeatmapAnnotation, args)
}

#' Make Shared Tissue/Sex/Timepoint Heatmap Annotations
#' @description Adds tissue, sex and timepoint tracks using the shared annotation
#'   builder. Retains the supplied column order and aligns named palettes.
#' @param col_meta Data frame in heatmap column order, with ordered factor columns.
#' @param tissue_col,sex_col,timepoint_col Names of tissue, sex and timepoint columns.
#' @param tissue_colors,sex_colors,timepoint_colors Named colours matching factor levels.
#' @param show_annotation_name Logical flag or named vector controlling track labels.
#' @param show_legend Logical flag or named vector controlling annotation legends.
#' @param simple_anno_size_mm Height of each simple annotation track in millimetres.
#' @param annotation_name_side Side for track labels, or `NULL` for the library default.
#' @param annotation_name_gp Track-label graphical parameters, or `NULL` for default.
#' @param extra_annotations Named list of additional annotation vectors or objects.
#' @param extra_colors Named list of palettes for the additional tracks.
#' @param extra_position Put additional tracks before or after tissue/sex/timepoint.
#' @return A `ComplexHeatmap::HeatmapAnnotation` with ordered tracks and colours.
#' @md
make_tissue_sex_timepoint_annotation <- function(
    col_meta,
    tissue_col = "Tissue",
    sex_col = "Sex",
    timepoint_col = "Timepoint",
    tissue_colors = PARAM.TISSUE_COLORS,
    sex_colors = c("Female" = PARAM.FEMALE_COLOR, "Male" = PARAM.MALE_COLOR),
    timepoint_colors = PARAM.TIMEPOINT_COLOR,
    show_annotation_name = FALSE,
    show_legend = TRUE,
    simple_anno_size_mm = 2.5,
    annotation_name_side = NULL,
    annotation_name_gp = NULL,
    extra_annotations = list(),
    extra_colors = list(),
    extra_position = c("before", "after")
) {
  # Add the tissue track to the shared sex/timepoint builder in the original order.
  extra_position <- match.arg(extra_position)
  tissue_levels <- levels(droplevels(col_meta[[tissue_col]]))
  track_order <- c("Tissue", "Sex", "Timepoint")
  track_order <- if (extra_position == "before") {
    c(names(extra_annotations), track_order)
  } else {
    c(track_order, names(extra_annotations))
  }

  make_sex_timepoint_annotation(
    col_meta = col_meta, sex_col = sex_col, timepoint_col = timepoint_col,
    sex_colors = sex_colors, timepoint_colors = timepoint_colors,
    show_annotation_name = show_annotation_name, show_legend = show_legend,
    simple_anno_size_mm = simple_anno_size_mm,
    annotation_name_side = annotation_name_side, annotation_name_gp = annotation_name_gp,
    extra_annotations = c(list(Tissue = col_meta[[tissue_col]]), extra_annotations),
    extra_colors = c(list(Tissue = align_named_palette(tissue_colors, tissue_levels, "tissue_colors")),
                     extra_colors),
    annotation_order = track_order
  )
}

#' Make Centered Gene Labels for Timewise Heatmaps
#' @description Allocates a row-annotation track and a drawing callback that
#'   centers one italic gene label across its molecular layers. A grouping bar is
#'   added when a gene has multiple rows.
#' @details Attach `annotation` to a row annotation named `Gene`, split rows using
#'   `row_split`, and pass `after_draw` to `save_complex_heatmap()`. Keep gene slices
#'   in the returned order; the callback uses that order to locate each label.
#' @param genes Gene labels in heatmap row order, with rows of each gene contiguous.
#' @param text_size Gene-label font size in points.
#' @param width_mm Width of the empty gene annotation track in millimetres.
#' @return List containing `annotation` (an empty row track), `row_split` (an
#'   ordered gene factor) and `after_draw` (a callback to decorate the drawn track).
#' @md
make_timewise_gene_labels <- function(genes, text_size = 7, width_mm = 18) {
  # Preserve gene order and decorate each gene slice after the heatmap is drawn.
  genes <- as.character(genes)
  gene_levels <- unique(genes)
  list(
    annotation = ComplexHeatmap::anno_empty(
      which = "row", border = FALSE, width = grid::unit(width_mm, "mm")
    ),
    row_split = factor(genes, levels = gene_levels),
    after_draw = function(...) {
      for (slice_i in seq_along(gene_levels)) {
        ComplexHeatmap::decorate_annotation("Gene", slice = slice_i, {
          grid::grid.text(
            gene_levels[[slice_i]],
            x = grid::unit(0.80, "npc"), y = grid::unit(0.50, "npc"),
            just = "right", gp = grid::gpar(fontsize = text_size, fontface = "italic")
          )
          if (sum(genes == gene_levels[[slice_i]]) > 1) {
            grid::grid.lines(
              x = grid::unit(c(0.92, 0.92), "npc"),
              y = grid::unit(c(0.12, 0.88), "npc"),
              gp = grid::gpar(col = "black", lwd = 1.2, lineend = "round")
            )
          }
        })
      }
    }
  )
}

#' Save a ComplexHeatmap Figure
#' @description Opens a graphics device, draws the heatmap and optional custom
#'   decorations, and closes the device even if drawing fails.
#' @param heatmap A ComplexHeatmap `Heatmap` or `HeatmapList` object.
#' @param output_file Figure path; its parent directory is created if needed.
#' @param width,height Figure dimensions in inches.
#' @param output_format Graphics device format: `"png"` or `"pdf"`.
#' @param dpi PNG raster resolution in dots per inch; unused for PDF.
#' @param draw_args Named list of arguments passed to `ComplexHeatmap::draw()`.
#' @param after_draw Optional function receiving the drawn heatmap to add custom
#'   labels or decorations while the device is open.
#' @param use_dingbats Logical flag passed to the PDF device.
#' @return Invisibly, the drawn heatmap object.
#' @md
save_complex_heatmap <- function(
    heatmap, output_file, width, height,
    output_format = c("png", "pdf"),
    dpi = 600,
    draw_args = list(heatmap_legend_side = "right", annotation_legend_side = "right"),
    after_draw = NULL,
    use_dingbats = FALSE
) {
  # Create the device, draw/decorate the heatmap, and always close the device.

  output_format <- match.arg(output_format)
  output_dir <- dirname(output_file)
  if (!dir.exists(output_dir)) {
    dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
  }

  if (output_format == "pdf") {
    grDevices::pdf(output_file, width = width, height = height, useDingbats = use_dingbats)
  } else {
    # Cairo records the requested DPI in PNG metadata on macOS as well.
    grDevices::png(
      output_file, width = width, height = height, units = "in", res = dpi,
      type = if (capabilities("cairo")) "cairo" else getOption("bitmapType")
    )
  }
  on.exit(grDevices::dev.off(), add = TRUE)

  drawn_heatmap <- do.call(
    ComplexHeatmap::draw,
    c(list(heatmap), draw_args)
  )
  if (is.function(after_draw)) {
    after_draw(drawn_heatmap)
  }

  invisible(drawn_heatmap)
}

#' Save a Standalone ComplexHeatmap Legend
#' @description Creates the parent directory, draws a legend on a PNG/PDF device,
#'   and closes the device even if drawing fails.
#' @param legend A `ComplexHeatmap::Legend` or packed legend object.
#' @param output_file Figure path; its parent directory is created if needed.
#' @param width,height Figure dimensions in inches.
#' @param output_format Graphics device format: `"png"` or `"pdf"`.
#' @param dpi PNG raster resolution in dots per inch; unused for PDF.
#' @param x,y Grid units specifying the legend position on the page.
#' @param just Legend justification passed to `ComplexHeatmap::draw()`.
#' @param use_dingbats Logical flag passed to the PDF device.
#' @return Invisibly, the saved figure path.
#' @md
save_complex_legend <- function(
    legend, output_file, width, height,
    output_format = c("png", "pdf"),
    dpi = 600,
    x = grid::unit(0.5, "npc"),
    y = grid::unit(0.5, "npc"),
    just = "center",
    use_dingbats = FALSE
) {
  # Create the device, draw the legend, and always close the device.

  output_format <- match.arg(output_format)
  output_dir <- dirname(output_file)
  if (!dir.exists(output_dir)) {
    dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
  }

  if (output_format == "pdf") {
    grDevices::pdf(output_file, width = width, height = height, useDingbats = use_dingbats)
  } else {
    # Cairo records the requested DPI in PNG metadata on macOS as well.
    grDevices::png(
      output_file, width = width, height = height, units = "in", res = dpi,
      type = if (capabilities("cairo")) "cairo" else getOption("bitmapType")
    )
  }
  on.exit(grDevices::dev.off(), add = TRUE)

  grid::grid.newpage()
  ComplexHeatmap::draw(legend, x = x, y = y, just = just)

  invisible(output_file)
}

#' Calculate the Standard Error of the Mean
#' @description Removes non-finite observations before calculating SD / sqrt(n).
#' @param x Numeric vector of observations.
#' @return Numeric standard error, or `NA_real_` when fewer than two finite
#'   observations remain.
#' @md
sem <- function(x) {
  # Use only finite observations; SD needs at least two values.

  x <- x[is.finite(x)]
  if (length(x) <= 1) {
    return(NA_real_)
  }
  stats::sd(x) / sqrt(length(x))
}

#' Make a Named Female/Male Colour Palette
#' @description Assigns the female and male colours to the supplied display labels.
#' @param female_color Colour for female samples.
#' @param male_color Colour for male samples.
#' @param labels Two labels in female, male order.
#' @return Named colour vector in female, male order.
make_sex_colors <- function(
    female_color = PARAM.FEMALE_COLOR,
    male_color = PARAM.MALE_COLOR,
    labels = c("female", "male")
) {
  # Assign the configured colours to the requested display labels.

  stats::setNames(c(female_color, male_color), labels)
}

#' Save a ggplot Figure
#'
#' @description Creates the output directory if needed and exports a plot using
#' `ggplot2::ggsave()`.
#'
#' @param plot A ggplot object or another grid object accepted by `ggsave()`.
#' @param output_file Figure path; the extension determines the export format.
#' @param width,height Figure dimensions in `units`.
#' @param dpi Raster export resolution in dots per inch.
#' @param units Dimension units accepted by `ggsave()`, such as `"in"` or `"cm"`.
#' @param ... Additional arguments passed to `ggplot2::ggsave()`.
#'
#' @return Invisibly, the saved figure path.
#' @md
save_ggplot <- function(
    plot, output_file, width, height,
    dpi = 600,
    units = "in",
    ...
) {
  # Create the parent directory, then export with the requested dimensions.

  output_dir <- dirname(output_file)
  if (!dir.exists(output_dir)) {
    dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
  }

  ggplot2::ggsave(
    filename = output_file,
    plot = plot,
    width = width,
    height = height,
    units = units,
    dpi = dpi,
    ...
  )

  invisible(output_file)
}

#' Make the Shared Timecourse Plot Theme
#' @description Uses a classic ggplot theme with angled timepoint labels, bold
#'   facet labels, configured strip styling and a bold plot title.
#' @param base_size Base font size in points.
#' @param legend_position Legend position accepted by `ggplot2::theme()`.
#' @param x_angle Rotation of x-axis labels in degrees.
#' @param strip_fill,strip_color Facet-strip background fill and border colours.
#' @param strip_linewidth Facet-strip border width in millimetres.
#' @param title_hjust Horizontal title justification (0 = left, 1 = right).
#' @return A ggplot theme object to add to a timecourse plot.
#' @md
theme_timecourse_classic <- function(
    base_size = 10,
    legend_position = "top",
    x_angle = 45,
    strip_fill = "grey95",
    strip_color = "grey80",
    strip_linewidth = 0.3,
    title_hjust = 0.5
) {
  # Apply the common axis, legend, facet and title styling.

  ggplot2::theme_classic(base_size = base_size) +
    ggplot2::theme(
      legend.position = legend_position,
      strip.background = ggplot2::element_rect(
        fill = strip_fill,
        color = strip_color,
        linewidth = strip_linewidth
      ),
      strip.text = ggplot2::element_text(face = "bold"),
      axis.text.x = ggplot2::element_text(angle = x_angle, hjust = 1),
      plot.title = ggplot2::element_text(face = "bold", hjust = title_hjust)
    )
}

#' Summarize Cardiac Disease Evidence for Heatmap Rows
#'
#' @description
#' Summarizes saved Heart exercise-versus-disease direction calls separately
#' for protein and transcript evidence in the disease datasets. Exercise
#' measurements remain in `exercise_view`; the evidence strips describe the
#' disease measurement layer, not the heatmap measurement layer.
#'
#' @param genes Character vector of displayed rat symbols, in row order.
#' @param direction_table Saved `cvd_exercise_direction_genes.tsv` table with
#'   `view_raw`, `human_gene_name`, `disease` and `direction_relation` columns.
#' @param disease_tables Named list with `Proteomic` and `Transcriptomic`
#'   saved CVD Atlas tables containing `human_gene_name` and `disease`.
#' @param exercise_view Exercise abundance view; defaults to `Proteomic`.
#' @param gene_mapping Optional data frame with `gene_name` (rat display symbol)
#'   and `human_gene_name` orthologs. Multiple orthologs are pooled, preserving
#'   different rat/human symbols such as Lyz2/LYZ. Unmapped symbols fall back
#'   to case-insensitive symbol matching.
#'
#' @details
#' Direction calls are pooled across available sexes, training trends and
#' disease contexts within each disease evidence layer. Mixed means both
#' similar and opposed calls occur. No overlap means the gene is absent from
#' the saved disease layer; Unclassified means disease evidence exists but
#' no saved direction call is available. These are descriptive annotations,
#' not per-cell tests or disease causality claims.
#' The source comparison averages CVD layers within a gene/disease context.
#' An ambiguous context represented in both disease layers is rejected rather
#' than assigning that pooled direction to two separate evidence strips.
#'
#' @return A data frame with `gene_name`, `Transcript` and `Protein`, suitable
#'   for the shared multi-tissue heatmap's `row_annotations_tbl` argument.
#' @md
summarize_cardiac_disease_row_annotations <- function(
    genes, direction_table, disease_tables, exercise_view = "Proteomic",
    gene_mapping = NULL
) {
  # 1. Validate evidence columns and resolve rat-to-human gene keys.
  required_direction <- c("view_raw", "human_gene_name", "disease", "direction_relation")
  if (!all(required_direction %in% names(direction_table))) {
    stop("The cardiac disease direction table is missing required columns.", call. = FALSE)
  }
  layers <- c("Transcriptomic", "Proteomic")
  if (!all(layers %in% names(disease_tables))) {
    stop("disease_tables must contain Proteomic and Transcriptomic tables.", call. = FALSE)
  }
  if (!is.null(gene_mapping) &&
      !all(c("gene_name", "human_gene_name") %in% names(gene_mapping))) {
    stop("gene_mapping requires gene_name and human_gene_name columns.", call. = FALSE)
  }
  gene_key_sets <- lapply(genes, function(gene) {
    orthologs <- if (is.null(gene_mapping)) character(0) else
      gene_mapping$human_gene_name[tolower(gene_mapping$gene_name) == tolower(gene)]
    orthologs <- unique(toupper(orthologs[!is.na(orthologs) & orthologs != ""]))
    if (length(orthologs)) orthologs else toupper(gene)
  })
  gene_keys <- unique(unlist(gene_key_sets))
  # 2. Identify disease layers; reject contexts whose pooled direction is ambiguous.
  sources <- purrr::imap_dfr(disease_tables[layers], function(tbl, layer) {
    if (!all(c("human_gene_name", "disease") %in% names(tbl))) {
      stop("A CVD Atlas table is missing gene or disease columns.", call. = FALSE)
    }
    tbl |>
      dplyr::transmute(gene_key = toupper(.data$human_gene_name),
                       disease = .data$disease, disease_layer = layer) |>
      dplyr::filter(.data$gene_key %in% gene_keys) |>
      dplyr::distinct()
  })
  ambiguous <- sources |>
    dplyr::count(.data$gene_key, .data$disease) |>
    dplyr::filter(.data$n > 1)
  if (nrow(ambiguous)) {
    stop("Cannot separate pooled disease direction for a context present in both CVD layers.", call. = FALSE)
  }
  # 3. Pool saved direction calls separately for each disease evidence layer.
  calls <- direction_table |>
    dplyr::filter(.data$view_raw == exercise_view,
                  .data$direction_relation %in% c("Same as CVD", "Opposite to CVD")) |>
    dplyr::transmute(gene_key = toupper(.data$human_gene_name),
                     disease = .data$disease, direction = .data$direction_relation) |>
    dplyr::inner_join(sources, by = c("gene_key", "disease")) |>
    dplyr::distinct()
  result <- data.frame(gene_name = genes, stringsAsFactors = FALSE)
  for (layer in layers) {
    label <- if (layer == "Proteomic") "Protein" else "Transcript"
    result[[label]] <- vapply(gene_key_sets, function(keys) {
      directions <- unique(calls$direction[calls$gene_key %in% keys & calls$disease_layer == layer])
      if (length(directions) > 1) return("Mixed")
      if (identical(directions, "Same as CVD")) return("Similar")
      if (identical(directions, "Opposite to CVD")) return("Opposed")
      if (any(sources$gene_key %in% keys & sources$disease_layer == layer)) return("Unclassified")
      "No overlap"
    }, character(1))
  }
  result
}

#' Plot a Curated Cardiac Remodeling Heatmap
#'
#' @description
#' Adds compact cardiac disease Transcript/Protein evidence strips to the
#' existing multi-tissue heatmap and writes only its 600 dpi PNG. Disease
#' directions use the same exercise abundance layer as the displayed panel.
#' No extra result folders, data tables or PDF files are generated.
#'
#' @param modules Ordered flat biological modules containing `title` and
#'   `example_genes`, with rat-style display symbols.
#' @param omic Exercise abundance layer: `Proteomic` or `Transcriptomic`.
#' @param de_lists Named HEART/SKMGN/LIVER differential-result lists.
#' @param feature_to_gene_tbl Project rat-to-human feature annotation table.
#' @param disease_direction_table Saved cardiac disease direction calls.
#' @param disease_tables Named Proteomic/Transcriptomic disease Atlas tables.
#' @param output_dir Remodeling output directory; created by the shared exporter.
#' @param plot_name Output filename stem, without extension.
#' @param width PNG width in inches; default 10.5.
#' @param height PNG height in inches, sized to the displayed row count.
#' @param dpi PNG resolution; defaults to 600.
#'
#' @details
#' Columns remain Heart, SKMGN and Liver, each Female then Male at 1/2/4/8w.
#' Colors show unscaled log2FC versus same-sex SED with endpoints -1/+1.
#' Stars use nominal p <= 0.01; effect-size numbers are never drawn in cells.
#' Disease evidence is a summary of the previous Heart comparison, pooled
#' across available sexes, trends and disease contexts. It does not classify
#' individual tissue/timepoint cells. Rat/human ortholog mapping is retained.
#'
#' @return Invisibly returns the shared heatmap result, including row/column
#'   metadata, original FC/p-value matrices and in-memory disease annotations.
#' @md
plot_cardiac_remodeling_heatmap <- function(
    modules, omic, de_lists, feature_to_gene_tbl,
    disease_direction_table, disease_tables, output_dir, plot_name,
    width = 10.5, height = 4.8, dpi = 600
) {
  # 1. Match curated rat genes to human orthologs and saved disease evidence.
  omic <- match.arg(omic, c("Proteomic", "Transcriptomic"))
  genes <- unlist(lapply(modules, `[[`, "example_genes"), use.names = FALSE)
  gene_mapping <- feature_to_gene_tbl |>
    dplyr::filter(tolower(.data$Omic) == tolower(omic),
                  tolower(.data$rat_gene_name) %in% tolower(genes)) |>
    dplyr::transmute(gene_name = .data$rat_gene_name,
                     human_gene_name = .data$human_gene_name) |>
    dplyr::distinct()
  disease_rows <- summarize_cardiac_disease_row_annotations(
    genes = genes, direction_table = disease_direction_table,
    disease_tables = disease_tables, exercise_view = omic,
    gene_mapping = gene_mapping
  )
  disease_colors <- PARAM.REMODELING_CARDIAC_DISEASE_ANNOTATION_COLORS
  legend_levels <- names(disease_colors)[names(disease_colors) %in% unlist(disease_rows[-1])]
  # 2. Delegate the established multi-tissue layout and PNG export to the shared helper.
  result <- plot_cross_tissue_metabolism_heatmaps(
    tissues = c("HEART", "SKMGN", "LIVER"), modules = modules,
    output_dir = output_dir, de_lists = de_lists,
    feature_to_gene_tbl = feature_to_gene_tbl, omics = omic,
    plot_name = plot_name, timepoints = c("1w", "2w", "4w", "8w"),
    sexes = c("female", "male"), p_cutoff = 0.01,
    color_limits = c(-1, 0, 1),
    function_colors = PARAM.REMODELING_HEATMAP_BLOCK_COLORS,
    title = paste(rep(c("Heart", "SKMGN", "Liver"), each = 2),
                  rep(c("Female", "Male"), times = 3), sep = "\n"),
    split_by_sex = TRUE, show_omic_annotation = FALSE,
    row_annotations_tbl = disease_rows,
    row_annotation_colors = list(Transcript = disease_colors, Protein = disease_colors),
    row_annotation_show_legend = c(Transcript = TRUE, Protein = FALSE),
    row_annotation_legend_param = list(
      Transcript = list(title = "Cardiac disease", at = legend_levels)
    ),
    text_size = 10, width = width, height = height,
    heatmap_cell_width_mm = 4.8, heatmap_cell_height_mm = 4.2,
    output_format = "png", dpi = dpi
  )
  # 3. Retain disease annotations with the returned matrices and metadata.
  result$cardiac_disease_rows <- disease_rows
  invisible(result)
}
