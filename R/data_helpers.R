# Data Io
# Reusable calculations and plotting; display selections are supplied by analysis callers.

.project_data_cache <- new.env(parent = emptyenv())

#' Read an Object from the Explicit Caller Environment
#' @return The requested object; fail with the original missing-object message.
get_required_object <- function(name, envir) {
  if (!exists(name, envir = envir, inherits = TRUE)) {
    stop("Missing required object `", name, "`.", call. = FALSE)
  }
  get(name, envir = envir, inherits = TRUE)
}

#' Complete Optional Columns without Changing Existing Values or Column Types
add_missing_columns <- function(tbl, cols, fill = NA) {
  for (col_i in setdiff(cols, colnames(tbl))) tbl[[col_i]] <- fill
  tbl
}

#' Select the First Available Column in Candidate Priority Order
first_existing_col <- function(candidates, data_names) {
  matched <- intersect(candidates, data_names)
  if (length(matched) == 0) NA_character_ else matched[[1]]
}

#' Normalize Molecular-Layer Labels for Matching
normalize_omic_name <- function(x) {
  tolower(gsub("[^[:alnum:]]", "", as.character(x)))
}

#' Resolve Molecular-Layer Labels with the Original Caller-Specific Aliases
#' @param profile Preserve the distinct alias sets used by the feature heatmap,
#'   metabolic heatmaps, and enrichment trajectories. The supplied display map
#'   always takes precedence over aliases; unknown labels pass through unchanged.
resolve_omic_names <- function(x, omic_name_map, profile = c("feature", "metabolism", "sites")) {
  profile <- match.arg(profile)
  aliases <- c(transcriptomic = "Transcriptomic", proteomic = "Proteomic",
    metabolites = "Metabolites", rrbs = "RRBS", acetylation = "Acetylation",
    phosphorylation = "Phosphorylation", ubiquitination = "Ubiquitination")
  if (profile == "feature") {
    aliases <- c(aliases, atac_seq = "ATAC_seq")
    key <- tolower(x)
  } else {
    aliases <- c(aliases, transcripts = "Transcriptomic", proteins = "Proteomic", atacseq = "ATAC_seq")
    if (profile == "sites") aliases <- c(aliases,
      acetylationsites = "Acetylation", phosphosites = "Phosphorylation",
      ubiquitinationsites = "Ubiquitination", chromatinpeaks = "ATAC_seq", methylationsites = "RRBS")
    key <- normalize_omic_name(x)
  }
  dplyr::case_when(
    x %in% names(omic_name_map) ~ x,
    x %in% unname(omic_name_map) ~ names(omic_name_map)[match(x, unname(omic_name_map))],
    key %in% names(aliases) ~ unname(aliases[key]),
    TRUE ~ as.character(x)
  )
}

#' Prepare Heatmap Feature Annotations without Filtering or Choosing Representatives
prepare_feature_annotations <- function(tbl, omic_name_map, profile) {
  tbl <- add_missing_columns(tbl, c("Omic", "rat_gene_name", "human_gene_name"), NA_character_)
  tbl <- add_missing_columns(tbl, "mapping_priority", Inf)
  tbl %>%
    dplyr::mutate(
      feature_ID = as.character(.data$feature_ID),
      raw_omic = resolve_omic_names(as.character(.data$Omic), omic_name_map, profile),
      omic_pretty = dplyr::coalesce(unname(omic_name_map[.data$raw_omic]), .data$raw_omic),
      gene_name = dplyr::case_when(
        !is.na(.data$rat_gene_name) & .data$rat_gene_name != "" ~ as.character(.data$rat_gene_name),
        !is.na(.data$human_gene_name) & .data$human_gene_name != "" ~ as.character(.data$human_gene_name),
        TRUE ~ .data$feature_ID
      )
    )
}

#' Extract Requested Timewise DE Rows in the Original Omic and Table Order
#' @param targets Data frame with feature_ID and raw_omic columns.
#' @param tissue Optional tissue label prepended for cross-tissue heatmaps.
extract_timewise_de <- function(de_list, targets, timepoints, sexes, tissue = NULL) {
  purrr::imap_dfr(split(targets$feature_ID, targets$raw_omic), function(feature_ids, raw_omic) {
    if (!raw_omic %in% names(de_list) || !is.list(de_list[[raw_omic]]) ||
        !"timewise" %in% names(de_list[[raw_omic]])) return(tibble::tibble())
    result <- de_list[[raw_omic]]$timewise %>%
      dplyr::filter(
        as.character(.data$feature_ID) %in% unname(feature_ids),
        .data$comparison_group %in% timepoints, .data$sex %in% sexes
      ) %>%
      dplyr::transmute(
        raw_omic = raw_omic, feature_ID = as.character(.data$feature_ID),
        sex = as.character(.data$sex), comparison_group = as.character(.data$comparison_group),
        logFC = as.numeric(.data$logFC), p_value = as.numeric(.data$p_value)
      )
    if (!is.null(tissue)) result <- tibble::add_column(result, tissue = rep(tissue, nrow(result)), .before = 1)
    result
  })
}

#' Build a Row/Column Heatmap Matrix from Long-Form Values
#' @details Ordering, missing cells and duplicate-cell behavior follow pivot_wider.
timewise_plot_matrix <- function(data, value) {
  data %>%
    dplyr::select("row_id", "col_id", dplyr::all_of(value)) %>%
    tidyr::pivot_wider(names_from = "col_id", values_from = dplyr::all_of(value)) %>%
    tibble::column_to_rownames("row_id") %>%
    as.matrix()
}

#' Standardize a Feature Using Its Original Sample Mean and Sample SD
zscore_feature_vector <- function(x) {
  x <- as.numeric(x)
  x_sd <- stats::sd(x, na.rm = TRUE)
  if (!is.finite(x_sd) || x_sd == 0) return(rep(NA_real_, length(x)))
  (x - mean(x, na.rm = TRUE)) / x_sd
}

#' Minimum of Numeric Non-Missing Values, Retaining Infinite Values
numeric_min <- function(x) {
  x <- suppressWarnings(as.numeric(x))
  x <- x[!is.na(x)]
  if (length(x) == 0) return(NA_real_)
  min(x)
}

#' Median with the Original Evidence-Table or Profile Missing-Value Rules
#' @param finite_only Profile summaries exclude infinities and retain conversion
#'   warnings; evidence tables exclude NA and suppress conversion warnings.
numeric_median <- function(x, finite_only = FALSE) {
  x <- if (finite_only) as.numeric(x) else suppressWarnings(as.numeric(x))
  x <- x[if (finite_only) is.finite(x) else !is.na(x)]
  if (length(x) == 0) return(NA_real_)
  stats::median(x)
}

#' Remove Assay Suffixes from Metabolite Names for RefMet Matching
clean_metabolite_name <- function(x) {
  x %>%
    as.character() %>%
    stringr::str_remove_all("_feature\\d+$") %>%
    stringr::str_remove_all("_M\\+(NH3|H|H2CO2|Na|K)$") %>%
    stringr::str_replace_all(">.*$", "") %>%
    stringr::str_replace_all("_", " ") %>%
    stringr::str_squish()
}

#' Require Saved Tables Before Any Recalculation
#' @param paths Required file paths.
#' @return Invisibly, the paths; missing files raise an error.
require_saved_tables <- function(paths) {
  missing <- paths[!file.exists(paths)]
  if (length(missing)) stop(
    "Saved analysis files are missing:\n  - ", paste(missing, collapse = "\n  - "),
    "\nRestore these files or explicitly enable the relevant analysis rerun flag.",
    call. = FALSE
  )
  invisible(paths)
}

#' Read Saved TSV Tables with Their Existing Column Names
#' @param paths Named vector/list of TSV paths.
#' @return A named list of data frames; no analysis is recomputed.
read_saved_tables <- function(paths) {
  require_saved_tables(unlist(paths))
  lapply(paths, function(path) as.data.frame(data.table::fread(path)))
}

#' Read or Explicitly Recompute an Analysis Table
#' @param path TSV filename.
#' @param compute Function returning the table on an explicit refresh.
#' @param overwrite Compute and replace the table when TRUE.
#' @param check_names Preserve the original sample/feature read.table behavior.
#' @return The saved or explicitly recomputed table.
read_or_compute_analysis_table <- function(path, compute, overwrite = FALSE, check_names = TRUE,
                                           write_table = NULL) {
  if (!isTRUE(overwrite)) {
    require_saved_tables(path)
    return(utils::read.table(path, sep = "\t", header = TRUE, check.names = check_names))
  }
  value <- compute()
  if (is.null(write_table)) {
    utils::write.table(value, file = path, sep = "\t", row.names = FALSE)
  } else {
    write_table(value, path)
  }
  value
}

#' Embed Saved Figures or Explicitly Draw Them
#' @param paths Expected image filenames.
#' @param draw Function creating missing/refreshed figures from retained inputs.
#' @param overwrite Redraw existing figures when TRUE.
#' @return Images for Quarto; existing result files are preserved by default.
render_saved_plot <- function(paths, draw, overwrite = FALSE) {
  if (isTRUE(overwrite) || !all(file.exists(paths))) draw()
  missing <- paths[!file.exists(paths)]
  if (length(missing)) stop("Expected figures were not created: ", paste(missing, collapse = ", "), call. = FALSE)
  knitr::include_graphics(paths)
}

#' Create a Directory When Needed
#'
#' @description
#' Attempt to create the requested directory and any missing parent directories
#' when it does not already exist. Directory creation warnings are suppressed.
#'
#' @param path Single character path to the directory to create.
#'
#' @return The unchanged input path. This helper does not check whether directory
#'   creation succeeded; subsequent file writes report filesystem failures.
#' @md
safe_mkdir <- function(path) {
  # Keep an existing directory or attempt to create it and its parents.

  if (!dir.exists(path)) {
    dir.create(path, recursive = TRUE, showWarnings = FALSE)
  }
  path
}

#' Create Several Project Directories
#'
#' @description
#' Apply `safe_mkdir()` to each requested path for notebook setup.
#'
#' @param paths Character vector of directory paths to create.
#'
#' @return Invisibly, the character vector returned by applying `safe_mkdir()` to
#'   each path, with the names supplied by `vapply()`.
#' @md
safe_mkdirs <- function(paths) {
  # Initialize each configured notebook output directory.

  invisible(vapply(paths, safe_mkdir, character(1)))
}

#' Read a QS Object Once per R Session
#'
#' @description
#' Read a QS file and cache its object by normalized path. Subsequent calls reuse
#' the in-memory object unless reloading is requested.
#'
#' @param path QS filename to read.
#' @param overwrite Logical; reload the file and replace its cached object when TRUE.
#' @param ... Additional arguments passed to `qs::qread()`.
#'
#' @return The deserialized object stored in the session cache.
#' @md
qread_once <- function(path, overwrite = FALSE, ...) {
  # Resolve the cache key, then reuse or reload the serialized object.

  key <- if (file.exists(path)) {
    normalizePath(path, mustWork = TRUE)
  } else {
    path
  }

  if (!overwrite && exists(key, envir = .project_data_cache, inherits = FALSE)) {
    return(get(key, envir = .project_data_cache, inherits = FALSE))
  }

  value <- qs::qread(path, ...)
  assign(key, value, envir = .project_data_cache)
  value
}

#' Read the Project Feature-to-Gene Mapping
#'
#' @description
#' Read the configured tab-separated annotation table, retaining its original
#' column names and treating quotes and comment characters as literal text.
#'
#' @param path TSV filename; defaults to `PATH.FEATURE_TO_GENE_FILE`.
#'
#' @return A data frame containing feature IDs and gene/PTM annotations.
#' @md
read_feature_to_gene <- function(path = PATH.FEATURE_TO_GENE_FILE) {
  # Read annotation columns without interpreting quotes or comment markers.

  read.table(
    path,
    sep = "\t",
    header = TRUE,
    quote = "",
    comment.char = "",
    stringsAsFactors = FALSE,
    fill = TRUE,
    check.names = FALSE
  )
}

#' Build a Tissue-Specific Session Cache Key
#' @param kind Object type, such as `"norm"` or `"de"`.
#' @param tissue Single tissue code, converted to uppercase.
#' @return Character key in the form `<kind>::<TISSUE>`.
#' @md
.project_cache_key <- function(kind, tissue = "HEART") {
  # Keep normalized and DE objects separate for each tissue.
  paste(kind, toupper(tissue), sep = "::")
}

#' Load Normalized Data Once per Tissue and R Session
#' @description Reuses the tissue's in-memory object; otherwise delegates to
#'   `prepare_and_save_data()`, which reads its QS cache or rebuilds it when absent.
#' @param overwrite Logical; bypass session/disk reuse and rebuild the cache.
#' @return Named list of normalized feature-by-sample omic matrices/data frames.
#' @md
load_norm_data_once <- function(tissue = "HEART", overwrite = FALSE) {
  # Reuse the tissue session cache, or delegate disk loading/rebuilding.
  key <- .project_cache_key("norm", tissue)
  if (!overwrite && exists(key, envir = .project_data_cache, inherits = FALSE)) {
    return(get(key, envir = .project_data_cache, inherits = FALSE))
  }

  value <- prepare_and_save_data(
    raw_data_path = raw_data_path,
    qc_norm_files_path = PATH.QC_NORM_FILES,
    PHENO = PHENO,
    overwrite = overwrite,
    tissue = toupper(tissue)
  )
  assign(key, value, envir = .project_data_cache)
  value
}

#' Load Differential-Analysis Results Once per Tissue and R Session
#' @description Reuses the tissue's in-memory object; otherwise delegates to
#'   `prepare_da_data()`, which reads its QS cache or rebuilds it when absent.
#' @param tissue Single configured tissue code, matched in uppercase.
#' @param overwrite Logical; bypass session/disk reuse and rebuild the cache.
#' @return Named omic list with nested `timewise` and `training` DE tables.
#' @md
load_de_data_once <- function(tissue = "HEART", overwrite = FALSE) {
  # Reuse the tissue session cache, or delegate disk loading/rebuilding.
  key <- .project_cache_key("de", tissue)
  if (!overwrite && exists(key, envir = .project_data_cache, inherits = FALSE)) {
    return(get(key, envir = .project_data_cache, inherits = FALSE))
  }

  value <- prepare_da_data(
    raw_data_path = raw_data_path,
    da_norm_files_path = da_norm_files_path,
    overwrite = overwrite,
    tissue = toupper(tissue)
  )
  assign(key, value, envir = .project_data_cache)
  value
}

#' Load the Feature-to-Gene Mapping Once per Session
#'
#' @description
#' Reuse the annotation table cached under `feature_to_gene`, or read the
#' configured mapping file and cache it when absent or explicitly refreshed.
#'
#' @param overwrite Logical; reread the configured file and replace its cached table.
#'
#' @return The feature-to-gene mapping data frame.
#' @md
load_feature_to_gene_once <- function(overwrite = FALSE) {
  # Reuse the session mapping or refresh it from the configured TSV.

  key <- "feature_to_gene"
  if (!overwrite && exists(key, envir = .project_data_cache, inherits = FALSE)) {
    return(get(key, envir = .project_data_cache, inherits = FALSE))
  }

  value <- read_feature_to_gene()
  assign(key, value, envir = .project_data_cache)
  value
}

#' Build Sample Metadata for a Tissue's Normalized Data
#' @description Takes the union of sample columns across available omics and
#'   joins phenotype training groups. Sex follows the existing BID rule: samples
#'   listed as male in `PHENO` are male; all others are assigned female.
#' @param list_norm_data Named list of feature-by-sample omic matrices/data frames.
#' @param PHENO Phenotype data frame with `bid`, `sex`, and `group` columns.
#' @return Unique sample metadata rows with `Sample`, `Sex`, and `group`.
#' @md
build_project_metadata <- function(list_norm_data, PHENO) {
  # Align the union of this tissue's samples to phenotype sex/group labels.

  allSamples <- unique(unlist(lapply(list_norm_data, colnames)))
  metadata <- data.frame(Sample = allSamples)
  metadata$Sex <- ifelse(
    metadata$Sample %in% PHENO$bid[PHENO$sex == "male"],
    "male",
    "female"
  )

  myPHENO <- PHENO[, c("bid", "group")]
  colnames(myPHENO)[1] <- "Sample"
  myPHENO$Sample <- as.character(myPHENO$Sample)
  unique(dplyr::left_join(metadata, myPHENO))
}

#' Initialize Shared Project Data for One or More Tissues
#'
#' @description Loads normalized matrices, DE results and sample metadata for
#' each requested tissue, then assigns them to the caller's environment. Reuses
#' session objects first, then existing tissue-specific QS files; absent or
#' explicitly overwritten disk caches are rebuilt by the preparation helpers.
#' The feature-to-gene mapping is shared and loaded once per call/session.
#'
#' @details
#' HEART uses `list_norm_data`, `list_de_test`, and `metadata`. Other tissues use
#' suffixes, such as `list_norm_data_SKMGN`, `list_de_test_SKMGN`, and
#' `metadata_SKMGN`, so loading them cannot replace the HEART objects.
#' `feature_to_gene` is shared across tissues. Call in the main document before
#' including analysis pipelines that use these objects. Requires the configured manifests,
#' preparation helpers and `PHENO` to have been loaded by `R/setup.R`.
#'
#' @param tissue One or more configured tissue codes; matched in uppercase.
#'   Duplicate codes are loaded only once. Defaults to `"HEART"`.
#' @param overwrite_norm Logical; rebuild normalized-data caches when `TRUE`.
#' @param overwrite_de Logical; rebuild DE caches when `TRUE`.
#' @param overwrite_feature_to_gene Logical; reread the shared annotation table.
#' @param env Environment receiving the shared and tissue-specific objects;
#'   defaults to the caller's environment.
#'
#' @return Invisibly, for one tissue, a list with `list_norm_data`, `list_de_test`,
#'   `feature_to_gene`, and `metadata` (the original single-tissue return format).
#'   For multiple tissues, a named list of those bundles keyed by tissue code.
#' @md
initialize_project_data <- function(tissue = "HEART",
                                    overwrite_norm = FALSE,
                                    overwrite_de = FALSE,
                                    overwrite_feature_to_gene = FALSE,
                                    env = parent.frame()) {
  # 1. Validate the complete request before assigning any project objects.
  tissues <- unique(toupper(as.character(tissue)))
  supported <- intersect(names(RN7_NORMALIZED_RELATIVE_FILES), names(RN7_DA_RELATIVE_FILES))
  if (!length(tissues) || anyNA(tissues) || any(!tissues %in% supported)) {
    stop("tissue must contain configured codes: ", paste(supported, collapse = ", "), call. = FALSE)
  }
  if (!is.environment(env)) stop("env must be an environment.", call. = FALSE)

  # 2. Read shared annotation once; each tissue keeps its own cached data/metadata.
  feature_to_gene <- load_feature_to_gene_once(overwrite = overwrite_feature_to_gene)
  results <- stats::setNames(lapply(tissues, function(current_tissue) {
    norm <- load_norm_data_once(current_tissue, overwrite = overwrite_norm)
    de <- load_de_data_once(current_tissue, overwrite = overwrite_de)
    meta <- build_project_metadata(norm, PHENO)

    # 3. Preserve HEART names and assign peripheral tissues with explicit suffixes.
    suffix <- if (current_tissue == "HEART") "" else paste0("_", current_tissue)
    assign(paste0("list_norm_data", suffix), norm, envir = env)
    assign(paste0("list_de_test", suffix), de, envir = env)
    assign(paste0("metadata", suffix), meta, envir = env)
    list(list_norm_data = norm, list_de_test = de,
         feature_to_gene = feature_to_gene, metadata = meta)
  }), tissues)
  assign("feature_to_gene", feature_to_gene, envir = env)

  invisible(if (length(results) == 1L) results[[1L]] else results)
}

#' Prepare and Cache Normalized Rn7 Data
#' @description Loads normalized data for all omics, formats them into a consistent
#' structure, and saves the result to a single `.qs` file for fast subsequent loading.
#'
#' @param raw_data_path Root of the Rn7 exports. Relative input filenames come from
#'   config/paths.R; metabolite input paths are configured separately there.
#' @param qc_norm_files_path Cache directory. The tissue-specific filename is selected
#'   from RN7_NORMALIZED_CACHE_FILENAMES; the directory is created before saving.
#' @param PHENO (data.frame) The phenotype data containing sample metadata,
#'   specifically 'viallabel' and 'bid' columns for mapping.
#' @param overwrite (Logical) If `TRUE`, forces reprocessing of the raw data even if a
#'   cached file exists. Defaults to `FALSE`.
#'
#' @param tissue Tissue code: HEART, SKMGN, SKMVL, BLOOD, LIVER, or WATSC.
#'   The configured manifest determines which omic views are available.
#'
#' @return A named list of data frames, where each data frame corresponds to an
#'   omic dataset. Rownames are feature IDs and colnames are sample BIDs.
#' @seealso prepare_da_data()
#' @md
prepare_and_save_data <- function(raw_data_path, qc_norm_files_path, PHENO, overwrite = FALSE, tissue = 'HEART') {
  # Resolve the tissue's cache and input inventory from config/paths.R.
  tissue <- toupper(tissue)
  if (!tissue %in% names(RN7_NORMALIZED_RELATIVE_FILES)) {
    stop("Unsupported tissue: ", tissue, ". Configure its Rn7 input manifest first.")
  }
  output_file <- file.path(qc_norm_files_path, RN7_NORMALIZED_CACHE_FILENAMES[[tissue]])
  if (file.exists(output_file) && !overwrite) {
    message("File already exists. Loading data from ", output_file)
    return(qread_once(output_file))
  }

  # RNA, epigenetic, protein, and PTM inputs use the supplied Rn7 export root.
  input_files <- lapply(RN7_NORMALIZED_RELATIVE_FILES[[tissue]], function(filename) {
    file.path(raw_data_path, filename)
  })
  # Metabolites are exported separately; their full paths are configured by tissue.
  input_files$Metabolites <- PATH.RN7_METABOLITE_NORMALIZED_FILES[[tissue]]
  list_norm_data <- lapply(input_files, function(path) {
    data.frame(data.table::fread(path, header = TRUE), check.names = FALSE)
  })

  # Format matrices to have features as rows and samples as columns
  for(omic in c('Transcriptomic', 'Proteomic', 'Acetylation', 'Phosphorylation', 'Ubiquitination')){
    if(omic %in% names(list_norm_data)){
      rownames(list_norm_data[[omic]]) <- list_norm_data[[omic]]$viallabel
      list_norm_data[[omic]] <- list_norm_data[[omic]][3:nrow(list_norm_data[[omic]]),2:ncol(list_norm_data[[omic]])]
    }
  }

  # ATAC-seq: features are chromosome locations
  if('ATAC_seq' %in% names(list_norm_data)){
    rownames(list_norm_data$ATAC_seq) <- list_norm_data$ATAC_seq$Chr_Location
    list_norm_data$ATAC_seq <- list_norm_data$ATAC_seq[,2:ncol(list_norm_data$ATAC_seq)]
  }

  # RRBS: features are viallabels, convert to numeric
  if('RRBS' %in% names(list_norm_data)){
    rownames(list_norm_data$RRBS) <- make.unique(list_norm_data$RRBS$viallabel)
    list_norm_data$RRBS <- list_norm_data$RRBS[4:nrow(list_norm_data$RRBS),2:ncol(list_norm_data$RRBS)]
    for(i in 1:ncol(list_norm_data$RRBS)){
      list_norm_data$RRBS[,i] <- as.numeric(list_norm_data$RRBS[,i])
    }
  }

  # Metabolites: features are feature_IDs
  rownames(list_norm_data$Metabolites) <- make.unique(list_norm_data$Metabolites$feature_ID)
  list_norm_data$Metabolites <- list_norm_data$Metabolites[,3:ncol(list_norm_data$Metabolites)]

  # Standardize sample names to BIDs using the phenotype table
  for(omic in names(list_norm_data)){
    data <- list_norm_data[[omic]]
    if(omic != 'Metabolites'){
      my_metadata <- data.frame(viallabel = colnames(data))
      my_metadata <- dplyr::left_join(my_metadata, PHENO[, c('viallabel', 'bid')])
      colnames(data) <- my_metadata$bid
    }
    list_norm_data[[omic]] <- data
  }

  dir.create(dirname(output_file), recursive = TRUE, showWarnings = FALSE)
  qs::qsave(list_norm_data, file = output_file, nthreads = 8)

  return(list_norm_data)
}

#' Prepare and Cache Rn7 Differential-Analysis Results
#' @description Loads differential analysis (DA) results for all omics, performs
#' FDR correction on sex-specific p-values, and saves the result to a single
#' `.qs` file.
#'
#' @param raw_data_path Root of the Rn7 exports. Relative input filenames come from
#'   config/paths.R; metabolite input paths are configured separately there.
#' @param da_norm_files_path Cache directory. The tissue-specific filename is selected
#'   from RN7_DA_CACHE_FILENAMES; the directory is created before saving.
#' @param overwrite (Logical) If `TRUE`, forces reprocessing of the raw data even if a
#'   cached file exists. Defaults to `FALSE`.
#'
#' @param tissue Tissue code: HEART, SKMGN, SKMVL, BLOOD, LIVER, or WATSC.
#'   The configured manifest determines which omic views are available.
#'
#' @return A nested list where the first level is the omic name and the second
#'   level is the analysis type ('timewise' or 'training'). Each element contains a
#'   data frame of DA results.
#' @seealso prepare_and_save_data()
#' @md
prepare_da_data <- function(raw_data_path, da_norm_files_path, overwrite = FALSE, tissue = 'HEART') {
  # Resolve the tissue's cache and paired DA exports from config/paths.R.
  tissue <- toupper(tissue)
  if (!tissue %in% names(RN7_DA_RELATIVE_FILES)) {
    stop("Unsupported tissue: ", tissue, ". Configure its Rn7 input manifest first.")
  }
  output_file <- file.path(da_norm_files_path, RN7_DA_CACHE_FILENAMES[[tissue]])
  if (file.exists(output_file) && !overwrite) {
    message("File already exists. Loading data from ", output_file)
    return(qread_once(output_file))
  }

  # Read both timewise and training tables for every configured Rn7 view.
  list_de_test <- lapply(RN7_DA_RELATIVE_FILES[[tissue]], function(files) {
    lapply(files, function(filename) {
      read.table(file.path(raw_data_path, filename), sep = "\t", header = TRUE)
    })
  })
  # Keep the historical fread reader for the separate metabolite exports.
  list_de_test$Metabolites <- lapply(PATH.RN7_METABOLITE_DA_FILES[[tissue]], function(path) {
    data.table::fread(path, sep = "\t", header = TRUE)
  })

  # FDR correction for sex-specific p-values in training-dea files.
  for(omic in names(list_de_test)){
    if (!is.null(list_de_test[[omic]]$training)) {
      data <- list_de_test[[omic]]$training
      if('p_value_female' %in% colnames(data) && 'p_value_male' %in% colnames(data)){
        data <- as.data.frame(data)
        data$'adj_p_value_female' <- p.adjust(data$'p_value_female', method = 'fdr')
        data$'adj_p_value_male' <- p.adjust(data$'p_value_male', method = 'fdr')
        list_de_test[[omic]]$training <- data
      }
    }
  }

  dir.create(dirname(output_file), recursive = TRUE, showWarnings = FALSE)
  qs::qsave(list_de_test, file = output_file, nthreads = 8)
  return(list_de_test)
}
