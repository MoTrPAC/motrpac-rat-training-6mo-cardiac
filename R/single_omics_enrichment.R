# Single Omics Enrichment
# Reusable calculations and plotting; display selections are supplied by analysis callers.

#' Require Existing Single-Omics Analysis Caches
#' @description Stop before any computation if a requested saved input is missing.
#' @param paths Character vector of required cache filenames.
#' @return Invisibly, the unchanged filenames.
.require_single_omics_cache <- function(paths) {
  missing <- paths[!file.exists(paths)]
  if (length(missing)) {
    stop(
      "Saved single-omics inputs are missing:\n  - ",
      paste(missing, collapse = "\n  - "),
      "\nRestore the saved files, or explicitly set ",
      "PARAM.SINGLE_OMICS_REUSE_RESULTS <- FALSE to recompute.",
      call. = FALSE
    )
  }
  invisible(paths)
}

#' Run GO Biological Process GSEA for Each Omic
#'
#' @description
#' Map features to Ensembl genes and run fgsea separately by omic, sex, and timepoint.
#' Reuse the saved per-omic RDS tables by default. No exploratory count plots are made.
#'
#' @details
#' Ranks are sign(effect) times -log10(raw p-value), taking shrunk_logFC, logFC, or zscore
#' in that order. Missing effects receive a positive sign. Duplicate genes retain the
#' feature with largest absolute rank; non-finite and zero ranks are excluded.
#'
#' @param list_de_test Named list of differential-analysis results from
#'   `prepare_da_data()`, with a `timewise` table per omic and optional `training` tables.
#' @param feature_to_gene Data frame with `feature_ID` and `ENSEMBL_ID` columns mapping
#'   features to genes.
#' @param single_omics_results_path Root directory for single-omics results; configured by
#'   `PATH.SINGLE_OMICS_RESULTS`.
#' @param out_subdir Output subdirectory relative to `single_omics_results_path`.
#' @param exclude_omics Character vector of raw omic names excluded from this analysis.
#' @param trim_proteomic_suffix Logical; remove terminal `.<digits>` suffixes from
#'   Proteomic feature IDs before gene mapping.
#' @param skip_if_rds_exists Logical; require and reuse all expected saved RDS results.
#'   Missing caches cause an error. Set FALSE only for an intentional recomputation.
#' @param species Species name supplied to `msigdbr()` for the reference gene sets.
#' @param msig_category MSigDB collection used to obtain reference gene sets (C5 by
#'   default).
#' @param msig_subcategory MSigDB subcollection used for enrichment (GO:BP by default).
#' @param minSize Minimum gene-set size tested by `fgsea()` after matching the ranked
#'   genes.
#' @param maxSize Maximum gene-set size tested by `fgsea()` after matching the ranked
#'   genes.
#'
#' @return
#' Invisibly, a list with `outdir` and `rds_files`. Per-omic RDS tables
#' contain pathway IDs/names, NES, pval, padj, size, leadingEdge, Timepoint, Sex, and Omic.
#' @md
run_single_omics_enrichment_GSEA <- function(
  list_de_test,
  feature_to_gene,                 # expects columns: feature_ID, ENSEMBL_ID
  single_omics_results_path = PATH.SINGLE_OMICS_RESULTS,

  # outputs
  out_subdir = "03.Pathway_enrichment/01.GO/01.GSEA",

  # control
  exclude_omics = c("Metabolites"),
  trim_proteomic_suffix = TRUE,
  skip_if_rds_exists = TRUE,

  # MSigDB / fgsea settings
  species = "Rattus norvegicus",
  msig_category = "C5",
  msig_subcategory = "GO:BP",
  minSize = 10,
  maxSize = 500
) {
  # Reuse saved tables before loading a gene-set database or running fgsea.

  # -------------------------
  # checks
  # -------------------------
  if (!all(c("feature_ID", "ENSEMBL_ID") %in% colnames(feature_to_gene))) {
    stop("feature_to_gene must contain columns: feature_ID, ENSEMBL_ID")
  }
  if (!is.list(list_de_test) || length(list_de_test) == 0) {
    stop("list_de_test must be a non-empty list")
  }

  # -------------------------
  # output folder
  # -------------------------
  outdir <- file.path(single_omics_results_path, out_subdir)
  safe_mkdir(outdir)

  omics_run <- setdiff(names(list_de_test), exclude_omics)
  rds_files <- file.path(outdir, paste0(omics_run, ".RDS"))
  if (isTRUE(skip_if_rds_exists)) {
    .require_single_omics_cache(rds_files)
    return(invisible(list(outdir = outdir, rds_files = rds_files)))
  }

  # -------------------------
  # mappings: feature_ID -> ENSEMBL_ID
  # -------------------------
  conv <- feature_to_gene
  feat2gene <- setNames(as.character(conv$ENSEMBL_ID), as.character(conv$feature_ID))

  # -------------------------
  # MSigDB gene sets: GO:BP (ENSEMBL IDs)
  # -------------------------
  msig_go <- msigdbr::msigdbr(
    species     = species,
    collection    = msig_category,
    subcollection = msig_subcategory
  ) |>
    dplyr::select(gs_id, gs_name, ensembl_gene)

  gene_sets <- split(msig_go$ensembl_gene, msig_go$gs_id)
  goid2name <- msig_go |>
    dplyr::distinct(gs_id, gs_name) |>
    tibble::deframe()

  # -------------------------
  # ranking helpers
  # -------------------------
  pick_effect <- function(df) {
    cand <- c("shrunk_logFC", "logFC", "zscore")
    ok   <- cand[cand %in% names(df)]
    if (length(ok) == 0) return(rep(NA_real_, nrow(df)))
    df[[ok[1]]]
  }

  make_ranks <- function(df) {
    eff <- pick_effect(df)
    # signed if possible else positive
    if (!("p_value" %in% names(df))) {
      stop("timewise table must contain column 'p_value'")
    }
    ifelse(is.na(eff), 1, sign(eff)) * (-log10(df$p_value))
  }

  # -------------------------
  # run per-omic fgsea
  # -------------------------
  for (om in omics_run) {
    rds_file <- file.path(outdir, paste0(om, ".RDS"))

    tw <- list_de_test[[om]]$timewise
    if (is.null(tw) || !is.data.frame(tw) || nrow(tw) == 0) {
      message("[skip] No timewise data for omic: ", om)
      next
    }
    if (!all(c("feature_ID", "comparison_group", "sex", "p_value") %in% names(tw))) {
      message("[skip] Missing required columns in timewise for omic: ", om)
      next
    }

    # Proteomic feature_IDs sometimes have ".<digits>" suffix
    if (isTRUE(trim_proteomic_suffix) && identical(om, "Proteomic")) {
      tw$feature_ID <- sub("\\.[0-9]+$", "", tw$feature_ID)
    }

    res_all <- list()
    ix <- 1L

    for (tp in unique(tw$comparison_group)) {
      for (sx in unique(tw$sex)) {
        dd <- tw |>
          dplyr::filter(comparison_group == tp, sex == sx) |>
          dplyr::mutate(rank = make_ranks(dplyr::cur_data_all())) |>
          dplyr::select(feature_ID, rank)

        dd$ENSEMBL_ID <- unname(feat2gene[dd$feature_ID])
        dd <- dd[!is.na(dd$ENSEMBL_ID), , drop = FALSE]
        if (nrow(dd) == 0) next

        # keep strongest gene if duplicated
        dd <- dd |>
          dplyr::arrange(dplyr::desc(abs(rank))) |>
          dplyr::distinct(ENSEMBL_ID, .keep_all = TRUE)

        stats_vec <- stats::setNames(dd$rank, dd$ENSEMBL_ID)
        stats_vec <- stats_vec[is.finite(stats_vec) & stats_vec != 0]
        if (length(stats_vec) < 10) next

        fg <- fgsea::fgsea(
          pathways = gene_sets,
          stats    = stats_vec,
          minSize  = minSize,
          maxSize  = maxSize
        )

        if (nrow(fg) == 0) next

        fg2 <- fg |>
          dplyr::mutate(
            pathway_id   = .data$pathway,
            pathway_name = unname(goid2name[.data$pathway_id]),
            Timepoint    = tp,
            Sex          = sx,
            Omic         = om
          ) |>
          dplyr::select(
            pathway_id, pathway_name, NES, pval, padj, size,
            leadingEdge, Timepoint, Sex, Omic
          )

        res_all[[ix]] <- fg2
        ix <- ix + 1L
      }
    }

    enr_tbl <- if (length(res_all)) {
      dplyr::bind_rows(res_all)
    } else {
      tibble::tibble(
        pathway_id   = character(),
        pathway_name = character(),
        NES          = numeric(),
        pval         = numeric(),
        padj         = numeric(),
        size         = integer(),
        leadingEdge  = I(list()),
        Timepoint    = character(),
        Sex          = character(),
        Omic         = character()
      )
    }

    saveRDS(enr_tbl, rds_file)
    message("[save] ", rds_file)
  }

  invisible(list(outdir = outdir, rds_files = rds_files))
}

#' Cluster GO Terms Jointly Across Omics
#'
#' @description
#' Pool significant GO terms across omics, combine leading-edge gene overlap with GO
#' semantic similarity, and cluster at distance 1 minus tau. Draw a combined similarity
#' heatmap and omic/cluster summary with curated labels.
#'
#' @details
#' Leading-edge Ensembl identifiers are mapped to rat gene symbols before constructing
#' pooled term gene sets; full MSigDB sets are used when no mapped leading-edge genes
#' remain. Curated labels describe the saved cluster identifiers and must be reviewed after
#' reclustering.
#'
#' @param single_omics_results_path Root directory for single-omics results; configured by
#'   `PATH.SINGLE_OMICS_RESULTS`.
#' @param raw_omic_colors Named character vector mapping raw omic names to colors.
#' @param omic_renaming Named character vector mapping raw omic names to display labels.
#' @param omic_order Character vector defining the order of omic display labels.
#' @param cluster_labels Optional data frame with integer `cluster` and character
#'   `cluster_name` columns containing curated GO cluster names.
#' @param enr_subdir GSEA input subdirectory relative to `single_omics_results_path`.
#' @param out_subdir Output subdirectory relative to `single_omics_results_path`.
#' @param w_overlap Weight of gene overlap in `w_overlap * overlap + (1 - w_overlap) *
#'   semantic_similarity`.
#' @param min_set Minimum reference MSigDB gene-set size for a GO term to be retained.
#' @param max_set Maximum reference MSigDB gene-set size for a GO term to be retained.
#' @param sem_measure GO semantic similarity measure used by GOSemSim; Rel is the default
#'   IC-based measure.
#' @param alpha_sig Maximum adjusted GSEA p-value used to retain significant term
#'   observations.
#' @param tau Similarity cutoff; hierarchical clustering is cut at distance `1 - tau`.
#' @param linkage Linkage method passed to `stats::hclust()`.
#' @param seed Integer random seed used to break clustering ties reproducibly.
#' @param save_png Logical; save PNG plots in addition to drawing them on the active
#'   device.
#' @param png_name Filename of the combined clustering PNG.
#' @param png_width_in PNG output width in inches.
#' @param png_height_in PNG output height in inches.
#' @param png_res PNG resolution in dots per inch.
#' @param skip_if_outputs_exist Logical; require and reuse all saved calculations and
#'   skip existing plot files. Missing caches cause an error; set FALSE to recompute.
#' @param verbose Logical; report saved files and reused results with messages.
#'
#' @return
#' Invisibly, a list with `S_final`, `cl_vec`, `final_table`, `out_dir`, and `png_path` (NA
#' when saving is disabled). Similarity matrices, enrichments, cluster memberships, and the
#' final table are saved as RDS.
#' @md
run_multi_omics_clustering <- function(
  single_omics_results_path, raw_omic_colors, omic_renaming, omic_order,
  cluster_labels = NULL,                 # tibble/data.frame: cluster, cluster_name (optional, used later)
  # ---- paths (relative to single_omics_results_path) ----
  enr_subdir   = "03.Pathway_enrichment/01.GO/01.GSEA",
  out_subdir   = "03.Pathway_enrichment/01.GO/02.Clusters",
  # ---- knobs ----
  w_overlap   = 0.60,
  min_set     = 5,
  max_set     = 500,
  sem_measure = "Rel",
  alpha_sig   = 0.05,
  tau         = 0.10,
  linkage     = "average",
  seed        = 42,
  # ---- saving ----
  save_png    = TRUE,
  png_name    = "Multi_omic_clustering.png",
  png_width_in  = 16,
  png_height_in = 7.5,
  png_res = 600,
  skip_if_outputs_exist = TRUE,
  verbose = TRUE,
  redraw = FALSE
) {
  # Pool GO enrichments, build the joint similarity matrix, and display its clusters.


  set.seed(seed)

  # -------------------------
  # paths
  # -------------------------
  in_dir  <- file.path(single_omics_results_path, enr_subdir)
  out_dir <- file.path(single_omics_results_path, out_subdir)
  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

  png_path          <- file.path(out_dir, png_name)
  rds_Sfinal_path   <- file.path(out_dir, "S_final.RDS")
  rds_final_table   <- file.path(out_dir, "final_table.RDS")
  rds_enr_all_path  <- file.path(out_dir, "enr_all.RDS")
  rds_enr_sig_path  <- file.path(out_dir, "enr_sig.RDS")
  rds_cl_vec_path   <- file.path(out_dir, "cl_vec.RDS")

  # -------------------------
  # helpers
  # -------------------------
  sanitize_sim <- function(M) {
    M <- as.matrix(M)
    if (is.null(rownames(M)) && !is.null(colnames(M))) rownames(M) <- colnames(M)
    if (is.null(colnames(M)) && !is.null(rownames(M))) colnames(M) <- rownames(M)
    if (is.null(rownames(M))) {
      labs <- paste0("GO:", sprintf("%07d", seq_len(nrow(M))))
      rownames(M) <- labs; colnames(M) <- labs
    }
    M[is.na(M)] <- 0
    M <- (M + t(M)) / 2
    diag(M) <- 1
    M[M < 0] <- 0; M[M > 1] <- 1
    M
  }

  map_ensembl_to_symbol <- function(ids, map_tbl) {
    if (length(ids) == 0) return(character(0))
    ids <- unique(as.character(ids))
    hit <- map_tbl$SYMBOL[match(ids, map_tbl$ENSEMBL)]
    unique(toupper(hit[!is.na(hit) & nzchar(hit)]))
  }

  split_genes <- function(x) {
    if (is.null(x)) return(character(0))
    if (is.list(x)) {
      out <- unique(as.character(unlist(x, use.names = FALSE)))
      return(out[!is.na(out) & nzchar(out)])
    }
    y <- unique(unlist(strsplit(as.character(x), "[,;/|\\s]+")))
    y <- y[!is.na(y) & nzchar(y)]
    y
  }

  overlap_coef <- function(a, b) {
    a <- unique(a); b <- unique(b)
    if (!length(a) || !length(b)) return(0)
    length(intersect(a, b)) / min(length(a), length(b))
  }

  term_sim_matrix <- function(go_ids, semData, sem_measure = "Rel") {
    M <- GOSemSim::mgoSim(go_ids, go_ids, semData, measure = sem_measure, combine = NULL)
    M <- as.matrix(M)
    M[is.na(M)] <- 0
    sanitize_sim(M)
  }

  read_one_rds <- function(f) {
    df <- tryCatch(readRDS(f), error = function(e) NULL)
    if (is.null(df) || !is.data.frame(df) || nrow(df) == 0) return(NULL)

    find_col <- function(cands) { hit <- cands[cands %in% names(df)]; if (length(hit)) hit[1] else NA_character_ }
    col_id   <- find_col(c("pathway_id","ID","gs_id","term_id","msig_id"))
    col_name <- find_col(c("pathway_name","Description","term_name","gs_name"))
    col_NES  <- find_col(c("NES","nes","enrichmentScore"))
    col_padj <- find_col(c("padj","qvalue","q_value","qval","FDR"))
    col_time <- find_col(c("Timepoint","timepoint","Time","Stage"))
    col_sex  <- find_col(c("Sex","sex"))
    col_omic <- find_col(c("Omic","omic","layer"))
    col_le   <- find_col(c("leadingEdge","LeadingEdge","core_enrichment","core_enrich","LE","le"))

    req <- c(col_id, col_NES, col_padj, col_time, col_sex, col_omic)
    if (any(is.na(req))) return(NULL)
    LE <- if (!is.na(col_le)) df[[col_le]] else NULL

    tibble(
      msig_id     = as.character(df[[col_id]]),
      term_name   = if (!is.na(col_name)) as.character(df[[col_name]]) else NA_character_,
      NES         = suppressWarnings(as.numeric(df[[col_NES]])),
      padj        = suppressWarnings(as.numeric(df[[col_padj]])),
      Timepoint   = as.character(df[[col_time]]),
      Sex         = as.character(df[[col_sex]]),
      Omic        = as.character(df[[col_omic]]),
      leadingEdge = if (!is.null(LE)) LE else vector("list", length = nrow(df))
    )
  }

  hclust_cut_by_tau <- function(S, tau = 0.10, method = c("average","complete","ward.D2")) {
    stopifnot(is.matrix(S), nrow(S) == ncol(S))
    method <- match.arg(method)
    S <- sanitize_sim(S)
    n <- nrow(S)
    if (n <= 1) {
      cl <- setNames(rep(1L, n), rownames(S))
      return(list(hc = NULL, cl = cl))
    }
    D <- 1 - S
    D[!is.finite(D)] <- 1
    D <- (D + t(D)) / 2
    diag(D) <- 0

    # jitter to avoid ties issues
    set.seed(seed)
    eps <- .Machine$double.eps
    D <- D + eps * matrix(runif(n * n), n, n)
    D <- (D + t(D)) / 2
    diag(D) <- 0

    hc <- stats::hclust(stats::as.dist(D), method = method)
    if (is.unsorted(hc$height)) hc$height <- cummax(hc$height)
    cl <- stats::cutree(hc, h = 1 - tau)
    cl <- cl[rownames(S)]
    list(hc = hc, cl = cl)
  }

  build_go_map <- function(go_ids, enr_df = NULL) {
    go_ids <- unique(na.omit(go_ids))
    msig_part <- tibble(go_id = character(), term_name = character())
    if (!is.null(enr_df) && nrow(enr_df)) {
      if (!"term_name" %in% names(enr_df)) enr_df$term_name <- NA_character_
      msig_part <- enr_df %>%
        filter(!is.na(go_id)) %>%
        distinct(go_id, term_name) %>%
        mutate(term_name = ifelse(is.na(term_name) | term_name == "", NA_character_, term_name))
    }
    missing_ids <- setdiff(go_ids, msig_part$go_id)
    go_part <- tibble(go_id = character(), term_name = character())
    if (length(missing_ids)) {
      go_part <- tibble(
        go_id = missing_ids,
        term_name = unname(AnnotationDbi::Term(GO.db::GOTERM[missing_ids]))
      )
    }
    bind_rows(msig_part, go_part) %>%
      right_join(tibble(go_id = go_ids), by = "go_id") %>%
      mutate(term_name = ifelse(is.na(term_name) | term_name == "", go_id, term_name))
  }

  make_pretty_labels <- function(go_ids, name_lookup) {
    base <- unname(name_lookup[go_ids])
    base[is.na(base) | base == ""] <- go_ids[is.na(base) | base == ""]
    dup <- duplicated(base) | duplicated(base, fromLast = TRUE)
    base[dup] <- paste0(base[dup], " (", go_ids[dup], ")")
    base
  }

  # ---- Computation or loading from cache ----
  if (isTRUE(skip_if_outputs_exist)) {
    .require_single_omics_cache(c(
      rds_Sfinal_path, rds_final_table, rds_cl_vec_path,
      rds_enr_sig_path, rds_enr_all_path
    ))
  }

  can_skip_computation <- skip_if_outputs_exist &&
    file.exists(rds_Sfinal_path) &&
    file.exists(rds_final_table) &&
    file.exists(rds_cl_vec_path) &&
    file.exists(rds_enr_sig_path) &&
    file.exists(rds_enr_all_path)

  if (can_skip_computation) {
    if (isTRUE(verbose)) message("[skip] Loading pre-computed outputs from: ", out_dir)
    S_final     <- readRDS(rds_Sfinal_path)
    final_table <- readRDS(rds_final_table)
    cl_vec      <- readRDS(rds_cl_vec_path)
    enr_sig     <- readRDS(rds_enr_sig_path)
    enr_all     <- readRDS(rds_enr_all_path)
  } else {
    # -------------------------
    # load enrichment
    # -------------------------
    rds_files <- list.files(in_dir, pattern = "^[A-Za-z].*\\.RDS$", full.names = TRUE)
    rds_files <- rds_files[!grepl("_GOSemSim\\.RDS$", rds_files)]
    enr_all <- bind_rows(lapply(rds_files, read_one_rds))
    stopifnot(nrow(enr_all) > 0)

    # MSigDB mapping
    bp <- msigdbr(species = "Rattus norvegicus", collection = "C5", subcollection = "GO:BP") %>% as_tibble()
    bp_map <- bp %>% distinct(msig_id = gs_id, term_name_msig = gs_name, go_id = gs_exact_source)

    msig_sizes <- bp %>%
      transmute(go_id = gs_exact_source, gene_symbol = as.character(gene_symbol)) %>%
      filter(!is.na(go_id), nzchar(go_id), !is.na(gene_symbol), nzchar(gene_symbol)) %>%
      distinct(go_id, gene_symbol) %>%
      dplyr::count(go_id, name = "msig_set_size")

    term2genes_full <- bp %>%
      transmute(go_id = gs_exact_source, gene = as.character(gene_symbol)) %>%
      filter(!is.na(go_id), nzchar(go_id), !is.na(gene), nzchar(gene)) %>%
      group_by(go_id) %>%
      summarise(full_genes = list(unique(toupper(gene))), .groups = "drop")

    enr_all <- enr_all %>%
      left_join(bp_map, by = "msig_id") %>%
      mutate(term_name = if_else(is.na(term_name) | term_name == "", term_name_msig, term_name)) %>%
      filter(!is.na(go_id))

    enr_sig <- enr_all %>% filter(is.finite(padj), padj <= alpha_sig) %>%
      left_join(msig_sizes, by = "go_id") %>%
      mutate(msig_set_size = suppressWarnings(as.numeric(msig_set_size))) %>%
      filter(!is.na(msig_set_size), msig_set_size >= min_set, msig_set_size <= max_set)

    # ENSEMBL -> SYMBOL map from leadingEdge
    all_le_ids <- unique(unlist(lapply(enr_sig$leadingEdge, split_genes), use.names = FALSE))
    all_le_ids <- all_le_ids[grepl("^ENS", all_le_ids)]
    gene_map <- if (length(all_le_ids)) {
      suppressMessages(AnnotationDbi::select(org.Rn.eg.db, keys = unique(all_le_ids),
                                             keytype = "ENSEMBL", columns = "SYMBOL"))
    } else tibble(ENSEMBL = character(), SYMBOL = character())

    enr_sig <- enr_sig %>%
      mutate(
        le_ids    = lapply(leadingEdge, split_genes),
        le_symbol = lapply(le_ids, map_ensembl_to_symbol, map_tbl = gene_map)
      ) %>%
      left_join(term2genes_full, by = "go_id") %>%
      mutate(le_vec = map2(le_symbol, full_genes, ~ if (length(.x) > 0) .x else .y)) %>%
      dplyr::select(-le_ids, -le_symbol)

    stopifnot("le_vec" %in% names(enr_sig))
    stopifnot(all(lengths(enr_sig$le_vec) > 0))

    term2genes <- enr_sig %>%
      group_by(go_id) %>%
      summarise(genes = list(unique(unlist(le_vec, use.names = FALSE))), .groups = "drop")

    go_ids <- term2genes$go_id
    G <- length(go_ids)
    stopifnot(G > 1)

    # -------------------------
    # build S_final
    # -------------------------
    message("Building overlap similarity (gene overlap)...")
    S_ov <- matrix(0, G, G, dimnames = list(go_ids, go_ids))
    for (i in seq_len(G)) {
      S_ov[i, i] <- 1
      if (i < G) for (j in (i + 1):G) {
        s <- overlap_coef(term2genes$genes[[i]], term2genes$genes[[j]])
        S_ov[i, j] <- s; S_ov[j, i] <- s
      }
    }
    S_ov <- sanitize_sim(S_ov)

    message("Building IC semantic similarity (GOSemSim: ", sem_measure, ")...")
    semData <- GOSemSim::godata("org.Rn.eg.db", ont = "BP", computeIC = TRUE)
    S_ic <- term_sim_matrix(go_ids, semData = semData, sem_measure = sem_measure)

    S_final <- sanitize_sim(w_overlap * S_ov + (1 - w_overlap) * S_ic)

    # -------------------------
    # clustering
    # -------------------------
    cl_out <- hclust_cut_by_tau(S_final, tau = tau, method = linkage)
    cl_vec <- as.integer(factor(cl_out$cl))
    names(cl_vec) <- names(cl_out$cl)

    # -------------------------
    # final_table (significant only, restricted to S_final GO IDs)
    # -------------------------
    build_go_map_strict <- function(go_ids, enr_df = NULL) {
      go_ids <- unique(na.omit(as.character(go_ids)))

      enr_part <- tibble(go_id = character(), go_name = character())
      if (!is.null(enr_df) && nrow(enr_df)) {
        name_col <- intersect(c("term_name","term_name_msig","pathway_name","Description","gs_name"), names(enr_df))
        if (length(name_col)) {
          name_col <- name_col[1]
          enr_part <- enr_df %>%
            filter(!is.na(go_id)) %>%
            transmute(go_id = as.character(go_id),
                      go_name = as.character(.data[[name_col]])) %>%
            mutate(go_name = ifelse(is.na(go_name) | go_name == "", NA_character_, go_name)) %>%
            distinct(go_id, go_name)
        }
      }

      missing_ids <- setdiff(go_ids, enr_part$go_id)
      go_part <- tibble(go_id = character(), go_name = character())
      if (length(missing_ids)) {
        go_part <- tibble(go_id = missing_ids,
                          go_name = unname(AnnotationDbi::Term(GO.db::GOTERM[missing_ids])))
      }

      out <- bind_rows(enr_part, go_part) %>%
        right_join(tibble(go_id = go_ids), by = "go_id") %>%
        mutate(go_name = ifelse(is.na(go_name) | go_name == "", go_id, go_name))

      # FORCE 1 row per GO ID
      out %>%
        group_by(go_id) %>%
        summarise(
          go_name = {
            x <- go_name[!is.na(go_name) & nzchar(go_name)]
            if (length(x)) x[1] else dplyr::first(go_id)
          },
          .groups = "drop"
        )
    }

    term_names_map2 <- build_go_map_strict(rownames(S_final), enr_all)

    cluster_map <- tibble(go_id = names(cl_vec), cluster = as.integer(cl_vec))

    final_table <- enr_sig %>%
      filter(go_id %in% rownames(S_final)) %>%
      dplyr::select(Omic, Timepoint, Sex, go_id, NES, padj) %>%
      left_join(term_names_map2, by = "go_id") %>%
      left_join(cluster_map, by = "go_id") %>%
      relocate(Omic, Timepoint, Sex, go_id, go_name, NES, padj, cluster) %>%
      distinct() %>%
      arrange(cluster, Omic, padj, desc(NES))

    # attach cluster labels if provided (but do NOT require them)
    if (!is.null(cluster_labels)) {
      final_table <- final_table %>%
        left_join(cluster_labels, by = "cluster")
    }

    # -------------------------
    # save
    # -------------------------
    saveRDS(S_final, rds_Sfinal_path)
    saveRDS(final_table, rds_final_table)
    saveRDS(enr_all, rds_enr_all_path)
    saveRDS(enr_sig, rds_enr_sig_path)
    saveRDS(cl_vec, rds_cl_vec_path)
    if(isTRUE(verbose)) message("[save] Computation results saved to: ", out_dir)
  }

  # -------------------------
  # pheatmap (always runs)
  # -------------------------
  # Pretty unique GO labels
  term_names_map <- build_go_map(rownames(S_final), enr_all)

  # IMPORTANT: enforce 1 name per go_id (prevents duplicate row.names)
  term_names_map <- term_names_map %>%
    group_by(go_id) %>%
    summarise(
      term_name = {
        x <- term_name[!is.na(term_name) & nzchar(term_name)]
        if (length(x)) x[1] else dplyr::first(go_id)
      },
      .groups = "drop"
    )

  name_lookup <- setNames(term_names_map$term_name, term_names_map$go_id)
  pretty_labs <- make_pretty_labels(rownames(S_final), name_lookup)
  pretty_labs <- setNames(pretty_labs, rownames(S_final))
  id_to_pretty <- pretty_labs

  go2omics <- enr_sig %>%
    distinct(go_id, Omic) %>%
    group_by(go_id) %>%
    summarise(omics = list(sort(unique(Omic))), .groups = "drop") %>%
    { setNames(.$omics, .$go_id) }

  omic_pretty_order <- ifelse(!is.na(omic_renaming[omic_order]),
                              as.character(omic_renaming[omic_order]),
                              omic_order)

  omic_single <- vapply(names(cl_vec), function(g) {
    v <- go2omics[[g]]
    if (is.null(v) || length(v) == 0) return("Unknown")
    if (length(v) == 1) {
      nm <- unname(omic_renaming[v])
      ifelse(is.na(nm) | nm == "", v, nm)
    } else {
      "Multi-omic"
    }
  }, character(1))

  cluster_levels <- sort(unique(as.integer(cl_vec)))
  cluster_label_lookup <- setNames(rep("Other clusters", length(cluster_levels)), cluster_levels)
  curated_cluster_ids <- integer(0)
  if (!is.null(cluster_labels) && all(c("cluster", "cluster_name") %in% names(cluster_labels))) {
    supplied_labels <- cluster_labels %>%
      dplyr::mutate(
        cluster = as.integer(.data$cluster),
        cluster_label = as.character(.data$cluster_name)
      ) %>%
      dplyr::filter(!is.na(.data$cluster_label), .data$cluster_label != "") %>%
      dplyr::select("cluster", "cluster_label") %>%
      dplyr::distinct()
    curated_cluster_ids <- intersect(supplied_labels$cluster, cluster_levels)
    cluster_label_lookup[as.character(supplied_labels$cluster)] <- supplied_labels$cluster_label
  }
  cluster_display <- unname(cluster_label_lookup[as.character(as.integer(cl_vec))])
  cluster_display_levels <- c(
    unname(cluster_label_lookup[as.character(curated_cluster_ids)]),
    "Other clusters"
  ) %>%
    unique()

  # annotation DF (factor levels must match PRETTY labels)
  ann <- data.frame(
    Omic    = factor(omic_single, levels = c(omic_pretty_order, "Multi-omic", "Unknown")),
    Cluster = factor(cluster_display, levels = cluster_display_levels),
    row.names = names(cl_vec)
  )

  # colors (names must match the SAME PRETTY labels)
  omic_cols <- raw_omic_colors
  names(omic_cols) <- ifelse(!is.na(omic_renaming[names(omic_cols)]),
                            as.character(omic_renaming[names(omic_cols)]),
                            names(omic_cols))
  omic_cols <- omic_cols[omic_pretty_order]
  omic_cols <- c(omic_cols, "Multi-omic" = "#BDBDBD", "Unknown" = "#969696")


  named_cluster_levels <- setdiff(levels(ann$Cluster), "Other clusters")
  n_named_clusters <- length(named_cluster_levels)
  named_cluster_cols <- if (n_named_clusters > 0) {
    stats::setNames(
      grDevices::hcl(
        h = seq(15, 375, length.out = n_named_clusters + 1)[seq_len(n_named_clusters)],
        c = 75,
        l = 65
      ),
      named_cluster_levels
    )
  } else {
    character(0)
  }
  cl_cols <- c(named_cluster_cols, "Other clusters" = "#BDBDBD")
  cl_cols <- cl_cols[levels(ann$Cluster)]

  wrap_legend_label <- function(x, width = 28) {
    vapply(strwrap(as.character(x), width = width, simplify = FALSE), paste, collapse = "\n", character(1))
  }

  make_discrete_legend_plot <- function(labels, colors, title, ncol = 1, text_size = 3.6) {
    labels <- as.character(labels)
    colors <- colors[labels]
    n <- length(labels)
    nrow_legend <- ceiling(n / ncol)
    legend_df <- tibble::tibble(
      label = labels,
      label_wrapped = wrap_legend_label(labels),
      color = unname(colors),
      col = floor((seq_along(labels) - 1) / nrow_legend) + 1,
      row = ((seq_along(labels) - 1) %% nrow_legend) + 1
    ) %>%
      dplyr::mutate(
        x = (.data$col - 1) * 1.45,
        y = -(.data$row)
      )

    ggplot2::ggplot(legend_df, ggplot2::aes(.data$x, .data$y)) +
      ggplot2::annotate(
        "text",
        x = 0,
        y = 0,
        label = title,
        hjust = 0,
        vjust = 0.5,
        fontface = "bold",
        size = text_size + 0.6
      ) +
      ggplot2::geom_tile(
        ggplot2::aes(fill = .data$label),
        width = 0.10,
        height = 0.58,
        color = "grey40",
        linewidth = 0.15
      ) +
      ggplot2::geom_text(
        ggplot2::aes(x = .data$x + 0.12, label = .data$label_wrapped),
        hjust = 0,
        vjust = 0.5,
        size = text_size,
        lineheight = 0.9
      ) +
      ggplot2::scale_fill_manual(values = stats::setNames(colors, labels), guide = "none") +
      ggplot2::coord_cartesian(
        xlim = c(-0.04, max(legend_df$x) + 1.35),
        ylim = c(min(legend_df$y) - 0.5, 0.5),
        clip = "off"
      ) +
      ggplot2::theme_void() +
      ggplot2::theme(plot.margin = grid::unit(c(1, 1, 1, 1), "mm"))
  }

  omic_legend_labels <- intersect(names(omic_cols), unique(as.character(ann$Omic)))
  omic_legend_labels <- omic_legend_labels[!is.na(omic_legend_labels)]
  omic_legend_plot <- make_discrete_legend_plot(
    labels = omic_legend_labels,
    colors = omic_cols,
    title = "Omic",
    ncol = 1,
    text_size = 4.1
  )
  cluster_legend_plot <- make_discrete_legend_plot(
    labels = levels(ann$Cluster),
    colors = cl_cols,
    title = "Cluster",
    ncol = 2,
    text_size = 3.3
  )

  hc_full <- hclust_cut_by_tau(S_final, tau = 0, method = linkage)$hc

  S_plot <- S_final
  rownames(S_plot) <- pretty_labs[rownames(S_plot)]
  colnames(S_plot) <- pretty_labs[colnames(S_plot)]

  id_to_pretty <- setNames(pretty_labs, names(pretty_labs))
  ann_plot <- ann
  rownames(ann_plot) <- id_to_pretty[rownames(ann)]
  ann_plot <- ann_plot[rownames(S_plot), , drop = FALSE]

  p <- pheatmap::pheatmap(
    S_plot,
    color = colorRampPalette(c("white", "orangered", "darkred"))(100),
    breaks = seq(0, 1, length.out = 101),
    cluster_rows = hc_full,
    cluster_cols = hc_full,
    show_rownames = FALSE,
    show_colnames = FALSE,
    annotation_row = ann_plot,
    annotation_col = ann_plot,
    annotation_colors = list(Omic = omic_cols, Cluster = cl_cols),
    annotation_legend = FALSE,
    annotation_names_row = FALSE,
    annotation_names_col = FALSE,
    main = sprintf("Multi-omic GO themes (tau=%.2f, K=%d, n=%d)", tau, length(unique(as.integer(cl_vec))), nrow(S_plot)),
    border_color = NA,
    fontsize = 9,
    silent = TRUE
  )

  legend_grob <- gridExtra::arrangeGrob(
    ggplot2::ggplotGrob(omic_legend_plot),
    ggplot2::ggplotGrob(cluster_legend_plot),
    ncol = 1,
    heights = grid::unit.c(grid::unit(1.35, "in"), grid::unit(1, "null"))
  )
  final_grob <- gridExtra::arrangeGrob(
    p$gtable,
    legend_grob,
    ncol = 2,
    widths = grid::unit.c(grid::unit(1, "null"), grid::unit(5.5, "in"))
  )

  if (save_png && (!isTRUE(skip_if_outputs_exist) || isTRUE(redraw) || !file.exists(png_path))) {
    png(png_path, units = "in", height = png_height_in, width = png_width_in, res = png_res)
    grid::grid.draw(final_grob)
    dev.off()
    if (isTRUE(verbose)) message("[save] ", png_path)
  } else if (save_png) {
    if (isTRUE(verbose)) message("[skip] plot file exists: ", png_path)
  }

  grid::grid.newpage()
  grid::grid.draw(final_grob)

  invisible(list(
    S_final     = S_final,
    cl_vec      = cl_vec,
    final_table = final_table,
    out_dir     = out_dir,
    png_path    = if (save_png) png_path else NA_character_
  ))
}

#' Plot GO Cluster Composition and Temporal Responses
#'
#' @description
#' Read the joint enrichment table, apply significance and unique-term size filters, attach
#' curated biological names, and draw the omic composition heatmap and sex/timepoint
#' cluster summary.
#'
#' @details
#' Curated names are applied in memory without overwriting the saved clustering table.
#' Existing plot PNGs are reused when requested, so disable reuse to update exported
#' figures after changing labels or styling.
#'
#' @param single_omics_results_path Root directory for single-omics results; configured by
#'   `PATH.SINGLE_OMICS_RESULTS`.
#' @param raw_omic_colors Named character vector mapping raw omic names to colors.
#' @param omic_renaming Named character vector mapping raw omic names to display labels.
#' @param omic_order Character vector defining the order of omic display labels.
#' @param cluster_labels Optional data frame with integer `cluster` and character
#'   `cluster_name` columns containing curated GO cluster names.
#' @param min_cluster_size Minimum number of unique significant GO terms required to retain
#'   a cluster in summary plots.
#' @param alpha_sig Maximum adjusted GSEA p-value used to retain significant term
#'   observations.
#' @param out_subdir Output subdirectory relative to `single_omics_results_path`.
#' @param final_table_name Filename of the RDS table joining GO enrichments to multi-omic
#'   clusters.
#' @param save_png Logical; save PNG plots in addition to drawing them on the active
#'   device.
#' @param heatmap_png Filename of the GO composition heatmap with curated cluster names.
#' @param mainplot_png Filename of the GO cluster/timepoint summary plot.
#' @param heatmap_width_in GO composition heatmap output width in inches.
#' @param heatmap_height_in GO composition heatmap output height in inches.
#' @param heatmap_max_color Color at the high end of the GO percentage heatmap scale.
#' @param mainplot_width_in Cluster/timepoint plot output width in inches.
#' @param mainplot_height_in Cluster/timepoint plot output height in inches.
#' @param female_color Color used for female observations.
#' @param male_color Color used for male observations.
#' @param png_res PNG resolution in dots per inch.
#' @param skip_if_outputs_exist Logical; skip writing existing plot PNGs. Both summaries
#'   are still recomputed and displayed.
#' @param verbose Logical; report saved files and reused results with messages.
#'
#' @return
#' Invisibly, a list with `out_dir`, `final_table_path`, `heatmap_path`, `mainplot_path`,
#' and the ggplot `p_main`. Plots are drawn and optionally saved.
#' @md
run_final_plots <- function(
  single_omics_results_path, raw_omic_colors, omic_renaming, omic_order,
  cluster_labels = NULL,            # tibble: cluster, cluster_name (optional)
  min_cluster_size = 10,
  alpha_sig = 0.05,
  # Joint GO clustering outputs:
  out_subdir = "03.Pathway_enrichment/01.GO/02.Clusters",
  final_table_name = "final_table.RDS",
  # saving
  save_png = TRUE,
  heatmap_png = "Heatmap_go_per_omic_name.png",
  mainplot_png = "Main_cluster_timepoint_plot.png",
  heatmap_width_in = 15,
  heatmap_height_in = 6.5,
  heatmap_max_color = "#8C1515",
  mainplot_width_in = 12,
  mainplot_height_in = 5.8,
  female_color = "#E377C2",
  male_color = "#1F78B4",
  png_res = 600,
  skip_if_outputs_exist = TRUE,
  verbose = TRUE
) {
  # Attach curated cluster names and summarize omic composition and timepoint responses.


  # -------------------------
  # paths + IO
  # -------------------------
  out_dir <- file.path(single_omics_results_path, out_subdir)
  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

  final_table_path <- file.path(out_dir, final_table_name)
  stopifnot(file.exists(final_table_path))

  heatmap_path <- file.path(out_dir, heatmap_png)
  mainplot_path <- file.path(out_dir, mainplot_png)

  final_table <- readRDS(final_table_path)
  stopifnot(all(c("Omic","Timepoint","Sex","go_id","NES","padj","cluster") %in% names(final_table)))

  # ensure numeric
  final_table <- final_table %>%
    mutate(
      padj = suppressWarnings(as.numeric(padj)),
      NES  = suppressWarnings(as.numeric(NES)),
      cluster = suppressWarnings(as.integer(cluster))
    )

  # apply significance filter (safe)
  ft_sig <- final_table %>%
    filter(is.finite(padj), padj <= alpha_sig)

  # -------------------------
  # attach cluster_name (argument)
  # -------------------------
  if (!is.null(cluster_labels)) {
    stopifnot(all(c("cluster","cluster_name") %in% names(cluster_labels)))
    # Defensively remove cluster_name if it exists to avoid .x/.y suffixes on join
    if ("cluster_name" %in% names(ft_sig)) {
      ft_sig <- ft_sig %>% dplyr::select(-"cluster_name")
    }
    ft_sig <- ft_sig %>% dplyr::left_join(cluster_labels, by = "cluster")
  } else if (!("cluster_name" %in% names(ft_sig))) {
    ft_sig$cluster_name <- NA_character_
  }

  cluster_name_map <- ft_sig %>%
    distinct(cluster, cluster_name) %>%
    mutate(cluster_name = ifelse(is.na(cluster_name) | cluster_name == "",
                                 paste0("Cluster ", cluster),
                                 cluster_name))

  # Reuse the same named-cluster color logic as the multi-omic clustering legend.
  cluster_label_order <- if (!is.null(cluster_labels) && all(c("cluster", "cluster_name") %in% names(cluster_labels))) {
    cluster_labels %>%
      dplyr::mutate(
        cluster = as.integer(.data$cluster),
        cluster_name = as.character(.data$cluster_name)
      ) %>%
      dplyr::filter(!is.na(.data$cluster_name), .data$cluster_name != "") %>%
      dplyr::distinct(.data$cluster, .data$cluster_name)
  } else {
    tibble::tibble(cluster = integer(), cluster_name = character())
  }
  named_cluster_levels <- unique(cluster_label_order$cluster_name)
  named_cluster_cols <- if (length(named_cluster_levels) > 0) {
    stats::setNames(
      grDevices::hcl(
        h = seq(15, 375, length.out = length(named_cluster_levels) + 1)[seq_along(named_cluster_levels)],
        c = 75,
        l = 65
      ),
      named_cluster_levels
    )
  } else {
    character(0)
  }
  cluster_name_colors <- c(named_cluster_cols, "Other clusters" = "#BDBDBD")

  # -------------------------
  # keep clusters by size
  # -------------------------
  cluster_sizes <- ft_sig %>%
    distinct(cluster, go_id) %>%
    dplyr::count(cluster, name = "size") %>%
    left_join(cluster_name_map, by = "cluster")

  keep_clusters <- cluster_sizes %>% filter(size >= min_cluster_size)

  if (nrow(keep_clusters) == 0) {
    stop("No clusters pass min_cluster_size=", min_cluster_size, " after padj filtering.")
  }

  # order columns by decreasing size
  col_order <- keep_clusters %>% arrange(desc(size), cluster)
  col_levels <- col_order$cluster_name

  # helper: map raw omic -> pretty
  map_pretty <- function(x, map_vec) {
    x <- as.character(x)
    out <- unname(map_vec[x])
    out[is.na(out) | out == ""] <- x[is.na(out) | out == ""]
    out
  }

  # =========================
  # (1) Heatmap: % (with counts)
  # =========================
  counts <- ft_sig %>%
    filter(cluster %in% keep_clusters$cluster) %>%
    distinct(cluster, cluster_name, Omic, go_id) %>%
    dplyr::count(cluster, cluster_name, Omic, name = "n") %>%
    left_join(keep_clusters %>% dplyr::select(cluster, size), by = "cluster") %>%
    mutate(
      pct = 100 * n / size,
      OmicPretty = map_pretty(Omic, omic_renaming)
    )

  # omic row order (drop Metabolites from display)
  omic_levels_all <- c(omic_order, setdiff(sort(unique(counts$OmicPretty)), omic_order))
  omic_levels <- setdiff(omic_levels_all, "Metabolites")

  counts <- counts %>%
    mutate(
      OmicPretty = factor(OmicPretty, levels = omic_levels),
      ColLabel   = factor(cluster_name, levels = col_levels)
    ) %>%
    group_by(OmicPretty, ColLabel) %>%
    summarise(pct = sum(pct), n = sum(n), .groups = "drop") %>%
    filter(!is.na(OmicPretty))

  mat_pct <- counts %>%
    dplyr::select(OmicPretty, ColLabel, pct) %>%
    complete(OmicPretty, ColLabel, fill = list(pct = 0)) %>%
    pivot_wider(names_from = ColLabel, values_from = pct) %>%
    mutate(OmicPretty = factor(OmicPretty, levels = omic_levels)) %>%
    arrange(OmicPretty) %>%
    tibble::column_to_rownames("OmicPretty") %>%
    as.matrix()

  lab_mat <- counts %>%
    dplyr::select(OmicPretty, ColLabel, n) %>%
    complete(OmicPretty, ColLabel, fill = list(n = 0L)) %>%
    pivot_wider(names_from = ColLabel, values_from = n) %>%
    mutate(OmicPretty = factor(OmicPretty, levels = rownames(mat_pct))) %>%
    arrange(OmicPretty) %>%
    tibble::column_to_rownames("OmicPretty") %>%
    as.matrix()

  omic_cols_pretty <- setNames(raw_omic_colors, names(raw_omic_colors))
  names(omic_cols_pretty) <- omic_renaming[names(omic_cols_pretty)]
  omic_cols_pretty <- omic_cols_pretty[names(omic_cols_pretty) %in% rownames(mat_pct)]
  omic_cols_pretty <- omic_cols_pretty[names(omic_cols_pretty) != "Metabolites"]

  ha_row <- rowAnnotation(
    Omic = factor(rownames(mat_pct), levels = names(omic_cols_pretty)),
    col  = list(Omic = omic_cols_pretty),
    show_annotation_name = FALSE,
    annotation_legend_param = list(title = "Omic")
  )

  col_fun <- circlize::colorRamp2(
    c(0, 25, 50, 75, 100),
    c("white", "#fcbba1", "#fb6a4a", "#ef3b2c", heatmap_max_color)
  )

  # Add blank spacer columns so the first long rotated labels can extend left
  # without being clipped by the heatmap label viewport.
  n_spacer_cols <- 2L
  spacer_mat <- matrix(NA_real_, nrow = nrow(mat_pct), ncol = n_spacer_cols)
  rownames(spacer_mat) <- rownames(mat_pct)
  colnames(spacer_mat) <- c(" ", "  ")
  spacer_lab <- matrix(0L, nrow = nrow(lab_mat), ncol = n_spacer_cols)
  rownames(spacer_lab) <- rownames(lab_mat)
  colnames(spacer_lab) <- colnames(spacer_mat)
  mat_pct_plot <- cbind(spacer_mat, mat_pct)
  lab_mat_plot <- cbind(spacer_lab, lab_mat)

  draw_go_per_omic_heatmap <- function() {
    # Keep extra canvas space for the long rotated cluster labels.
    ComplexHeatmap::draw(
      ha_row + ht,
      heatmap_legend_side = "right",
      annotation_legend_side = "right",
      padding = grid::unit(c(2, 3, 24, 12), "mm")
    )
  }

  ht <- Heatmap(
    mat_pct_plot,
    name = "Percent (%)",
    col = col_fun,
    na_col = "white",
    cluster_rows = FALSE,
    cluster_columns = FALSE,
    row_names_side = "left",
    column_names_rot = 30,
    column_names_gp = gpar(fontsize = 14),
    column_names_max_height = grid::unit(50, "mm"),
    rect_gp = gpar(col = "grey70", lwd = 0.6),
    cell_fun = function(j, i, x, y, w, h, fill) {
      if (j <= n_spacer_cols) {
        grid.rect(x, y, w, h, gp = gpar(fill = "white", col = "white"))
      } else if (lab_mat_plot[i, j] > 0) {
        grid.text(as.character(lab_mat_plot[i, j]), x, y, gp = gpar(fontsize = 16))
      }
    },
    heatmap_legend_param = list(direction = "vertical")
  )

  # Always draw plot to report
  draw_go_per_omic_heatmap()

  if (save_png) {
    if (!skip_if_outputs_exist || !file.exists(heatmap_path)) {
      png(heatmap_path, units = "in", height = heatmap_height_in, width = heatmap_width_in, res = png_res)
      draw_go_per_omic_heatmap()
      dev.off()
      if (isTRUE(verbose)) message("[save] ", heatmap_path)
    } else {
      if (isTRUE(verbose)) message("[skip] plot exists: ", heatmap_path)
    }
  }

  # =========================
  # (2) Main big plot
  # =========================
  tp_levels <- c("1w","2w","4w","8w")

  # Y-axis order follows the curated clustering legend, with any unnamed clusters last.
  y_display_order <- c(
    cluster_label_order %>%
      dplyr::filter(.data$cluster %in% keep_clusters$cluster) %>%
      dplyr::pull(.data$cluster_name),
    keep_clusters %>%
      dplyr::filter(!.data$cluster %in% cluster_label_order$cluster) %>%
      dplyr::arrange(.data$cluster) %>%
      dplyr::pull(.data$cluster_name)
  ) %>%
    unique()
  y_levels <- rev(y_display_order)

  agg <- ft_sig %>%
    filter(cluster %in% keep_clusters$cluster) %>%
    mutate(
      OmicPretty   = map_pretty(Omic, omic_renaming),
      Timepoint    = factor(Timepoint, levels = tp_levels, ordered = TRUE),
      cluster_name = ifelse(is.na(cluster_name) | cluster_name == "",
                            paste0("Cluster ", cluster), cluster_name),
      cluster_name = factor(cluster_name, levels = y_levels)
    ) %>%
    group_by(OmicPretty, cluster_name, Timepoint, Sex) %>%
    summarise(
      min_padj = min(padj, na.rm = TRUE),
      nes_at_min = {
        ok <- is.finite(padj)
        if (any(ok)) {
          idx <- which.min(replace(padj, !ok, Inf))
          NES[idx]
        } else NA_real_
      },
      .groups = "drop"
    ) %>%
    filter(is.finite(min_padj)) %>%
    mutate(
      log10p = -log10(pmax(min_padj, .Machine$double.xmin)),
      Direction = case_when(
        is.finite(nes_at_min) & nes_at_min > 0 ~ "Positive",
        is.finite(nes_at_min) & nes_at_min < 0 ~ "Negative",
        TRUE                                   ~ "Neutral"
      ),
      Sex = case_when(
        tolower(trimws(as.character(Sex))) == "female" ~ "Female",
        tolower(trimws(as.character(Sex))) == "male" ~ "Male",
        TRUE ~ as.character(Sex)
      ),
      Sex = factor(Sex, levels = c("Female","Male")),
      Direction = factor(Direction, levels = c("Negative","Neutral","Positive")),
      log10p_clamped = pmax(log10p, 0)
    )

  # facet order from omic_order
  omic_pretty_order <- unname(ifelse(!is.na(omic_renaming[omic_order]),
                                     as.character(omic_renaming[omic_order]),
                                     omic_order))
  agg <- agg %>%
    mutate(
      OmicPretty = factor(
        OmicPretty,
        levels = c(omic_pretty_order, setdiff(sort(unique(as.character(OmicPretty))), omic_pretty_order))
      )
    )

  # alternating row bands
  y_labs <- levels(agg$cluster_name)
  band_df <- data.frame(
    ymin = which(seq_along(y_labs) %% 2 == 0) - 0.5,
    ymax = which(seq_along(y_labs) %% 2 == 0) + 0.5,
    xmin = -Inf, xmax = Inf
  )
  escape_html <- function(x) {
    x <- gsub("&", "&amp;", x, fixed = TRUE)
    x <- gsub("<", "&lt;", x, fixed = TRUE)
    x <- gsub(">", "&gt;", x, fixed = TRUE)
    x
  }
  y_label_cols <- cluster_name_colors[y_labs]
  y_label_cols[is.na(y_label_cols)] <- cluster_name_colors[["Other clusters"]]
  y_axis_labels <- stats::setNames(
    sprintf("<span style='color:%s'>%s</span>", y_label_cols, escape_html(y_labs)),
    y_labs
  )
  sex_cols <- c(Female = female_color, Male = male_color)
  direction_breaks <- intersect(c("Negative", "Neutral", "Positive"), unique(as.character(agg$Direction)))

  p_main <- ggplot(agg, aes(x = Timepoint, y = cluster_name)) +
    geom_rect(
      data = band_df, inherit.aes = FALSE,
      aes(xmin = xmin, xmax = xmax, ymin = ymin, ymax = ymax),
      fill = "grey93", color = NA
    ) +
    geom_point(
      aes(shape = Direction, color = Sex, size = log10p_clamped),
      fill = NA, alpha = 0.95, stroke = 0.9, na.rm = TRUE
    ) +
    facet_wrap(
      ~ OmicPretty,
      nrow = 1,
      labeller = ggplot2::labeller(OmicPretty = ggplot2::label_wrap_gen(width = 15))
    ) +
    scale_y_discrete(limits = y_levels, labels = y_axis_labels) +
    scale_shape_manual(
      values = c(Negative = 25, Neutral = 22, Positive = 24),
      breaks = direction_breaks,
      drop = FALSE
    ) +
    scale_color_manual(values = sex_cols, drop = FALSE) +
    scale_size_continuous(name = expression(-log[10](padj)),
                          range = c(2, 6.5)) +
    labs(x = "Timepoint", y = "Cluster category",
         color = "Sex", shape = "NES direction") +
    theme_bw(base_size = 12) +
    theme(
      panel.grid.major.x = element_line(color = "grey90"),
      panel.grid.major.y = element_blank(),
      panel.grid.minor   = element_blank(),
      strip.background   = element_rect(fill = "grey92", color = NA),
      strip.text         = element_text(face = "bold", lineheight = 0.95),
      axis.text.y        = ggtext::element_markdown(),
      legend.position    = "right"
    ) +
    guides(
      color = guide_legend(override.aes = list(shape = 21, size = 4, fill = NA)),
      shape = guide_legend(override.aes = list(color = "grey25", fill = NA, size = 4))
    )

  # Always draw plot to report
  print(p_main)

  if (save_png) {
    if (!skip_if_outputs_exist || !file.exists(mainplot_path)) {
      ggsave(mainplot_path, p_main, width = mainplot_width_in, height = mainplot_height_in, dpi = png_res)
      if (isTRUE(verbose)) message("[save] ", mainplot_path)
    } else {
      if (isTRUE(verbose)) message("[skip] plot exists: ", mainplot_path)
    }
  }

  invisible(list(
    out_dir = out_dir,
    final_table_path = final_table_path,
    heatmap_path = heatmap_path,
    mainplot_path = mainplot_path,
    p_main = p_main
  ))
}

#' Enrich and Cluster Metabolomic Pathways with FELLA
#'
#' @description
#' Map metabolites to KEGG compounds, split significant inputs by sex, timepoint, and fold-
#' change direction, and run FELLA against a prebuilt database. Cluster enriched pathways
#' by Jaccard overlap of network-connected input compounds.
#'
#' @details
#' Raw metabolite p-values select FELLA inputs. The compound sets called
#' leading_edge_metabolites are extracted from connected components in the undirected FELLA
#' result graph and are not GSEA leading edges. Saved calculations are reused only when
#' FELLA, Jaccard, and cluster-table RDS files all exist. Reuse mode stops if any
#' cache is missing, before loading FELLA or querying KEGG.
#'
#' @param data Metabolite DA data frame with name (or KEGG_CID), sex, timepoint, logFC, and
#'   raw p-value columns; documented aliases are accepted in the implementation.
#' @param fella_db_dir Directory containing the prebuilt rat FELLA database; this function
#'   loads it without rebuilding it.
#' @param cache_rds Full path to the cached list mapping metabolite names to KEGG compound
#'   IDs.
#' @param out_folder_name Output folder name created beside `fella_db_dir` under the
#'   metabolomic parent directory.
#' @param p_cut Maximum raw feature p-value for metabolites included in FELLA inputs.
#' @param min_input_size Minimum number of distinct mapped compounds per
#'   sex/timepoint/direction needed to run FELLA.
#' @param methods_to_run Character vector of FELLA methods; diffusion is the default.
#' @param fella_threshold Threshold supplied to FELLA result-table and result-graph
#'   generation.
#' @param use_name_to_cid Logical; fill missing KEGG compound IDs by cached name lookup and
#'   KEGG queries when TRUE.
#' @param t_cut Distance threshold for cutting the pathway dendrogram built from `1 -
#'   Jaccard`.
#' @param linkage Linkage method passed to `stats::hclust()`.
#' @param skip_if_outputs_exist Logical; require and reuse the saved FELLA, Jaccard and
#'   pathway-cluster RDS files. Set FALSE only for an intentional recomputation.
#' @param verbose Logical; report saved files and reused results with messages.
#'
#' @return
#' Invisibly, a list with `out_dir`, `fella_table`, `jaccard_matrix`, `cluster_table`,
#' and saved paths in `files`. No standalone metabolomic plots are generated.
#' @md
run_metabolomic_fella_enrichment_clustering <- function(
  data, fella_db_dir, cache_rds,
  # outputs: create sibling folder under the metabolomic parent
  out_folder_name = "02.Pathway_clusters",

  # FELLA / mapping knobs
  p_cut          = 0.01,
  min_input_size = 3,
  methods_to_run = c("diffusion"),
  fella_threshold = 0.05,
  use_name_to_cid = TRUE,

  # clustering knobs
  t_cut   = 0.5,         # cut on distance (1 - Jaccard)
  linkage = "average",

  # saving
  skip_if_outputs_exist = TRUE,
  verbose = TRUE
) {
  # Reuse saved FELLA and pathway-cluster tables without rerunning enrichment.


  safe_mkdir <- function(path) dir.create(path, recursive = TRUE, showWarnings = FALSE)

  # -------------------------
  # output folder = sibling of 01.FELLA_database / cache
  # -------------------------
  base_dir <- dirname(normalizePath(fella_db_dir, winslash = "/", mustWork = FALSE))
  if (!dir.exists(base_dir)) base_dir <- dirname(normalizePath(cache_rds, winslash = "/", mustWork = FALSE))
  out_dir <- file.path(base_dir, out_folder_name)
  safe_mkdir(out_dir)

  # outputs
  fella_rds <- file.path(out_dir, "fella_results_by_sex_timepoint.rds")
  fella_csv <- file.path(out_dir, "fella_results_by_sex_timepoint.csv")
  unmapped_csv <- file.path(out_dir, "UNMAPPED_names.csv")

  jaccard_rds <- file.path(out_dir, "jaccard_matrix.rds")
  cluster_tbl_csv <- file.path(out_dir, "pathway_clusters_table.csv")
  cluster_tbl_rds <- file.path(out_dir, "pathway_clusters_table.rds")

  # --- Computation or loading ---
  if (isTRUE(skip_if_outputs_exist)) {
    .require_single_omics_cache(c(fella_rds, jaccard_rds, cluster_tbl_rds))
  }

  can_skip_computation <- skip_if_outputs_exist &&
    file.exists(fella_rds) && file.exists(jaccard_rds) && file.exists(cluster_tbl_rds)

  if (can_skip_computation) {
    if (isTRUE(verbose)) message("[skip] Loading pre-computed results from: ", out_dir)
    fella_table <- readRDS(fella_rds)
    jaccard_matrix <- readRDS(jaccard_rds)
    cluster_table <- readRDS(cluster_tbl_rds)
  } else {
    # ---------------------------
    # Input aliases
    # ---------------------------
    alias_name  <- c("metabolite_refmet","metabolite","metabolite_name","name","compound","Compound")
    alias_sex   <- c("sex","Sex")
    alias_grp   <- c("comparison_group","timepoint","Timepoint","Group","Stage","stage")
    alias_logfc <- c("logFC","log2FC","log_fold_change","LFC","logFC_mean")
    alias_pval  <- c("p_value","pval","P.Value","p","pv")

    .pick_col <- function(df, aliases, must = TRUE) {
      hit <- aliases[aliases %in% names(df)]
      if (length(hit)) return(hit[1])
      if (must) stop("Missing required column: one of {", paste(aliases, collapse="/"), "}")
      NA_character_
    }

    col_name  <- .pick_col(data, alias_name,  must = use_name_to_cid || !"KEGG_CID" %in% names(data))
    col_sex   <- .pick_col(data, alias_sex)
    col_grp   <- .pick_col(data, alias_grp)
    col_logfc <- .pick_col(data, alias_logfc)
    col_pval  <- .pick_col(data, alias_pval)

    # ---------------------------
    # Load FELLA DB (no rebuild)
    # ---------------------------
    if (!dir.exists(fella_db_dir)) stop("fella_db_dir does not exist: ", fella_db_dir)

    FELLA.DATA <- FELLA::loadKEGGdata(
      databaseDir = fella_db_dir,
      internalDir = FALSE,
      loadMatrix  = intersect(methods_to_run, c("diffusion","pagerank"))
    )

    # ---------------------------
    # Name -> KEGG CID mapping with caching
    # ---------------------------
    load_cache <- function(path) if (file.exists(path)) readRDS(path) else list()
    save_cache <- function(x, path) { safe_mkdir(dirname(path)); saveRDS(x, path) }

    map_names_to_cid <- function(nms, cache_path) {
      nms <- as.character(nms)
      cache <- load_cache(cache_path)

      todo <- setdiff(unique(nms), names(cache))
      if (length(todo)) {
        if(isTRUE(verbose)) message("Mapping ", length(todo), " metabolite names to KEGG CIDs (cached)…")
        for (q in todo) {
          cid <- NA_character_
          q_trim <- trimws(q)
          if (nzchar(q_trim)) {
            res <- tryCatch(KEGGREST::keggFind("compound", q_trim), error = function(e) NULL)
            if (!is.null(res) && length(res)) {
              vals <- unname(res); ids <- names(res)
              primary <- sub(";.*$", "", vals)
              exact_i <- which(tolower(primary) == tolower(q_trim))
              if (length(exact_i)) {
                cid <- ids[exact_i[1]]
              } else {
                ww <- grep(paste0("\\b", tolower(q_trim), "\\b"), tolower(vals))
                cid <- if (length(ww)) ids[ww[1]] else ids[1]
              }
            }
          }
          cache[[q]] <- cid
        }
        save_cache(cache, cache_path)
      }

      unname(vapply(nms, function(x) cache[[x]], character(1)))
    }

    # ---------------------------
    # Working table
    # ---------------------------
    dt <- data %>%
      transmute(
        name             = .data[[col_name]],
        sex              = as.character(.data[[col_sex]]),
        comparison_group = as.character(.data[[col_grp]]),
        logFC            = suppressWarnings(as.numeric(.data[[col_logfc]])),
        p_value          = suppressWarnings(as.numeric(.data[[col_pval]])),
        KEGG_CID         = if ("KEGG_CID" %in% names(data)) as.character(.data[["KEGG_CID"]]) else NA_character_
      )

    if (use_name_to_cid) {
      miss <- is.na(dt$KEGG_CID) | !nzchar(dt$KEGG_CID)
      if (any(miss)) dt$KEGG_CID[miss] <- map_names_to_cid(dt$name[miss], cache_rds)
    }

    # QC: unmapped
    unmapped <- dt %>% filter(is.na(KEGG_CID) | KEGG_CID == "") %>% distinct(name)
    if (nrow(unmapped)) readr::write_csv(unmapped, unmapped_csv)

    # filter: mapped + p <= cutoff + direction
    dt <- dt %>%
      filter(!is.na(KEGG_CID), KEGG_CID != "") %>%
      mutate(dir = case_when(
        logFC > 0 ~ "up",
        logFC < 0 ~ "down",
        TRUE      ~ "zero"
      )) %>%
      filter(dir != "zero", !is.na(p_value), p_value <= p_cut) %>%
      data.table::as.data.table()

    # ---------------------------
    # helpers: leading-edge extraction from FELLA graph
    # ---------------------------
    strip_cpd <- function(x) sub("^cpd:", "", x)

    .leading_edge_from_graph <- function(g, pathway_id, input_cids_bare) {
      if (is.null(g)) return(character(0))
      vn <- igraph::V(g)$name
      if (!pathway_id %in% vn) return(character(0))

      comp_nodes <- vn[grepl("^(cpd:)?C\\d{5}$", vn)]
      if (!length(comp_nodes)) return(character(0))

      comp_bare <- sub("^cpd:", "", comp_nodes)
      names(comp_nodes) <- comp_bare

      comp_in_input <- intersect(input_cids_bare, comp_bare)
      if (!length(comp_in_input)) return(character(0))

      gu <- igraph::as.undirected(g, mode = "collapse")
      memb <- igraph::components(gu)$membership
      keep <- comp_in_input[memb[comp_nodes[comp_in_input]] == memb[pathway_id]]

      sort(unique(keep))
    }

    run_fella_once <- function(cids_bare, methods_to_run, FELLA.DATA, threshold) {
      cids_bare <- unique(strip_cpd(cids_bare))
      if (!length(cids_bare)) return(tibble())

      out <- lapply(methods_to_run, function(meth) {
        user <- if (identical(meth, "diffusion")) {
          FELLA::enrich(compounds = cids_bare, method = "diffusion", approx = "normality", data = FELLA.DATA)
        } else {
          FELLA::enrich(compounds = cids_bare, method = meth, data = FELLA.DATA)
        }

        tbl <- tryCatch(
          FELLA::generateResultsTable(object = user, method = meth, threshold = threshold, data = FELLA.DATA),
          error = function(e) NULL
        )
        if (is.null(tbl) || !nrow(tbl)) return(NULL)
        tbl <- tibble::as_tibble(tbl)

        g <- tryCatch(
          FELLA::generateResultsGraph(object = user, method = meth, data = FELLA.DATA,
                                      threshold = 1, add.legend = FALSE, plot.graph = FALSE),
          error = function(e) NULL
        )

        if ("Entry.type" %in% names(tbl) && "KEGG.id" %in% names(tbl)) {
          is_path <- tbl$Entry.type == "pathway"
          mets <- vector("list", nrow(tbl))
          if (any(is_path)) {
            path_ids <- tbl$KEGG.id[is_path]
            mets[is_path] <- lapply(path_ids, function(pid) {
              le <- .leading_edge_from_graph(g, pid, cids_bare)
              if (!length(le)) NA_character_ else paste(sort(unique(le)), collapse = ";")
            })
          }
          if (any(!is_path)) mets[!is_path] <- list(NA_character_)
          tbl$metabolites <- unlist(mets, use.names = FALSE)
        } else {
          tbl$metabolites <- NA_character_
        }
        dplyr::mutate(tbl, method = meth)
      })
      out <- purrr::compact(out)
      if (!length(out)) tibble() else dplyr::bind_rows(out)
    }

    # ---------------------------
    # loop sex x timepoint (up/down)
    # ---------------------------
    groups <- unique(dt[, .(sex, comparison_group)])
    data.table::setorder(groups, sex, comparison_group)

    accum <- vector("list", nrow(groups) * 2L)
    idx <- 0L

    for (i in seq_len(nrow(groups))) {
      sx <- groups$sex[i]
      tp <- groups$comparison_group[i]

      sub <- dt[sex == sx & comparison_group == tp]
      up_cids   <- unique(sub[dir == "up",   KEGG_CID])
      down_cids <- unique(sub[dir == "down", KEGG_CID])

      if (length(up_cids) >= min_input_size) {
        idx <- idx + 1L
        accum[[idx]] <- run_fella_once(
          cids_bare = up_cids,
          methods_to_run = methods_to_run,
          FELLA.DATA = FELLA.DATA,
          threshold = fella_threshold
        ) %>% mutate(input_direction = "up", sex = sx, timepoint = tp)
      }

      if (length(down_cids) >= min_input_size) {
        idx <- idx + 1L
        accum[[idx]] <- run_fella_once(
          cids_bare = down_cids,
          methods_to_run = methods_to_run,
          FELLA.DATA = FELLA.DATA,
          threshold = fella_threshold
        ) %>% mutate(input_direction = "down", sex = sx, timepoint = tp)
      }
    }
    fella_table <- dplyr::bind_rows(accum)
    saveRDS(fella_table, fella_rds)
    readr::write_csv(fella_table, fella_csv)
    if (isTRUE(verbose)) message("[save] ", fella_rds)

    # ---------------------------
    # pathway clustering on metabolite overlap
    # ---------------------------
    fella_path <- fella_table %>%
      filter(Entry.type == "pathway") %>%
      mutate(metabolites = as.character(metabolites))

    pathway_metabolites <- list()
    for (id in unique(fella_path$KEGG.id)) {
      sub <- fella_path %>% filter(KEGG.id == id)
      metab <- paste(sub$metabolites, collapse = ";")
      metab <- unique(unlist(strsplit(metab, ";", fixed = TRUE)))
      metab <- metab[!is.na(metab) & nzchar(metab) & metab != "NA"]
      if (length(metab) > 0) pathway_metabolites[[id]] <- sort(unique(metab))
    }

    if (length(pathway_metabolites) < 2) {
      stop("Not enough pathways with leading-edge metabolites to cluster (need >= 2).")
    }

    ids <- names(pathway_metabolites)
    G <- length(ids)

    jaccard_matrix <- matrix(0, nrow = G, ncol = G, dimnames = list(ids, ids))
    for (i in seq_len(G)) {
      jaccard_matrix[i, i] <- 1
      if (i < G) for (j in (i + 1):G) {
        a <- pathway_metabolites[[i]]
        b <- pathway_metabolites[[j]]
        inter <- length(intersect(a, b))
        uni   <- length(unique(c(a, b)))
        jac   <- if (uni == 0) 0 else inter / uni
        jaccard_matrix[i, j] <- jac
        jaccard_matrix[j, i] <- jac
      }
    }
    saveRDS(jaccard_matrix, jaccard_rds)
    if (isTRUE(verbose)) message("[save] ", jaccard_rds)

    D  <- stats::as.dist(1 - jaccard_matrix)
    hc <- stats::hclust(D, method = linkage)
    clusters <- stats::cutree(hc, h = t_cut)

    id_name <- fella_path %>% dplyr::select(KEGG.id, KEGG.name) %>% distinct()

    cluster_table <- id_name %>%
      mutate(Cluster = unname(clusters[KEGG.id])) %>%
      filter(!is.na(Cluster)) %>%
      arrange(Cluster, KEGG.name) %>%
      dplyr::select(Cluster, `term id` = KEGG.id, `term name` = KEGG.name)

    saveRDS(cluster_table, cluster_tbl_rds)
    readr::write_csv(cluster_table, cluster_tbl_csv)
    if (isTRUE(verbose)) message("[save] ", cluster_tbl_rds)
  }

  invisible(list(
    out_dir = out_dir,
    fella_table = fella_table,
    jaccard_matrix = jaccard_matrix,
    cluster_table = cluster_table,
    files = list(
      fella_rds = fella_rds,
      fella_csv = fella_csv,
      unmapped_csv = if (file.exists(unmapped_csv)) unmapped_csv else NA_character_,
      jaccard_rds = jaccard_rds,
      cluster_tbl_csv = cluster_tbl_csv,
      cluster_tbl_rds = cluster_tbl_rds
    )
  ))
}

#' Apply Curated Categories to Metabolomic Pathway Clusters
#' @description Reuse the saved pathway/category map used by cross-omic panels, or
#' rebuild that annotation from cluster assignments without rerunning FELLA/clustering.
#' @param cluster_table Data frame with `Cluster` (or `cluster`), `term id`, `term name`.
#' @param cluster_to_category Named vector mapping cluster numbers to categories.
#' @param reclass_c1 Optional data frame of `term id` and `category` overrides.
#' @param cache_file RDS filename for the annotated pathway/category map.
#' @param reuse_results Logical; require and read the existing annotation when TRUE.
#' @return Data frame containing Cluster, term id, term name and category.
annotate_metabolite_pathway_clusters <- function(
    cluster_table, cluster_to_category, reclass_c1 = NULL,
    cache_file, reuse_results = TRUE) {
  if (isTRUE(reuse_results)) {
    .require_single_omics_cache(cache_file)
    ct_out <- readRDS(cache_file)
    stopifnot(all(c("Cluster", "term id", "term name", "category") %in% names(ct_out)))
    return(ct_out)
  }

  stopifnot(is.data.frame(cluster_table))
  stopifnot(all(c("term id", "term name") %in% names(cluster_table)))
  cl_col <- if ("Cluster" %in% names(cluster_table)) "Cluster" else
    if ("cluster" %in% names(cluster_table)) "cluster" else
      stop("cluster_table must contain `Cluster` or `cluster`.")

  ct_std <- cluster_table %>%
    dplyr::mutate(
      cluster_num = suppressWarnings(as.integer(.data[[cl_col]])),
      term_id = as.character(.data[["term id"]]),
      term_name = as.character(.data[["term name"]])
    )
  if (!("category" %in% names(ct_std))) {
    ct_std <- ct_std %>%
      dplyr::mutate(category = unname(cluster_to_category[as.character(.data$cluster_num)]))
  }
  if (!is.null(reclass_c1) && nrow(reclass_c1) > 0) {
    stopifnot(all(c("term id", "category") %in% names(reclass_c1)))
    reclass_std <- reclass_c1 %>%
      dplyr::transmute(
        term_id = as.character(.data[["term id"]]),
        category_override = as.character(.data[["category"]])
      )
    ct_std <- ct_std %>%
      dplyr::left_join(reclass_std, by = "term_id") %>%
      dplyr::mutate(category = dplyr::coalesce(.data$category_override, .data$category)) %>%
      dplyr::select(-category_override)
  }
  ct_out <- ct_std %>%
    dplyr::transmute(
      Cluster = .data$cluster_num, `term id` = .data$term_id,
      `term name` = .data$term_name, category = .data$category
    )
  safe_mkdir(dirname(cache_file))
  saveRDS(ct_out, cache_file)
  ct_out
}

#' Draw a Cross-Omic Biological Theme Heatmap
#'
#' @description
#' Combine GO GSEA enrichments and FELLA pathway results for one curated biological theme.
#' Summarize median -log10 significance and median direction by omic, sex, and timepoint,
#' and draw bubbles for cells with any significant term.
#'
#' @details
#' GO significance uses adjusted GSEA p-values; metabolites use FELLA p-scores. Supplied GO
#' cluster labels take precedence over names in saved tables. The default all scope
#' combines both sources; all_except_metabolomic and metabolomic restrict the displayed
#' observations.
#'
#' @param cluster_name Single curated biological theme to show in the pathway heatmap.
#' @param single_omics_results_path Root directory for single-omics results; configured by
#'   `PATH.SINGLE_OMICS_RESULTS`.
#' @param scope Omic layers to include: all, all_except_metabolomic, or metabolomic.
#' @param raw_omic_colors Named character vector mapping raw omic names to colors.
#' @param omic_renaming Named character vector mapping raw omic names to display labels.
#' @param omic_order Character vector defining the order of omic display labels.
#' @param final_table Optional GO enrichment table with `Omic`, `Timepoint`, `Sex`,
#'   `go_id`, `NES`, `padj`, and `cluster`; loaded from disk when NULL.
#' @param fella_dat Optional raw FELLA results table; loaded from `fella_results_rds` or
#'   `fella_rds_rel` when NULL.
#' @param cluster_labels Optional data frame with integer `cluster` and character
#'   `cluster_name` columns containing curated GO cluster names.
#' @param metabolite_cluster_table Pathway mapping table with `term id` and `category`
#'   columns, required when including FELLA results.
#' @param fella_results_rds Full path to the RDS table of FELLA results by sex, timepoint,
#'   and input direction.
#' @param multiomics_dir_rel GO cluster directory relative to `single_omics_results_path`.
#' @param final_table_rds Filename of the GO cluster result table within
#'   `multiomics_dir_rel`.
#' @param fella_rds_rel FELLA result file relative to `single_omics_results_path`, used
#'   when no full path is supplied.
#' @param timepoint_order Character vector defining training timepoints and their heatmap
#'   order.
#' @param tp_palette Character vector of timepoint colors in `timepoint_order` order.
#' @param sex_cols Named character vector mapping sex labels to colors.
#' @param alpha Maximum adjusted GSEA p-value or FELLA p-score used to mark an
#'   omic/timepoint/sex cell significant.
#' @param treat_epi_ptm_as_neutral Logical; show epigenetic and PTM layers with neutral
#'   direction regardless of NES sign.
#' @param max_size_quantile Quantile of significant-cell median enrichment strengths used
#'   to cap bubble sizes.
#' @param point_cex_range Numeric vector of minimum and maximum bubble radii in
#'   millimetres.
#' @param save_png Logical; save PNG plots in addition to drawing them on the active
#'   device.
#' @param png_width PNG output width in inches.
#' @param png_height PNG output height in inches.
#' @param png_res PNG resolution in dots per inch.
#' @param filename Optional PNG filename; NULL derives a safe filename from `cluster_name`.
#' @param skip_if_exists Logical; skip writing an existing PNG while still drawing the
#'   heatmap.
#' @param verbose Logical; report saved files and reused results with messages.
#' @param out_dir Optional output directory. NULL preserves the historical nested
#'   enrichment plot folder.
#'
#' @return
#' Invisibly, a list with `out_dir`, `png_path` (NULL when saving is disabled), and
#' `cluster_name`. The ComplexHeatmap is drawn directly; the return value is file metadata,
#' not a plot object.
#' @md
run_global_enrichment_bubble_plot <- function(
  cluster_name,
  single_omics_results_path = PATH.SINGLE_OMICS_RESULTS,

  # Select which omic layers contribute to the pathway panel.
  scope = c("all", "all_except_metabolomic", "metabolomic"),

  # required palettes/mappings
  raw_omic_colors, omic_renaming, omic_order,

  # optional inputs (if NULL, we load from disk)
  final_table = NULL,           # Joint GO clustering table
  fella_dat   = NULL,           # FELLA results (already annotated with cluster_name/category)
  cluster_labels = NULL,          # for GO clusters (final_table)
  metabolite_cluster_table = NULL,# for FELLA clusters (pathway_clusters_table + category)
  fella_results_rds = NULL,        # optional override path
  # IO: where to load by default
  multiomics_dir_rel = "03.Pathway_enrichment/01.GO/02.Clusters",
  final_table_rds    = "final_table.RDS",

  fella_rds_rel      = "03.Pathway_enrichment/02.Metabolites/02.Pathway_clusters/fella_results_by_sex_timepoint.rds",

  # plotting options
  timepoint_order = c("1w","2w","4w","8w"),
  tp_palette      = grDevices::colorRampPalette(c("#e5f5e0", "#00441b"))(4),
  sex_cols        = c(Male = "#1F78B4", Female = "#E377C2"),
  alpha = 0.05,
  treat_epi_ptm_as_neutral = TRUE,
  max_size_quantile = 0.98,
  point_cex_range = c(0.6, 3.5),

  # export
  save_png = TRUE,
  png_width = 6,
  png_height = 4,
  png_res = 600,
  filename = NULL,              # default auto from cluster_name
  skip_if_exists = TRUE,
  verbose = TRUE,
  out_dir = NULL
) {
  # Select the biological theme, aggregate enrichment strength/direction, and draw bubbles.

  scope <- match.arg(scope)
  `%||%` <- function(a,b) if (!is.null(a)) a else b

  # -------------------------
  # output folder
  # -------------------------
  if (is.null(out_dir)) {
    out_dir <- file.path(
      single_omics_results_path,
      "03.Pathway_enrichment",
      "03.Pathway_panels"
    )
  }
  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

  if (is.null(filename)) {
    safe_nm <- gsub("[^A-Za-z0-9_\\-]+", "_", cluster_name)
    filename <- paste0("bubble_", safe_nm, ".png")
  }
  png_path <- file.path(out_dir, filename)

  # -------------------------
  # load final_table (GO clusters)
  # -------------------------
  if (scope == "metabolomic") {
    # A metabolomic-only panel does not require a saved GO clustering table.
    final_table <- tibble::tibble(
      cluster = integer(), cluster_name = character(), Omic = character(),
      Timepoint = character(), Sex = character(), go_id = character(),
      NES = numeric(), padj = numeric()
    )
  } else if (is.null(final_table)) {
    ft_path <- file.path(single_omics_results_path, multiomics_dir_rel, final_table_rds)
    if (!file.exists(ft_path)) stop("final_table not provided and not found at: ", ft_path)
    final_table <- readRDS(ft_path)
  }

  if (scope != "metabolomic" &&
      (!is.null(cluster_labels) || !("cluster_name" %in% names(final_table)))) {
    if (is.null(cluster_labels)) stop("final_table has no `cluster_name`. Provide `cluster_labels`.")
    if (!all(c("cluster","cluster_name") %in% names(cluster_labels))) stop("`cluster_labels` must have columns: cluster, cluster_name")
    final_table <- final_table %>%
      dplyr::select(-dplyr::any_of("cluster_name")) %>%
      dplyr::left_join(cluster_labels, by = "cluster") %>%
      dplyr::mutate(cluster_name = ifelse(is.na(cluster_name) | cluster_name == "", paste0("Cluster ", cluster), cluster_name))
  }

  # -------------------------
  # load FELLA table (metabolomics, when requested)
  # -------------------------
  if (scope == "all_except_metabolomic") fella_dat <- NULL
  if (scope != "all_except_metabolomic" && is.null(fella_dat)) {
    fella_path <- fella_results_rds %||% file.path(single_omics_results_path, fella_rds_rel)
    if (file.exists(fella_path)) {
      fella_dat <- readRDS(fella_path)
    }
  }

  if (!is.null(fella_dat)) {
    if (is.null(metabolite_cluster_table)) stop("To include metabolomics, provide `metabolite_cluster_table`.")
    if (!all(c("term id","category") %in% names(metabolite_cluster_table))) stop("`metabolite_cluster_table` must have columns: `term id`, `category`")

    metab_map <- metabolite_cluster_table %>%
      dplyr::transmute(term_id = .data[["term id"]], cluster_name = .data[["category"]]) %>%
      dplyr::distinct()

    fella_dat <- fella_dat %>%
      dplyr::filter(Entry.type == "pathway") %>%
      dplyr::left_join(metab_map, by = c("KEGG.id" = "term_id"))
  }

  # -------------------------
  # minimal checks for required columns
  # -------------------------
  need_ft <- c("cluster_name","Omic","Timepoint","Sex","padj","NES","go_id")
  if (length(miss_ft <- setdiff(need_ft, names(final_table)))) stop("final_table is missing columns: ", paste(miss_ft, collapse = ", "))

  if (!is.null(fella_dat)) {
    need_fella <- c("Entry.type","sex","timepoint","p.score","input_direction","KEGG.id","cluster_name")
    if (length(miss_fella <- setdiff(need_fella, names(fella_dat)))) {
      stop("fella_dat is missing columns: ", paste(miss_fella, collapse = ", "))
    }
  }

  # =========================
  # core plotting
  # =========================
  eps <- .Machine$double.xmin

  norm_sex <- function(x) dplyr::case_when(tolower(x) %in% c("m","male") ~ "Male", tolower(x) %in% c("f","female") ~ "Female", TRUE ~ as.character(x))
  rename_omic <- function(v) dplyr::recode(v, !!!omic_renaming)

  # ------- Single-omics -------
  ft <- final_table %>%
    dplyr::filter(cluster_name == !!cluster_name) %>%
    dplyr::mutate(
      Sex = norm_sex(Sex), Timepoint = factor(Timepoint, levels = c("SED", timepoint_order)),
      padj = pmax(padj, eps), mag = -log10(padj), dir_sign = sign(NES),
      OmicNice = rename_omic(Omic), sig = padj <= alpha
    ) %>%
    dplyr::distinct(OmicNice, Timepoint, Sex, go_id, .keep_all = TRUE) %>%
    dplyr::select(OmicNice, Timepoint, Sex, mag, dir_sign, sig)

  # ------- Metabolites -------
  met <- if (!is.null(fella_dat)) {
    fella_dat %>%
      dplyr::filter(cluster_name == !!cluster_name, Entry.type == "pathway") %>%
      dplyr::mutate(
        Sex = norm_sex(sex), Timepoint = factor(as.character(timepoint), levels = c("SED", timepoint_order)),
        dir_sign = dplyr::case_when(tolower(input_direction) == "up" ~ 1, tolower(input_direction) == "down" ~ -1, TRUE ~ 0),
        mag = -log10(pmax(p.score, eps)), OmicNice = "Metabolites", sig = p.score <= alpha
      ) %>%
      dplyr::distinct(OmicNice, Timepoint, Sex, KEGG.id, .keep_all = TRUE) %>%
      dplyr::select(OmicNice, Timepoint, Sex, mag, dir_sign, sig)
  } else {
    tibble::tibble() # empty tibble if fella_dat is null
  }

  if (scope == "metabolomic") ft <- ft[0, , drop = FALSE]

  df <- dplyr::bind_rows(ft, met) %>%
    dplyr::filter(!is.na(Timepoint), as.character(Timepoint) %in% timepoint_order)

  if (nrow(df) == 0) stop("No data for '", cluster_name, "' after filtering.")

  col_levels <- as.vector(rbind(paste0(timepoint_order, "\nM"), paste0(timepoint_order, "\nF")))
  df <- df %>%
    dplyr::mutate(
      TPxSex = factor(paste0(as.character(Timepoint), "\n", substr(Sex, 1, 1)), levels = col_levels),
      OmicNice = factor(rename_omic(as.character(OmicNice)), levels = omic_order)
    ) %>%
    dplyr::filter(!is.na(OmicNice))

  agg <- df %>%
    dplyr::group_by(OmicNice, TPxSex) %>%
    dplyr::summarise(mag_med = median(mag, na.rm = TRUE), dir_med = sign(median(dir_sign, na.rm = TRUE)), sig_any = any(sig, na.rm = TRUE), .groups = "drop")

  if (treat_epi_ptm_as_neutral) {
    epi_raw <- c("ATAC_seq","RRBS","Acetylation","Phosphorylation","Ubiquitination")
    epi_pretty <- unname(omic_renaming[epi_raw])
    agg <- agg %>% dplyr::mutate(dir_med = ifelse(OmicNice %in% epi_pretty, 0, dir_med))
  } else {
    agg <- agg %>% dplyr::mutate(dir_med = ifelse(is.na(dir_med), 0, dir_med))
  }

  sig_strengths <- agg$mag_med[is.finite(agg$mag_med) & agg$sig_any]
  lim <- if (length(sig_strengths)) {
    stats::quantile(sig_strengths, probs = max_size_quantile, na.rm = TRUE)
  } else {
    Inf
  }
  agg$mag_med <- pmin(agg$mag_med, lim)

  rnames <- omic_order; cnames <- col_levels
  M_size <- matrix(0, nrow = length(rnames), ncol = length(cnames), dimnames = list(rnames, cnames))
  M_dir  <- matrix(0, nrow = length(rnames), ncol = length(cnames), dimnames = list(rnames, cnames))
  M_sig  <- matrix(FALSE, nrow = length(rnames), ncol = length(cnames), dimnames = list(rnames, cnames))

  idx_r <- match(agg$OmicNice, rnames); idx_c <- match(agg$TPxSex, cnames)
  M_size[cbind(idx_r, idx_c)] <- agg$mag_med
  M_dir [cbind(idx_r, idx_c)] <- agg$dir_med
  M_sig [cbind(idx_r, idx_c)] <- agg$sig_any

  rng <- if (any(M_sig)) range(M_size[M_sig], na.rm = TRUE) else c(0, 1)
  if (!all(is.finite(rng))) rng <- c(0, 1)
  cex_mat <- if (diff(rng) < 1e-9) {
    matrix(ifelse(M_sig, mean(point_cex_range), 0), nrow = nrow(M_size), ncol = ncol(M_size), dimnames = dimnames(M_size))
  } else {
    m <- point_cex_range[1] + (M_size - rng[1]) / diff(rng) * (point_cex_range[2] - point_cex_range[1])
    m[!M_sig] <- 0
    m
  }

  dir_cols <- c(`-1` = "#1F78B4", `0` = "grey70", `1` = "#D73027")
  col_mat  <- matrix(dir_cols[as.character(M_dir)], nrow = nrow(M_dir), dimnames = dimnames(M_dir))

  pretty_to_col <- vapply(omic_order, function(nm) raw_omic_colors[[names(omic_renaming)[match(nm, unname(omic_renaming))] %||% nm]] %||% "grey60", character(1))
  row_ha <- rowAnnotation(Omics = anno_simple(omic_order, col = setNames(pretty_to_col, omic_order), border = TRUE), show_legend = FALSE)

  parse_col <- tibble::tibble(TPxSex = factor(cnames, levels = cnames)) %>% tidyr::separate_wider_delim(TPxSex, delim = "\n", names = c("TP","SX")) %>% dplyr::mutate(Sex = ifelse(SX == "M", "Male", "Female"), TP = factor(TP, levels = timepoint_order))
  col_ha <- HeatmapAnnotation(Sex = setNames(parse_col$Sex, cnames), Timepoint = setNames(parse_col$TP, cnames), col = list(Sex = sex_cols, Timepoint = setNames(tp_palette, timepoint_order)))

  # Constant strengths or a panel without significant cells still need a valid scale.
  bg_limits <- if (diff(rng) < 1e-9) rng + c(-0.5, 0.5) else rng
  bg_pal <- circlize::colorRamp2(bg_limits, c("#ffffff", "#f7f7f7"))
  ht <- Heatmap(M_size, name = "bubbles", col = bg_pal, cluster_rows = FALSE, cluster_columns = FALSE, show_row_names = TRUE, show_column_names = TRUE, row_names_side = "left", top_annotation = col_ha, left_annotation = row_ha,
    cell_fun = function(j, i, x, y, w, h, fill) {
      grid.rect(x = x, y = y, width = w, height = h, gp = gpar(col = "grey85", fill = NA, lwd = 0.6))
      if (!is.na(cex_mat[i, j]) && cex_mat[i, j] > 0) {
        grid.circle(x = x, y = y, r = unit(cex_mat[i, j], "mm"), gp = gpar(fill = col_mat[i, j], col = "grey25", lwd = 0.4))
      }
    }
  )

  lg_dir <- Legend(title = "Direction", type = "points", pch = 21, size = unit(4, "mm"), labels = c("Down","No NES sign","Up"), legend_gp = gpar(fill = c("#1F78B4","grey70","#D73027"), col = "grey25"))

  # --- Define a drawing function to avoid repetition ---
  draw_plot_with_decorations <- function() {
    draw(ht, heatmap_legend_list = list(lg_dir), column_title = cluster_name, merge_legends = TRUE)
    decorate_heatmap_body("bubbles", {
      nc <- ncol(M_size)
      f_idx <- which(grepl("\\nF$", colnames(M_size)))
      for (b in f_idx[f_idx < max(f_idx)]) {
        x <- b / nc
        grid.lines(x = unit(c(x, x), "npc"), y = unit(c(0, 1), "npc"), gp = gpar(col = "black", lwd = 2.2))
      }
    })
  }

  # -------------------------
  # draw + (optional) save
  # -------------------------
  draw_plot_with_decorations()
  if (save_png) {
    if (!skip_if_exists || !file.exists(png_path)) {
      grDevices::png(png_path, units = "in", width = png_width, height = png_height, res = png_res)
      draw_plot_with_decorations()
      dev.off()
      if (isTRUE(verbose)) message("[save] ", png_path)
    } else {
      if (isTRUE(verbose)) message("[skip] plot exists: ", png_path)
    }
  }

  invisible(list(out_dir = out_dir, png_path = if (save_png) png_path else NULL, cluster_name = cluster_name))
}
