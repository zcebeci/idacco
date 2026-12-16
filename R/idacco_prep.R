#' Stage 1: Prepare Demographic Representation, Global Environmental Scale, and Aligned Inputs
#'
#' Aligns PLINK binary files (.bed/.bim/.fam) with \code{EnvironmentData.dat}
#' strictly via individual \code{IID}, standardizes environmental predictors ONCE
#' globally to a common reference scale D (stored in \code{env_center} and
#' \code{env_scale}), builds an LD-pruned neutral panel, and extracts LOCO PCs,
#' kinship GRM eigenvectors, and geodesic dbMEMs.
#'
#' @param bfile Optional PLINK prefix (.bed/.bim/.fam).
#' @param env_file Path to EnvironmentData.dat (column 1 = IID).
#' @param G Optional scaled genotype matrix if not reading from \code{bfile}.
#' @param G_raw Optional unscaled 0/1/2/NA dosage matrix if not reading from \code{bfile}.
#' @param fam Optional .fam data frame.
#' @param bim Optional .bim data frame.
#' @param env_df Optional environmental data frame (column 1 = IID).
#' @param coord_cols Optional coordinate column names (e.g., c("LON", "LAT")).
#' @param coord_type \code{"lonlat"} (default) or \code{"euclidean"}.
#' @param cluster_col Optional sampling-site/subpopulation/herd/family cluster column in \code{EnvironmentData.dat}.
#' @param cluster_id Optional cluster ID vector aligned to \code{fam}.
#' @param clades Optional genetic clade/lineage/phylogroup/breed vector aligned to \code{fam}.
#' @param k_clades Number of clades to infer if \code{clades} is NULL (default = 2L).
#' @param neutral_snps Optional known neutral SNP IDs; otherwise auto-selected via LD pruning.
#' @param ld_prune Apply within-chromosome LD pruning for demographic axes (default = TRUE).
#' @param r2_max LD pruning \eqn{r^2} ceiling (default = 0.20).
#' @param use_loco Compute Leave-One-Chromosome-Out demographic PCs (default = TRUE).
#' @param n_pcs Demographic PCs (default = 2L).
#' @param n_kin_pcs Global neutral GRM kinship eigenvectors (not LOCO; default = 6L).
#' @param tech_covs Optional matrix of technical covariates.
#' @param maf_min Minimum MAF when reading PLINK BED (default = 0.01).
#' @param prune_maf_min Minimum MAF threshold passed to \code{ld_prune_snps()} when selecting neutral SNPs (default = 0.05).
#' @param geno_max Maximum missingness when reading PLINK BED (default = 0.10).
#' @param n_threads OpenMP threads (default = 2L).
#' @return Object of class \code{"idacco_prep"}.
#' @export
idacco_prep <- function(
    bfile = NULL,
    env_file = "EnvironmentData.dat",
    G = NULL,
    G_raw = NULL,
    fam = NULL,
    bim = NULL,
    env_df = NULL,
    coord_cols = NULL,
    coord_type = c("lonlat", "euclidean"),
    cluster_col = NULL,
    cluster_id = NULL,
    clades = NULL,
    k_clades = 4L,
    neutral_snps = NULL,
    ld_prune = TRUE,
    r2_max = 0.20,
    use_loco = TRUE,
    n_pcs = 4L,
    n_kin_pcs = 6L,
    tech_covs = NULL,
    maf_min = 0.01,
    geno_max = 0.10,
    n_threads = 2L,
    prune_maf_min = 0.05
) {
  coord_type <- match.arg(coord_type)

  if (!is.null(bfile)) {
    pl <- read_plink_bed(bfile, maf_min = maf_min, geno_max = geno_max,
                         scale_geno = TRUE, keep_raw = TRUE, n_threads = n_threads)
    G <- pl$G; G_raw <- pl$G_raw; fam <- pl$fam; bim <- pl$bim
  } else {
    if (is.null(G) || is.null(fam) || is.null(bim)) {
      stop("Either 'bfile' or all of 'G', 'fam', and 'bim' must be provided.")
    }
    if (anyDuplicated(as.character(fam$IID)) > 0L) stop("Duplicate IID values detected in fam.")
  }

  if (!is.null(env_df)) {
    iid <- as.character(env_df[[1L]])
    if (anyDuplicated(iid) > 0L) stop("Duplicate IID values detected in env_df.")
    other <- setdiff(colnames(env_df), colnames(env_df)[1L])
    coords <- NULL
    if (!is.null(coord_cols)) {
      coords <- as.matrix(env_df[, coord_cols, drop = FALSE])
      storage.mode(coords) <- "double"
      rownames(coords) <- iid
      other <- setdiff(other, coord_cols)
    }
    clusters_env <- NULL
    if (!is.null(cluster_col) && cluster_col %in% other) {
      clusters_env <- as.character(env_df[[cluster_col]])
      names(clusters_env) <- iid
      other <- setdiff(other, cluster_col)
    }
    E_raw <- as.matrix(env_df[, other, drop = FALSE])
    storage.mode(E_raw) <- "double"
    sentinels <- c(-9999, -999, -99999, 9999, 99999)
    sent_hits <- vapply(seq_len(ncol(E_raw)), function(k) sum(E_raw[, k] %in% sentinels, na.rm = TRUE), integer(1L))
    if (any(sent_hits > 0L)) {
      bad_cols <- paste0(colnames(E_raw)[sent_hits > 0L], " (n=", sent_hits[sent_hits > 0L], ")", collapse = ", ")
      warning("Possible missing-value sentinel code (-9999/-999/9999) detected in env_df: ", bad_cols,
              ". Replace sentinel values with NA before analysis.", call. = FALSE)
    }
    e_ctr <- colMeans(E_raw, na.rm = TRUE)
    e_scl <- apply(E_raw, 2L, stats::sd, na.rm = TRUE)
    zero_v <- is.na(e_scl) | e_scl < 1e-10
    if (any(zero_v)) {
      E_raw <- E_raw[, !zero_v, drop = FALSE]
      e_ctr <- e_ctr[!zero_v]; e_scl <- e_scl[!zero_v]
    }
    E <- sweep(sweep(E_raw, 2L, e_ctr, "-"), 2L, e_scl, "/")
    rownames(E) <- iid
    env_obj <- list(iid = iid, E = E, env_center = e_ctr, env_scale = e_scl,
                    coords = coords, clusters = clusters_env)
  } else {
    env_obj <- read_env_data(env_file, iid_col = 1L, coord_cols = coord_cols,
                             cluster_col = cluster_col, standardize = TRUE)
  }

  common_iids <- intersect(as.character(fam$IID), env_obj$iid)
  if (length(common_iids) < 12L) stop("Insufficient number of overlapping individual IIDs (< 12).")

  fam_idx <- match(common_iids, as.character(fam$IID))
  env_idx <- match(common_iids, env_obj$iid)

  G_al      <- G[fam_idx, , drop = FALSE]
  G_raw_al  <- if (!is.null(G_raw)) G_raw[fam_idx, , drop = FALSE] else NULL
  fam_al    <- fam[fam_idx, , drop = FALSE]
  E_al      <- env_obj$E[env_idx, , drop = FALSE]
  coords_al <- if (!is.null(env_obj$coords)) env_obj$coords[env_idx, , drop = FALSE] else NULL
  tech_al   <- if (!is.null(tech_covs)) as.matrix(tech_covs)[fam_idx, , drop = FALSE] else NULL

  cl_al <- NULL
  if (!is.null(cluster_id)) {
    cl_al <- if (length(cluster_id) == nrow(fam)) cluster_id[fam_idx] else cluster_id
  } else if (!is.null(env_obj$clusters)) {
    cl_al <- env_obj$clusters[env_idx]
  }

  valid_env <- stats::complete.cases(E_al)
  if (!all(valid_env)) {
    G_al <- G_al[valid_env, , drop = FALSE]
    if (!is.null(G_raw_al)) G_raw_al <- G_raw_al[valid_env, , drop = FALSE]
    fam_al <- fam_al[valid_env, , drop = FALSE]
    E_al <- E_al[valid_env, , drop = FALSE]
    if (!is.null(coords_al)) coords_al <- coords_al[valid_env, , drop = FALSE]
    if (!is.null(tech_al)) tech_al <- tech_al[valid_env, , drop = FALSE]
    if (!is.null(cl_al)) cl_al <- cl_al[valid_env]
  }

  # Re-verify common global reference scale across the final aligned sample
  e_ctr_final <- colMeans(E_al)
  e_scl_final <- apply(E_al, 2L, stats::sd)
  E_al <- sweep(sweep(E_al, 2L, e_ctr_final, "-"), 2L, pmax(1e-10, e_scl_final), "/")

  if (!is.null(neutral_snps)) {
    neutral_idx <- which(bim$SNP %in% neutral_snps)
    if (length(neutral_idx) < 20L) stop("Insufficient number of matched neutral_snps (< 20).")
  } else if (isTRUE(ld_prune)) {
    neutral_idx <- ld_prune_snps(G_al, bim, r2_max = r2_max, maf_min = prune_maf_min)
  } else {
    neutral_idx <- seq_len(ncol(G_al))
  }

  rk_g <- min(nrow(G_al) - 1L, length(neutral_idx), max(n_pcs, k_clades))
  pca_global <- stats::prcomp(G_al[, neutral_idx, drop = FALSE], center = TRUE, scale. = FALSE, rank. = rk_g)
  demo_pcs <- pca_global$x[, seq_len(min(n_pcs, ncol(pca_global$x))), drop = FALSE]

  loco_pcs <- if (isTRUE(use_loco)) compute_loco_pcs(G_al, bim, neutral_idx = neutral_idx, n_pcs = n_pcs) else NULL
  kinship_pcs <- compute_grm_pcs(G_al, neutral_idx = neutral_idx, n_kin_pcs = n_kin_pcs)

  if (!is.null(clades)) {
    clades_al <- if (length(clades) == nrow(fam)) clades[fam_idx][valid_env] else clades
  } else {
    set.seed(42)
    km_x <- pca_global$x[, seq_len(min(max(2L, k_clades - 1L), ncol(pca_global$x))), drop = FALSE]
    clades_al <- stats::kmeans(km_x, centers = k_clades, nstart = 25)$cluster
  }

  spatial_dbmem <- if (!is.null(coords_al)) compute_dbmem(coords_al, coord_type = coord_type) else NULL

  # Input diagnostic: warn on high univariate within-clade environmental leverage (h_ii > 0.5)
  cl_fac_chk <- as.factor(clades_al)
  lev_msgs <- character(0L)
  for (cl_lv in levels(cl_fac_chk)) {
    ix_lv <- which(cl_fac_chk == cl_lv)
    n_lv <- length(ix_lv)
    if (n_lv < 4L) next
    for (ek in seq_len(ncol(E_al))) {
      xv <- E_al[ix_lv, ek]
      xm <- xv - mean(xv)
      sxx <- sum(xm^2)
      if (!is.finite(sxx) || sxx <= 1e-12) next
      h_max <- max(1.0 / n_lv + (xm^2) / sxx)
      if (is.finite(h_max) && h_max > 0.5) {
        lev_msgs <- c(lev_msgs, sprintf("%s/%s (max h=%.3f)", cl_lv, colnames(E_al)[ek], h_max))
      }
    }
  }
  if (length(lev_msgs) > 0L) {
    warning("High within-clade environmental leverage (h_ii > 0.5) detected in: ",
            paste(lev_msgs, collapse = "; "),
            ". Inspect for outliers or missing-value sentinels; HC1 sandwich tails can inflate under extreme leverage.",
            call. = FALSE)
  }

  structure(
    list(
      G             = G_al,
      G_raw         = G_raw_al,
      E             = E_al,
      env_center    = env_obj$env_center,
      env_scale     = env_obj$env_scale,
      fam           = fam_al,
      bim           = bim,
      coords        = coords_al,
      clades        = as.factor(clades_al),
      cluster_id    = if (!is.null(cl_al)) as.factor(cl_al) else NULL,
      neutral_idx   = neutral_idx,
      demo_pcs      = demo_pcs,
      loco_pcs      = loco_pcs,
      kinship_pcs   = kinship_pcs,
      spatial_dbmem = spatial_dbmem,
      tech_covs     = tech_al
    ),
    class = "idacco_prep"
  )
}
