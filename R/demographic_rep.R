# Internal helper: leading k symmetric eigenvectors (optional RSpectra fast path)
.leading_sym_eig <- function(M, k) {
  n <- nrow(M)
  k <- as.integer(k)
  if (n > 200L && k >= 1L && k < (n - 2L) && requireNamespace("RSpectra", quietly = TRUE)) {
    res <- tryCatch(
      RSpectra::eigs_sym(M, k = k, which = "LA"),
      error = function(e) NULL
    )
    if (!is.null(res) && length(res$values) >= k) {
      ord <- order(res$values, decreasing = TRUE)
      return(list(values = as.numeric(res$values[ord]), vectors = res$vectors[, ord, drop = FALSE]))
    }
  }
  eig <- eigen(M, symmetric = TRUE)
  list(values = as.numeric(eig$values), vectors = eig$vectors)
}

.haversine_dist_km <- function(coords) {
  lon <- coords[, 1L] * pi / 180.0
  lat <- coords[, 2L] * pi / 180.0
  n <- length(lon)
  dmat <- matrix(0.0, nrow = n, ncol = n)
  R_earth <- 6371.0088
  for (i in seq_len(n - 1L)) {
    dlon <- lon[(i + 1L):n] - lon[i]
    dlat <- lat[(i + 1L):n] - lat[i]
    a <- sin(dlat / 2.0)^2 + cos(lat[i]) * cos(lat[(i + 1L):n]) * sin(dlon / 2.0)^2
    d_ij <- 2.0 * R_earth * asin(pmin(1.0, sqrt(pmax(0.0, a))))
    dmat[i, (i + 1L):n] <- d_ij
    dmat[(i + 1L):n, i] <- d_ij
  }
  dmat
}

#' Greedy Within-Chromosome LD Pruning for Neutral Demographic Representation
#'
#' @param G Scaled numeric genotype matrix (n x p).
#' @param bim SNP map data frame with \code{CHR} and \code{BP} (and optional \code{MAF}).
#' @param r2_max Maximum pairwise \eqn{r^2} within \code{window_snps} (default = 0.20).
#' @param window_snps Sliding window width in SNPs per chromosome (default = 25L).
#' @param maf_min Minimum MAF for candidate neutral SNPs (default = 0.05).
#' @export
ld_prune_snps <- function(G, bim, r2_max = 0.20, window_snps = 25L, maf_min = 0.05) {
  p <- ncol(G)
  cand <- seq_len(p)
  if ("MAF" %in% colnames(bim)) {
    c2 <- which(bim$MAF >= maf_min)
    if (length(c2) >= 20L) cand <- c2
  }
  keep_all <- integer(0)
  for (ch in unique(bim$CHR[cand])) {
    idx_ch <- cand[bim$CHR[cand] == ch]
    idx_ch <- idx_ch[order(bim$BP[idx_ch])]
    m <- length(idx_ch)
    if (m == 0L) next
    if (m == 1L) {
      keep_all <- c(keep_all, idx_ch)
      next
    }
    G_ch <- G[, idx_ch, drop = FALSE]
    if (!anyNA(G_ch)) {
      # Fast unit-norm crossprod correlation (exact Pearson r^2 without repeated stats::cor overhead)
      Xc <- sweep(G_ch, 2L, colMeans(G_ch), "-")
      nrm <- sqrt(colSums(Xc^2))
      is_const <- !is.finite(nrm) | (nrm <= 1e-12)
      Z_ch <- Xc
      if (any(!is_const)) Z_ch[, !is_const] <- sweep(Xc[, !is_const, drop = FALSE], 2L, nrm[!is_const], "/")
      kept_loc <- integer(m)
      n_kept <- 1L
      kept_loc[1L] <- 1L
      for (k in 2L:m) {
        if (is_const[k]) {
          n_kept <- n_kept + 1L
          kept_loc[n_kept] <- k
          next
        }
        start_w <- max(1L, n_kept - window_snps + 1L)
        rec <- kept_loc[start_w:n_kept]
        r_vals <- as.numeric(crossprod(Z_ch[, k], Z_ch[, rec, drop = FALSE]))
        if (all(is_const[rec] | (r_vals^2 <= r2_max))) {
          n_kept <- n_kept + 1L
          kept_loc[n_kept] <- k
        }
      }
      keep_all <- c(keep_all, idx_ch[kept_loc[seq_len(n_kept)]])
    } else {
      kept_ch <- idx_ch[1L]
      for (k in 2L:m) {
        j_cur <- idx_ch[k]
        recent <- utils::tail(kept_ch, window_snps)
        r_vals <- as.numeric(stats::cor(G[, j_cur], G[, recent, drop = FALSE], use = "pairwise.complete.obs"))
        if (all(is.na(r_vals) | (r_vals^2 <= r2_max))) kept_ch <- c(kept_ch, j_cur)
      }
      keep_all <- c(keep_all, kept_ch)
    }
  }
  sort(unique(keep_all))
}

#' Compute Distance-Based Moran Eigenvector Maps (Geodesic or Euclidean dbMEM)
#'
#' Uses an \eqn{O(n^2)} Prim minimum spanning tree threshold and optional
#' \pkg{RSpectra} partial eigendecomposition when installed.
#'
#' @param coords Numeric matrix (n x 2) of coordinates.
#' @param coord_type \code{"lonlat"} (geodesic Haversine km, default) or \code{"euclidean"}.
#' @param dbmem_method \code{"dray_quadratic"} (default) or \code{"pcnm"}.
#' @param max_mem Maximum positive eigenvectors to retain (default = 6L).
#' @export
compute_dbmem <- function(
    coords,
    coord_type = c("lonlat", "euclidean"),
    dbmem_method = c("dray_quadratic", "pcnm"),
    max_mem = 6L
) {
  coord_type   <- match.arg(coord_type)
  dbmem_method <- match.arg(dbmem_method)
  coords <- as.matrix(coords)
  storage.mode(coords) <- "double"
  n <- nrow(coords)
  if (n < 5L) return(NULL)
  if (any(!is.finite(coords))) stop("Coordinates contain NaN, Inf, or NA values.")

  dmat <- if (coord_type == "lonlat") .haversine_dist_km(coords) else as.matrix(stats::dist(coords))

  # O(n^2) Prim's MST algorithm for exact truncation threshold
  in_tree <- rep(FALSE, n)
  in_tree[1L] <- TRUE
  min_dist <- dmat[, 1L]
  min_dist[1L] <- Inf
  max_edge <- 0.0
  for (step in seq_len(n - 1L)) {
    u <- which.min(min_dist)
    mv <- min_dist[u]
    if (mv > max_edge) max_edge <- mv
    in_tree[u] <- TRUE
    min_dist[u] <- Inf
    rem <- !in_tree
    if (any(rem)) min_dist[rem] <- pmin(min_dist[rem], dmat[rem, u])
  }
  thresh <- max(max_edge * 1.0001, 1e-6)

  if (dbmem_method == "pcnm") {
    D_trunc <- ifelse(dmat <= thresh, dmat, 4.0 * thresh)
    diag(D_trunc) <- 0.0
    A <- -0.5 * (D_trunc^2)
  } else {
    A <- ifelse(dmat <= thresh, 1.0 - (dmat / (4.0 * thresh))^2, 0.0)
    diag(A) <- 0.0
  }

  Gower <- sweep(sweep(A, 1L, rowMeans(A), "-"), 2L, colMeans(A), "-") + mean(A)
  Gower <- 0.5 * (Gower + t(Gower))
  k_req <- min(as.integer(max_mem), n - 1L)
  eig <- .leading_sym_eig(Gower, k_req)
  pos <- which(eig$values > 1e-6)
  if (length(pos) == 0L) return(NULL)
  scale(eig$vectors[, pos[seq_len(min(length(pos), as.integer(max_mem)))], drop = FALSE])
}

#' Compute Global Genomic Relationship Matrix (GRM / Kinship) Leading Eigenvectors
#'
#' Computes leading eigenvectors of the global neutral GRM (across all neutral
#' SNPs, not leave-one-chromosome-out). Uses \pkg{RSpectra} when installed for
#' large sample sizes (\code{n > 200}), falling back to \code{eigen()}.
#'
#' @param G Scaled genotype matrix (n x p).
#' @param neutral_idx Integer vector of neutral/LD-pruned SNP column indices.
#' @param n_kin_pcs Number of leading kinship eigenvectors (default = 8L).
#' @export
compute_grm_pcs <- function(G, neutral_idx = NULL, n_kin_pcs = 8L) {
  if (is.null(neutral_idx)) neutral_idx <- seq_len(ncol(G))
  if (as.integer(n_kin_pcs) <= 0L) return(NULL)
  G_sub <- G[, neutral_idx, drop = FALSE]
  GRM <- tcrossprod(G_sub) / max(1L, ncol(G_sub))
  GRM <- 0.5 * (GRM + t(GRM))
  k_req <- min(as.integer(n_kin_pcs), nrow(GRM) - 1L)
  eig <- .leading_sym_eig(GRM, k_req)
  k <- min(as.integer(n_kin_pcs), sum(eig$values > 1e-6))
  if (k <= 0L) return(NULL)
  pcs <- eig$vectors[, seq_len(k), drop = FALSE]
  colnames(pcs) <- paste0("KIN_PC", seq_len(k))
  scale(pcs)
}

#' Compute Leave-One-Chromosome-Out (LOCO) Neutral Demographic PCs
#'
#' When \code{length(neutral_idx) > nrow(G)}, computes the full centered Gram
#' matrix once (\eqn{M_{\mathrm{all}} = X X^T}) and subtracts each focal
#' chromosome's contribution (\eqn{M_{\mathrm{loco}} = M_{\mathrm{all}} - X_c X_c^T}),
#' matching full SVD principal components up to sign flips at a fraction of the cost.
#'
#' @param G Scaled genotype matrix (n x p).
#' @param bim SNP map data frame with \code{CHR} column.
#' @param neutral_idx Integer vector of LD-pruned neutral SNP indices.
#' @param n_pcs Number of demographic PCs per chromosome (default = 4L).
#' @export
compute_loco_pcs <- function(G, bim, neutral_idx = NULL, n_pcs = 4L) {
  if (is.null(neutral_idx)) neutral_idx <- seq_len(ncol(G))
  uniq_chrs <- unique(as.character(bim$CHR))
  loco_list <- vector("list", length(uniq_chrs))
  names(loco_list) <- uniq_chrs
  n <- nrow(G)

  if (length(uniq_chrs) < 2L) {
    rk <- min(n - 1L, length(neutral_idx), as.integer(n_pcs))
    loco_list[[1L]] <- stats::prcomp(G[, neutral_idx, drop = FALSE], center = TRUE, scale. = FALSE, rank. = rk)$x
    return(loco_list)
  }

  chr_neutral <- as.character(bim$CHR[neutral_idx])
  use_gram <- length(neutral_idx) > n

  if (use_gram) {
    X_all <- G[, neutral_idx, drop = FALSE]
    X_all <- sweep(X_all, 2L, colMeans(X_all), "-")
    M_all <- tcrossprod(X_all)
    M_all <- 0.5 * (M_all + t(M_all))

    for (ch in uniq_chrs) {
      in_ch <- which(chr_neutral == ch)
      n_loco <- length(neutral_idx) - length(in_ch)
      if (n_loco < max(10L, as.integer(n_pcs) * 2L) || length(in_ch) == 0L) {
        M_loco <- M_all
        n_eff  <- length(neutral_idx)
      } else {
        X_ch <- X_all[, in_ch, drop = FALSE]
        M_loco <- M_all - tcrossprod(X_ch)
        M_loco <- 0.5 * (M_loco + t(M_loco))
        n_eff <- n_loco
      }
      rk <- min(n - 1L, n_eff, as.integer(n_pcs))
      eig <- .leading_sym_eig(M_loco, rk)
      vals <- pmax(0.0, eig$values[seq_len(rk)])
      pc_ch <- sweep(eig$vectors[, seq_len(rk), drop = FALSE], 2L, sqrt(vals), "*")
      colnames(pc_ch) <- paste0("LOCO_PC", seq_len(ncol(pc_ch)))
      loco_list[[ch]] <- pc_ch
    }
    return(loco_list)
  }

  for (ch in uniq_chrs) {
    cols_loco <- neutral_idx[chr_neutral != ch]
    if (length(cols_loco) < max(10L, as.integer(n_pcs) * 2L)) cols_loco <- neutral_idx
    rk <- min(n - 1L, length(cols_loco), as.integer(n_pcs))
    pc_ch <- stats::prcomp(G[, cols_loco, drop = FALSE], center = TRUE, scale. = FALSE, rank. = rk)$x
    colnames(pc_ch) <- paste0("LOCO_PC", seq_len(ncol(pc_ch)))
    loco_list[[ch]] <- pc_ch
  }
  loco_list
}
