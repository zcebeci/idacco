# Wild cluster bootstrap-t routines for few-cluster designs.

.wcb_sym_inv <- function(S, q) {
  if (q == 1L) return(matrix(1 / pmax(S[, 1L], 1e-20), ncol = 1L))
  det <- pmax(S[, 1L] * S[, 3L] - S[, 2L]^2, 1e-20)
  cbind(S[, 3L] / det, -S[, 2L] / det, S[, 1L] / det)
}
.wcb_sym_mv <- function(S, b, q) {
  if (q == 1L) return(matrix(S[, 1L] * b[, 1L], ncol = 1L))
  cbind(S[, 1L] * b[, 1L] + S[, 2L] * b[, 2L], S[, 2L] * b[, 1L] + S[, 3L] * b[, 2L])
}
.wcb_sym_quad <- function(S, b, q) {
  if (q == 1L) return(S[, 1L] * b[, 1L]^2)
  S[, 1L] * b[, 1L]^2 + 2 * S[, 2L] * b[, 1L] * b[, 2L] + S[, 3L] * b[, 2L]^2
}

.wcb_cr3_mats <- function(Sxx_g, Binv, Gc, q) {
  A_g <- matrix(0, nrow = q * q, ncol = Gc)
  I_q <- diag(1, q)
  for (g in seq_len(Gc)) {
    Sxxg <- matrix(Sxx_g[g, , ], q, q)
    M <- I_q - Sxxg %*% Binv
    if (q == 1L) {
      A_g[1L, g] <- 1 / max(1e-2, as.numeric(M[1L, 1L]))
    } else {
      Ms <- 0.5 * (M + t(M))
      eg <- eigen(Ms, symmetric = TRUE)
      ev <- pmax(1e-2, eg$values)
      A_inv <- eg$vectors %*% diag(1 / ev, q) %*% t(eg$vectors)
      A_g[, g] <- as.numeric(A_inv)
    }
  }
  A_g
}

.wcb_design <- function(E, K, idx, cluster, min_clusters) {
  cl <- match(cluster[idx], unique(cluster[idx])); Gc <- max(cl)
  if (Gc < min_clusters) stop("A clade has fewer than ", min_clusters, " clusters; the bootstrap is not informative.", call. = FALSE)
  Kc <- cbind(rep(1, length(idx)), if (!is.null(K)) K[idx, , drop = FALSE])
  sv <- svd(Kc); U <- sv$u[, sv$d > max(sv$d) * 1e-8, drop = FALSE]
  storage.mode(U) <- "double"
  Ec <- E[idx, , drop = FALSE]; Et <- Ec - U %*% crossprod(U, Ec)
  storage.mode(Et) <- "double"
  q <- ncol(E); rk <- ncol(U)
  Ec_c <- sweep(Ec, 2L, colMeans(Ec), "-")
  ov_k <- colSums(Et^2) / pmax(colSums(Ec_c^2), 1e-20)
  overlap_min <- min(ov_k, na.rm = TRUE)

  Sxx_g <- array(0, c(Gc, q, q))
  Sxx_g_flat <- matrix(0, nrow = q * q, ncol = Gc)
  Etu_g_flat <- matrix(0, nrow = q * rk, ncol = Gc)
  for (g in seq_len(Gc)) {
    ix_g <- which(cl == g)
    Eg <- Et[ix_g, , drop = FALSE]
    Ug <- U[ix_g, , drop = FALSE]
    sg <- crossprod(Eg)
    Sxx_g[g, , ] <- sg
    Sxx_g_flat[, g] <- as.numeric(sg)
    Etu_g_flat[, g] <- as.numeric(crossprod(Eg, Ug))
  }
  Sxx <- crossprod(Et)
  storage.mode(Sxx) <- "double"
  Binv <- tryCatch(solve(Sxx), error = function(e) NULL)
  if (is.null(Binv) || !is.finite(overlap_min) || overlap_min < 1e-8) {
    stop("Environmental design is singular (or fully absorbed by nuisance covariates) within a clade.", call. = FALSE)
  }
  storage.mode(Binv) <- "double"
  A_g_flat <- .wcb_cr3_mats(Sxx_g, Binv, Gc, q)

  r_within <- NA_real_; vif_within <- 1.0
  if (q == 2L) {
    s1 <- stats::sd(Et[, 1L]); s2 <- stats::sd(Et[, 2L])
    if (is.finite(s1) && is.finite(s2) && s1 > 1e-12 && s2 > 1e-12) {
      r_within <- as.numeric(stats::cor(Et[, 1L], Et[, 2L]))
      vif_within <- 1 / max(1 - r_within^2, 1e-12)
    }
  }
  list(idx = as.integer(idx), cl = as.integer(cl), Gc = as.integer(Gc),
       U = U, Et = Et, Sxx_g = Sxx_g, Sxx_g_flat = Sxx_g_flat,
       Sxx = Sxx, B = Binv, A_g_flat = A_g_flat, Etu_g_flat = Etu_g_flat,
       r_within = r_within, vif_within = vif_within, overlap_min = overlap_min)
}

# Retained pure-R helper for unit-test verification against hand-computed CR1 slopes/variances
.wcb_est <- function(Sxy, d, q, m = NULL) {
  if (!is.null(m)) Sxy <- lapply(Sxy, function(S) S * m)
  p <- ncol(Sxy[[1L]])
  beta <- d$B %*% do.call(rbind, lapply(Sxy, colSums))
  s <- lapply(seq_len(q), function(k) {
    out <- Sxy[[k]]
    for (l in seq_len(q)) out <- out - outer(d$Sxx_g[, k, l], beta[l, ])
    out })
  cG <- d$Gc / (d$Gc - 1)
  pairs <- if (q == 1L) list(c(1L, 1L)) else list(c(1L, 1L), c(1L, 2L), c(2L, 2L))
  V <- vapply(pairs, function(ab) {
    acc <- numeric(p)
    for (k in seq_len(q)) for (l in seq_len(q)) acc <- acc + d$B[ab[1L], k] * d$B[ab[2L], l] * colSums(s[[k]] * s[[l]])
    cG * acc }, numeric(p))
  list(beta = t(beta), V = matrix(V, nrow = p))
}

.wcb_pack_designs <- function(des, q) {
  Sxx_tot <- Reduce(`+`, lapply(des, `[[`, "Sxx"))
  Sxx_tot_inv <- solve(Sxx_tot)
  storage.mode(Sxx_tot_inv) <- "double"
  I_q <- diag(1, q)
  c_des <- lapply(des, function(d) {
    M_c <- (I_q - d$Sxx %*% Sxx_tot_inv) %*% d$Sxx
    storage.mode(M_c) <- "double"
    list(d$idx, d$cl, d$Gc, d$U, d$Et, d$Sxx_g_flat, d$Sxx, d$B, d$A_g_flat, M_c, d$Etu_g_flat)
  })
  list(c_des = c_des, Sxx_tot_inv = Sxx_tot_inv)
}

.wcb_pool_p <- function(ref, obs) {
  ref <- sort(as.numeric(ref))
  pmax((length(ref) - findInterval(obs, ref, left.open = TRUE)) / length(ref), 1 / (length(ref) + 1))
}

.wcb_check <- function(G, E, clade, cluster, K, q) {
  n <- nrow(G)
  if (nrow(E) != n || length(clade) != n || length(cluster) != n) stop("G, E, clade and cluster must have the same number of rows.")
  if (q > 2L) stop("idacco_wcb supports q <= 2 environmental variables.")
  if (anyNA(G) || anyNA(E)) stop("G and E must not contain missing values (impute first).")
  if (!is.null(K) && nrow(K) != n) stop("K must have the same number of rows as G.")
  if (any(vapply(split(clade, cluster), function(z) length(unique(z)), 1L) > 1L))
    stop("Clusters shared across clades are not supported yet; give clade-specific cluster labels.")
  if (length(unique(clade)) < 2L) stop("At least two clades are required.")
  invisible(TRUE)
}

.wcb_warn_design <- function(clades, Gc, q, vif_within, r_within, overlap_within = NULL, pool_method = "design") {
  low <- which(Gc < 6L)
  if (length(low)) {
    lbl <- paste0(clades[low], " (k=", Gc[low], ")", collapse = ", ")
    warning("Clades with < 6 clusters detected [", lbl, "]: even with exact nuisance re-projection and CR3/design-weighted WCB-t, power is strongly limited below 6 clusters per clade.", call. = FALSE)
  }
  if (!is.null(overlap_within)) {
    weak_ov <- which(is.finite(overlap_within) & overlap_within < 0.15)
    if (length(weak_ov)) {
      lbl_ov <- paste0(clades[weak_ov], " (overlap=", round(overlap_within[weak_ov], 3), ")", collapse = ", ")
      warning("Low retained environmental variance (< 0.15) after nuisance projection [", lbl_ov, "]: nuisance covariates may be overconditioning cluster-level environments. Reduce n_nuisance_pcs, n_kin_pcs, or n_dbmem.", call. = FALSE)
    }
  }
  if (q == 2L && pool_method == "ivw") {
    max_vif <- max(vif_within, na.rm = TRUE)
    if (is.finite(max_vif) && (max_vif > 5 || min(Gc) < 12L)) {
      warning(sprintf("Joint q = 2 WCB scan with pool_method = 'ivw' has within-clade max VIF = %.2f and min clusters = %d; prefer pool_method = 'design' (default), max-t (p_maxt_wcb_*), or idacco_wcb_ortho_env().",
                      max_vif, min(Gc)), call. = FALSE)
    }
  }
}

.wcb_mult <- function(clade, cluster, B, webb_below, exact_enum = TRUE) {
  webb <- c(-sqrt(1.5), -1, -sqrt(0.5), sqrt(0.5), 1, sqrt(1.5))
  cn <- unique(clade)
  Gcs <- vapply(cn, function(c0) length(unique(cluster[clade == c0])), integer(1L))
  # Exact Rademacher enumeration when total unique cluster count is small (sum(Gcs) <= 12 -> <= 4096 states)
  tot_G <- sum(Gcs)
  if (isTRUE(exact_enum) && tot_G <= 12L && (2^tot_G) <= max(4096L, B)) {
    n_states <- as.integer(2^tot_G)
    grid_mat <- matrix(0, nrow = n_states, ncol = tot_G)
    for (col_i in seq_len(tot_G)) {
      rep_each <- as.integer(2^(col_i - 1L))
      grid_mat[, col_i] <- rep(c(-1, 1), each = rep_each, length.out = n_states)
    }
    out <- vector("list", length(cn)); names(out) <- cn
    pos <- 1L
    for (ci in seq_along(cn)) {
      out[[ci]] <- grid_mat[, pos:(pos + Gcs[ci] - 1L), drop = FALSE]
      storage.mode(out[[ci]]) <- "double"
      pos <- pos + Gcs[ci]
    }
    attr(out, "exact_enumerated") <- TRUE
    return(out)
  }
  out <- lapply(seq_along(cn), function(ci) {
    Gc <- Gcs[ci]
    m <- matrix(sample(if (Gc < webb_below) webb else c(-1, 1), B * Gc, replace = TRUE), B, Gc)
    storage.mode(m) <- "double"
    m
  })
  names(out) <- cn
  attr(out, "exact_enumerated") <- FALSE
  out
}

.wcb_gc <- function(p, df) {
  st <- stats::qchisq(p, df, lower.tail = FALSE)
  lam <- max(1, stats::median(st, na.rm = TRUE) / stats::qchisq(0.5, df))
  list(p = stats::pchisq(st / lam, df, lower.tail = FALSE), lambda = lam)
}

# Statistic-scale calibration helper (supports "gc", "trimmed_gc", and "ldsc_gc")
.wcb_gc_stat <- function(obs, ref, method = c("pooled", "locus", "both"),
                         calibrate = c("gc", "trimmed_gc", "ldsc_gc"),
                         p_raw = NULL, ld_scores = NULL, boot_mean = NULL) {
  method <- match.arg(method)
  calibrate <- match.arg(calibrate)
  ref_vec <- as.numeric(ref)
  ref_vec <- ref_vec[is.finite(ref_vec)]
  lam <- 1.0

  if (calibrate == "gc") {
    m_obs <- stats::median(obs, na.rm = TRUE)
    m_ref <- stats::median(ref_vec, na.rm = TRUE)
    if (is.finite(m_obs) && is.finite(m_ref) && m_ref > 0) lam <- max(1, m_obs / m_ref)
  } else if (calibrate == "trimmed_gc") {
    if (is.null(p_raw)) p_raw <- .wcb_pool_p(ref_vec, obs)
    keep <- is.finite(obs) & is.finite(p_raw) & (p_raw >= 0.05)
    frac0 <- mean(keep)
    if (sum(keep) >= 20L && frac0 >= 0.25) {
      q_ref <- as.numeric(stats::quantile(ref_vec, probs = min(0.5, 0.5 * frac0), na.rm = TRUE))
      m_obs <- stats::median(obs[keep], na.rm = TRUE)
      if (is.finite(m_obs) && is.finite(q_ref) && q_ref > 0) lam <- max(1, m_obs / q_ref)
    } else {
      q25_obs <- as.numeric(stats::quantile(obs, probs = 0.25, na.rm = TRUE))
      q25_ref <- as.numeric(stats::quantile(ref_vec, probs = 0.25, na.rm = TRUE))
      if (is.finite(q25_obs) && is.finite(q25_ref) && q25_ref > 0) lam <- max(1, q25_obs / q25_ref)
    }
  } else if (calibrate == "ldsc_gc") {
    b_mean <- if (!is.null(boot_mean) && is.finite(boot_mean) && boot_mean > 0) boot_mean else mean(ref_vec, na.rm = TRUE)
    if (!is.null(ld_scores) && length(ld_scores) == length(obs) && is.finite(b_mean) && b_mean > 0) {
      y_norm <- obs / b_mean
      cap <- as.numeric(stats::quantile(obs, probs = 0.98, na.rm = TRUE))
      ok <- is.finite(y_norm) & is.finite(ld_scores) & (obs <= cap)
      if (sum(ok) >= 20L && stats::sd(ld_scores[ok]) > 1e-10) {
        fit <- stats::lm.fit(cbind(1, ld_scores[ok]), y_norm[ok])
        if (is.finite(fit$coefficients[1L])) lam <- max(1, as.numeric(fit$coefficients[1L]))
      }
    } else {
      m_obs <- stats::median(obs, na.rm = TRUE)
      m_ref <- stats::median(ref_vec, na.rm = TRUE)
      if (is.finite(m_obs) && is.finite(m_ref) && m_ref > 0) lam <- max(1, m_obs / m_ref)
    }
  }

  obs_sc <- obs / lam
  p_cal <- if (method == "locus" && is.matrix(ref)) {
    (rowSums(t(ref) >= obs_sc) + 1) / (nrow(ref) + 1)
  } else {
    .wcb_pool_p(ref_vec, obs_sc)
  }
  list(p = p_cal, lambda = lam)
}

.wcb_calc_lambda <- function(obs, res_vec, boot_mean, p_raw, calibrate, ld_scores = NULL) {
  if (calibrate == "none") return(1.0)
  res_vec <- res_vec[is.finite(res_vec)]
  if (length(res_vec) == 0L) return(1.0)
  if (calibrate == "gc") {
    m_obs <- stats::median(obs, na.rm = TRUE)
    m_ref <- stats::median(res_vec, na.rm = TRUE)
    return(if (is.finite(m_obs) && is.finite(m_ref) && m_ref > 0) max(1, m_obs / m_ref) else 1.0)
  }
  if (calibrate == "trimmed_gc") {
    keep <- is.finite(obs) & is.finite(p_raw) & (p_raw >= 0.05)
    frac0 <- mean(keep)
    if (sum(keep) >= 20L && frac0 >= 0.25) {
      q_ref <- as.numeric(stats::quantile(res_vec, probs = min(0.5, 0.5 * frac0), na.rm = TRUE))
      m_obs <- stats::median(obs[keep], na.rm = TRUE)
      return(if (is.finite(m_obs) && is.finite(q_ref) && q_ref > 0) max(1, m_obs / q_ref) else 1.0)
    }
    q25_obs <- as.numeric(stats::quantile(obs, probs = 0.25, na.rm = TRUE))
    q25_ref <- as.numeric(stats::quantile(res_vec, probs = 0.25, na.rm = TRUE))
    return(if (is.finite(q25_obs) && is.finite(q25_ref) && q25_ref > 0) max(1, q25_obs / q25_ref) else 1.0)
  }
  if (calibrate == "ldsc_gc") {
    if (!is.null(ld_scores) && length(ld_scores) == length(obs) && is.finite(boot_mean) && boot_mean > 0) {
      y_norm <- obs / boot_mean
      cap <- as.numeric(stats::quantile(obs, probs = 0.98, na.rm = TRUE))
      ok <- is.finite(y_norm) & is.finite(ld_scores) & (obs <= cap)
      if (sum(ok) >= 20L && stats::sd(ld_scores[ok]) > 1e-10) {
        fit <- stats::lm.fit(cbind(1, ld_scores[ok]), y_norm[ok])
        if (is.finite(fit$coefficients[1L])) return(max(1, as.numeric(fit$coefficients[1L])))
      }
    }
    m_obs <- stats::median(obs, na.rm = TRUE)
    m_ref <- stats::median(res_vec, na.rm = TRUE)
    return(if (is.finite(m_obs) && is.finite(m_ref) && m_ref > 0) max(1, m_obs / m_ref) else 1.0)
  }
  1.0
}

#' Clade-Conditional Environmental Orthogonalization for WCB Scans
#'
#' Constructs orthogonalized environmental predictors within clades to prevent
#' collinearity-induced power loss in \code{idacco_wcb()} / \code{idacco_wcb_scan()}.
#'
#' @param E Numeric environmental matrix or data frame (individuals x variables).
#' @param clade Clade label per individual.
#' @param method \code{"pc1"} (default) or \code{"residualize"}.
#' @return A numeric matrix with row names preserved and diagnostic attributes.
#' @export
idacco_wcb_ortho_env <- function(E, clade, method = c("pc1", "residualize")) {
  method <- match.arg(method)
  E <- as.matrix(E)
  storage.mode(E) <- "double"
  clade <- as.character(clade)
  if (nrow(E) != length(clade)) stop("E and clade must have the same number of rows.")
  if (anyNA(E) || anyNA(clade)) stop("E and clade must not contain missing values.")
  if (ncol(E) < 2L) stop("E must have at least 2 columns to orthogonalize.")

  Ec <- E
  for (cn in unique(clade)) {
    ix <- which(clade == cn)
    Ec[ix, ] <- sweep(Ec[ix, , drop = FALSE], 2L, colMeans(Ec[ix, , drop = FALSE]), "-")
  }
  sds <- apply(Ec, 2L, stats::sd)
  if (any(is.na(sds) | sds < 1e-12)) stop("An environmental column has zero variance within clades.")
  Es <- sweep(Ec, 2L, sds, "/")

  if (method == "pc1") {
    pc <- stats::prcomp(Es, center = FALSE, scale. = FALSE)
    z1 <- as.numeric(scale(pc$x[, 1L]))
    out <- matrix(z1, ncol = 1L, dimnames = list(rownames(E), "PC1"))
    attr(out, "var_explained") <- (pc$sdev[1L]^2) / sum(pc$sdev^2)
    attr(out, "rotation") <- pc$rotation[, 1L]
    return(out)
  }

  E_orth <- Es
  for (cn in unique(clade)) {
    ix <- which(clade == cn)
    x1 <- E_orth[ix, 1L]
    denom <- sum(x1^2)
    if (denom > 1e-12) {
      for (j in 2:ncol(E_orth)) {
        xj <- E_orth[ix, j]
        E_orth[ix, j] <- xj - (sum(x1 * xj) / denom) * x1
      }
    }
  }
  for (j in 2:ncol(E_orth)) {
    sj <- stats::sd(E_orth[, j])
    if (is.finite(sj) && sj > 1e-12) E_orth[, j] <- E_orth[, j] / sj
  }
  colnames(E_orth) <- c(colnames(E)[1L], paste0(colnames(E)[-1L], "_orth"))
  rownames(E_orth) <- rownames(E)
  out <- E_orth
  attr(out, "method") <- "residualize"
  out
}

# Helper to assemble final WCB table from observed statistics and streaming exceed counts
.wcb_finalize_df <- function(obs_list, exceed_raw, exceed_cal, locus_raw, locus_cal,
                             n_draws_tot, B_eff, C, q, method, calibrate, snp, ord_raw, ord_cal, pool_method = "design") {
  p <- length(snp)
  n_streams <- if (q == 2L) 6L else 3L
  map_back <- function(cnt_sorted, ord_idx) {
    out <- numeric(p)
    out[ord_idx] <- pmax(cnt_sorted / n_draws_tot, 1 / (n_draws_tot + 1))
    out
  }

  T2 <- obs_list[[1L]]; Q <- obs_list[[2L]]; MCW <- obs_list[[3L]]
  out <- data.frame(
    snp               = snp,
    T2_fe             = T2,
    Q_het             = Q,
    max_clade_W       = MCW,
    p_fe_cr1          = stats::pchisq(T2, q, lower.tail = FALSE),
    p_het_cr1         = stats::pchisq(if (pool_method == "design") (C - 1L) * q * Q else Q, (C - 1L) * q, lower.tail = FALSE),
    p_single_cr1      = pmin(1, C * stats::pchisq(MCW, q, lower.tail = FALSE)),
    p_fe_wcb_pooled   = NA_real_,
    p_het_wcb_pooled  = NA_real_,
    p_single_wcb_pooled = NA_real_,
    p_fe_wcb_locus    = NA_real_,
    p_het_wcb_locus   = NA_real_,
    p_single_wcb_locus = NA_real_,
    stringsAsFactors  = FALSE
  )

  if (method %in% c("pooled", "both")) {
    out$p_fe_wcb_pooled     <- map_back(exceed_raw[[1L]], ord_raw[[1L]])
    out$p_het_wcb_pooled    <- map_back(exceed_raw[[2L]], ord_raw[[2L]])
    out$p_single_wcb_pooled <- map_back(exceed_raw[[3L]], ord_raw[[3L]])
  }
  if (method %in% c("locus", "both")) {
    out$p_fe_wcb_locus     <- (locus_raw[[1L]] + 1) / (B_eff + 1)
    out$p_het_wcb_locus    <- (locus_raw[[2L]] + 1) / (B_eff + 1)
    out$p_single_wcb_locus <- (locus_raw[[3L]] + 1) / (B_eff + 1)
  }

  if (q == 2L) {
    out$T2_fe1   <- obs_list[[4L]]
    out$T2_fe2   <- obs_list[[5L]]
    out$T2_max_t <- obs_list[[6L]]
    out$p_fe1_cr1 <- stats::pchisq(obs_list[[4L]], 1L, lower.tail = FALSE)
    out$p_fe2_cr1 <- stats::pchisq(obs_list[[5L]], 1L, lower.tail = FALSE)
    out$p_fe1_wcb_pooled  <- NA_real_; out$p_fe2_wcb_pooled  <- NA_real_; out$p_maxt_wcb_pooled <- NA_real_
    out$p_fe1_wcb_locus   <- NA_real_; out$p_fe2_wcb_locus   <- NA_real_; out$p_maxt_wcb_locus  <- NA_real_
    if (method %in% c("pooled", "both")) {
      out$p_fe1_wcb_pooled  <- map_back(exceed_raw[[4L]], ord_raw[[4L]])
      out$p_fe2_wcb_pooled  <- map_back(exceed_raw[[5L]], ord_raw[[5L]])
      out$p_maxt_wcb_pooled <- map_back(exceed_raw[[6L]], ord_raw[[6L]])
    }
    if (method %in% c("locus", "both")) {
      out$p_fe1_wcb_locus  <- (locus_raw[[4L]] + 1) / (B_eff + 1)
      out$p_fe2_wcb_locus  <- (locus_raw[[5L]] + 1) / (B_eff + 1)
      out$p_maxt_wcb_locus <- (locus_raw[[6L]] + 1) / (B_eff + 1)
    }
  }

  if (calibrate != "none") {
    if (method %in% c("pooled", "both")) {
      out$p_fe_wcb_gc     <- map_back(exceed_cal[[1L]], ord_cal[[1L]])
      out$p_het_wcb_gc    <- map_back(exceed_cal[[2L]], ord_cal[[2L]])
      out$p_single_wcb_gc <- map_back(exceed_cal[[3L]], ord_cal[[3L]])
      if (q == 2L) {
        out$p_fe1_wcb_gc  <- map_back(exceed_cal[[4L]], ord_cal[[4L]])
        out$p_fe2_wcb_gc  <- map_back(exceed_cal[[5L]], ord_cal[[5L]])
        out$p_maxt_wcb_gc <- map_back(exceed_cal[[6L]], ord_cal[[6L]])
      }
    } else {
      out$p_fe_wcb_gc     <- (locus_cal[[1L]] + 1) / (B_eff + 1)
      out$p_het_wcb_gc    <- (locus_cal[[2L]] + 1) / (B_eff + 1)
      out$p_single_wcb_gc <- (locus_cal[[3L]] + 1) / (B_eff + 1)
      if (q == 2L) {
        out$p_fe1_wcb_gc  <- (locus_cal[[4L]] + 1) / (B_eff + 1)
        out$p_fe2_wcb_gc  <- (locus_cal[[5L]] + 1) / (B_eff + 1)
        out$p_maxt_wcb_gc <- (locus_cal[[6L]] + 1) / (B_eff + 1)
      }
    }
  }
  out
}

#' Streaming Wild Cluster Bootstrap-t Inference for Few Clusters
#'
#' @export
idacco_wcb <- function(G, E, clade, cluster, K = NULL, B = 99L,
                       method = c("pooled", "locus", "both"), webb_below = 12L,
                       min_clusters = 3L, block = 2000L, seed = NULL, warn = TRUE,
                       pool_method = c("design", "ivw"),
                       cov_method = c("cr3", "cr1"),
                       exact_reproj = TRUE,
                       exact_enum = TRUE,
                       calibrate = c("none", "gc", "trimmed_gc", "ldsc_gc"),
                       ld_scores = NULL,
                       n_threads = 2L) {
  method      <- match.arg(method)
  pool_method <- match.arg(pool_method)
  cov_method  <- match.arg(cov_method)
  calibrate   <- match.arg(calibrate)

  G <- as.matrix(G); storage.mode(G) <- "double"
  E <- as.matrix(E); storage.mode(E) <- "double"
  q <- ncol(E); p <- ncol(G)
  if (!is.null(K)) { K <- as.matrix(K); storage.mode(K) <- "double" }
  clade <- as.character(clade); cluster <- as.character(cluster)
  .wcb_check(G, E, clade, cluster, K, q)
  B <- as.integer(B); if (B < 19L) stop("B must be at least 19.")
  if (!is.null(seed)) set.seed(seed)

  cl_names <- unique(clade); C <- length(cl_names)
  des <- lapply(cl_names, function(cn) .wcb_design(E, K, which(clade == cn), cluster, min_clusters))
  pk <- .wcb_pack_designs(des, q)
  Gc <- vapply(des, `[[`, 1L, "Gc")
  r_w <- vapply(des, `[[`, numeric(1L), "r_within")
  vif_w <- vapply(des, `[[`, numeric(1L), "vif_within")
  ov_w <- vapply(des, `[[`, numeric(1L), "overlap_min")
  if (isTRUE(warn)) .wcb_warn_design(cl_names, Gc, q, vif_w, r_w, ov_w, pool_method)

  pool_mode <- if (pool_method == "design") 0L else 1L
  cov_mode  <- if (cov_method == "cr3") 1L else 0L
  mult <- .wcb_mult(clade, cluster, B, webb_below, exact_enum = exact_enum)
  B_eff <- nrow(mult[[1L]])

  # Pass 1: observed statistics (O(p) memory)
  p1 <- .Call("C_idacco_wcb_pass1", G, pk$c_des, pk$Sxx_tot_inv,
              as.integer(pool_mode), as.integer(cov_mode),
              as.integer(block), as.integer(n_threads))

  obs_list <- if (q == 2L) {
    list(p1$T2_fe, p1$Q_het, p1$max_clade_W, p1$T2_fe1, p1$T2_fe2, p1$T2_max_t)
  } else {
    list(p1$T2_fe, p1$Q_het, p1$max_clade_W)
  }
  n_streams <- length(obs_list)
  do_pooled <- as.integer(method %in% c("pooled", "both"))
  do_locus  <- as.integer(method %in% c("locus", "both"))

  ord_raw <- lapply(obs_list, order)
  obs_srt <- Map(function(v, o) v[o], obs_list, ord_raw)

  # Pass 2: streaming O(p) bootstrap counting + bounded reservoir (max 100k draws/stream)
  res_cap <- 100000L
  cfg2 <- as.integer(c(pool_mode, cov_mode, do_pooled, do_locus, 0L, block, res_cap, n_threads, isTRUE(exact_reproj)))
  st2 <- .Call("C_idacco_wcb_stream", G, pk$c_des, pk$Sxx_tot_inv,
               unname(mult), p1$mu_fe,
               list(obs_list, obs_srt, NULL), cfg2)

  n_draws_tot <- st2$n_draws
  exceed_raw <- st2$exceed_raw
  locus_raw  <- st2$locus_exceed
  exceed_cal <- vector("list", n_streams)
  locus_cal  <- vector("list", n_streams)
  ord_cal    <- ord_raw
  lambdas    <- rep(1.0, n_streams)

  if (calibrate != "none") {
    for (si in seq_len(n_streams)) {
      p_raw_s <- if (do_pooled) {
        tmp <- numeric(p); tmp[ord_raw[[si]]] <- pmax(exceed_raw[[si]] / n_draws_tot, 1 / (n_draws_tot + 1)); tmp
      } else {
        (locus_raw[[si]] + 1) / (B_eff + 1)
      }
      b_mean <- st2$sum_boot[si] / max(1, n_draws_tot)
      lambdas[si] <- .wcb_calc_lambda(obs_list[[si]], st2$reservoir[[si]], b_mean, p_raw_s, calibrate, ld_scores)
    }
    obs_cal_loc <- Map(function(v, lam) v / lam, obs_list, lambdas)
    ord_cal <- lapply(obs_cal_loc, order)
    obs_cal_srt <- Map(function(v, o) v[o], obs_cal_loc, ord_cal)

    if (do_pooled && !do_locus && length(st2$reservoir[[1L]]) == n_draws_tot) {
      # All draws fit inside the bounded reservoir: exact lookup without extra C++ pass
      for (si in seq_len(n_streams)) {
        rs <- sort(st2$reservoir[[si]])
        exceed_cal[[si]] <- length(rs) - findInterval(obs_cal_srt[[si]], rs, left.open = TRUE)
      }
    } else {
      cfg3 <- as.integer(c(pool_mode, cov_mode, do_pooled, do_locus, 1L, block, 0L, n_threads, isTRUE(exact_reproj)))
      st3 <- .Call("C_idacco_wcb_stream", G, pk$c_des, pk$Sxx_tot_inv,
                   unname(mult), p1$mu_fe,
                   list(obs_cal_loc, NULL, obs_cal_srt), cfg3)
      exceed_cal <- st3$exceed_cal
      locus_cal  <- st3$locus_exceed
    }
  }

  snp <- if (is.null(colnames(G))) seq_len(p) else colnames(G)
  out <- .wcb_finalize_df(obs_list, exceed_raw, exceed_cal, locus_raw, locus_cal,
                          n_draws_tot, B_eff, C, q, method, calibrate, snp, ord_raw, ord_cal, pool_method = pool_method)
  attr(out, "wcb") <- list(
    B = B_eff, exact_enumerated = isTRUE(attr(mult, "exact_enumerated")),
    clades = cl_names, clusters_per_clade = Gc, q = q,
    webb_below = webb_below, method = method,
    pool_method = pool_method, cov_method = cov_method, exact_reproj = isTRUE(exact_reproj),
    calibrate = calibrate,
    fe_lambda = lambdas[1L], het_lambda = lambdas[2L], single_lambda = lambdas[3L],
    fe1_lambda = if (q == 2L) lambdas[4L] else NA_real_,
    fe2_lambda = if (q == 2L) lambdas[5L] else NA_real_,
    maxt_lambda = if (q == 2L) lambdas[6L] else NA_real_,
    r_within = r_w, vif_within = vif_w, overlap_within = ov_w
  )
  out
}

#' Streaming Wild Cluster Bootstrap-t Scan on an idacco_prep Object
#'
#' @export
idacco_wcb_scan <- function(prep, env = NULL, clades = NULL, n_nuisance_pcs = 3L,
                            n_kin_pcs = 2L, n_dbmem = 0L, B = 99L,
                            method = c("pooled", "locus", "both"), webb_below = 12L,
                            min_clusters = 3L, block = 2000L, seed = NULL, verbose = TRUE,
                            calibrate = c("none", "gc", "trimmed_gc", "ldsc_gc"),
                            warn = TRUE,
                            pool_method = c("design", "ivw"),
                            cov_method = c("cr3", "cr1"),
                            exact_reproj = TRUE,
                            exact_enum = TRUE,
                            ld_scores = NULL,
                            n_threads = 2L) {
  method      <- match.arg(method)
  calibrate   <- match.arg(calibrate)
  pool_method <- match.arg(pool_method)
  cov_method  <- match.arg(cov_method)

  if (!inherits(prep, "idacco_prep")) stop("prep must come from idacco_prep().")
  if (is.null(prep$cluster_id)) stop("prep has no cluster_id; the cluster bootstrap needs clusters.")
  E <- as.matrix(prep$E); if (!is.null(env)) E <- E[, env, drop = FALSE]
  E <- apply(E, 2, function(x) as.numeric(scale(x)))
  storage.mode(E) <- "double"
  q <- ncol(E); G <- prep$G
  storage.mode(G) <- "double"
  clade <- as.character(prep$clades); cluster <- as.character(prep$cluster_id)
  keep <- rep(TRUE, nrow(G))
  if (!is.null(clades)) keep <- clade %in% clades
  ncl <- tapply(cluster[keep], clade[keep], function(z) length(unique(z)))
  drop <- names(ncl)[ncl < min_clusters]
  if (length(drop)) {
    if (verbose) message("Dropping clades with fewer than ", min_clusters, " clusters: ", paste(drop, collapse = ", "))
    keep <- keep & !(clade %in% drop)
  }
  G <- G[keep, , drop = FALSE]; E <- E[keep, , drop = FALSE]; clade <- clade[keep]; cluster <- cluster[keep]
  take_cols <- function(m, k) {
    if (is.null(m)) return(NULL)
    mm <- as.matrix(m)[keep, , drop = FALSE]
    if (is.null(k)) return(mm)
    k <- as.integer(k)
    if (k <= 0L || ncol(mm) == 0L) return(NULL)
    mm[, seq_len(min(k, ncol(mm))), drop = FALSE]
  }
  nuis <- function(m) take_cols(m, n_nuisance_pcs)
  extra <- Filter(Negate(is.null), list(
    take_cols(prep$spatial_dbmem, n_dbmem),
    take_cols(prep$kinship_pcs, n_kin_pcs),
    if (!is.null(prep$tech_covs)) as.matrix(prep$tech_covs)[keep, , drop = FALSE] else NULL
  ))
  extra <- if (length(extra)) do.call(cbind, extra) else NULL
  .wcb_check(G, E, clade, cluster, NULL, q)
  B <- as.integer(B); if (B < 19L) stop("B must be at least 19.")
  if (!is.null(seed)) set.seed(seed)

  cl_names <- unique(clade); C <- length(cl_names)
  mult <- .wcb_mult(clade, cluster, B, webb_below, exact_enum = exact_enum)
  B_eff <- nrow(mult[[1L]])
  chr <- as.character(prep$bim$CHR); uchr <- unique(chr)
  use_loco <- !is.null(prep$loco_pcs) && length(uchr) >= 2L
  chr_iter <- if (use_loco) uchr else "all"
  p <- ncol(G)
  pool_mode <- if (pool_method == "design") 0L else 1L
  cov_mode  <- if (cov_method == "cr3") 1L else 0L

  # Build per-chromosome designs + Pass 1 observed stats (O(p) memory)
  T2 <- Q <- MCW <- numeric(p)
  mu_fe <- matrix(0, nrow = q, ncol = p)
  T1 <- T2m <- MAXT <- if (q == 2L) numeric(p) else NULL
  ov_w <- vif_w <- r_w <- NULL
  Gc_out <- NULL
  chr_des_cache <- vector("list", length(chr_iter)); names(chr_des_cache) <- chr_iter
  chr_cols_cache <- vector("list", length(chr_iter)); names(chr_cols_cache) <- chr_iter

  for (ch in chr_iter) {
    cols <- if (use_loco) which(chr == ch) else seq_len(p)
    K <- if (use_loco) nuis(prep$loco_pcs[[ch]]) else nuis(prep$demo_pcs)
    if (!is.null(extra)) K <- cbind(K, extra)
    if (!is.null(K)) storage.mode(K) <- "double"
    des <- lapply(cl_names, function(cn) .wcb_design(E, K, which(clade == cn), cluster, min_clusters))
    pk <- .wcb_pack_designs(des, q)
    chr_des_cache[[ch]] <- pk
    chr_cols_cache[[ch]] <- cols

    Gc_out <- vapply(des, `[[`, 1L, "Gc")
    ov_c  <- vapply(des, `[[`, numeric(1L), "overlap_min")
    vif_c <- vapply(des, `[[`, numeric(1L), "vif_within")
    r_c   <- vapply(des, `[[`, numeric(1L), "r_within")
    ov_w  <- if (is.null(ov_w))  ov_c  else pmin(ov_w, ov_c, na.rm = TRUE)
    vif_w <- if (is.null(vif_w)) vif_c else pmax(vif_w, vif_c, na.rm = TRUE)
    r_w   <- if (is.null(r_w))   r_c   else ifelse(abs(r_c) > abs(r_w), r_c, r_w)

    p1 <- .Call("C_idacco_wcb_pass1", G[, cols, drop = FALSE], pk$c_des, pk$Sxx_tot_inv,
                as.integer(pool_mode), as.integer(cov_mode),
                as.integer(block), as.integer(n_threads))
    T2[cols] <- p1$T2_fe; Q[cols] <- p1$Q_het; MCW[cols] <- p1$max_clade_W
    mu_fe[, cols] <- p1$mu_fe
    if (q == 2L) { T1[cols] <- p1$T2_fe1; T2m[cols] <- p1$T2_fe2; MAXT[cols] <- p1$T2_max_t }
  }
  if (isTRUE(warn)) .wcb_warn_design(cl_names, Gc_out, q, vif_w, r_w, ov_w, pool_method)

  obs_list <- if (q == 2L) list(T2, Q, MCW, T1, T2m, MAXT) else list(T2, Q, MCW)
  n_streams <- length(obs_list)
  do_pooled <- as.integer(method %in% c("pooled", "both"))
  do_locus  <- as.integer(method %in% c("locus", "both"))
  ord_raw   <- lapply(obs_list, order)
  obs_srt   <- Map(function(v, o) v[o], obs_list, ord_raw)

  # Pass 2: stream chromosome by chromosome in O(p) memory
  exceed_raw <- lapply(seq_len(n_streams), function(.) numeric(p))
  locus_raw  <- lapply(seq_len(n_streams), function(.) integer(p))
  res_list   <- lapply(seq_len(n_streams), function(.) numeric(0L))
  sum_boot   <- numeric(n_streams)
  n_draws_tot <- 0
  res_cap_per_chr <- max(5000L, as.integer(ceiling(100000 / length(chr_iter))))

  for (ch in chr_iter) {
    cols <- chr_cols_cache[[ch]]
    pk   <- chr_des_cache[[ch]]
    obs_loc_ch <- lapply(obs_list, function(v) v[cols])
    cfg2 <- as.integer(c(pool_mode, cov_mode, do_pooled, do_locus, 0L, block, res_cap_per_chr, n_threads, isTRUE(exact_reproj)))
    st2 <- .Call("C_idacco_wcb_stream", G[, cols, drop = FALSE], pk$c_des, pk$Sxx_tot_inv,
                 unname(mult), mu_fe[, cols, drop = FALSE],
                 list(obs_loc_ch, obs_srt, NULL), cfg2)
    n_draws_tot <- n_draws_tot + st2$n_draws
    sum_boot <- sum_boot + st2$sum_boot
    for (si in seq_len(n_streams)) {
      if (do_pooled) exceed_raw[[si]] <- exceed_raw[[si]] + st2$exceed_raw[[si]]
      if (do_locus)  locus_raw[[si]][cols] <- st2$locus_exceed[[si]]
      if (!is.null(st2$reservoir[[si]])) res_list[[si]] <- c(res_list[[si]], st2$reservoir[[si]])
    }
    if (verbose) message("chromosome ", ch, ": ", length(cols), " SNPs")
  }

  # Optional calibration pass (gc / trimmed_gc / ldsc_gc) in O(p) memory
  exceed_cal <- lapply(seq_len(n_streams), function(.) numeric(p))
  locus_cal  <- lapply(seq_len(n_streams), function(.) integer(p))
  ord_cal    <- ord_raw
  lambdas    <- rep(1.0, n_streams)

  if (calibrate != "none") {
    if (calibrate == "ldsc_gc" && is.null(ld_scores) && !is.null(prep$bim)) {
      art_ld <- estimate_art_score(G = G, bim = prep$bim, G_raw = NULL,
                                   use_eld = TRUE, use_fis = FALSE, use_qtl = FALSE,
                                   n_threads = n_threads)
      ld_scores <- art_ld$eld_score
    }
    for (si in seq_len(n_streams)) {
      p_raw_s <- if (do_pooled) {
        tmp <- numeric(p); tmp[ord_raw[[si]]] <- pmax(exceed_raw[[si]] / n_draws_tot, 1 / (n_draws_tot + 1)); tmp
      } else {
        (locus_raw[[si]] + 1) / (B_eff + 1)
      }
      b_mean <- sum_boot[si] / max(1, n_draws_tot)
      lambdas[si] <- .wcb_calc_lambda(obs_list[[si]], res_list[[si]], b_mean, p_raw_s, calibrate, ld_scores)
    }
    obs_cal_loc <- Map(function(v, lam) v / lam, obs_list, lambdas)
    ord_cal     <- lapply(obs_cal_loc, order)
    obs_cal_srt <- Map(function(v, o) v[o], obs_cal_loc, ord_cal)

    if (do_pooled && !do_locus && length(res_list[[1L]]) == n_draws_tot) {
      for (si in seq_len(n_streams)) {
        rs <- sort(res_list[[si]])
        exceed_cal[[si]] <- length(rs) - findInterval(obs_cal_srt[[si]], rs, left.open = TRUE)
      }
    } else {
      for (ch in chr_iter) {
        cols <- chr_cols_cache[[ch]]
        pk   <- chr_des_cache[[ch]]
        obs_cal_ch <- lapply(obs_cal_loc, function(v) v[cols])
        cfg3 <- as.integer(c(pool_mode, cov_mode, do_pooled, do_locus, 1L, block, 0L, n_threads, isTRUE(exact_reproj)))
        st3 <- .Call("C_idacco_wcb_stream", G[, cols, drop = FALSE], pk$c_des, pk$Sxx_tot_inv,
                     unname(mult), mu_fe[, cols, drop = FALSE],
                     list(obs_cal_ch, NULL, obs_cal_srt), cfg3)
        for (si in seq_len(n_streams)) {
          if (do_pooled) exceed_cal[[si]] <- exceed_cal[[si]] + st3$exceed_cal[[si]]
          if (do_locus)  locus_cal[[si]][cols] <- st3$locus_exceed[[si]]
        }
      }
    }
  }

  snp <- if (!is.null(prep$bim$SNP)) as.character(prep$bim$SNP) else if (!is.null(prep$bim[[2L]])) as.character(prep$bim[[2L]]) else seq_len(p)
  out <- .wcb_finalize_df(obs_list, exceed_raw, exceed_cal, locus_raw, locus_cal,
                          n_draws_tot, B_eff, C, q, method, calibrate, snp, ord_raw, ord_cal, pool_method = pool_method)
  out$CHR <- chr
  attr(out, "wcb") <- list(
    B = B_eff, exact_enumerated = isTRUE(attr(mult, "exact_enumerated")),
    clades = cl_names, clusters_per_clade = Gc_out, q = q,
    webb_below = webb_below, method = method, loco = use_loco,
    n_nuisance_pcs = n_nuisance_pcs, dropped_clades = drop,
    pool_method = pool_method, cov_method = cov_method, exact_reproj = isTRUE(exact_reproj),
    calibrate = calibrate,
    fe_lambda = lambdas[1L], het_lambda = lambdas[2L], single_lambda = lambdas[3L],
    fe1_lambda = if (q == 2L) lambdas[4L] else NA_real_,
    fe2_lambda = if (q == 2L) lambdas[5L] else NA_real_,
    maxt_lambda = if (q == 2L) lambdas[6L] else NA_real_,
    n_kin_pcs = if (is.null(n_kin_pcs)) NA_integer_ else as.integer(n_kin_pcs),
    n_dbmem = if (is.null(n_dbmem)) NA_integer_ else as.integer(n_dbmem),
    r_within = r_w, vif_within = vif_w, overlap_within = ov_w
  )
  out
}
