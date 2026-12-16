#' Design Feasibility Diagnostics: Minimum Detectable Effects and Equivalence Margins
#'
#' Identifiability asks whether an environmental effect can be estimated within a clade;
#' feasibility asks how large an effect must be to be detected and how small a margin
#' \code{delta_equiv} can be before equivalence between two clades can never be established.
#' The function runs the clade-conditional scan on a random sample of SNPs and uses the
#' robust empirical spread (MAD) of the clade-specific slope estimates across SNPs as the
#' effective standard error of each clade. This empirical-null standard error includes the
#' effects of nuisance adjustment, cluster dependence and residual structure, and is
#' conservative when a few SNPs carry real signals. It is computed in the same units as
#' \code{delta_equiv}.
#'
#' @param prep Output of \code{idacco_prep()}, or \code{NULL} to supply \code{G}, \code{E},
#'   \code{clades} (and optionally \code{cluster_id}) directly.
#' @param small_cluster_thresh Clades with fewer clusters trigger a warning about the heterogeneity statistic.
#' @param G,E,clades,cluster_id Matrix inputs used when \code{prep} is \code{NULL}.
#' @param n_snp Number of SNPs sampled for the empirical-null standard errors.
#' @param delta_equiv Equivalence margin to be assessed (same units as the scan).
#' @param alpha Two-sided significance level for detection, and one-sided level for equivalence.
#' @param power Target power.
#' @param seed Random seed for SNP sampling and the scan.
#' @param n_threads Number of threads.
#' @param ... Further arguments passed to \code{idacco_scan()}.
#' @return A list with \code{clade} (per clade and environmental variable: overlap,
#'   standard-error inflation, empirical-null standard error and minimum detectable effect),
#'   \code{pooled} (inverse-variance pooled standard error and minimum detectable effect of the
#'   random-effects mean test, assuming homogeneous independent clades), \code{pairs} (per clade pair: smallest equivalence margin that can be established at the
#'   target power and whether \code{delta_equiv} is feasible) and \code{summary}.
#' @export
idacco_feasibility <- function(prep = NULL, G = NULL, E = NULL, clades = NULL, cluster_id = NULL,
                               n_snp = 500L, delta_equiv = 0.45, alpha = 0.05, power = 0.8,
                               seed = 2026L, n_threads = 2L, small_cluster_thresh = 15L, ...) {
  if (!is.numeric(delta_equiv) || length(delta_equiv) != 1L || !is.finite(delta_equiv) || delta_equiv <= 0) {
    stop("delta_equiv must be a positive finite scalar.")
  }
  if (!is.numeric(alpha) || length(alpha) != 1L || alpha <= 0 || alpha >= 1) stop("alpha must be in (0, 1).")
  if (!is.numeric(power) || length(power) != 1L || power <= 0 || power >= 1) stop("power must be in (0, 1).")

  set.seed(seed)
  if (!is.null(prep)) {
    p_all <- ncol(prep$G)
    sel <- sort(sample.int(p_all, min(as.integer(n_snp), p_all)))
    pg <- prep
    pg$G <- prep$G[, sel, drop = FALSE]
    if (!is.null(prep$G_raw)) pg$G_raw <- prep$G_raw[, sel, drop = FALSE]
    if (!is.null(prep$bim)) pg$bim <- prep$bim[sel, , drop = FALSE]
    fit <- suppressWarnings(idacco_scan(
      prep = pg, delta_equiv = delta_equiv, n_boot_equiv = 10L, resampling = "none",
      include_weak_clades = TRUE, seed = seed, n_threads = n_threads, ...
    ))
  } else {
    if (is.null(G) || is.null(E) || is.null(clades)) stop("Provide either prep or G, E and clades.")
    p_all <- ncol(G)
    sel <- sort(sample.int(p_all, min(as.integer(n_snp), p_all)))
    fit <- suppressWarnings(idacco_scan(
      G = G[, sel, drop = FALSE], E = E, clades = clades, cluster_id = cluster_id,
      delta_equiv = delta_equiv, n_boot_equiv = 10L, resampling = "none",
      include_weak_clades = TRUE, seed = seed, n_threads = n_threads, ...
    ))
  }

  ident <- fit$identifiability
  env_nms <- sub("^Overlap_", "", grep("^Overlap_", colnames(ident), value = TRUE))
  q <- length(env_nms)
  if (q == 0L) stop("No Overlap_ columns found; feasibility diagnostics require ortho_method = 'fwl'.")
  z_det <- stats::qnorm(1 - alpha / 2) + stats::qnorm(power)
  z_eq  <- stats::qnorm(1 - alpha) + stats::qnorm((1 + power) / 2)

  # Robust empirical-null covariance of slope estimates across sampled SNPs, per clade
  null_cov <- vector("list", nrow(ident))
  for (c_i in seq_len(nrow(ident))) {
    bm <- fit$clade_betas[[c_i]]
    if (is.null(bm)) next
    bm <- as.matrix(bm)
    if (nrow(bm) != q && ncol(bm) == q) bm <- t(bm)
    if (nrow(bm) != q) next
    sds <- apply(bm, 1L, stats::mad, na.rm = TRUE)
    if (any(!is.finite(sds))) next
    cm <- diag(sds^2, q)
    if (q >= 2L) {
      rho <- suppressWarnings(stats::cor(t(bm), method = "spearman", use = "pairwise.complete.obs"))
      rho <- 2 * sin(pi * rho / 6)
      rho[!is.finite(rho)] <- 0
      diag(rho) <- 1
      cm <- diag(sds, q) %*% rho %*% diag(sds, q)
    }
    null_cov[[c_i]] <- cm
  }

  rows <- list()
  for (c_i in seq_len(nrow(ident))) {
    for (k in seq_len(q)) {
      se_k <- if (is.null(null_cov[[c_i]])) NA_real_ else sqrt(null_cov[[c_i]][k, k])
      ov_k <- ident[[paste0("Overlap_", env_nms[k])]][c_i]
      rows[[length(rows) + 1L]] <- data.frame(
        Clade = ident$Clade[c_i], N = ident$N[c_i], N_Clusters = ident$N_Clusters[c_i],
        Status = ident$Status[c_i], Env = env_nms[k], Overlap = ov_k,
        SE_Inflation = if (is.finite(ov_k) && ov_k > 0) 1 / sqrt(ov_k) else NA_real_,
        SE_Null = se_k, MDE = z_det * se_k, stringsAsFactors = FALSE
      )
    }
  }
  clade_tbl <- do.call(rbind, rows)

  # Inverse-variance pooled standard error across estimable clades (homogeneous, independent clades):
  # the effect detectable by the random-effects mean test is smaller than the per-clade MDE.
  pooled_tbl <- do.call(rbind, lapply(env_nms, function(en) {
    se <- clade_tbl$SE_Null[clade_tbl$Env == en]
    se <- se[is.finite(se) & se > 0]
    se_p <- if (length(se)) 1 / sqrt(sum(1 / se^2)) else NA_real_
    data.frame(Env = en, N_Clades = length(se), SE_Pooled = se_p, MDE_Pooled = z_det * se_p,
               stringsAsFactors = FALSE)
  }))

  prow <- list()
  nc <- nrow(ident)
  if (nc >= 2L) {
    for (a in seq_len(nc - 1L)) for (b in (a + 1L):nc) {
      if (is.null(null_cov[[a]]) || is.null(null_cov[[b]])) next
      lam <- max(eigen(null_cov[[a]] + null_cov[[b]], symmetric = TRUE, only.values = TRUE)$values)
      dmin <- z_eq * sqrt(max(lam, 0))
      prow[[length(prow) + 1L]] <- data.frame(
        Clade_1 = ident$Clade[a], Clade_2 = ident$Clade[b], Delta_Min = dmin,
        Delta_Equiv = delta_equiv, Feasible = is.finite(dmin) && dmin <= delta_equiv,
        stringsAsFactors = FALSE
      )
    }
  }
  pair_tbl <- if (length(prow)) do.call(rbind, prow) else data.frame()

  summ <- list(
    n_snp_used = length(sel), alpha = alpha, power = power, delta_equiv = delta_equiv,
    n_pairs = nrow(pair_tbl),
    n_pairs_feasible = if (nrow(pair_tbl)) sum(pair_tbl$Feasible) else 0L,
    median_delta_min = if (nrow(pair_tbl)) stats::median(pair_tbl$Delta_Min) else NA_real_,
    small_cluster_clades = {
      nclu <- ident$N_Clusters
      as.character(ident$Clade[is.finite(nclu) & nclu > 0L & nclu < small_cluster_thresh])
    },
    small_cluster_thresh = small_cluster_thresh
  )
  if (length(summ$small_cluster_clades)) {
    warning(sprintf(paste0("Clades with fewer than %d clusters (%s): cluster-robust heterogeneity p-values (p_het) are ",
                           "anti-conservative here; interpret 'heterogeneous_GEA' as diagnostic, or use het_method = 'gc'."),
                    small_cluster_thresh, paste(summ$small_cluster_clades, collapse = ", ")), call. = FALSE)
  }
  structure(list(clade = clade_tbl, pooled = pooled_tbl, pairs = pair_tbl, summary = summ), class = "idacco_feasibility")
}

#' @export
print.idacco_feasibility <- function(x, ...) {
  s <- x$summary
  cat(sprintf("idacco feasibility (%d sampled SNPs; alpha = %.2f, target power = %.2f)\n",
              s$n_snp_used, s$alpha, s$power))
  cat(sprintf("Equivalence margin %.3f is feasible for %d of %d clade pairs (median minimum margin %.3f).\n",
              s$delta_equiv, s$n_pairs_feasible, s$n_pairs, s$median_delta_min))
  print(x$clade, row.names = FALSE, digits = 3)
  cat("Pooled (random-effects mean) minimum detectable effect, assuming homogeneous independent clades:\n")
  print(x$pooled, row.names = FALSE, digits = 3)
  invisible(x)
}
