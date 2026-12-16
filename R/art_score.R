#' Stage 6: Estimate Heuristic Artificial-Selection Score (E-LD, Real F_IS, Optional QTL)
#'
#' @param G Scaled genotype matrix (n x p).
#' @param bim SNP map with CHR and BP.
#' @param G_raw Optional unscaled 0/1/2/NA dosage matrix.
#' @param qtl_regions Optional production QTL intervals (CHR, START, END, WEIGHT).
#' @param window_bp Physical window radius in bp (default = 500000).
#' @param ld_weight \code{"uniform"}, \code{"linear_decay"}, or \code{"distance_boost"}.
#' @param use_eld Include E-LD (default = TRUE).
#' @param use_fis Include windowed F_IS (default = TRUE).
#' @param use_qtl Include QTL overlap when provided (default = TRUE).
#' @param n_threads OpenMP threads (default = 2L).
#' @export
estimate_art_score <- function(
    G, bim, G_raw = NULL, qtl_regions = NULL, window_bp = 500000,
    ld_weight = c("uniform", "linear_decay", "distance_boost"),
    use_eld = TRUE, use_fis = TRUE, use_qtl = TRUE, n_threads = 2L
) {
  ld_weight <- match.arg(ld_weight)
  ld_mode <- switch(ld_weight, uniform = 0L, linear_decay = 1L, distance_boost = 2L)
  storage.mode(G) <- "double"
  if (!is.null(G_raw)) storage.mode(G_raw) <- "double"

  chr_fac <- as.factor(bim$CHR)
  chr_int <- as.integer(chr_fac)
  bp_dbl  <- as.double(bim$BP)
  ord <- order(chr_int, bp_dbl)
  is_sorted <- identical(ord, seq_along(ord))
  if (!is_sorted) {
    G <- G[, ord, drop = FALSE]
    if (!is.null(G_raw)) G_raw <- G_raw[, ord, drop = FALSE]
    chr_int <- chr_int[ord]; bp_dbl <- bp_dbl[ord]
  }

  qtl_chr <- qtl_start <- qtl_end <- qtl_weight <- NULL
  if (isTRUE(use_qtl) && !is.null(qtl_regions) && nrow(qtl_regions) > 0L) {
    q_c <- as.integer(factor(as.character(qtl_regions$CHR), levels = levels(chr_fac)))
    valid_q <- !is.na(q_c)
    if (any(valid_q)) {
      qsub <- qtl_regions[valid_q, , drop = FALSE]
      qtl_chr    <- q_c[valid_q]
      qtl_start  <- as.double(qsub$START)
      qtl_end    <- as.double(qsub$END)
      qtl_weight <- if ("WEIGHT" %in% colnames(qsub)) as.double(qsub$WEIGHT) else rep(0.90, nrow(qsub))
    }
  }

  res <- .Call(
    "C_idacco_art_score", G, G_raw, chr_int, bp_dbl,
    qtl_chr, qtl_start, qtl_end, qtl_weight,
    as.double(window_bp), as.integer(ld_mode),
    as.logical(use_eld), as.logical(use_fis), as.logical(use_qtl), as.integer(n_threads)
  )
  df <- as.data.frame(res, stringsAsFactors = FALSE)
  if (!is_sorted) { df <- df[order(ord), , drop = FALSE]; rownames(df) <- NULL }
  snp_ids <- if (!is.null(bim$SNP)) as.character(bim$SNP) else if (!is.null(colnames(G))) colnames(G) else sprintf("SNP%05d", nrow(df))
  df <- cbind(data.frame(SNP = snp_ids, stringsAsFactors = FALSE), df)
  df
}

#' Calibration & Discrimination Diagnostics for Artificial-Selection Score
#'
#' @param scores Heuristic scores in (0, 1).
#' @param labels Binary sweep labels (1 = sweep, 0 = neutral).
#' @param n_bins Number of reliability bins (default = 10L).
#' @export
calibrate_art_score <- function(scores, labels, n_bins = 10L) {
  y <- as.integer(as.logical(labels))
  s <- pmin(1.0 - 1e-6, pmax(1e-6, as.double(scores)))
  brier <- mean((s - y)^2)
  logit_s <- log(s / (1.0 - s))
  fit_cal <- suppressWarnings(stats::glm(y ~ logit_s, family = stats::binomial()))
  cf <- stats::coef(fit_cal)

  n1 <- sum(y == 1L); n0 <- sum(y == 0L); r_all <- rank(s)
  auroc <- (sum(r_all[y == 1L]) - n1 * (n1 + 1.0) / 2.0) / (as.double(n1) * as.double(n0))

  ths <- sort(unique(c(0.5, stats::quantile(s, probs = seq(0.05, 0.95, by = 0.05)))))
  best_j <- -Inf; best_th <- 0.5; best_sens <- NA; best_spec <- NA
  for (th in ths) {
    pred <- s >= th
    sens <- mean(pred[y == 1L]); spec <- mean(!pred[y == 0L])
    if (sens + spec - 1.0 > best_j) { best_j <- sens + spec - 1.0; best_th <- th; best_sens <- sens; best_spec <- spec }
  }

  breaks <- seq(0.0, 1.0, length.out = n_bins + 1L)
  bins <- cut(s, breaks = breaks, include.lowest = TRUE)
  rel_df <- data.frame(
    Bin = levels(bins), Count = as.integer(table(bins)),
    Mean_Pred = as.numeric(tapply(s, bins, mean)),
    Obs_Rate  = as.numeric(tapply(y, bins, mean)), stringsAsFactors = FALSE
  )
  rel_df <- rel_df[rel_df$Count > 0L, , drop = FALSE]; rownames(rel_df) <- NULL

  list(brier_score = brier, cal_intercept = unname(cf[1L]), cal_slope = unname(cf[2L]),
       auroc = auroc, threshold = best_th, sensitivity = best_sens, specificity = best_spec,
       reliability_table = rel_df, calibrated_prob = as.numeric(fit_cal$fitted.values))
}
