#' Simulate Controlled Demographic-Environmental Scenarios A through H
#'
#' @param scenario Scenario letter in \code{c("A","B","C","D","E","F","G","H")}.
#' @param n_clades Number of genetic clades (default = 3L).
#' @param n_per_clade Animals per clade (default = 140L).
#' @param n_snp Number of SNPs across 6 chromosomes (default = 600L).
#' @param n_signal Number of true signal SNPs (default = 24L).
#' @param beta_mag True environmental effect magnitude (default = 0.50).
#' @param out_dir Optional directory to export PLINK BED + EnvironmentData.dat.
#' @param seed Random seed (default = 2026L).
#' @export
simulate_scenario_suite <- function(
    scenario = c("A", "B", "C", "D", "E", "F", "G", "H"),
    n_clades = 3L, n_per_clade = 140L, n_snp = 600L, n_signal = 24L,
    beta_mag = 0.50, out_dir = NULL, seed = 2026L
) {
  scenario <- match.arg(scenario)
  set.seed(seed)
  n_ind <- n_clades * n_per_clade
  clade_id <- rep(seq_len(n_clades), each = n_per_clade)
  clade_names <- sprintf("Clade_%02d", seq_len(n_clades))

  n_chr <- 6L
  chr_vec <- rep(seq_len(n_chr), each = n_snp %/% n_chr)
  if (length(chr_vec) < n_snp) chr_vec <- c(chr_vec, rep(n_chr, n_snp - length(chr_vec)))
  bp_vec <- integer(n_snp)
  for (c_id in seq_len(n_chr)) { idx <- which(chr_vec == c_id); bp_vec[idx] <- seq_along(idx) * 25000L }
  snp_names <- sprintf("rs_C%02d_%04d", chr_vec, seq_len(n_snp))
  bim <- data.frame(CHR = chr_vec, SNP = snp_names, CM = round(bp_vec / 1e6, 4),
                    BP = bp_vec, A1 = "A", A2 = "G", stringsAsFactors = FALSE)

  Z_lat <- matrix(stats::rnorm(n_ind * 3L), nrow = n_ind, ncol = 3L)
  clade_shift <- seq(-1.5, 1.5, length.out = n_clades)
  Z_lat[, 1L] <- Z_lat[, 1L] + clade_shift[clade_id]
  LON <- 30.0 + 2.5 * Z_lat[, 1L] + stats::rnorm(n_ind, 0, 0.35)
  LAT <- 39.0 + 1.8 * Z_lat[, 2L] + stats::rnorm(n_ind, 0, 0.35)

  demo_env_w <- switch(EXPR = scenario, A = 0.05, B = 1.60, C = 0.65, D = 1.60, E = 0.65, F = 1.40, G = 4.00, H = 1.20)
  env_noise  <- switch(EXPR = scenario, G = 0.03, 1.00)

  if (scenario == "H") {
    E1 <- demo_env_w * sin(1.2 * Z_lat[, 1L]) + 0.6 * (Z_lat[, 2L]^2 - 1.0) + stats::rnorm(n_ind, 0, 0.85)
  } else {
    E1 <- demo_env_w * (0.8 * Z_lat[, 1L] + 0.4 * Z_lat[, 2L]) + stats::rnorm(n_ind, 0, env_noise)
  }
  E1 <- as.numeric(scale(E1))

  true_beta <- matrix(0.0, nrow = n_clades, ncol = n_snp)
  sig_idx <- seq_len(min(n_signal, n_snp))
  expected_class <- rep("insufficient_evidence", n_snp)
  if (scenario %in% c("C", "D", "H")) {
    true_beta[, sig_idx] <- beta_mag; expected_class[sig_idx] <- "clade_consistent_GEA"
  } else if (scenario == "E") {
    true_beta[1L, sig_idx] <- beta_mag * 1.4; expected_class[sig_idx] <- "single_clade_signal_candidate"
  } else if (scenario == "F") {
    true_beta[1L, sig_idx] <- beta_mag * 1.3; true_beta[2L, sig_idx] <- -beta_mag * 1.3
    expected_class[sig_idx] <- "single_clade_signal_candidate"
  } else if (scenario == "G") {
    true_beta[, sig_idx] <- beta_mag; expected_class[] <- "not_estimable"
  }

  p_anc <- stats::runif(n_snp, 0.25, 0.75)
  load_Z <- matrix(stats::rnorm(3L * n_snp, 0, 0.45), nrow = 3L, ncol = n_snp)
  G_dosage <- matrix(0.0, nrow = n_ind, ncol = n_snp)
  for (j in seq_len(n_snp)) {
    demo_lin <- if (scenario == "H") {
      1.3 * sin(1.2 * Z_lat[, 1L]) * sign(load_Z[1L, j]) + 0.7 * (Z_lat[, 2L]^2 - 1.0)
    } else as.numeric(Z_lat %*% load_Z[, j])
    logit_p <- stats::qlogis(p_anc[j]) + demo_lin + true_beta[clade_id, j] * E1
    G_dosage[, j] <- stats::rbinom(n_ind, size = 2L, prob = pmin(0.98, pmax(0.02, stats::plogis(logit_p))))
  }

  iids <- sprintf("IND_%04d", seq_len(n_ind))
  fam <- data.frame(FID = clade_names[clade_id], IID = iids, PAT = 0L, MAT = 0L,
                    SEX = sample(c(1L, 2L), n_ind, replace = TRUE), PHENOTYPE = -9L, stringsAsFactors = FALSE)
  env_df <- data.frame(IID = iids, EnvGrad = round(E1, 4), LON = round(LON, 4), LAT = round(LAT, 4), stringsAsFactors = FALSE)
  rownames(G_dosage) <- iids; colnames(G_dosage) <- snp_names

  af <- colMeans(G_dosage) / 2.0
  sd_g <- sqrt(pmax(1e-8, 2.0 * af * (1.0 - af)))
  G_scaled <- sweep(sweep(G_dosage, 2L, 2.0 * af, "-"), 2L, sd_g, "/")
  bim$MAF <- pmin(af, 1.0 - af)

  files_out <- NULL
  if (!is.null(out_dir)) {
    dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
    bp <- file.path(out_dir, paste0("scenario_", scenario))
    write_plink_bed(bp, G_dosage, fam = fam, bim = bim)
    ep <- file.path(out_dir, "EnvironmentData.dat")
    utils::write.table(env_df, file = ep, quote = FALSE, sep = "\t", row.names = FALSE)
    files_out <- list(bfile = bp, env_file = ep)
  }

  list(scenario = scenario, G_scaled = G_scaled, G_dosage = G_dosage, fam = fam, bim = bim,
       env_df = env_df, Z_true = Z_lat, true_beta = true_beta, true_mu = colMeans(true_beta),
       signal_idx = sig_idx, expected_class = expected_class, files = files_out)
}

#' LFMM2 Baseline Wrapper (Official LEA::lfmm2 if Installed, Otherwise Explicit Ridge Approx)
#' @param G Scaled genotype matrix.
#' @param E Standardized environmental matrix.
#' @param K_lat Number of latent factors.
#' @export
run_baseline_lfmm2 <- function(G, E, K_lat = 3L) {
  if (requireNamespace("LEA", quietly = TRUE)) {
    mod <- LEA::lfmm2(input = G, env = E, K = K_lat)
    tst <- LEA::lfmm2.test(object = mod, input = G, env = E, full = TRUE, genomic.control = TRUE)
    return(list(p_value = as.numeric(tst$pvalues), engine = "LEA::lfmm2 (official)"))
  }
  n <- nrow(G); q <- ncol(E)
  Gc <- scale(G, center = TRUE, scale = FALSE); Ec <- scale(E, center = TRUE, scale = FALSE)
  U_k <- svd(qr.resid(qr(Ec), Gc), nu = min(K_lat, n - q - 1L), nv = 0L)$u
  qr_k <- qr(cbind(1.0, U_k))
  G_res <- qr.resid(qr_k, Gc); E_res <- qr.resid(qr_k, Ec)
  S <- crossprod(E_res) + diag(1e-6, q)
  B <- solve(S, crossprod(E_res, G_res))
  fit_ss <- colSums(B * (S %*% B))
  rss <- pmax(1e-8, colSums(G_res^2) - fit_ss)
  wald <- fit_ss / (rss / max(1L, n - ncol(U_k) - q - 1L))
  gif <- max(1.0, stats::median(wald, na.rm = TRUE) / stats::qchisq(0.5, df = q))
  list(p_value = stats::pchisq(wald / gif, df = q, lower.tail = FALSE),
       engine = "approx_ridge_lfmm (LEA not installed)")
}

#' Partial RDA Baseline Wrapper (Official vegan::rda if Installed, Otherwise Explicit SVD Approx)
#' @param G Scaled genotype matrix.
#' @param E Standardized environmental matrix.
#' @param K_cond Conditioning covariate matrix.
#' @export
run_baseline_prda <- function(G, E, K_cond = NULL) {
  q <- ncol(E)
  if (requireNamespace("vegan", quietly = TRUE)) {
    mod <- if (is.null(K_cond)) vegan::rda(G ~ E) else vegan::rda(G ~ E + Condition(K_cond))
    loadings <- vegan::scores(mod, choices = seq_len(q), display = "species", scaling = "none")
    eng <- "vegan::rda (official)"
  } else {
    Gc <- scale(G, center = TRUE, scale = FALSE); Ec <- scale(E, center = TRUE, scale = FALSE)
    if (!is.null(K_cond)) { qr_k <- qr(cbind(1.0, K_cond)); Gc <- qr.resid(qr_k, Gc); Ec <- qr.resid(qr_k, Ec) }
    sv <- svd(qr.fitted(qr(Ec), Gc), nu = 0L, nv = q)
    loadings <- sv$v %*% diag(sv$d[seq_len(q)], nrow = q)
    eng <- "approx_svd_prda (vegan not installed)"
  }
  centered <- sweep(loadings, 2L, apply(loadings, 2L, stats::median), "-")
  md2 <- rowSums((centered %*% solve(stats::cov(centered) + diag(1e-8, ncol(centered)))) * centered)
  gif <- max(1.0, stats::median(md2, na.rm = TRUE) / stats::qchisq(0.5, df = ncol(centered)))
  list(p_value = stats::pchisq(md2 / gif, df = ncol(centered), lower.tail = FALSE), engine = eng)
}

#' Population-Level Empirical-Covariance GLS Baseline (Explicit Approximation to BayPass)
#' @param G_raw Unscaled 0/1/2/NA dosage matrix.
#' @param E Standardized environmental matrix.
#' @param clades Population/clade vector.
#' @export
run_baseline_pop_gls <- function(G_raw, E, clades) {
  cl <- as.factor(clades); levs <- levels(cl); C <- length(levs); p <- ncol(G_raw); q <- ncol(E)
  P_mat <- matrix(0.0, C, p); E_pop <- matrix(0.0, C, q)
  for (c_i in seq_len(C)) {
    idx <- which(cl == levs[c_i])
    P_mat[c_i, ] <- colMeans(G_raw[idx, , drop = FALSE], na.rm = TRUE) / 2.0
    E_pop[c_i, ] <- colMeans(E[idx, , drop = FALSE], na.rm = TRUE)
  }
  p_bar <- colMeans(P_mat)
  Z <- sweep(sweep(P_mat, 2L, p_bar, "-"), 2L, sqrt(pmax(1e-4, p_bar * (1.0 - p_bar))), "/")
  O_inv <- solve(tcrossprod(Z) / p + diag(0.05, C))
  q_use <- min(q, max(1L, C - 2L))
  X_pop <- cbind(1.0, E_pop[, seq_len(q_use), drop = FALSE])
  XtOiX <- crossprod(X_pop, O_inv %*% X_pop) + diag(1e-6, ncol(X_pop))
  B_gls <- solve(XtOiX, crossprod(X_pop, O_inv %*% Z))
  res_z <- Z - X_pop %*% B_gls
  sig2 <- colSums(res_z * (O_inv %*% res_z)) / max(1L, C - ncol(X_pop))
  V_inv <- solve(solve(XtOiX)[-1L, -1L, drop = FALSE])
  B_env <- B_gls[-1L, , drop = FALSE]
  wald <- colSums(B_env * (V_inv %*% B_env)) / pmax(1e-6, sig2)
  gif <- max(1.0, stats::median(wald, na.rm = TRUE) / stats::qchisq(0.5, df = q_use))
  list(p_value = stats::pchisq(wald / gif, df = q_use, lower.tail = FALSE),
       engine = "approx_pop_gls (use standalone BayPass binary for full MCMC)")
}

#' Comprehensive Scenario Benchmark Suite (Scenarios A-H with Expanded Metrics)
#' @param scenarios Scenario letters A through H.
#' @param n_rep Replicates per scenario (default = 5L).
#' @param ortho_method \code{"fwl"} or \code{"dml_krr"}.
#' @param delta_equiv Biological equivalence margin (default = 0.45).
#' @param n_threads OpenMP threads (default = 2L).
#' @export
evaluate_scenario_benchmark <- function(
    scenarios = c("A", "B", "C", "D", "E", "F", "G", "H"),
    n_rep = 5L, ortho_method = c("fwl", "dml_krr"), delta_equiv = 0.45, n_threads = 2L
) {
  ortho_method <- match.arg(ortho_method)
  rows <- list(); k_row <- 1L

  for (sc in scenarios) {
    rep_df <- lapply(seq_len(n_rep), function(r_i) {
      sim <- simulate_scenario_suite(scenario = sc, seed = 2026L + match(sc, LETTERS) * 100L + r_i)
      prep <- idacco_prep(
        G = sim$G_scaled, G_raw = sim$G_dosage, fam = sim$fam, bim = sim$bim,
        env_df = sim$env_df, coord_cols = c("LON", "LAT"), clades = sim$fam$FID,
        use_loco = TRUE, n_pcs = 3L, n_threads = n_threads
      )
      res <- suppressWarnings(idacco_scan(prep = prep, ortho_method = ortho_method,
                                          delta_equiv = delta_equiv, n_boot_equiv = 300L, n_threads = n_threads))
      df <- res$results
      is_sig <- seq_len(nrow(df)) %in% sim$signal_idx
      unident_rate <- mean(df$classification == "not_estimable")

      if (res$n_estimable_clades < 2L) {
        return(data.frame(
          Unident_Rate = unident_rate, Null_T1_05 = NA_real_, Power_FDR05 = NA_real_,
          Empirical_FDR = NA_real_, Beta_Bias = NA_real_, Beta_RMSE = NA_real_,
          CI95_Coverage = NA_real_, Sign_Acc = NA_real_, Class_Acc = mean(df$classification == sim$expected_class)
        ))
      }

      b_hat <- res$beta_re[, 1L]; se_hat <- res$se_re[, 1L]
      null_b <- b_hat[!is_sig]; null_se <- se_hat[!is_sig]
      ci_cov <- mean(abs(null_b) <= stats::qnorm(0.975) * null_se, na.rm = TRUE)
      sig_calls <- df$q_re < 0.05
      sign_acc <- if (sc %in% c("C", "D", "H")) mean(sign(b_hat[is_sig]) == sign(sim$true_mu[is_sig]), na.rm = TRUE) else NA_real_

      data.frame(
        Unident_Rate  = unident_rate,
        Null_T1_05    = mean(df$p_re[!is_sig] < 0.05, na.rm = TRUE),
        Power_FDR05   = if (sc %in% c("C", "D", "H")) mean(sig_calls[is_sig], na.rm = TRUE) else NA_real_,
        Empirical_FDR = if (sum(sig_calls, na.rm = TRUE) > 0L) sum(sig_calls & !is_sig, na.rm = TRUE) / sum(sig_calls, na.rm = TRUE) else 0.0,
        Beta_Bias     = mean(null_b, na.rm = TRUE),
        Beta_RMSE     = sqrt(mean(null_b^2, na.rm = TRUE)),
        CI95_Coverage = ci_cov,
        Sign_Acc      = sign_acc,
        Class_Acc     = mean(df$classification == sim$expected_class)
      )
    })
    agg <- do.call(rbind, rep_df)
    rows[[k_row]] <- data.frame(
      Scenario      = sc,
      Method        = ortho_method,
      Unident_Rate  = round(mean(agg$Unident_Rate,  na.rm = TRUE), 3),
      Null_T1_05    = round(mean(agg$Null_T1_05,    na.rm = TRUE), 4),
      Power_FDR05   = round(mean(agg$Power_FDR05,   na.rm = TRUE), 3),
      Empirical_FDR = round(mean(agg$Empirical_FDR, na.rm = TRUE), 3),
      Null_Bias     = round(mean(agg$Beta_Bias,     na.rm = TRUE), 4),
      Null_RMSE     = round(mean(agg$Beta_RMSE,     na.rm = TRUE), 4),
      CI95_Cov      = round(mean(agg$CI95_Coverage, na.rm = TRUE), 3),
      Sign_Acc      = round(mean(agg$Sign_Acc,      na.rm = TRUE), 3),
      Class_Acc     = round(mean(agg$Class_Acc,     na.rm = TRUE), 3),
      stringsAsFactors = FALSE
    )
    k_row <- k_row + 1L
  }
  do.call(rbind, rows)
}
