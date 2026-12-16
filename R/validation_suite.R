# Helper: replicate-level mean and two-sided 95% t-interval
.rep_mean_ci <- function(x) {
  v <- x[is.finite(x)]
  n <- length(v)
  if (n == 0L) return(c(mean = NA_real_, lo = NA_real_, hi = NA_real_))
  m <- mean(v)
  if (n < 2L) return(c(mean = m, lo = NA_real_, hi = NA_real_))
  se <- stats::sd(v) / sqrt(n)
  crit <- stats::qt(0.975, df = n - 1L)
  c(mean = m, lo = max(0.0, m - crit * se), hi = min(1.0, m + crit * se))
}

#' Multi-Replicate Null Type I Error Calibration Study
#'
#' Evaluates empirical Type I error rates across repeated independent null
#' simulations (Scenario B: strong demographic-environmental confounding with no
#' true environmental effect) for asymptotic \code{p_re}, plug-in parametric RE
#' bootstrap \code{p_re_param_boot}, and global-null resampling \code{p_global_emp}.
#' Confidence intervals are computed at the replicate level (using the t-distribution
#' across \code{n_rep} independent replicates) to preserve within-replicate SNP dependence.
#'
#' @param clade_counts Integer vector of clade counts to evaluate (default = \code{c(3L, 5L, 8L)}).
#' @param n_rep Number of independent null simulation replicates per clade count (default = 100L).
#' @param n_per_clade Individuals per clade (default = 100L).
#' @param n_snp Number of null SNPs per replicate (default = 200L).
#' @param ortho_method \code{"fwl"} (default) or \code{"dml_krr"}.
#' @param dml_lambda Ridge penalty when \code{ortho_method = "dml_krr"} (default = 2.5).
#' @param n_resamp Number of global-null resampling draws per replicate (default = 99L).
#' @param n_re_boot Number of parametric RE bootstrap draws per replicate (default = 200L).
#' @param alpha Nominal Type I error level (default = 0.05).
#' @param seed Base random seed (default = 2026L).
#' @param n_threads OpenMP threads (default = 2L).
#' @return A list with \code{summary} (replicate-level mean rates and 95\% t-CIs)
#'   and \code{replicates} (per-replicate data frame).
#' @export
validate_type1_calibration <- function(
    clade_counts = c(3L, 5L, 8L),
    n_rep = 100L,
    n_per_clade = 100L,
    n_snp = 200L,
    ortho_method = c("fwl", "dml_krr"),
    dml_lambda = 2.5,
    n_resamp = 99L,
    n_re_boot = 200L,
    alpha = 0.05,
    seed = 2026L,
    n_threads = 2L
) {
  ortho_method <- match.arg(ortho_method)
  rep_rows <- list()
  sum_rows <- list()
  k_rep <- 1L
  k_sum <- 1L

  for (C_val in clade_counts) {
    t1_re_vec   <- rep(NA_real_, n_rep)
    t1_boot_vec <- rep(NA_real_, n_rep)
    t1_glob_vec <- rep(NA_real_, n_rep)
    cor_re_boot_vec <- rep(NA_real_, n_rep)
    cor_re_glob_vec <- rep(NA_real_, n_rep)
    lam_vec         <- rep(NA_real_, n_rep)

    for (r_i in seq_len(n_rep)) {
      s_val <- as.integer(seed + C_val * 10000L + r_i)
      sim <- simulate_scenario_suite(
        scenario = "B", n_clades = as.integer(C_val), n_per_clade = as.integer(n_per_clade),
        n_snp = as.integer(n_snp), n_signal = 0L, seed = s_val
      )
      prep <- idacco_prep(
        G = sim$G_scaled, G_raw = sim$G_dosage, fam = sim$fam, bim = sim$bim,
        env_df = sim$env_df, coord_cols = c("LON", "LAT"), clades = sim$fam$FID,
        use_loco = FALSE, n_pcs = 3L, n_threads = n_threads
      )
      fit <- suppressWarnings(idacco_scan(
        prep = prep, ortho_method = ortho_method, dml_lambda = dml_lambda,
        equiv_method = "max_norm_ucb", delta_equiv = 0.35,
        small_sample_dml = TRUE,
        resampling = if (n_resamp > 0L) "auto" else "none",
        n_resamp = as.integer(n_resamp), n_re_boot = as.integer(n_re_boot),
        n_boot_equiv = 100L, seed = s_val, n_threads = n_threads
      ))
      df <- fit$results

      v_re <- df$p_re[is.finite(df$p_re)]
      v_bt <- df$p_re_param_boot[is.finite(df$p_re_param_boot)]
      v_gl <- df$p_global_emp[is.finite(df$p_global_emp)]

      t1_re_vec[r_i]   <- if (length(v_re) > 0L) mean(v_re < alpha) else NA_real_
      t1_boot_vec[r_i] <- if (length(v_bt) > 0L) mean(v_bt < alpha) else NA_real_
      t1_glob_vec[r_i] <- if (length(v_gl) > 0L) mean(v_gl < alpha) else NA_real_

      ok_bt <- is.finite(df$p_re) & is.finite(df$p_re_param_boot)
      ok_gl <- is.finite(df$p_re) & is.finite(df$p_global_emp)
      cor_re_boot_vec[r_i] <- if (sum(ok_bt) > 2L) stats::cor(df$p_re[ok_bt], df$p_re_param_boot[ok_bt]) else NA_real_
      cor_re_glob_vec[r_i] <- if (sum(ok_gl) > 2L) stats::cor(df$p_re[ok_gl], df$p_global_emp[ok_gl]) else NA_real_
      lam_vec[r_i]         <- fit$global_lambda

      rep_rows[[k_rep]] <- data.frame(
        C_clades = C_val, Method = ortho_method, Rep = r_i,
        T1_p_re = t1_re_vec[r_i],
        T1_p_re_param_boot = t1_boot_vec[r_i],
        T1_p_global_emp = t1_glob_vec[r_i],
        Cor_RE_Boot = cor_re_boot_vec[r_i],
        Cor_RE_Global = cor_re_glob_vec[r_i],
        Global_Lambda = lam_vec[r_i],
        stringsAsFactors = FALSE
      )
      k_rep <- k_rep + 1L
    }

    ci_re <- .rep_mean_ci(t1_re_vec)
    ci_bt <- .rep_mean_ci(t1_boot_vec)
    ci_gl <- .rep_mean_ci(t1_glob_vec)

    sum_rows[[k_sum]] <- data.frame(
      C_clades              = C_val,
      Method                = ortho_method,
      N_Rep                 = n_rep,
      N_SNP_Per_Rep         = n_snp,
      T1_p_re               = round(unname(ci_re["mean"]), 5),
      T1_p_re_RepCI_lo      = round(unname(ci_re["lo"]),   5),
      T1_p_re_RepCI_hi      = round(unname(ci_re["hi"]),   5),
      T1_p_re_param_boot    = round(unname(ci_bt["mean"]), 5),
      T1_p_re_boot_RepCI_lo = round(unname(ci_bt["lo"]),   5),
      T1_p_re_boot_RepCI_hi = round(unname(ci_bt["hi"]),   5),
      T1_p_global_emp       = round(unname(ci_gl["mean"]), 5),
      T1_p_global_RepCI_lo  = round(unname(ci_gl["lo"]),   5),
      T1_p_global_RepCI_hi  = round(unname(ci_gl["hi"]),   5),
      Mean_Cor_RE_Boot      = round(mean(cor_re_boot_vec, na.rm = TRUE), 4),
      Mean_Cor_RE_Global    = round(mean(cor_re_glob_vec, na.rm = TRUE), 4),
      Mean_Global_Lambda    = round(mean(lam_vec, na.rm = TRUE), 4),
      SD_Global_Lambda      = round(stats::sd(lam_vec, na.rm = TRUE), 4),
      stringsAsFactors      = FALSE
    )
    k_sum <- k_sum + 1L
  }

  list(summary = do.call(rbind, sum_rows), replicates = do.call(rbind, rep_rows))
}

#' Exact-Scale Simultaneous Max-Norm UCB Equivalence Coverage Validation
#'
#' Validates finite-sample coverage \eqn{P(\mathrm{UCB}_{1-\alpha}(\Delta_j) \ge \Delta_{\mathrm{true}})},
#' mean UCB width \eqn{\mathbb{E}[\mathrm{UCB}_{1-\alpha}(\Delta_j) - \hat{\Delta}_j]},
#' and equivalence acceptance rates on the exact linear estimand scale of \code{idacco_scan()}.
#' All rates and 95\% confidence intervals are aggregated at the replicate level
#' (across \code{n_rep} independent replicates, each with \code{n_snp} signal SNPs).
#'
#' @param dgp Data-generating process: \code{"linear_gaussian"} (default) or \code{"binomial_logit"}.
#' @param true_deltas Numeric vector of true pairwise max differences to test under
#'   \code{"linear_gaussian"} (default = \code{c(0.0, 0.45, 0.80)}).
#' @param n_rep Number of independent simulation replicates (default = 100L).
#' @param n_clades Number of clades (default = 2L).
#' @param n_per_clade Individuals per clade (default = 200L).
#' @param n_snp Number of signal SNPs per replicate (default = 20L).
#' @param delta_equiv Biological equivalence tolerance \eqn{\delta} (default = 0.45).
#' @param alpha_equiv Nominal one-sided significance level \eqn{\alpha} (default = 0.05).
#' @param n_boot_equiv Bootstrap draws for Max-Norm UCB (default = 1000L).
#' @param seed Base random seed (default = 2026L).
#' @param n_threads OpenMP threads (default = 2L).
#' @return A data frame summarizing true linear \eqn{\Delta}, mean \eqn{\hat{\Delta}},
#'   mean UCB, mean UCB width, replicate-level UCB coverage with 95\% t-CI,
#'   equivalence acceptance rate, and \code{clade_consistent_GEA} rate.
#' @export
validate_equivalence_coverage <- function(
    dgp = c("linear_gaussian", "binomial_logit"),
    true_deltas = c(0.0, 0.45, 0.80),
    n_rep = 100L,
    n_clades = 4L,
    n_per_clade = 200L,
    n_snp = 20L,
    delta_equiv = 0.45,
    alpha_equiv = 0.05,
    n_boot_equiv = 1000L,
    shared_cluster_sd = 0.0,
    n_shared_clusters = 20L,
    seed = 2026L,
    n_threads = 2L
) {
  dgp <- match.arg(dgp)
  out_rows <- list()
  k_row <- 1L

  if (dgp == "linear_gaussian") {
    for (td in true_deltas) {
      d_hat_rep <- ucb_rep <- width_rep <- cov_rep <- numeric(n_rep)
      acc_mn_rep <- cons_mn_rep <- acc_iut_raw_rep <- acc_iut_fdr_rep <- cons_iut_rep <- numeric(n_rep)
      beta_cl <- rep(0.50, n_clades)
      beta_cl[1L] <- 0.50 + td / 2.0
      beta_cl[2L] <- 0.50 - td / 2.0

      for (r_i in seq_len(n_rep)) {
        set.seed(as.integer(seed + round(td * 1000) + r_i * 31L))
        n_ind <- n_clades * n_per_clade
        clade_id <- rep(seq_len(n_clades), each = n_per_clade)
        Z <- matrix(stats::rnorm(n_ind * 2L), nrow = n_ind, ncol = 2L)
        E_raw <- 0.7 * Z[, 1L] + 0.4 * Z[, 2L] + stats::rnorm(n_ind, 0, 1.0)
        E_mat <- matrix(as.numeric(scale(E_raw)), ncol = 1L)
        colnames(E_mat) <- "ENV1"

        cl_vec <- NULL
        if (shared_cluster_sd > 0) {
          # Shared clusters spanning across clades to induce correlated clade estimates
          cl_vec <- rep(seq_len(n_shared_clusters), length.out = n_ind)
        }

        G_mat <- matrix(0.0, nrow = n_ind, ncol = n_snp)
        for (j in seq_len(n_snp)) {
          gamma_j <- stats::rnorm(2L, 0, 0.5)
          cl_eff <- if (!is.null(cl_vec)) stats::rnorm(n_shared_clusters, 0, shared_cluster_sd)[cl_vec] * E_mat[, 1L] else 0.0
          G_mat[, j] <- as.numeric(Z %*% gamma_j) + beta_cl[clade_id] * E_mat[, 1L] + cl_eff + stats::rnorm(n_ind, 0, 1.0)
        }

        fit_mn <- suppressWarnings(idacco_scan(
          G = G_mat, E = E_mat, clades = factor(clade_id), demo_pcs = Z,
          cluster_id = cl_vec, ortho_method = "fwl",
          delta_equiv = delta_equiv, alpha_equiv = alpha_equiv,
          n_boot_equiv = as.integer(n_boot_equiv),
          equiv_method = "max_norm_ucb",
          seed = as.integer(seed + r_i), n_threads = n_threads
        ))
        df <- fit_mn$results
        # Pairwise IUT classification on the exact same replicate
        assoc_ok <- !is.na(df$q_assoc) & (df$q_assoc < 0.05)
        het_ok   <- !is.na(df$q_het_fdr) & (df$q_het_fdr < 0.05)
        iut_fdr  <- !is.na(df$q_equiv_iut) & (df$q_equiv_iut < 0.05)

        d_hat_rep[r_i]       <- mean(df$delta_hat, na.rm = TRUE)
        ucb_rep[r_i]         <- mean(df$ucb_delta, na.rm = TRUE)
        width_rep[r_i]       <- mean(df$ucb_delta - df$delta_hat, na.rm = TRUE)
        cov_rep[r_i]         <- mean(df$ucb_delta >= td, na.rm = TRUE)
        acc_mn_rep[r_i]      <- mean(df$ucb_delta < delta_equiv, na.rm = TRUE)
        cons_mn_rep[r_i]     <- mean(df$classification == "clade_consistent_GEA", na.rm = TRUE)
        acc_iut_raw_rep[r_i] <- mean(df$p_equiv_iut < alpha_equiv, na.rm = TRUE)
        acc_iut_fdr_rep[r_i] <- mean(iut_fdr, na.rm = TRUE)
        cons_iut_rep[r_i]    <- mean(assoc_ok & iut_fdr & !het_ok, na.rm = TRUE)
      }

      ci_cov <- .rep_mean_ci(cov_rep)
      out_rows[[k_row]] <- data.frame(
        DGP                    = dgp,
        True_Delta_Linear      = td,
        N_Rep                  = n_rep,
        N_SNP_Per_Rep          = n_snp,
        Mean_Delta_Hat         = round(mean(d_hat_rep, na.rm = TRUE), 4),
        Mean_UCB_Delta         = round(mean(ucb_rep,   na.rm = TRUE), 4),
        Mean_UCB_Width         = round(mean(width_rep, na.rm = TRUE), 4),
        UCB_Coverage           = round(unname(ci_cov["mean"]), 4),
        UCB_Cov_RepCI_lo       = round(unname(ci_cov["lo"]),   4),
        UCB_Cov_RepCI_hi       = round(unname(ci_cov["hi"]),   4),
        Equiv_Accept_MaxNorm   = round(mean(acc_mn_rep,      na.rm = TRUE), 4),
        Consistent_GEA_MaxNorm = round(mean(cons_mn_rep,     na.rm = TRUE), 4),
        Equiv_Accept_IUT_Raw   = round(mean(acc_iut_raw_rep, na.rm = TRUE), 4),
        Equiv_Pass_IUT_FDR     = round(mean(acc_iut_fdr_rep, na.rm = TRUE), 4),
        Consistent_GEA_IUT     = round(mean(cons_iut_rep,    na.rm = TRUE), 4),
        stringsAsFactors       = FALSE
      )
      k_row <- k_row + 1L
    }
  } else {
    for (sc in c("C", "F")) {
      d_hat_rep <- ucb_rep <- width_rep <- cov_rep <- acc_rep <- cons_rep <- true_lin_rep <- numeric(n_rep)
      for (r_i in seq_len(n_rep)) {
        s_val <- as.integer(seed + match(sc, LETTERS) * 1000L + r_i)
        sim <- simulate_scenario_suite(
          scenario = sc, n_clades = as.integer(n_clades), n_per_clade = as.integer(n_per_clade),
          n_snp = max(60L, as.integer(n_snp) * 2L), n_signal = as.integer(n_snp),
          beta_mag = 0.50, seed = s_val
        )
        af <- colMeans(sim$G_dosage[, sim$signal_idx, drop = FALSE]) / 2.0
        sd_g <- sqrt(pmax(1e-8, 2.0 * af * (1.0 - af)))
        p_anc_approx <- pmin(0.95, pmax(0.05, af))
        cl_id <- as.integer(as.factor(sim$fam$FID))
        E1 <- sim$env_df$EnvGrad
        Z_true <- sim$Z_true

        true_del_rep <- numeric(length(sim$signal_idx))
        for (idx_j in seq_along(sim$signal_idx)) {
          j <- sim$signal_idx[idx_j]
          b_lin <- numeric(n_clades)
          for (c_i in seq_len(n_clades)) {
            rows_c <- which(cl_id == c_i)
            lp <- stats::qlogis(p_anc_approx[idx_j]) + sim$true_beta[c_i, j] * E1[rows_c]
            mu_g <- (2.0 * stats::plogis(lp) - 2.0 * af[idx_j]) / sd_g[idx_j]
            qr_z <- qr(cbind(1.0, Z_true[rows_c, , drop = FALSE]))
            e_r <- qr.resid(qr_z, E1[rows_c])
            g_r <- qr.resid(qr_z, mu_g)
            b_lin[c_i] <- sum(e_r * g_r) / max(1e-10, sum(e_r^2))
          }
          true_del_rep[idx_j] <- max(abs(outer(b_lin, b_lin, "-")))
        }

        prep <- idacco_prep(
          G = sim$G_scaled, G_raw = sim$G_dosage, fam = sim$fam, bim = sim$bim,
          env_df = sim$env_df, coord_cols = c("LON", "LAT"), clades = sim$fam$FID,
          use_loco = FALSE, n_pcs = 3L, n_threads = n_threads
        )
        fit <- suppressWarnings(idacco_scan(
          prep = prep, ortho_method = "fwl", delta_equiv = delta_equiv,
          equiv_method = "max_norm_ucb",
          alpha_equiv = alpha_equiv, n_boot_equiv = as.integer(n_boot_equiv),
          seed = s_val, n_threads = n_threads
        ))
        sig_df <- fit$results[sim$signal_idx, , drop = FALSE]
        d_hat_rep[r_i]    <- mean(sig_df$delta_hat, na.rm = TRUE)
        ucb_rep[r_i]      <- mean(sig_df$ucb_delta, na.rm = TRUE)
        width_rep[r_i]    <- mean(sig_df$ucb_delta - sig_df$delta_hat, na.rm = TRUE)
        true_lin_rep[r_i] <- mean(true_del_rep, na.rm = TRUE)
        cov_rep[r_i]      <- mean(sig_df$ucb_delta >= true_del_rep, na.rm = TRUE)
        acc_rep[r_i]      <- mean(sig_df$ucb_delta < delta_equiv, na.rm = TRUE)
        cons_rep[r_i]     <- mean(sig_df$classification == "clade_consistent_GEA", na.rm = TRUE)
      }

      ci_cov <- .rep_mean_ci(cov_rep)
      out_rows[[k_row]] <- data.frame(
        DGP                 = paste0("binomial_logit_", sc),
        True_Delta_Linear   = round(mean(true_lin_rep, na.rm = TRUE), 4),
        N_Rep               = n_rep,
        N_SNP_Per_Rep       = n_snp,
        Mean_Delta_Hat      = round(mean(d_hat_rep, na.rm = TRUE), 4),
        Mean_UCB_Delta      = round(mean(ucb_rep,   na.rm = TRUE), 4),
        Mean_UCB_Width      = round(mean(width_rep, na.rm = TRUE), 4),
        UCB_Coverage        = round(unname(ci_cov["mean"]), 4),
        UCB_Cov_RepCI_lo    = round(unname(ci_cov["lo"]),   4),
        UCB_Cov_RepCI_hi    = round(unname(ci_cov["hi"]),   4),
        Equiv_Accept_Rate   = round(mean(acc_rep,  na.rm = TRUE), 4),
        Consistent_GEA_Rate = round(mean(cons_rep, na.rm = TRUE), 4),
        stringsAsFactors    = FALSE
      )
      k_row <- k_row + 1L
    }
  }

  do.call(rbind, out_rows)
}

#' KRR-DML Regularization Sensitivity and OOF R-squared Distribution Study
#'
#' Evaluates \code{dml_lambda} values on paired simulated nonlinear confounding
#' datasets (Scenario H) by reporting true positive rate (power), false positive
#' rate, empirical FDR, mean per-replicate confusion counts (TP, FP, TN, FN),
#' effective degrees of freedom (\code{DML_Eff_DF}), and full out-of-fold
#' \eqn{R^2_{\mathrm{OOF}}} summary statistics.
#'
#' @param lambdas Numeric vector of ridge penalties to evaluate (default = \code{c(0.1, 1.0, 2.5, 5.0)}).
#' @param n_rep Number of independent simulation replicates (default = 20L).
#' @param n_clades Number of clades (default = 2L).
#' @param n_per_clade Individuals per clade (default = 120L).
#' @param n_snp Total SNPs per replicate (default = 200L).
#' @param n_signal True signal SNPs per replicate (default = 20L).
#' @param seed Base random seed (default = 2026L).
#' @param n_threads OpenMP threads (default = 2L).
#' @return A data frame summarizing power, FPR, empirical FDR, mean TP/FP/TN/FN,
#'   effective DF, and OOF \eqn{R^2} quantiles across \code{lambdas}.
#' @export
validate_dml_lambda <- function(
    lambdas = c(0.1, 1.0, 2.5, 5.0),
    n_rep = 20L,
    n_clades = 4L,
    n_per_clade = 120L,
    n_snp = 200L,
    n_signal = 20L,
    seed = 2026L,
    n_threads = 2L
) {
  rows <- list()
  for (k_i in seq_along(lambdas)) {
    lam <- lambdas[k_i]
    pow_v <- fpr_v <- fdr_v <- effdf_v <- numeric(n_rep)
    tp_v <- fp_v <- tn_v <- fn_v <- numeric(n_rep)
    r2_all <- numeric(0)

    for (r_i in seq_len(n_rep)) {
      s_val <- as.integer(seed + r_i * 97L)
      sim <- simulate_scenario_suite(
        scenario = "H", n_clades = as.integer(n_clades), n_per_clade = as.integer(n_per_clade),
        n_snp = as.integer(n_snp), n_signal = as.integer(n_signal), seed = s_val
      )
      prep <- idacco_prep(
        G = sim$G_scaled, G_raw = sim$G_dosage, fam = sim$fam, bim = sim$bim,
        env_df = sim$env_df, coord_cols = c("LON", "LAT"), clades = sim$fam$FID,
        use_loco = FALSE, n_pcs = 3L, n_threads = n_threads
      )
      fit <- suppressWarnings(idacco_scan(
        prep = prep, ortho_method = "dml_krr", dml_lambda = lam,
        equiv_method = "max_norm_ucb", delta_equiv = 0.35,
        small_sample_dml = TRUE, n_boot_equiv = 100L, seed = s_val, n_threads = n_threads
      ))
      df <- fit$results
      is_sig <- seq_len(nrow(df)) %in% sim$signal_idx
      calls <- !is.na(df$q_assoc) & (df$q_assoc < 0.05)

      tp_v[r_i] <- sum(calls & is_sig)
      fp_v[r_i] <- sum(calls & !is_sig)
      tn_v[r_i] <- sum(!calls & !is_sig)
      fn_v[r_i] <- sum(!calls & is_sig)

      pow_v[r_i] <- mean(calls[is_sig], na.rm = TRUE)
      fpr_v[r_i] <- mean(df$p_re[!is_sig] < 0.05, na.rm = TRUE)
      fdr_v[r_i] <- if (sum(calls) > 0L) sum(calls & !is_sig) / sum(calls) else 0.0
      effdf_v[r_i] <- mean(fit$identifiability$DML_Eff_DF, na.rm = TRUE)

      r2_cols <- grep("^R2_OOF_", colnames(fit$identifiability), value = TRUE)
      if (length(r2_cols) > 0L) {
        r2_all <- c(r2_all, as.numeric(as.matrix(fit$identifiability[, r2_cols, drop = FALSE])))
      }
    }

    r2_all <- r2_all[is.finite(r2_all)]
    rows[[k_i]] <- data.frame(
      dml_lambda     = lam,
      N_Rep          = n_rep,
      Power_FDR05    = round(mean(pow_v, na.rm = TRUE), 4),
      Null_FPR_05    = round(mean(fpr_v, na.rm = TRUE), 4),
      Empirical_FDR  = round(mean(fdr_v, na.rm = TRUE), 4),
      Mean_TP        = round(mean(tp_v), 2),
      Mean_FP        = round(mean(fp_v), 2),
      Mean_TN        = round(mean(tn_v), 2),
      Mean_FN        = round(mean(fn_v), 2),
      Mean_Eff_DF    = round(mean(effdf_v, na.rm = TRUE), 2),
      R2_OOF_Median  = if (length(r2_all) > 0L) round(stats::median(r2_all), 4) else NA_real_,
      R2_OOF_Q10     = if (length(r2_all) > 0L) round(unname(stats::quantile(r2_all, 0.10)), 4) else NA_real_,
      R2_OOF_Q25     = if (length(r2_all) > 0L) round(unname(stats::quantile(r2_all, 0.25)), 4) else NA_real_,
      R2_OOF_Min     = if (length(r2_all) > 0L) round(min(r2_all), 4) else NA_real_,
      R2_OOF_NegRate = if (length(r2_all) > 0L) round(mean(r2_all < 0.0), 4) else NA_real_,
      stringsAsFactors = FALSE
    )
  }
  do.call(rbind, rows)
}
