# Helper: build Stage 3 identifiability diagnostic table from C_idacco_scan output
.build_ident_df <- function(raw_sub, clade_names, clades_int, env_nms, ortho_mode) {
  status_labels <- c("not_estimable", "weakly_identifiable", "estimable")[raw_sub$clade_status + 1L]
  excl_labels <- c(
    "none", "insufficient_sample_size", "too_few_clusters",
    "dml_failed", "fwl_rank_exhausted", "not_identifiable"
  )[raw_sub$excl_reason + 1L]
  resamp_labels <- c(
    "none", "individual_residual_permutation", "cluster_block_permutation",
    "cluster_wild_bootstrap", "individual_multiplier_bootstrap",
    "cluster_multiplier_bootstrap", "skipped_too_few_clusters"
  )[raw_sub$resamp_method + 1L]
  cov_labels <- c("none", "CR1_cluster", "HC1_FWL", "IF_DML", "HC_fallback_low_clusters", "CR3_cluster", "HC3_FWL", "HC3_fallback_low_clusters")[raw_sub$cov_type + 1L]

  ov_prefix <- if (ortho_mode == 0L) "Overlap_" else "CF_ResVarRatio_"
  ov_mat <- raw_sub$overlap_mat; colnames(ov_mat) <- paste0(ov_prefix, env_nms)
  r2_mat <- raw_sub$r2_oof_mat;  colnames(r2_mat) <- paste0("R2_OOF_", env_nms)
  rv_mat <- raw_sub$resvar_mat;  colnames(rv_mat) <- paste0("ResVar_", env_nms)

  cbind(
    data.frame(
      Clade            = clade_names,
      N                = as.integer(tabulate(clades_int, nbins = length(clade_names))),
      DOF              = raw_sub$dof_clade,
      Status           = status_labels,
      Exclusion_Reason = excl_labels,
      Resamp_Method    = resamp_labels,
      Cov_Type         = cov_labels,
      N_Clusters       = raw_sub$n_clusters,
      DML_Success = raw_sub$dml_success,
      DML_Folds   = raw_sub$dml_folds,
      DML_Eff_DF  = round(raw_sub$dml_eff_df, 2),
      Eff_Rank    = raw_sub$eff_rank,
      Lambda_Min  = round(raw_sub$lam_min, 5),
      Lambda_Max  = round(raw_sub$lam_max, 5),
      Cond_Num    = round(raw_sub$cond_num, 2),
      stringsAsFactors = FALSE
    ),
    as.data.frame(round(ov_mat, 4)),
    as.data.frame(round(r2_mat, 4)),
    as.data.frame(round(rv_mat, 4))
  )
}

# Helper: standard-error inflation implied by the retained environmental variance, 1 / sqrt(overlap)
.add_se_inflation <- function(ident_df) {
  ov_cols <- grep("^Overlap_", colnames(ident_df), value = TRUE)
  for (oc in ov_cols) {
    v <- ident_df[[oc]]
    ident_df[[sub("^Overlap_", "SE_Inflation_", oc)]] <- ifelse(is.finite(v) & v > 0, round(1 / sqrt(v), 3), NA_real_)
  }
  ident_df
}

# Helper: summarize identifiability across chromosomes for LOCO scans
.summarize_ident_by_chr <- function(ident_by_chr) {
  ch_names <- names(ident_by_chr)
  ref <- ident_by_chr[[1L]]
  C <- nrow(ref)
  status_rank <- c(not_estimable = 0L, weakly_identifiable = 1L, estimable = 2L)
  status_names <- c("not_estimable", "weakly_identifiable", "estimable")

  out <- ref
  for (c_i in seq_len(C)) {
    st_vals <- vapply(ident_by_chr, function(df) status_rank[df$Status[c_i]], integer(1))
    worst_idx <- which.min(st_vals)
    out$Status[c_i]           <- status_names[min(st_vals) + 1L]
    out$Exclusion_Reason[c_i] <- ident_by_chr[[worst_idx]]$Exclusion_Reason[c_i]
    out$Lambda_Min[c_i]       <- min(vapply(ident_by_chr, function(df) df$Lambda_Min[c_i], numeric(1)), na.rm = TRUE)
    out$Lambda_Max[c_i]       <- max(vapply(ident_by_chr, function(df) df$Lambda_Max[c_i], numeric(1)), na.rm = TRUE)
    out$Cond_Num[c_i]         <- max(vapply(ident_by_chr, function(df) df$Cond_Num[c_i], numeric(1)), na.rm = TRUE)
    out$Eff_Rank[c_i]         <- min(vapply(ident_by_chr, function(df) df$Eff_Rank[c_i], integer(1)), na.rm = TRUE)
    if (all(is.na(vapply(ident_by_chr, function(df) df$DML_Success[c_i], logical(1))))) {
      out$DML_Success[c_i] <- NA
    } else {
      out$DML_Success[c_i] <- all(vapply(ident_by_chr, function(df) isTRUE(df$DML_Success[c_i]), logical(1)))
    }
    ov_cols <- grep("^(Overlap_|CF_ResVarRatio_|R2_OOF_|ResVar_)", colnames(ref), value = TRUE)
    for (oc in ov_cols) {
      vals <- vapply(ident_by_chr, function(df) df[[oc]][c_i], numeric(1))
      out[[oc]][c_i] <- if (all(is.na(vals))) NA_real_ else min(vals, na.rm = TRUE)
    }
  }
  attr(out, "loco_summary") <- "worst_case_across_chromosomes"
  out
}

.run_idacco_core <- function(
    G, E, K_global, K_loco_list, bim, clades_int, n_clades, cluster_int,
    ortho_mode, n_folds, dml_lambda, small_sample_dml, min_clusters, strict_clusters,
    include_weak, min_overlap, min_eig, max_cond,
    delta_equiv, alpha_equiv, n_boot_equiv, resample_mode, n_resamp, n_re_boot, seed, n_threads,
    small_sample_t = FALSE, cov_mode = 0L, clade_ref_mode = 1L
) {
  q <- ncol(E); p <- ncol(G)

  if (is.null(K_loco_list) || is.null(bim) || length(unique(as.character(bim$CHR))) < 2L) {
    res <- .Call(
      "C_idacco_scan",
      G, E, K_global, clades_int, as.integer(n_clades), cluster_int,
      as.integer(ortho_mode), as.integer(n_folds), as.double(dml_lambda),
      as.logical(small_sample_dml), as.integer(min_clusters), as.logical(strict_clusters),
      as.logical(include_weak), as.double(min_overlap), as.double(min_eig), as.double(max_cond),
      as.double(delta_equiv), as.double(alpha_equiv), as.integer(n_boot_equiv),
      as.integer(resample_mode), as.integer(n_resamp), as.integer(n_re_boot), as.integer(seed), as.integer(n_threads),
      as.logical(small_sample_t), as.integer(cov_mode), as.integer(clade_ref_mode)
    )
    res$c_est_vec <- rep(as.integer(res$n_estimable_clades), p)
    res$ident_raw_by_chr <- NULL
    res$est_clade_ids_by_chr <- NULL
    return(res)
  }

  chrs <- as.character(bim$CHR)
  uniq_chrs <- unique(chrs)

  beta_fe <- matrix(NA_real_, nrow = q, ncol = p)
  beta_re <- matrix(NA_real_, nrow = q, ncol = p)
  se_re   <- matrix(NA_real_, nrow = q, ncol = p)
  w_fe <- q_het <- mv_i2 <- tau2 <- w_re <- max_clade_w <- min_clade_p_raw <- rep(NA_real_, p)
  delta_hat <- ucb_delta <- p_equiv <- p_equiv_iut <- p_global_emp <- p_re_param_boot <- rep(NA_real_, p)
  c_est_vec <- integer(p)
  clade_betas_full <- lapply(seq_len(n_clades), function(.) matrix(NA_real_, nrow = q, ncol = p))
  last_ident <- NULL
  ident_raw_by_chr <- vector("list", length(uniq_chrs))
  names(ident_raw_by_chr) <- uniq_chrs
  est_clade_ids_by_chr <- vector("list", length(uniq_chrs))
  names(est_clade_ids_by_chr) <- uniq_chrs
  min_c_est <- n_clades

  for (ch in uniq_chrs) {
    idx <- which(chrs == ch)
    K_ch <- K_loco_list[[ch]]
    if (!is.null(K_global)) K_ch <- if (!is.null(K_ch)) cbind(K_ch, K_global) else K_global
    if (!is.null(K_ch)) storage.mode(K_ch) <- "double"

    sub_res <- .Call(
      "C_idacco_scan",
      G[, idx, drop = FALSE], E, K_ch, clades_int, as.integer(n_clades), cluster_int,
      as.integer(ortho_mode), as.integer(n_folds), as.double(dml_lambda),
      as.logical(small_sample_dml), as.integer(min_clusters), as.logical(strict_clusters),
      as.logical(include_weak), as.double(min_overlap), as.double(min_eig), as.double(max_cond),
      as.double(delta_equiv), as.double(alpha_equiv), as.integer(n_boot_equiv),
      as.integer(resample_mode), as.integer(n_resamp), as.integer(n_re_boot), as.integer(seed), as.integer(n_threads),
      as.logical(small_sample_t), as.integer(cov_mode), as.integer(clade_ref_mode)
    )

    beta_fe[, idx]   <- sub_res$beta_fe
    beta_re[, idx]   <- sub_res$beta_re
    se_re[, idx]     <- sub_res$se_re
    w_fe[idx]        <- sub_res$w_fe
    q_het[idx]       <- sub_res$q_het
    mv_i2[idx]       <- sub_res$mv_i2
    tau2[idx]        <- sub_res$tau2
    w_re[idx]        <- sub_res$w_re
    max_clade_w[idx]     <- sub_res$max_clade_w
    min_clade_p_raw[idx] <- sub_res$min_clade_p_raw
    delta_hat[idx]   <- sub_res$delta_hat
    ucb_delta[idx]   <- sub_res$ucb_delta
    p_equiv[idx]     <- sub_res$p_equiv
    p_equiv_iut[idx] <- sub_res$p_equiv_iut
    p_global_emp[idx] <- sub_res$p_global_emp
    p_re_param_boot[idx]    <- sub_res$p_re_param_boot
    c_est_vec[idx]   <- as.integer(sub_res$n_estimable_clades)
    min_c_est        <- min(min_c_est, sub_res$n_estimable_clades)

    ident_raw_by_chr[[ch]] <- sub_res[c(
      "overlap_mat", "r2_oof_mat", "resvar_mat", "lam_min", "lam_max",
      "cond_num", "eff_rank", "clade_status", "dof_clade", "dml_success",
      "dml_folds", "dml_eff_df", "cov_type", "n_clusters",
      "n_estimable_clades", "est_clade_ids", "excl_reason", "resamp_method"
    )]
    est_clade_ids_by_chr[[ch]] <- sub_res$est_clade_ids

    for (c_i in seq_len(n_clades)) {
      if (!is.null(sub_res$clade_betas[[c_i]])) {
        clade_betas_full[[c_i]][, idx] <- sub_res$clade_betas[[c_i]]
      }
    }
    if (is.null(last_ident)) last_ident <- sub_res
  }

  common_est_ids <- Reduce(intersect, est_clade_ids_by_chr)

  last_ident$beta_fe              <- beta_fe
  last_ident$beta_re              <- beta_re
  last_ident$se_re                <- se_re
  last_ident$w_fe                 <- w_fe
  last_ident$q_het                <- q_het
  last_ident$mv_i2                <- mv_i2
  last_ident$tau2                 <- tau2
  last_ident$w_re                 <- w_re
  last_ident$max_clade_w          <- max_clade_w
  last_ident$min_clade_p_raw      <- min_clade_p_raw
  last_ident$delta_hat            <- delta_hat
  last_ident$ucb_delta            <- ucb_delta
  last_ident$p_equiv              <- p_equiv
  last_ident$p_equiv_iut          <- p_equiv_iut
  last_ident$p_global_emp         <- p_global_emp
  last_ident$p_re_param_boot             <- p_re_param_boot
  last_ident$n_estimable_clades          <- length(common_est_ids)
  last_ident$min_estimable_clades_per_chr <- min_c_est
  last_ident$c_est_vec            <- c_est_vec
  last_ident$est_clade_ids        <- common_est_ids
  last_ident$est_clade_ids_by_chr <- est_clade_ids_by_chr
  last_ident$ident_raw_by_chr     <- ident_raw_by_chr
  last_ident$clade_betas          <- clade_betas_full
  last_ident
}

#' Stages 2-5: Identifiability-Aware Clade-Conditional Orthogonal GEA Scan (idacco)
#'
#' @export
idacco_scan <- function(
    prep = NULL,
    G = NULL,
    E = NULL,
    clades = NULL,
    demo_pcs = NULL,
    spatial_dbmem = NULL,
    kinship_pcs = NULL,
    tech_covs = NULL,
    cluster_id = NULL,
    use_loco = TRUE,
    ortho_method = c("fwl", "dml_krr"),
    n_folds = 5L,
    dml_lambda = 2.5,
    small_sample_dml = FALSE,
    min_clusters = 5L,
    strict_clusters = FALSE,
    include_weak_clades = TRUE,
    min_overlap = 0.05,
    min_eig = 0.02,
    max_cond = 1e4,
    delta_equiv = 0.45,
    alpha_equiv = 0.05,
    n_boot_equiv = 500L,
    equiv_method = c("pairwise_iut", "max_norm_ucb"),
    resampling = c("none", "auto", "freedman_lane", "multiplier"),
    n_resamp = 0L,
    n_re_boot = 0L,
    use_parametric_re_boot_for_class = FALSE,
    local_cal = FALSE,
    window_snps = 60L,
    fdr_method = c("BH", "BY"),
    fdr_thresh = 0.05,
    seed = 2026L,
    n_threads = 2L,
    small_sample_t = FALSE,
    het_method = c("chisq", "gc", "f"),
    t_df = c("clade", "cluster"),
    cov_method = c("hc1_cr1", "hc3_cr3"),
    clade_ref = c("f", "chisq")
) {
  het_method <- match.arg(het_method)
  t_df <- match.arg(t_df)
  cov_method <- match.arg(cov_method)
  clade_ref <- match.arg(clade_ref)
  cov_mode <- if (cov_method == "hc3_cr3") 1L else 0L
  clade_ref_mode <- if (clade_ref == "f") 1L else 0L
  ortho_method <- match.arg(ortho_method)
  resampling   <- match.arg(resampling)
  fdr_method   <- match.arg(fdr_method)
  equiv_method <- match.arg(equiv_method)
  ortho_mode <- if (ortho_method == "dml_krr") 1L else 0L

  if (!is.numeric(dml_lambda) || length(dml_lambda) != 1L || !is.finite(dml_lambda) || dml_lambda <= 0) {
    stop("dml_lambda must be a positive finite scalar.")
  }
  if (!is.numeric(delta_equiv) || length(delta_equiv) != 1L || !is.finite(delta_equiv) || delta_equiv <= 0) {
    stop("delta_equiv must be a positive finite scalar.")
  }
  if (!is.numeric(alpha_equiv) || length(alpha_equiv) != 1L || !is.finite(alpha_equiv) || alpha_equiv <= 0 || alpha_equiv >= 1) {
    stop("alpha_equiv must be in (0, 1).")
  }
  if (!is.numeric(fdr_thresh) || length(fdr_thresh) != 1L || !is.finite(fdr_thresh) || fdr_thresh <= 0 || fdr_thresh >= 1) {
    stop("fdr_thresh must be in (0, 1).")
  }
  if (!is.numeric(n_resamp) || length(n_resamp) != 1L || is.na(n_resamp) || n_resamp < 0) {
    stop("n_resamp cannot be negative.")
  }
  if (!is.numeric(n_re_boot) || length(n_re_boot) != 1L || is.na(n_re_boot) || n_re_boot < 0) {
    stop("n_re_boot cannot be negative.")
  }
  if (!is.numeric(n_boot_equiv) || length(n_boot_equiv) != 1L || is.na(n_boot_equiv) || n_boot_equiv < 0) {
    stop("n_boot_equiv cannot be negative.")
  }
  n_resamp <- as.integer(n_resamp)
  n_re_boot <- as.integer(n_re_boot)
  n_boot_equiv <- as.integer(n_boot_equiv)

  if (resampling == "auto") {
    resample_mode <- if (n_resamp > 0L) (if (ortho_mode == 0L) 1L else 2L) else 0L
  } else if (resampling == "freedman_lane") {
    if (ortho_mode == 1L) stop("Freedman-Lane is only valid in SVD-FWL mode; use resampling = 'multiplier' or 'auto' for KRR-DML.")
    resample_mode <- if (n_resamp > 0L) 1L else 0L
  } else if (resampling == "multiplier") {
    resample_mode <- if (n_resamp > 0L) 2L else 0L
  } else {
    resample_mode <- 0L
  }

  bim <- NULL; loco_pcs <- NULL; env_scale <- NULL
  if (!is.null(prep)) {
    if (missing(G))             G             <- prep$G
    if (missing(E))             E             <- prep$E
    if (missing(clades))        clades        <- prep$clades
    env_scale <- prep$env_scale
    if (missing(demo_pcs))      demo_pcs      <- prep$demo_pcs
    if (missing(spatial_dbmem)) spatial_dbmem <- prep$spatial_dbmem
    if (missing(kinship_pcs))   kinship_pcs   <- prep$kinship_pcs
    if (missing(tech_covs))     tech_covs     <- prep$tech_covs
    if (missing(cluster_id))    cluster_id    <- prep$cluster_id
    if (isTRUE(use_loco))       loco_pcs      <- prep$loco_pcs
    bim <- prep$bim
  }

  if (is.null(G) || is.null(E) || is.null(clades)) stop("'G', 'E', and 'clades' are required.")
  if (anyNA(clades)) stop("'clades' vector cannot contain NA values.")
  if (!is.null(cluster_id) && anyNA(cluster_id)) stop("'cluster_id' vector cannot contain NA values.")

  G <- as.matrix(G); E <- as.matrix(E)
  storage.mode(G) <- "double"; storage.mode(E) <- "double"
  if (any(!is.finite(G)) || any(!is.finite(E))) stop("G or E contains NaN, Inf, or NA values.")

  e_sds <- apply(E, 2L, stats::sd)
  if (any(is.na(e_sds) | e_sds < 1e-10)) stop("E contains zero-variance environmental variables.")
  if (any(abs(e_sds - 1.0) > 1e-4) || any(abs(colMeans(E)) > 1e-4)) {
    env_scale <- e_sds
    E <- scale(E)
    storage.mode(E) <- "double"
  }

  n <- nrow(G); p <- ncol(G); q <- ncol(E)
  cl_fac <- as.factor(clades)
  clades_int <- as.integer(cl_fac)
  clade_names <- levels(cl_fac)
  n_clades <- length(clade_names)
  if (n_clades < 2L) stop("At least 2 genetic clades/breeds are required.")

  cluster_int <- if (!is.null(cluster_id)) as.integer(as.factor(cluster_id)) else NULL

  loco_active <- !is.null(loco_pcs) && !is.null(bim) && length(unique(as.character(bim$CHR))) >= 2L
  if (!is.null(loco_pcs) && !loco_active) {
    warning("LOCO cannot be used with a single chromosome or missing BIM; falling back to global demo_pcs.")
    loco_pcs <- NULL
  }
  non_loco_list <- Filter(Negate(is.null), list(spatial_dbmem, kinship_pcs, tech_covs))
  if (!loco_active) {
    K_gl <- Filter(Negate(is.null), c(list(demo_pcs), non_loco_list))
    K_global <- if (length(K_gl) > 0L) { m <- do.call(cbind, K_gl); storage.mode(m) <- "double"; m } else NULL
  } else {
    K_global <- if (length(non_loco_list) > 0L) { m <- do.call(cbind, non_loco_list); storage.mode(m) <- "double"; m } else NULL
  }

  if (ortho_mode == 1L && is.null(K_global) && is.null(loco_pcs)) {
    stop("KRR-DML mode (ortho_method = 'dml_krr') requires at least one demographic/nuisance covariate matrix.")
  }

  raw_res <- .run_idacco_core(
    G = G, E = E, K_global = K_global, K_loco_list = loco_pcs, bim = bim,
    clades_int = clades_int, n_clades = n_clades, cluster_int = cluster_int,
    ortho_mode = ortho_mode, n_folds = n_folds, dml_lambda = dml_lambda,
    small_sample_dml = small_sample_dml, min_clusters = min_clusters,
    strict_clusters = strict_clusters, include_weak = include_weak_clades,
    min_overlap = min_overlap, min_eig = min_eig, max_cond = max_cond,
    delta_equiv = delta_equiv, alpha_equiv = alpha_equiv, n_boot_equiv = n_boot_equiv,
    resample_mode = resample_mode, n_resamp = n_resamp, n_re_boot = n_re_boot, seed = seed, n_threads = n_threads,
    small_sample_t = isTRUE(small_sample_t), cov_mode = cov_mode, clade_ref_mode = clade_ref_mode
  )

  env_nms <- if (!is.null(colnames(E))) colnames(E) else paste0("ENV", seq_len(q))
  identifiability_by_chr <- NULL
  if (!is.null(raw_res$ident_raw_by_chr)) {
    identifiability_by_chr <- lapply(raw_res$ident_raw_by_chr, function(sub_id) {
      .build_ident_df(sub_id, clade_names, clades_int, env_nms, ortho_mode)
    })
    ident_df <- .summarize_ident_by_chr(identifiability_by_chr)
  } else {
    ident_df <- .build_ident_df(raw_res, clade_names, clades_int, env_nms, ortho_mode)
  }
  ident_df <- .add_se_inflation(ident_df)

  if (any(ident_df$Cov_Type %in% c("HC_fallback_low_clusters", "HC3_fallback_low_clusters"))) {
    bad_c <- clade_names[ident_df$Cov_Type %in% c("HC_fallback_low_clusters", "HC3_fallback_low_clusters")]
    warning("Fell back from CR1 to HC covariance due to insufficient clusters in clades: ",
            paste(bad_c, collapse = ", "))
  }
  if (ortho_mode == 1L && any(raw_res$dml_success == FALSE, na.rm = TRUE)) {
    bad_d <- clade_names[which(raw_res$dml_success == FALSE)]
    warning("KRR-DML failed; marked the following clades as 'not_estimable': ",
            paste(bad_d, collapse = ", "))
  }
  if (ortho_mode == 1L && any(raw_res$r2_oof_mat < 0.0, na.rm = TRUE)) {
    warning("Cross-fitted KRR-DML yielded R2_OOF < 0 (Overlap_OOF > 1.0); nuisance predictive performance may be insufficient.")
  }
  if (!is.null(cluster_int) && resample_mode > 0L && n_resamp > 0L) {
    est_nc <- ident_df$N_Clusters[ident_df$Status != "not_estimable"]
    if (any(est_nc < 2L, na.rm = TRUE)) {
      warning("At least one estimable clade has < 2 clusters; cluster resampling (p_global_emp) was left as NA rather than falling back to individual resampling.")
    } else if (any(est_nc < max(min_clusters, q + 2L), na.rm = TRUE)) {
      warning("Low cluster count in some clades; cluster-level resampling was still used, but results should be interpreted as exploratory.")
    }
  }

  snp_names <- if (!is.null(bim)) bim$SNP else if (!is.null(colnames(G))) colnames(G) else sprintf("SNP%05d", seq_len(p))
  chr_vec   <- if (!is.null(bim)) bim$CHR else rep(1L, p)
  bp_vec    <- if (!is.null(bim)) bim$BP  else seq_len(p) * 10000L

  c_est_vec <- raw_res$c_est_vec
  C_est <- raw_res$n_estimable_clades
  estimable_snp <- c_est_vec >= 2L

  if (!any(estimable_snp)) {
    warning("Fewer than 2 estimable clades found; all SNPs marked as 'not_estimable'.")
    res_df <- data.frame(
      SNP = snp_names, CHR = chr_vec, BP = bp_vec, n_clades_est = c_est_vec,
      w_fe = NA_real_, p_fe = NA_real_, q_fe = NA_real_,
      q_het = NA_real_, p_het = NA_real_, q_het_fdr = NA_real_, mv_i2 = NA_real_, tau2 = NA_real_,
      w_re = NA_real_, p_re = NA_real_, q_re = NA_real_,
      local_lambda = NA_real_, p_re_cal = NA_real_, q_re_cal = NA_real_,
      p_global_emp = NA_real_, q_global_emp = NA_real_,
      p_re_param_boot = NA_real_, q_re_param_boot = NA_real_,
      min_clade_p = NA_real_, min_clade_q = NA_real_,
      delta_hat = NA_real_, ucb_delta = NA_real_,
      p_equiv = NA_real_, p_equiv_maxnorm = NA_real_, p_equiv_iut = NA_real_,
      q_assoc = NA_real_, q_equiv = NA_real_, q_equiv_maxnorm = NA_real_, q_equiv_iut = NA_real_,
      p_joint = NA_real_, q_joint = NA_real_,
      equiv_method = rep(equiv_method, p), equiv_pass = rep(FALSE, p),
      classification = rep("not_estimable", p),
      stringsAsFactors = FALSE
    )
    return(structure(list(
      results = res_df, identifiability = ident_df, identifiability_by_chr = identifiability_by_chr,
      n_estimable_clades = C_est, est_clade_ids = raw_res$est_clade_ids,
      beta_fe = t(raw_res$beta_fe), beta_re = t(raw_res$beta_re), se_re = t(raw_res$se_re),
      clade_betas = raw_res$clade_betas, env_scale = env_scale,
      ortho_method = ortho_method, resampling_used = resampling, fdr_method = fdr_method,
      delta_equiv = delta_equiv, global_lambda = NA_real_
    ), class = "idacco_res"))
  }

  w_fe  <- raw_res$w_fe
  w_re  <- raw_res$w_re
  q_het <- raw_res$q_het
  df_het_vec <- ifelse(estimable_snp, (c_est_vec - 1L) * q, NA_real_)
  chi_med <- stats::qchisq(0.5, df = q)
  global_lambda <- max(1.0, stats::median(w_re, na.rm = TRUE) / chi_med)

  p_fe_chisq <- stats::pchisq(w_fe, df = q, lower.tail = FALSE)
  p_fe  <- ifelse(estimable_snp, p_fe_chisq, NA_real_)
  q_fe  <- stats::p.adjust(p_fe, method = fdr_method)
  # Wald reference: chi-square(q) by default; with small_sample_t the (HK-scaled) statistic is referred to
  # F(q, C_est - 1), i.e. the Hartung-Knapp t reference when q = 1.
  # t_df = "cluster" (opt-in) replaces the clade-count denominator df (C_est - 1) by a pooled cluster df,
  # sum over estimable clades of (G_c - 1) for clades that use the cluster sandwich (equal-weight Welch-Satterthwaite
  # approximation; clades without enough clusters contribute 0, which is conservative).
  nu_cluster <- NA_real_
  if (isTRUE(small_sample_t) && t_df == "cluster" && !is.null(raw_res$n_clusters)) {
    ncl_all <- as.numeric(raw_res$n_clusters)
    ids <- raw_res$est_clade_ids
    ncl_est <- if (!is.null(ids) && length(ids) && all(ids <= length(ncl_all))) ncl_all[ids] else ncl_all
    ok_cl <- is.finite(ncl_est) & ncl_est >= max(min_clusters, q + 2L)
    if (any(ok_cl)) nu_cluster <- sum(ncl_est[ok_cl] - 1)
  }
  .p_wald <- function(w, nu) {
    if (isTRUE(small_sample_t) && is.finite(nu_cluster)) nu <- rep(nu_cluster, length(w))
    if (isTRUE(small_sample_t)) stats::pf(w / q, df1 = q, df2 = pmax(1, nu), lower.tail = FALSE)
    else stats::pchisq(w, df = q, lower.tail = FALSE)
  }
  p_re  <- ifelse(estimable_snp, .p_wald(w_re, c_est_vec - 1L), NA_real_)
  if (isTRUE(small_sample_t) && t_df == "cluster" && is.finite(nu_cluster)) {
    p_fe <- ifelse(estimable_snp, stats::pf(w_fe / q, df1 = q, df2 = max(1, nu_cluster), lower.tail = FALSE), NA_real_)
    q_fe <- stats::p.adjust(p_fe, method = fdr_method)
  }
  q_re  <- stats::p.adjust(p_re, method = fdr_method)
  # Heterogeneity reference. "chisq" (default, unchanged); "gc": genomic-control rescaling by the median
  # inflation of Q_het (assumes most loci are homogeneous); "f": Q/df referred to F(df, nu) with
  # nu = min(clusters - 1) over clades with enough clusters (crude small-cluster reference).
  het_lambda <- 1
  if (het_method == "gc") {
    ok_h <- estimable_snp & is.finite(q_het)
    het_lambda <- max(1, stats::median(q_het[ok_h]) / stats::median(stats::qchisq(0.5, df = df_het_vec[ok_h])))
    p_het <- ifelse(estimable_snp, stats::pchisq(q_het / het_lambda, df = df_het_vec, lower.tail = FALSE), NA_real_)
  } else if (het_method == "f") {
    ncl_h <- raw_res$n_clusters
    nu_h <- Inf
    if (!is.null(ncl_h)) {
      ok_c <- ncl_h >= max(min_clusters, q + 2L)
      if (any(ok_c)) nu_h <- min(ncl_h[ok_c]) - 1
    }
    p_het <- if (is.finite(nu_h)) {
      ifelse(estimable_snp, stats::pf(q_het / df_het_vec, df1 = df_het_vec, df2 = max(1, nu_h), lower.tail = FALSE), NA_real_)
    } else {
      ifelse(estimable_snp, stats::pchisq(q_het, df = df_het_vec, lower.tail = FALSE), NA_real_)
    }
  } else {
    p_het <- ifelse(estimable_snp, stats::pchisq(q_het, df = df_het_vec, lower.tail = FALSE), NA_real_)
  }
  q_het_fdr <- stats::p.adjust(p_het, method = fdr_method)

  local_lambda <- rep(global_lambda, p)
  if (isTRUE(local_cal)) {
    hw <- max(5L, as.integer(window_snps %/% 2L))
    for (ch in unique(chr_vec)) {
      idx_ch <- which(chr_vec == ch)
      n_ch <- length(idx_ch)
      if (n_ch == 0L) next
      ord_bp <- order(bp_vec[idx_ch])
      idx_ord <- idx_ch[ord_bp]
      vals_ch <- w_re[idx_ord]
      for (pos in seq_len(n_ch)) {
        lo <- max(1L, pos - hw); hi <- min(n_ch, pos + hw)
        local_lambda[idx_ord[pos]] <- max(1.0, stats::median(vals_ch[lo:hi], na.rm = TRUE) / chi_med)
      }
    }
    p_re_cal <- ifelse(estimable_snp, { .p_wald(w_re / local_lambda, c_est_vec - 1L) }, NA_real_)
    q_re_cal <- stats::p.adjust(p_re_cal, method = fdr_method)
  } else {
    p_re_cal <- rep(NA_real_, p)
    q_re_cal <- rep(NA_real_, p)
  }

  p_global_emp <- raw_res$p_global_emp
  q_global_emp <- if (resample_mode > 0L && n_resamp > 0L) stats::p.adjust(p_global_emp, method = fdr_method) else rep(NA_real_, p)

  p_re_param_boot <- raw_res$p_re_param_boot
  q_re_param_boot <- if (n_re_boot > 0L) stats::p.adjust(p_re_param_boot, method = fdr_method) else rep(NA_real_, p)

  # Per-clade calibrated F(q, nu_c) (default clade_ref = "f") or asymptotic chi-square ("chisq")
  min_clade_p <- ifelse(
    estimable_snp,
    pmin(1.0, c_est_vec * raw_res$min_clade_p_raw),
    NA_real_
  )
  min_clade_q <- stats::p.adjust(min_clade_p, method = fdr_method)

  p_assoc <- if (isTRUE(use_parametric_re_boot_for_class) && n_re_boot > 0L) {
    p_re_param_boot
  } else if (isTRUE(local_cal)) {
    p_re_cal
  } else {
    p_re
  }
  p_equiv_maxnorm <- raw_res$p_equiv
  p_equiv_iut     <- raw_res$p_equiv_iut
  p_equiv         <- if (equiv_method == "pairwise_iut") p_equiv_iut else p_equiv_maxnorm

  q_assoc         <- stats::p.adjust(p_assoc, method = fdr_method)
  q_equiv_maxnorm <- stats::p.adjust(p_equiv_maxnorm, method = fdr_method)
  q_equiv_iut     <- stats::p.adjust(p_equiv_iut, method = fdr_method)
  q_equiv         <- if (equiv_method == "pairwise_iut") q_equiv_iut else q_equiv_maxnorm

  p_joint <- ifelse(is.na(p_assoc) | is.na(p_equiv), NA_real_, pmax(p_assoc, p_equiv))
  q_joint <- stats::p.adjust(p_joint, method = fdr_method)

  assoc_sig <- estimable_snp & !is.na(q_assoc) & (q_assoc < fdr_thresh)
  if (equiv_method == "pairwise_iut") {
    # Separate association (q_assoc) and pairwise IUT equivalence (q_equiv_iut) decisions
    equiv_pass <- estimable_snp & !is.na(q_equiv_iut) & (q_equiv_iut < fdr_thresh)
  } else {
    # Legacy Simultaneous Max-Norm UCB + Joint IUT FDR decision
    equiv_pass <- estimable_snp & !is.na(q_joint) & (q_joint < fdr_thresh) &
                  !is.na(raw_res$ucb_delta) & (raw_res$ucb_delta < delta_equiv)
  }
  het_sig   <- estimable_snp & !is.na(q_het_fdr) & (q_het_fdr < fdr_thresh)
  clade_sig <- estimable_snp & !is.na(min_clade_q) & (min_clade_q < fdr_thresh)

  classification <- rep("insufficient_evidence", p)
  classification[!estimable_snp]                                                   <- "not_estimable"
  classification[!assoc_sig & clade_sig]                                           <- "single_clade_signal_candidate"
  # Paper definition: heterogeneity (q_het_fdr < thr) -> heterogeneous_GEA regardless of equiv_pass;
  # consistent requires equivalence AND no significant heterogeneity; otherwise unresolved.
  classification[assoc_sig & !het_sig & !equiv_pass]                               <- "association_equivalence_unresolved"
  classification[assoc_sig & !het_sig & equiv_pass]                                <- "clade_consistent_GEA"
  classification[assoc_sig & het_sig]                                              <- "heterogeneous_GEA"

  beta_fe_m <- t(raw_res$beta_fe); colnames(beta_fe_m) <- env_nms
  beta_re_m <- t(raw_res$beta_re); colnames(beta_re_m) <- env_nms
  se_re_m   <- t(raw_res$se_re);   colnames(se_re_m)   <- env_nms

  res_df <- data.frame(
    SNP = snp_names, CHR = chr_vec, BP = bp_vec, n_clades_est = c_est_vec,
    w_fe = w_fe, p_fe = p_fe, q_fe = q_fe,
    q_het = q_het, p_het = p_het, q_het_fdr = q_het_fdr, het_lambda = het_lambda,
    mv_i2 = raw_res$mv_i2, tau2 = raw_res$tau2,
    w_re = w_re, p_re = p_re, q_re = q_re,
    local_lambda = local_lambda, p_re_cal = p_re_cal, q_re_cal = q_re_cal,
    p_global_emp = p_global_emp, q_global_emp = q_global_emp,
    p_re_param_boot = p_re_param_boot, q_re_param_boot = q_re_param_boot,
    min_clade_p = min_clade_p, min_clade_q = min_clade_q,
    delta_hat = raw_res$delta_hat, ucb_delta = raw_res$ucb_delta,
    p_equiv = p_equiv, p_equiv_maxnorm = p_equiv_maxnorm, p_equiv_iut = p_equiv_iut,
    q_assoc = q_assoc, q_equiv = q_equiv, q_equiv_maxnorm = q_equiv_maxnorm, q_equiv_iut = q_equiv_iut,
    p_joint = p_joint, q_joint = q_joint,
    equiv_method = rep(equiv_method, p), equiv_pass = equiv_pass,
    classification = classification,
    stringsAsFactors = FALSE
  )

  resamp_name <- c("none", "freedman_lane", "multiplier_bootstrap")[resample_mode + 1L]
  structure(
    list(
      results = res_df,
      identifiability = ident_df,
      identifiability_by_chr = identifiability_by_chr,
      n_estimable_clades = C_est,
      min_estimable_clades_per_chr = if (!is.null(raw_res$min_estimable_clades_per_chr)) raw_res$min_estimable_clades_per_chr else C_est,
      est_clade_ids = raw_res$est_clade_ids,
      est_clade_ids_by_chr = raw_res$est_clade_ids_by_chr,
      beta_fe = beta_fe_m,
      beta_re = beta_re_m,
      se_re = se_re_m,
      clade_betas = raw_res$clade_betas,
      env_scale = env_scale,
      ortho_method = ortho_method,
      resampling_used = resamp_name,
      fdr_method = fdr_method,
      delta_equiv = delta_equiv,
      equiv_method = equiv_method,
      global_lambda = global_lambda
    ),
    class = "idacco_res"
  )
}

#' Stage 6A: Clade-Level (R_jc) and Meta-Level (R_j) Demographic Model Sensitivity
#'
#' @export
idacco_sensitivity <- function(
    prep,
    models = c("pca_fwl", "pca_dbmem_fwl", "pca_dbmem_kin_fwl", "pca_dbmem_dml"),
    dml_lambda = 2.5,
    rel_r_thresh = 0.35,
    n_threads = 2L
) {
  p <- ncol(prep$G)
  q <- ncol(prep$E)
  cl_levels <- levels(as.factor(prep$clades))
  C <- length(cl_levels)
  fits <- list()

  if ("pca_fwl" %in% models) {
    prep_pca <- prep
    prep_pca$spatial_dbmem <- NULL
    prep_pca$kinship_pcs <- NULL
    fits$pca_fwl <- idacco_scan(prep = prep_pca, spatial_dbmem = NULL, kinship_pcs = NULL,
                                ortho_method = "fwl", n_boot_equiv = 50L, n_threads = n_threads)
  }
  if ("pca_dbmem_fwl" %in% models && !is.null(prep$spatial_dbmem)) {
    prep_dbmem <- prep
    prep_dbmem$kinship_pcs <- NULL
    fits$pca_dbmem_fwl <- idacco_scan(prep = prep_dbmem, spatial_dbmem = prep$spatial_dbmem, kinship_pcs = NULL,
                                      ortho_method = "fwl", n_boot_equiv = 50L, n_threads = n_threads)
  }
  if ("pca_dbmem_kin_fwl" %in% models && !is.null(prep$kinship_pcs)) {
    fits$pca_dbmem_kin_fwl <- idacco_scan(prep = prep, spatial_dbmem = prep$spatial_dbmem,
                                          kinship_pcs = prep$kinship_pcs,
                                          ortho_method = "fwl", n_boot_equiv = 50L, n_threads = n_threads)
  }
  if ("pca_dbmem_dml" %in% models) {
    prep_dml <- prep
    prep_dml$kinship_pcs <- NULL
    fits$pca_dbmem_dml <- idacco_scan(prep = prep_dml, spatial_dbmem = prep$spatial_dbmem, kinship_pcs = NULL,
                                      ortho_method = "dml_krr", dml_lambda = dml_lambda,
                                      n_boot_equiv = 50L, n_threads = n_threads)
  }

  m_names <- names(fits)
  M <- length(m_names)
  if (M < 2L) stop("At least 2 demographic models are required for sensitivity analysis.")

  est_sets <- lapply(fits, function(f) sort(as.integer(f$est_clade_ids)))
  common_clade_ids <- Reduce(intersect, est_sets)
  clade_sets_match <- all(vapply(est_sets, function(s) identical(s, est_sets[[1L]]), logical(1)))
  if (!clade_sets_match) {
    warning("Demographic sensitivity models have different estimable clade sets; ",
            "restricting comparison to the common set (", length(common_clade_ids), " clades).")
  }

  R_j <- numeric(p); rel_R <- numeric(p); sign_consistent <- logical(p)
  min_p <- rep(1.0, p); max_p <- rep(0.0, p)
  clade_R <- matrix(NA_real_, nrow = p, ncol = C)
  colnames(clade_R) <- paste0("R_", cl_levels)
  rownames(clade_R) <- prep$bim$SNP

  R_j_basis <- if (clade_sets_match) "beta_re_identical_clades" else "common_clades_unweighted_mean"
  for (j in seq_len(p)) {
    # Per-clade sensitivity R_jc ONLY for clades estimable across ALL M models
    common_j_clades <- integer(0)
    for (c_i in seq_len(C)) {
      cb_list <- lapply(fits, function(f) {
        bm <- f$clade_betas[[c_i]]
        if (is.null(bm)) return(NULL)
        bm[, j]
      })
      valid_all <- all(vapply(cb_list, function(x) !is.null(x) && all(is.finite(x)), logical(1)))
      if (valid_all) {
        common_j_clades <- c(common_j_clades, c_i)
        dmax_c <- 0.0
        for (m1 in seq_len(M - 1L)) {
          for (m2 in (m1 + 1L):M) {
            dmax_c <- max(dmax_c, sqrt(sum((cb_list[[m1]] - cb_list[[m2]])^2)))
          }
        }
        clade_R[j, c_i] <- dmax_c
      }
    }

    # Meta-level R_j on identical clade set:
    # - If all models share identical estimable clades, use beta_re directly.
    # - Otherwise, compute unweighted mean of clade_betas over common_j_clades so clade composition is held fixed.
    if (clade_sets_match) {
      betas <- lapply(fits, function(f) f$beta_re[j, ])
    } else if (length(common_j_clades) >= 2L) {
      betas <- lapply(fits, function(f) {
        mat_c <- do.call(rbind, lapply(common_j_clades, function(c_i) f$clade_betas[[c_i]][, j]))
        colMeans(mat_c)
      })
    } else {
      betas <- NULL
    }

    if (is.null(betas) || any(vapply(betas, function(b) any(is.na(b)), logical(1)))) {
      R_j[j] <- NA_real_; rel_R[j] <- NA_real_; sign_consistent[j] <- FALSE
    } else {
      dmax <- 0.0
      for (m1 in seq_len(M - 1L)) {
        for (m2 in (m1 + 1L):M) dmax <- max(dmax, sqrt(sum((betas[[m1]] - betas[[m2]])^2)))
      }
      mean_b <- Reduce("+", betas) / M
      R_j[j] <- dmax
      rel_R[j] <- dmax / (sqrt(sum(mean_b^2)) + 1e-6)

      all_dims_ok <- TRUE
      for (k in seq_len(q)) {
        signs_k <- vapply(betas, function(b) sign(b[k]), numeric(1))
        nz <- signs_k[signs_k != 0]
        if (length(unique(nz)) > 1L) {
          all_dims_ok <- FALSE
          break
        }
      }
      sign_consistent[j] <- all_dims_ok

      ps <- vapply(fits, function(f) f$results$p_re[j], numeric(1))
      min_p[j] <- min(ps, na.rm = TRUE); max_p[j] <- max(ps, na.rm = TRUE)
    }
  }

  sens_df <- data.frame(
    SNP             = prep$bim$SNP,
    CHR             = prep$bim$CHR,
    BP              = prep$bim$BP,
    R_sensitivity   = R_j,
    Max_Clade_R     = apply(clade_R, 1L, function(x) if (all(is.na(x))) NA_real_ else max(x, na.rm = TRUE)),
    Rel_Instability = rel_R,
    Sign_Consistent = sign_consistent,
    Min_p_RE        = min_p,
    Max_p_RE        = max_p,
    Robust_Flag     = !is.na(rel_R) & (rel_R < rel_r_thresh) & sign_consistent,
    stringsAsFactors = FALSE
  )

  list(
    sensitivity             = sens_df,
    clade_sensitivity       = clade_R,
    models_evaluated        = m_names,
    common_estimable_clades = cl_levels[common_clade_ids],
    clade_sets_match        = clade_sets_match,
    R_j_basis               = R_j_basis,
    rel_r_thresh            = rel_r_thresh,
    fits                    = fits
  )
}

#' Stage 6B: Decoupled Biological Triage and Candidate Prioritization
#'
#' @export
idacco_prioritize <- function(
    scan_res, prep, sens_res = NULL, qtl_regions = NULL,
    window_bp = 500000, art_thresh = 0.5, n_threads = 2L
) {
  art_df <- estimate_art_score(
    G = prep$G, bim = prep$bim, G_raw = prep$G_raw,
    qtl_regions = qtl_regions, window_bp = window_bp, n_threads = n_threads
  )

  out <- scan_res$results
  idx_art <- match(out$SNP, art_df$SNP)
  out$art_score <- art_df$art_score[idx_art]
  out$eld_score <- art_df$eld_score[idx_art]
  out$fis_win   <- art_df$fis_win[idx_art]
  out$qtl_score <- art_df$qtl_score[idx_art]

  if (!is.null(sens_res)) {
    idx_s <- match(out$SNP, sens_res$sensitivity$SNP)
    out$R_sensitivity   <- sens_res$sensitivity$R_sensitivity[idx_s]
    out$Max_Clade_R     <- sens_res$sensitivity$Max_Clade_R[idx_s]
    out$Rel_Instability <- sens_res$sensitivity$Rel_Instability[idx_s]
    out$Sign_Consistent <- sens_res$sensitivity$Sign_Consistent[idx_s]
    out$Robust_Flag     <- sens_res$sensitivity$Robust_Flag[idx_s]
  }

  tier <- rep("Tier_4_Background", nrow(out))
  is_cons  <- out$classification == "clade_consistent_GEA"
  is_unres <- out$classification == "association_equivalence_unresolved"
  is_het   <- out$classification == "heterogeneous_GEA"
  is_cs    <- out$classification == "single_clade_signal_candidate"
  is_cand  <- is_cons | is_unres | is_het | is_cs

  art_missing <- is.na(out$art_score)
  low_art     <- !art_missing & (out$art_score < art_thresh)
  rob_ok      <- if ("Robust_Flag" %in% colnames(out)) {
    !is.na(out$Robust_Flag) & out$Robust_Flag
  } else {
    rep(TRUE, nrow(out))
  }

  tier[is_cons  & low_art & rob_ok]        <- "Tier_1_HighConf_CladeConsistent_Env"
  tier[is_cons  & low_art & !rob_ok]       <- "Tier_2_CladeConsistent_DemoSensitive"
  tier[is_unres & low_art]                 <- "Tier_2_Association_EquivalenceUnresolved"
  tier[is_het   & low_art]                 <- "Tier_2_Heterogeneous_Env"
  tier[is_cs    & low_art]                 <- "Tier_3_CladeSpecific_Candidate"
  tier[is_cand  & !low_art & !art_missing] <- "Tier_3_Possible_ArtificialSweep_Overlap"
  tier[is_cand  & art_missing]             <- "Tier_3b_Missing_ArtScore"
  tier[out$classification == "not_estimable"] <- "Not_Estimable"

  out$biological_tier <- tier
  out
}
