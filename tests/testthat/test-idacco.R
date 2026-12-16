test_that("Theorem 1: Scenario G near-collinearity is flagged not_estimable", {
  sim_g <- simulate_scenario_suite(scenario = "G", n_clades = 3L, n_per_clade = 80L, n_snp = 100L, seed = 11L)
  res_g <- suppressWarnings(idacco_scan(
    G = sim_g$G_scaled,
    E = sim_g$env_df[, "EnvGrad", drop = FALSE],
    clades = sim_g$fam$FID,
    demo_pcs = sim_g$Z_true,
    ortho_method = "fwl",
    n_threads = 2L
  ))
  expect_true(all(res_g$results$classification == "not_estimable"))
})

test_that("Strict KRR-DML with Balanced Group K-Fold, distinct p_global_emp & p_re_param_boot, and OpenMP determinism works", {
  sim_h <- simulate_scenario_suite(scenario = "H", n_clades = 3L, n_per_clade = 90L, n_snp = 100L, seed = 22L)
  herds <- rep(seq_len(27L), each = 10L)
  prep_h <- idacco_prep(G = sim_h$G_scaled, G_raw = sim_h$G_dosage, fam = sim_h$fam, bim = sim_h$bim,
                        env_df = sim_h$env_df, coord_cols = c("LON", "LAT"), clades = sim_h$fam$FID,
                        cluster_id = herds, use_loco = FALSE, n_pcs = 3L, n_threads = 2L)

  r1 <- suppressWarnings(idacco_scan(prep = prep_h, ortho_method = "dml_krr", resampling = "auto",
                                     n_resamp = 25L, n_re_boot = 25L, n_boot_equiv = 100L, seed = 99L, n_threads = 1L))
  r4 <- suppressWarnings(idacco_scan(prep = prep_h, ortho_method = "dml_krr", resampling = "auto",
                                     n_resamp = 25L, n_re_boot = 25L, n_boot_equiv = 100L, seed = 99L, n_threads = 2L))
  expect_equal(r1$resampling_used, "multiplier_bootstrap")
  expect_true(all(r1$identifiability$DML_Success))
  expect_true(all(r1$identifiability$Cov_Type == "CR1_cluster"))
  expect_true(any(grepl("^R2_OOF_", colnames(r1$identifiability))))
  expect_true(all(c("p_global_emp", "q_global_emp", "p_re_param_boot", "q_re_param_boot", "p_joint", "q_joint", "q_assoc", "q_equiv") %in% colnames(r1$results)))
  expect_equal(r1$results$w_re, r4$results$w_re, tolerance = 1e-11)
  expect_equal(r1$results$p_global_emp, r4$results$p_global_emp, tolerance = 1e-12)
  expect_equal(r1$results$p_re_param_boot, r4$results$p_re_param_boot, tolerance = 1e-12)
})

test_that("True Freedman-Lane runs in FWL mode and is blocked in DML mode", {
  sim_c <- simulate_scenario_suite(scenario = "C", n_clades = 3L, n_per_clade = 80L, n_snp = 80L, seed = 33L)
  prep_c <- idacco_prep(G = sim_c$G_scaled, G_raw = sim_c$G_dosage, fam = sim_c$fam, bim = sim_c$bim,
                        env_df = sim_c$env_df, coord_cols = c("LON", "LAT"), clades = sim_c$fam$FID,
                        use_loco = FALSE, n_pcs = 3L, n_threads = 2L)
  rf <- idacco_scan(prep = prep_c, ortho_method = "fwl", resampling = "freedman_lane",
                    n_resamp = 19L, n_re_boot = 19L, n_boot_equiv = 50L, n_threads = 2L)
  expect_equal(rf$resampling_used, "freedman_lane")
  expect_true(all(rf$results$p_global_emp > 0 & rf$results$p_global_emp <= 1))
  expect_true(all(rf$results$p_re_param_boot > 0 & rf$results$p_re_param_boot <= 1))

  expect_error(idacco_scan(prep = prep_c, ortho_method = "dml_krr", resampling = "freedman_lane", n_resamp = 19L),
               "Freedman-Lane")
})

test_that("idacco_sensitivity fits distinct demographic models and idacco_prioritize matches SNP IDs", {
  sim_c <- simulate_scenario_suite(scenario = "C", n_clades = 3L, n_per_clade = 80L, n_snp = 80L, seed = 44L)
  prep_c <- idacco_prep(G = sim_c$G_scaled, G_raw = sim_c$G_dosage, fam = sim_c$fam, bim = sim_c$bim,
                        env_df = sim_c$env_df, coord_cols = c("LON", "LAT"), clades = sim_c$fam$FID,
                        use_loco = FALSE, n_pcs = 3L, n_threads = 2L)
  sens <- suppressWarnings(idacco_sensitivity(prep = prep_c, models = c("pca_fwl", "pca_dbmem_fwl"), n_threads = 2L))
  expect_equal(dim(sens$clade_sensitivity), c(ncol(prep_c$G), 3L))
  expect_true(max(sens$sensitivity$R_sensitivity, na.rm = TRUE) > 1e-6)
  expect_true(is.logical(sens$clade_sets_match))

  res_c <- idacco_scan(prep = prep_c, ortho_method = "fwl", n_boot_equiv = 50L, n_threads = 2L)
  prio <- idacco_prioritize(res_c, prep_c, sens_res = sens, n_threads = 2L)
  expect_false(any(is.na(prio$art_score)))
})

test_that("Input validation catches NA clades/clusters and DML without K", {
  sim_c <- simulate_scenario_suite(scenario = "C", n_clades = 3L, n_per_clade = 40L, n_snp = 30L, seed = 55L)
  bad_clades <- sim_c$fam$FID
  bad_clades[1L] <- NA
  expect_error(idacco_scan(G = sim_c$G_scaled, E = sim_c$env_df[, "EnvGrad", drop = FALSE], clades = bad_clades), "NA")
  expect_error(idacco_scan(G = sim_c$G_scaled, E = sim_c$env_df[, "EnvGrad", drop = FALSE],
                           clades = sim_c$fam$FID, ortho_method = "dml_krr"), "KRR-DML")
})

test_that("Validation suite runs cleanly on small test settings", {
  eq <- validate_equivalence_coverage(dgp = "linear_gaussian", true_deltas = c(0.0, 0.6),
                                      n_rep = 2L, n_clades = 3L, n_per_clade = 60L, n_snp = 5L,
                                      n_boot_equiv = 100L, n_threads = 2L)
  expect_equal(nrow(eq), 2L)
  expect_true(all(eq$UCB_Coverage >= 0 & eq$UCB_Coverage <= 1))
})

test_that("Pairwise IUT equivalence option works alongside Max-Norm UCB and handles shared clusters", {
  sim_c <- simulate_scenario_suite(scenario = "C", n_clades = 3L, n_per_clade = 80L, n_snp = 40L, seed = 66L)
  shared_cl <- rep(seq_len(12L), length.out = nrow(sim_c$G_scaled))
  prep_c <- idacco_prep(G = sim_c$G_scaled, G_raw = sim_c$G_dosage, fam = sim_c$fam, bim = sim_c$bim,
                        env_df = sim_c$env_df, coord_cols = c("LON", "LAT"), clades = sim_c$fam$FID,
                        cluster_id = shared_cl, use_loco = FALSE, n_pcs = 3L, n_threads = 2L)
  r_iut <- suppressWarnings(idacco_scan(prep = prep_c, ortho_method = "fwl",
                                        equiv_method = "pairwise_iut", delta_equiv = 0.45,
                                        n_boot_equiv = 100L, n_threads = 2L))
  expect_true(all(c("p_equiv_maxnorm", "p_equiv_iut", "q_equiv_iut", "equiv_method", "equiv_pass") %in% colnames(r_iut$results)))
  expect_true(all(r_iut$results$equiv_method == "pairwise_iut"))
  expect_true(all(r_iut$results$p_equiv_iut >= 0 & r_iut$results$p_equiv_iut <= 1))
})

test_that("Cross-clade cluster covariance matches independent pure-R sandwich reference", {
  set.seed(707L)
  n_per <- 60L
  n_tot <- 2L * n_per
  clades <- factor(rep(c("C1", "C2"), each = n_per))
  # 10 shared clusters spanning both clades (6 individuals per cluster per clade)
  clusters <- rep(seq_len(10L), each = 6L, times = 2L)
  E <- matrix(as.numeric(scale(stats::rnorm(n_tot))), ncol = 1L)
  colnames(E) <- "ENV1"
  cl_eff <- stats::rnorm(10L, 0, 0.4)[clusters] * E[, 1L]
  G <- matrix(0.5 * E[, 1L] + cl_eff + stats::rnorm(n_tot, 0, 1.0), ncol = 1L)
  colnames(G) <- "SNP1"
  delta_val <- 0.45

  # Run C++ idacco_scan (no covariates K -> pure centered FWL)
  fit <- idacco_scan(
    G = G, E = E, clades = clades, cluster_id = clusters,
    ortho_method = "fwl", equiv_method = "pairwise_iut",
    delta_equiv = delta_val, n_boot_equiv = 100L, n_threads = 1L
  )

  # Pure-R independent reference calculation for clade 1 & clade 2
  idx1 <- which(clades == "C1")
  idx2 <- which(clades == "C2")
  e1 <- E[idx1, 1L] - mean(E[idx1, 1L]); g1 <- G[idx1, 1L] - mean(G[idx1, 1L])
  e2 <- E[idx2, 1L] - mean(E[idx2, 1L]); g2 <- G[idx2, 1L] - mean(G[idx2, 1L])
  s1 <- sum(e1^2); b1 <- sum(e1 * g1) / s1; r1 <- g1 - b1 * e1
  s2 <- sum(e2^2); b2 <- sum(e2 * g2) / s2; r2 <- g2 - b2 * e2

  G_cl <- 10L
  dof1 <- n_per - 2L; dof2 <- n_per - 2L
  sc1_cr1 <- (G_cl / (G_cl - 1L)) * ((n_per - 1L) / dof1)
  sc2_cr1 <- (G_cl / (G_cl - 1L)) * ((n_per - 1L) / dof2)
  # v0.1.0: cross-clade weight w = sqrt(phi_1 * phi_2) (Eq. 3), consistent with the within-clade CR1 scales
  sc12    <- sqrt(sc1_cr1 * sc2_cr1)

  u1 <- tapply(e1 * r1, clusters[idx1], sum)
  u2 <- tapply(e2 * r2, clusters[idx2], sum)
  v1 <- sc1_cr1 * sum(u1^2) / (s1^2)
  v2 <- sc2_cr1 * sum(u2^2) / (s2^2)
  c12 <- sc12 * sum(u1 * u2) / (s1 * s2)

  se_diff <- sqrt(max(1e-12, v1 + v2 - 2.0 * c12))
  d_hat <- b1 - b2
  p_ref <- max(
    stats::pnorm((delta_val - d_hat) / se_diff, lower.tail = FALSE),
    stats::pnorm((delta_val + d_hat) / se_diff, lower.tail = FALSE)
  )

  expect_equal(fit$results$p_equiv_iut[1L], p_ref, tolerance = 1e-6)
})

test_that("small_sample_t uses a t reference with G - 1 df for the scalar TOST and differs from the normal reference", {
  set.seed(707L)
  n_per <- 60L
  n_tot <- 2L * n_per
  clades <- factor(rep(c("C1", "C2"), each = n_per))
  clusters <- rep(seq_len(10L), each = 6L, times = 2L)
  E <- matrix(as.numeric(scale(stats::rnorm(n_tot))), ncol = 1L); colnames(E) <- "ENV1"
  cl_eff <- stats::rnorm(10L, 0, 0.4)[clusters] * E[, 1L]
  G <- matrix(0.5 * E[, 1L] + cl_eff + stats::rnorm(n_tot, 0, 1.0), ncol = 1L); colnames(G) <- "SNP1"
  args <- list(G = G, E = E, clades = clades, cluster_id = clusters, ortho_method = "fwl",
               equiv_method = "pairwise_iut", delta_equiv = 0.45, n_boot_equiv = 100L, n_threads = 1L)
  f0 <- do.call(idacco_scan, args)
  f1 <- do.call(idacco_scan, c(args, list(small_sample_t = TRUE)))
  # same point estimates; the t reference must actually differ from the normal one
  expect_equal(f1$results$delta_hat[1L], f0$results$delta_hat[1L])
  p0 <- f0$results$p_equiv_iut[1L]; p1 <- f1$results$p_equiv_iut[1L]
  expect_false(isTRUE(all.equal(p0, p1, tolerance = 1e-12)))
  # Heavier tails give larger one-sided p-values only on the rejection side (p < 0.5);
  # on the wrong side of the boundary (p > 0.5) the t tail probability is closer to 0.5, i.e. smaller.
  if (p0 < 0.5) expect_gte(p1, p0 - 1e-12) else expect_lte(p1, p0 + 1e-12)
  expect_gte(f1$results$p_re[1L], f0$results$p_re[1L] - 1e-12)
})

test_that("Multivariate (q = 2) Pairwise IUT runs cleanly and controls boundary Type I error", {
  set.seed(808L)
  n_per <- 120L
  n_tot <- 2L * n_per
  clades <- factor(rep(c("C1", "C2"), each = n_per))
  Z <- matrix(stats::rnorm(n_tot * 2L), ncol = 2L)
  E <- cbind(
    ENV1 = as.numeric(scale(0.5 * Z[, 1L] + stats::rnorm(n_tot))),
    ENV2 = as.numeric(scale(0.5 * Z[, 2L] + stats::rnorm(n_tot)))
  )
  # True difference exactly on the boundary ||beta1 - beta2||_2 = delta = 0.45
  delta_val <- 0.45
  n_snp <- 40L
  G <- matrix(0.0, nrow = n_tot, ncol = n_snp)
  for (j in seq_len(n_snp)) {
    b_c1 <- c(0.5 + delta_val / sqrt(2), 0.5)
    b_c2 <- c(0.5, 0.5 - delta_val / sqrt(2))
    mu <- ifelse(clades == "C1", E %*% b_c1, E %*% b_c2)
    G[, j] <- as.numeric(mu) + stats::rnorm(n_tot, 0, 1.0)
  }

  fit <- idacco_scan(
    G = G, E = E, clades = clades, demo_pcs = Z,
    ortho_method = "fwl", equiv_method = "pairwise_iut",
    delta_equiv = delta_val, n_boot_equiv = 500L, seed = 808L, n_threads = 2L
  )
  expect_true(all(is.finite(fit$results$p_equiv_iut)))
  expect_true(mean(fit$results$p_equiv_iut < 0.05) <= 0.12)
})

test_that("Anisotropic q = 2 ellipsoid IUT controls boundary Type I error and has interior power", {
  set.seed(909L)
  n_per <- 260L
  n_tot <- 2L * n_per
  clades <- factor(rep(c("C1", "C2"), each = n_per))
  Z <- matrix(stats::rnorm(n_tot * 2L), ncol = 2L)
  # Correlated / anisotropic environmental design (r ~ 0.45)
  e1_raw <- 0.5 * Z[, 1L] + stats::rnorm(n_tot)
  e2_raw <- 0.45 * e1_raw + sqrt(1 - 0.45^2) * stats::rnorm(n_tot)
  E <- cbind(ENV1 = as.numeric(scale(e1_raw)), ENV2 = as.numeric(scale(e2_raw)))

  delta_val <- 0.45
  n_snp <- 40L
  G_bnd <- matrix(0.0, nrow = n_tot, ncol = n_snp)
  G_int <- matrix(0.0, nrow = n_tot, ncol = n_snp)
  for (j in seq_len(n_snp)) {
    # Boundary null at rotated angle (cos(pi/6), sin(pi/6)) * delta
    d_vec <- delta_val * c(cos(pi / 6), sin(pi / 6))
    b1 <- c(0.5, 0.5) + 0.5 * d_vec
    b2 <- c(0.5, 0.5) - 0.5 * d_vec
    G_bnd[, j] <- ifelse(clades == "C1", as.numeric(E %*% b1), as.numeric(E %*% b2)) + stats::rnorm(n_tot, 0, 1.0)
    # Interior (Delta = 0)
    G_int[, j] <- as.numeric(E %*% c(0.5, 0.5)) + stats::rnorm(n_tot, 0, 1.0)
  }

  fit_bnd <- idacco_scan(G = G_bnd, E = E, clades = clades, demo_pcs = Z,
                         ortho_method = "fwl", equiv_method = "pairwise_iut",
                         delta_equiv = delta_val, n_boot_equiv = 100L, seed = 909L, n_threads = 2L)
  fit_int <- idacco_scan(G = G_int, E = E, clades = clades, demo_pcs = Z,
                         ortho_method = "fwl", equiv_method = "pairwise_iut",
                         delta_equiv = delta_val, n_boot_equiv = 100L, seed = 909L, n_threads = 2L)

  expect_true(all(is.finite(fit_bnd$results$p_equiv_iut)))
  expect_true(mean(fit_bnd$results$p_equiv_iut < 0.05) <= 0.12)
  expect_true(mean(fit_int$results$p_equiv_iut < 0.05) > 0.50)
})

test_that("Correlated GLS RE meta-analysis and correlated Max-Norm UCB run cleanly with shared clusters", {
  set.seed(1010L)
  n_per <- 80L
  n_tot <- 3L * n_per
  clades <- factor(rep(c("C1", "C2", "C3"), each = n_per))
  clusters <- rep(seq_len(16L), length.out = n_tot)
  E <- matrix(as.numeric(scale(stats::rnorm(n_tot))), ncol = 1L)
  colnames(E) <- "ENV1"
  G <- matrix(0.0, nrow = n_tot, ncol = 15L)
  for (j in seq_len(15L)) {
    cl_eff <- stats::rnorm(16L, 0, 0.3)[clusters] * E[, 1L]
    G[, j] <- 0.5 * E[, 1L] + cl_eff + stats::rnorm(n_tot, 0, 1.0)
  }
  fit <- idacco_scan(G = G, E = E, clades = clades, cluster_id = clusters,
                     ortho_method = "fwl", equiv_method = "max_norm_ucb",
                     delta_equiv = 0.45, n_boot_equiv = 200L, seed = 1010L, n_threads = 2L)
  expect_true(all(is.finite(fit$results$w_re)))
  expect_true(all(is.finite(fit$results$q_het)))
  expect_true(all(is.finite(fit$results$ucb_delta)))
  expect_true(all(fit$results$ucb_delta >= fit$results$delta_hat))
})


test_that("dbMEM handles co-located individuals (similarity 1, not 0)", {
  coords <- cbind(c(0, 0, 0, 1, 1, 1, 2, 2), c(0, 0, 0, 1, 1, 1, 0, 0))
  m <- compute_dbmem(coords, coord_type = "euclidean")
  expect_true(is.matrix(m))
  expect_equal(nrow(m), 8L)
  expect_true(all(is.finite(m)))
})

test_that("idacco_feasibility returns clade and pair tables, and SE inflation is added", {
  set.seed(909L)
  n_per <- 80L
  clades <- factor(rep(c("C1", "C2", "C3"), each = n_per))
  n_tot <- length(clades)
  E <- matrix(as.numeric(scale(stats::rnorm(n_tot))), ncol = 1L); colnames(E) <- "ENV1"
  G <- matrix(stats::rnorm(n_tot * 60L), nrow = n_tot, ncol = 60L)
  colnames(G) <- paste0("SNP", seq_len(60L))
  clusters <- rep(seq_len(8L), length.out = n_tot)
  expect_warning(ft <- idacco_feasibility(G = G, E = E, clades = clades, cluster_id = clusters,
                           n_snp = 40L, delta_equiv = 0.5, n_threads = 1L), "anti-conservative")
  expect_true(length(ft$summary$small_cluster_clades) > 0L)
  expect_s3_class(ft, "idacco_feasibility")
  expect_true(all(c("Clade", "Env", "Overlap", "SE_Inflation", "SE_Null", "MDE") %in% colnames(ft$clade)))
  expect_equal(nrow(ft$clade), 3L)
  expect_true(all(ft$clade$MDE[is.finite(ft$clade$MDE)] > 0))
  expect_equal(nrow(ft$pairs), 3L)
  expect_true(all(c("Env", "SE_Pooled", "MDE_Pooled") %in% colnames(ft$pooled)))
  expect_lt(ft$pooled$MDE_Pooled[1L], min(ft$clade$MDE, na.rm = TRUE))
  expect_true(all(ft$pairs$Delta_Min > 0))
  sc <- idacco_scan(G = G, E = E, clades = clades, cluster_id = clusters, n_threads = 1L)
  expect_true("SE_Inflation_ENV1" %in% colnames(sc$identifiability))
  ov <- sc$identifiability$Overlap_ENV1
  expect_equal(sc$identifiability$SE_Inflation_ENV1, round(1 / sqrt(ov), 3))
})

test_that("het_method options are opt-in, leave the default unchanged and return valid p-values", {
  set.seed(4242L)
  n_per <- 90L
  clades <- factor(rep(c("C1", "C2", "C3"), each = n_per)); n_tot <- length(clades)
  E <- matrix(as.numeric(scale(stats::rnorm(n_tot))), ncol = 1L); colnames(E) <- "ENV1"
  G <- matrix(stats::rnorm(n_tot * 80L), nrow = n_tot); colnames(G) <- paste0("SNP", seq_len(80L))
  clusters <- rep(seq_len(10L), length.out = n_tot)
  f <- function(m) suppressWarnings(idacco_scan(G = G, E = E, clades = clades, cluster_id = clusters,
                                                het_method = m, n_boot_equiv = 10L, n_threads = 1L))
  r0 <- f("chisq")$results; rg <- f("gc")$results; rf <- f("f")$results
  expect_equal(r0$het_lambda[1L], 1)
  expect_gte(rg$het_lambda[1L], 1)
  expect_true(all(rg$p_het[is.finite(rg$p_het)] >= 0 & rg$p_het[is.finite(rg$p_het)] <= 1))
  expect_true(all(rf$p_het[is.finite(rf$p_het)] >= 0 & rf$p_het[is.finite(rf$p_het)] <= 1))
  expect_true(all(rg$p_het >= r0$p_het - 1e-12, na.rm = TRUE))
  expect_error(idacco_scan(G = G, E = E, clades = clades, het_method = "bogus", n_threads = 1L))
})

test_that("t_df = 'cluster' is opt-in, valid, and not more liberal than the clade reference", {
  set.seed(777L)
  n_per <- 100L
  clades <- factor(rep(c("C1", "C2", "C3"), each = n_per)); n_tot <- length(clades)
  E <- matrix(as.numeric(scale(stats::rnorm(n_tot))), ncol = 1L); colnames(E) <- "ENV1"
  G <- matrix(stats::rnorm(n_tot * 60L), nrow = n_tot); colnames(G) <- paste0("SNP", seq_len(60L))
  clusters <- rep(seq_len(12L), length.out = n_tot)
  f <- function(td) suppressWarnings(idacco_scan(G = G, E = E, clades = clades, cluster_id = clusters,
                                                 small_sample_t = TRUE, t_df = td, n_boot_equiv = 10L, n_threads = 1L))$results
  rc <- f("clade"); rk <- f("cluster")
  ok <- is.finite(rc$p_re) & is.finite(rk$p_re)
  expect_true(all(rk$p_re[ok] >= 0 & rk$p_re[ok] <= 1))
  expect_true(all(rk$p_fe[is.finite(rk$p_fe)] >= 0 & rk$p_fe[is.finite(rk$p_fe)] <= 1))
  # pooled cluster df (3 * 11 = 33) exceeds C_est - 1 = 2, so p-values cannot be larger than under the clade reference
  expect_true(all(rk$p_re[ok] <= rc$p_re[ok] + 1e-12))
  expect_error(idacco_scan(G = G, E = E, clades = clades, t_df = "bogus", n_threads = 1L))
})

test_that("idacco_prep warns on sentinel environmental codes and high within-clade leverage (> 0.5)", {
  set.seed(101L)
  n_per <- 20L
  clades <- factor(rep(c("C1", "C2"), each = n_per))
  n_tot <- length(clades)
  G <- matrix(stats::rnorm(n_tot * 40L), nrow = n_tot)
  colnames(G) <- paste0("SNP", seq_len(40L))
  iids <- paste0("ID", seq_len(n_tot))
  rownames(G) <- iids
  fam <- data.frame(FID = as.character(clades), IID = iids, PAT = 0L, MAT = 0L, SEX = 0L, PHENO = -9L, stringsAsFactors = FALSE)
  bim <- data.frame(CHR = rep(1:2, each = 20L), SNP = colnames(G), CM = 0, BP = rep(seq_len(20L) * 1000L, 2L), A1 = "A", A2 = "G", stringsAsFactors = FALSE)
  env_vals <- stats::rnorm(n_tot, mean = 10, sd = 2)
  env_vals[1L] <- -9999
  env_df <- data.frame(IID = iids, BIO4 = env_vals, stringsAsFactors = FALSE)
  warns <- character(0L)
  withCallingHandlers(
    idacco_prep(G = G, fam = fam, bim = bim, env_df = env_df, clades = clades,
                ld_prune = FALSE, use_loco = FALSE, n_pcs = 2L, n_kin_pcs = 2L, n_threads = 1L),
    warning = function(w) { warns <<- c(warns, conditionMessage(w)); invokeRestart("muffleWarning") }
  )
  expect_true(any(grepl("sentinel", warns, ignore.case = TRUE)))
  expect_true(any(grepl("leverage", warns, ignore.case = TRUE)))
})

test_that("cov_method = 'hc3_cr3' and clade_ref = 'f' tame high-leverage outliers and report CR3/HC3", {
  set.seed(2026L)
  n_per <- 24L
  clades <- factor(rep(c("C1", "C2"), each = n_per))
  n_tot <- length(clades)
  e_vec <- stats::rnorm(n_tot)
  e_vec[1L] <- 18.0 # extreme leverage point in C1
  E <- matrix(as.numeric(scale(e_vec)), ncol = 1L); colnames(E) <- "ENV1"
  G <- matrix(stats::rnorm(n_tot * 200L), nrow = n_tot, ncol = 200L)
  colnames(G) <- paste0("SNP", seq_len(200L))

  r_hc1 <- idacco_scan(G = G, E = E, clades = clades, cov_method = "hc1_cr1", clade_ref = "chisq",
                       n_boot_equiv = 20L, n_threads = 1L)
  r_hc3 <- idacco_scan(G = G, E = E, clades = clades, cov_method = "hc3_cr3", clade_ref = "f",
                       n_boot_equiv = 20L, n_threads = 1L)
  expect_true(all(r_hc3$identifiability$Cov_Type == "HC3_FWL"))
  # HC3 + F reference must strongly curb false positive rate under extreme leverage
  expect_lt(mean(r_hc3$results$min_clade_p < 0.05), mean(r_hc1$results$min_clade_p < 0.05))
  expect_lt(mean(r_hc3$results$min_clade_p < 0.05), 0.12)

  # Clustered CR3 check
  cl_id <- rep(seq_len(8L), length.out = n_tot)
  r_cr3 <- idacco_scan(G = G, E = E, clades = clades, cluster_id = cl_id, cov_method = "hc3_cr3",
                       clade_ref = "f", n_boot_equiv = 20L, n_threads = 1L)
  expect_true(all(r_cr3$identifiability$Cov_Type == "CR3_cluster"))
  expect_true(all(is.finite(r_cr3$results$p_re)))
})

test_that("O(n^2) compute_dbmem, Gram-subtraction compute_loco_pcs, and prune_maf_min work accurately", {
  set.seed(303L)
  coords <- matrix(stats::rnorm(60L), nrow = 30L, ncol = 2L)
  coords[2L, ] <- coords[1L, ] # co-located individuals
  mem <- compute_dbmem(coords, coord_type = "euclidean", max_mem = 4L)
  expect_true(is.matrix(mem) && nrow(mem) == 30L && ncol(mem) >= 1L)
  expect_true(all(is.finite(mem)))

  # Gram-subtraction LOCO PCA (p > n) matches prcomp projector up to sign
  n <- 40L; p <- 120L
  G <- scale(matrix(stats::rnorm(n * p), n, p))
  bim <- data.frame(CHR = rep(1:4, each = 30L), SNP = paste0("S", seq_len(p)),
                    CM = 0, BP = rep(seq_len(30L) * 1000L, 4L), A1 = "A", A2 = "G",
                    MAF = rep(0.25, p), stringsAsFactors = FALSE)
  loco <- compute_loco_pcs(G, bim, n_pcs = 3L)
  expect_equal(length(loco), 4L)
  cols1 <- which(bim$CHR != 1L)
  pc_ref <- stats::prcomp(G[, cols1], center = TRUE, scale. = FALSE, rank. = 3L)$x
  P1 <- tcrossprod(qr.Q(qr(loco[["1"]])))
  P2 <- tcrossprod(qr.Q(qr(pc_ref)))
  expect_equal(P1, P2, tolerance = 1e-10)

  # Fast unit-norm ld_prune_snps & prune_maf_min parameter
  kept <- ld_prune_snps(G, bim, r2_max = 0.20, maf_min = 0.01)
  expect_true(length(kept) >= 20L)
  fam <- data.frame(FID = rep(c("A", "B"), each = 20L), IID = paste0("I", seq_len(n)),
                    PAT = 0, MAT = 0, SEX = 1, PHENO = -9, stringsAsFactors = FALSE)
  env_df <- data.frame(IID = fam$IID, ENV1 = stats::rnorm(n), stringsAsFactors = FALSE)
  pr <- idacco_prep(G = G, fam = fam, bim = bim, env_df = env_df, clades = fam$FID,
                    use_loco = TRUE, ld_prune = TRUE, prune_maf_min = 0.01,
                    n_pcs = 2L, n_kin_pcs = 2L, n_threads = 1L)
  expect_s3_class(pr, "idacco_prep")
})
