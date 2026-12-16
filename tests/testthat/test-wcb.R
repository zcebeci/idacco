test_that("idacco_wcb reproduces a hand-computed clade slope and CR1 variance (q = 1)", {
  set.seed(11)
  n <- 120; clade <- rep(c("A", "B"), each = 60)
  cluster <- paste(clade, rep(1:6, length.out = n))
  E <- matrix(rnorm(n), n, 1); G <- matrix(rnorm(n * 5), n, 5)
  d <- idacco:::.wcb_design(E, NULL, which(clade == "A"), cluster, 3L)
  Y <- G[d$idx, , drop = FALSE]; Y <- Y - d$U %*% crossprod(d$U, Y)
  Sxy <- list(rowsum(d$Et[, 1] * Y, d$cl, reorder = TRUE))
  est <- idacco:::.wcb_est(Sxy, d, 1L)
  x <- as.numeric(d$Et); beta_ref <- colSums(x * Y) / sum(x^2)
  expect_equal(as.numeric(est$beta[, 1]), as.numeric(beta_ref), tolerance = 1e-10)
  res <- Y - outer(x, beta_ref)
  s <- rowsum(x * res, d$cl, reorder = TRUE)
  v_ref <- (6 / 5) * colSums(s^2) / sum(x^2)^2
  expect_equal(as.numeric(est$V[, 1]), as.numeric(v_ref), tolerance = 1e-10)
})

test_that("streaming C++ idacco_wcb returns valid FE, Het, Single, and q=2 max-t p-values", {
  set.seed(12)
  n <- 160; clade <- rep(c("A", "B"), each = 80)
  cluster <- paste(clade, rep(1:8, length.out = n))
  E <- matrix(rnorm(n), n, 1); G <- matrix(rnorm(n * 15), n, 15)
  r <- idacco_wcb(G, E, clade, cluster, B = 29L, method = "both", seed = 1,
                  pool_method = "design", cov_method = "cr3", calibrate = "trimmed_gc",
                  n_threads = 1L)
  expect_equal(nrow(r), 15L)
  for (nm in c("p_fe_wcb_pooled", "p_het_wcb_pooled", "p_single_wcb_pooled",
               "p_fe_wcb_locus", "p_het_wcb_locus", "p_single_wcb_locus",
               "p_fe_wcb_gc", "p_het_wcb_gc", "p_single_wcb_gc")) {
    expect_true(nm %in% colnames(r))
    expect_true(all(r[[nm]] > 0 & r[[nm]] <= 1))
  }

  E2 <- cbind(E, rnorm(n))
  r2 <- idacco_wcb(G, E2, clade, cluster, B = 29L, method = "both", seed = 2,
                   pool_method = "design", cov_method = "cr3", calibrate = "gc",
                   warn = FALSE, n_threads = 1L)
  for (nm in c("T2_fe1", "T2_fe2", "T2_max_t",
               "p_fe1_wcb_pooled", "p_fe2_wcb_pooled", "p_maxt_wcb_pooled",
               "p_fe1_wcb_gc", "p_fe2_wcb_gc", "p_maxt_wcb_gc")) {
    expect_true(nm %in% colnames(r2))
    expect_true(all(is.finite(r2[[nm]])))
  }

  # Low-cluster warning (< 6 clusters) + exact enumeration
  cluster5 <- paste(clade, rep(1:5, length.out = n))
  expect_warning(
    r5 <- idacco_wcb(G, E, clade, cluster5, B = 29L, exact_enum = TRUE, seed = 1, n_threads = 1L),
    "< 6 clusters"
  )
  expect_true(isTRUE(attr(r5, "wcb")$exact_enumerated))
  expect_equal(attr(r5, "wcb")$B, 1024L)

  expect_error(idacco_wcb(G, E, clade, rep(paste0("s", 1:8), length.out = n), B = 29L, warn = FALSE), "shared across clades")
  expect_error(idacco_wcb(G, cbind(E, E, E), clade, cluster, B = 29L, warn = FALSE), "q <= 2")
})

test_that("gc, trimmed_gc, and ldsc_gc calibration helpers work and preserve polygenic signal", {
  set.seed(5)
  st <- stats::rchisq(500, 4) * 2
  p <- stats::pchisq(st, 4, lower.tail = FALSE)
  g <- idacco:::.wcb_gc(p, 4)
  expect_true(g$lambda >= 1.5 && g$lambda <= 2.5)
  expect_true(all(g$p >= p))

  set.seed(19)
  B <- 49L; n_bg <- 400L; n_sp <- 40L; L <- n_bg + n_sp
  ref <- matrix(stats::rf(B * L, 1, 10), B, L)
  obs <- c(stats::rf(n_sp, 1, 10) * 2 + 120, stats::rf(n_bg, 1, 10) * 2)
  g_st <- idacco:::.wcb_gc_stat(obs, ref, method = "pooled", calibrate = "gc")
  g_tr <- idacco:::.wcb_gc_stat(obs, ref, method = "pooled", calibrate = "trimmed_gc")
  expect_true(g_st$lambda >= 1.5 && g_tr$lambda >= 1.4 && g_tr$lambda <= g_st$lambda + 0.3)

  # LDSC-GC separates confounding intercept from LD-proportional polygenic signal
  ld <- stats::rgamma(2000L, shape = 2, scale = 2)
  ref_ld <- stats::rchisq(20000L, df = 1)
  obs_ld <- stats::rchisq(2000L, df = 1) * (1.5 + 0.4 * ld)
  g_all  <- idacco:::.wcb_gc_stat(obs_ld, ref_ld, method = "pooled", calibrate = "gc")
  g_ldsc <- idacco:::.wcb_gc_stat(obs_ld, ref_ld, method = "pooled", calibrate = "ldsc_gc", ld_scores = ld)
  expect_lt(g_ldsc$lambda, g_all$lambda)
  expect_true(g_ldsc$lambda >= 1.1 && g_ldsc$lambda <= 2.1)
})

test_that("idacco_wcb_ortho_env produces PC1 and within-clade orthogonalized predictors", {
  set.seed(7)
  n <- 120; clade <- rep(c("A", "B"), each = 60)
  e1 <- rnorm(n); e2 <- 0.85 * e1 + rnorm(n, sd = 0.4)
  E <- cbind(E1 = e1, E2 = e2)
  pc1 <- idacco_wcb_ortho_env(E, clade, method = "pc1")
  expect_equal(dim(pc1), c(n, 1L))
  expect_true(attr(pc1, "var_explained") > 0.7)

  orth <- idacco_wcb_ortho_env(E, clade, method = "residualize")
  expect_equal(dim(orth), c(n, 2L))
  for (cn in unique(clade)) {
    ix <- which(clade == cn)
    expect_equal(cor(orth[ix, 1], orth[ix, 2]), 0, tolerance = 1e-12)
  }
})

test_that("idacco_wcb computes overlap_within and flags nuisance overconditioning", {
  set.seed(23)
  n <- 160; clade <- rep(c("A", "B"), each = 80)
  cluster <- paste(clade, rep(1:8, length.out = n))
  e <- rnorm(n)
  K_over <- matrix(e + rnorm(n, sd = 0.08), ncol = 1)
  G <- matrix(rnorm(n * 8), n, 8)
  expect_warning(
    r <- idacco_wcb(G, matrix(e, ncol = 1), clade, cluster, K = K_over, B = 19L, seed = 3, n_threads = 1L),
    "Low retained environmental variance"
  )
  ov <- attr(r, "wcb")$overlap_within
  expect_true(all(is.finite(ov)) && min(ov) < 0.15)
})
