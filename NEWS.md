# idacco 1.0.0

Initial release of `idacco`.

## Main features

- Six-stage clade-conditional GEA pipeline (`idacco_prep()`, `idacco_scan()`,
  `idacco_feasibility()`, `idacco_sensitivity()`): scale-aware SVD Frisch-Waugh-Lovell
  (`ortho_method = "fwl"`) and group-aware cross-fitted kernel ridge double machine
  learning (`ortho_method = "dml_krr"`, default `dml_lambda = 2.5`), identifiability
  gating, feasibility diagnostics (SE inflation, per-clade and pooled MDE, smallest
  establishable equivalence margin), shared-cluster correlated GLS meta-analysis, and
  cross-clade equivalence testing (`pairwise_iut` default, `max_norm_ucb` optional;
  `delta_equiv = 0.45`).
- Leverage-robust covariances and finite-sample single-clade screening in `idacco_scan()`:
  - `cov_method = "hc3_cr3"` computes observation-level leverage-adjusted `HC3`
    (including nuisance leverage `1/n_c + ||U_i||^2 + e~_i' S_c^-1 e~_i`) and
    score-space leave-one-cluster-out `CR3` (`A_g = (I_q - Sxx_g S_c^-1)^-1`,
    including shared-cluster cross-clade blocks) in C++.
  - `clade_ref = "f"` (default) refers each clade's single-clade Wald statistic to
    a finite-sample approximate `F(q, nu_c)` reference (`G_c - 1` or residual `dof_c`).
- Streaming O(p)-memory C++/OpenMP wild cluster bootstrap-t (`idacco_wcb()`,
  `idacco_wcb_scan()`):
  - Two-pass streaming empirical CDF counting (`C_idacco_wcb_pass1` and
    `C_idacco_wcb_stream`) avoids allocating `B x p` matrices.
  - Exact nuisance re-projection (`exact_reproj = TRUE`) in sufficient-statistic space,
    restricted null heterogeneity residuals (WCR), and score-space `CR3` studentization
    (`cov_method = "cr3"`), calibrating FE, heterogeneity, and single-clade tests across
    6 to 20 clusters per clade.
  - Deterministic design-precision pooling (`pool_method = "design"`) with pivotal
    heterogeneity and `q = 2` max-t joint inference (`T2_max_t`, `p_maxt_wcb_*`).
  - Exact Rademacher enumeration (`exact_enum = TRUE`) when total clusters across
    clades <= 12 (up to 4,096 states).
  - Calibration options `"none"`, `"gc"`, `"trimmed_gc"` (masks raw `p < 0.05`
    candidates before estimating lambda), and `"ldsc_gc"` (LD-score regression intercept).
- Input validation in `idacco_prep()` and `read_env_data()`: warns on common GIS/missing
  sentinel codes (`-9999`, `-999`, `-99999`, `9999`, `99999`) before standardization and
  warns on high univariate within-clade environmental leverage (`h_ii > 0.5`).
- Performance and OpenMP thread safety:
  - `compute_dbmem()` uses O(n^2) Prim MST; `compute_loco_pcs()` uses Gram-matrix
    subtraction (`M_all - X_c X_c^T`) when `p_neutral > n`; leading eigendecompositions
    optionally use `RSpectra` when installed; `ld_prune_snps()` uses unit-normalized
    `crossprod()` and `idacco_prep()` exposes `prune_maf_min`.
  - OpenMP regions use `num_threads(n_threads)` without mutating global OpenMP state,
    thread-safe C++ tail functions replace `Rmath` inside parallel loops, `S_chol` is
    reused between `Beta_c` and `S_inv`, and `wcb_core.cpp` uses bounded thread-local
    CDF count arrays.
