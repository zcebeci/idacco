# idacco <img src="inst/figures/idacco.png" align="right" height="139" alt="idacco logo" />

Identifiability-Aware Clade-Conditional Orthogonal GEA

`idacco` is an R package with compiled C++ (LAPACK/BLAS, OpenMP) backends for
genotype-environment association (GEA) in structured diploid populations, including
wild species in molecular ecology and evolutionary genomics as well as domesticated
livestock. Rather than assuming population structure can be removed globally, `idacco`
tests whether an environmental association is estimable within each genetic clade
(phylogroup, lineage, or breed), whether it is supported after covariate adjustment,
and whether effects are consistent across independent lineages.

## Workflow overview

1. `idacco_prep()` aligns PLINK binary files (`.bed`/`.bim`/`.fam`) or numeric
   `0/1/2/NA` dosage matrices with environmental records via `IID`, builds an
   LD-pruned neutral marker panel, computes leave-one-chromosome-out (LOCO)
   demographic PCs, neutral GRM kinship eigenvectors, and geodesic or Euclidean
   `dbMEM` axes, and standardizes environmental variables on a single global scale.
2. Within-clade nuisance removal supports scale-aware SVD Frisch-Waugh-Lovell
   projection (`ortho_method = "fwl"`) and group-aware cross-fitted kernel ridge
   double machine learning (`ortho_method = "dml_krr"`, default `dml_lambda = 2.5`).
3. The identifiability gate evaluates residual environmental rank, condition number,
   and retained variance (`Overlap_*` / `overlap_within`), flagging clades whose
   environmental variation is absorbed by nuisance covariates.
4. `idacco_feasibility()` estimates standard-error inflation (`1 / sqrt(overlap)`),
   per-clade and pooled minimum detectable effects (MDE), and the smallest
   establishable equivalence margin before interpreting genome-wide scans.
5. `idacco_scan()` combines clade estimates via fixed- and random-effects GLS
   meta-analysis (incorporating shared-cluster cross-clade covariance), heterogeneity
   tests, and cross-clade equivalence tests (`equiv_method = "pairwise_iut"`, default
   `delta_equiv = 0.45`; `"max_norm_ucb"` optional). For designs with few clusters per
   clade, `idacco_wcb()` and `idacco_wcb_scan()` provide streaming wild cluster
   bootstrap-t inference with statistic-scale genomic control (`calibrate = "trimmed_gc"`).
6. `idacco_sensitivity()` evaluates stability across nested demographic/spatial
   nuisance specifications, and `idacco_prioritize()` provides an optional heuristic
   ranking utility combining local LD, homozygosity, and optional QTL intervals.

## Installation

```r
# From CRAN (once published)
install.packages("idacco")

# Or from a local source directory
# devtools::install(".", build_vignettes = TRUE)
library(idacco)
```

## Quick start

### Defining clades and clusters

- For wild populations or widespread breeds with individual-level environmental variation,
  assign `clades` by genetic lineage, phylogroup, or breed and `cluster_col` / `cluster_id`
  by sampling site, subpopulation, colony, or herd.
- For site- or breed-centered panels where individuals in the same population share one
  coordinate and climate record, assign `clades` by genetic ancestry groups (`clades = NULL`,
  `k_clades = 4L` or predefined lineages) and set `cluster_col` to the population or breed.

### Individual-level environments or many clusters (`idacco_scan`)

```r
prep <- idacco_prep(
  bfile      = "data/panel",
  env_file   = "data/env.dat",
  coord_cols = c("LON", "LAT"),
  k_clades   = 4L
)
idacco_feasibility(prep)
res <- idacco_scan(prep, ortho_method = "fwl", resampling = "auto", n_resamp = 99L)
table(res$results$classification)
```

### Few-cluster designs (`idacco_wcb_scan`, roughly 6 to 25 clusters per clade)

```r
wcb <- idacco_wcb_scan(
  prep           = prep,
  env            = "BIO1_TempMean",
  n_nuisance_pcs = 3L,
  n_kin_pcs      = 2L,
  n_dbmem        = 0L,
  B              = 199L,
  method         = "pooled",
  pool_method    = "design",
  cov_method     = "cr3",
  calibrate      = "trimmed_gc",
  seed           = 2026L
)
attr(wcb, "wcb")
wcb$q_fe_gc <- p.adjust(wcb$p_fe_wcb_gc, method = "BH")
```

## Practical guidelines

- Streaming WCB-t (`idacco_wcb()`, `idacco_wcb_scan()`) runs in O(p) memory without
  allocating `B x p` matrices, using exact nuisance re-projection, restricted heterogeneity
  residuals, score-space `CR3` (`cov_method = "cr3"`), and deterministic design-precision
  pooling (`pool_method = "design"`).
- Few-cluster support:
  - Fewer than 6 clusters per clade: unsupported (merge sister clades if genetically
    justified or report as not estimable).
  - 6 to 7 clusters per clade: calibrated for `q = 1` (FE, Het, Single); screening-grade
    for `q = 2` (modest BH power).
  - 8 to 11 clusters per clade: calibrated across FE, Het, and Single for `q = 1, 2`
    with moderate power (prefer `q = 1`, orthogonalized `q = 2`, or `T2_max_t`).
  - 12 or more clusters per clade: well calibrated with strong power; asymptotic
    `idacco_scan()` is usable from roughly 20 to 40 clusters per clade.
- Calibration: use `calibrate = "trimmed_gc"` or `"ldsc_gc"` when substantial polygenic
  signal is expected; `"gc"` rescales uncensored statistics by `max(1, median(obs) / median(boot))`.
- Leverage-robust scans: pass `cov_method = "hc3_cr3"` to `idacco_scan()` for small
  individual-level clades (`HC3`) or few-cluster panels (`CR3`). Finite-sample approximate
  per-clade `F(q, nu_c)` single-clade screening (`clade_ref = "f"`) is enabled by default.
- Nuisance parsimony: on site- or breed-centered climatic gradients, adding spatial `dbMEM`
  axes can absorb most within-clade environmental variance (`overlap_within < 0.10`). Keep
  `n_dbmem = 0L` for cluster-centered climate and verify `overlap_within >= 0.15`.
- Correlated environments (`q = 2`): prefer separate `q = 1` scans, marginal 1-df tests,
  or within-clade orthogonalization via `idacco_wcb_ortho_env()`.

## Documentation

- User guide: `vignette("idacco-user-guide", package = "idacco")`
- Implementation formulas and notes: `inst/METHODS.md`
- Changelog: `NEWS.md`
