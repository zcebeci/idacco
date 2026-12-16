\name{idacco_wcb}
\alias{idacco_wcb}
\title{Streaming Wild Cluster Bootstrap-t Inference for Few Clusters}
\description{
Computes clade-conditional fixed-effect (pooled), cross-clade heterogeneity,
and calibrated single-clade test statistics with score-space leave-one-cluster-out bias-reduced
(\code{CR3}) or \code{CR1} cluster-robust covariances, and refers them to a wild
cluster bootstrap-t distribution executed in a streaming \eqn{O(p)}-memory
C++17/OpenMP engine (no \eqn{B \times p} matrix allocation). Uses exact nuisance
re-projection in sufficient-statistic space, null-imposed restricted residuals
for heterogeneity (WCR), deterministic design-precision pooling (\code{"design"})
or inverse-variance weighting (\code{"ivw"}), exact Rademacher enumeration for
small total cluster counts, and statistic-scale, trimmed, or LD-score-intercept
calibration.
}
\usage{
idacco_wcb(G, E, clade, cluster, K = NULL, B = 99L,
           method = c("pooled", "locus", "both"), webb_below = 12L,
           min_clusters = 3L, block = 2000L, seed = NULL, warn = TRUE,
           pool_method = c("design", "ivw"),
           cov_method = c("cr3", "cr1"),
           exact_reproj = TRUE,
           exact_enum = TRUE,
           calibrate = c("none", "gc", "trimmed_gc", "ldsc_gc"),
           ld_scores = NULL,
           n_threads = 2L)
}
\arguments{
  \item{G}{Numeric genotype matrix (individuals x SNPs), no missing values.}
  \item{E}{Environment matrix (individuals x q), q <= 2.}
  \item{clade}{Clade label per individual (at least two clades).}
  \item{cluster}{Cluster label per individual. Clusters must be nested in clades.}
  \item{K}{Optional nuisance matrix (an intercept is always added); projected out within each clade (FWL).}
  \item{B}{Number of bootstrap draws (>= 19). Ignored when exact enumeration is active.}
  \item{method}{Which bootstrap p-values to return (\code{"pooled"}, \code{"locus"}, or \code{"both"}).}
  \item{webb_below}{Clades with fewer clusters than this use six-point Webb weights.}
  \item{min_clusters}{Error if a clade has fewer clusters.}
  \item{block}{SNP block size for streaming C++ processing.}
  \item{seed}{Optional seed.}
  \item{warn}{Logical; emit design warnings for very low cluster counts (< 6) or low overlap (< 0.15).}
  \item{pool_method}{\code{"design"} (default) uses deterministic within-clade environmental precision weights and a pivotal design-weighted heterogeneity statistic; \code{"ivw"} uses inverse-variance weights.}
  \item{cov_method}{\code{"cr3"} (default) applies score-space leave-one-cluster-out leverage adjustment; \code{"cr1"} uses standard CR1.}
  \item{exact_reproj}{Logical (default \code{TRUE}); re-projects nuisance basis \code{U} onto wild-multiplied scores inside every bootstrap draw.}
  \item{exact_enum}{Logical (default \code{TRUE}); performs exact Rademacher enumeration when total clusters across clades <= 12 (up to 4,096 states).}
  \item{calibrate}{Calibration mode: \code{"none"}, \code{"gc"} (median statistic-scale GC), \code{"trimmed_gc"} (masks raw p < 0.05 candidates before computing lambda), or \code{"ldsc_gc"} (LD-score regression intercept).}
  \item{ld_scores}{Optional numeric vector of per-SNP LD scores (length \code{ncol(G)}) used when \code{calibrate = "ldsc_gc"}.}
  \item{n_threads}{Number of OpenMP threads (default 2L).}
}
\value{
A data frame with one row per SNP containing \code{T2_fe}, \code{Q_het},
\code{max_clade_W}, asymptotic p-values (\code{p_fe_cr1}, \code{p_het_cr1},
\code{p_single_cr1}), bootstrap p-values (\code{p_fe_wcb_*}, \code{p_het_wcb_*},
\code{p_single_wcb_*}), and calibrated p-values (\code{*_wcb_gc}) when
\code{calibrate != "none"}. For \code{q = 2}, marginal 1-df columns
(\code{T2_fe1}, \code{T2_fe2}, \code{p_fe1_*}, \code{p_fe2_*}) and the max-t
joint statistic (\code{T2_max_t}, \code{p_maxt_wcb_*}) are also returned.
Diagnostics are attached in \code{attr(, "wcb")}.
}
\examples{
\donttest{
set.seed(1)
n <- 160; clade <- rep(c("A","B"), each = n / 2); cluster <- paste(clade, rep(1:8, length.out = n))
E <- matrix(rnorm(n), n, 1); G <- matrix(rnorm(n * 20), n, 20)
res <- idacco_wcb(G, E, clade, cluster, B = 49L, seed = 2, n_threads = 1L)
head(res[, c("snp", "p_fe_wcb_pooled", "p_het_wcb_pooled", "p_single_wcb_pooled")])
}
}
