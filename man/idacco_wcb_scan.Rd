\name{idacco_wcb_scan}
\alias{idacco_wcb_scan}
\title{Streaming Wild Cluster Bootstrap-t Scan on an idacco_prep Object}
\description{
Applies the \eqn{O(p)}-memory C++17/OpenMP wild cluster bootstrap-t engine
(\code{\link{idacco_wcb}}) chromosome by chromosome to an \code{idacco_prep}
object using LOCO principal components and parsimonious kinship/spatial nuisance
axes. Bootstrap multipliers are shared across chromosomes and the pooled
reference distribution is accumulated in streaming mode without storing
\eqn{B \times p} matrices.
}
\usage{
idacco_wcb_scan(prep, env = NULL, clades = NULL, n_nuisance_pcs = 3L,
                n_kin_pcs = 2L, n_dbmem = 0L, B = 99L,
                method = c("pooled", "locus", "both"), webb_below = 12L,
                min_clusters = 3L, block = 2000L, seed = NULL, verbose = TRUE,
                calibrate = c("none", "gc", "trimmed_gc", "ldsc_gc"),
                warn = TRUE,
                pool_method = c("design", "ivw"),
                cov_method = c("cr3", "cr1"),
                exact_reproj = TRUE,
                exact_enum = TRUE,
                ld_scores = NULL,
                n_threads = 2L)
}
\arguments{
  \item{prep}{An \code{idacco_prep} object with \code{cluster_id} (clusters nested in clades).}
  \item{env}{Optional environment columns to use (q <= 2).}
  \item{clades}{Optional clades to keep. Clades with fewer than \code{min_clusters} clusters are dropped with a message.}
  \item{n_nuisance_pcs}{Number of LOCO (or global) PCs used as nuisance.}
  \item{n_kin_pcs}{Cap on kinship eigenvectors from \code{prep$kinship_pcs} (default \code{2L}).}
  \item{n_dbmem}{Cap on spatial dbMEM axes from \code{prep$spatial_dbmem} (default \code{0L}).}
  \item{B, method, webb_below, min_clusters, block, seed, warn, pool_method, cov_method, exact_reproj, exact_enum, n_threads}{See \code{\link{idacco_wcb}}.}
  \item{verbose}{Print per-chromosome progress.}
  \item{calibrate}{Calibration method: \code{"none"}, \code{"gc"} (median statistic-scale GC), \code{"trimmed_gc"} (masks raw p < 0.05 loci before lambda estimation to preserve polygenic signal), or \code{"ldsc_gc"} (LD-score regression intercept, auto-computing local LD scores from \code{prep} when \code{ld_scores} is \code{NULL}).}
  \item{ld_scores}{Optional numeric vector of per-SNP LD scores for \code{calibrate = "ldsc_gc"}.}
}
\value{A data frame as for \code{idacco_wcb()} plus \code{CHR}; settings, inflation factors (\code{fe_lambda}, \code{het_lambda}, \code{single_lambda}), and worst-case chromosome diagnostics are stored in \code{attr(, "wcb")}.}
