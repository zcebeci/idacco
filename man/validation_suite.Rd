\name{validate_type1_calibration}
\alias{validate_type1_calibration}
\alias{validate_equivalence_coverage}
\alias{validate_dml_lambda}
\title{Calibration, Equivalence Coverage, and KRR-DML Regularization Validation Suite}
\description{
Provides multi-replicate statistical validation routines for Type I error calibration
(with exact binomial 95\% CIs and p-value correlations), exact-scale Simultaneous
Max-Norm UCB equivalence coverage (under both analytical linear-Gaussian and
binomial-logit DGPs), and KRR-DML regularization sensitivity with full out-of-fold
R-squared distributions.
}
\usage{
validate_type1_calibration(clade_counts = c(3L, 5L, 8L), n_rep = 100L,
                           n_per_clade = 100L, n_snp = 200L,
                           ortho_method = c("fwl", "dml_krr"), dml_lambda = 2.5,
                           n_resamp = 99L, n_re_boot = 200L, alpha = 0.05,
                           seed = 2026L, n_threads = 2L)

validate_equivalence_coverage(dgp = c("linear_gaussian", "binomial_logit"),
                              true_deltas = c(0.0, 0.45, 0.80), n_rep = 100L,
                              n_clades = 4L, n_per_clade = 200L, n_snp = 20L,
                              delta_equiv = 0.45, alpha_equiv = 0.05,
                              n_boot_equiv = 1000L, shared_cluster_sd = 0.0,
                              n_shared_clusters = 20L, seed = 2026L, n_threads = 2L)

validate_dml_lambda(lambdas = c(0.1, 1.0, 2.5, 5.0), n_rep = 20L,
                    n_clades = 4L, n_per_clade = 120L, n_snp = 200L,
                    n_signal = 20L, seed = 2026L, n_threads = 2L)
}
\arguments{
\item{clade_counts}{Integer vector of clade counts to evaluate.}
\item{n_rep}{Number of independent simulation replicates.}
\item{n_per_clade}{Individuals per clade.}
\item{n_snp}{Number of SNPs per replicate.}
\item{ortho_method}{\code{"fwl"} or \code{"dml_krr"}.}
\item{dml_lambda}{Ridge penalty for KRR-DML.}
\item{n_resamp}{Global-null resampling draws per replicate.}
\item{n_re_boot}{Parametric RE bootstrap draws per replicate.}
\item{alpha}{Nominal Type I error threshold.}
\item{seed}{Base random seed.}
\item{n_threads}{OpenMP threads (default 2L).}
\item{dgp}{\code{"linear_gaussian"} or \code{"binomial_logit"}.}
\item{true_deltas}{True linear-scale max pairwise differences to evaluate.}
\item{n_clades}{Number of genetic clades.}
\item{delta_equiv}{Biological equivalence margin.}
\item{alpha_equiv}{One-sided significance level for UCB.}
\item{n_boot_equiv}{Bootstrap draws for Max-Norm UCB.}
\item{shared_cluster_sd}{SD of shared cross-clade cluster effects for correlated clade estimates.}
\item{n_shared_clusters}{Number of shared clusters when shared_cluster_sd > 0.}
\item{lambdas}{Numeric vector of KRR-DML ridge penalties.}
\item{n_signal}{Number of true signal SNPs per replicate.}
}
\value{
A list with \code{summary} and \code{replicates} for \code{validate_type1_calibration},
or a summary data frame for \code{validate_equivalence_coverage} and
\code{validate_dml_lambda}.
}
