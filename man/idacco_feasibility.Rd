\name{idacco_feasibility}
\alias{idacco_feasibility}
\alias{print.idacco_feasibility}
\title{Design Feasibility Diagnostics: Minimum Detectable Effects and Equivalence Margins}
\description{
Identifiability asks whether an environmental effect can be estimated within a clade; feasibility
asks how large an effect must be to be detected and how small the equivalence margin
\code{delta_equiv} can be before equivalence between two clades can never be established.
The function runs the clade-conditional scan on a random sample of SNPs and uses the robust
empirical spread (MAD) of the clade-specific slope estimates across SNPs as the effective standard
error of each clade, in the same units as \code{delta_equiv}.
}
\usage{
idacco_feasibility(prep = NULL, G = NULL, E = NULL, clades = NULL, cluster_id = NULL,
                   n_snp = 500L, delta_equiv = 0.45, alpha = 0.05, power = 0.8,
                   seed = 2026L, n_threads = 2L, small_cluster_thresh = 15L, ...)
\method{print}{idacco_feasibility}(x, ...)
}
\arguments{
  \item{prep}{Output of \code{idacco_prep()}, or \code{NULL} to supply \code{G}, \code{E} and \code{clades} directly.}
  \item{G, E, clades, cluster_id}{Matrix inputs used when \code{prep} is \code{NULL}.}
  \item{n_snp}{Number of SNPs sampled for the empirical-null standard errors.}
  \item{delta_equiv}{Equivalence margin to be assessed.}
  \item{alpha}{Two-sided level for detection and one-sided level for equivalence.}
  \item{power}{Target power.}
  \item{seed}{Random seed.}
  \item{n_threads}{Number of OpenMP threads (default 2L).}
  \item{small_cluster_thresh}{Clades with fewer clusters trigger a warning that the heterogeneity statistic (\code{p_het}) is anti-conservative.}
  \item{...}{Further arguments passed to \code{idacco_scan()}; for the print method, ignored.}
  \item{x}{An object of class \code{idacco_feasibility}.}
}
\value{
A list of class \code{idacco_feasibility} with \code{clade} (per clade and environmental variable:
overlap, standard-error inflation \eqn{1/\sqrt{overlap}}, empirical-null standard error and minimum
detectable effect), \code{pooled} (inverse-variance pooled standard error and minimum detectable effect of
the random-effects mean test, assuming homogeneous independent clades), \code{pairs} (per clade pair: smallest equivalence margin that can be established
at the target power and whether \code{delta_equiv} is feasible) and \code{summary}.
}
\details{
The empirical-null standard error includes the effects of nuisance adjustment, cluster dependence and
residual structure, and is conservative when a few sampled SNPs carry real signals. The minimum
detectable effect is \eqn{(z_{1-\alpha/2} + z_{power})\,SE}. The smallest feasible equivalence margin
for a clade pair is \eqn{(z_{1-\alpha} + z_{(1+power)/2})\sqrt{\lambda_{\max}(\Sigma_1 + \Sigma_2)}},
assuming independent clades and a true difference of zero.
}
