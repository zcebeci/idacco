\name{idacco_wcb_ortho_env}
\alias{idacco_wcb_ortho_env}
\title{Clade-Conditional Environmental Orthogonalization for WCB Scans}
\description{
Constructs orthogonalized environmental predictors within clades to avoid collinearity-induced
power loss in \code{\link{idacco_wcb}} and \code{\link{idacco_wcb_scan}}.
}
\usage{
idacco_wcb_ortho_env(E, clade, method = c("pc1", "residualize"))
}
\arguments{
  \item{E}{Numeric environmental matrix or data frame (individuals x variables, at least 2 columns).}
  \item{clade}{Clade label per individual.}
  \item{method}{\code{"pc1"} returns the clade-centered standardized first principal component (\code{n x 1}) for a \code{q = 1} composite gradient scan; \code{"residualize"} applies within-clade Gram-Schmidt orthogonalization so subsequent columns are orthogonal to column 1 inside each clade.}
}
\value{A numeric matrix with row names preserved and diagnostic attributes (\code{var_explained} or \code{method}).}
