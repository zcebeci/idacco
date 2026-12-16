\name{io_plink_env}
\alias{read_plink_bed}
\alias{write_plink_bed}
\alias{read_env_data}
\title{
PLINK Binary Genotype and Environmental Data Input/Output
}
\description{
Functions to read and write PLINK 1.9 binary genotype files (\code{.bed}, \code{.bim}, \code{.fam})
and load individual- or cluster-level environmental covariates and coordinates.
}
\usage{
read_plink_bed(bfile, maf_min = 0.01, geno_max = 0.10, scale_geno = TRUE,
               keep_raw = TRUE, n_threads = 2L)

write_plink_bed(bfile, G, fam = NULL, bim = NULL)

read_env_data(file = "EnvironmentData.dat", iid_col = 1L, coord_cols = NULL,
              cluster_col = NULL, standardize = TRUE, header = TRUE, sep = "")
}
\arguments{
\item{bfile}{Path prefix (without extension) for PLINK binary files.}
\item{maf_min}{Minimum minor allele frequency threshold.}
\item{geno_max}{Maximum missing-genotype proportion per marker.}
\item{scale_geno}{Logical; if \code{TRUE}, mean-impute and standardize allele dosages.}
\item{keep_raw}{Logical; if \code{TRUE}, retain raw/imputed genotype matrix.}
\item{n_threads}{Number of OpenMP threads.}
\item{G}{Numeric genotype dosage matrix (individuals in rows, markers in columns).}
\item{fam}{Optional PLINK \code{.fam} data frame.}
\item{bim}{Optional PLINK \code{.bim} data frame.}
\item{file}{Path to environmental data table.}
\item{iid_col}{Column index or name giving individual IDs.}
\item{coord_cols}{Optional character or integer vector of coordinate columns.}
\item{cluster_col}{Optional column index or name giving sampling cluster IDs.}
\item{standardize}{Logical; if \code{TRUE}, standardize environmental columns.}
\item{header}{Logical; whether the environmental file has a header row.}
\item{sep}{Field separator passed to \code{\link[utils]{read.table}}.}
}
\value{
\code{read_plink_bed} returns a list containing standardized and/or raw genotype matrices along with
\code{fam} and \code{bim} data frames; \code{write_plink_bed} invisibly returns the output prefix;
\code{read_env_data} returns a cleaned environmental data frame with standardized numeric predictors.
}
\seealso{
\code{\link{idacco_prep}}, \code{\link{idacco_scan}}
}
