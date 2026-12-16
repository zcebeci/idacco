\name{idacco_prep}
\alias{idacco_prep}
\alias{ld_prune_snps}
\alias{compute_dbmem}
\alias{compute_grm_pcs}
\alias{compute_loco_pcs}
\title{Stage 1: Demographic Representation, LOCO PCA, GRM, and Geodesic dbMEM}
\description{
Constructs LD-pruned neutral panels, Leave-One-Chromosome-Out demographic PCs,
kinship GRM eigenvectors, geodesic Haversine dbMEMs, and aligned data objects on
a common global environmental reference scale.
}
\usage{
ld_prune_snps(G, bim, r2_max = 0.20, window_snps = 25L, maf_min = 0.05)

compute_dbmem(coords, coord_type = c("lonlat", "euclidean"),
              dbmem_method = c("dray_quadratic", "pcnm"), max_mem = 6L)

compute_grm_pcs(G, neutral_idx = NULL, n_kin_pcs = 8L)

compute_loco_pcs(G, bim, neutral_idx = NULL, n_pcs = 4L)

idacco_prep(bfile = NULL, env_file = "EnvironmentData.dat", G = NULL,
            G_raw = NULL, fam = NULL, bim = NULL, env_df = NULL,
            coord_cols = NULL, coord_type = c("lonlat", "euclidean"),
            cluster_col = NULL, cluster_id = NULL, clades = NULL,
            k_clades = 4L, neutral_snps = NULL, ld_prune = TRUE,
            r2_max = 0.20, use_loco = TRUE, n_pcs = 4L, n_kin_pcs = 6L,
            tech_covs = NULL, maf_min = 0.01, geno_max = 0.10,
            n_threads = 2L, prune_maf_min = 0.05)
}
\arguments{
\item{G}{Scaled genotype matrix.}
\item{bim}{SNP map with CHR and BP.}
\item{r2_max}{LD pruning r2 ceiling.}
\item{window_snps}{Sliding window width in SNPs.}
\item{maf_min}{Minimum MAF.}
\item{coords}{Coordinate matrix.}
\item{coord_type}{\code{"lonlat"} or \code{"euclidean"}.}
\item{dbmem_method}{\code{"dray_quadratic"} or \code{"pcnm"}.}
\item{max_mem}{Max positive spatial eigenvectors.}
\item{neutral_idx}{Neutral SNP indices.}
\item{n_kin_pcs}{Leading global neutral kinship GRM eigenvectors (computed across all neutral SNPs, not leave-one-chromosome-out).}
\item{n_pcs}{Demographic PCs.}
\item{bfile}{PLINK prefix.}
\item{env_file}{EnvironmentData.dat path.}
\item{G_raw}{Unscaled 0/1/2/NA dosage matrix.}
\item{fam}{Sample .fam metadata.}
\item{env_df}{Optional environmental data frame.}
\item{coord_cols}{Coordinate column names.}
\item{cluster_col}{Optional sampling-site, subpopulation, herd, or cluster column name in env file.}
\item{cluster_id}{Optional cluster vector.}
\item{clades}{Optional genetic clade, evolutionary lineage, phylogroup, or breed vector.}
\item{k_clades}{Clades to infer if NULL.}
\item{neutral_snps}{Optional neutral SNP IDs.}
\item{ld_prune}{Apply LD pruning.}
\item{use_loco}{Compute LOCO demographic PCs.}
\item{tech_covs}{Optional technical covariates.}
\item{geno_max}{Maximum missingness.}
\item{n_threads}{OpenMP threads (default 2L).}
\item{prune_maf_min}{Minimum MAF passed to \code{ld_prune_snps()} for neutral SNP selection (default 0.05).}
}
\value{
An object of class \code{"idacco_prep"} for \code{idacco_prep}, selected SNP indices for
\code{ld_prune_snps}, or numeric eigenvector/spatial matrices and lists for the
covariate helpers.
}
