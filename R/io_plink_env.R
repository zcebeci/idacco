#' Read PLINK Binary Fileset (.bed / .bim / .fam)
#'
#' Reads PLINK 1.9 SNP-major binary genotype data via OpenMP with exact file-size
#' verification, duplicate-IID checking, explicit A1 allele dosage coding
#' (00 -> 2 A1, 10 -> 1 A1, 11 -> 0 A1, 01 -> NA), and optional retention of
#' unscaled 0/1/2/NA genotypes (\code{G_raw}).
#'
#' @param bfile Character string specifying the PLINK prefix (without .bed/.bim/.fam).
#' @param maf_min Minimum minor allele frequency threshold (default = 0.01).
#' @param geno_max Maximum missingness rate per SNP (default = 0.10).
#' @param scale_geno Logical; standardize A1 dosages by binomial SD (default = TRUE).
#' @param keep_raw Logical; retain unscaled 0/1/2/NA dosage matrix (default = TRUE).
#' @param n_threads Number of OpenMP threads (default = 2L).
#' @export
read_plink_bed <- function(
    bfile, maf_min = 0.01, geno_max = 0.10, scale_geno = TRUE, keep_raw = TRUE, n_threads = 2L
) {
  if (!is.character(bfile) || length(bfile) != 1L || !nzchar(bfile)) stop("Invalid 'bfile' argument.")
  bed_file <- paste0(bfile, ".bed")
  bim_file <- paste0(bfile, ".bim")
  fam_file <- paste0(bfile, ".fam")
  if (!file.exists(bed_file)) stop("PLINK .bed file not found: ", bed_file)
  if (!file.exists(bim_file)) stop("PLINK .bim file not found: ", bim_file)
  if (!file.exists(fam_file)) stop("PLINK .fam file not found: ", fam_file)

  fam <- utils::read.table(fam_file, header = FALSE, stringsAsFactors = FALSE,
                           col.names = c("FID", "IID", "PAT", "MAT", "SEX", "PHENOTYPE"))
  bim <- utils::read.table(bim_file, header = FALSE, stringsAsFactors = FALSE,
                           col.names = c("CHR", "SNP", "CM", "BP", "A1", "A2"))
  if (nrow(fam) == 0L || nrow(bim) == 0L) stop(".fam or .bim file is empty.")
  if (any(is.na(fam$IID)) || anyDuplicated(as.character(fam$IID)) > 0L) {
    stop("Missing or duplicate IIDs found in PLINK .fam file.")
  }
  if (anyDuplicated(as.character(bim$SNP)) > 0L) {
    bim$SNP <- make.unique(as.character(bim$SNP))
  }

  res_c <- .Call(
    "C_idacco_read_bed",
    normalizePath(bed_file, mustWork = TRUE),
    as.integer(nrow(fam)), as.integer(nrow(bim)),
    as.double(maf_min), as.double(geno_max),
    as.logical(scale_geno), as.logical(keep_raw), as.integer(n_threads)
  )

  G <- res_c$G
  rownames(G) <- as.character(fam$IID)
  bim_kept <- bim[res_c$kept_idx, , drop = FALSE]
  rownames(bim_kept) <- NULL
  bim_kept$AF_A1   <- res_c$af_a1
  bim_kept$MAF     <- res_c$maf
  bim_kept$MISSING <- res_c$missing_rate
  colnames(G) <- bim_kept$SNP

  G_raw <- res_c$G_raw
  if (!is.null(G_raw)) {
    rownames(G_raw) <- as.character(fam$IID)
    colnames(G_raw) <- bim_kept$SNP
  }
  if (sum(bim_kept$MISSING > 0.05) > 0L) {
    warning("Some SNPs have > 5% missing genotypes; mean imputation may slightly attenuate variance.")
  }
  list(G = G, G_raw = G_raw, fam = fam, bim = bim_kept)
}

#' Write PLINK Binary Fileset (.bed / .bim / .fam)
#'
#' Strictly encodes unscaled A1 dosages in {0, 1, 2, NA} into PLINK 1.9 SNP-major binary format.
#'
#' @param bfile Output PLINK prefix.
#' @param G Dosage matrix (n x p) with entries strictly in {0, 1, 2, NA}.
#' @param fam Optional .fam data frame.
#' @param bim Optional .bim data frame.
#' @export
write_plink_bed <- function(bfile, G, fam = NULL, bim = NULL) {
  if (!is.matrix(G)) G <- as.matrix(G)
  storage.mode(G) <- "double"
  n <- nrow(G); p <- ncol(G)
  if (n == 0L || p == 0L) stop("Genotype matrix cannot be empty.")
  non_na <- G[!is.na(G)]
  if (any(!is.finite(non_na)) || any(!(non_na %in% c(0, 1, 2)))) {
    stop("write_plink_bed() only accepts 0, 1, 2, or NA values.")
  }
  if (is.null(fam)) {
    iids <- if (!is.null(rownames(G))) rownames(G) else sprintf("IID%04d", seq_len(n))
    fam <- data.frame(FID = "POP01", IID = iids, PAT = 0L, MAT = 0L, SEX = 1L, PHENOTYPE = -9L, stringsAsFactors = FALSE)
  }
  if (is.null(bim)) {
    snp_ids <- if (!is.null(colnames(G))) colnames(G) else sprintf("SNP%05d", seq_len(p))
    bim <- data.frame(CHR = 1L, SNP = snp_ids, CM = 0.0, BP = seq_len(p) * 10000L, A1 = "A", A2 = "G", stringsAsFactors = FALSE)
  }
  utils::write.table(fam[, c("FID", "IID", "PAT", "MAT", "SEX", "PHENOTYPE")],
                     file = paste0(bfile, ".fam"), quote = FALSE, sep = "\t", row.names = FALSE, col.names = FALSE)
  utils::write.table(bim[, c("CHR", "SNP", "CM", "BP", "A1", "A2")],
                     file = paste0(bfile, ".bim"), quote = FALSE, sep = "\t", row.names = FALSE, col.names = FALSE)
  .Call("C_idacco_write_bed", paste0(bfile, ".bed"), G)
  invisible(bfile)
}

#' Read Environmental Data File (EnvironmentData.dat)
#'
#' Reads individual-level environmental data where column 1 is individual \code{IID}.
#' Standardizes environmental predictors globally once to a common reference scale D
#' (storing \code{env_center} and \code{env_scale}) so cross-clade effect sizes and
#' equivalence tolerances \eqn{\delta} remain directly comparable across clades.
#'
#' @param file Path to EnvironmentData.dat (default = "EnvironmentData.dat").
#' @param iid_col Individual ID column index (default = 1L).
#' @param coord_cols Optional coordinate column names (e.g., c("LON", "LAT")).
#' @param cluster_col Optional herd/farm/cluster column name.
#' @param standardize Logical; standardize environmental predictors globally (default = TRUE).
#' @param header Logical; whether header row is present (default = TRUE).
#' @param sep Field separator (default = "").
#' @export
read_env_data <- function(
    file = "EnvironmentData.dat",
    iid_col = 1L,
    coord_cols = NULL,
    cluster_col = NULL,
    standardize = TRUE,
    header = TRUE,
    sep = ""
) {
  if (!file.exists(file)) stop("Environmental data file not found: ", file)
  df <- utils::read.table(file, header = header, sep = sep, stringsAsFactors = FALSE, check.names = FALSE)
  if (ncol(df) < 2L) stop("EnvironmentData.dat must contain at least 2 columns (column 1 = IID).")

  iid <- as.character(df[[iid_col]])
  if (any(is.na(iid)) || anyDuplicated(iid) > 0L) stop("Missing or duplicate IIDs found in EnvironmentData.dat.")

  other_cols <- setdiff(colnames(df), colnames(df)[iid_col])
  coords <- NULL
  if (!is.null(coord_cols)) {
    if (any(!(coord_cols %in% other_cols))) stop("Coordinate columns not found.")
    coords <- as.matrix(df[, coord_cols, drop = FALSE])
    storage.mode(coords) <- "double"
    if (any(!is.finite(coords))) stop("Coordinates contain NaN, Inf, or NA values.")
    rownames(coords) <- iid
    other_cols <- setdiff(other_cols, coord_cols)
  }

  clusters <- NULL
  if (!is.null(cluster_col)) {
    if (!(cluster_col %in% other_cols)) stop("Cluster column not found: ", cluster_col)
    clusters <- as.character(df[[cluster_col]])
    names(clusters) <- iid
    other_cols <- setdiff(other_cols, cluster_col)
  }

  env_sub <- df[, other_cols, drop = FALSE]
  num_mask <- vapply(env_sub, is.numeric, logical(1))
  env_sub <- env_sub[, num_mask, drop = FALSE]
  if (ncol(env_sub) == 0L) stop("No numeric environmental variables found.")

  E <- as.matrix(env_sub)
  storage.mode(E) <- "double"
  if (any(is.infinite(E))) stop("Infinite values detected in environmental data.")
  sentinels <- c(-9999, -999, -99999, 9999, 99999)
  sent_hits <- vapply(seq_len(ncol(E)), function(k) sum(E[, k] %in% sentinels, na.rm = TRUE), integer(1L))
  if (any(sent_hits > 0L)) {
    bad_cols <- paste0(colnames(E)[sent_hits > 0L], " (n=", sent_hits[sent_hits > 0L], ")", collapse = ", ")
    warning("Possible missing-value sentinel code (-9999/-999/9999) detected in environmental data: ", bad_cols,
            ". Replace sentinel values with NA before analysis.", call. = FALSE)
  }
  rownames(E) <- iid

  means <- colMeans(E, na.rm = TRUE)
  sds <- apply(E, 2L, stats::sd, na.rm = TRUE)
  zero_v <- is.na(sds) | sds < 1e-10
  if (any(zero_v)) {
    warning("Zero-variance environmental variables were removed.")
    E <- E[, !zero_v, drop = FALSE]
    means <- means[!zero_v]; sds <- sds[!zero_v]
  }
  if (standardize) {
    for (k in seq_len(ncol(E))) E[, k] <- (E[, k] - means[k]) / sds[k]
  }
  list(iid = iid, E = E, env_center = means, env_scale = sds,
       coords = coords, clusters = clusters, raw = df)
}
