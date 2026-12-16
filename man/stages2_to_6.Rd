\name{idacco_scan}
\alias{idacco_scan}
\alias{idacco_sensitivity}
\alias{idacco_prioritize}
\alias{estimate_art_score}
\alias{calibrate_art_score}
\title{Stages 2-6: Orthogonal GEA, Identifiability, Max-Norm Equivalence, Resampling, and Sensitivity}
\description{
Performs clade-conditional SVD-FWL or strict fold-internal Group K-Fold KRR-DML,
unclamped identifiability diagnostics, HC1/CR1/IF sandwich covariance,
DerSimonian-Laird meta-inference, Simultaneous Max-Norm Bootstrap Equivalence
Bounds, mode-matched resampling (true Freedman-Lane or Wild/Cluster-Wild
Multiplier Bootstrap), clade- and meta-level demographic sensitivity, and
decoupled artificial-selection biological triage.
}
\usage{
idacco_scan(prep = NULL, G = NULL, E = NULL, clades = NULL, demo_pcs = NULL,
            spatial_dbmem = NULL, kinship_pcs = NULL, tech_covs = NULL,
            cluster_id = NULL, use_loco = TRUE, ortho_method = c("fwl", "dml_krr"),
            n_folds = 5L, dml_lambda = 2.5, small_sample_dml = FALSE,
            min_clusters = 5L, strict_clusters = FALSE, include_weak_clades = TRUE,
            min_overlap = 0.05, min_eig = 0.02, max_cond = 1e4,
            delta_equiv = 0.45, alpha_equiv = 0.05, n_boot_equiv = 500L,
            equiv_method = c("pairwise_iut", "max_norm_ucb"),
            resampling = c("none", "auto", "freedman_lane", "multiplier"),
            n_resamp = 0L, n_re_boot = 0L, use_parametric_re_boot_for_class = FALSE,
            local_cal = FALSE, window_snps = 60L, fdr_method = c("BH", "BY"),
            fdr_thresh = 0.05,
            seed = 2026L, n_threads = 2L, small_sample_t = FALSE,
            het_method = c("chisq", "gc", "f"),
            t_df = c("clade", "cluster"),
            cov_method = c("hc1_cr1", "hc3_cr3"),
            clade_ref = c("f", "chisq"))

idacco_sensitivity(prep,
                   models = c("pca_fwl", "pca_dbmem_fwl",
                              "pca_dbmem_kin_fwl", "pca_dbmem_dml"),
                   dml_lambda = 2.5, rel_r_thresh = 0.35, n_threads = 2L)

idacco_prioritize(scan_res, prep, sens_res = NULL, qtl_regions = NULL,
                  window_bp = 500000, art_thresh = 0.5, n_threads = 2L)

estimate_art_score(G, bim, G_raw = NULL, qtl_regions = NULL, window_bp = 500000,
                   ld_weight = c("uniform", "linear_decay", "distance_boost"),
                   use_eld = TRUE, use_fis = TRUE, use_qtl = TRUE, n_threads = 2L)

calibrate_art_score(scores, labels, n_bins = 10L)
}
\arguments{
\item{prep}{idacco_prep object.}
\item{G}{Scaled genotype matrix.}
\item{E}{Environmental matrix.}
\item{clades}{Clade vector.}
\item{demo_pcs}{Demographic PCs.}
\item{spatial_dbmem}{Spatial dbMEMs.}
\item{kinship_pcs}{Kinship PCs.}
\item{tech_covs}{Technical covariates.}
\item{cluster_id}{Cluster vector for Group K-Fold DML and CR1 covariance.}
\item{use_loco}{Use LOCO PCs.}
\item{ortho_method}{\code{"fwl"} or \code{"dml_krr"}.}
\item{n_folds}{Cross-fitting folds.}
\item{dml_lambda}{KRR-DML ridge penalty.}
\item{small_sample_dml}{Finite-sample HC correction in DML.}
\item{min_clusters}{Minimum clusters per clade for CR1.}
\item{strict_clusters}{Mark low-cluster clades not_estimable instead of HC fallback.}
\item{include_weak_clades}{Include weakly_identifiable clades in meta-inference.}
\item{min_overlap}{Minimum residual environmental overlap/ratio.}
\item{min_eig}{Minimum J_c eigenvalue.}
\item{max_cond}{Maximum J_c condition number.}
\item{delta_equiv}{Pre-specified biological equivalence margin in SD units.}
\item{alpha_equiv}{Equivalence significance level.}
\item{n_boot_equiv}{Simultaneous Max-Norm / multivariate IUT bootstrap draws.}
\item{equiv_method}{Equivalence testing method: \code{"pairwise_iut"} (default) or \code{"max_norm_ucb"}.}
\item{resampling}{\code{"none"}, \code{"auto"}, \code{"freedman_lane"}, or \code{"multiplier"}.}
\item{n_resamp}{Resampling replicate count.}
\item{n_re_boot}{Parametric random-effects bootstrap replicate count (independent of n_resamp).}
\item{use_parametric_re_boot_for_class}{Use parametric RE bootstrap p_re_param_boot for classification.}
\item{local_cal}{Compute optional chromosome-bounded local-lambda calibrated p_re_cal.}
\item{window_snps}{Local calibration window width.}
\item{fdr_method}{FDR adjustment method: \code{"BH"} or \code{"BY"}.}
\item{fdr_thresh}{FDR threshold.}
\item{rel_r_thresh}{Exploratory relative instability threshold for Robust_Flag.}
\item{art_thresh}{Artificial-selection score threshold.}
\item{seed}{Deterministic seed.}
\item{n_threads}{OpenMP threads (default 2L).}
\item{het_method}{Reference for the heterogeneity p-value \code{p_het}: \code{"chisq"} (default), \code{"gc"} (genomic-control rescaling by the median inflation of Q_het; assumes most loci are homogeneous; the factor is returned as \code{het_lambda}) or \code{"f"} (Q/df referred to an F distribution with min(clusters-1) denominator df). Opt-in; not validated for the default workflow.}
\item{cov_method}{Within-clade sandwich covariance estimator: \code{"hc1_cr1"} (default, HC1/CR1) or \code{"hc3_cr3"} (leverage-adjusted HC3 for individual-level designs and score-space leave-one-cluster-out bias-reduced CR3 for clustered designs, including shared-cluster cross-clade blocks).}
\item{clade_ref}{Reference distribution for the single-clade screening test \code{min_clade_p}: \code{"f"} (default, finite-sample approximate per-clade F(q, nu_c) using clade df G_c - 1 or dof_c) or \code{"chisq"} (asymptotic chi-square).}
\item{t_df}{Only used with \code{small_sample_t = TRUE}. \code{"clade"} (default) refers the Wald statistics to F(q, C_est - 1); \code{"cluster"} (opt-in, experimental) uses a pooled cluster df, the sum over estimable clades of (G_c - 1), for the fixed- and random-effects tests (equal-weight Welch-Satterthwaite approximation; clades without enough clusters contribute 0). Not yet validated; see the v0.2 prototype scripts.}
\item{small_sample_t}{Logical (default \code{FALSE}). Note: the heterogeneity p-value \code{p_het} is always chi-square and is not affected; with few clusters per clade it is anti-conservative (see inst/METHODS.md). If \code{TRUE}, small-sample references are used: the scalar TOST uses a Student t with \eqn{\min(G_c - 1)} (CR1 clades) or residual degrees of freedom; the confidence-ellipsoid IUT uses \eqn{P(q F_{q,\nu} \ge T_{\min})}; the random-effects Wald statistic receives a Hartung-Knapp-type inflation \eqn{\max\{1, Q_{RE}/((C_{est}-1)q)\}} and is referred to \eqn{F(q, C_{est}-1)}; and the single-clade screen uses \eqn{F(q, G_{\min}-1)}. With few estimable clades this is conservative.}
\item{models}{Demographic nuisance model family.}
\item{scan_res}{idacco_res object.}
\item{sens_res}{Output from idacco_sensitivity.}
\item{qtl_regions}{Optional production QTL intervals.}
\item{window_bp}{Window radius in bp.}
\item{bim}{SNP map.}
\item{G_raw}{Unscaled 0/1/2/NA dosage matrix.}
\item{ld_weight}{LD distance weighting.}
\item{use_eld}{Include E-LD.}
\item{use_fis}{Include F_IS.}
\item{use_qtl}{Include QTL overlap.}
\item{scores}{Heuristic scores.}
\item{labels}{Binary labels.}
\item{n_bins}{Reliability bins.}
}
\value{
An \code{"idacco_res"} object from \code{idacco_scan}, a sensitivity summary list from
\code{idacco_sensitivity}, a prioritized data frame from \code{idacco_prioritize}, a score
data frame from \code{estimate_art_score}, or calibration metrics from
\code{calibrate_art_score}.
}
