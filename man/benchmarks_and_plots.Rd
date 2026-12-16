\name{simulate_scenario_suite}
\alias{simulate_scenario_suite}
\alias{run_baseline_lfmm2}
\alias{run_baseline_prda}
\alias{run_baseline_pop_gls}
\alias{evaluate_scenario_benchmark}
\alias{plot_idacco_manhattan}
\alias{plot_identifiability_diag}
\alias{plot_equivalence_ucb}
\alias{plot_demographic_sensitivity}
\alias{plot_calibration_reliability}
\title{Scenarios A-H Simulation Suite, Baselines, and Diagnostic Plots}
\description{
Simulates controlled demographic-environmental scenarios A through H, wraps
official (when installed) or explicitly labeled approximate baselines, evaluates
expanded metrics, and produces diagnostic plots for Stages 3, 5, and 6.
}
\usage{
simulate_scenario_suite(scenario = c("A", "B", "C", "D", "E", "F", "G", "H"),
                        n_clades = 3L, n_per_clade = 140L, n_snp = 600L,
                        n_signal = 24L, beta_mag = 0.50, out_dir = NULL,
                        seed = 2026L)

run_baseline_lfmm2(G, E, K_lat = 3L)

run_baseline_prda(G, E, K_cond = NULL)

run_baseline_pop_gls(G_raw, E, clades)

evaluate_scenario_benchmark(scenarios = c("A", "B", "C", "D", "E", "F", "G", "H"),
                            n_rep = 5L, ortho_method = c("fwl", "dml_krr"),
                            delta_equiv = 0.45, n_threads = 2L)

plot_idacco_manhattan(res, p_col = "p_re", main = "idacco: 6-Class GEA Scan")

plot_identifiability_diag(res)

plot_equivalence_ucb(res)

plot_demographic_sensitivity(sens_res)

plot_calibration_reliability(cal_obj)
}
\arguments{
\item{scenario}{Scenario letter A through H.}
\item{n_clades}{Number of clades.}
\item{n_per_clade}{Individuals per clade.}
\item{n_snp}{Number of SNPs.}
\item{n_signal}{Number of true signal SNPs.}
\item{beta_mag}{Environmental effect magnitude.}
\item{out_dir}{Optional export directory.}
\item{seed}{Random seed.}
\item{G}{Scaled genotype matrix.}
\item{E}{Environmental matrix.}
\item{K_lat}{Latent factors.}
\item{K_cond}{Conditioning matrix.}
\item{G_raw}{Unscaled dosage matrix.}
\item{clades}{Clade factor.}
\item{scenarios}{Vector of scenario letters.}
\item{n_rep}{Replicates per scenario.}
\item{ortho_method}{\code{"fwl"} or \code{"dml_krr"}.}
\item{delta_equiv}{Biological equivalence tolerance.}
\item{n_threads}{OpenMP threads (default 2L).}
\item{res}{idacco_res object.}
\item{p_col}{P-value column name.}
\item{main}{Plot title.}
\item{sens_res}{Output from idacco_sensitivity.}
\item{cal_obj}{Output from calibrate_art_score.}
}
\value{
A simulation data list for \code{simulate_scenario_suite}, a p-value/engine list
for the baseline wrappers, a benchmark summary data frame for
\code{evaluate_scenario_benchmark}, or base R diagnostic plots for the plotting
helpers.
}
