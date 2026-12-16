# idacco 1.0.0 - implementation reference

## Stage 3: identifiability (per clade, per chromosome set)
* E~ = M_K E (FWL) or out-of-fold residual (KRR-DML); E columns centred within clade.
* rho_k = ||e~_k||^2 / ||e_k - mean||^2  (`Overlap_*`; for DML unclamped `CF_ResVarRatio_*`).
* J = E~'E~ / n_c (**per-observation scale**); lambda_min, lambda_max = eigenvalues of J; kappa = lmax/lmin.
* df_c = n_c - r* - q - 1 (FWL; r* = rank of the *centred* K, the -1 is the intercept); df_c = n_c - q - 1 (DML, diagnostic).
* not_estimable: n_c < q+4; clusters supplied and G_c < 2 (or G_c < max(min_clusters,q+2) if strict_clusters);
  df_c < 2; rank(J) < q; min rho < min_overlap (0.05); lambda_min < min_eig (0.02); kappa > max_cond (1e4).
* weakly_identifiable: min rho < 0.15, or kappa > 100, or (DML) max rho > 1.
  (0.15 and 100 are fixed constants.)

## Stage 4: covariance
* B = (E~'E~)^-1, beta_hat = B E~'g~.
* HC1_FWL: phi = n/df;  CR1_cluster: phi = G/(G-1) * (n-1)/df (FWL);  DML: IF_DML phi=1 (G/(G-1) for CR1) or
  small_sample_dml scaling; `HC_fallback_low_clusters` when clusters are supplied but G_c < max(min_clusters, q+2).
* Cross-clade block: C_cc' = sqrt(phi_c phi_c') * B_c [ sum_{g shared} s_cg s_c'g' ] B_c'.
* RE: DL with c_DL = tr(Omega) - tr(W_FE^-1 X' Omega^2 X); Wald chi2_q (no t / Hartung-Knapp correction).
* `min_clade_p = min(1, C_est * P(chi2_q >= max_c W_c))` (Bonferroni over estimable clades), then BH across SNPs.
* `global_lambda = max(1, median(W_RE) / qchisq(0.5, q))` is **reported only**; it is not applied to p_re
  (only `local_cal = TRUE` rescales).

## Stage 5: equivalence
* IUT: p = max over pairs of p_cc'.  q = 1: TOST (normal).  q >= 2: p = P(chi2_q >= T_min),
  T_min = min_{||d||=delta} (d - d_hat)' Sigma^-1 (d - d_hat), and p = 1 if ||d_hat|| >= delta.
  This is a confidence-ellipsoid inclusion test (valid, conservative; the q = 1 TOST corresponds to a 90% interval,
  the q >= 2 test to a 95% joint region).
* Max-norm: UCB = max_pair ||d_hat|| + quantile_{1-alpha}(M), M = max_pair ||z_c - z_c'||, z ~ N(0, V_joint);
  p = (#{M_b >= delta - Delta_hat} + 1)/(B + 1).
* Classes: assoc = q_assoc < thr; het = q_het_fdr < thr;
  clade_consistent = assoc & equiv & !het;  heterogeneous = assoc & het;
  unresolved = assoc & !het & !equiv;  single_clade = !assoc & min_clade_q < thr; else insufficient_evidence.

## KRR-DML kernel (per training fold)
z = columns of K standardised with training mean/SD (sd > 1e-8), r_act active columns,
k(z_i,z_j) = (1/r_act) z_i.z_j + (1/r_act) sum_d exp(-(z_id-z_jd)^2 / (2 s_d^2)) + 0.5 exp(-||z_i-z_j||^2 / (2 s^2)),
s_d^2, s^2 = median pairwise squared distances (floor 1e-4). Ridge lambda = `dml_lambda`; intercept unpenalised
(training-mean centring). Effective df = 1 + tr(K (K + lambda I)^-1), averaged over folds. Group-aware folds by cluster.

## Stage 6: art_score (heuristic ranking index, not a probability)
* ELD_j = weighted mean r^2 between SNP j and neighbours within +/- window_bp on the same chromosome (`ld_weight`).
* fis_win_j = mean F_IS over neighbours within 0.4 * window_bp; F_IS = 1 - Hobs_het / Hexp_het (pooled sample).
* z_ELD = max(0, (ELD - med)/MAD), z_F likewise (MAD scaled 1.4826, floor 1e-6).
* logit = 0.90 (z_ELD - 2.5) + 0.50 (z_F - 2.0);  p_sweep = 1/(1+exp(-logit)).
* art_score = min(0.99, 1 - (1 - p_sweep)(1 - 0.85 q_qtl)); q_qtl = 0 when `use_qtl = FALSE`.
* Tiers (`idacco_prioritize`, `art_thresh = 0.5`): consistent & art < thr & robust -> Tier_1; consistent & !robust,
  unresolved, heterogeneous (art < thr) -> Tier_2; single-clade (art < thr) -> Tier_3_CladeSpecific; any candidate with
  art >= thr -> Tier_3_Possible_ArtificialSweep_Overlap.
* Sensitivity: R_j = max pairwise ||beta_RE^(m1) - beta_RE^(m2)||_2; Rel = R_j / (||mean beta|| + 1e-6);
  Robust if Rel < 0.35 and signs agree.

## Small-sample option (`small_sample_t = TRUE`)
* Clade df: `nu_c = G_c - 1` when CR1 is used (G_c >= max(min_clusters, q + 2)), else residual df `n_c - r* - q - 1`.
* TOST (q = 1): `p = max{ P(T_nu > (delta - d)/se), P(T_nu > (delta + d)/se) }`, `nu = min(nu_c, nu_c')`.
* Ellipsoid IUT (q >= 2): `p = P(q F_{q,nu} >= T_min)`.
* RE Wald: `Q_RE = sum_c r_c' (V_c + tau2 I)^-1 r_c` (joint form `r' Omega_re r` with shared clusters);
  `s = max(1, Q_RE / ((C_est - 1) q))`; `W_RE <- W_RE / s`, `se <- sqrt(s) se`; `p = P(F_{q, C_est-1} >= W_RE / q)`
  (Hartung & Knapp 2001; for q = 1 this is the HK t test).
* Single-clade screen: `p = min(1, C_est * P(F_{q, nu_min} >= W / q))`, `nu_min = min(G_c) - 1` over clades with enough clusters.

## Known limitations
1. PCs, kinship PCs and dbMEMs are computed on all individuals and then subset by clade (not recomputed within clade).
2. Resampling nulls (Freedman-Lane / multiplier) now evaluate the same joint GLS statistic as the observed data, but with the
   *observed* cross-clade covariance blocks held fixed (plug-in); they are not re-estimated per draw. The parametric
   RE bootstrap (`n_re_boot`) still simulates from the independent-clade model.
3. Small-cluster inference is opt-in: `small_sample_t = TRUE` (see below). It is a Hartung-Knapp-type scale with an F(q, C_est-1)
   reference for the random-effects Wald test, a t(min(G-1)) / F(q, nu) reference for TOST and ellipsoid IUT, and an
   F reference for the single-clade screen. It is conservative with few estimable clades (e.g. C_est = 2 gives 1 df) and
   uses the smaller of the two clades' df for each pair (not a Satterthwaite combination). It is OFF by default.
4. Environment assigned at breed-centroid level has no within-breed variation (pseudo-replication).
5. art_score uses pooled-sample LD and F_IS (Wahlund effect); it is not a within-population sweep scan.
6. Baseline wrappers apply genomic control; idacco p_re does not.
7. `p_het` (cross-clade heterogeneity) in `idacco_scan()` is a chi-square reference on the cluster-robust covariance. With ~7-14 clusters
   per clade it is anti-conservative (goat 2x2 control: p_het<0.05 for ~0.90 of spiked and ~0.92 of background loci) and `small_sample_t`
   does not change it. For few-cluster designs use `idacco_wcb_scan()` (wild cluster bootstrap-t, optional statistic-scale genomic
   control); `het_method = "gc"`/`"f"` remain opt-in approximations in `idacco_scan()`. `idacco_feasibility()` warns when a clade has
   < 15 clusters. WCB support (v1.0.0 streaming `design` + score-space `CR3` + `exact_reproj`): `>= 12` clusters/clade comfortably
   calibrated across FE, Het, and Single (`0.049-0.054`); `8-11` calibrated across FE, Het, and Single (`0.051-0.059`) with moderate
   power (prefer `q = 1` or orthogonalized `q = 2` / `T2_max_t`); `6-7` calibrated for `q = 1` (`0.055-0.058`) and screening-grade
   for `q = 2` (Het `0.066`); `< 6` unsupported.
   Not implemented: a Simes any-clade p-value; `min_clade_p` is the Bonferroni any-clade p.
8. Overlap thresholds (NE < 0.05, weak < 0.15) are not transferable across n; per-clade MDE is an upper bound and pooled MDE a lower bound.


## Approximations and numerical notes
* The correlated GLS random-effects model is *regularized*: the joint covariance is projected to the PSD cone (eigenvalue floor), so results are GLS under the projected, not the raw, covariance. If the eigendecomposition itself fails numerically, the code falls back to independent clades for that SNP (rare; not signalled per SNP).
* `n_re_boot` simulates from the independent-clade model with tau^2 added and compares the *unscaled* RE Wald statistic; it ignores shared-cluster covariance and is not Hartung-Knapp scaled. Treat it as a diagnostic, not the primary p-value.
* Resampling nulls hold the observed cross-clade covariance fixed (plug-in).
* The F/t references under `small_sample_t` are approximate reference distributions for robust (sandwich) statistics, not exact; calibrate by simulation.
* DML: `dml_eff_df` is informational; inference uses n_c - q - 1 residual df.
* R2_OOF is an out-of-fold predictive R^2 (can be negative), not a classical partial R^2.

## Resampling and shared-cluster blocks
* `p_global_emp` tests the *global* null (all clade effects zero), not the RE-mean null (mu = 0 with tau^2 >= 0); resampling does not reproduce true between-clade heterogeneity.
* When a cluster id is shared across clades, block permutation is replaced by shared-cluster sign multipliers for all clades, so the cross-clade dependence in the observed covariance is preserved.
* Cross-clade covariance blocks are computed only when both clades meet the CR1 cluster threshold; otherwise the pair is set to zero cross-covariance. This is algebraically consistent with the HC within-clade blocks but is an additional independence assumption: two clades below the CR1 threshold that share herds or other sampling units may still be truly correlated, and that dependence is not modelled.

## Feasibility diagnostics
* `SE_Inflation_<env>` = 1/sqrt(overlap): the factor by which the standard error of the clade slope exceeds what it would be without nuisance adjustment (for FWL; worst case over chromosomes in LOCO scans).
* `idacco_feasibility()` samples SNPs, runs the clade-conditional scan and uses the MAD of clade slope estimates across SNPs as an empirical-null standard error (includes clustering and residual structure; conservative if a few sampled SNPs carry signals). Minimum detectable effect: (z_{1-a/2} + z_power) * SE. Smallest equivalence margin establishable for a clade pair at the target power: (z_{1-a} + z_{(1+power)/2}) * sqrt(lambda_max(S1 + S2)), assuming independent clades and a true difference of zero.
* Identifiability (estimable) does not imply feasibility (adequate power): a clade can pass the gate and still have a minimum detectable effect larger than plausible effects.
* The pooled minimum detectable effect uses 1/sqrt(sum 1/SE_c^2) over estimable clades (homogeneous, independent clades; shared clusters make it optimistic, heterogeneity makes it optimistic) and is the relevant benchmark for the random-effects mean test; the per-clade MDE is the relevant benchmark for clade-specific calls. In the overlap-power study, power under BH-FDR reached 0.8 when the true slope was about 0.65 times the per-clade MDE.
* Overlap thresholds do not transfer across sample sizes: the same overlap implies different standard errors for different clade sizes, which is why the standard-error based feasibility report is preferred to a fixed overlap cut-off for judging power.

## Stage 1 input diagnostics (v1.0.0)
* Sentinel check: `idacco_prep()` and `read_env_data()` inspect raw environmental columns before standardization for common GIS/missingness codes (`-9999`, `-999`, `-99999`, `9999`, `99999`) and emit a warning listing affected columns and counts.
* Leverage check: for each clade `c` with `n_c >= 4` and each environmental column `k`, univariate within-clade leverage `h_i = 1/n_c + (e_i - mean_c)^2 / sum((e - mean_c)^2)` is evaluated; `max(h_i) > 0.5` triggers a warning naming the clade, variable, and maximum leverage.

## Few-cluster wild cluster bootstrap-t (`idacco_wcb`, `idacco_wcb_scan`)
* Null-imposed cluster multipliers shared across loci and clades (six-point Webb weights when `min(G_c) < 12`, Rademacher weights otherwise, or exact Rademacher enumeration when `sum(G_c) <= 12`), score-space `CR3` (default) or `CR1` covariance re-estimated in every draw.
* `method = "pooled"` pools bootstrap statistics across all `p` loci (effective null size `B * p`).
* `calibrate = "gc"` rescales uncensored observed statistics by `max(1, median(obs)/median(boot))` prior to empirical tail lookup.
* Default nuisance arguments in `idacco_wcb_scan()`: `n_kin_pcs = 2L, n_dbmem = 0L`; `overlap_within`, `vif_within`, and `r_within` record worst-case values across chromosomes.

## Implementation notes (v1.0.0)
* **HC3 / score-space CR3 in `idacco_scan(cov_method = "hc3_cr3")`:** Observation-level hat diagonals `h_i = 1/n_c + ||U_i||^2 + e~_i' S_c^-1 e~_i` (clamped <= 0.99, capturing both nuisance and environmental leverage) and score-space cluster leave-one-cluster-out matrices `A_g = (I_q - Sxx_g S_c^-1)^-1` (acting on residualized scores without nuisance-basis cluster leverage; eigenvalue floor 1e-2) are precomputed once per clade outside the SNP loop; shared-cluster cross-clade blocks apply `A_g` consistently.
* **Per-clade finite-sample approximate `F(q, nu_c)` single-clade screening (`clade_ref = "f"`):** Each clade refers `W_c / q` to a finite-sample approximate `F(q, G_c - 1)` (clustered) or `F(q, dof_c)` (individual-level) distribution before Bonferroni adjustment across `C_est`.
* **Streaming O(p)-memory C++17/OpenMP WCB-t (`src/wcb_core.cpp`):**
  * Exact nuisance re-projection in sufficient-statistic space: `Sxy*_g = m_g Sxy_g - (E~_g' U_g) (sum_h m_h U_h' Y~_h)` and WCR null-imposed heterogeneity scores `Sxy_het_g = Sxy_g - Sxx_g mu_FE`.
  * Design-precision pooling (`pool_method = "design"`): `mu = (sum_c Sxx_c)^-1 sum_c Sxx_c beta_c`, `Var(mu)` via sandwich propagation, pivotal heterogeneity `Q_piv = sum_c (beta_c - mu)' Sxx_c (beta_c - mu) / sum_c tr((I - Sxx_c Sxx_tot^-1) Sxx_c V_c)`, and `T2_max_t = max(T2_fe1, T2_fe2)` for `q = 2`.
  * Two-pass streaming empirical CDF counting (`std::upper_bound` over sorted observed statistics + atomic suffix sums) eliminates `B x p` memory allocation; a bounded reservoir (`<= 10^5` draws) and exact draw sums support `"gc"`, `"trimmed_gc"` (masking raw `p < 0.05` candidates), and `"ldsc_gc"` (LD-score regression intercept).
  * Calibrated single-clade bootstrap p-values (`p_single_wcb_pooled`, `p_single_wcb_locus`, `p_single_wcb_gc`) are computed alongside FE and Het streams.

* **Demographic LOCO PCs vs. global kinship GRM PCs (`idacco_prep`):** Demographic PCs (`loco_pcs`) are strictly leave-one-chromosome-out (computed via exact Gram-matrix subtraction $M_{\mathrm{all}} - X_c X_c^T$ when $p_{\mathrm{neutral}} > n$), whereas optional `kinship_pcs` are leading eigenvectors of the global neutral GRM (not LOCO) and may therefore introduce mild proximal conservatism if included.
* **Thread-safe C++17 & OpenMP hygiene:** All tail probabilities inside OpenMP regions (`chisq_sf_ts`, `f_sf_ts`, `t_sf_ts`) use pure C++17 incomplete gamma/beta implementations rather than `Rmath`; all parallel regions use explicit `num_threads(n_threads)` clauses without mutating global `omp_set_num_threads()` state; `wcb_core.cpp` uses bounded thread-local histogram buffers (<= 128 MB) to avoid atomic write contention.
