#include <R.h>
#include <Rinternals.h>
#include <vector>
#include <cmath>
#include <algorithm>
#ifdef _OPENMP
#include <omp.h>
#endif

static void compute_median_mad(const std::vector<double>& x, double& med, double& mad) {
    if (x.empty()) { med = 0.0; mad = 1.0; return; }
    std::vector<double> tmp = x;
    size_t mid = tmp.size() / 2;
    std::nth_element(tmp.begin(), tmp.begin() + mid, tmp.end());
    med = tmp[mid];
    std::vector<double> dev(tmp.size());
    for (size_t i = 0; i < tmp.size(); ++i) dev[i] = std::fabs(tmp[i] - med);
    std::nth_element(dev.begin(), dev.begin() + mid, dev.end());
    mad = std::max(1e-6, 1.4826 * dev[mid]);
}

extern "C" SEXP C_idacco_art_score(
    SEXP G_scaled_sexp, SEXP G_raw_sexp, SEXP chr_sexp, SEXP bp_sexp,
    SEXP qtl_chr_sexp, SEXP qtl_start_sexp, SEXP qtl_end_sexp, SEXP qtl_weight_sexp,
    SEXP window_bp_sexp, SEXP ld_weight_mode_sexp,
    SEXP use_eld_sexp, SEXP use_fis_sexp, SEXP use_qtl_sexp, SEXP n_threads_sexp
) {
    if (!Rf_isReal(G_scaled_sexp) || !Rf_isMatrix(G_scaled_sexp)) Rf_error("G must be a numeric matrix.");
    if (!Rf_isInteger(chr_sexp) || !Rf_isReal(bp_sexp)) Rf_error("chr must be integer and bp must be numeric.");
    int n = Rf_nrows(G_scaled_sexp), p = Rf_ncols(G_scaled_sexp);
    if (n <= 1 || p <= 0 || Rf_length(chr_sexp) != p || Rf_length(bp_sexp) != p) {
        Rf_error("Dimensions of G, chr, and bp are incompatible.");
    }
    const double* G_ptr = REAL(G_scaled_sexp);
    int has_raw = !Rf_isNull(G_raw_sexp);
    const double* G_raw_ptr = nullptr;
    if (has_raw) {
        if (!Rf_isReal(G_raw_sexp) || !Rf_isMatrix(G_raw_sexp) ||
            Rf_nrows(G_raw_sexp) != n || Rf_ncols(G_raw_sexp) != p) {
            Rf_error("Dimensions of G_raw do not match G.");
        }
        G_raw_ptr = REAL(G_raw_sexp);
    }
    const int* chr_ptr = INTEGER(chr_sexp);
    const double* bp_ptr = REAL(bp_sexp);

    for (int j = 1; j < p; ++j) {
        if (chr_ptr[j] < chr_ptr[j - 1] || (chr_ptr[j] == chr_ptr[j - 1] && bp_ptr[j] < bp_ptr[j - 1])) {
            Rf_error("BIM map must be sorted by (CHR, BP).");
        }
    }

    int n_qtl = Rf_isNull(qtl_chr_sexp) ? 0 : Rf_length(qtl_chr_sexp);
    const int* qtl_chr = (n_qtl > 0) ? INTEGER(qtl_chr_sexp) : nullptr;
    const double* qtl_start = (n_qtl > 0) ? REAL(qtl_start_sexp) : nullptr;
    const double* qtl_end = (n_qtl > 0) ? REAL(qtl_end_sexp) : nullptr;
    const double* qtl_weight = (n_qtl > 0) ? REAL(qtl_weight_sexp) : nullptr;
    double window_bp = Rf_asReal(window_bp_sexp);
    if (!std::isfinite(window_bp) || window_bp <= 0.0) Rf_error("window_bp must be positive and finite.");
    int ld_mode = Rf_asInteger(ld_weight_mode_sexp);
    int use_eld = Rf_asLogical(use_eld_sexp);
    int use_fis = Rf_asLogical(use_fis_sexp);
    int use_qtl = Rf_asLogical(use_qtl_sexp);
    int n_threads = std::max(1, Rf_asInteger(n_threads_sexp));

    std::vector<double> mean_g(p, 0.0), norm_g(p, 1.0), h_obs_vec(p, 0.0), h_exp_vec(p, 0.0), fis_vec(p, 0.0);
#ifndef _OPENMP
    (void)n_threads;
#endif

    #pragma omp parallel for schedule(static) num_threads(n_threads)
    for (int j = 0; j < p; ++j) {
        const double* col = G_ptr + static_cast<size_t>(j) * n;
        double s = 0.0;
        for (int i = 0; i < n; ++i) s += col[i];
        double mu = s / static_cast<double>(n);
        mean_g[j] = mu;
        double ss = 0.0;
        for (int i = 0; i < n; ++i) { double d = col[i] - mu; ss += d * d; }
        norm_g[j] = std::sqrt(std::max(1e-8, ss));

        if (has_raw) {
            const double* rcol = G_raw_ptr + static_cast<size_t>(j) * n;
            int n_val = 0, n_hom = 0;
            double sum_a = 0.0;
            for (int i = 0; i < n; ++i) {
                double rv = rcol[i];
                if (ISNAN(rv)) continue;
                int iv = static_cast<int>(std::llround(rv));
                if (iv == 0 || iv == 2) n_hom++;
                sum_a += static_cast<double>(iv);
                n_val++;
            }
            if (n_val > 0) {
                double p_af = sum_a / (2.0 * static_cast<double>(n_val));
                double h_o = static_cast<double>(n_hom) / static_cast<double>(n_val);
                double het_e = 2.0 * p_af * (1.0 - p_af);
                double h_e = 1.0 - het_e;
                h_obs_vec[j] = h_o;
                h_exp_vec[j] = h_e;
                fis_vec[j] = std::max(-1.0, std::min(1.0, (het_e > 1e-6) ? ((h_o - h_e) / het_e) : 0.0));
            }
        }
    }

    std::vector<double> eld_raw(p, 0.0), fis_win(p, 0.0), qtl_score(p, 0.0);

    #pragma omp parallel for schedule(dynamic, 32) num_threads(n_threads)
    for (int j = 0; j < p; ++j) {
        int c_j = chr_ptr[j];
        double pos_j = bp_ptr[j];
        const double* col_j = G_ptr + static_cast<size_t>(j) * n;
        double mu_j = mean_g[j], nrm_j = norm_g[j];
        double w_ld_sum = 0.0, w_sum = 0.0, f_sum = fis_vec[j];
        int f_cnt = 1;

        if (use_eld || (use_fis && has_raw)) {
            for (int dir = -1; dir <= 1; dir += 2) {
                for (int k = j + dir; k >= 0 && k < p; k += dir) {
                    if (chr_ptr[k] != c_j) break;
                    double dist_bp = std::fabs(pos_j - bp_ptr[k]);
                    if (dist_bp > window_bp) break;
                    if (use_eld) {
                        const double* col_k = G_ptr + static_cast<size_t>(k) * n;
                        double mu_k = mean_g[k], dot = 0.0;
                        for (int i = 0; i < n; ++i) dot += (col_j[i] - mu_j) * (col_k[i] - mu_k);
                        double r = dot / (nrm_j * norm_g[k]);
                        double dw = 1.0;
                        if (ld_mode == 1) dw = std::max(0.05, 1.0 - 0.75 * (dist_bp / window_bp));
                        else if (ld_mode == 2) dw = 0.25 + 0.75 * (dist_bp / window_bp);
                        w_ld_sum += dw * (r * r);
                        w_sum += dw;
                    }
                    if (use_fis && has_raw && dist_bp <= window_bp * 0.4) { f_sum += fis_vec[k]; f_cnt++; }
                }
            }
        }
        eld_raw[j] = (w_sum > 0.0) ? (w_ld_sum / w_sum) : 0.0;
        fis_win[j] = (has_raw && f_cnt > 0) ? (f_sum / static_cast<double>(f_cnt)) : 0.0;

        if (use_qtl && n_qtl > 0) {
            double max_qtl = 0.0;
            for (int q_idx = 0; q_idx < n_qtl; ++q_idx) {
                if (qtl_chr[q_idx] != c_j) continue;
                double s_bp = qtl_start[q_idx], e_bp = qtl_end[q_idx], w_q = qtl_weight[q_idx];
                if (pos_j >= s_bp && pos_j <= e_bp) max_qtl = std::max(max_qtl, w_q);
                else {
                    double de = (pos_j < s_bp) ? (s_bp - pos_j) : (pos_j - e_bp);
                    if (de <= window_bp) max_qtl = std::max(max_qtl, w_q * std::exp(-0.5 * std::pow(de / (0.35 * window_bp), 2.0)));
                }
            }
            qtl_score[j] = std::min(1.0, std::max(0.0, max_qtl));
        }
    }

    double med_ld = 0.0, mad_ld = 1.0, med_f = 0.0, mad_f = 1.0;
    compute_median_mad(eld_raw, med_ld, mad_ld);
    compute_median_mad(fis_win, med_f, mad_f);

    SEXP score_sexp = PROTECT(Rf_allocVector(REALSXP, p));
    SEXP eld_sexp   = PROTECT(Rf_allocVector(REALSXP, p));
    SEXP hobs_sexp  = PROTECT(Rf_allocVector(REALSXP, p));
    SEXP hexp_sexp  = PROTECT(Rf_allocVector(REALSXP, p));
    SEXP fis_sexp   = PROTECT(Rf_allocVector(REALSXP, p));
    SEXP qtl_sexp   = PROTECT(Rf_allocVector(REALSXP, p));

    for (int j = 0; j < p; ++j) {
        double sweep_prob = 0.0;
        if (use_eld || (use_fis && has_raw)) {
            double logit_val = 0.0;
            if (use_eld) logit_val += 0.90 * (std::max(0.0, (eld_raw[j] - med_ld) / mad_ld) - 2.5);
            if (use_fis && has_raw) logit_val += 0.50 * (std::max(0.0, (fis_win[j] - med_f) / mad_f) - 2.0);
            sweep_prob = 1.0 / (1.0 + std::exp(-logit_val));
        }
        double q_term = (use_qtl && n_qtl > 0) ? (0.85 * qtl_score[j]) : 0.0;
        REAL(score_sexp)[j] = std::min(0.99, std::max(0.0, 1.0 - (1.0 - sweep_prob) * (1.0 - q_term)));
        REAL(eld_sexp)[j]   = eld_raw[j];
        REAL(hobs_sexp)[j]  = h_obs_vec[j];
        REAL(hexp_sexp)[j]  = h_exp_vec[j];
        REAL(fis_sexp)[j]   = fis_win[j];
        REAL(qtl_sexp)[j]   = qtl_score[j];
    }

    SEXP res = PROTECT(Rf_allocVector(VECSXP, 6));
    SEXP nms = PROTECT(Rf_allocVector(STRSXP, 6));
    const char* cn[6] = {"art_score", "eld_score", "h_obs", "h_exp", "fis_win", "qtl_score"};
    for (int i = 0; i < 6; ++i) SET_STRING_ELT(nms, i, Rf_mkChar(cn[i]));
    Rf_setAttrib(res, R_NamesSymbol, nms);
    SET_VECTOR_ELT(res, 0, score_sexp);
    SET_VECTOR_ELT(res, 1, eld_sexp);
    SET_VECTOR_ELT(res, 2, hobs_sexp);
    SET_VECTOR_ELT(res, 3, hexp_sexp);
    SET_VECTOR_ELT(res, 4, fis_sexp);
    SET_VECTOR_ELT(res, 5, qtl_sexp);
    UNPROTECT(8);
    return res;
}
