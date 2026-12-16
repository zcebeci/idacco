#define USE_FC_LEN_T
#include <R.h>
#include <Rinternals.h>
#include <R_ext/BLAS.h>
#include <R_ext/Lapack.h>

#ifndef FCONE
# define FCONE
#endif

#include <cstdint>
#include <limits>
#include <vector>
#include <cmath>
#include <algorithm>
#include <numeric>
#include <unordered_map>

#ifdef _OPENMP
#include <omp.h>
#endif

struct DMLResult {
    bool success;
    int n_folds_used;
    int n_active_covariates;
    double eff_df;
    double mean_residual_variance;
};

static inline uint64_t splitmix64_next(uint64_t& state) {
    uint64_t z = (state += 0x9e3779b97f4a7c15ULL);
    z = (z ^ (z >> 30)) * 0xbf58476d1ce4e5b9ULL;
    z = (z ^ (z >> 27)) * 0x94d049bb133111ebULL;
    return z ^ (z >> 31);
}

static inline double uniform01(uint64_t& state) {
    uint64_t u = splitmix64_next(state) >> 11;
    return (static_cast<double>(u) + 0.5) * (1.0 / 9007199254740992.0);
}

static inline double rand_normal(uint64_t& state) {
    double u1 = uniform01(state);
    double u2 = uniform01(state);
    return std::sqrt(-2.0 * std::log(u1)) * std::cos(6.28318530717958647692 * u2);
}

static void check_finite_matrix(const double* ptr, int nrows, int ncols, const char* label) {
    size_t n_tot = static_cast<size_t>(nrows) * static_cast<size_t>(ncols);
    for (size_t i = 0; i < n_tot; ++i) {
        if (!std::isfinite(ptr[i])) {
            Rf_error("Non-finite value (NA/NaN/Inf) detected in matrix %s.", label);
        }
    }
}

static void extract_clade_rows(
    const double* src, int n_total, int n_cols,
    const std::vector<int>& row_idx, std::vector<double>& dst
) {
    int n_c = static_cast<int>(row_idx.size());
    dst.resize(static_cast<size_t>(n_c) * n_cols);
    for (int col = 0; col < n_cols; ++col) {
        const double* src_col = src + static_cast<size_t>(col) * n_total;
        double* dst_col = dst.data() + static_cast<size_t>(col) * n_c;
        for (int i = 0; i < n_c; ++i) dst_col[i] = src_col[row_idx[i]];
    }
}

static void extract_rows_colblock(
    const double* src, int n_total, int col_start, int block_cols,
    const std::vector<int>& row_idx, std::vector<double>& dst
) {
    int n_sub = static_cast<int>(row_idx.size());
    dst.resize(static_cast<size_t>(n_sub) * block_cols);
    for (int bc = 0; bc < block_cols; ++bc) {
        const double* src_col = src + static_cast<size_t>(col_start + bc) * n_total;
        double* dst_col = dst.data() + static_cast<size_t>(bc) * n_sub;
        for (int i = 0; i < n_sub; ++i) dst_col[i] = src_col[row_idx[i]];
    }
}

static void center_columns(std::vector<double>& mat, int n_rows, int n_cols) {
    for (int col = 0; col < n_cols; ++col) {
        double* ptr = mat.data() + static_cast<size_t>(col) * n_rows;
        double s = 0.0;
        for (int i = 0; i < n_rows; ++i) s += ptr[i];
        double mu = s / static_cast<double>(n_rows);
        for (int i = 0; i < n_rows; ++i) ptr[i] -= mu;
    }
}

static double relative_ridge(const std::vector<double>& A, int q) {
    double tr = 0.0;
    for (int d = 0; d < q; ++d) tr += std::max(0.0, A[d * q + d]);
    double avg_diag = (q > 0) ? (tr / static_cast<double>(q)) : 1.0;
    return std::max(1e-12, 1e-10 * avg_diag);
}

static bool invert_spd_small(
    const std::vector<double>& A_in, int q,
    std::vector<double>& A_inv, std::vector<double>& chol_buf
) {
    chol_buf = A_in;
    double reg = relative_ridge(A_in, q);
    for (int d = 0; d < q; ++d) chol_buf[d * q + d] += reg;
    char uplo = 'L';
    int info = 0;
    F77_CALL(dpotrf)(&uplo, &q, chol_buf.data(), &q, &info FCONE);
    if (info != 0) return false;
    A_inv.assign(static_cast<size_t>(q) * q, 0.0);
    for (int d = 0; d < q; ++d) A_inv[d * q + d] = 1.0;
    F77_CALL(dpotrs)(&uplo, &q, &q, chol_buf.data(), &q, A_inv.data(), &q, &info FCONE);
    return (info == 0);
}

static bool cholesky_lower_small(const std::vector<double>& A_in, int q, std::vector<double>& L_out) {
    L_out = A_in;
    double reg = relative_ridge(A_in, q);
    for (int d = 0; d < q; ++d) L_out[d * q + d] += reg;
    char uplo = 'L';
    int info = 0;
    F77_CALL(dpotrf)(&uplo, &q, L_out.data(), &q, &info FCONE);
    if (info != 0) return false;
    for (int col = 1; col < q; ++col) {
        for (int row = 0; row < col; ++row) L_out[col * q + row] = 0.0;
    }
    return true;
}

static int compute_fwl_basis_svd(
    std::vector<double> K_c, int n_c, int r, std::vector<double>& U_basis
) {
    if (r <= 0 || n_c <= 2) { U_basis.clear(); return 0; }
    center_columns(K_c, n_c, r);

    int min_dim = std::min(n_c, r);
    std::vector<double> s(min_dim, 0.0);
    std::vector<double> U(static_cast<size_t>(n_c) * min_dim, 0.0);
    double vt_dummy = 0.0;
    char jobu = 'S', jobvt = 'N';
    int ldu = n_c, ldvt = 1, lwork = -1, info = 0;
    double wkopt = 0.0;

    F77_CALL(dgesvd)(&jobu, &jobvt, &n_c, &r, K_c.data(), &n_c, s.data(),
                     U.data(), &ldu, &vt_dummy, &ldvt, &wkopt, &lwork, &info FCONE FCONE);
    if (info != 0) Rf_error("SVD workspace query failed (info=%d).", info);

    lwork = static_cast<int>(wkopt) + 64;
    std::vector<double> work(static_cast<size_t>(lwork), 0.0);
    F77_CALL(dgesvd)(&jobu, &jobvt, &n_c, &r, K_c.data(), &n_c, s.data(),
                     U.data(), &ldu, &vt_dummy, &ldvt, work.data(), &lwork, &info FCONE FCONE);
    if (info != 0) Rf_error("Within-clade SVD-FWL decomposition failed (info=%d).", info);

    double s_max = (min_dim > 0) ? s[0] : 0.0;
    double eps_m = std::numeric_limits<double>::epsilon();
    double tol = 100.0 * static_cast<double>(std::max(n_c, r)) * eps_m * std::max(s_max, 1e-12);

    int eff_rank = 0;
    for (int k = 0; k < min_dim; ++k) if (s[k] > tol) eff_rank++;
    if (eff_rank == 0) { U_basis.clear(); return 0; }
    U_basis.assign(U.begin(), U.begin() + static_cast<size_t>(n_c) * eff_rank);
    return eff_rank;
}

static void apply_fwl_basis(
    const std::vector<double>& U_basis, int n_c, int rank_c,
    std::vector<double>& Y_c, int n_cols
) {
    if (rank_c <= 0) return;
    char transT = 'T', transN = 'N';
    double alpha = 1.0, beta0 = 0.0, beta1 = 1.0, neg_alpha = -1.0;
    std::vector<double> UtY(static_cast<size_t>(rank_c) * n_cols, 0.0);
    F77_CALL(dgemm)(&transT, &transN, &rank_c, &n_cols, &n_c,
                    &alpha, U_basis.data(), &n_c, Y_c.data(), &n_c,
                    &beta0, UtY.data(), &rank_c FCONE FCONE);
    F77_CALL(dgemm)(&transN, &transN, &n_c, &n_cols, &rank_c,
                    &neg_alpha, U_basis.data(), &n_c, UtY.data(), &rank_c,
                    &beta1, Y_c.data(), &n_c FCONE FCONE);
}

static DMLResult apply_crossfitted_krr_dml(
    const std::vector<double>& Z_raw, int n_c, int r,
    std::vector<double>& G_c, int p,
    std::vector<double>& E_c, int q,
    const std::vector<std::vector<int>>& cluster_groups,
    int n_folds_req, double dml_lambda, uint64_t fold_seed,
    std::vector<double>& e_oof_ss_raw
) {
    DMLResult out{false, 0, 0, 0.0, 0.0};
    e_oof_ss_raw.assign(q, NA_REAL);
    if (r <= 0 || n_c < 4) return out;

    std::vector<int> fold_id(n_c, 0);
    int n_folds = n_folds_req;

    if (!cluster_groups.empty()) {
        int n_grp = static_cast<int>(cluster_groups.size());
        if (n_grp < 2) return out;
        n_folds = std::min(n_folds_req, n_grp);
        std::vector<int> grp_order(n_grp);
        std::iota(grp_order.begin(), grp_order.end(), 0);
        for (int i = n_grp - 1; i > 0; --i) {
            int sw = static_cast<int>(splitmix64_next(fold_seed) % static_cast<uint64_t>(i + 1));
            std::swap(grp_order[i], grp_order[sw]);
        }
        std::stable_sort(grp_order.begin(), grp_order.end(), [&](int a, int b) {
            return cluster_groups[a].size() > cluster_groups[b].size();
        });
        std::vector<int> fold_sizes(n_folds, 0);
        for (int gi = 0; gi < n_grp; ++gi) {
            int g_idx = grp_order[gi];
            int best_f = static_cast<int>(
                std::min_element(fold_sizes.begin(), fold_sizes.end()) - fold_sizes.begin()
            );
            for (int row_i : cluster_groups[g_idx]) fold_id[row_i] = best_f;
            fold_sizes[best_f] += static_cast<int>(cluster_groups[g_idx].size());
        }
    } else {
        if (n_c < n_folds_req * 2) return out;
        std::vector<int> perm(n_c);
        std::iota(perm.begin(), perm.end(), 0);
        for (int i = n_c - 1; i > 0; --i) {
            int sw = static_cast<int>(splitmix64_next(fold_seed) % static_cast<uint64_t>(i + 1));
            std::swap(perm[i], perm[sw]);
        }
        for (int idx = 0; idx < n_c; ++idx) fold_id[perm[idx]] = idx % n_folds;
    }

    std::vector<double> G_res(G_c.size(), 0.0);
    std::vector<double> E_res(E_c.size(), 0.0);

    char uplo = 'L', transN = 'N';
    double alpha1 = 1.0, beta0 = 0.0;
    // SNP blocking bounds temporary per-fold train/pred buffers to O(n_c * 512);
    // full residual matrix storage G_res remains O(n_c * p).
    const int SNP_BLOCK = 512;

    double df_sum = 0.0;
    int min_active_covs = r;
    int folds_completed = 0;

    for (int f = 0; f < n_folds; ++f) {
        std::vector<int> tr_idx, val_idx;
        for (int i = 0; i < n_c; ++i) {
            if (fold_id[i] == f) val_idx.push_back(i);
            else tr_idx.push_back(i);
        }
        int n_tr = static_cast<int>(tr_idx.size());
        int n_val = static_cast<int>(val_idx.size());
        if (n_tr < 3 || n_val < 1) return out;

        std::vector<std::vector<double>> z_tr_cols, z_val_cols;
        for (int col = 0; col < r; ++col) {
            const double* src = Z_raw.data() + static_cast<size_t>(col) * n_c;
            double mu = 0.0;
            for (int i : tr_idx) mu += src[i];
            mu /= static_cast<double>(n_tr);
            double var = 0.0;
            for (int i : tr_idx) { double d = src[i] - mu; var += d * d; }
            double sd = std::sqrt(var / static_cast<double>(n_tr));
            if (sd > 1e-8) {
                std::vector<double> ztr(n_tr), zva(n_val);
                for (int i = 0; i < n_tr; ++i)  ztr[i] = (src[tr_idx[i]] - mu) / sd;
                for (int i = 0; i < n_val; ++i) zva[i] = (src[val_idx[i]] - mu) / sd;
                z_tr_cols.push_back(std::move(ztr));
                z_val_cols.push_back(std::move(zva));
            }
        }
        int r_act = static_cast<int>(z_tr_cols.size());
        if (r_act == 0) return out;
        min_active_covs = std::min(min_active_covs, r_act);

        std::vector<double> inv_2s2_1d(r_act, 0.5);
        std::vector<double> d_buf;
        d_buf.reserve(static_cast<size_t>(n_tr) * (n_tr - 1) / 2);

        for (int d = 0; d < r_act; ++d) {
            d_buf.clear();
            for (int j = 0; j < n_tr; ++j) {
                for (int i = j + 1; i < n_tr; ++i) {
                    double diff = z_tr_cols[d][i] - z_tr_cols[d][j];
                    d_buf.push_back(diff * diff);
                }
            }
            double s2_d = 1.0;
            if (!d_buf.empty()) {
                size_t mid = d_buf.size() / 2;
                std::nth_element(d_buf.begin(), d_buf.begin() + mid, d_buf.end());
                s2_d = std::max(1e-4, d_buf[mid]);
            }
            inv_2s2_1d[d] = 1.0 / (2.0 * s2_d);
        }

        d_buf.clear();
        for (int j = 0; j < n_tr; ++j) {
            for (int i = j + 1; i < n_tr; ++i) {
                double d2 = 0.0;
                for (int d = 0; d < r_act; ++d) {
                    double diff = z_tr_cols[d][i] - z_tr_cols[d][j];
                    d2 += diff * diff;
                }
                d_buf.push_back(d2);
            }
        }
        double s2_full = 1.0;
        if (!d_buf.empty()) {
            size_t mid = d_buf.size() / 2;
            std::nth_element(d_buf.begin(), d_buf.begin() + mid, d_buf.end());
            s2_full = std::max(1e-4, d_buf[mid]);
        }
        double inv_2s2_full = 1.0 / (2.0 * s2_full);
        double inv_r = 1.0 / static_cast<double>(r_act);

        std::vector<double> K_tt_raw(static_cast<size_t>(n_tr) * n_tr, 0.0);
        for (int j = 0; j < n_tr; ++j) {
            for (int i = j; i < n_tr; ++i) {
                double dot = 0.0, d2_full = 0.0, add_rbf = 0.0;
                for (int d = 0; d < r_act; ++d) {
                    double zi = z_tr_cols[d][i], zj = z_tr_cols[d][j];
                    double diff = zi - zj;
                    double d2 = diff * diff;
                    dot += zi * zj;
                    d2_full += d2;
                    add_rbf += std::exp(-d2 * inv_2s2_1d[d]);
                }
                double kval = inv_r * dot + inv_r * add_rbf + 0.5 * std::exp(-d2_full * inv_2s2_full);
                K_tt_raw[static_cast<size_t>(j) * n_tr + i] = kval;
                K_tt_raw[static_cast<size_t>(i) * n_tr + j] = kval;
            }
        }

        std::vector<double> K_tt_chol = K_tt_raw;
        for (int d = 0; d < n_tr; ++d) K_tt_chol[static_cast<size_t>(d) * n_tr + d] += dml_lambda;

        int info = 0;
        F77_CALL(dpotrf)(&uplo, &n_tr, K_tt_chol.data(), &n_tr, &info FCONE);
        if (info != 0) return out;

        std::vector<double> S_lam = K_tt_raw;
        F77_CALL(dpotrs)(&uplo, &n_tr, &n_tr, K_tt_chol.data(), &n_tr, S_lam.data(), &n_tr, &info FCONE);
        if (info == 0) {
            // Fold total effective df: 1 (unpenalized intercept) + tr(K_tt (K_tt + lambda I)^{-1})
            double tr_s = 1.0;
            for (int d = 0; d < n_tr; ++d) tr_s += S_lam[static_cast<size_t>(d) * n_tr + d];
            df_sum += tr_s;
        }
        S_lam.clear(); S_lam.shrink_to_fit();
        K_tt_raw.clear(); K_tt_raw.shrink_to_fit();

        std::vector<double> K_vt(static_cast<size_t>(n_val) * n_tr, 0.0);
        for (int j = 0; j < n_tr; ++j) {
            for (int i = 0; i < n_val; ++i) {
                double dot = 0.0, d2_full = 0.0, add_rbf = 0.0;
                for (int d = 0; d < r_act; ++d) {
                    double zi = z_val_cols[d][i], zj = z_tr_cols[d][j];
                    double diff = zi - zj;
                    double d2 = diff * diff;
                    dot += zi * zj;
                    d2_full += d2;
                    add_rbf += std::exp(-d2 * inv_2s2_1d[d]);
                }
                K_vt[static_cast<size_t>(j) * n_val + i] =
                    inv_r * dot + inv_r * add_rbf + 0.5 * std::exp(-d2_full * inv_2s2_full);
            }
        }

        std::vector<double> E_tr;
        extract_clade_rows(E_c.data(), n_c, q, tr_idx, E_tr);
        std::vector<double> e_tr_mean(q, 0.0);
        for (int col = 0; col < q; ++col) {
            double* ptr = E_tr.data() + static_cast<size_t>(col) * n_tr;
            double s = 0.0;
            for (int i = 0; i < n_tr; ++i) s += ptr[i];
            e_tr_mean[col] = s / static_cast<double>(n_tr);
            for (int i = 0; i < n_tr; ++i) ptr[i] -= e_tr_mean[col];
        }
        F77_CALL(dpotrs)(&uplo, &n_tr, &q, K_tt_chol.data(), &n_tr, E_tr.data(), &n_tr, &info FCONE);
        if (info != 0) return out;
        std::vector<double> E_hat(static_cast<size_t>(n_val) * q, 0.0);
        F77_CALL(dgemm)(&transN, &transN, &n_val, &q, &n_tr,
                        &alpha1, K_vt.data(), &n_val, E_tr.data(), &n_tr,
                        &beta0, E_hat.data(), &n_val FCONE FCONE);
        for (int col = 0; col < q; ++col) {
            for (int i = 0; i < n_val; ++i) {
                int r_orig = val_idx[i];
                double pred = e_tr_mean[col] + E_hat[static_cast<size_t>(col) * n_val + i];
                E_res[static_cast<size_t>(col) * n_c + r_orig] =
                    E_c[static_cast<size_t>(col) * n_c + r_orig] - pred;
            }
        }

        std::vector<double> G_tr_blk, G_hat_blk;
        std::vector<double> g_tr_mean;
        for (int j0 = 0; j0 < p; j0 += SNP_BLOCK) {
            int bcols = std::min(SNP_BLOCK, p - j0);
            extract_rows_colblock(G_c.data(), n_c, j0, bcols, tr_idx, G_tr_blk);
            g_tr_mean.assign(bcols, 0.0);
            for (int bc = 0; bc < bcols; ++bc) {
                double* ptr = G_tr_blk.data() + static_cast<size_t>(bc) * n_tr;
                double s = 0.0;
                for (int i = 0; i < n_tr; ++i) s += ptr[i];
                g_tr_mean[bc] = s / static_cast<double>(n_tr);
                for (int i = 0; i < n_tr; ++i) ptr[i] -= g_tr_mean[bc];
            }
            F77_CALL(dpotrs)(&uplo, &n_tr, &bcols, K_tt_chol.data(), &n_tr, G_tr_blk.data(), &n_tr, &info FCONE);
            if (info != 0) return out;
            G_hat_blk.assign(static_cast<size_t>(n_val) * bcols, 0.0);
            F77_CALL(dgemm)(&transN, &transN, &n_val, &bcols, &n_tr,
                            &alpha1, K_vt.data(), &n_val, G_tr_blk.data(), &n_tr,
                            &beta0, G_hat_blk.data(), &n_val FCONE FCONE);
            for (int bc = 0; bc < bcols; ++bc) {
                int col = j0 + bc;
                for (int i = 0; i < n_val; ++i) {
                    int r_orig = val_idx[i];
                    double pred = g_tr_mean[bc] + G_hat_blk[static_cast<size_t>(bc) * n_val + i];
                    G_res[static_cast<size_t>(col) * n_c + r_orig] =
                        G_c[static_cast<size_t>(col) * n_c + r_orig] - pred;
                }
            }
        }
        folds_completed++;
    }

    if (folds_completed != n_folds) return out;

    double tot_var = 0.0;
    for (int col = 0; col < q; ++col) {
        const double* ep = E_res.data() + static_cast<size_t>(col) * n_c;
        double ss = 0.0;
        for (int i = 0; i < n_c; ++i) ss += ep[i] * ep[i];
        e_oof_ss_raw[col] = ss;
        tot_var += ss / static_cast<double>(n_c);
    }

    G_c.swap(G_res);
    E_c.swap(E_res);
    center_columns(G_c, n_c, p);
    center_columns(E_c, n_c, q);

    out.success = true;
    out.n_folds_used = n_folds;
    out.n_active_covariates = min_active_covs;
    out.eff_df = df_sum / static_cast<double>(n_folds);
    out.mean_residual_variance = tot_var / static_cast<double>(q);
    return out;
}


// Precompute per-cluster CR3 leverage adjustment matrices A_g = (I_q - Sxx_g S_inv)^{-1}
static void precompute_cr3_matrices(
    int n_c, int q,
    const std::vector<double>& E_res,
    const std::vector<double>& S_inv,
    const std::vector<std::vector<int>>& cluster_groups,
    std::vector<std::vector<double>>& A_groups_out
) {
    int G_cl = static_cast<int>(cluster_groups.size());
    int q2 = q * q;
    A_groups_out.assign(G_cl, std::vector<double>(q2, 0.0));
    std::vector<double> Sxx_g(q2), M(q2), M_sym(q2), eig_vals(q);
    for (int g = 0; g < G_cl; ++g) {
        std::fill(Sxx_g.begin(), Sxx_g.end(), 0.0);
        for (int i : cluster_groups[g]) {
            for (int col = 0; col < q; ++col) {
                double ec = E_res[static_cast<size_t>(col) * n_c + i];
                for (int row = 0; row < q; ++row) {
                    Sxx_g[col * q + row] += E_res[static_cast<size_t>(row) * n_c + i] * ec;
                }
            }
        }
        for (int col = 0; col < q; ++col) {
            for (int row = 0; row < q; ++row) {
                double acc = 0.0;
                for (int k = 0; k < q; ++k) acc += Sxx_g[k * q + row] * S_inv[col * q + k];
                M[col * q + row] = (row == col ? 1.0 : 0.0) - acc;
            }
        }
        if (q == 1) {
            A_groups_out[g][0] = 1.0 / std::max(1e-2, M[0]);
        } else {
            for (int col = 0; col < q; ++col) {
                for (int row = 0; row < q; ++row) {
                    M_sym[col * q + row] = 0.5 * (M[col * q + row] + M[row * q + col]);
                }
            }
            char jobv = 'V', uplo_l = 'L';
            int lwork = -1, info = 0;
            double wkopt = 0.0;
            F77_CALL(dsyev)(&jobv, &uplo_l, &q, M_sym.data(), &q, eig_vals.data(), &wkopt, &lwork, &info FCONE FCONE);
            lwork = std::max(3 * q, static_cast<int>(wkopt) + 16);
            std::vector<double> work(lwork, 0.0);
            F77_CALL(dsyev)(&jobv, &uplo_l, &q, M_sym.data(), &q, eig_vals.data(), work.data(), &lwork, &info FCONE FCONE);
            if (info == 0) {
                std::fill(A_groups_out[g].begin(), A_groups_out[g].end(), 0.0);
                for (int k = 0; k < q; ++k) {
                    double inv_ev = 1.0 / std::max(1e-2, eig_vals[k]);
                    const double* qk = M_sym.data() + static_cast<size_t>(k) * q;
                    for (int col = 0; col < q; ++col) {
                        for (int row = 0; row < q; ++row) {
                            A_groups_out[g][col * q + row] += inv_ev * qk[row] * qk[col];
                        }
                    }
                }
            } else {
                for (int d = 0; d < q; ++d) A_groups_out[g][d * q + d] = 1.0;
            }
        }
    }
}

// Precompute observation-level hat diagonals h_i = 1/n_c + ||U_i||^2 + e_tilde_i' S_inv e_tilde_i (clamped <= 0.99)
static void precompute_hc3_leverage(
    int n_c, int q, int fwl_rank,
    const std::vector<double>& U_basis,
    const std::vector<double>& E_res,
    const std::vector<double>& S_inv,
    std::vector<double>& inv_one_minus_h_out
) {
    inv_one_minus_h_out.assign(n_c, 1.0);
    double base_h = 1.0 / static_cast<double>(std::max(1, n_c));
    for (int i = 0; i < n_c; ++i) {
        double hi = base_h;
        if (fwl_rank > 0 && !U_basis.empty()) {
            for (int r_i = 0; r_i < fwl_rank; ++r_i) {
                double u = U_basis[static_cast<size_t>(r_i) * n_c + i];
                hi += u * u;
            }
        }
        for (int a = 0; a < q; ++a) {
            double ea = E_res[static_cast<size_t>(a) * n_c + i];
            double se = 0.0;
            for (int b = 0; b < q; ++b) se += S_inv[b * q + a] * E_res[static_cast<size_t>(b) * n_c + i];
            hi += ea * se;
        }
        hi = std::max(0.0, std::min(0.99, hi));
        inv_one_minus_h_out[i] = 1.0 / (1.0 - hi);
    }
}

static int compute_clade_sandwich_cov(
    int n_c, int p, int q, int dof_c, int ortho_mode, bool small_sample_dml,
    bool cluster_requested, int min_clusters, int cov_mode,
    const std::vector<double>& E_res,
    const std::vector<double>& G_res,
    const std::vector<double>& S_inv,
    const std::vector<double>& Beta_c,
    const std::vector<std::vector<int>>& cluster_groups,
    const std::vector<std::vector<double>>* A_cr3,
    const std::vector<double>* inv_1mh_hc3,
    std::vector<double>& Cov_out,
    int n_threads = 1,
    double* scale_out = nullptr
) {
    int q2 = q * q;
    Cov_out.assign(static_cast<size_t>(p) * q2, 0.0);

    int G_cl = static_cast<int>(cluster_groups.size());
    int req_cl = std::max(min_clusters, q + 2);
    bool use_cr1 = cluster_requested && (G_cl >= req_cl);

    int cov_code = 2;
    double scale_fac = 1.0;

    bool use_cr3_here = use_cr1 && (cov_mode == 1) && (A_cr3 != nullptr) && (static_cast<int>(A_cr3->size()) == G_cl);
    bool use_hc3_here = !use_cr1 && (cov_mode == 1) && (inv_1mh_hc3 != nullptr) && (static_cast<int>(inv_1mh_hc3->size()) == n_c);

    if (use_cr3_here) {
        cov_code = 5;
        scale_fac = static_cast<double>(G_cl - 1) / static_cast<double>(G_cl);
    } else if (use_cr1) {
        cov_code = 1;
        if (ortho_mode == 1 && !small_sample_dml) {
            scale_fac = static_cast<double>(G_cl) / static_cast<double>(G_cl - 1);
        } else {
            scale_fac = (static_cast<double>(G_cl) / static_cast<double>(G_cl - 1)) *
                        (static_cast<double>(n_c - 1) / static_cast<double>(std::max(1, dof_c)));
        }
    } else if (cluster_requested) {
        cov_code = use_hc3_here ? 7 : 4;
        scale_fac = use_hc3_here ? 1.0 :
            ((ortho_mode == 1 && !small_sample_dml) ? 1.0 : (static_cast<double>(n_c) / static_cast<double>(std::max(1, dof_c))));
    } else if (ortho_mode == 1) {
        cov_code = use_hc3_here ? 6 : 3;
        scale_fac = use_hc3_here ? 1.0 :
            (small_sample_dml ? (static_cast<double>(n_c) / static_cast<double>(std::max(1, n_c - q - 1))) : 1.0);
    } else {
        cov_code = use_hc3_here ? 6 : 2;
        scale_fac = use_hc3_here ? 1.0 : (static_cast<double>(n_c) / static_cast<double>(std::max(1, dof_c)));
    }

    if (scale_out) *scale_out = scale_fac;
#ifndef _OPENMP
    (void)n_threads;
#endif

    #pragma omp parallel num_threads(n_threads)
    {
        std::vector<double> Omega(q2), tmp(q2), score_g(q), score_adj(q);

        #pragma omp for schedule(static)
        for (int j = 0; j < p; ++j) {
            const double* g_col = G_res.data() + static_cast<size_t>(j) * n_c;
            const double* b_col = Beta_c.data() + static_cast<size_t>(j) * q;
            std::fill(Omega.begin(), Omega.end(), 0.0);

            if (use_cr1) {
                for (int g = 0; g < G_cl; ++g) {
                    std::fill(score_g.begin(), score_g.end(), 0.0);
                    for (int i : cluster_groups[g]) {
                        double fit = 0.0;
                        for (int a = 0; a < q; ++a) fit += E_res[static_cast<size_t>(a) * n_c + i] * b_col[a];
                        double eps = g_col[i] - fit;
                        for (int a = 0; a < q; ++a) score_g[a] += E_res[static_cast<size_t>(a) * n_c + i] * eps;
                    }
                    const double* s_use = score_g.data();
                    if (use_cr3_here) {
                        const auto& Ag = (*A_cr3)[g];
                        for (int a = 0; a < q; ++a) {
                            double acc = 0.0;
                            for (int b = 0; b < q; ++b) acc += Ag[b * q + a] * score_g[b];
                            score_adj[a] = acc;
                        }
                        s_use = score_adj.data();
                    }
                    for (int b = 0; b < q; ++b) {
                        for (int a = 0; a < q; ++a) Omega[b * q + a] += s_use[a] * s_use[b];
                    }
                }
            } else {
                for (int i = 0; i < n_c; ++i) {
                    double fit = 0.0;
                    for (int a = 0; a < q; ++a) fit += E_res[static_cast<size_t>(a) * n_c + i] * b_col[a];
                    double eps = g_col[i] - fit;
                    if (use_hc3_here) eps *= (*inv_1mh_hc3)[i];
                    double eps2 = eps * eps;
                    for (int b = 0; b < q; ++b) {
                        double eb = E_res[static_cast<size_t>(b) * n_c + i] * eps2;
                        for (int a = 0; a < q; ++a) Omega[b * q + a] += E_res[static_cast<size_t>(a) * n_c + i] * eb;
                    }
                }
            }

            for (int col = 0; col < q; ++col) {
                for (int row = 0; row < q; ++row) {
                    double acc = 0.0;
                    for (int k = 0; k < q; ++k) acc += S_inv[k * q + row] * Omega[col * q + k];
                    tmp[col * q + row] = acc;
                }
            }
            double* dst = Cov_out.data() + static_cast<size_t>(j) * q2;
            for (int col = 0; col < q; ++col) {
                for (int row = 0; row < q; ++row) {
                    double acc = 0.0;
                    for (int k = 0; k < q; ++k) acc += tmp[k * q + row] * S_inv[col * q + k];
                    dst[col * q + row] = scale_fac * acc;
                }
            }
        }
    }
    return cov_code;
}


// Rademacher sign determined by (draw seed, cluster id): the SAME cluster id receives the SAME sign in
// every clade, so cross-clade dependence induced by shared clusters is preserved under resampling.
static inline double shared_cluster_sign(uint64_t draw_seed, int cluster_id) {
    uint64_t st = draw_seed ^ (static_cast<uint64_t>(static_cast<uint32_t>(cluster_id)) * 0x9e3779b97f4a7c15ULL);
    (void)splitmix64_next(st);
    return (splitmix64_next(st) & 1ULL) ? 1.0 : -1.0;
}

// Pure C++17 thread-safe tail probabilities (replaces Rmath inside OpenMP regions)
static double reg_inc_gamma_q_ts(double a, double x) {
    if (x <= 0.0) return 1.0;
    if (!std::isfinite(x)) return 0.0;
    const double eps = 1e-14;
    const double fpmin = 1e-300;
    double gln = std::lgamma(a);
    if (x < a + 1.0) {
        double ap = a;
        double sum = 1.0 / a;
        double del = sum;
        for (int n = 1; n <= 400; ++n) {
            ap += 1.0;
            del *= x / ap;
            sum += del;
            if (std::fabs(del) < std::fabs(sum) * eps) break;
        }
        double p = sum * std::exp(-x + a * std::log(x) - gln);
        return std::max(0.0, std::min(1.0, 1.0 - p));
    } else {
        double b = x + 1.0 - a;
        double c = 1.0 / fpmin;
        double d = 1.0 / b;
        double h = d;
        for (int i = 1; i <= 400; ++i) {
            double an = -static_cast<double>(i) * (static_cast<double>(i) - a);
            b += 2.0;
            d = an * d + b;
            if (std::fabs(d) < fpmin) d = fpmin;
            c = b + an / c;
            if (std::fabs(c) < fpmin) c = fpmin;
            d = 1.0 / d;
            double del = d * c;
            h *= del;
            if (std::fabs(del - 1.0) < eps) break;
        }
        double q = std::exp(-x + a * std::log(x) - gln) * h;
        return std::max(0.0, std::min(1.0, q));
    }
}

static double betacf_ts(double a, double b, double x) {
    const double eps = 1e-14;
    const double fpmin = 1e-300;
    double qab = a + b, qap = a + 1.0, qam = a - 1.0;
    double c = 1.0;
    double d = 1.0 - qab * x / qap;
    if (std::fabs(d) < fpmin) d = fpmin;
    d = 1.0 / d;
    double h = d;
    for (int m = 1; m <= 400; ++m) {
        double m2 = 2.0 * m;
        double aa = m * (b - m) * x / ((qam + m2) * (a + m2));
        d = 1.0 + aa * d; if (std::fabs(d) < fpmin) d = fpmin;
        c = 1.0 + aa / c; if (std::fabs(c) < fpmin) c = fpmin;
        d = 1.0 / d;
        h *= d * c;
        aa = -(a + m) * (qab + m) * x / ((a + m2) * (qap + m2));
        d = 1.0 + aa * d; if (std::fabs(d) < fpmin) d = fpmin;
        c = 1.0 + aa / c; if (std::fabs(c) < fpmin) c = fpmin;
        d = 1.0 / d;
        double del = d * c;
        h *= del;
        if (std::fabs(del - 1.0) < eps) break;
    }
    return h;
}

static double reg_inc_beta_ts(double a, double b, double x) {
    if (x <= 0.0) return 0.0;
    if (x >= 1.0) return 1.0;
    double log_bt = std::lgamma(a + b) - std::lgamma(a) - std::lgamma(b)
                  + a * std::log(x) + b * std::log(1.0 - x);
    double bt = (log_bt < -740.0) ? 0.0 : std::exp(log_bt);
    if (x < (a + 1.0) / (a + b + 2.0)) {
        return std::max(0.0, std::min(1.0, bt * betacf_ts(a, b, x) / a));
    } else {
        return std::max(0.0, std::min(1.0, 1.0 - bt * betacf_ts(b, a, 1.0 - x) / b));
    }
}

static inline double chisq_sf_ts(double x, double df) {
    if (x <= 0.0) return 1.0;
    if (!std::isfinite(x)) return 0.0;
    if (df == 1.0) return std::erfc(std::sqrt(0.5 * x));
    if (df == 2.0) return std::exp(-0.5 * x);
    return reg_inc_gamma_q_ts(0.5 * df, 0.5 * x);
}

static inline double f_sf_ts(double x, double d1, double d2) {
    if (x <= 0.0) return 1.0;
    if (!std::isfinite(x)) return 0.0;
    double z = d2 / (d2 + d1 * x);
    return reg_inc_beta_ts(0.5 * d2, 0.5 * d1, z);
}

static inline double t_sf_df(double z, double nu) {
    if (!std::isfinite(nu)) return 0.5 * std::erfc(z * 0.70710678118654752440);
    nu = std::max(1.0, nu);
    double x = nu / (nu + z * z);
    double tail = 0.5 * reg_inc_beta_ts(0.5 * nu, 0.5, x);
    return (z >= 0.0) ? tail : (1.0 - tail);
}
static inline double hk_scale(double q_re, double df_het) {
    return (df_het > 0.0) ? std::max(1.0, q_re / df_het) : 1.0;
}

static inline double norm_sf(double z) {
    return 0.5 * std::erfc(z * 0.70710678118654752440);
}

// Cross-clade cluster-robust sandwich covariance Cov(beta_{jc1}, beta_{jc2})
// Non-zero ONLY when clades c1 and c2 share at least one cluster_id.
static void compute_cross_clade_cluster_cov(
    int n_c1, int n_c2, int p, int q,
    double scale_c12, int cov_mode,
    const std::vector<double>& E1, const std::vector<double>& G1,
    const std::vector<double>& S1_inv, const std::vector<double>& Beta1,
    const std::vector<std::vector<int>>& Cl1,
    const std::vector<std::vector<double>>* A1_cr3,
    const std::vector<double>& E2, const std::vector<double>& G2,
    const std::vector<double>& S2_inv, const std::vector<double>& Beta2,
    const std::vector<std::vector<int>>& Cl2,
    const std::vector<std::vector<double>>* A2_cr3,
    const std::vector<std::pair<int, int>>& shared_groups,
    std::vector<double>& CrossCov_out,
    int n_threads = 1
) {
    int q2 = q * q;
    CrossCov_out.assign(static_cast<size_t>(p) * q2, 0.0);
    if (shared_groups.empty()) return;
    bool use_cr3_x = (cov_mode == 1) && (A1_cr3 != nullptr) && (A2_cr3 != nullptr);
#ifndef _OPENMP
    (void)n_threads;
#endif

    #pragma omp parallel num_threads(n_threads)
    {
        std::vector<double> Omega(q2), tmp(q2), s1(q), s2(q), s1a(q), s2a(q);

        #pragma omp for schedule(static)
        for (int j = 0; j < p; ++j) {
            const double* g1 = G1.data() + static_cast<size_t>(j) * n_c1;
            const double* b1 = Beta1.data() + static_cast<size_t>(j) * q;
            const double* g2 = G2.data() + static_cast<size_t>(j) * n_c2;
            const double* b2 = Beta2.data() + static_cast<size_t>(j) * q;
            std::fill(Omega.begin(), Omega.end(), 0.0);

            for (const auto& gp : shared_groups) {
                std::fill(s1.begin(), s1.end(), 0.0);
                for (int i : Cl1[gp.first]) {
                    double fit = 0.0;
                    for (int a = 0; a < q; ++a) fit += E1[static_cast<size_t>(a) * n_c1 + i] * b1[a];
                    double eps = g1[i] - fit;
                    for (int a = 0; a < q; ++a) s1[a] += E1[static_cast<size_t>(a) * n_c1 + i] * eps;
                }
                std::fill(s2.begin(), s2.end(), 0.0);
                for (int i : Cl2[gp.second]) {
                    double fit = 0.0;
                    for (int a = 0; a < q; ++a) fit += E2[static_cast<size_t>(a) * n_c2 + i] * b2[a];
                    double eps = g2[i] - fit;
                    for (int a = 0; a < q; ++a) s2[a] += E2[static_cast<size_t>(a) * n_c2 + i] * eps;
                }
                const double* p1 = s1.data();
                const double* p2 = s2.data();
                if (use_cr3_x) {
                    const auto& A1 = (*A1_cr3)[gp.first];
                    const auto& A2 = (*A2_cr3)[gp.second];
                    for (int a = 0; a < q; ++a) {
                        double acc1 = 0.0, acc2 = 0.0;
                        for (int b = 0; b < q; ++b) {
                            acc1 += A1[b * q + a] * s1[b];
                            acc2 += A2[b * q + a] * s2[b];
                        }
                        s1a[a] = acc1; s2a[a] = acc2;
                    }
                    p1 = s1a.data(); p2 = s2a.data();
                }
                for (int b = 0; b < q; ++b) {
                    for (int a = 0; a < q; ++a) Omega[b * q + a] += p1[a] * p2[b];
                }
            }

            // S1_inv * Omega * S2_inv
            for (int col = 0; col < q; ++col) {
                for (int row = 0; row < q; ++row) {
                    double acc = 0.0;
                    for (int k = 0; k < q; ++k) acc += S1_inv[k * q + row] * Omega[col * q + k];
                    tmp[col * q + row] = acc;
                }
            }
            double* dst = CrossCov_out.data() + static_cast<size_t>(j) * q2;
            for (int col = 0; col < q; ++col) {
                for (int row = 0; row < q; ++row) {
                    double acc = 0.0;
                    for (int k = 0; k < q; ++k) acc += tmp[k * q + row] * S2_inv[col * q + k];
                    dst[col * q + row] = scale_c12 * acc;
                }
            }
        }
    }
}

static double compute_re_wald_from_betas(
    int C_est, int q, double df_het,
    const std::vector<double>& beta_flat,
    const std::vector<double>& W_all_c,
    const std::vector<double>& W_tot,
    const std::vector<double>& W_tot_inv,
    double c_dl,
    const std::vector<std::vector<double>>& Cov_est,
    int j,
    std::vector<double>& rhs_fe, std::vector<double>& b_fe, std::vector<double>& diff,
    std::vector<double>& V_c, std::vector<double>& W_re_c, std::vector<double>& W_re_tot,
    std::vector<double>& rhs_re, std::vector<double>& b_re, std::vector<double>& chol_buf
) {
    int q2 = q * q;
    std::fill(rhs_fe.begin(), rhs_fe.end(), 0.0);
    for (int c = 0; c < C_est; ++c) {
        const double* Wc = W_all_c.data() + static_cast<size_t>(c) * q2;
        const double* bc = beta_flat.data() + static_cast<size_t>(c) * q;
        for (int a = 0; a < q; ++a) {
            for (int b = 0; b < q; ++b) rhs_fe[a] += Wc[b * q + a] * bc[b];
        }
    }
    for (int a = 0; a < q; ++a) {
        double acc = 0.0;
        for (int b = 0; b < q; ++b) acc += W_tot_inv[b * q + a] * rhs_fe[b];
        b_fe[a] = acc;
    }
    double w_fe = 0.0;
    for (int a = 0; a < q; ++a) {
        double wb = 0.0;
        for (int b = 0; b < q; ++b) wb += W_tot[b * q + a] * b_fe[b];
        w_fe += b_fe[a] * wb;
    }
    w_fe = std::max(0.0, w_fe);

    double q_het = 0.0;
    for (int c = 0; c < C_est; ++c) {
        const double* Wc = W_all_c.data() + static_cast<size_t>(c) * q2;
        const double* bc = beta_flat.data() + static_cast<size_t>(c) * q;
        for (int a = 0; a < q; ++a) diff[a] = bc[a] - b_fe[a];
        for (int a = 0; a < q; ++a) {
            double wd = 0.0;
            for (int b = 0; b < q; ++b) wd += Wc[b * q + a] * diff[b];
            q_het += diff[a] * wd;
        }
    }
    q_het = std::max(0.0, q_het);
    double tau2_b = std::max(0.0, (q_het - df_het) / c_dl);
    if (tau2_b <= 1e-12) return w_fe;

    std::fill(W_re_tot.begin(), W_re_tot.end(), 0.0);
    std::fill(rhs_re.begin(), rhs_re.end(), 0.0);
    for (int c = 0; c < C_est; ++c) {
        const double* cov_ptr = Cov_est[c].data() + static_cast<size_t>(j) * q2;
        std::copy(cov_ptr, cov_ptr + q2, V_c.begin());
        for (int d = 0; d < q; ++d) V_c[d * q + d] += tau2_b;
        if (!invert_spd_small(V_c, q, W_re_c, chol_buf)) return w_fe;
        const double* bc = beta_flat.data() + static_cast<size_t>(c) * q;
        for (int a = 0; a < q; ++a) {
            for (int b = 0; b < q; ++b) {
                double wr_ab = W_re_c[b * q + a];
                W_re_tot[b * q + a] += wr_ab;
                rhs_re[a] += wr_ab * bc[b];
            }
        }
    }
    if (!invert_spd_small(W_re_tot, q, V_c, chol_buf)) return w_fe;
    for (int a = 0; a < q; ++a) {
        double acc = 0.0;
        for (int b = 0; b < q; ++b) acc += V_c[b * q + a] * rhs_re[b];
        b_re[a] = acc;
    }
    double wre_val = 0.0;
    for (int a = 0; a < q; ++a) {
        double wb = 0.0;
        for (int b = 0; b < q; ++b) wb += W_re_tot[b * q + a] * b_re[b];
        wre_val += b_re[a] * wb;
    }
    return std::max(0.0, wre_val);
}


// Trust-region solver for min_{||x||_2 = delta} (x - y)^T diag(lam)^{-1} (x - y),
// with ||y||_2 < delta and 0 < lam[0] <= ... <= lam[q-1].
static double exact_mahalanobis_boundary_min(
    const std::vector<double>& y,
    const std::vector<double>& lam,
    double delta
) {
    int q = static_cast<int>(y.size());
    double lam_max = lam[q - 1];
    if (lam_max <= 1e-15) return 0.0;
    double delta2 = delta * delta;
    double tol_lam = 1e-12 * lam_max;

    double y_max_sq = 0.0;
    for (int k = 0; k < q; ++k) {
        if (lam_max - lam[k] <= tol_lam) y_max_sq += y[k] * y[k];
    }

    double mu_star = -1.0 / lam_max;
    if (y_max_sq <= 1e-24 * delta2) {
        double rem_norm2 = 0.0;
        for (int k = 0; k < q; ++k) {
            if (lam_max - lam[k] > tol_lam) {
                double denom = 1.0 + mu_star * lam[k];
                double xk = y[k] / denom;
                rem_norm2 += xk * xk;
            }
        }
        if (rem_norm2 <= delta2) {
            double obj = 0.0;
            for (int k = 0; k < q; ++k) {
                if (lam_max - lam[k] > tol_lam) {
                    double denom = 1.0 + mu_star * lam[k];
                    double xk = y[k] / denom;
                    double d = xk - y[k];
                    obj += (d * d) / lam[k];
                }
            }
            obj += (delta2 - rem_norm2) / lam_max;
            return std::max(0.0, obj);
        }
    }

    double lo = -1.0 / lam_max;
    double hi = 0.0;
    double step = 0.5 / lam_max;
    double mu_lo = hi - step;
    for (int iter = 0; iter < 80; ++iter) {
        double fval = 0.0;
        for (int k = 0; k < q; ++k) {
            double denom = 1.0 + mu_lo * lam[k];
            if (denom <= 0.0) { fval = 1e300; break; }
            double xk = y[k] / denom;
            fval += xk * xk;
        }
        if (fval >= delta2) { lo = mu_lo; break; }
        mu_lo = 0.5 * (mu_lo + (-1.0 / lam_max));
    }

    for (int iter = 0; iter < 70; ++iter) {
        double mid = 0.5 * (lo + hi);
        double fval = 0.0;
        for (int k = 0; k < q; ++k) {
            double denom = 1.0 + mid * lam[k];
            double xk = y[k] / denom;
            fval += xk * xk;
        }
        if (fval > delta2) lo = mid; else hi = mid;
    }

    double mu = 0.5 * (lo + hi);
    double obj = 0.0;
    for (int k = 0; k < q; ++k) {
        double denom = 1.0 + mu * lam[k];
        double xk = y[k] / denom;
        double d = xk - y[k];
        obj += (d * d) / lam[k];
    }
    return std::max(0.0, obj);
}

// Eigenvalue-floored SPD projection of symmetric D x D matrix A,
// optionally returning A^{-1} and lower Cholesky factor L.
static bool project_spd_joint(
    std::vector<double>& A,
    int D,
    std::vector<double>* A_inv_out,
    std::vector<double>* L_out
) {
    // Symmetrize
    for (int col = 0; col < D; ++col) {
        for (int row = col + 1; row < D; ++row) {
            double avg = 0.5 * (A[col * D + row] + A[row * D + col]);
            A[col * D + row] = avg;
            A[row * D + col] = avg;
        }
    }
    std::vector<double> eig_mat = A;
    std::vector<double> eig_vals(D, 0.0);
    char jobv = 'V', uplo_l = 'L';
    int lwork = -1, info = 0;
    double wkopt = 0.0;
    F77_CALL(dsyev)(&jobv, &uplo_l, &D, eig_mat.data(), &D, eig_vals.data(), &wkopt, &lwork, &info FCONE FCONE);
    if (info != 0) return false;
    lwork = std::max(3 * D, static_cast<int>(wkopt) + 16);
    std::vector<double> work(lwork, 0.0);
    F77_CALL(dsyev)(&jobv, &uplo_l, &D, eig_mat.data(), &D, eig_vals.data(), work.data(), &lwork, &info FCONE FCONE);
    if (info != 0) return false;

    double lam_max = std::max(eig_vals[D - 1], 1e-12);
    double floor_val = std::max(1e-8 * lam_max, 1e-12);
    for (int k = 0; k < D; ++k) {
        if (eig_vals[k] < floor_val) eig_vals[k] = floor_val;
    }

    // Reconstruct PSD A = Q * diag(eig_vals) * Q^T
    std::fill(A.begin(), A.end(), 0.0);
    for (int k = 0; k < D; ++k) {
        double lk = eig_vals[k];
        const double* qk = eig_mat.data() + static_cast<size_t>(k) * D;
        for (int col = 0; col < D; ++col) {
            double c_val = lk * qk[col];
            for (int row = 0; row < D; ++row) {
                A[col * D + row] += c_val * qk[row];
            }
        }
    }

    if (A_inv_out) {
        A_inv_out->assign(static_cast<size_t>(D) * D, 0.0);
        for (int k = 0; k < D; ++k) {
            double inv_lk = 1.0 / eig_vals[k];
            const double* qk = eig_mat.data() + static_cast<size_t>(k) * D;
            for (int col = 0; col < D; ++col) {
                double c_val = inv_lk * qk[col];
                for (int row = 0; row < D; ++row) {
                    (*A_inv_out)[col * D + row] += c_val * qk[row];
                }
            }
        }
    }

    if (L_out) {
        *L_out = A;
        int info_c = 0;
        F77_CALL(dpotrf)(&uplo_l, &D, L_out->data(), &D, &info_c FCONE);
        if (info_c != 0) return false;
        for (int col = 0; col < D; ++col) {
            for (int row = 0; row < col; ++row) (*L_out)[col * D + row] = 0.0;
        }
    }
    return true;
}

static void evaluate_cross_clade_snp(
    int j, int C_est, int q, double df_het,
    const std::vector<std::vector<double>>& Beta_est,
    const std::vector<std::vector<double>>& Cov_est,
    const std::vector<std::vector<double>>& CrossCov_est,
    bool do_equiv, double delta_equiv, double alpha_equiv, int n_boot_equiv,
    int n_re_boot, uint64_t seed_j,
    double& out_w_fe, double& out_q_het, double& out_mvi2, double& out_tau2,
    double& out_w_re, double& out_max_clade_w, double& out_min_clade_p_raw,
    double& out_delta_hat, double& out_ucb_delta, double& out_p_equiv,
    double& out_p_equiv_iut,
    double& out_p_re_param_boot,
    double* out_beta_fe, double* out_beta_re, double* out_se_re,
    std::vector<double>& W_tot, std::vector<double>& W_tot_inv, std::vector<double>& W_sq,
    std::vector<double>& rhs_fe, std::vector<double>& b_fe, std::vector<double>& diff,
    std::vector<double>& W_c_cur, std::vector<double>& V_c, std::vector<double>& W_re_c,
    std::vector<double>& W_re_tot, std::vector<double>& rhs_re, std::vector<double>& b_re,
    std::vector<double>& chol_buf, std::vector<double>& W_all_c, std::vector<double>& L_all_c,
    std::vector<double>& z_buf, std::vector<double>& M_draws,
    const std::vector<double>& df_t, bool hk,
    const std::vector<double>& df_clade_ref, int clade_ref_mode
) {
    std::fill(W_tot.begin(), W_tot.end(), 0.0);
    std::fill(W_sq.begin(), W_sq.end(), 0.0);
    std::fill(rhs_fe.begin(), rhs_fe.end(), 0.0);
    double max_cw = 0.0;
    double min_cp = 1.0;
    int q2 = q * q;
    out_p_equiv_iut = 1.0;
    out_p_re_param_boot = NA_REAL;

    for (int c = 0; c < C_est; ++c) {
        const double* cov_ptr = Cov_est[c].data() + static_cast<size_t>(j) * q2;
        std::copy(cov_ptr, cov_ptr + q2, V_c.begin());
        if (!invert_spd_small(V_c, q, W_c_cur, chol_buf)) {
            out_w_fe = out_q_het = out_mvi2 = out_tau2 = out_w_re = out_max_clade_w = 0.0;
            out_min_clade_p_raw = 1.0;
            out_delta_hat = out_ucb_delta = NA_REAL;
            out_p_equiv = 1.0;
            if (out_beta_fe) std::fill(out_beta_fe, out_beta_fe + q, 0.0);
            if (out_beta_re) std::fill(out_beta_re, out_beta_re + q, 0.0);
            if (out_se_re)   std::fill(out_se_re, out_se_re + q, NA_REAL);
            return;
        }
        std::copy(W_c_cur.begin(), W_c_cur.end(), W_all_c.data() + static_cast<size_t>(c) * q2);
        const double* b_jc = Beta_est[c].data() + static_cast<size_t>(j) * q;
        double cw = 0.0;
        for (int a = 0; a < q; ++a) {
            double wb = 0.0;
            for (int b = 0; b < q; ++b) {
                double wab = W_c_cur[b * q + a];
                W_tot[b * q + a] += wab;
                rhs_fe[a] += wab * b_jc[b];
                wb += wab * b_jc[b];
            }
            cw += b_jc[a] * wb;
        }
        double cw_pos = std::max(0.0, cw);
        max_cw = std::max(max_cw, cw_pos);
        double p_c = (clade_ref_mode == 1 && std::isfinite(df_clade_ref[c]))
            ? f_sf_ts(cw_pos / static_cast<double>(q), static_cast<double>(q), std::max(1.0, df_clade_ref[c]))
            : chisq_sf_ts(cw_pos, static_cast<double>(q));
        if (std::isfinite(p_c) && p_c < min_cp) min_cp = p_c;
        for (int col = 0; col < q; ++col) {
            for (int row = 0; row < q; ++row) {
                double acc = 0.0;
                for (int k = 0; k < q; ++k) acc += W_c_cur[k * q + row] * W_c_cur[col * q + k];
                W_sq[col * q + row] += acc;
            }
        }
    }
    out_max_clade_w = max_cw;
    out_min_clade_p_raw = min_cp;

    if (!invert_spd_small(W_tot, q, W_tot_inv, chol_buf)) {
        out_w_fe = out_q_het = out_mvi2 = out_tau2 = out_w_re = 0.0;
        out_delta_hat = out_ucb_delta = NA_REAL;
        out_p_equiv = 1.0;
        return;
    }
    for (int a = 0; a < q; ++a) {
        double acc = 0.0;
        for (int b = 0; b < q; ++b) acc += W_tot_inv[b * q + a] * rhs_fe[b];
        b_fe[a] = acc;
    }

    double w_fe = 0.0;
    for (int a = 0; a < q; ++a) {
        double wb = 0.0;
        for (int b = 0; b < q; ++b) wb += W_tot[b * q + a] * b_fe[b];
        w_fe += b_fe[a] * wb;
    }
    w_fe = std::max(0.0, w_fe);

    double q_het = 0.0;
    for (int c = 0; c < C_est; ++c) {
        const double* W_c_p = W_all_c.data() + static_cast<size_t>(c) * q2;
        const double* b_jc = Beta_est[c].data() + static_cast<size_t>(j) * q;
        for (int a = 0; a < q; ++a) diff[a] = b_jc[a] - b_fe[a];
        for (int a = 0; a < q; ++a) {
            double wd = 0.0;
            for (int b = 0; b < q; ++b) wd += W_c_p[b * q + a] * diff[b];
            q_het += diff[a] * wd;
        }
    }
    q_het = std::max(0.0, q_het);
    double q_re_cur = q_het;  // Q under RE weights (equals q_het when tau2 == 0); used for the Hartung-Knapp scale
    double mvi2 = (q_het > df_het && q_het > 1e-12) ? ((q_het - df_het) / q_het) : 0.0;

    double tr_w = 0.0, tr_winv_wsq = 0.0;
    for (int d = 0; d < q; ++d) {
        tr_w += W_tot[d * q + d];
        for (int k = 0; k < q; ++k) tr_winv_wsq += W_tot_inv[k * q + d] * W_sq[d * q + k];
    }
    double c_dl = std::max(1e-8, tr_w - tr_winv_wsq);
    double tau2 = std::max(0.0, (q_het - df_het) / c_dl);

    double w_re = w_fe;
    b_re = b_fe;
    std::vector<double> Cov_re = W_tot_inv;

    if (tau2 > 1e-12) {
        std::fill(W_re_tot.begin(), W_re_tot.end(), 0.0);
        std::fill(rhs_re.begin(), rhs_re.end(), 0.0);
        bool all_ok = true;
        for (int c = 0; c < C_est; ++c) {
            const double* cov_ptr = Cov_est[c].data() + static_cast<size_t>(j) * q2;
            std::copy(cov_ptr, cov_ptr + q2, V_c.begin());
            for (int d = 0; d < q; ++d) V_c[d * q + d] += tau2;
            if (!invert_spd_small(V_c, q, W_re_c, chol_buf)) { all_ok = false; break; }
            const double* b_jc = Beta_est[c].data() + static_cast<size_t>(j) * q;
            for (int a = 0; a < q; ++a) {
                for (int b = 0; b < q; ++b) {
                    double wr_ab = W_re_c[b * q + a];
                    W_re_tot[b * q + a] += wr_ab;
                    rhs_re[a] += wr_ab * b_jc[b];
                }
            }
        }
        if (all_ok && invert_spd_small(W_re_tot, q, V_c, chol_buf)) {
            Cov_re = V_c;
            for (int a = 0; a < q; ++a) {
                double acc = 0.0;
                for (int b = 0; b < q; ++b) acc += Cov_re[b * q + a] * rhs_re[b];
                b_re[a] = acc;
            }
            double wre_val = 0.0;
            for (int a = 0; a < q; ++a) {
                double wb = 0.0;
                for (int b = 0; b < q; ++b) wb += W_re_tot[b * q + a] * b_re[b];
                wre_val += b_re[a] * wb;
            }
            w_re = std::max(0.0, wre_val);
            {   // Q_RE = sum_c (b_c - mu_RE)' (V_c + tau2 I)^{-1} (b_c - mu_RE)
                double qre = 0.0; bool ok_q = true;
                for (int c = 0; c < C_est && ok_q; ++c) {
                    const double* cov_ptr = Cov_est[c].data() + static_cast<size_t>(j) * q2;
                    std::copy(cov_ptr, cov_ptr + q2, V_c.begin());
                    for (int d = 0; d < q; ++d) V_c[d * q + d] += tau2;
                    if (!invert_spd_small(V_c, q, W_re_c, chol_buf)) { ok_q = false; break; }
                    const double* b_jc = Beta_est[c].data() + static_cast<size_t>(j) * q;
                    for (int a = 0; a < q; ++a) diff[a] = b_jc[a] - b_re[a];
                    for (int a = 0; a < q; ++a) {
                        double wd = 0.0;
                        for (int b = 0; b < q; ++b) wd += W_re_c[b * q + a] * diff[b];
                        qre += diff[a] * wd;
                    }
                }
                if (ok_q) q_re_cur = std::max(0.0, qre);
            }
        }
    }


    // Assemble joint covariance V_joint and run correlated GLS if shared-cluster blocks exist.
    bool has_cross_cov = false;
    for (size_t pi = 0; pi < CrossCov_est.size(); ++pi) {
        if (!CrossCov_est[pi].empty()) { has_cross_cov = true; break; }
    }

    int D_joint = C_est * q;
    std::vector<double> V_joint;
    std::vector<double> L_joint;
    bool joint_psd_ok = false;

    if (has_cross_cov && D_joint > 0) {
        V_joint.assign(static_cast<size_t>(D_joint) * D_joint, 0.0);
        for (int c = 0; c < C_est; ++c) {
            const double* vc = Cov_est[c].data() + static_cast<size_t>(j) * q2;
            for (int col = 0; col < q; ++col) {
                for (int row = 0; row < q; ++row) {
                    V_joint[(c * q + col) * D_joint + (c * q + row)] = vc[col * q + row];
                }
            }
        }
        int pi_cur = 0;
        for (int c1 = 0; c1 < C_est; ++c1) {
            for (int c2 = c1 + 1; c2 < C_est; ++c2) {
                if (pi_cur < static_cast<int>(CrossCov_est.size()) && !CrossCov_est[pi_cur].empty()) {
                    const double* cc = CrossCov_est[pi_cur].data() + static_cast<size_t>(j) * q2;
                    for (int col = 0; col < q; ++col) {
                        for (int row = 0; row < q; ++row) {
                            double val = cc[col * q + row];
                            V_joint[(c2 * q + col) * D_joint + (c1 * q + row)] = val;
                            V_joint[(c1 * q + row) * D_joint + (c2 * q + col)] = val;
                        }
                    }
                }
                pi_cur++;
            }
        }

        std::vector<double> Omega0;
        joint_psd_ok = project_spd_joint(V_joint, D_joint, &Omega0, &L_joint);
        if (joint_psd_ok) {
            // Stacked beta vector b_stack (length D_joint)
            std::vector<double> b_stack(D_joint, 0.0);
            for (int c = 0; c < C_est; ++c) {
                const double* b_jc = Beta_est[c].data() + static_cast<size_t>(j) * q;
                for (int a = 0; a < q; ++a) b_stack[c * q + a] = b_jc[a];
            }
            // Fixed-effects GLS: W_fe = X^T Omega0 X (sum of all q x q blocks of Omega0)
            std::vector<double> W_fe_g(q2, 0.0), rhs_fe_g(q, 0.0), W_fe_g_inv(q2, 0.0);
            for (int c1 = 0; c1 < C_est; ++c1) {
                for (int c2 = 0; c2 < C_est; ++c2) {
                    for (int col = 0; col < q; ++col) {
                        for (int row = 0; row < q; ++row) {
                            double om = Omega0[(c2 * q + col) * D_joint + (c1 * q + row)];
                            W_fe_g[col * q + row] += om;
                            rhs_fe_g[row] += om * b_stack[c2 * q + col];
                        }
                    }
                }
            }
            if (invert_spd_small(W_fe_g, q, W_fe_g_inv, chol_buf)) {
                for (int a = 0; a < q; ++a) {
                    double acc = 0.0;
                    for (int b = 0; b < q; ++b) acc += W_fe_g_inv[b * q + a] * rhs_fe_g[b];
                    b_fe[a] = acc;
                }
                double wfe_g = 0.0;
                for (int a = 0; a < q; ++a) {
                    double wb = 0.0;
                    for (int b = 0; b < q; ++b) wb += W_fe_g[b * q + a] * b_fe[b];
                    wfe_g += b_fe[a] * wb;
                }
                w_fe = std::max(0.0, wfe_g);

                // Correlated Cochran Q_het = r^T Omega0 r
                std::vector<double> r_vec(D_joint, 0.0);
                for (int c = 0; c < C_est; ++c) {
                    for (int a = 0; a < q; ++a) r_vec[c * q + a] = b_stack[c * q + a] - b_fe[a];
                }
                double qhet_g = 0.0;
                for (int r_i = 0; r_i < D_joint; ++r_i) {
                    double om_r = 0.0;
                    for (int c_i = 0; c_i < D_joint; ++c_i) om_r += Omega0[c_i * D_joint + r_i] * r_vec[c_i];
                    qhet_g += r_vec[r_i] * om_r;
                }
                q_het = std::max(0.0, qhet_g);
                q_re_cur = q_het;
                mvi2 = (q_het > df_het && q_het > 1e-12) ? ((q_het - df_het) / q_het) : 0.0;

                // Correlated DL denominator: c_dl = tr(Omega0) - tr(W_fe_g^{-1} (X^T Omega0^2 X))
                double tr_om0 = 0.0;
                for (int i = 0; i < D_joint; ++i) tr_om0 += Omega0[i * D_joint + i];
                // Compute S_block(row_q, col_q) = sum_{k=0}^{D-1} (sum_{c1} Omega0[k, c1*q+row]) * (sum_{c2} Omega0[k, c2*q+col])
                std::vector<double> OmX(static_cast<size_t>(D_joint) * q, 0.0);
                for (int k = 0; k < D_joint; ++k) {
                    for (int c = 0; c < C_est; ++c) {
                        for (int a = 0; a < q; ++a) {
                            OmX[a * D_joint + k] += Omega0[(c * q + a) * D_joint + k];
                        }
                    }
                }
                std::vector<double> XOm2X(q2, 0.0);
                for (int col = 0; col < q; ++col) {
                    for (int row = 0; row < q; ++row) {
                        double acc = 0.0;
                        for (int k = 0; k < D_joint; ++k) acc += OmX[row * D_joint + k] * OmX[col * D_joint + k];
                        XOm2X[col * q + row] = acc;
                    }
                }
                double tr_sub = 0.0;
                for (int d = 0; d < q; ++d) {
                    for (int k = 0; k < q; ++k) tr_sub += W_fe_g_inv[k * q + d] * XOm2X[d * q + k];
                }
                c_dl = std::max(1e-8, tr_om0 - tr_sub);
                tau2 = std::max(0.0, (q_het - df_het) / c_dl);

                b_re = b_fe;
                w_re = w_fe;
                Cov_re = W_fe_g_inv;

                if (tau2 > 1e-12) {
                    std::vector<double> Sig_tot = V_joint;
                    for (int i = 0; i < D_joint; ++i) Sig_tot[i * D_joint + i] += tau2;
                    std::vector<double> Omega_re;
                    if (project_spd_joint(Sig_tot, D_joint, &Omega_re, nullptr)) {
                        std::vector<double> W_re_g(q2, 0.0), rhs_re_g(q, 0.0), Cov_re_g(q2, 0.0);
                        for (int c1 = 0; c1 < C_est; ++c1) {
                            for (int c2 = 0; c2 < C_est; ++c2) {
                                for (int col = 0; col < q; ++col) {
                                    for (int row = 0; row < q; ++row) {
                                        double om = Omega_re[(c2 * q + col) * D_joint + (c1 * q + row)];
                                        W_re_g[col * q + row] += om;
                                        rhs_re_g[row] += om * b_stack[c2 * q + col];
                                    }
                                }
                            }
                        }
                        if (invert_spd_small(W_re_g, q, Cov_re_g, chol_buf)) {
                            Cov_re = Cov_re_g;
                            for (int a = 0; a < q; ++a) {
                                double acc = 0.0;
                                for (int b = 0; b < q; ++b) acc += Cov_re[b * q + a] * rhs_re_g[b];
                                b_re[a] = acc;
                            }
                            double wre_g = 0.0;
                            for (int a = 0; a < q; ++a) {
                                double wb = 0.0;
                                for (int b = 0; b < q; ++b) wb += W_re_g[b * q + a] * b_re[b];
                                wre_g += b_re[a] * wb;
                            }
                            w_re = std::max(0.0, wre_g);
                            {   // Q_RE = r' Omega_re r with r = b_stack - X mu_RE
                                double qre = 0.0;
                                std::vector<double> r2(D_joint, 0.0);
                                for (int c = 0; c < C_est; ++c)
                                    for (int a = 0; a < q; ++a) r2[c * q + a] = b_stack[c * q + a] - b_re[a];
                                for (int r_i = 0; r_i < D_joint; ++r_i) {
                                    double om_r = 0.0;
                                    for (int c_i = 0; c_i < D_joint; ++c_i) om_r += Omega_re[c_i * D_joint + r_i] * r2[c_i];
                                    qre += r2[r_i] * om_r;
                                }
                                q_re_cur = std::max(0.0, qre);
                            }
                        }
                    }
                }
            }
        }
    }

    out_w_fe  = w_fe;
    out_q_het = q_het;
    out_mvi2  = mvi2;
    out_tau2  = tau2;
    double hk_s = hk ? hk_scale(q_re_cur, df_het) : 1.0;  // Hartung-Knapp-type variance inflation (>= 1)
    out_w_re  = w_re / hk_s;
    if (out_beta_fe) std::copy(b_fe.begin(), b_fe.end(), out_beta_fe);
    if (out_beta_re) std::copy(b_re.begin(), b_re.end(), out_beta_re);
    if (out_se_re) {
        for (int d = 0; d < q; ++d) out_se_re[d] = std::sqrt(std::max(1e-12, hk_s * Cov_re[d * q + d]));
    }

    if (do_equiv) {
        double d_max = 0.0;
        for (int c1 = 0; c1 < C_est; ++c1) {
            const double* b1 = Beta_est[c1].data() + static_cast<size_t>(j) * q;
            for (int c2 = c1 + 1; c2 < C_est; ++c2) {
                const double* b2 = Beta_est[c2].data() + static_cast<size_t>(j) * q;
                double n2 = 0.0;
                for (int a = 0; a < q; ++a) { double dd = b1[a] - b2[a]; n2 += dd * dd; }
                d_max = std::max(d_max, std::sqrt(n2));
            }
        }
        out_delta_hat = d_max;

        bool chol_ok = true;
        for (int c = 0; c < C_est; ++c) {
            const double* cov_ptr = Cov_est[c].data() + static_cast<size_t>(j) * q2;
            std::copy(cov_ptr, cov_ptr + q2, V_c.begin());
            if (!cholesky_lower_small(V_c, q, chol_buf)) { chol_ok = false; break; }
            std::copy(chol_buf.begin(), chol_buf.end(), L_all_c.data() + static_cast<size_t>(c) * q2);
        }

        if (!chol_ok || n_boot_equiv <= 0) {
            out_ucb_delta = NA_REAL;
            out_p_equiv = 1.0;
        } else {
            uint64_t rng_st = seed_j;
            int n_exceed = 0;
            double margin = delta_equiv - d_max;
            std::vector<double> eps_joint(D_joint, 0.0);
            for (int b_i = 0; b_i < n_boot_equiv; ++b_i) {
                if (joint_psd_ok) {
                    for (int k = 0; k < D_joint; ++k) eps_joint[k] = rand_normal(rng_st);
                    for (int row = 0; row < D_joint; ++row) {
                        double acc = 0.0;
                        for (int col = 0; col <= row; ++col) acc += L_joint[col * D_joint + row] * eps_joint[col];
                        z_buf[row] = acc;
                    }
                } else {
                    for (int c = 0; c < C_est; ++c) {
                        const double* Lc = L_all_c.data() + static_cast<size_t>(c) * q2;
                        for (int a = 0; a < q; ++a) diff[a] = rand_normal(rng_st);
                        double* zc = z_buf.data() + static_cast<size_t>(c) * q;
                        for (int row = 0; row < q; ++row) {
                            double acc = 0.0;
                            for (int col = 0; col <= row; ++col) acc += Lc[col * q + row] * diff[col];
                            zc[row] = acc;
                        }
                    }
                }
                double m_b = 0.0;
                for (int c1 = 0; c1 < C_est; ++c1) {
                    const double* z1 = z_buf.data() + static_cast<size_t>(c1) * q;
                    for (int c2 = c1 + 1; c2 < C_est; ++c2) {
                        const double* z2 = z_buf.data() + static_cast<size_t>(c2) * q;
                        double n2 = 0.0;
                        for (int a = 0; a < q; ++a) { double dd = z1[a] - z2[a]; n2 += dd * dd; }
                        m_b = std::max(m_b, std::sqrt(n2));
                    }
                }
                M_draws[b_i] = m_b;
                if (margin > 0.0 && m_b >= margin) n_exceed++;
            }
            int q_pos = std::min(n_boot_equiv - 1,
                                 std::max(0, static_cast<int>(std::ceil((1.0 - alpha_equiv) * n_boot_equiv)) - 1));
            std::nth_element(M_draws.begin(), M_draws.begin() + q_pos, M_draws.begin() + n_boot_equiv);
            out_ucb_delta = d_max + M_draws[q_pos];
            out_p_equiv = (d_max >= delta_equiv)
                ? 1.0
                : (static_cast<double>(n_exceed + 1) / static_cast<double>(n_boot_equiv + 1));
        }

        // Pairwise IUT equivalence: p_equiv_iut = max_{c1 < c2} p_{c1, c2}.
        double max_p_iut = 0.0;
        int pair_idx = 0;


        for (int c1 = 0; c1 < C_est; ++c1) {
            const double* b1 = Beta_est[c1].data() + static_cast<size_t>(j) * q;
            const double* v1 = Cov_est[c1].data() + static_cast<size_t>(j) * q2;
            for (int c2 = c1 + 1; c2 < C_est; ++c2) {
                const double* b2 = Beta_est[c2].data() + static_cast<size_t>(j) * q;
                const double* v2 = Cov_est[c2].data() + static_cast<size_t>(j) * q2;
                const double* cc = (!CrossCov_est.empty() && !CrossCov_est[pair_idx].empty())
                    ? (CrossCov_est[pair_idx].data() + static_cast<size_t>(j) * q2)
                    : nullptr;
                pair_idx++;

                // Build Var(beta_{c1} - beta_{c2}) = V1 + V2 - Cov12 - Cov12^T
                for (int col = 0; col < q; ++col) {
                    for (int row = 0; row < q; ++row) {
                        double val = v1[col * q + row] + v2[col * q + row];
                        if (cc) val -= (cc[col * q + row] + cc[row * q + col]);
                        V_c[col * q + row] = val;
                    }
                }
                // Symmetrize
                for (int col = 0; col < q; ++col) {
                    for (int row = col + 1; row < q; ++row) {
                        double avg = 0.5 * (V_c[col * q + row] + V_c[row * q + col]);
                        V_c[col * q + row] = avg;
                        V_c[row * q + col] = avg;
                    }
                }

                double p_pair = 1.0;
                if (q == 1) {
                    // Normal-approximation scalar TOST: max(1 - Phi((delta - d_hat)/se), 1 - Phi((delta + d_hat)/se))
                    double d_hat = b1[0] - b2[0];
                    double se = std::sqrt(std::max(1e-12, V_c[0]));
                    double nu_pair = std::min(df_t[c1], df_t[c2]);
                    double p_upper = t_sf_df((delta_equiv - d_hat) / se, nu_pair);
                    double p_lower = t_sf_df((delta_equiv + d_hat) / se, nu_pair);
                    p_pair = std::max(p_upper, p_lower);
                } else {
                    double n2 = 0.0;
                    for (int a = 0; a < q; ++a) { double dd = b1[a] - b2[a]; n2 += dd * dd; }
                    double d_norm = std::sqrt(n2);
                    if (d_norm >= delta_equiv) {
                        p_pair = 1.0;
                    } else {
                        // Confidence-ellipsoid boundary distance T_min on ||d||_2 = delta.
                        std::vector<double> eig_mat = V_c;
                        std::vector<double> eig_vals(q, 0.0);
                        char jobv = 'V', uplo_l = 'L';
                        int lwork_p = -1, info_p = 0;
                        double wk_p = 0.0;
                        F77_CALL(dsyev)(&jobv, &uplo_l, &q, eig_mat.data(), &q, eig_vals.data(), &wk_p, &lwork_p, &info_p FCONE FCONE);
                        lwork_p = std::max(3 * q, static_cast<int>(wk_p) + 16);
                        std::vector<double> work_p(lwork_p, 0.0);
                        F77_CALL(dsyev)(&jobv, &uplo_l, &q, eig_mat.data(), &q, eig_vals.data(), work_p.data(), &lwork_p, &info_p FCONE FCONE);
                        if (info_p == 0 && eig_vals[q - 1] > 1e-12) {
                            double floor_ev = std::max(1e-8 * eig_vals[q - 1], 1e-12);
                            for (int a = 0; a < q; ++a) {
                                if (eig_vals[a] < floor_ev) eig_vals[a] = floor_ev;
                            }
                            std::vector<double> y_rot(q, 0.0);
                            for (int k = 0; k < q; ++k) {
                                double acc = 0.0;
                                for (int a = 0; a < q; ++a) {
                                    acc += eig_mat[k * q + a] * (b1[a] - b2[a]);
                                }
                                y_rot[k] = acc;
                            }
                            double t_min = exact_mahalanobis_boundary_min(y_rot, eig_vals, delta_equiv);
                            double nu_pair = std::min(df_t[c1], df_t[c2]);
                            p_pair = std::isfinite(nu_pair)
                                ? f_sf_ts(t_min / static_cast<double>(q), static_cast<double>(q), std::max(1.0, nu_pair))
                                : chisq_sf_ts(t_min, static_cast<double>(q));
                        } else {
                            p_pair = 1.0;
                        }
                    }
                }
                max_p_iut = std::max(max_p_iut, p_pair);
            }
        }
        out_p_equiv_iut = std::max(0.0, std::min(1.0, max_p_iut));
    }

    if (n_re_boot > 0) {
        bool re_chol_ok = true;
        for (int c = 0; c < C_est; ++c) {
            const double* cov_ptr = Cov_est[c].data() + static_cast<size_t>(j) * q2;
            std::copy(cov_ptr, cov_ptr + q2, V_c.begin());
            for (int d = 0; d < q; ++d) V_c[d * q + d] += tau2;
            if (!cholesky_lower_small(V_c, q, chol_buf)) { re_chol_ok = false; break; }
            std::copy(chol_buf.begin(), chol_buf.end(), L_all_c.data() + static_cast<size_t>(c) * q2);
        }
        if (re_chol_ok) {
            uint64_t rng_re = seed_j ^ 0x9e3779b97f4a7c15ULL;
            int n_exceed_re = 0;
            for (int b_i = 0; b_i < n_re_boot; ++b_i) {
                for (int c = 0; c < C_est; ++c) {
                    const double* Lc = L_all_c.data() + static_cast<size_t>(c) * q2;
                    for (int a = 0; a < q; ++a) diff[a] = rand_normal(rng_re);
                    double* zc = z_buf.data() + static_cast<size_t>(c) * q;
                    for (int row = 0; row < q; ++row) {
                        double acc = 0.0;
                        for (int col = 0; col <= row; ++col) acc += Lc[col * q + row] * diff[col];
                        zc[row] = acc;
                    }
                }
                double w_re_b = compute_re_wald_from_betas(
                    C_est, q, df_het, z_buf, W_all_c, W_tot, W_tot_inv, c_dl,
                    Cov_est, j, rhs_fe, b_fe, diff, V_c, W_re_c, W_re_tot, rhs_re, b_re, chol_buf
                );
                if (w_re_b >= w_re) n_exceed_re++;
            }
            out_p_re_param_boot = static_cast<double>(n_exceed_re + 1) / static_cast<double>(n_re_boot + 1);
        }
    }
}

extern "C" SEXP C_idacco_scan(
    SEXP G_sexp,
    SEXP E_sexp,
    SEXP K_sexp,
    SEXP clade_sexp,
    SEXP n_clades_sexp,
    SEXP cluster_sexp,
    SEXP ortho_mode_sexp,
    SEXP n_folds_sexp,
    SEXP dml_lambda_sexp,
    SEXP small_sample_dml_sexp,
    SEXP min_clusters_sexp,
    SEXP strict_clusters_sexp,
    SEXP include_weak_sexp,
    SEXP min_overlap_sexp,
    SEXP min_eig_sexp,
    SEXP max_cond_sexp,
    SEXP delta_equiv_sexp,
    SEXP alpha_equiv_sexp,
    SEXP n_boot_equiv_sexp,
    SEXP resample_mode_sexp,
    SEXP n_resamp_sexp,
    SEXP n_re_boot_sexp,
    SEXP seed_sexp,
    SEXP n_threads_sexp,
    SEXP small_sample_t_sexp,
    SEXP cov_mode_sexp,
    SEXP clade_ref_mode_sexp
) {
    if (!Rf_isReal(G_sexp) || !Rf_isMatrix(G_sexp)) Rf_error("G must be a numeric (double) matrix.");
    if (!Rf_isReal(E_sexp) || !Rf_isMatrix(E_sexp)) Rf_error("E must be a numeric (double) matrix.");
    if (!Rf_isInteger(clade_sexp)) Rf_error("clade must be an integer vector.");

    int n = Rf_nrows(G_sexp), p = Rf_ncols(G_sexp), q = Rf_ncols(E_sexp);
    if (n <= 2 || p <= 0 || q <= 0) Rf_error("Dimensions of G and E must be positive (n > 2, p > 0, q > 0).");
    if (Rf_nrows(E_sexp) != n) Rf_error("Number of rows in E must equal number of rows in G.");
    if (Rf_length(clade_sexp) != n) Rf_error("Length of clade must equal n.");

    int r = 0;
    const double* K_ptr = nullptr;
    if (!Rf_isNull(K_sexp)) {
        if (!Rf_isReal(K_sexp) || !Rf_isMatrix(K_sexp) || Rf_nrows(K_sexp) != n) {
            Rf_error("K must be a numeric matrix with n rows.");
        }
        r = Rf_ncols(K_sexp);
        K_ptr = REAL(K_sexp);
        check_finite_matrix(K_ptr, n, r, "K");
    }

    int has_cluster = !Rf_isNull(cluster_sexp);
    const int* cluster_ptr = nullptr;
    if (has_cluster) {
        if (!Rf_isInteger(cluster_sexp) || Rf_length(cluster_sexp) != n) {
            Rf_error("cluster_id must be an integer vector of length n.");
        }
        cluster_ptr = INTEGER(cluster_sexp);
        for (int i = 0; i < n; ++i) {
            if (cluster_ptr[i] == NA_INTEGER) {
                Rf_error("cluster_id cannot contain NA values.");
            }
        }
    }

    const double* G_ptr = REAL(G_sexp);
    const double* E_ptr = REAL(E_sexp);
    check_finite_matrix(G_ptr, n, p, "G");
    check_finite_matrix(E_ptr, n, q, "E");

    int C = Rf_asInteger(n_clades_sexp);
    int ortho_mode = Rf_asInteger(ortho_mode_sexp);
    int n_folds = Rf_asInteger(n_folds_sexp);
    double dml_lambda = Rf_asReal(dml_lambda_sexp);
    bool small_sample_dml = Rf_asLogical(small_sample_dml_sexp) != 0;
    bool small_sample_t = Rf_asLogical(small_sample_t_sexp) == 1;
    int cov_mode = Rf_asInteger(cov_mode_sexp);
    int clade_ref_mode = Rf_asInteger(clade_ref_mode_sexp);
    if (cov_mode != 0 && cov_mode != 1) Rf_error("cov_mode must be 0 (hc1_cr1) or 1 (hc3_cr3).");
    if (clade_ref_mode != 0 && clade_ref_mode != 1) Rf_error("clade_ref_mode must be 0 (chisq) or 1 (f).");
    int min_clusters = Rf_asInteger(min_clusters_sexp);
    bool strict_clusters = Rf_asLogical(strict_clusters_sexp) != 0;
    bool include_weak = Rf_asLogical(include_weak_sexp) != 0;
    double min_overlap = Rf_asReal(min_overlap_sexp);
    double min_eig = Rf_asReal(min_eig_sexp);
    double max_cond = Rf_asReal(max_cond_sexp);
    double delta_equiv = Rf_asReal(delta_equiv_sexp);
    double alpha_equiv = Rf_asReal(alpha_equiv_sexp);
    int n_boot_equiv = Rf_asInteger(n_boot_equiv_sexp);
    int resample_mode = Rf_asInteger(resample_mode_sexp);
    int n_resamp = Rf_asInteger(n_resamp_sexp);
    int n_re_boot = Rf_asInteger(n_re_boot_sexp);
    int base_seed = Rf_asInteger(seed_sexp);
    int n_threads = Rf_asInteger(n_threads_sexp);

    if (C == NA_INTEGER || C < 2) Rf_error("At least 2 genetic clades/breeds are required.");
    if (ortho_mode != 0 && ortho_mode != 1) Rf_error("ortho_mode must be 0 (SVD-FWL) or 1 (KRR-DML).");
    if (ortho_mode == 1 && r == 0) {
        Rf_error("KRR-DML mode (ortho_mode = 1) requires a non-empty demographic/nuisance matrix K.");
    }
    if (resample_mode < 0 || resample_mode > 2) Rf_error("resample_mode must be 0, 1, or 2.");
    if (ortho_mode == 1 && resample_mode == 1) {
        Rf_error("Freedman-Lane permutation is only valid in SVD-FWL mode; use multiplier bootstrap for DML.");
    }
    if (!std::isfinite(dml_lambda) || dml_lambda <= 0.0 ||
        !std::isfinite(delta_equiv) || delta_equiv <= 0.0) {
        Rf_error("dml_lambda and delta_equiv must be positive and finite.");
    }
    if (!std::isfinite(alpha_equiv) || alpha_equiv <= 0.0 || alpha_equiv >= 1.0) {
        Rf_error("alpha_equiv must be in (0, 1).");
    }
    if (!std::isfinite(min_overlap) || min_overlap < 0.0 ||
        !std::isfinite(min_eig) || min_eig < 0.0 ||
        !std::isfinite(max_cond) || max_cond <= 0.0) {
        Rf_error("Invalid identifiability thresholds (min_overlap, min_eig, max_cond).");
    }
    if (n_boot_equiv == NA_INTEGER || n_boot_equiv < 0 ||
        n_resamp == NA_INTEGER || n_resamp < 0 ||
        n_re_boot == NA_INTEGER || n_re_boot < 0) {
        Rf_error("Resampling and bootstrap counts cannot be negative.");
    }

    n_folds = std::max(2, n_folds);
    min_clusters = std::max(2, min_clusters);
    n_threads = std::max(1, n_threads);

    const int* clade_ptr = INTEGER(clade_sexp);
    std::vector<std::vector<int>> clade_rows(C);
    for (int i = 0; i < n; ++i) {
        if (clade_ptr[i] == NA_INTEGER) {
            Rf_error("clade vector cannot contain NA values.");
        }
        int c = clade_ptr[i] - 1;
        if (c < 0 || c >= C) Rf_error("Invalid clade index (must be in 1..n_clades).");
        clade_rows[c].push_back(i);
    }

#ifndef _OPENMP
    (void)n_threads;
#endif

    SEXP overlap_mat_sexp   = PROTECT(Rf_allocMatrix(REALSXP, C, q));
    SEXP r2_oof_mat_sexp    = PROTECT(Rf_allocMatrix(REALSXP, C, q));
    SEXP resvar_mat_sexp    = PROTECT(Rf_allocMatrix(REALSXP, C, q));
    SEXP lam_min_sexp       = PROTECT(Rf_allocVector(REALSXP, C));
    SEXP lam_max_sexp       = PROTECT(Rf_allocVector(REALSXP, C));
    SEXP cond_num_sexp      = PROTECT(Rf_allocVector(REALSXP, C));
    SEXP eff_rank_sexp      = PROTECT(Rf_allocVector(INTSXP, C));
    SEXP status_sexp        = PROTECT(Rf_allocVector(INTSXP, C));
    SEXP dof_sexp           = PROTECT(Rf_allocVector(INTSXP, C));
    SEXP dml_ok_sexp        = PROTECT(Rf_allocVector(LGLSXP, C));
    SEXP dml_folds_sexp     = PROTECT(Rf_allocVector(INTSXP, C));
    SEXP dml_effdf_sexp     = PROTECT(Rf_allocVector(REALSXP, C));
    SEXP cov_type_sexp      = PROTECT(Rf_allocVector(INTSXP, C));
    SEXP n_clusters_sexp    = PROTECT(Rf_allocVector(INTSXP, C));
    SEXP excl_reason_sexp   = PROTECT(Rf_allocVector(INTSXP, C)); // 0=none, 1=insuff_n, 2=too_few_clusters, 3=dml_failed, 4=fwl_rank, 5=not_identifiable
    SEXP resamp_method_sexp = PROTECT(Rf_allocVector(INTSXP, C)); // 0=none, 1=indiv_perm, 2=block_perm, 3=cluster_wild, 4=indiv_mult, 5=cluster_mult, 6=skipped_low_clusters

    std::vector<int> est_clade_ids;
    std::vector<std::vector<double>> G_res_est, E_res_est, U_fwl_est;
    std::vector<int> fwl_rank_est;
    std::vector<std::vector<double>> S_est, S_chol_est, S_inv_est;
    std::vector<std::vector<double>> Beta_est, Cov_est;
    std::vector<std::vector<std::vector<int>>> Cluster_est;
    std::vector<std::unordered_map<int, int>> Cluster_id_map_est;
    std::vector<int> dof_est;
    std::vector<double> df_t_est;
    std::vector<double> df_clade_ref_est;
    std::vector<double> scale_est;
    std::vector<std::vector<std::vector<double>>> A_cr3_est;
    std::vector<std::vector<double>> inv_1mh_hc3_est;

    char transT = 'T', transN = 'N', uplo = 'L', jobz = 'N';
    double alpha_b = 1.0, beta0 = 0.0;

    for (int c = 0; c < C; ++c) {
        int n_c = static_cast<int>(clade_rows[c].size());
        LOGICAL(dml_ok_sexp)[c] = (ortho_mode == 0) ? NA_LOGICAL : FALSE;
        INTEGER(dml_folds_sexp)[c] = 0;
        REAL(dml_effdf_sexp)[c] = NA_REAL;
        INTEGER(cov_type_sexp)[c] = 0;
        INTEGER(n_clusters_sexp)[c] = 0;
        INTEGER(excl_reason_sexp)[c] = 0;
        INTEGER(resamp_method_sexp)[c] = 0;

        if (n_c < q + 4) {
            for (int k = 0; k < q; ++k) {
                REAL(overlap_mat_sexp)[k * C + c] = 0.0;
                REAL(r2_oof_mat_sexp)[k * C + c]  = NA_REAL;
                REAL(resvar_mat_sexp)[k * C + c]  = 0.0;
            }
            REAL(lam_min_sexp)[c] = REAL(lam_max_sexp)[c] = 0.0;
            REAL(cond_num_sexp)[c] = R_PosInf;
            INTEGER(eff_rank_sexp)[c] = 0;
            INTEGER(status_sexp)[c] = 0;
            INTEGER(excl_reason_sexp)[c] = 1;
            INTEGER(dof_sexp)[c] = 0;
            continue;
        }

        std::vector<std::vector<int>> cl_groups;
        std::unordered_map<int, int> gmap;
        if (has_cluster) {
            for (int i = 0; i < n_c; ++i) {
                int cid = cluster_ptr[clade_rows[c][i]];
                auto it = gmap.find(cid);
                if (it == gmap.end()) {
                    int nid = static_cast<int>(cl_groups.size());
                    gmap[cid] = nid;
                    cl_groups.push_back({i});
                } else {
                    cl_groups[it->second].push_back(i);
                }
            }
            INTEGER(n_clusters_sexp)[c] = static_cast<int>(cl_groups.size());
        }

        if (has_cluster && ((strict_clusters && static_cast<int>(cl_groups.size()) < std::max(min_clusters, q + 2)) ||
                            static_cast<int>(cl_groups.size()) < 2)) {
            for (int k = 0; k < q; ++k) {
                REAL(overlap_mat_sexp)[k * C + c] = NA_REAL;
                REAL(r2_oof_mat_sexp)[k * C + c]  = NA_REAL;
                REAL(resvar_mat_sexp)[k * C + c]  = NA_REAL;
            }
            REAL(lam_min_sexp)[c] = REAL(lam_max_sexp)[c] = NA_REAL;
            REAL(cond_num_sexp)[c] = R_PosInf;
            INTEGER(eff_rank_sexp)[c] = 0;
            INTEGER(status_sexp)[c] = 0;
            INTEGER(excl_reason_sexp)[c] = 2;
            INTEGER(dof_sexp)[c] = 0;
            continue;
        }

        std::vector<double> G_c, E_c;
        extract_clade_rows(G_ptr, n, p, clade_rows[c], G_c);
        extract_clade_rows(E_ptr, n, q, clade_rows[c], E_c);
        center_columns(G_c, n_c, p);
        center_columns(E_c, n_c, q);

        std::vector<double> e_orig_ss(q, 0.0);
        for (int k = 0; k < q; ++k) {
            const double* ec_k = E_c.data() + static_cast<size_t>(k) * n_c;
            double ss = 0.0;
            for (int i = 0; i < n_c; ++i) ss += ec_k[i] * ec_k[i];
            e_orig_ss[k] = ss;
        }

        int eff_nuis_rank = 0;
        std::vector<double> U_basis_c;
        std::vector<double> e_oof_ss_raw(q, NA_REAL);
        bool ortho_ok = true;

        if (r > 0) {
            std::vector<double> K_c;
            extract_clade_rows(K_ptr, n, r, clade_rows[c], K_c);
            if (ortho_mode == 1) {
                uint64_t fseed = static_cast<uint64_t>(base_seed) * 6364136223846793005ULL + static_cast<uint64_t>(c + 1);
                DMLResult dml_res = apply_crossfitted_krr_dml(
                    K_c, n_c, r, G_c, p, E_c, q, cl_groups, n_folds, dml_lambda, fseed, e_oof_ss_raw
                );
                LOGICAL(dml_ok_sexp)[c] = dml_res.success ? TRUE : FALSE;
                INTEGER(dml_folds_sexp)[c] = dml_res.n_folds_used;
                REAL(dml_effdf_sexp)[c] = dml_res.success ? dml_res.eff_df : NA_REAL;
                ortho_ok = dml_res.success;
                eff_nuis_rank = 0;
            } else {
                eff_nuis_rank = compute_fwl_basis_svd(K_c, n_c, r, U_basis_c);
                if (eff_nuis_rank < n_c - q - 2) {
                    apply_fwl_basis(U_basis_c, n_c, eff_nuis_rank, G_c, p);
                    apply_fwl_basis(U_basis_c, n_c, eff_nuis_rank, E_c, q);
                } else {
                    ortho_ok = false;
                }
            }
        }

        if (!ortho_ok) {
            INTEGER(excl_reason_sexp)[c] = (ortho_mode == 1) ? 3 : 4;
            for (int k = 0; k < q; ++k) {
                REAL(overlap_mat_sexp)[k * C + c] = NA_REAL;
                REAL(r2_oof_mat_sexp)[k * C + c]  = NA_REAL;
                REAL(resvar_mat_sexp)[k * C + c]  = NA_REAL;
            }
            REAL(lam_min_sexp)[c] = REAL(lam_max_sexp)[c] = 0.0;
            REAL(cond_num_sexp)[c] = R_PosInf;
            INTEGER(eff_rank_sexp)[c] = 0;
            INTEGER(status_sexp)[c] = 0;
            INTEGER(dof_sexp)[c] = 0;
            continue;
        }

        double min_ov = std::numeric_limits<double>::infinity();
        for (int k = 0; k < q; ++k) {
            const double* ev_k = E_c.data() + static_cast<size_t>(k) * n_c;
            double res_ss = 0.0;
            for (int i = 0; i < n_c; ++i) res_ss += ev_k[i] * ev_k[i];
            double ov = (e_orig_ss[k] > 1e-12) ? (res_ss / e_orig_ss[k]) : 0.0;
            double r2_k = NA_REAL;
            if (ortho_mode == 0) {
                ov = std::max(0.0, std::min(1.0, ov));
                r2_k = 1.0 - ov;
            } else {
                // Use the exact same raw OOF residual SS for BOTH Overlap_OOF and R2_OOF = 1 - Overlap_OOF
                double raw_ratio = (e_orig_ss[k] > 1e-12 && std::isfinite(e_oof_ss_raw[k]))
                    ? std::max(0.0, e_oof_ss_raw[k] / e_orig_ss[k]) : std::max(0.0, ov);
                ov = raw_ratio;
                r2_k = 1.0 - raw_ratio;
            }
            REAL(overlap_mat_sexp)[k * C + c] = ov;
            REAL(r2_oof_mat_sexp)[k * C + c]  = r2_k;
            REAL(resvar_mat_sexp)[k * C + c]  = res_ss / static_cast<double>(n_c);
            min_ov = std::min(min_ov, ov);
        }

        std::vector<double> S_c(static_cast<size_t>(q) * q, 0.0);
        F77_CALL(dgemm)(&transT, &transN, &q, &q, &n_c,
                        &alpha_b, E_c.data(), &n_c, E_c.data(), &n_c,
                        &beta0, S_c.data(), &q FCONE FCONE);

        std::vector<double> J_c(static_cast<size_t>(q) * q, 0.0);
        for (int idx = 0; idx < q * q; ++idx) J_c[idx] = S_c[idx] / static_cast<double>(n_c);

        std::vector<double> eigs(q, 0.0);
        int lwork = -1, info_ev = 0;
        double wkopt = 0.0;
        F77_CALL(dsyev)(&jobz, &uplo, &q, J_c.data(), &q, eigs.data(), &wkopt, &lwork, &info_ev FCONE FCONE);
        lwork = std::max(3 * q, static_cast<int>(wkopt) + 16);
        std::vector<double> work_ev(lwork, 0.0);
        F77_CALL(dsyev)(&jobz, &uplo, &q, J_c.data(), &q, eigs.data(), work_ev.data(), &lwork, &info_ev FCONE FCONE);

        double lmin = (info_ev == 0) ? std::max(0.0, eigs[0]) : 0.0;
        double lmax = (info_ev == 0) ? std::max(0.0, eigs[q - 1]) : 0.0;
        double cnum = (lmin > 1e-12) ? (lmax / lmin) : R_PosInf;
        int j_rank = 0;
        for (int k = 0; k < q; ++k) if (eigs[k] > 1e-7 * std::max(lmax, 1e-12)) j_rank++;

        int dof_c = (ortho_mode == 0) ? (n_c - eff_nuis_rank - q - 1) : (n_c - q - 1);
        REAL(lam_min_sexp)[c]  = lmin;
        REAL(lam_max_sexp)[c]  = lmax;
        REAL(cond_num_sexp)[c] = cnum;
        INTEGER(eff_rank_sexp)[c] = j_rank;
        INTEGER(dof_sexp)[c] = std::max(0, dof_c);

        int st = 2;
        if (dof_c < 2 || j_rank < q || min_ov < min_overlap || lmin < min_eig || cnum > max_cond) {
            st = 0;
            INTEGER(excl_reason_sexp)[c] = 5;
        } else if (min_ov < 0.15 || cnum > 100.0) {
            st = 1;
        }
        INTEGER(status_sexp)[c] = st;

        if (st == 0 || (st == 1 && !include_weak)) continue;

        std::vector<double> S_chol = S_c;
        double reg_s = relative_ridge(S_c, q);
        for (int d = 0; d < q; ++d) S_chol[d * q + d] += reg_s;
        int info_ch = 0;
        F77_CALL(dpotrf)(&uplo, &q, S_chol.data(), &q, &info_ch FCONE);
        if (info_ch != 0) { INTEGER(status_sexp)[c] = 0; INTEGER(excl_reason_sexp)[c] = 5; continue; }

        std::vector<double> S_inv(static_cast<size_t>(q) * q, 0.0);
        for (int d = 0; d < q; ++d) S_inv[d * q + d] = 1.0;
        F77_CALL(dpotrs)(&uplo, &q, &q, S_chol.data(), &q, S_inv.data(), &q, &info_ch FCONE);
        if (info_ch != 0) { INTEGER(status_sexp)[c] = 0; INTEGER(excl_reason_sexp)[c] = 5; continue; }

        std::vector<double> Beta_c(static_cast<size_t>(q) * p, 0.0);
        F77_CALL(dgemm)(&transT, &transN, &q, &p, &n_c,
                        &alpha_b, E_c.data(), &n_c, G_c.data(), &n_c,
                        &beta0, Beta_c.data(), &q FCONE FCONE);
        F77_CALL(dpotrs)(&uplo, &q, &p, S_chol.data(), &q, Beta_c.data(), &q, &info_ch FCONE);

        std::vector<std::vector<double>> A_cr3_c;
        std::vector<double> inv_1mh_c;
        int G_here_pre = static_cast<int>(cl_groups.size());
        bool will_cr = has_cluster && (G_here_pre >= std::max(min_clusters, q + 2));
        if (cov_mode == 1) {
            if (will_cr) {
                precompute_cr3_matrices(n_c, q, E_c, S_inv, cl_groups, A_cr3_c);
            } else {
                precompute_hc3_leverage(n_c, q, eff_nuis_rank, U_basis_c, E_c, S_inv, inv_1mh_c);
            }
        }
        std::vector<double> Cov_c;
        double scale_c = 1.0;
        int cov_used = compute_clade_sandwich_cov(
            n_c, p, q, dof_c, ortho_mode, small_sample_dml,
            has_cluster, min_clusters, cov_mode, E_c, G_c, S_inv, Beta_c, cl_groups,
            A_cr3_c.empty() ? nullptr : &A_cr3_c,
            inv_1mh_c.empty() ? nullptr : &inv_1mh_c,
            Cov_c, n_threads, &scale_c
        );
        INTEGER(cov_type_sexp)[c] = cov_used;

        est_clade_ids.push_back(c);
        G_res_est.push_back(std::move(G_c));
        E_res_est.push_back(std::move(E_c));
        U_fwl_est.push_back(std::move(U_basis_c));
        fwl_rank_est.push_back(eff_nuis_rank);
        S_est.push_back(std::move(S_c));
        S_chol_est.push_back(std::move(S_chol));
        S_inv_est.push_back(std::move(S_inv));
        Beta_est.push_back(std::move(Beta_c));
        Cov_est.push_back(std::move(Cov_c));
        Cluster_est.push_back(std::move(cl_groups));
        Cluster_id_map_est.push_back(std::move(gmap));
        dof_est.push_back(dof_c);
        scale_est.push_back(scale_c);
        A_cr3_est.push_back(std::move(A_cr3_c));
        inv_1mh_hc3_est.push_back(std::move(inv_1mh_c));
        {
            int G_here = static_cast<int>(Cluster_est.back().size());
            bool cr_used = has_cluster && (G_here >= std::max(min_clusters, q + 2));
            double nu_exact = cr_used ? static_cast<double>(G_here - 1) : std::max(1.0, static_cast<double>(dof_c));
            df_clade_ref_est.push_back(nu_exact);
            df_t_est.push_back(small_sample_t ? nu_exact : R_PosInf);
        }
    }

    int C_est = static_cast<int>(est_clade_ids.size());

    SEXP beta_fe_sexp      = PROTECT(Rf_allocMatrix(REALSXP, q, p));
    SEXP beta_re_sexp      = PROTECT(Rf_allocMatrix(REALSXP, q, p));
    SEXP se_re_sexp        = PROTECT(Rf_allocMatrix(REALSXP, q, p));
    SEXP w_fe_sexp         = PROTECT(Rf_allocVector(REALSXP, p));
    SEXP q_het_sexp        = PROTECT(Rf_allocVector(REALSXP, p));
    SEXP mvi2_sexp         = PROTECT(Rf_allocVector(REALSXP, p));
    SEXP tau2_sexp         = PROTECT(Rf_allocVector(REALSXP, p));
    SEXP w_re_sexp         = PROTECT(Rf_allocVector(REALSXP, p));
    SEXP max_clade_w_sexp     = PROTECT(Rf_allocVector(REALSXP, p));
    SEXP min_clade_p_raw_sexp = PROTECT(Rf_allocVector(REALSXP, p));
    SEXP delta_hat_sexp    = PROTECT(Rf_allocVector(REALSXP, p));
    SEXP ucb_delta_sexp    = PROTECT(Rf_allocVector(REALSXP, p));
    SEXP p_equiv_sexp      = PROTECT(Rf_allocVector(REALSXP, p));
    SEXP p_equiv_iut_sexp  = PROTECT(Rf_allocVector(REALSXP, p));
    SEXP p_global_emp_sexp = PROTECT(Rf_allocVector(REALSXP, p));
    SEXP p_re_param_boot_sexp     = PROTECT(Rf_allocVector(REALSXP, p));
    SEXP c_est_sexp        = PROTECT(Rf_ScalarInteger(C_est));
    SEXP est_ids_sexp      = PROTECT(Rf_allocVector(INTSXP, C_est));
    for (int ec = 0; ec < C_est; ++ec) INTEGER(est_ids_sexp)[ec] = est_clade_ids[ec] + 1;

    SEXP clade_betas_sexp  = PROTECT(Rf_allocVector(VECSXP, C));
    for (int c = 0; c < C; ++c) SET_VECTOR_ELT(clade_betas_sexp, c, R_NilValue);
    for (int ec = 0; ec < C_est; ++ec) {
        int orig_c = est_clade_ids[ec];
        SEXP bm = PROTECT(Rf_allocMatrix(REALSXP, q, p));
        std::copy(Beta_est[ec].begin(), Beta_est[ec].end(), REAL(bm));
        SET_VECTOR_ELT(clade_betas_sexp, orig_c, bm);
        UNPROTECT(1);
    }

    if (C_est < 2) {
        std::fill(REAL(beta_fe_sexp), REAL(beta_fe_sexp) + static_cast<size_t>(q) * p, NA_REAL);
        std::fill(REAL(beta_re_sexp), REAL(beta_re_sexp) + static_cast<size_t>(q) * p, NA_REAL);
        std::fill(REAL(se_re_sexp),   REAL(se_re_sexp)   + static_cast<size_t>(q) * p, NA_REAL);
        for (int j = 0; j < p; ++j) {
            REAL(w_fe_sexp)[j] = REAL(q_het_sexp)[j] = REAL(mvi2_sexp)[j] = NA_REAL;
            REAL(tau2_sexp)[j] = REAL(w_re_sexp)[j] = REAL(max_clade_w_sexp)[j] = REAL(min_clade_p_raw_sexp)[j] = NA_REAL;
            REAL(delta_hat_sexp)[j] = REAL(ucb_delta_sexp)[j] = REAL(p_equiv_sexp)[j] = REAL(p_equiv_iut_sexp)[j] = NA_REAL;
            REAL(p_global_emp_sexp)[j] = REAL(p_re_param_boot_sexp)[j] = NA_REAL;
        }
    } else {
        double df_het = static_cast<double>((C_est - 1) * q);
        int q2 = q * q;

        // Compute cross-clade cluster covariance ONLY for clade pairs sharing cluster IDs
        int n_pairs = C_est * (C_est - 1) / 2;
        std::vector<std::vector<int>> cid_of_group(C_est);
        for (int ec = 0; ec < C_est; ++ec) {
            cid_of_group[ec].assign(Cluster_est[ec].size(), 0);
            for (const auto& kv : Cluster_id_map_est[ec]) cid_of_group[ec][kv.second] = kv.first;
        }
        std::vector<std::vector<double>> CrossCov_est(n_pairs);
        if (has_cluster) {
            int p_idx = 0;
            for (int c1 = 0; c1 < C_est; ++c1) {
                int n_c1 = static_cast<int>(E_res_est[c1].size()) / q;
                int G1_cl = static_cast<int>(Cluster_est[c1].size());
                double sc1 = scale_est[c1];  // full within-clade scale (phi_c)
                (void)G1_cl;
                for (int c2 = c1 + 1; c2 < C_est; ++c2) {
                    int n_c2 = static_cast<int>(E_res_est[c2].size()) / q;
                    int G2_cl = static_cast<int>(Cluster_est[c2].size());
                    double sc2 = scale_est[c2];
                    (void)G2_cl;
                    std::vector<std::pair<int, int>> shared;
                    for (const auto& kv : Cluster_id_map_est[c1]) {
                        auto it = Cluster_id_map_est[c2].find(kv.first);
                        if (it != Cluster_id_map_est[c2].end()) {
                            shared.emplace_back(kv.second, it->second);
                        }
                    }
                    // Cross blocks only when BOTH clades use the CR1 cluster sandwich within clade (same estimator family);
                    // otherwise the within-clade block is observation-level HC and a cluster-level cross block would be inconsistent.
                    const int req_cl_x = std::max(min_clusters, q + 2);
                    if (!shared.empty() && G1_cl >= req_cl_x && G2_cl >= req_cl_x) {
                        compute_cross_clade_cluster_cov(
                            n_c1, n_c2, p, q, std::sqrt(sc1 * sc2), cov_mode,
                            E_res_est[c1], G_res_est[c1], S_inv_est[c1], Beta_est[c1], Cluster_est[c1],
                            A_cr3_est[c1].empty() ? nullptr : &A_cr3_est[c1],
                            E_res_est[c2], G_res_est[c2], S_inv_est[c2], Beta_est[c2], Cluster_est[c2],
                            A_cr3_est[c2].empty() ? nullptr : &A_cr3_est[c2],
                            shared, CrossCov_est[p_idx], n_threads
                        );
                    }
                    p_idx++;
                }
            }
        }
        // n_re_boot is independent of residual/multiplier resampling (resample_mode / n_resamp)

        #pragma omp parallel num_threads(n_threads)
        {
            std::vector<double> W_tot(q2), W_tot_inv(q2), W_sq(q2), rhs_fe(q), b_fe(q), diff(q);
            std::vector<double> W_c_cur(q2), V_c(q2), W_re_c(q2), W_re_tot(q2), rhs_re(q), b_re(q), chol_buf(q2);
            std::vector<double> W_all_c(static_cast<size_t>(C_est) * q2);
            std::vector<double> L_all_c(static_cast<size_t>(C_est) * q2);
            std::vector<double> z_buf(static_cast<size_t>(C_est) * q);
            std::vector<double> M_draws(std::max(1, n_boot_equiv));

            #pragma omp for schedule(static)
            for (int j = 0; j < p; ++j) {
                uint64_t seed_j = static_cast<uint64_t>(base_seed) * 1000003ULL +
                                  static_cast<uint64_t>(j + 1) * 2654435761ULL;
                evaluate_cross_clade_snp(
                    j, C_est, q, df_het, Beta_est, Cov_est, CrossCov_est,
                    true, delta_equiv, alpha_equiv, n_boot_equiv, n_re_boot, seed_j,
                    REAL(w_fe_sexp)[j], REAL(q_het_sexp)[j], REAL(mvi2_sexp)[j],
                    REAL(tau2_sexp)[j], REAL(w_re_sexp)[j], REAL(max_clade_w_sexp)[j], REAL(min_clade_p_raw_sexp)[j],
                    REAL(delta_hat_sexp)[j], REAL(ucb_delta_sexp)[j], REAL(p_equiv_sexp)[j],
                    REAL(p_equiv_iut_sexp)[j],
                    REAL(p_re_param_boot_sexp)[j],
                    REAL(beta_fe_sexp) + static_cast<size_t>(j) * q,
                    REAL(beta_re_sexp) + static_cast<size_t>(j) * q,
                    REAL(se_re_sexp)   + static_cast<size_t>(j) * q,
                    W_tot, W_tot_inv, W_sq, rhs_fe, b_fe, diff,
                    W_c_cur, V_c, W_re_c, W_re_tot, rhs_re, b_re, chol_buf,
                    W_all_c, L_all_c, z_buf, M_draws,
                    df_t_est, small_sample_t, df_clade_ref_est, clade_ref_mode
                );
            }
        }

        if (resample_mode == 1 && n_resamp > 0) {
            bool fl_cluster_valid = true;
            std::vector<bool> equal_cluster_sizes(C_est, false);
            for (int ec = 0; ec < C_est; ++ec) {
                int orig_c = est_clade_ids[ec];
                if (has_cluster) {
                    if (Cluster_est[ec].size() < 2U) {
                        fl_cluster_valid = false;
                        INTEGER(resamp_method_sexp)[orig_c] = 6; // skipped_too_few_clusters
                    } else {
                        size_t sz0 = Cluster_est[ec][0].size();
                        bool all_eq = true;
                        for (size_t g = 1; g < Cluster_est[ec].size(); ++g) {
                            if (Cluster_est[ec][g].size() != sz0) { all_eq = false; break; }
                        }
                        equal_cluster_sizes[ec] = all_eq;
                        INTEGER(resamp_method_sexp)[orig_c] = all_eq ? 2 : 3; // block_perm vs cluster_wild
                    }
                } else {
                    INTEGER(resamp_method_sexp)[orig_c] = 1; // individual_residual_permutation
                }
            }
            // If any cluster id is shared across clades, independent per-clade block permutations would break the
            // cross-clade dependence encoded in CrossCov_est; use shared-cluster sign multipliers for all clades.
            {
                bool any_shared_cl = false;
                for (const auto& cc : CrossCov_est) if (!cc.empty()) { any_shared_cl = true; break; }
                if (any_shared_cl) {
                    for (int ec = 0; ec < C_est; ++ec) {
                        if (equal_cluster_sizes[ec]) {
                            equal_cluster_sizes[ec] = false;
                            INTEGER(resamp_method_sexp)[est_clade_ids[ec]] = 3; // cluster_wild (shared signs)
                        }
                    }
                }
            }
            if (!fl_cluster_valid) {
                for (int j = 0; j < p; ++j) REAL(p_global_emp_sexp)[j] = NA_REAL;
            } else {
            std::vector<int> exceed_global(p, 0);
            std::vector<std::vector<double>> G_fl(C_est), Beta_fl(C_est), Cov_fl(C_est);

            for (int ec = 0; ec < C_est; ++ec) {
                G_fl[ec].resize(G_res_est[ec].size());
                Beta_fl[ec].resize(static_cast<size_t>(q) * p);
            }

            for (int b_idx = 0; b_idx < n_resamp; ++b_idx) {
                uint64_t rng_st = static_cast<uint64_t>(base_seed) * 1000003ULL +
                                  static_cast<uint64_t>(b_idx + 1) * 9176ULL;
                const uint64_t sign_seed = rng_st ^ 0xD1B54A32D192ED03ULL;
                for (int ec = 0; ec < C_est; ++ec) {
                    int n_c = static_cast<int>(E_res_est[ec].size()) / q;

                    if (!Cluster_est[ec].empty() && Cluster_est[ec].size() >= 2U) {
                        int n_g = static_cast<int>(Cluster_est[ec].size());
                        if (equal_cluster_sizes[ec]) {
                            std::vector<int> gperm(n_g);
                            std::iota(gperm.begin(), gperm.end(), 0);
                            for (int i = n_g - 1; i > 0; --i) {
                                int sw = static_cast<int>(splitmix64_next(rng_st) % static_cast<uint64_t>(i + 1));
                                std::swap(gperm[i], gperm[sw]);
                            }
                            std::vector<int> pidx(n_c);
                            for (int g = 0; g < n_g; ++g) {
                                const auto& dst_rows = Cluster_est[ec][g];
                                const auto& src_rows = Cluster_est[ec][gperm[g]];
                                for (size_t m = 0; m < dst_rows.size(); ++m) {
                                    pidx[dst_rows[m]] = src_rows[m];
                                }
                            }
                            #pragma omp parallel for schedule(static) num_threads(n_threads)
                            for (int j = 0; j < p; ++j) {
                                const double* src = G_res_est[ec].data() + static_cast<size_t>(j) * n_c;
                                double* dst = G_fl[ec].data() + static_cast<size_t>(j) * n_c;
                                for (int i = 0; i < n_c; ++i) dst[i] = src[pidx[i]];
                            }
                        } else {
                            std::vector<double> xi(n_c, 1.0);
                            for (int g = 0; g < n_g; ++g) {
                                double w_g = shared_cluster_sign(sign_seed, cid_of_group[ec][g]);
                                for (int row_i : Cluster_est[ec][g]) xi[row_i] = w_g;
                            }
                            #pragma omp parallel for schedule(static) num_threads(n_threads)
                            for (int j = 0; j < p; ++j) {
                                const double* src = G_res_est[ec].data() + static_cast<size_t>(j) * n_c;
                                double* dst = G_fl[ec].data() + static_cast<size_t>(j) * n_c;
                                for (int i = 0; i < n_c; ++i) dst[i] = xi[i] * src[i];
                            }
                        }
                    } else {
                        std::vector<int> pidx(n_c);
                        std::iota(pidx.begin(), pidx.end(), 0);
                        for (int i = n_c - 1; i > 0; --i) {
                            int sw = static_cast<int>(splitmix64_next(rng_st) % static_cast<uint64_t>(i + 1));
                            std::swap(pidx[i], pidx[sw]);
                        }
                        #pragma omp parallel for schedule(static) num_threads(n_threads)
                        for (int j = 0; j < p; ++j) {
                            const double* src = G_res_est[ec].data() + static_cast<size_t>(j) * n_c;
                            double* dst = G_fl[ec].data() + static_cast<size_t>(j) * n_c;
                            for (int i = 0; i < n_c; ++i) dst[i] = src[pidx[i]];
                        }
                    }

                    center_columns(G_fl[ec], n_c, p);
                    if (fwl_rank_est[ec] > 0) {
                        apply_fwl_basis(U_fwl_est[ec], n_c, fwl_rank_est[ec], G_fl[ec], p);
                    }

                    F77_CALL(dgemm)(&transT, &transN, &q, &p, &n_c,
                                    &alpha_b, E_res_est[ec].data(), &n_c, G_fl[ec].data(), &n_c,
                                    &beta0, Beta_fl[ec].data(), &q FCONE FCONE);
                    int info_fl = 0;
                    F77_CALL(dpotrs)(&uplo, &q, &p, S_chol_est[ec].data(), &q,
                                     Beta_fl[ec].data(), &q, &info_fl FCONE);

                    compute_clade_sandwich_cov(
                        n_c, p, q, dof_est[ec], ortho_mode, small_sample_dml,
                        has_cluster, min_clusters, cov_mode, E_res_est[ec], G_fl[ec],
                        S_inv_est[ec], Beta_fl[ec], Cluster_est[ec],
                        A_cr3_est[ec].empty() ? nullptr : &A_cr3_est[ec],
                        inv_1mh_hc3_est[ec].empty() ? nullptr : &inv_1mh_hc3_est[ec],
                        Cov_fl[ec], n_threads
                    );
                }

                #pragma omp parallel num_threads(n_threads)
                {
                    std::vector<double> W_tot(q2), W_tot_inv(q2), W_sq(q2), rhs_fe(q), b_fe(q), diff(q);
                    std::vector<double> W_c_cur(q2), V_c(q2), W_re_c(q2), W_re_tot(q2), rhs_re(q), b_re(q), chol_buf(q2);
                    std::vector<double> W_all_c(static_cast<size_t>(C_est) * q2), L_all_c(1), z_buf(1), M_draws(1);

                    #pragma omp for schedule(static)
                    for (int j = 0; j < p; ++j) {
                        double wf = 0, qh = 0, i2 = 0, t2 = 0, wr = 0, mcw = 0, mcp = 1, dh = 0, ucb = 0, pe = 1, pe_iut = 1, pre = NA_REAL;
                        evaluate_cross_clade_snp(
                            j, C_est, q, df_het, Beta_fl, Cov_fl, CrossCov_est,
                            false, delta_equiv, alpha_equiv, 0, 0, 0,
                            wf, qh, i2, t2, wr, mcw, mcp, dh, ucb, pe, pe_iut, pre,
                            nullptr, nullptr, nullptr,
                            W_tot, W_tot_inv, W_sq, rhs_fe, b_fe, diff,
                            W_c_cur, V_c, W_re_c, W_re_tot, rhs_re, b_re, chol_buf,
                            W_all_c, L_all_c, z_buf, M_draws,
                            df_t_est, small_sample_t, df_clade_ref_est, clade_ref_mode
                        );
                        if (wr >= REAL(w_re_sexp)[j]) exceed_global[j]++;
                    }
                }
            }
            double denom = static_cast<double>(n_resamp + 1);
            for (int j = 0; j < p; ++j) REAL(p_global_emp_sexp)[j] = static_cast<double>(exceed_global[j] + 1) / denom;
            }

        } else if (resample_mode == 2 && n_resamp > 0) {
            bool cluster_boot_valid = true;
            for (int ec = 0; ec < C_est; ++ec) {
                int orig_c = est_clade_ids[ec];
                if (has_cluster) {
                    if (Cluster_est[ec].size() < 2U) {
                        cluster_boot_valid = false;
                        INTEGER(resamp_method_sexp)[orig_c] = 6; // skipped_too_few_clusters
                    } else {
                        INTEGER(resamp_method_sexp)[orig_c] = 5; // cluster_multiplier_bootstrap
                    }
                } else {
                    INTEGER(resamp_method_sexp)[orig_c] = 4; // individual_multiplier_bootstrap
                }
            }
            if (!cluster_boot_valid) {
                for (int j = 0; j < p; ++j) REAL(p_global_emp_sexp)[j] = NA_REAL;
            } else {
            std::vector<int> exceed_global(p, 0);
            std::vector<std::vector<double>> Resid_est(C_est), Beta_boot(C_est);
            double neg_one = -1.0, pos_one = 1.0;

            for (int ec = 0; ec < C_est; ++ec) {
                int n_c = static_cast<int>(E_res_est[ec].size()) / q;
                Resid_est[ec] = G_res_est[ec];
                F77_CALL(dgemm)(&transN, &transN, &n_c, &p, &q,
                                &neg_one, E_res_est[ec].data(), &n_c, Beta_est[ec].data(), &q,
                                &pos_one, Resid_est[ec].data(), &n_c FCONE FCONE);
                Beta_boot[ec].resize(static_cast<size_t>(q) * p);
            }

            std::vector<std::vector<double>> E_mult(C_est);
            for (int ec = 0; ec < C_est; ++ec) E_mult[ec].resize(E_res_est[ec].size());

            for (int b_idx = 0; b_idx < n_resamp; ++b_idx) {
                uint64_t rng_st = static_cast<uint64_t>(base_seed) * 1000003ULL +
                                  static_cast<uint64_t>(b_idx + 1) * 1442695040888963407ULL;
                const uint64_t sign_seed = rng_st ^ 0xD1B54A32D192ED03ULL;

                for (int ec = 0; ec < C_est; ++ec) {
                    int n_c = static_cast<int>(E_res_est[ec].size()) / q;
                    std::vector<double> xi(n_c, 1.0);
                    if (has_cluster && Cluster_est[ec].size() >= 2U) {
                        for (size_t g = 0; g < Cluster_est[ec].size(); ++g) {
                            double w_g = shared_cluster_sign(sign_seed, cid_of_group[ec][g]);
                            for (int i : Cluster_est[ec][g]) xi[i] = w_g;
                        }
                    } else {
                        for (int i = 0; i < n_c; ++i) xi[i] = (splitmix64_next(rng_st) & 1ULL) ? 1.0 : -1.0;
                    }

                    for (int col = 0; col < q; ++col) {
                        const double* esrc = E_res_est[ec].data() + static_cast<size_t>(col) * n_c;
                        double* edst = E_mult[ec].data() + static_cast<size_t>(col) * n_c;
                        for (int i = 0; i < n_c; ++i) edst[i] = xi[i] * esrc[i];
                    }

                    F77_CALL(dgemm)(&transT, &transN, &q, &p, &n_c,
                                    &alpha_b, E_mult[ec].data(), &n_c, Resid_est[ec].data(), &n_c,
                                    &beta0, Beta_boot[ec].data(), &q FCONE FCONE);
                    int info_mb = 0;
                    F77_CALL(dpotrs)(&uplo, &q, &p, S_chol_est[ec].data(), &q,
                                     Beta_boot[ec].data(), &q, &info_mb FCONE);
                }

                #pragma omp parallel num_threads(n_threads)
                {
                    std::vector<double> W_tot(q2), W_tot_inv(q2), W_sq(q2), rhs_fe(q), b_fe(q), diff(q);
                    std::vector<double> W_c_cur(q2), V_c(q2), W_re_c(q2), W_re_tot(q2), rhs_re(q), b_re(q), chol_buf(q2);
                    std::vector<double> W_all_c(static_cast<size_t>(C_est) * q2), L_all_c(1), z_buf(1), M_draws(1);

                    #pragma omp for schedule(static)
                    for (int j = 0; j < p; ++j) {
                        double wf = 0, qh = 0, i2 = 0, t2 = 0, wr = 0, mcw = 0, mcp = 1, dh = 0, ucb = 0, pe = 1, pe_iut = 1, pre = NA_REAL;
                        evaluate_cross_clade_snp(
                            j, C_est, q, df_het, Beta_boot, Cov_est, CrossCov_est,
                            false, delta_equiv, alpha_equiv, 0, 0, 0,
                            wf, qh, i2, t2, wr, mcw, mcp, dh, ucb, pe, pe_iut, pre,
                            nullptr, nullptr, nullptr,
                            W_tot, W_tot_inv, W_sq, rhs_fe, b_fe, diff,
                            W_c_cur, V_c, W_re_c, W_re_tot, rhs_re, b_re, chol_buf,
                            W_all_c, L_all_c, z_buf, M_draws,
                            df_t_est, small_sample_t, df_clade_ref_est, clade_ref_mode
                        );
                        if (wr >= REAL(w_re_sexp)[j]) exceed_global[j]++;
                    }
                }
            }
            double denom = static_cast<double>(n_resamp + 1);
            for (int j = 0; j < p; ++j) REAL(p_global_emp_sexp)[j] = static_cast<double>(exceed_global[j] + 1) / denom;
            }
        } else {
            for (int j = 0; j < p; ++j) REAL(p_global_emp_sexp)[j] = NA_REAL;
        }
    }

    const int n_out = 35;
    SEXP res_list = PROTECT(Rf_allocVector(VECSXP, n_out));
    SEXP names    = PROTECT(Rf_allocVector(STRSXP, n_out));
    const char* fld[n_out] = {
        "overlap_mat", "r2_oof_mat", "resvar_mat", "lam_min", "lam_max", "cond_num", "eff_rank",
        "clade_status", "dof_clade", "dml_success", "dml_folds", "dml_eff_df",
        "cov_type", "n_clusters",
        "beta_fe", "beta_re", "se_re", "w_fe", "q_het", "mv_i2", "tau2",
        "w_re", "max_clade_w", "delta_hat", "ucb_delta", "p_equiv",
        "p_global_emp", "p_re_param_boot", "n_estimable_clades", "est_clade_ids", "clade_betas",
        "excl_reason", "resamp_method", "p_equiv_iut", "min_clade_p_raw"
    };
    for (int k = 0; k < n_out; ++k) SET_STRING_ELT(names, k, Rf_mkChar(fld[k]));
    Rf_setAttrib(res_list, R_NamesSymbol, names);

    SET_VECTOR_ELT(res_list, 0,  overlap_mat_sexp);
    SET_VECTOR_ELT(res_list, 1,  r2_oof_mat_sexp);
    SET_VECTOR_ELT(res_list, 2,  resvar_mat_sexp);
    SET_VECTOR_ELT(res_list, 3,  lam_min_sexp);
    SET_VECTOR_ELT(res_list, 4,  lam_max_sexp);
    SET_VECTOR_ELT(res_list, 5,  cond_num_sexp);
    SET_VECTOR_ELT(res_list, 6,  eff_rank_sexp);
    SET_VECTOR_ELT(res_list, 7,  status_sexp);
    SET_VECTOR_ELT(res_list, 8,  dof_sexp);
    SET_VECTOR_ELT(res_list, 9,  dml_ok_sexp);
    SET_VECTOR_ELT(res_list, 10, dml_folds_sexp);
    SET_VECTOR_ELT(res_list, 11, dml_effdf_sexp);
    SET_VECTOR_ELT(res_list, 12, cov_type_sexp);
    SET_VECTOR_ELT(res_list, 13, n_clusters_sexp);
    SET_VECTOR_ELT(res_list, 14, beta_fe_sexp);
    SET_VECTOR_ELT(res_list, 15, beta_re_sexp);
    SET_VECTOR_ELT(res_list, 16, se_re_sexp);
    SET_VECTOR_ELT(res_list, 17, w_fe_sexp);
    SET_VECTOR_ELT(res_list, 18, q_het_sexp);
    SET_VECTOR_ELT(res_list, 19, mvi2_sexp);
    SET_VECTOR_ELT(res_list, 20, tau2_sexp);
    SET_VECTOR_ELT(res_list, 21, w_re_sexp);
    SET_VECTOR_ELT(res_list, 22, max_clade_w_sexp);
    SET_VECTOR_ELT(res_list, 23, delta_hat_sexp);
    SET_VECTOR_ELT(res_list, 24, ucb_delta_sexp);
    SET_VECTOR_ELT(res_list, 25, p_equiv_sexp);
    SET_VECTOR_ELT(res_list, 26, p_global_emp_sexp);
    SET_VECTOR_ELT(res_list, 27, p_re_param_boot_sexp);
    SET_VECTOR_ELT(res_list, 28, c_est_sexp);
    SET_VECTOR_ELT(res_list, 29, est_ids_sexp);
    SET_VECTOR_ELT(res_list, 30, clade_betas_sexp);
    SET_VECTOR_ELT(res_list, 31, excl_reason_sexp);
    SET_VECTOR_ELT(res_list, 32, resamp_method_sexp);
    SET_VECTOR_ELT(res_list, 33, p_equiv_iut_sexp);
    SET_VECTOR_ELT(res_list, 34, min_clade_p_raw_sexp);

    UNPROTECT(37);
    return res_list;
}
