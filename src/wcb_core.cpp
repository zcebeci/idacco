#define USE_FC_LEN_T
#include <R.h>
#include <Rinternals.h>
#include <R_ext/BLAS.h>
#include <R_ext/Lapack.h>

#ifndef FCONE
# define FCONE
#endif

#include <cstdint>
#include <vector>
#include <cmath>
#include <algorithm>
#include <numeric>

#ifdef _OPENMP
#include <omp.h>
#endif

namespace {

struct CladeDesign {
    int n_c;
    int Gc;
    int rk;
    int q;
    const int* idx;        // 1-based indices into G (length n_c)
    const int* cl;         // 1-based cluster id 1..Gc (length n_c)
    const double* U;       // n_c x rk (column-major)
    const double* Et;      // n_c x q  (column-major)
    const double* Sxx_g;   // (q*q) x Gc (column g is q x q col-major)
    const double* Sxx;     // q x q
    const double* Binv;    // q x q
    const double* A_g;     // (q*q) x Gc (CR3 leverage matrices per cluster)
    const double* M_c;     // q x q ((I - Sxx_c Sxx_tot_inv) Sxx_c for Q_piv)
    const double* Etu_g;   // (q*rk) x Gc (column g is q x rk col-major: Et_g^T U_g)
};

static inline void sym_inv_q(const double* V, int q, double* Vi) {
    if (q == 1) {
        Vi[0] = 1.0 / std::max(V[0], 1e-20);
        return;
    }
    double v00 = V[0], v01 = V[1], v11 = V[3];
    double det = std::max(v00 * v11 - v01 * v01, 1e-20);
    Vi[0] =  v11 / det;
    Vi[1] = -v01 / det;
    Vi[2] = -v01 / det;
    Vi[3] =  v00 / det;
}

static inline void mat_mul_qq(const double* A, const double* B, int q, double* C) {
    if (q == 1) {
        C[0] = A[0] * B[0];
        return;
    }
    C[0] = A[0] * B[0] + A[2] * B[1];
    C[1] = A[1] * B[0] + A[3] * B[1];
    C[2] = A[0] * B[2] + A[2] * B[3];
    C[3] = A[1] * B[2] + A[3] * B[3];
}

static inline void mat_vec_q(const double* A, const double* x, int q, double* y) {
    if (q == 1) {
        y[0] = A[0] * x[0];
        return;
    }
    y[0] = A[0] * x[0] + A[2] * x[1];
    y[1] = A[1] * x[0] + A[3] * x[1];
}

static inline double quad_q(const double* x, const double* M, int q) {
    if (q == 1) return std::max(0.0, x[0] * M[0] * x[0]);
    double mx0 = M[0] * x[0] + M[2] * x[1];
    double mx1 = M[1] * x[0] + M[3] * x[1];
    return std::max(0.0, x[0] * mx0 + x[1] * mx1);
}

static std::vector<CladeDesign> parse_designs(SEXP des_list_sexp, int q) {
    if (!Rf_isNewList(des_list_sexp)) Rf_error("des_list must be a list.");
    int C = Rf_length(des_list_sexp);
    std::vector<CladeDesign> des(C);
    for (int c = 0; c < C; ++c) {
        SEXP item = VECTOR_ELT(des_list_sexp, c);
        if (!Rf_isNewList(item) || Rf_length(item) < 11) {
            Rf_error("Malformed clade design list at clade %d.", c + 1);
        }
        SEXP idx_s   = VECTOR_ELT(item, 0);
        SEXP cl_s    = VECTOR_ELT(item, 1);
        SEXP Gc_s    = VECTOR_ELT(item, 2);
        SEXP U_s     = VECTOR_ELT(item, 3);
        SEXP Et_s    = VECTOR_ELT(item, 4);
        SEXP Sxxg_s  = VECTOR_ELT(item, 5);
        SEXP Sxx_s   = VECTOR_ELT(item, 6);
        SEXP Binv_s  = VECTOR_ELT(item, 7);
        SEXP Ag_s    = VECTOR_ELT(item, 8);
        SEXP Mc_s    = VECTOR_ELT(item, 9);
        SEXP Etug_s  = VECTOR_ELT(item, 10);

        des[c].n_c   = Rf_length(idx_s);
        des[c].Gc    = Rf_asInteger(Gc_s);
        des[c].rk    = Rf_ncols(U_s);
        des[c].q     = q;
        des[c].idx   = INTEGER(idx_s);
        des[c].cl    = INTEGER(cl_s);
        des[c].U     = REAL(U_s);
        des[c].Et    = REAL(Et_s);
        des[c].Sxx_g = REAL(Sxxg_s);
        des[c].Sxx   = REAL(Sxx_s);
        des[c].Binv  = REAL(Binv_s);
        des[c].A_g   = REAL(Ag_s);
        des[c].M_c   = REAL(Mc_s);
        des[c].Etu_g = REAL(Etug_s);
    }
    return des;
}

static inline void clade_est_one(
    const double* sxy_g, const CladeDesign& d, int cov_mode,
    double* beta_out, double* V_out
) {
    const int q = d.q;
    const int Gc = d.Gc;
    const int q2 = q * q;
    double stot[2] = {0.0, 0.0};
    for (int g = 0; g < Gc; ++g) {
        const double* sg = sxy_g + static_cast<size_t>(g) * q;
        for (int k = 0; k < q; ++k) stot[k] += sg[k];
    }
    mat_vec_q(d.Binv, stot, q, beta_out);

    double Om[4] = {0.0, 0.0, 0.0, 0.0};
    double u[2] = {0.0, 0.0}, u_adj[2] = {0.0, 0.0}, sxx_b[2] = {0.0, 0.0};
    for (int g = 0; g < Gc; ++g) {
        const double* sg = sxy_g + static_cast<size_t>(g) * q;
        const double* Sxxg = d.Sxx_g + static_cast<size_t>(g) * q2;
        mat_vec_q(Sxxg, beta_out, q, sxx_b);
        for (int k = 0; k < q; ++k) u[k] = sg[k] - sxx_b[k];
        if (cov_mode == 1) {
            const double* Ag = d.A_g + static_cast<size_t>(g) * q2;
            mat_vec_q(Ag, u, q, u_adj);
        } else {
            for (int k = 0; k < q; ++k) u_adj[k] = u[k];
        }
        if (q == 1) {
            Om[0] += u_adj[0] * u_adj[0];
        } else {
            Om[0] += u_adj[0] * u_adj[0];
            Om[1] += u_adj[1] * u_adj[0];
            Om[2] += u_adj[0] * u_adj[1];
            Om[3] += u_adj[1] * u_adj[1];
        }
    }
    double scale = (cov_mode == 1)
        ? (static_cast<double>(Gc - 1) / static_cast<double>(Gc))
        : (static_cast<double>(Gc) / static_cast<double>(Gc - 1));
    double tmp[4];
    mat_mul_qq(d.Binv, Om, q, tmp);
    mat_mul_qq(tmp, d.Binv, q, V_out);
    for (int k = 0; k < q2; ++k) V_out[k] *= scale;
}

static inline void pool_one_snp(
    int C, int q, int pool_mode,
    const std::vector<CladeDesign>& des,
    const double* Sxx_tot_inv,
    const double* betas,
    const double* Vs,
    double& out_T2, double& out_Q, double& out_mcw,
    double* out_mu,
    double& out_T1, double& out_T2m, double& out_maxt
) {
    const int q2 = q * q;
    double mcw = 0.0;
    double Vi_buf[4];
    for (int c = 0; c < C; ++c) {
        const double* bc = betas + static_cast<size_t>(c) * q;
        const double* Vc = Vs + static_cast<size_t>(c) * q2;
        sym_inv_q(Vc, q, Vi_buf);
        double cw = quad_q(bc, Vi_buf, q);
        if (cw > mcw) mcw = cw;
    }
    out_mcw = mcw;

    if (pool_mode == 0) {
        double num[2] = {0.0, 0.0};
        double Vnum[4] = {0.0, 0.0, 0.0, 0.0};
        double tmp1[4], tmp2[4], sb[2];
        for (int c = 0; c < C; ++c) {
            const double* bc = betas + static_cast<size_t>(c) * q;
            const double* Vc = Vs + static_cast<size_t>(c) * q2;
            mat_vec_q(des[c].Sxx, bc, q, sb);
            for (int k = 0; k < q; ++k) num[k] += sb[k];
            mat_mul_qq(des[c].Sxx, Vc, q, tmp1);
            mat_mul_qq(tmp1, des[c].Sxx, q, tmp2);
            for (int k = 0; k < q2; ++k) Vnum[k] += tmp2[k];
        }
        double mu[2] = {0.0, 0.0};
        mat_vec_q(Sxx_tot_inv, num, q, mu);
        if (out_mu) for (int k = 0; k < q; ++k) out_mu[k] = mu[k];

        double Vmu[4];
        mat_mul_qq(Sxx_tot_inv, Vnum, q, tmp1);
        mat_mul_qq(tmp1, Sxx_tot_inv, q, Vmu);
        double Vmu_inv[4];
        sym_inv_q(Vmu, q, Vmu_inv);
        out_T2 = quad_q(mu, Vmu_inv, q);

        if (q == 2) {
            out_T1   = (mu[0] * mu[0]) / std::max(Vmu[0], 1e-20);
            out_T2m  = (mu[1] * mu[1]) / std::max(Vmu[3], 1e-20);
            out_maxt = std::max(out_T1, out_T2m);
        } else {
            out_T1 = out_T2; out_T2m = 0.0; out_maxt = out_T2;
        }

        double q_num = 0.0, q_den = 0.0;
        double d[2];
        for (int c = 0; c < C; ++c) {
            const double* bc = betas + static_cast<size_t>(c) * q;
            const double* Vc = Vs + static_cast<size_t>(c) * q2;
            for (int k = 0; k < q; ++k) d[k] = bc[k] - mu[k];
            q_num += quad_q(d, des[c].Sxx, q);
            if (q == 1) {
                q_den += des[c].M_c[0] * Vc[0];
            } else {
                q_den += des[c].M_c[0] * Vc[0] + des[c].M_c[2] * Vc[1] +
                         des[c].M_c[1] * Vc[2] + des[c].M_c[3] * Vc[3];
            }
        }
        out_Q = q_num / std::max(q_den, 1e-20);
    } else {
        double Wsum[4] = {0.0, 0.0, 0.0, 0.0};
        double rhs[2] = {0.0, 0.0};
        double v_b[2];
        for (int c = 0; c < C; ++c) {
            const double* bc = betas + static_cast<size_t>(c) * q;
            const double* Vc = Vs + static_cast<size_t>(c) * q2;
            sym_inv_q(Vc, q, Vi_buf);
            for (int k = 0; k < q2; ++k) Wsum[k] += Vi_buf[k];
            mat_vec_q(Vi_buf, bc, q, v_b);
            for (int k = 0; k < q; ++k) rhs[k] += v_b[k];
        }
        double Wi[4];
        sym_inv_q(Wsum, q, Wi);
        double mu[2] = {0.0, 0.0};
        mat_vec_q(Wi, rhs, q, mu);
        if (out_mu) for (int k = 0; k < q; ++k) out_mu[k] = mu[k];

        out_T2 = quad_q(mu, Wsum, q);
        if (q == 2) {
            out_T1   = (mu[0] * mu[0]) / std::max(Wi[0], 1e-20);
            out_T2m  = (mu[1] * mu[1]) / std::max(Wi[3], 1e-20);
            out_maxt = std::max(out_T1, out_T2m);
        } else {
            out_T1 = out_T2; out_T2m = 0.0; out_maxt = out_T2;
        }

        double q_het = 0.0, d[2];
        for (int c = 0; c < C; ++c) {
            const double* bc = betas + static_cast<size_t>(c) * q;
            const double* Vc = Vs + static_cast<size_t>(c) * q2;
            sym_inv_q(Vc, q, Vi_buf);
            for (int k = 0; k < q; ++k) d[k] = bc[k] - mu[k];
            q_het += quad_q(d, Vi_buf, q);
        }
        out_Q = q_het;
    }
}

static void build_clade_block_stats(
    const double* G_ptr, int n_tot, int col_start, int bcols,
    const CladeDesign& d, bool need_uty,
    std::vector<double>& Y_buf,
    std::vector<double>& UtY_buf,
    std::vector<double>& Sxy_blk,
    std::vector<double>& Uty_blk,
    int n_threads
) {
    const int n_c = d.n_c;
    const int rk = d.rk;
    const int q = d.q;
    const int Gc = d.Gc;

    Y_buf.resize(static_cast<size_t>(n_c) * bcols);
    for (int bc = 0; bc < bcols; ++bc) {
        const double* gcol = G_ptr + static_cast<size_t>(col_start + bc) * n_tot;
        double* ycol = Y_buf.data() + static_cast<size_t>(bc) * n_c;
        for (int i = 0; i < n_c; ++i) ycol[i] = gcol[d.idx[i] - 1];
    }

    if (rk > 0) {
        UtY_buf.resize(static_cast<size_t>(rk) * bcols);
        char transT = 'T', transN = 'N';
        double a1 = 1.0, b0 = 0.0, am1 = -1.0, b1 = 1.0;
        F77_CALL(dgemm)(&transT, &transN, &rk, &bcols, &n_c,
                        &a1, d.U, &n_c, Y_buf.data(), &n_c,
                        &b0, UtY_buf.data(), &rk FCONE FCONE);
        F77_CALL(dgemm)(&transN, &transN, &n_c, &bcols, &rk,
                        &am1, d.U, &n_c, UtY_buf.data(), &rk,
                        &b1, Y_buf.data(), &n_c FCONE FCONE);
    }

    Sxy_blk.assign(static_cast<size_t>(bcols) * Gc * q, 0.0);
    if (need_uty) Uty_blk.assign(static_cast<size_t>(bcols) * Gc * rk, 0.0);

#ifndef _OPENMP
    (void)n_threads;
#endif
    #pragma omp parallel for schedule(static) num_threads(n_threads)
    for (int bc = 0; bc < bcols; ++bc) {
        const double* ycol = Y_buf.data() + static_cast<size_t>(bc) * n_c;
        double* s_dst = Sxy_blk.data() + static_cast<size_t>(bc) * Gc * q;
        double* u_dst = need_uty ? (Uty_blk.data() + static_cast<size_t>(bc) * Gc * rk) : nullptr;
        for (int i = 0; i < n_c; ++i) {
            int g = d.cl[i] - 1;
            double yi = ycol[i];
            double* sg = s_dst + static_cast<size_t>(g) * q;
            for (int k = 0; k < q; ++k) {
                sg[k] += d.Et[static_cast<size_t>(k) * n_c + i] * yi;
            }
            if (need_uty) {
                double* ug = u_dst + static_cast<size_t>(g) * rk;
                for (int r_i = 0; r_i < rk; ++r_i) {
                    ug[r_i] += d.U[static_cast<size_t>(r_i) * n_c + i] * yi;
                }
            }
        }
    }
}

static inline void bump_sorted_count_atomic(
    const double* sorted_vec, int n_all, double val, std::vector<int64_t>& diff_cnt
) {
    const double* it = std::upper_bound(sorted_vec, sorted_vec + n_all, val);
    int u = static_cast<int>(it - sorted_vec);
    if (u > 0) {
        #pragma omp atomic
        diff_cnt[u - 1] += 1;
    }
}

static inline void bump_sorted_count_local(
    const double* sorted_vec, int n_all, double val, std::vector<int64_t>& diff_cnt
) {
    const double* it = std::upper_bound(sorted_vec, sorted_vec + n_all, val);
    int u = static_cast<int>(it - sorted_vec);
    if (u > 0) diff_cnt[u - 1] += 1;
}

} // anonymous namespace

extern "C" SEXP C_idacco_wcb_pass1(
    SEXP G_sexp,
    SEXP des_list_sexp,
    SEXP Sxx_tot_inv_sexp,
    SEXP pool_mode_sexp,
    SEXP cov_mode_sexp,
    SEXP block_sexp,
    SEXP n_threads_sexp
) {
    if (!Rf_isReal(G_sexp) || !Rf_isMatrix(G_sexp)) Rf_error("G must be a numeric matrix.");
    int n_tot = Rf_nrows(G_sexp);
    int p = Rf_ncols(G_sexp);
    int q = Rf_nrows(Sxx_tot_inv_sexp);
    if (q < 1 || q > 2) Rf_error("WCB supports q in {1, 2}.");

    const double* G_ptr = REAL(G_sexp);
    const double* Sxx_tot_inv = REAL(Sxx_tot_inv_sexp);
    int pool_mode = Rf_asInteger(pool_mode_sexp);
    int cov_mode  = Rf_asInteger(cov_mode_sexp);
    int block     = std::max(64, Rf_asInteger(block_sexp));
    int n_threads = std::max(1, Rf_asInteger(n_threads_sexp));

    std::vector<CladeDesign> des = parse_designs(des_list_sexp, q);
    int C = static_cast<int>(des.size());
    int q2 = q * q;

#ifndef _OPENMP
    (void)n_threads;
#endif

    SEXP T2_s   = PROTECT(Rf_allocVector(REALSXP, p));
    SEXP Q_s    = PROTECT(Rf_allocVector(REALSXP, p));
    SEXP mcw_s  = PROTECT(Rf_allocVector(REALSXP, p));
    SEXP mu_s   = PROTECT(Rf_allocMatrix(REALSXP, q, p));
    SEXP T1_s   = PROTECT(q == 2 ? Rf_allocVector(REALSXP, p) : R_NilValue);
    SEXP T2m_s  = PROTECT(q == 2 ? Rf_allocVector(REALSXP, p) : R_NilValue);
    SEXP maxt_s = PROTECT(q == 2 ? Rf_allocVector(REALSXP, p) : R_NilValue);

    double* T2_p   = REAL(T2_s);
    double* Q_p    = REAL(Q_s);
    double* mcw_p  = REAL(mcw_s);
    double* mu_p   = REAL(mu_s);
    double* T1_p   = (q == 2) ? REAL(T1_s) : nullptr;
    double* T2m_p  = (q == 2) ? REAL(T2m_s) : nullptr;
    double* maxt_p = (q == 2) ? REAL(maxt_s) : nullptr;

    std::vector<double> Y_buf, UtY_buf, Uty_dummy;
    std::vector<std::vector<double>> Sxy_all(C);

    for (int s = 0; s < p; s += block) {
        int bcols = std::min(block, p - s);
        for (int c = 0; c < C; ++c) {
            build_clade_block_stats(G_ptr, n_tot, s, bcols, des[c], false, Y_buf, UtY_buf, Sxy_all[c], Uty_dummy, n_threads);
        }

        #pragma omp parallel num_threads(n_threads)
        {
            std::vector<double> betas(static_cast<size_t>(C) * q);
            std::vector<double> Vs(static_cast<size_t>(C) * q2);
            #pragma omp for schedule(static)
            for (int bc = 0; bc < bcols; ++bc) {
                int j = s + bc;
                for (int c = 0; c < C; ++c) {
                    const double* sxy_j = Sxy_all[c].data() + static_cast<size_t>(bc) * des[c].Gc * q;
                    clade_est_one(sxy_j, des[c], cov_mode,
                                  betas.data() + static_cast<size_t>(c) * q,
                                  Vs.data() + static_cast<size_t>(c) * q2);
                }
                double t1 = 0.0, t2m = 0.0, mt = 0.0;
                pool_one_snp(C, q, pool_mode, des, Sxx_tot_inv, betas.data(), Vs.data(),
                             T2_p[j], Q_p[j], mcw_p[j],
                             mu_p + static_cast<size_t>(j) * q,
                             t1, t2m, mt);
                if (q == 2) {
                    T1_p[j] = t1; T2m_p[j] = t2m; maxt_p[j] = mt;
                }
            }
        }
    }

    SEXP out = PROTECT(Rf_allocVector(VECSXP, 7));
    SEXP nms = PROTECT(Rf_allocVector(STRSXP, 7));
    const char* cn[7] = {"T2_fe", "Q_het", "max_clade_W", "mu_fe", "T2_fe1", "T2_fe2", "T2_max_t"};
    for (int i = 0; i < 7; ++i) SET_STRING_ELT(nms, i, Rf_mkChar(cn[i]));
    Rf_setAttrib(out, R_NamesSymbol, nms);
    SET_VECTOR_ELT(out, 0, T2_s);
    SET_VECTOR_ELT(out, 1, Q_s);
    SET_VECTOR_ELT(out, 2, mcw_s);
    SET_VECTOR_ELT(out, 3, mu_s);
    SET_VECTOR_ELT(out, 4, T1_s);
    SET_VECTOR_ELT(out, 5, T2m_s);
    SET_VECTOR_ELT(out, 6, maxt_s);
    UNPROTECT(9);
    return out;
}

extern "C" SEXP C_idacco_wcb_stream(
    SEXP G_sexp,
    SEXP des_list_sexp,
    SEXP Sxx_tot_inv_sexp,
    SEXP mult_list_sexp,
    SEXP mu_fe_sexp,
    SEXP obs_bundle_sexp,
    SEXP cfg_int_sexp
) {
    if (!Rf_isReal(G_sexp) || !Rf_isMatrix(G_sexp)) Rf_error("G must be a numeric matrix.");
    int n_tot = Rf_nrows(G_sexp);
    int p_blk = Rf_ncols(G_sexp);
    int q = Rf_nrows(Sxx_tot_inv_sexp);
    if (q < 1 || q > 2) Rf_error("WCB supports q in {1, 2}.");

    const int* cfg = INTEGER(cfg_int_sexp);
    int pool_mode    = cfg[0];
    int cov_mode     = cfg[1];
    int do_pooled    = cfg[2];
    int do_locus     = cfg[3];
    int do_cal       = cfg[4];
    int block        = std::max(64, cfg[5]);
    int res_cap      = std::max(0, cfg[6]);
    int n_threads    = std::max(1, cfg[7]);
    int exact_reproj = cfg[8];

    std::vector<CladeDesign> des = parse_designs(des_list_sexp, q);
    int C = static_cast<int>(des.size());
    int q2 = q * q;

    int B = Rf_nrows(VECTOR_ELT(mult_list_sexp, 0));
    std::vector<const double*> mult_ptrs(C);
    for (int c = 0; c < C; ++c) mult_ptrs[c] = REAL(VECTOR_ELT(mult_list_sexp, c));

    const double* G_ptr       = REAL(G_sexp);
    const double* Sxx_tot_inv = REAL(Sxx_tot_inv_sexp);
    const double* mu_fe_ptr   = REAL(mu_fe_sexp);

    int n_streams = (q == 2) ? 6 : 3;
    SEXP obs_loc_l = VECTOR_ELT(obs_bundle_sexp, 0);
    SEXP obs_srt_l = VECTOR_ELT(obs_bundle_sexp, 1);
    SEXP obs_cal_l = VECTOR_ELT(obs_bundle_sexp, 2);

    int p_all = 0;
    if (do_pooled) {
        if (!Rf_isNull(obs_srt_l)) p_all = Rf_length(VECTOR_ELT(obs_srt_l, 0));
        else if (do_cal && !Rf_isNull(obs_cal_l)) p_all = Rf_length(VECTOR_ELT(obs_cal_l, 0));
    }

    std::vector<const double*> obs_loc(6, nullptr);
    std::vector<const double*> obs_srt(6, nullptr);
    std::vector<const double*> obs_cal(6, nullptr);
    for (int s_i = 0; s_i < n_streams; ++s_i) {
        if (do_locus && !Rf_isNull(obs_loc_l) && !Rf_isNull(VECTOR_ELT(obs_loc_l, s_i)))
            obs_loc[s_i] = REAL(VECTOR_ELT(obs_loc_l, s_i));
        if (do_pooled && !Rf_isNull(obs_srt_l) && !Rf_isNull(VECTOR_ELT(obs_srt_l, s_i)))
            obs_srt[s_i] = REAL(VECTOR_ELT(obs_srt_l, s_i));
        if (do_pooled && do_cal && !Rf_isNull(obs_cal_l) && !Rf_isNull(VECTOR_ELT(obs_cal_l, s_i)))
            obs_cal[s_i] = REAL(VECTOR_ELT(obs_cal_l, s_i));
    }

#ifndef _OPENMP
    (void)n_threads;
#endif

    std::vector<std::vector<int64_t>> diff_raw(n_streams);
    std::vector<std::vector<int64_t>> diff_cal(n_streams);
    std::vector<std::vector<int>>     loc_cnt(n_streams);
    std::vector<double>               sum_boot(n_streams, 0.0);

    for (int s_i = 0; s_i < n_streams; ++s_i) {
        if (do_pooled && p_all > 0) {
            if (obs_srt[s_i] != nullptr) diff_raw[s_i].assign(p_all, 0);
            if (do_cal && obs_cal[s_i] != nullptr) diff_cal[s_i].assign(p_all, 0);
        }
        if (do_locus) loc_cnt[s_i].assign(p_blk, 0);
    }

    int64_t total_draws = static_cast<int64_t>(B) * static_cast<int64_t>(p_blk);
    int64_t stride = (res_cap > 0 && total_draws > res_cap)
        ? ((total_draws + res_cap - 1) / res_cap) : 1;
    int actual_res = (res_cap > 0 && total_draws > 0)
        ? static_cast<int>((total_draws + stride - 1) / stride) : 0;
    std::vector<std::vector<double>> reservoir(n_streams);
    for (int s_i = 0; s_i < n_streams; ++s_i) {
        if (actual_res > 0) reservoir[s_i].assign(actual_res, 0.0);
    }

    int max_Gc = 1, max_rk = 1;
    for (int c = 0; c < C; ++c) {
        if (des[c].Gc > max_Gc) max_Gc = des[c].Gc;
        if (des[c].rk > max_rk) max_rk = des[c].rk;
    }

    std::vector<double> Y_buf, UtY_buf;
    std::vector<std::vector<double>> Sxy_all(C), Uty_all(C);

    for (int s = 0; s < p_blk; s += block) {
        int bcols = std::min(block, p_blk - s);
        for (int c = 0; c < C; ++c) {
            build_clade_block_stats(G_ptr, n_tot, s, bcols, des[c], exact_reproj != 0,
                                    Y_buf, UtY_buf, Sxy_all[c], Uty_all[c], n_threads);
        }

        const bool use_local_diff = (do_pooled && p_all > 0) &&
            (static_cast<uint64_t>(p_all) * static_cast<uint64_t>(n_streams) * static_cast<uint64_t>(n_threads) <= 16000000ULL);

        #pragma omp parallel num_threads(n_threads)
        {
            std::vector<double> sxy_star(static_cast<size_t>(max_Gc) * q);
            std::vector<double> sxy_h_star(static_cast<size_t>(max_Gc) * q);
            std::vector<double> tot_uty(max_rk);
            std::vector<double> tot_uty_h(max_rk);
            std::vector<double> betas_fe(static_cast<size_t>(C) * q);
            std::vector<double> Vs_fe(static_cast<size_t>(C) * q2);
            std::vector<double> betas_het(static_cast<size_t>(C) * q);
            std::vector<double> Vs_het(static_cast<size_t>(C) * q2);
            double local_sum[6] = {0.0, 0.0, 0.0, 0.0, 0.0, 0.0};
            std::vector<std::vector<int64_t>> local_diff_raw(n_streams);
            std::vector<std::vector<int64_t>> local_diff_cal(n_streams);
            if (use_local_diff) {
                for (int s_i = 0; s_i < n_streams; ++s_i) {
                    if (!diff_raw[s_i].empty()) local_diff_raw[s_i].assign(p_all, 0);
                    if (do_cal && !diff_cal[s_i].empty()) local_diff_cal[s_i].assign(p_all, 0);
                }
            }

            #pragma omp for schedule(static)
            for (int bc = 0; bc < bcols; ++bc) {
                int j = s + bc;
                const double* mu_j = mu_fe_ptr + static_cast<size_t>(j) * q;

                for (int b_i = 0; b_i < B; ++b_i) {
                    for (int c = 0; c < C; ++c) {
                        const CladeDesign& dc = des[c];
                        const int Gc = dc.Gc;
                        const int rk = dc.rk;
                        const double* m_ptr = mult_ptrs[c];
                        const double* sxy_j = Sxy_all[c].data() + static_cast<size_t>(bc) * Gc * q;

                        if (exact_reproj && rk > 0) {
                            const double* uty_j = Uty_all[c].data() + static_cast<size_t>(bc) * Gc * rk;
                            std::fill(tot_uty.begin(), tot_uty.begin() + rk, 0.0);
                            std::fill(tot_uty_h.begin(), tot_uty_h.begin() + rk, 0.0);
                            for (int g = 0; g < Gc; ++g) {
                                double mg = m_ptr[static_cast<size_t>(g) * B + b_i];
                                const double* ug = uty_j + static_cast<size_t>(g) * rk;
                                const double* etug = dc.Etu_g + static_cast<size_t>(g) * q * rk;
                                for (int r_i = 0; r_i < rk; ++r_i) {
                                    double uval = ug[r_i];
                                    tot_uty[r_i] += mg * uval;
                                    double adj = 0.0;
                                    for (int k = 0; k < q; ++k) adj += etug[r_i * q + k] * mu_j[k];
                                    tot_uty_h[r_i] += mg * (uval - adj);
                                }
                            }
                            double sxx_mu[2];
                            for (int g = 0; g < Gc; ++g) {
                                double mg = m_ptr[static_cast<size_t>(g) * B + b_i];
                                const double* sg = sxy_j + static_cast<size_t>(g) * q;
                                const double* Sxxg = dc.Sxx_g + static_cast<size_t>(g) * q2;
                                const double* etug = dc.Etu_g + static_cast<size_t>(g) * q * rk;
                                mat_vec_q(Sxxg, mu_j, q, sxx_mu);
                                double* dst_f = sxy_star.data() + static_cast<size_t>(g) * q;
                                double* dst_h = sxy_h_star.data() + static_cast<size_t>(g) * q;
                                for (int k = 0; k < q; ++k) {
                                    double proj_f = 0.0, proj_h = 0.0;
                                    for (int r_i = 0; r_i < rk; ++r_i) {
                                        double ev = etug[r_i * q + k];
                                        proj_f += ev * tot_uty[r_i];
                                        proj_h += ev * tot_uty_h[r_i];
                                    }
                                    dst_f[k] = mg * sg[k] - proj_f;
                                    dst_h[k] = mg * (sg[k] - sxx_mu[k]) - proj_h;
                                }
                            }
                        } else {
                            double sxx_mu[2];
                            for (int g = 0; g < Gc; ++g) {
                                double mg = m_ptr[static_cast<size_t>(g) * B + b_i];
                                const double* sg = sxy_j + static_cast<size_t>(g) * q;
                                const double* Sxxg = dc.Sxx_g + static_cast<size_t>(g) * q2;
                                mat_vec_q(Sxxg, mu_j, q, sxx_mu);
                                double* dst_f = sxy_star.data() + static_cast<size_t>(g) * q;
                                double* dst_h = sxy_h_star.data() + static_cast<size_t>(g) * q;
                                for (int k = 0; k < q; ++k) {
                                    dst_f[k] = mg * sg[k];
                                    dst_h[k] = mg * (sg[k] - sxx_mu[k]);
                                }
                            }
                        }

                        clade_est_one(sxy_star.data(), dc, cov_mode,
                                      betas_fe.data() + static_cast<size_t>(c) * q,
                                      Vs_fe.data() + static_cast<size_t>(c) * q2);
                        clade_est_one(sxy_h_star.data(), dc, cov_mode,
                                      betas_het.data() + static_cast<size_t>(c) * q,
                                      Vs_het.data() + static_cast<size_t>(c) * q2);
                    }

                    double t2_f = 0.0, q_ign = 0.0, mcw_f = 0.0, t1_f = 0.0, t2m_f = 0.0, mt_f = 0.0;
                    pool_one_snp(C, q, pool_mode, des, Sxx_tot_inv, betas_fe.data(), Vs_fe.data(),
                                 t2_f, q_ign, mcw_f, nullptr, t1_f, t2m_f, mt_f);

                    double t2_ign = 0.0, q_h = 0.0, mcw_ign = 0.0, d1 = 0.0, d2 = 0.0, d3 = 0.0;
                    pool_one_snp(C, q, pool_mode, des, Sxx_tot_inv, betas_het.data(), Vs_het.data(),
                                 t2_ign, q_h, mcw_ign, nullptr, d1, d2, d3);

                    double vals[6] = {t2_f, q_h, mcw_f, t1_f, t2m_f, mt_f};
                    int64_t linear_idx = static_cast<int64_t>(j) * B + b_i;
                    bool keep_res = (actual_res > 0) && ((linear_idx % stride) == 0);
                    int r_pos = keep_res ? static_cast<int>(linear_idx / stride) : -1;

                    for (int s_i = 0; s_i < n_streams; ++s_i) {
                        double v = std::isfinite(vals[s_i]) ? vals[s_i] : 0.0;
                        local_sum[s_i] += v;
                        if (keep_res && r_pos < actual_res) reservoir[s_i][r_pos] = v;
                        if (do_locus && obs_loc[s_i] != nullptr && v >= obs_loc[s_i][j]) {
                            loc_cnt[s_i][j] += 1;
                        }
                        if (do_pooled && p_all > 0) {
                            if (use_local_diff) {
                                if (obs_srt[s_i] != nullptr && !local_diff_raw[s_i].empty())
                                    bump_sorted_count_local(obs_srt[s_i], p_all, v, local_diff_raw[s_i]);
                                if (do_cal && obs_cal[s_i] != nullptr && !local_diff_cal[s_i].empty())
                                    bump_sorted_count_local(obs_cal[s_i], p_all, v, local_diff_cal[s_i]);
                            } else {
                                if (obs_srt[s_i] != nullptr && !diff_raw[s_i].empty())
                                    bump_sorted_count_atomic(obs_srt[s_i], p_all, v, diff_raw[s_i]);
                                if (do_cal && obs_cal[s_i] != nullptr && !diff_cal[s_i].empty())
                                    bump_sorted_count_atomic(obs_cal[s_i], p_all, v, diff_cal[s_i]);
                            }
                        }
                    }
                }
            }

            #pragma omp critical
            {
                for (int s_i = 0; s_i < n_streams; ++s_i) {
                    sum_boot[s_i] += local_sum[s_i];
                    if (use_local_diff) {
                        if (!local_diff_raw[s_i].empty()) {
                            for (int k = 0; k < p_all; ++k) diff_raw[s_i][k] += local_diff_raw[s_i][k];
                        }
                        if (do_cal && !local_diff_cal[s_i].empty()) {
                            for (int k = 0; k < p_all; ++k) diff_cal[s_i][k] += local_diff_cal[s_i][k];
                        }
                    }
                }
            }
        }
    }

    if (do_pooled && p_all > 0) {
        for (int s_i = 0; s_i < n_streams; ++s_i) {
            if (!diff_raw[s_i].empty()) {
                for (int k = p_all - 2; k >= 0; --k) diff_raw[s_i][k] += diff_raw[s_i][k + 1];
            }
            if (do_cal && !diff_cal[s_i].empty()) {
                for (int k = p_all - 2; k >= 0; --k) diff_cal[s_i][k] += diff_cal[s_i][k + 1];
            }
        }
    }

    SEXP out_raw = PROTECT(Rf_allocVector(VECSXP, n_streams));
    SEXP out_cal = PROTECT(Rf_allocVector(VECSXP, n_streams));
    SEXP out_loc = PROTECT(Rf_allocVector(VECSXP, n_streams));
    SEXP out_res = PROTECT(Rf_allocVector(VECSXP, n_streams));
    SEXP out_sum = PROTECT(Rf_allocVector(REALSXP, n_streams));

    for (int s_i = 0; s_i < n_streams; ++s_i) {
        REAL(out_sum)[s_i] = sum_boot[s_i];
        if (do_pooled && !diff_raw[s_i].empty()) {
            SEXP v = PROTECT(Rf_allocVector(REALSXP, p_all));
            double* vp = REAL(v);
            for (int k = 0; k < p_all; ++k) vp[k] = static_cast<double>(diff_raw[s_i][k]);
            SET_VECTOR_ELT(out_raw, s_i, v);
            UNPROTECT(1);
        } else {
            SET_VECTOR_ELT(out_raw, s_i, R_NilValue);
        }
        if (do_pooled && do_cal && !diff_cal[s_i].empty()) {
            SEXP v = PROTECT(Rf_allocVector(REALSXP, p_all));
            double* vp = REAL(v);
            for (int k = 0; k < p_all; ++k) vp[k] = static_cast<double>(diff_cal[s_i][k]);
            SET_VECTOR_ELT(out_cal, s_i, v);
            UNPROTECT(1);
        } else {
            SET_VECTOR_ELT(out_cal, s_i, R_NilValue);
        }
        if (do_locus) {
            SEXP v = PROTECT(Rf_allocVector(INTSXP, p_blk));
            int* vp = INTEGER(v);
            for (int j = 0; j < p_blk; ++j) vp[j] = loc_cnt[s_i][j];
            SET_VECTOR_ELT(out_loc, s_i, v);
            UNPROTECT(1);
        } else {
            SET_VECTOR_ELT(out_loc, s_i, R_NilValue);
        }
        if (actual_res > 0) {
            SEXP v = PROTECT(Rf_allocVector(REALSXP, actual_res));
            std::copy(reservoir[s_i].begin(), reservoir[s_i].end(), REAL(v));
            SET_VECTOR_ELT(out_res, s_i, v);
            UNPROTECT(1);
        } else {
            SET_VECTOR_ELT(out_res, s_i, R_NilValue);
        }
    }

    SEXP res = PROTECT(Rf_allocVector(VECSXP, 6));
    SEXP nms = PROTECT(Rf_allocVector(STRSXP, 6));
    const char* cn[6] = {"exceed_raw", "exceed_cal", "locus_exceed", "reservoir", "sum_boot", "n_draws"};
    for (int i = 0; i < 6; ++i) SET_STRING_ELT(nms, i, Rf_mkChar(cn[i]));
    Rf_setAttrib(res, R_NamesSymbol, nms);
    SET_VECTOR_ELT(res, 0, out_raw);
    SET_VECTOR_ELT(res, 1, out_cal);
    SET_VECTOR_ELT(res, 2, out_loc);
    SET_VECTOR_ELT(res, 3, out_res);
    SET_VECTOR_ELT(res, 4, out_sum);
    SET_VECTOR_ELT(res, 5, Rf_ScalarReal(static_cast<double>(total_draws)));
    UNPROTECT(7);
    return res;
}
