#include <R.h>
#include <Rinternals.h>
#include <R_ext/Rdynload.h>

extern SEXP C_idacco_read_bed(
    SEXP bed_path_sexp, SEXP n_ind_sexp, SEXP n_snp_sexp,
    SEXP maf_min_sexp, SEXP geno_max_sexp, SEXP scale_geno_sexp,
    SEXP keep_raw_sexp, SEXP n_threads_sexp
);

extern SEXP C_idacco_write_bed(SEXP bed_path_sexp, SEXP G_sexp);

extern SEXP C_idacco_art_score(
    SEXP G_scaled_sexp, SEXP G_raw_sexp, SEXP chr_sexp, SEXP bp_sexp,
    SEXP qtl_chr_sexp, SEXP qtl_start_sexp, SEXP qtl_end_sexp, SEXP qtl_weight_sexp,
    SEXP window_bp_sexp, SEXP ld_weight_mode_sexp,
    SEXP use_eld_sexp, SEXP use_fis_sexp, SEXP use_qtl_sexp, SEXP n_threads_sexp
);

extern SEXP C_idacco_scan(
    SEXP G_sexp, SEXP E_sexp, SEXP K_sexp, SEXP clade_sexp, SEXP n_clades_sexp,
    SEXP cluster_sexp, SEXP ortho_mode_sexp, SEXP n_folds_sexp, SEXP dml_lambda_sexp,
    SEXP small_sample_dml_sexp, SEXP min_clusters_sexp, SEXP strict_clusters_sexp,
    SEXP include_weak_sexp, SEXP min_overlap_sexp, SEXP min_eig_sexp, SEXP max_cond_sexp,
    SEXP delta_equiv_sexp, SEXP alpha_equiv_sexp, SEXP n_boot_equiv_sexp,
    SEXP resample_mode_sexp, SEXP n_resamp_sexp, SEXP n_re_boot_sexp,
    SEXP seed_sexp, SEXP n_threads_sexp, SEXP small_sample_t_sexp,
    SEXP cov_mode_sexp, SEXP clade_ref_mode_sexp
);

extern SEXP C_idacco_wcb_pass1(
    SEXP G_sexp, SEXP des_list_sexp, SEXP Sxx_tot_inv_sexp,
    SEXP pool_mode_sexp, SEXP cov_mode_sexp, SEXP block_sexp, SEXP n_threads_sexp
);

extern SEXP C_idacco_wcb_stream(
    SEXP G_sexp, SEXP des_list_sexp, SEXP Sxx_tot_inv_sexp,
    SEXP mult_list_sexp, SEXP mu_fe_sexp, SEXP obs_bundle_sexp, SEXP cfg_int_sexp
);

static const R_CallMethodDef CallEntries[] = {
    {"C_idacco_read_bed",   (DL_FUNC) &C_idacco_read_bed,    8},
    {"C_idacco_write_bed",  (DL_FUNC) &C_idacco_write_bed,   2},
    {"C_idacco_art_score",  (DL_FUNC) &C_idacco_art_score,  14},
    {"C_idacco_scan",       (DL_FUNC) &C_idacco_scan,       27},
    {"C_idacco_wcb_pass1",  (DL_FUNC) &C_idacco_wcb_pass1,   7},
    {"C_idacco_wcb_stream", (DL_FUNC) &C_idacco_wcb_stream,  7},
    {NULL, NULL, 0}
};

void R_init_idacco(DllInfo *dll) {
    R_registerRoutines(dll, NULL, CallEntries, NULL, NULL);
    R_useDynamicSymbols(dll, FALSE);
}
