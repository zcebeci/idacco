#include <R.h>
#include <Rinternals.h>

#include <cstdio>
#include <cstdint>
#include <vector>
#include <cmath>
#include <algorithm>

#ifdef _OPENMP
#include <omp.h>
#endif

extern "C" SEXP C_idacco_read_bed(
    SEXP bed_path_sexp, SEXP n_ind_sexp, SEXP n_snp_sexp,
    SEXP maf_min_sexp, SEXP geno_max_sexp, SEXP scale_geno_sexp,
    SEXP keep_raw_sexp, SEXP n_threads_sexp
) {
    if (!Rf_isString(bed_path_sexp) || Rf_length(bed_path_sexp) != 1) {
        Rf_error("bed_path must be a single character string.");
    }
    const char* bed_path = CHAR(STRING_ELT(bed_path_sexp, 0));
    int n_ind = Rf_asInteger(n_ind_sexp);
    int n_snp = Rf_asInteger(n_snp_sexp);
    double maf_min = Rf_asReal(maf_min_sexp);
    double geno_max = Rf_asReal(geno_max_sexp);
    int scale_geno = Rf_asLogical(scale_geno_sexp);
    int keep_raw = Rf_asLogical(keep_raw_sexp);
    int n_threads = std::max(1, Rf_asInteger(n_threads_sexp));

    if (n_ind <= 0 || n_snp <= 0) Rf_error("n_ind and n_snp must be positive.");
    if (!std::isfinite(maf_min) || maf_min < 0.0 || maf_min >= 0.5) Rf_error("maf_min must be in [0, 0.5).");
    if (!std::isfinite(geno_max) || geno_max < 0.0 || geno_max > 1.0) Rf_error("geno_max must be in [0, 1].");

    FILE* fp = std::fopen(bed_path, "rb");
    if (!fp) Rf_error("Failed to open PLINK .bed file: %s", bed_path);

    if (std::fseek(fp, 0, SEEK_END) != 0) {
        std::fclose(fp);
        Rf_error("Failed to determine PLINK .bed file size.");
    }
    long file_size = std::ftell(fp);
    std::rewind(fp);

    size_t bytes_per_snp = static_cast<size_t>((n_ind + 3) / 4);
    size_t expected_payload = bytes_per_snp * static_cast<size_t>(n_snp);
    size_t expected_total = expected_payload + 3U;

    if (file_size < 0 || static_cast<size_t>(file_size) != expected_total) {
        std::fclose(fp);
        Rf_error("PLINK .bed file size does not match .fam (%d) and .bim (%d) (expected: %zu, actual: %ld).",
                 n_ind, n_snp, expected_total, file_size);
    }

    unsigned char header[3];
    if (std::fread(header, 1, 3, fp) != 3 || header[0] != 0x6c || header[1] != 0x1b) {
        std::fclose(fp);
        Rf_error("Invalid PLINK .bed magic bytes.");
    }
    if (header[2] != 0x01) {
        std::fclose(fp);
        Rf_error("Only SNP-major PLINK .bed format (mode 0x01) is supported.");
    }

    std::vector<uint8_t> raw_buf(expected_payload);
    size_t n_read = std::fread(raw_buf.data(), 1, expected_payload, fp);
    std::fclose(fp);
    if (n_read != expected_payload) Rf_error("Failed to read complete PLINK .bed payload.");

    std::vector<double> af_a1_all(n_snp, 0.0), maf_all(n_snp, 0.0), miss_all(n_snp, 0.0);
    std::vector<uint8_t> keep_flag(n_snp, 0);

#ifndef _OPENMP
    (void)n_threads;
#endif

    #pragma omp parallel for schedule(static) num_threads(n_threads)
    for (int j = 0; j < n_snp; ++j) {
        const uint8_t* snp_bytes = raw_buf.data() + static_cast<size_t>(j) * bytes_per_snp;
        int n_valid = 0, n_miss = 0;
        double sum_a1 = 0.0;
        for (int i = 0; i < n_ind; ++i) {
            uint8_t code = (snp_bytes[i >> 2] >> ((i & 3) << 1)) & 0x03;
            if (code == 0x00) { sum_a1 += 2.0; n_valid++; }
            else if (code == 0x02) { sum_a1 += 1.0; n_valid++; }
            else if (code == 0x03) { n_valid++; }
            else { n_miss++; }
        }
        double miss_rate = static_cast<double>(n_miss) / static_cast<double>(n_ind);
        double af_a1 = (n_valid > 0) ? (sum_a1 / (2.0 * static_cast<double>(n_valid))) : 0.0;
        double maf = std::min(af_a1, 1.0 - af_a1);
        af_a1_all[j] = af_a1;
        maf_all[j] = maf;
        miss_all[j] = miss_rate;
        if (n_valid > 0 && miss_rate <= geno_max && maf >= maf_min) keep_flag[j] = 1;
    }

    std::vector<int> kept_snps;
    kept_snps.reserve(n_snp);
    for (int j = 0; j < n_snp; ++j) if (keep_flag[j]) kept_snps.push_back(j);
    int p_kept = static_cast<int>(kept_snps.size());
    if (p_kept == 0) Rf_error("No SNPs remained after quality control filtering.");

    SEXP G_sexp        = PROTECT(Rf_allocMatrix(REALSXP, n_ind, p_kept));
    SEXP G_raw_sexp    = PROTECT(keep_raw ? Rf_allocMatrix(REALSXP, n_ind, p_kept) : R_NilValue);
    SEXP kept_idx_sexp = PROTECT(Rf_allocVector(INTSXP, p_kept));
    SEXP af_out_sexp   = PROTECT(Rf_allocVector(REALSXP, p_kept));
    SEXP maf_out_sexp  = PROTECT(Rf_allocVector(REALSXP, p_kept));
    SEXP miss_out_sexp = PROTECT(Rf_allocVector(REALSXP, p_kept));

    double* G_out     = REAL(G_sexp);
    double* G_raw_out = keep_raw ? REAL(G_raw_sexp) : nullptr;
    for (int k = 0; k < p_kept; ++k) {
        int orig_j = kept_snps[k];
        INTEGER(kept_idx_sexp)[k] = orig_j + 1;
        REAL(af_out_sexp)[k]      = af_a1_all[orig_j];
        REAL(maf_out_sexp)[k]     = maf_all[orig_j];
        REAL(miss_out_sexp)[k]    = miss_all[orig_j];
    }

    #pragma omp parallel for schedule(static) num_threads(n_threads)
    for (int k = 0; k < p_kept; ++k) {
        int orig_j = kept_snps[k];
        const uint8_t* snp_bytes = raw_buf.data() + static_cast<size_t>(orig_j) * bytes_per_snp;
        double* g_col = G_out + static_cast<size_t>(k) * n_ind;
        double* raw_col = keep_raw ? (G_raw_out + static_cast<size_t>(k) * n_ind) : nullptr;
        double af_a1 = af_a1_all[orig_j];
        double mean_g = 2.0 * af_a1;
        double sd_g = std::sqrt(std::max(1e-8, 2.0 * af_a1 * (1.0 - af_a1)));
        for (int i = 0; i < n_ind; ++i) {
            uint8_t code = (snp_bytes[i >> 2] >> ((i & 3) << 1)) & 0x03;
            double val_raw = NA_REAL, val_imp = mean_g;
            if (code == 0x00) { val_raw = 2.0; val_imp = 2.0; }
            else if (code == 0x02) { val_raw = 1.0; val_imp = 1.0; }
            else if (code == 0x03) { val_raw = 0.0; val_imp = 0.0; }
            if (keep_raw) raw_col[i] = val_raw;
            g_col[i] = scale_geno ? ((val_imp - mean_g) / sd_g) : val_imp;
        }
    }

    SEXP res = PROTECT(Rf_allocVector(VECSXP, 6));
    SEXP nms = PROTECT(Rf_allocVector(STRSXP, 6));
    const char* cn[6] = {"G", "G_raw", "kept_idx", "af_a1", "maf", "missing_rate"};
    for (int i = 0; i < 6; ++i) SET_STRING_ELT(nms, i, Rf_mkChar(cn[i]));
    Rf_setAttrib(res, R_NamesSymbol, nms);
    SET_VECTOR_ELT(res, 0, G_sexp);
    SET_VECTOR_ELT(res, 1, G_raw_sexp);
    SET_VECTOR_ELT(res, 2, kept_idx_sexp);
    SET_VECTOR_ELT(res, 3, af_out_sexp);
    SET_VECTOR_ELT(res, 4, maf_out_sexp);
    SET_VECTOR_ELT(res, 5, miss_out_sexp);
    UNPROTECT(8);
    return res;
}

extern "C" SEXP C_idacco_write_bed(SEXP bed_path_sexp, SEXP G_sexp) {
    if (!Rf_isString(bed_path_sexp) || Rf_length(bed_path_sexp) != 1) Rf_error("Invalid bed_path.");
    if (!Rf_isReal(G_sexp) || !Rf_isMatrix(G_sexp)) Rf_error("G must be a numeric matrix.");
    const char* bed_path = CHAR(STRING_ELT(bed_path_sexp, 0));
    int n_ind = Rf_nrows(G_sexp), n_snp = Rf_ncols(G_sexp);
    if (n_ind <= 0 || n_snp <= 0) Rf_error("Genotype matrix cannot be empty.");
    const double* G_ptr = REAL(G_sexp);

    size_t total_cells = static_cast<size_t>(n_ind) * static_cast<size_t>(n_snp);
    for (size_t idx = 0; idx < total_cells; ++idx) {
        double v = G_ptr[idx];
        if (ISNAN(v)) continue;
        if (!std::isfinite(v)) Rf_error("Infinite value detected in genotype matrix.");
        double r = std::round(v);
        if (std::fabs(v - r) > 1e-8 || r < 0.0 || r > 2.0) {
            Rf_error("PLINK .bed only accepts 0, 1, 2, or NA (invalid value: %.4f).", v);
        }
    }

    FILE* fp = std::fopen(bed_path, "wb");
    if (!fp) Rf_error("Failed to open PLINK .bed file for writing: %s", bed_path);
    unsigned char header[3] = {0x6c, 0x1b, 0x01};
    std::fwrite(header, 1, 3, fp);

    size_t bytes_per_snp = static_cast<size_t>((n_ind + 3) / 4);
    std::vector<uint8_t> snp_buf(bytes_per_snp, 0);
    for (int j = 0; j < n_snp; ++j) {
        std::fill(snp_buf.begin(), snp_buf.end(), 0x00);
        const double* g_col = G_ptr + static_cast<size_t>(j) * n_ind;
        for (int i = 0; i < n_ind; ++i) {
            double v = g_col[i];
            uint8_t code = 0x01;
            if (!ISNAN(v)) {
                int iv = static_cast<int>(std::llround(v));
                if (iv == 2) code = 0x00;
                else if (iv == 1) code = 0x02;
                else code = 0x03;
            }
            snp_buf[i >> 2] |= static_cast<uint8_t>(code << ((i & 3) << 1));
        }
        std::fwrite(snp_buf.data(), 1, bytes_per_snp, fp);
    }
    std::fclose(fp);
    return Rf_ScalarLogical(TRUE);
}
