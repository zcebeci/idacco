#' Manhattan Plot Colored by Stage 5 Scientific Classification (idacco)
#'
#' @param res Object of class \code{"idacco_res"}.
#' @param p_col P-value column to display (\code{"p_re"} default, \code{"p_re_param_boot"}, or \code{"p_global_emp"}).
#' @param main Plot title.
#' @export
plot_idacco_manhattan <- function(
    res,
    p_col = "p_re",
    main = "idacco: 6-Class GEA Scan"
) {
  df <- res$results
  p_vec <- df[[p_col]]
  if (all(is.na(p_vec))) stop("No valid p-values available for plotting.")
  logp <- -log10(pmax(p_vec, 1e-300))
  cmap <- c(
    clade_consistent_GEA               = "#27AE60",
    association_equivalence_unresolved = "#2980B9",
    heterogeneous_GEA                  = "#E67E22",
    single_clade_signal_candidate      = "#8E44AD",
    insufficient_evidence              = "#7F8C8D",
    not_estimable                      = "#BDC3C7"
  )
  op <- graphics::par(no.readonly = TRUE)
  on.exit(graphics::par(op), add = TRUE)
  graphics::par(mar = c(4.5, 4.5, 3.0, 11.5))
  graphics::plot(seq_len(nrow(df)), logp, col = cmap[df$classification], pch = 19, cex = 0.85,
                 cex.main = 0.95, cex.lab = 0.9,
                 xlab = "Genomic Position (SNP Index)", ylab = expression(-log[10](p)), main = main)
  graphics::grid(col = "gray88")
  usr <- graphics::par("usr")
  x_leg <- usr[2L] + 0.03 * (usr[2L] - usr[1L])
  graphics::legend(x = x_leg, y = usr[4L], xpd = TRUE,
                   legend = c("Clade-Consistent GEA", "Assoc. (Equiv. Unresolved)",
                              "Heterogeneous GEA", "Single-Clade Signal",
                              "Insufficient Evidence", "Not Estimable"),
                   col = c("#27AE60", "#2980B9", "#E67E22", "#8E44AD", "#7F8C8D", "#BDC3C7"),
                   pch = 19, bty = "n", cex = 0.78)
}

#' Stage 3 Diagnostic Barplot: Clade-Conditional Environmental Identifiability
#' @param res Object of class \code{"idacco_res"}.
#' @export
plot_identifiability_diag <- function(res) {
  id <- res$identifiability
  ov_cols <- grep("^(Overlap_|CF_ResVarRatio_)", colnames(id), value = TRUE)
  mat <- t(as.matrix(id[, ov_cols, drop = FALSE]))
  colnames(mat) <- paste0(id$Clade, "\n(", id$Status, ")")
  ymax <- max(1.05, max(mat, na.rm = TRUE) * 1.1)
  graphics::barplot(mat, beside = TRUE, ylim = c(0, ymax), col = "#2C5F8A",
                    cex.main = 0.95, cex.lab = 0.9, cex.names = 0.8,
                    ylab = "Residual Variance Ratio (Overlap / CF-Ratio)",
                    main = "Stage 3: Environmental Identifiability")
  graphics::abline(h = 0.05, col = "#C0392B", lty = 2, lwd = 1.5)
  graphics::abline(h = 1.00, col = "#7F8C8D", lty = 3, lwd = 1.2)
}

#' Stage 5 Diagnostic Plot: Simultaneous Max-Norm Bootstrap Equivalence Bound
#' @param res Object of class \code{"idacco_res"}.
#' @export
plot_equivalence_ucb <- function(res) {
  df <- res$results
  logp <- -log10(pmax(df$p_re, 1e-300))
  pt_cols <- ifelse(df$classification == "clade_consistent_GEA", "#27AE60",
                    ifelse(df$classification == "association_equivalence_unresolved", "#2980B9",
                           ifelse(df$classification == "heterogeneous_GEA", "#E67E22", "#7F8C8D")))
  graphics::plot(df$ucb_delta, logp, col = pt_cols, pch = 19, cex = 0.85,
                 cex.main = 0.95, cex.lab = 0.9,
                 xlab = expression(paste("Max-Norm UCB ", UCB[1 - alpha](Delta[j]))),
                 ylab = expression(-log[10](p[RE])),
                 main = sprintf("Stage 5: Equivalence Bound (delta = %.2f)", res$delta_equiv))
  graphics::grid(col = "gray88")
  graphics::abline(v = res$delta_equiv, col = "#27AE60", lty = 2, lwd = 1.8)
}

#' Stage 6A Diagnostic Plot: Demographic Nuisance-Model Sensitivity (R_j)
#' @param sens_res Output from \code{\link{idacco_sensitivity}}.
#' @export
plot_demographic_sensitivity <- function(sens_res) {
  df <- sens_res$sensitivity
  logp <- -log10(pmax(df$Min_p_RE, 1e-300))
  pt_cols <- ifelse(df$Robust_Flag, "#1B365D", "#C0392B")
  graphics::plot(df$R_sensitivity, logp, col = pt_cols, pch = 19, cex = 0.85,
                 cex.main = 0.95, cex.lab = 0.9,
                 xlab = expression(paste("Demographic Sensitivity (", R[j], ")")),
                 ylab = expression(-log[10](min(p[RE]))),
                 main = "Stage 6A: Demographic Model Sensitivity")
  graphics::grid(col = "gray88")
  graphics::legend("topright", legend = c("Robust", "Model-Sensitive"),
                   col = c("#1B365D", "#C0392B"), pch = 19, bty = "n", cex = 0.8)
}

#' Stage 6B Reliability Diagram for Artificial-Selection Score Calibration
#' @param cal_obj Output from \code{\link{calibrate_art_score}}.
#' @export
plot_calibration_reliability <- function(cal_obj) {
  tbl <- cal_obj$reliability_table
  graphics::plot(tbl$Mean_Pred, tbl$Obs_Rate, xlim = c(0, 1), ylim = c(0, 1),
                 pch = 19, col = "#1B365D", cex = 1.2, cex.main = 0.95, cex.lab = 0.9,
                 xlab = "Mean Predicted Score (art_score)", ylab = "Observed Sweep Rate",
                 main = sprintf("Calibration (Brier=%.3f, AUROC=%.3f)",
                                cal_obj$brier_score, cal_obj$auroc))
  graphics::grid(col = "gray88")
  graphics::abline(0, 1, lty = 2, col = "#C0392B", lwd = 1.5)
  graphics::lines(tbl$Mean_Pred, tbl$Obs_Rate, col = "#1B365D", lwd = 2)
}
