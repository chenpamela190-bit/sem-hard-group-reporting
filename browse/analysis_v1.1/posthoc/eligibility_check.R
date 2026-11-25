# ADDED AFTER REVIEW (17 November 2026). NOT PRESPECIFIED.
# Descriptive check of (a) the validation datasets in which hard-group summaries were ineligible
# under the minimum-size rule (hadi_policies in R/hadi_core.R: at least 5 modal observations and a
# posterior weight sum of at least 20 in classes 1 and K, and finite primary discrepancies), and
# (b) the agreement between the posterior-weighted summaries used for direct reporting (policy P6)
# and the fitted component means or response probabilities (record field fixed_point_diff).
# Reads the stored validation records; changes no frozen file. Run from analysis_v1.1/:
#   Rscript posthoc/eligibility_check.R   (writes posthoc/eligibility_check.csv)

fs <- list.files("validation_out/records", pattern = "\\.rds$", full.names = TRUE)
d <- do.call(rbind, lapply(fs, function(f) {
  x <- readRDS(f)
  x[, c("id", "family", "role", "hard_available", "t_prev", "t_prof", "t_con",
        "n_modal_1", "n_modal_K", "wsum_1", "wsum_K", "fixed_point_diff")]
}))
rows <- lapply(split(d, d$id), function(g) {
  ine <- g[!g$hard_available, , drop = FALSE]
  small_modal <- ine$n_modal_1 < 5 | ine$n_modal_K < 5
  small_wsum  <- ine$wsum_1 < 20 | ine$wsum_K < 20
  fin <- is.finite(ine$t_prev) & is.finite(ine$t_prof) & is.finite(ine$t_con)
  data.frame(id = g$id[1], family = g$family[1], role = g$role[1],
             n_datasets = nrow(g), n_ineligible = nrow(ine),
             n_fewer_than_5_modal = sum(small_modal),
             n_5_or_more_modal_but_weight_below_20 = sum(!small_modal & small_wsum),
             n_ineligible_with_nonfinite_discrepancy = sum(!fin),
             max_abs_diff_weighted_vs_fitted = max(g$fixed_point_diff, na.rm = TRUE))
})
out <- do.call(rbind, rows)
write.csv(out, "posthoc/eligibility_check.csv", row.names = FALSE)
bm <- out[out$role == "correct_specification_benchmark", ]
cat("Benchmark datasets:", sum(bm$n_datasets), " ineligible:", sum(bm$n_ineligible),
    " (fewer than 5 modal:", sum(bm$n_fewer_than_5_modal),
    "; 5+ modal but weight < 20:", sum(bm$n_5_or_more_modal_but_weight_below_20),
    "; non-finite discrepancy:", sum(bm$n_ineligible_with_nonfinite_discrepancy), ")\n", sep = "")
cat("Max |posterior-weighted - fitted| in benchmark datasets: LPA ",
    signif(max(bm$max_abs_diff_weighted_vs_fitted[bm$family == "LPA"]), 3), ", LCA ",
    signif(max(bm$max_abs_diff_weighted_vs_fitted[bm$family == "LCA"]), 3), "\n", sep = "")
print(out[, c("id", "n_ineligible", "n_fewer_than_5_modal", "n_5_or_more_modal_but_weight_below_20",
              "n_ineligible_with_nonfinite_discrepancy", "max_abs_diff_weighted_vs_fitted")], row.names = FALSE)
