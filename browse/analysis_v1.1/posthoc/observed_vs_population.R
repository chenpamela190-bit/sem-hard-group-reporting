# POST HOC, NOT PRESPECIFIED (written 14 November 2026, after the validation results were seen).
# Compares the observed contrast discrepancy in each validation dataset with the population
# discrepancy from the stored design truth. Reads the validation records; changes nothing.
# Run from the analysis_v1.1 folder: Rscript posthoc/observed_vs_population.R
proto <- file.path("..", "Protocol_2026-10-23")
d <- do.call(rbind, lapply(list.files(file.path("validation_out", "records"), full.names = TRUE), readRDS))
tr <- c(jsonlite::fromJSON(file.path(proto, "LPA_design_truth.json"), simplifyVector = FALSE),
        jsonlite::fromJSON(file.path(proto, "LCA_design_truth.json"), simplifyVector = FALSE))
out <- do.call(rbind, lapply(tr, function(t) { x <- d[d$id == t$id & d$fit_ok, ]; T <- as.numeric(unlist(t$target_S)); ok <- is.finite(x$t_con)
  data.frame(id = t$id, datasets = sum(ok),
             population_prevalence = T[1], population_profile = T[2], population_contrast = T[3],
             mean_observed_prevalence = mean(x$t_prev, na.rm = TRUE), mean_observed_profile = mean(x$t_prof, na.rm = TRUE),
             mean_observed_contrast = mean(x$t_con, na.rm = TRUE), sd_observed_contrast = stats::sd(x$t_con, na.rm = TRUE),
             share_abs_observed_below_abs_population = mean(abs(x$t_con[ok]) < abs(T[3])),
             mean_error_direct_contrast = mean(x$cW - x$c0, na.rm = TRUE), mean_error_hard_contrast = mean(x$cH - x$c0, na.rm = TRUE)) }))
utils::write.csv(out, file.path("posthoc", "observed_vs_population.csv"), row.names = FALSE)
print(out, digits = 3)
