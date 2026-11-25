# ADDED AFTER REVIEW (16 November 2026), NOT PRESPECIFIED: descriptive summary of existing results.
# Averages the configuration-level results of the 16 benchmark configurations separately for the
# LPA (G) and LCA (C) families with equal weight per configuration (Table S5 of the supplement),
# and counts the configurations in which unconditional hard reporting (P0) had higher squared error
# than direct reporting (P6). Reads validation_out/results/table_policy_by_configuration.csv only;
# changes nothing. Run from the analysis_v1.1 folder: Rscript posthoc/family_summary.R
x <- utils::read.csv(file.path("validation_out", "results", "table_policy_by_configuration.csv"))
x <- x[x$role == "correct_specification_benchmark", ]
x$family <- ifelse(substr(x$id, 1, 1) == "G", "LPA", "LCA")
m <- c("squared_error", "wrong_interpretation", "prevalence_mae", "profile_rmse", "permit_rate")
out <- stats::aggregate(x[, m], by = list(family = x$family, policy = x$policy), FUN = mean)
out <- out[order(out$family, match(out$policy, c("P0", "P1", "P2", "P3", "P4", "P3_plus", "P6"))), ]
utils::write.csv(out, file.path("posthoc", "family_summary.csv"), row.names = FALSE)
print(out, digits = 4, row.names = FALSE)
w <- reshape(x[x$policy %in% c("P0", "P6"), c("id", "family", "policy", "squared_error")],
             idvar = c("id", "family"), timevar = "policy", direction = "wide")
cat("\nConfigurations with higher squared error under P0 than P6:\n")
print(tapply(w$squared_error.P0 > w$squared_error.P6, w$family, sum))
