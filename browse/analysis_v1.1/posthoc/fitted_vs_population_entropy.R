# POST HOC, NOT PRESPECIFIED (written 16 November 2026, after the validation results were seen).
# Compares the normalised entropy and the class-specific AvePP of the fitted model in each validation
# dataset with the same quantities under the generating model (true posteriors). Changes nothing.
# Run from the analysis_v1.1 folder: Rscript posthoc/fitted_vs_population_entropy.R
for (f in c("hadi_core", "hadi_generate")) source(file.path("R", paste0(f, ".R")))
proto <- file.path("..", "Protocol_2026-10-23")
spec <- hadi_read_spec(file.path(proto, "analysis_specification.json"))
d <- do.call(rbind, lapply(list.files(file.path("validation_out", "records"), full.names = TRUE), readRDS))
set.seed(20261116, kind = "Mersenne-Twister", normal.kind = "Inversion", sample.kind = "Rejection")
rows <- list()
for (s in spec$scenario_design) {
  if (!identical(s$role, "correct_specification_benchmark")) next
  p <- hadi_params(s); N <- 1000000L
  X <- hadi_generate(s, 777000 + s$scenario_index, N = N)$X        # check seed, outside the study seed ranges
  post <- hadi_true_posterior(X, p); h <- hadi_assign(post)
  pop_entropy <- hadi_entropy(post); pop_avepp <- hadi_avepp(post, h)
  x <- d[d$id == s$id & d$fit_ok, ]; K <- s$K
  rows[[s$id]] <- data.frame(id = s$id, family = s$family, N = s$N, K = K,
    population_entropy = pop_entropy, mean_fitted_entropy = mean(x$entropy), sd_fitted_entropy = stats::sd(x$entropy),
    share_fitted_entropy_above_population = mean(x$entropy > pop_entropy),
    population_avepp_class1 = pop_avepp[1], mean_fitted_avepp_class1 = mean(x$avepp_1, na.rm = TRUE),
    population_avepp_classK = pop_avepp[K], mean_fitted_avepp_classK = mean(x$avepp_K, na.rm = TRUE),
    share_fitted_avepp1_above_population = mean(x$avepp_1 > pop_avepp[1], na.rm = TRUE),
    share_fitted_aveppK_above_population = mean(x$avepp_K > pop_avepp[K], na.rm = TRUE))
}
out <- do.call(rbind, rows)
utils::write.csv(out, file.path("posthoc", "fitted_vs_population_entropy.csv"), row.names = FALSE)
print(out[, c("id", "population_entropy", "mean_fitted_entropy", "share_fitted_entropy_above_population", "population_avepp_class1", "mean_fitted_avepp_class1", "population_avepp_classK", "mean_fitted_avepp_classK")], digits = 3, row.names = FALSE)
