# POST HOC, NOT PRESPECIFIED (written 16 November 2026, after the validation results were seen).
# Checks whether the excess of fitted over true entropy (posthoc/fitted_vs_population_entropy.csv)
# could be explained by local maxima. Splits each benchmark configuration by whether a second start
# reached the best log-likelihood within 1e-4 (record field `replicated`) and compares fitted entropy,
# fitted AvePP of class 1 and the observed contrast discrepancy between the two groups. Changes nothing.
# Run from the analysis_v1.1 folder after posthoc/fitted_vs_population_entropy.R:
#   Rscript posthoc/local_maxima_check.R
d <- do.call(rbind, lapply(list.files(file.path("validation_out", "records"), full.names = TRUE), readRDS))
truth <- utils::read.csv(file.path("posthoc", "fitted_vs_population_entropy.csv"))
# Zones fixed from the generating models (protocol amendment v1.1)
zone <- c(G01 = "clearly_inadequate", G04 = "clearly_inadequate", G05 = "clearly_inadequate",
          G06 = "clearly_inadequate", G08 = "clearly_inadequate", C01 = "clearly_inadequate",
          C04 = "clearly_inadequate", C05 = "clearly_inadequate", C08 = "clearly_inadequate",
          G02 = "boundary", G03 = "boundary", C03 = "boundary",
          G07 = "clearly_adequate", C02 = "clearly_adequate", C06 = "clearly_adequate", C07 = "clearly_adequate")
m <- function(v) if (length(v)) mean(v, na.rm = TRUE) else NA_real_
rows <- list()
for (id in names(zone)) {
  x <- d[d$id == id & d$fit_ok, ]; tr <- truth[truth$id == id, ]
  r <- x[x$replicated %in% TRUE, ]; nr <- x[!(x$replicated %in% TRUE), ]
  rows[[id]] <- data.frame(id = id, zone = zone[[id]], n_fit = nrow(x),
    n_replicated = nrow(r), n_not_replicated = nrow(nr),
    population_entropy = tr$population_entropy,
    fitted_entropy_replicated = m(r$entropy), fitted_entropy_not_replicated = m(nr$entropy),
    share_replicated_entropy_above_population = m(r$entropy > tr$population_entropy),
    population_avepp_class1 = tr$population_avepp_class1,
    fitted_avepp1_replicated = m(r$avepp_1), fitted_avepp1_not_replicated = m(nr$avepp_1),
    abs_t_con_replicated = m(abs(r$t_con)), abs_t_con_not_replicated = m(abs(nr$t_con)))
}
out <- do.call(rbind, rows); rownames(out) <- NULL
utils::write.csv(out, file.path("posthoc", "local_maxima_check.csv"), row.names = FALSE)
print(out, digits = 3, row.names = FALSE)
ci <- d[d$id %in% names(zone)[zone == "clearly_inadequate"] & d$fit_ok, ]
cat("\nClearly inadequate configurations: share of datasets with fitted entropy >= .80 =",
    round(mean(ci$entropy >= .80), 3), "of", nrow(ci), "\n")
cat("Clearly inadequate, replicated fits only: share with fitted entropy above population entropy =",
    round(mean(mapply(function(e, id) e > truth$population_entropy[truth$id == id],
                      ci$entropy[ci$replicated %in% TRUE], ci$id[ci$replicated %in% TRUE])), 3), "\n")
