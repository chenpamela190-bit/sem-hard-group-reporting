# Checks for the core module. Run from the analysis_v1.1 folder:
#   Rscript tests/run_checks.R
# Needs only base R and jsonlite. Fits no models and creates no validation data.
proto <- file.path("..", "Protocol_2026-10-23")
stopifnot(file.exists(file.path(proto, "analysis_specification.json")))
source(file.path("R", "hadi_core.R")); source(file.path("R", "hadi_generate.R"))
spec <- hadi_read_spec(file.path(proto, "analysis_specification.json"))
truth <- c(jsonlite::fromJSON(file.path(proto, "LPA_design_truth.json"), simplifyVector = FALSE),
           jsonlite::fromJSON(file.path(proto, "LCA_design_truth.json"), simplifyVector = FALSE))
names(truth) <- vapply(truth, function(t) t$id, "")
amend <- jsonlite::fromJSON(file.path(proto, "protocol_amendment_v1.1.json"), simplifyVector = FALSE)
zones <- setNames(vapply(amend$configuration_zones, function(z) z$zone, ""),
                  vapply(amend$configuration_zones, function(z) z$id, ""))
fails <- 0
check <- function(ok, label) { cat(if (isTRUE(ok)) "PASS " else "FAIL ", label, "\n"); if (!isTRUE(ok)) fails <<- fails + 1 }

## 1. Algebraic identities and bounds on small samples
for (id in c("G06", "C04")) {
  scen <- hadi_scenario(spec, id); p <- hadi_params(scen)
  d <- hadi_generate(scen, seed = 5001); post <- hadi_true_posterior(d$X, p)
  G <- if (p$family == "LPA") d$X else hadi_lca_indicators(d$X, p$C)
  sm <- hadi_summaries(G, post); Q <- hadi_Q(post, sm$h)
  check(max(abs(rowSums(post) - 1)) < 1e-10, paste(id, "posterior rows sum to one"))
  ok <- sm$n_modal > 0
  piW_from_Q <- colSums(Q[ok, , drop = FALSE] * sm$piH[ok])
  check(max(abs(piW_from_Q - sm$piW)) < 1e-10, paste(id, "prevalence identity piW = sum q_r Q_rk"))
  U <- mean(1 - apply(post, 1, max))
  check(all(abs(sm$piH - sm$piW) <= U + 1e-12), paste(id, "|delta prevalence| <= U"))
  bound_ok <- TRUE
  for (k in which(ok)) {
    V <- 0.5 * sum(abs((sm$h == k) / sm$n_modal[k] - post[, k] / sm$w_sum[k]))
    rng <- apply(G, 2, max) - apply(G, 2, min)
    if (any(abs(sm$thetaH[k, ] - sm$thetaW[k, ]) > rng * V + 1e-10)) bound_ok <- FALSE
    if (p$family == "LCA") for (j in seq_len(p$J)) {
      cols <- (j - 1) * p$C + seq_len(p$C)
      if (0.5 * sum(abs(sm$thetaH[k, cols] - sm$thetaW[k, cols])) > V + 1e-10) bound_ok <- FALSE
    }
  }
  check(bound_ok, paste(id, "profile and total-variation bounds"))
}

## 2. Large-sample reproduction of the stored design truth (true posteriors)
N <- 500000
for (s in spec$scenario_design) {
  if (!identical(s$role, "correct_specification_benchmark")) next
  p <- hadi_params(s); d <- hadi_generate(s, seed = 9000 + s$scenario_index, N = N)
  post <- hadi_true_posterior(d$X, p)
  g <- if (p$family == "LPA") d$X[, s$target_item_1_based] else as.numeric(d$X[, s$target_item_1_based] == s$target_category_0_based)
  scale <- if (p$family == "LPA") sd(g) else 1
  sm <- hadi_summaries(matrix(g, ncol = 1), post)
  Tg <- hadi_primary_targets(sm, 1, s$contrast_orientation, scale)
  ref <- as.numeric(unlist(truth[[s$id]]$target_S))
  se_k <- function(k) sd(g[sm$h == k]) / sqrt(sm$n_modal[k]) / scale
  se <- c(sqrt(.25 / N), se_k(1), sqrt(se_k(1)^2 + se_k(p$K)^2))
  check(all(abs(Tg - ref) <= 5 * se + 1e-3),
        sprintf("%s truth reproduced (max diff %.4f)", s$id, max(abs(Tg - ref))))
  tol <- hadi_fixed_tolerances(spec, s$family); D0 <- max(abs(ref) / tol)
  z <- if (D0 >= 1.25) "clearly_inadequate" else if (D0 <= 0.80) "clearly_adequate" else "boundary"
  check(identical(z, zones[[s$id]]), sprintf("%s zone = %s (D0 %.3f)", s$id, z, D0))
}

## 3. Policies behave sensibly at the two extremes (true posteriors, design N)
for (id in c("G07", "G01")) {
  s <- hadi_scenario(spec, id); p <- hadi_params(s); d <- hadi_generate(s, seed = 7001)
  post <- hadi_true_posterior(d$X, p); sm <- hadi_summaries(d$X, post)
  Tg <- hadi_primary_targets(sm, hadi_target_column(s), s$contrast_orientation, sd(d$X[, s$target_item_1_based]))
  pol <- hadi_policies(sm, post, Tg, hadi_fixed_tolerances(spec, "LPA"))
  if (id == "G07") check(pol$permit[["P4"]] && pol$permit[["P1"]], "G07 (well separated): P1 and P4 permit")
  if (id == "G01") check(!pol$permit[["P4"]] && !pol$permit[["P1"]], "G01 (heavy overlap): P1 and P4 refuse")
}

cat("\nR", R.version.string, "| jsonlite", as.character(packageVersion("jsonlite")), "\n")
cat(if (fails == 0) "ALL CHECKS PASSED\n" else sprintf("%d CHECK(S) FAILED\n", fails))
if (!interactive() && !nzchar(Sys.getenv("HADI_NO_QUIT"))) quit(status = if (fails == 0) 0 else 1)
