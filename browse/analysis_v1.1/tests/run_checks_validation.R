# Checks for the validation and summary code. Run from the analysis_v1.1 folder (Rscript or Source).
# Uses check seeds and check replications only; it never generates a validation dataset.
for (f in c("hadi_core", "hadi_generate", "hadi_fit", "hadi_pilot", "hadi_validate", "hadi_summarize")) source(file.path("R", paste0(f, ".R")))
proto <- file.path("..", "Protocol_2026-10-23")
spec <- hadi_read_spec(file.path(proto, "analysis_specification.json")); ctrl <- hadi_ctrl(spec)
fails <- 0
check <- function(ok, label) { cat(if (isTRUE(ok)) "PASS " else "FAIL ", label, "\n"); if (!isTRUE(ok)) fails <<- fails + 1 }
sc <- function(id) hadi_scenario_complete(hadi_scenario(spec, id))

## truth used for scoring equals the stored design truth
lt <- jsonlite::fromJSON(file.path(proto, "LPA_design_truth.json"), simplifyVector = FALSE)
check(all(vapply(lt, function(t) { tr <- hadi_truth(sc(t$id)); abs(tr$c0 - t$true_oriented_contrast) < 1e-12 && max(abs(tr$sd0 - unlist(t$population_SD))) < 1e-12 }, TRUE)),
      "LPA true contrasts and population SDs equal stored design truth")
## replications
check(identical(hadi_validation_replications(), 2:501), "validation replications are 2..501")
check(all(vapply(spec$scenario_design, function(s) s$seed_data_base + 20000 * 501 < s$seed_data_base + 20000000, TRUE)), "seed blocks stay disjoint")
## stress and control generators (large check samples)
for (id in c("C09", "C10")) { s <- sc(id); s$N <- 300000; d <- hadi_generate_any(s, 777); tr <- hadi_truth(s); G <- hadi_lca_indicators(d$X, s$categories)
  emp <- t(vapply(seq_len(s$K), function(k) colMeans(G[d$z == k, ]), numeric(ncol(G))))
  check(max(abs(emp - tr$theta0)) < .012, paste(id, "class marginals match the stored actual component marginals"))
  check(stats::cor(d$X[d$z == 2, 1], d$X[d$z == 2, 2]) > .05 && abs(stats::cor(d$X[d$z == 2, 1], d$X[d$z == 2, 3])) < .02, paste(id, "paired items are dependent within class; unpaired are not")) }
s <- sc("G09"); s$N <- 300000; d <- hadi_generate_any(s, 778); tr <- hadi_truth(s)
check(max(abs(apply(d$X, 2, stats::sd) - tr$sd0)) < .01 && abs(stats::cor(d$X[d$z == 1, 1], d$X[d$z == 1, 2]) - .3) < .02 && mean(scale(d$X[d$z == 1, 1])^4) > 4, "G09 keeps the base covariance and has heavy tails")
s <- sc("G11"); s$N <- 200000; d <- hadi_generate_any(s, 779); lam <- unlist(s$loadings)
check(max(abs(stats::cor(d$X)[1, -1] - lam[1] * lam[-1])) < .01 && max(abs(apply(d$X, 2, stats::var) - 1)) < .02, "G11 follows the one-factor model")
for (id in c("C11", "C12")) { s <- sc(id); s$N <- 100000; d <- hadi_generate_any(s, 780)
  check(all(d$X >= 0 & d$X <= s$categories - 1) && stats::cor(d$X[, 1], d$X[, s$J]) > .05, paste(id, "continuous-trait control gives correlated categorical items")) }
## a full record on a check replication; identities inside the record
r <- hadi_validation_record(spec, ctrl, hadi_scenario(spec, "G07"), 601, 10)
check(r$fit_ok && abs((r$cH - r$cW) - r$t_con) < 1e-10 && r$fixed_point_diff < 1e-3 && r$accuracy > .9, "record: contrast change equals cH - cW; EM fixed point; accuracy recorded")
r2 <- hadi_validation_record(spec, ctrl, hadi_scenario(spec, "C12"), 601, 10)
check(r2$fit_ok && is.na(r2$c0) && is.finite(r2$t_con), "control record: audit computed, no truth score")
## scoring rules on a hand-made case
raw <- data.frame(id = "X", rep = 1, family = c("LPA", "LCA"), role = "correct_specification_benchmark", fit_ok = TRUE, hard_available = 1,
  t_prev = .01, t_prof = c(.05, .01), t_con = c(.20, .01), permit_P1 = 1, permit_P2 = 1, permit_P3 = 1, permit_P4 = c(0, 1), permit_P3_plus = c(0, 1),
  cW = c(1.00, .30), cH = c(1.20, .31), c0 = c(1.00, .34), prevW_mae = 0, prevH_mae = 0, profW_rmse = 0, profH_rmse = 0)
s1 <- hadi_score(raw, spec)
check(isTRUE(all.equal(s1$sq_P3, c(.04, .0009))) && isTRUE(all.equal(s1$sq_P4, c(0, .0009))) && all(s1$wrong_P3 == c(.5, .5)) && all(s1$wrong_P4 == c(0, .5)) && all(s1$sq_P6 == (raw$cW - raw$c0)^2),
      "scoring: reported contrast, squared error and near-truth interpretation loss")
check(all(hadi_score(raw, spec, 2)$permit_P4 == c(TRUE, TRUE)) && all(hadi_score(raw, spec, .5)$permit_P4 == c(FALSE, TRUE)), "tolerance multiplier changes P4 permission as expected")
cat(if (fails == 0) "\nALL VALIDATION-CODE CHECKS PASSED\n" else sprintf("\n%d CHECK(S) FAILED\n", fails))
if (!interactive() && !nzchar(Sys.getenv("HADI_NO_QUIT"))) quit(status = if (fails == 0) 0 else 1)
