# Step 5: empirical illustrations, as fixed in illustrations/illustration_plan.md.
# In RStudio: open this file, Session > Set Working Directory > To Source File Location, then click "Source".
if (!file.exists(file.path("R", "hadi_fit.R"))) stop("Wrong working directory. Choose Session > Set Working Directory > To Source File Location, then Source again.")
for (f in c("hadi_core", "hadi_generate", "hadi_fit")) source(file.path("R", paste0(f, ".R")))
spec <- hadi_read_spec(file.path("..", "Protocol_2026-10-23", "analysis_specification.json")); ctrl <- hadi_ctrl(spec)
test <- nzchar(Sys.getenv("HADI_ILL_TEST"))              # developer test: synthetic stand-in data, never the real datasets
out  <- Sys.getenv("HADI_ILL_OUT", file.path("illustrations", "out")); dir.create(out, recursive = TRUE, showWarnings = FALSE)
plan_hash <- unname(tools::sha256sum(file.path("illustrations", "illustration_plan.md")))
if (!identical(plan_hash, strsplit(readLines(file.path("illustrations", "plan_sha256.txt"))[1], " ")[[1]][1])) stop("The illustration plan was changed after it was fixed. Tell Claude.")
FIT_SEED <- 20261115; SIM_SEED <- 20261116

## ---- data ----
if (test) {
  set.seed(1); z <- sample(3, 118, TRUE, c(.45, .2, .35)); pr <- rbind(rep(.05, 7), c(.9, .2, .1, .1, .6, .1, .7), rep(.95, 7))
  Xc <- matrix(as.integer(runif(118 * 7) < pr[z, ]), 118, 7, dimnames = list(NULL, LETTERS[1:7]))
  z <- sample(3, 5375, TRUE, c(.3, .5, .2)); mu <- rbind(c(1.8, 1.6, 1.7), c(2.8, 2.5, 2.2), c(3.9, 3.4, 2.9))
  Xp <- mu[z, ] + matrix(rnorm(5375 * 3), 5375, 3) %*% diag(c(.6, .5, .5)); colnames(Xp) <- c("broad_interest", "enjoyment", "self_efficacy")
} else {
  e <- new.env(); utils::data("carcinoma", package = "poLCA", envir = e)
  Xc <- as.matrix(e$carcinoma[, LETTERS[1:7]]) - 1L; storage.mode(Xc) <- "integer"
  stopifnot(nrow(Xc) == 118, !anyNA(Xc), all(Xc %in% 0:1))
  load(file.path("illustrations", "data", "pisaUSA15.rda"), envir = e)
  v <- c("broad_interest", "enjoyment", "self_efficacy"); Xp <- as.matrix(as.data.frame(e$pisaUSA15)[, v]); Xp <- Xp[stats::complete.cases(Xp), , drop = FALSE]
  stopifnot(nrow(Xp) == 5375)
}

## ---- helpers ----
fit_model <- function(X, scen) { ft <- hadi_fit_all(X, scen, FIT_SEED, 10, ctrl); s <- hadi_select(ft, 10, ctrl); if (!s$ok) stop("no admissible fit"); s }
targets_from <- function(piH, piW, H, W, K, scale) c(prevalence = piH[1] - piW[1], profile = (H[1] - W[1]) / scale, contrast = ((H[K] - H[1]) - (W[K] - W[1])) / scale)

audit <- function(X, scen, name, sel, extra = list()) {
  lpa <- scen$family == "LPA"; K <- scen$K; J <- ncol(X); col <- hadi_target_column(scen); tol <- hadi_fixed_tolerances(spec, scen$family)
  p <- hadi_permute(sel$p, order(if (lpa) sel$p$mu[, 1] else sel$p$rho[, 1, scen$categories]))   # lowest first on the first indicator
  post <- hadi_loglik_post(X, p)$post; G <- if (lpa) X else hadi_lca_indicators(X, scen$categories)
  sm <- hadi_summaries(G, post); sds <- if (lpa) apply(X, 2, stats::sd) else NULL; scale <- if (lpa) sds[1] else 1
  tg <- hadi_primary_targets(sm, col, 1, scale); pol <- hadi_policies(sm, post, tg, tol)
  ## model-implied discrepancies: the fitted model treated as the population
  if (lpa) {
    set.seed(SIM_SEED, kind = "Mersenne-Twister", normal.kind = "Inversion", sample.kind = "Rejection"); R <- chol(p$Sigma)
    b <- t(vapply(1:20, function(i) { n <- 100000L; z <- sample.int(K, n, TRUE, p$pi); Y <- p$mu[z, , drop = FALSE] + matrix(rnorm(n * J), n, J) %*% R
      s2 <- hadi_summaries(Y[, 1, drop = FALSE], hadi_loglik_post(Y, p)$post); hadi_primary_targets(s2, 1, 1, stats::sd(Y[, 1])) }, numeric(3)))
    mi <- colMeans(b); mi_se <- apply(b, 2, stats::sd) / sqrt(nrow(b))
  } else {
    C <- scen$categories; U <- as.matrix(expand.grid(rep(list(0:(C - 1L)), J))); storage.mode(U) <- "integer"
    joint <- vapply(seq_len(K), function(k) { v <- rep(p$pi[k], nrow(U)); for (j in seq_len(J)) v <- v * p$rho[k, j, U[, j] + 1L]; v }, numeric(nrow(U)))
    mass <- rowSums(joint); pp <- joint / mass; h <- hadi_assign(pp); g <- as.numeric(U[, 1] == C - 1L)
    q <- vapply(seq_len(K), function(k) sum(mass[h == k]), 0)
    H <- vapply(seq_len(K), function(k) if (q[k] > 0) sum(mass[h == k] * g[h == k]) / q[k] else NA_real_, 0)
    W <- vapply(seq_len(K), function(k) sum(joint[, k] * g) / sum(joint[, k]), 0)
    mi <- targets_from(q, p$pi, H, W, K, 1); mi_se <- rep(0, 3); stopifnot(abs(sum(mass) - 1) < 1e-10)
  }
  ## tables
  classes <- data.frame(class = seq_len(K), n_modal = sm$n_modal, prevalence_hard = sm$piH, prevalence_weighted = sm$piW,
                        difference = sm$piH - sm$piW, avepp = pol$avepp)
  cols <- if (lpa) seq_len(J) else (seq_len(J) - 1L) * scen$categories + scen$categories       # LCA: highest category of each item
  profiles <- do.call(rbind, lapply(seq_len(K), function(k) data.frame(class = k, indicator = colnames(X), hard = sm$thetaH[k, cols], weighted = sm$thetaW[k, cols],
                        difference = sm$thetaH[k, cols] - sm$thetaW[k, cols], difference_sd_units = if (lpa) (sm$thetaH[k, cols] - sm$thetaW[k, cols]) / sds else NA_real_)))
  tv <- c(tol[1], tol[2], tol[3])
  targets <- data.frame(target = c("prevalence, class 1", "profile, class 1, indicator 1", "contrast, class K minus class 1, indicator 1"),
                        observed = unname(tg), model_implied = unname(mi), model_implied_mc_se = mi_se, tolerance = tv,
                        observed_within = abs(unname(tg)) <= tv, model_implied_within = abs(unname(mi)) <= tv)
  utils::write.csv(classes, file.path(out, paste0(name, "_classes.csv")), row.names = FALSE)
  utils::write.csv(profiles, file.path(out, paste0(name, "_profiles.csv")), row.names = FALSE)
  utils::write.csv(targets, file.path(out, paste0(name, "_targets.csv")), row.names = FALSE)
  Q <- hadi_Q(post, sm$h)
  summ <- c(list(dataset = name, N = nrow(X), J = J, K = K, model = if (lpa) scen$fitted_model else "unrestricted local-independence LCA",
                 loglik = sel$loglik, admissible_starts = sel$n_admissible, nonconverged_starts = sel$n_nonconverged, best_loglik_reached_twice = sel$replicated,
                 entropy = pol$entropy, avepp = pol$avepp, Q = lapply(seq_len(K), function(r) Q[r, ]), hard_summaries_defined = pol$hard_available,
                 max_prevalence_discrepancy = pol$max_prev_discrepancy, policy_permits_hard = as.list(pol$permit[c("P1", "P2", "P3", "P4", "P3_plus")]),
                 fixed_point_diff = max(abs(sm$thetaW[, cols] - (if (lpa) p$mu else p$rho[, , scen$categories])))), extra)
  writeLines(jsonlite::toJSON(summ, auto_unbox = TRUE, pretty = TRUE, digits = 8, null = "null", na = "null"), file.path(out, paste0(name, "_summary.json")))
  cat(sprintf("\n--- %s: N = %d, K = %d, entropy %.3f, AvePP %s ---\n", name, nrow(X), K, pol$entropy, paste(sprintf("%.3f", pol$avepp), collapse = " ")))
  print(classes, digits = 3, row.names = FALSE); print(targets, digits = 3, row.names = FALSE)
  cat("Policies permit hard-group summaries:", paste(names(pol$permit[c("P1", "P2", "P3", "P4", "P3_plus")]), pol$permit[c("P1", "P2", "P3", "P4", "P3_plus")], collapse = " | "), "\n")
  invisible(summ)
}

## ---- LCA illustration: K chosen by BIC among 2, 3, 4 ----
N <- nrow(Xc); sc <- list(family = "LCA", categories = 2L, J = 7L, target_item_1_based = 1L, target_category_0_based = 1L)
fits <- lapply(2:4, function(K) { s <- sc; s$K <- K; f <- fit_model(Xc, s); f$K <- K; f$bic <- -2 * f$loglik + ((K - 1) + K * 7) * log(N); f })
bic <- setNames(vapply(fits, function(f) f$bic, 0), paste0("K", 2:4)); best <- fits[[which.min(bic)]]; sc$K <- best$K
audit(Xc, sc, "carcinoma", best, list(bic_by_K = as.list(bic), loglik_by_K = as.list(setNames(vapply(fits, function(f) f$loglik, 0), paste0("K", 2:4)))))
cat("BIC by K:", paste(names(bic), round(bic, 2), collapse = " | "), "\n")

## ---- LPA illustration: K = 3, equal variances, zero covariances ----
sp <- list(family = "LPA", K = 3L, J = 3L, fitted_model = "EEI", target_item_1_based = 1L)
audit(Xp, sp, "pisaUSA15", fit_model(Xp, sp))

writeLines(jsonlite::toJSON(list(date = format(Sys.time(), "%Y-%m-%d %H:%M %Z"), plan_sha256 = plan_hash, fit_seed = FIT_SEED, simulation_seed = SIM_SEED,
  R = R.version.string, platform = R.version$platform, packages = lapply(c(mclust = "mclust", poLCA = "poLCA", jsonlite = "jsonlite"), function(p) as.character(utils::packageVersion(p))),
  code_sha256 = as.list(setNames(vapply(c(list.files("R", full.names = TRUE), "05_run_illustrations.R"), function(f) unname(tools::sha256sum(f)), ""), c(list.files("R", full.names = TRUE), "05_run_illustrations.R"))),
  data_sha256 = if (test) NULL else unname(tools::sha256sum(file.path("illustrations", "data", "pisaUSA15.rda"))), test_mode = test), auto_unbox = TRUE, pretty = TRUE, null = "null"),
  file.path(out, "run_record.json"))
cat("\n===== ILLUSTRATIONS DONE =====\nSaved in", out, "\n"); if (test) cat("(TEST MODE: synthetic stand-in data; not the real datasets)\n")
