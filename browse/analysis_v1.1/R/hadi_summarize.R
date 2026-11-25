# Summaries of the validation records (protocol v1.2). Written and frozen before any validation data exist.
POLICIES <- c("P0", "P1", "P2", "P3", "P4", "P3_plus", "P6")
.q1 <- function(v, pr) sort(v)[min(max(ceiling(length(v) * pr - 1e-9), 1), length(v))]
.ci <- function(v, level) { a <- (1 - level) / 2; c(lo = .q1(v, a), hi = .q1(v, 1 - a)) }

hadi_load_records <- function(out) {
  fs <- sort(list.files(file.path(out, "records"), pattern = "\\.rds$", full.names = TRUE))
  do.call(rbind, lapply(fs, readRDS))
}

# Adds, for every policy, what it reports and how that report scores against generating truth.
hadi_score <- function(df, spec, tol_mult = 1) {
  lpa <- df$family == "LPA"; delta <- ifelse(lpa, .05, .025)
  fm <- spec$reporting_outcomes$secondary_fixed_margins; fixed <- ifelse(lpa, fm$LPA, fm$LCA)
  ft <- spec$targets$fixed_tolerances
  t1 <- ft$prevalence * tol_mult; t2 <- ifelse(lpa, ft$LPA_profile, ft$LCA_profile) * tol_mult; t3 <- ifelse(lpa, ft$LPA_contrast, ft$LCA_contrast) * tol_mult
  ok <- df$fit_ok; avail <- ok & df$hard_available %in% 1
  w2 <- abs(df$t_prof) <= t2; w3 <- abs(df$t_con) <= t3; w1 <- abs(df$t_prev) <= t1
  permit <- list(P0 = avail, P1 = df$permit_P1 %in% 1, P2 = df$permit_P2 %in% 1, P3 = df$permit_P3 %in% 1,
                 P4 = avail & w1 %in% TRUE & w2 %in% TRUE & w3 %in% TRUE,
                 P3_plus = df$permit_P3 %in% 1 & w2 %in% TRUE & w3 %in% TRUE, P6 = rep(FALSE, nrow(df)))
  if (tol_mult == 1) stopifnot(all(permit$P4[ok] == (df$permit_P4[ok] %in% 1)), all(permit$P3_plus[ok] == (df$permit_P3_plus[ok] %in% 1)))
  for (p in POLICIES) {
    pm <- permit[[p]]; cR <- ifelse(pm, df$cH, df$cW)
    df[[paste0("permit_", p)]] <- pm
    df[[paste0("sq_", p)]] <- (cR - df$c0)^2
    df[[paste0("wrong_", p)]] <- 0.5 * (cR > df$c0 + delta) + 0.5 * (cR <= df$c0 - delta)
    df[[paste0("wrongfixed_", p)]] <- as.numeric((cR > fixed) != (df$c0 > fixed))
    df[[paste0("prev_", p)]] <- ifelse(pm, df$prevH_mae, df$prevW_mae)
    df[[paste0("prof_", p)]] <- ifelse(pm, df$profH_rmse, df$profW_rmse)
  }
  df
}

# Equal-weight pooled mean over configurations of a per-dataset column (reportable datasets only).
.pooled <- function(parts, col) mean(vapply(parts, function(d) mean(d[[col]]), 0))

hadi_summarize <- function(out, spec, amend, n_expected = 500, reps_expected = hadi_validation_replications(), n_boot = 2000, boot_seed = 20261113) {
  raw <- hadi_load_records(out); ids <- vapply(spec$scenario_design, function(s) s$id, "")
  cnt <- table(factor(raw$id, levels = ids))
  complete <- all(cnt == n_expected) && all(vapply(ids, function(i) setequal(raw$rep[raw$id == i], reps_expected), TRUE)) && !any(duplicated(raw[c("id", "rep")]))
  df <- hadi_score(raw, spec); core <- df$role == "correct_specification_benchmark"
  zones <- setNames(vapply(amend$configuration_zones, function(z) z$zone, ""), vapply(amend$configuration_zones, function(z) z$id, ""))
  D0 <- setNames(vapply(amend$configuration_zones, function(z) z$D0, 0), names(zones))
  se <- function(p, n) sqrt(p * (1 - p) / n)

  # Table 1: configuration overview (all 24)
  t1 <- do.call(rbind, lapply(ids, function(i) { d <- df[df$id == i, ]; r <- d[d$fit_ok, ]
    row <- data.frame(id = i, role = d$role[1], zone = if (i %in% names(zones)) zones[[i]] else NA, D0 = if (i %in% names(D0)) D0[[i]] else NA,
      attempted = nrow(d), no_report = sum(!d$fit_ok), hard_unavailable = sum(d$fit_ok & !(d$hard_available %in% 1)),
      best_ll_not_replicated = sum(r$replicated %in% 0), entropy = mean(r$entropy), accuracy = mean(r$accuracy),
      mean_abs_t_prev = mean(abs(r$t_prev), na.rm = TRUE), mean_abs_t_prof = mean(abs(r$t_prof), na.rm = TRUE), mean_abs_t_con = mean(abs(r$t_con), na.rm = TRUE))
    for (p in POLICIES) row[[paste0("permit_rate_", p)]] <- mean(d[[paste0("permit_", p)]])
    row }))

  # Table 2: every policy in every configuration with true classes
  t2 <- do.call(rbind, lapply(unique(df$id[!is.na(df$c0)]), function(i) { d <- df[df$id == i, ]; r <- d[d$fit_ok, ]
    do.call(rbind, lapply(POLICIES, function(p) { w <- r[[paste0("wrong_", p)]]
      data.frame(id = i, role = d$role[1], policy = p, attempted = nrow(d), reports = nrow(r), permit_rate = mean(d[[paste0("permit_", p)]]),
        wrong_interpretation = mean(w), wrong_se = stats::sd(w) / sqrt(nrow(r)), wrong_unconditional_count = sum(w > 0),
        squared_error = mean(r[[paste0("sq_", p)]]), squared_error_se = stats::sd(r[[paste0("sq_", p)]]) / sqrt(nrow(r)),
        wrong_fixed_margin = mean(r[[paste0("wrongfixed_", p)]]), prevalence_mae = mean(r[[paste0("prev_", p)]], na.rm = TRUE),
        profile_rmse = mean(r[[paste0("prof_", p)]], na.rm = TRUE), profile_unavailable = sum(is.na(r[[paste0("prof_", p)]]))) })) }))

  # Pooled comparisons over the 16 correctly specified configurations
  cids <- ids[ids %in% unique(df$id[core])]
  rep_parts <- lapply(cids, function(i) df[df$id == i & df$fit_ok, ]); all_parts <- lapply(cids, function(i) df[df$id == i, ])
  no_pairs <- any(vapply(rep_parts, nrow, 0) == 0)
  fr_ids <- cids[zones[cids] == "clearly_inadequate"]; er_ids <- cids[zones[cids] == "clearly_adequate"]
  stat <- function(rp, ap) {
    s <- c()
    for (p in POLICIES) { s[paste0("wrong_", p)] <- .pooled(rp, paste0("wrong_", p)); s[paste0("sq_", p)] <- .pooled(rp, paste0("sq_", p))
      s[paste0("permit_", p)] <- .pooled(ap, paste0("permit_", p))
      s[paste0("FR_", p)] <- mean(vapply(ap[cids %in% fr_ids], function(d) mean(d[[paste0("permit_", p)]]), 0))
      s[paste0("ER_", p)] <- mean(vapply(ap[cids %in% er_ids], function(d) mean(d$fit_ok & !d[[paste0("permit_", p)]]), 0)) }
    for (o in c("wrong", "sq")) { s[paste0(o, "_P4_minus_P3")] <- s[[paste0(o, "_P4")]] - s[[paste0(o, "_P3")]]
      s[paste0(o, "_M")] <- s[[paste0(o, "_P4")]] - 0.90 * s[[paste0(o, "_P3")]]
      s[paste0(o, "_P3plus_minus_P3")] <- s[[paste0(o, "_P3_plus")]] - s[[paste0(o, "_P3")]] }
    s["FR_P4_minus_P3"] <- s[["FR_P4"]] - s[["FR_P3"]]; s["ER_P4_minus_P3"] <- s[["ER_P4"]] - s[["ER_P3"]]
    s
  }
  pooled <- NULL; claims <- NULL
  if (!no_pairs) {
    est <- stat(rep_parts, all_parts)
    set.seed(boot_seed, kind = "Mersenne-Twister", normal.kind = "Inversion", sample.kind = "Rejection")
    bs <- t(vapply(seq_len(n_boot), function(b) stat(lapply(rep_parts, function(d) d[sample.int(nrow(d), nrow(d), TRUE), ]),
                                                     lapply(all_parts, function(d) d[sample.int(nrow(d), nrow(d), TRUE), ])), est))
    pooled <- data.frame(quantity = names(est), estimate = unname(est), lo95 = apply(bs, 2, function(v) .ci(v, .95)[["lo"]]), hi95 = apply(bs, 2, function(v) .ci(v, .95)[["hi"]]),
                         lo975 = apply(bs, 2, function(v) .ci(v, .975)[["lo"]]), hi975 = apply(bs, 2, function(v) .ci(v, .975)[["hi"]]), row.names = NULL)
    g <- function(q, c) pooled[pooled$quantity == q, c]
    verdict <- function(o) if (g(paste0(o, "_M"), "hi975") < 0) "improvement claim supported (at least 10% lower loss)"
                           else if (g(paste0(o, "_P4_minus_P3"), "hi975") < 0) "detectable difference smaller than the prespecified minimum; no improvement claim"
                           else "no improvement claim"
    claims <- list(wrong_interpretation = verdict("wrong"), squared_error = verdict("sq"))
    claims$joint <- if (all(grepl("^improvement", unlist(claims)))) "joint improvement supported" else "joint improvement not supported"
  }

  # Table: false reassurance and erroneous refusal by configuration (amendment 2)
  t5 <- do.call(rbind, lapply(cids, function(i) { d <- df[df$id == i, ]
    do.call(rbind, lapply(POLICIES, function(p) { pr <- mean(d[[paste0("permit_", p)]]); rf <- mean(d$fit_ok & !d[[paste0("permit_", p)]])
      data.frame(id = i, zone = zones[[i]], D0 = D0[[i]], policy = p, attempted = nrow(d), permits_hard = pr, permits_se = se(pr, nrow(d)),
                 falls_back = rf, no_report = mean(!d$fit_ok),
                 false_reassurance = if (zones[[i]] == "clearly_inadequate") pr else NA, erroneous_refusal = if (zones[[i]] == "clearly_adequate") rf else NA) })) }))

  # Tolerance sensitivity for P4 and P3_plus (descriptive)
  t6 <- do.call(rbind, lapply(c(0.5, 1, 2), function(m) { s <- hadi_score(raw, spec, m); pr <- lapply(cids, function(i) s[s$id == i & s$fit_ok, ]); pa <- lapply(cids, function(i) s[s$id == i, ])
    do.call(rbind, lapply(c("P3", "P4", "P3_plus"), function(p) data.frame(tolerance_multiplier = m, policy = p, permit_rate = .pooled(pa, paste0("permit_", p)),
      wrong_interpretation = if (no_pairs) NA else .pooled(pr, paste0("wrong_", p)), squared_error = if (no_pairs) NA else .pooled(pr, paste0("sq_", p))))) }))

  res <- file.path(out, "results"); dir.create(res, showWarnings = FALSE)
  utils::write.csv(t1, file.path(res, "table_configuration_overview.csv"), row.names = FALSE)
  utils::write.csv(t2, file.path(res, "table_policy_by_configuration.csv"), row.names = FALSE)
  if (!is.null(pooled)) utils::write.csv(pooled, file.path(res, "table_pooled_core.csv"), row.names = FALSE)
  utils::write.csv(t5, file.path(res, "table_false_reassurance.csv"), row.names = FALSE)
  utils::write.csv(t6, file.path(res, "table_tolerance_sensitivity.csv"), row.names = FALSE)
  summ <- list(date = format(Sys.time(), "%Y-%m-%d %H:%M %Z"), protocol = "v1.2", complete = complete, records = nrow(raw), records_expected = n_expected * length(ids),
               no_report_total = sum(!raw$fit_ok), inferential_extension = "not run; withheld by pilot rule", co_primary_claims = claims,
               pooled_unavailable_reason = if (no_pairs) "a configuration has no reportable datasets" else NULL,
               bootstrap = list(resamples = n_boot, seed = boot_seed, stratified_by = "configuration"), cpu_hours = sum(raw$task_cpu) / 3600)
  writeLines(jsonlite::toJSON(summ, auto_unbox = TRUE, pretty = TRUE, null = "null", digits = 8), file.path(res, "validation_summary.json"))
  list(summary = summ, overview = t1, by_policy = t2, pooled = pooled, false_reassurance = t5, sensitivity = t6)
}
