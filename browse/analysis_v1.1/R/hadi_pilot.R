# Pilot tasks and pilot decisions (protocol v1.2). The pilot fixes computational settings only:
# number of starts, bootstrap size B, and the runtime projection. It computes no error or benefit rates.

.atomic_save <- function(obj, f) { tmp <- paste0(f, ".tmp"); saveRDS(obj, tmp); file.rename(tmp, f) }
.cpu <- function(t0) sum((proc.time() - t0)[1:2])
.e_exp <- function(model) if (grepl("EEE", model)) 2 else 1
.subtype <- function(scen) if (scen$family == "LPA") (if (grepl("EEE", scen$fitted_model)) "EEE" else "EII") else paste0("LCA", scen$categories)
.unit <- function(scen, K = scen$K) {
  if (scen$family == "LPA") scen$N * K * scen$J^.e_exp(scen$fitted_model) else scen$N * K * scen$J * scen$categories
}

pilot_fit_file  <- function(out, id, rep) file.path(out, "fits", sprintf("%s_r%02d.rds", id, rep))
pilot_boot_file <- function(out, id, rep, b1, b2) file.path(out, "boot", sprintf("%s_r%02d_b%04d-%04d.rds", id, rep, b1, b2))

# Stage 1: one pilot dataset, ten starts; the first five are the five-start call.
pilot_fit_task <- function(spec, ctrl, id, rep, out) {
  f <- pilot_fit_file(out, id, rep); if (file.exists(f)) return("skip")
  t0 <- proc.time(); scen <- hadi_scenario(spec, id, pilot = TRUE)
  data_seed <- scen$seed_data_base + 20000 * rep
  X <- hadi_generate(scen, data_seed)$X
  fit <- hadi_fit_all(X, scen, data_seed + 1, 10, ctrl)
  tp <- hadi_params(scen); sdv <- if (scen$family == "LPA") apply(X, 2, stats::sd) else NULL
  sel <- lapply(c("5" = 5L, "10" = 10L), function(n) {
    s <- hadi_select(fit, n, ctrl)
    if (!s$ok) { s$targets <- rep(NA_real_, 3); s$defined <- FALSE; s$min_pair <- NA_real_; return(s) }
    m <- hadi_match(hadi_cost_matrix(s$p, tp, sdv))          # idealised alignment to generating identities
    s$p <- hadi_permute(s$p, m$perm); s$align_ratio <- m$ratio
    ev <- hadi_eval_fit(X, s$p, scen, ctrl)
    s$targets <- unname(ev$targets); s$defined <- ev$defined
    s$min_pair <- hadi_min_pair_distance(s$p, sdv); s
  })
  starts <- do.call(rbind, lapply(seq_along(fit$cands), function(i) { c <- fit$cands[[i]]
    data.frame(start = i, ok = isTRUE(c$ok), converged = isTRUE(c$converged), admissible = isTRUE(c$admissible),
               loglik = if (isTRUE(c$ok)) c$loglik else NA_real_, iterations = if (isTRUE(c$ok)) c$iterations else NA_real_) }))
  .atomic_save(list(id = id, rep = rep, data_seed = data_seed, family = scen$family, subtype = .subtype(scen),
                    N = scen$N, K = scen$K, J = scen$J, unit = .unit(scen), starts = starts, sel = sel,
                    sd_orig = sdv, fit_cpu = fit$cpu, task_cpu = .cpu(t0)), f)
  "done"
}

# Stage 2: bootstrap refits b1..b2 for one designated dataset, ten starts each.
pilot_boot_task <- function(spec, ctrl, id, rep, b1, b2, out) {
  f <- pilot_boot_file(out, id, rep, b1, b2); if (file.exists(f)) return("skip")
  t0 <- proc.time(); rec <- readRDS(pilot_fit_file(out, id, rep)); scen <- hadi_scenario(spec, id, pilot = TRUE)
  X <- hadi_generate(scen, rec$data_seed)$X
  orig <- lapply(rec$sel, function(s) list(p = if (isTRUE(s$ok)) s$p else NULL, min_pair = s$min_pair))
  bs <- b1:b2; T5 <- T10 <- matrix(NA_real_, length(bs), 3); st5 <- st10 <- character(length(bs)); cpu <- numeric(length(bs))
  for (i in seq_along(bs)) {
    r <- hadi_boot_one(X, scen, orig, rec$sd_orig, bs[i], rec$data_seed, 10, ctrl)
    T5[i, ] <- r$res[["5"]]$t; T10[i, ] <- r$res[["10"]]$t
    st5[i] <- r$res[["5"]]$status; st10[i] <- r$res[["10"]]$status; cpu[i] <- r$cpu
  }
  .atomic_save(list(id = id, rep = rep, b = bs, T5 = T5, T10 = T10, st5 = st5, st10 = st10,
                    subtype = rec$subtype, unit = rec$unit, fit_cpu = cpu, task_cpu = .cpu(t0)), f)
  "done"
}

pilot_cpu_used <- function(out) {
  fs <- list.files(out, pattern = "\\.rds$", recursive = TRUE, full.names = TRUE)
  if (!length(fs)) return(0)
  sum(vapply(fs, function(f) readRDS(f)$task_cpu, 0))
}

.q95 <- function(v) sort(v)[max(1, ceiling(.95 * length(v) - 1e-9))]

# Pilot decisions: starts, B, runtime projection. Writes pilot_decisions.json and pilot_report.txt.
pilot_decide <- function(spec, out, B_max = spec$pilot$bootstrap_max_each, reps = spec$pilot$replications_each, boot_reps = 1:5,
                         B_cand = unlist(spec$pilot$bootstrap_candidates_prefix)) {
  ids <- vapply(spec$pilot_design, function(s) s$id, ""); fam <- setNames(vapply(spec$pilot_design, function(s) s$family, ""), ids)
  boot_ids <- c("PG01", "PG03", "PC01", "PC03")
  n_total <- length(ids) * reps; need <- ceiling(.95 * n_total)
  rows <- list(); missing_fits <- 0
  for (id in ids) for (r in seq_len(reps)) {
    f <- pilot_fit_file(out, id, r); if (!file.exists(f)) { missing_fits <- missing_fits + 1; next }
    x <- readRDS(f); tol <- hadi_fixed_tolerances(spec, x$family); s5 <- x$sel[["5"]]; s10 <- x$sel[["10"]]
    gain <- if (isTRUE(s5$ok) && isTRUE(s10$ok)) (s10$loglik - s5$loglik) / x$N else NA_real_
    chg <- abs(s10$targets - s5$targets)
    rows[[length(rows) + 1]] <- data.frame(id = id, rep = r, subtype = x$subtype, unit = x$unit, adm5 = isTRUE(s5$ok), adm10 = isTRUE(s10$ok),
      gain = gain, target_change_ok = isTRUE(all(chg <= .02 * tol)), fit_cpu = x$fit_cpu, task_cpu = x$task_cpu,
      n_nonconv10 = s10$n_nonconverged, replicated10 = isTRUE(s10$replicated))
  }
  fits <- do.call(rbind, rows)
  fits$pass5 <- fits$adm5 & fits$adm10 & !is.na(fits$gain) & fits$gain <= 1e-6 & fits$target_change_ok
  n_pass5 <- sum(fits$pass5); n_adm10 <- sum(fits$adm10)
  starts <- if (missing_fits > 0) NA else if (n_pass5 >= need) 5L else if (n_adm10 >= need) 10L else NA

  # bootstrap records
  brec <- list(); boot_cpu <- list(); boot_over <- c(); complete <- 0
  for (id in boot_ids) for (r in boot_reps) {
    fs <- list.files(file.path(out, "boot"), pattern = sprintf("^%s_r%02d_b.*\\.rds$", id, r), full.names = TRUE)
    if (!length(fs)) next
    xs <- lapply(sort(fs), readRDS); b <- unlist(lapply(xs, function(x) x$b))
    boot_cpu[[length(boot_cpu) + 1]] <- data.frame(subtype = xs[[1]]$subtype, norm = unlist(lapply(xs, function(x) x$fit_cpu)) / xs[[1]]$unit)
    boot_over <- c(boot_over, sum(vapply(xs, function(x) x$task_cpu - sum(x$fit_cpu), 0)) / length(b))
    if (length(b) == B_max && all(sort(b) == seq_len(B_max))) {
      complete <- complete + 1; o <- order(b)
      brec[[paste(id, r)]] <- list(family = fam[[id]], T5 = do.call(rbind, lapply(xs, function(x) x$T5))[o, , drop = FALSE],
                                   T10 = do.call(rbind, lapply(xs, function(x) x$T10))[o, , drop = FALSE],
                                   fail5 = mean(unlist(lapply(xs, function(x) x$st5)) != "ok"), fail10 = mean(unlist(lapply(xs, function(x) x$st10)) != "ok"))
    }
  }
  n_boot_sets <- length(boot_ids) * length(boot_reps); need_b <- ceiling(.9 * n_boot_sets)
  B_choice <- NA; B_table <- NULL
  if (!is.na(starts) && complete == n_boot_sets) {
    cand <- B_cand; ref <- max(cand); stopifnot(ref == B_max)
    res <- lapply(brec, function(x) { Tm <- if (starts == 5) x$T5 else x$T10; tol <- hadi_fixed_tolerances(spec, x$family)
      tv <- c(tol[1], tol[1], tol[2], tol[2], tol[3], tol[3], tol[3], tol[3]); eref <- hadi_endpoints(Tm, ref)
      c(ref_finite = all(is.finite(eref)), vapply(cand[cand < ref], function(B) { e <- hadi_endpoints(Tm, B)
        all(is.finite(eref)) && all(is.finite(e)) && all(abs(e - eref) <= .10 * tv) }, TRUE)) })
    B_table <- do.call(rbind, res); colnames(B_table) <- c("ref_finite", paste0("B", cand[cand < ref]))
    cnt <- colSums(B_table)
    B_choice <- if (cnt[["ref_finite"]] < need_b) NA else { ok <- cand[cand < ref][cnt[-1] >= need_b]; if (length(ok)) min(ok) else ref }
  }

  # runtime projection (ten-start timings, largest 95th percentile per subtype, factor two)
  st <- sort(unique(fits$subtype)); rate <- setNames(numeric(length(st)), st); bc <- if (length(boot_cpu)) do.call(rbind, boot_cpu) else NULL
  for (s in st) rate[s] <- max(.q95(fits$fit_cpu[fits$subtype == s] / fits$unit[fits$subtype == s]),
                               if (!is.null(bc) && any(bc$subtype == s)) .q95(bc$norm[bc$subtype == s]) else -Inf)
  fam_of <- function(s) if (grepl("^LCA", s)) "LCA" else "LPA"
  over_orig <- mean(fits$task_cpu - fits$fit_cpu); over_boot <- if (length(boot_over)) mean(boot_over) else NA_real_
  proj <- function(B) {
    tot <- 0; nb <- 0
    for (s in spec$scenario_design) {
      sub <- .subtype(s); r <- if (sub %in% names(rate)) rate[[sub]] else max(rate[vapply(names(rate), fam_of, "") == s$family])
      calls <- s$replications * (1 + if (isTRUE(s$nested_inference) && B > 0) B else 0)
      if (isTRUE(s$nested_inference)) nb <- nb + s$replications * B
      tot <- tot + r * .unit(s, s$correct_K_for_fit) * calls
    }
    n_orig <- sum(vapply(spec$scenario_design, function(s) s$replications, 0))
    2 * (tot + over_orig * n_orig + (if (B > 0) over_boot * nb else 0)) / 3600
  }
  hours <- c(basic_only = proj(0), B199 = proj(199), B499 = proj(499), B999 = proj(999))
  cap <- spec$validation$cpu_hour_cap
  scope <- if (missing_fits > 0 || complete < n_boot_sets) "PILOT_INCOMPLETE"
           else if (is.na(starts) || is.na(B_choice)) (if (hours[["basic_only"]] <= cap) "BASIC_AUDIT_ONLY_inference_withheld_by_pilot_rule" else "INFEASIBLE")
           else if (hours[[paste0("B", B_choice)]] <= cap) "FULL_with_nested_inference"
           else if (hours[["basic_only"]] <= cap) "BASIC_AUDIT_ONLY_inference_withheld_by_runtime" else "INFEASIBLE"
  code <- list.files("R", full.names = TRUE)
  hash <- function(f) if (exists("sha256sum", asNamespace("tools"))) unname(tools::sha256sum(f)) else unname(tools::md5sum(f))
  dec <- list(date = format(Sys.time(), "%Y-%m-%d %H:%M %Z"), protocol = "v1.2", scope = scope,
    pilot_datasets_found = nrow(fits), pilot_datasets_expected = n_total,
    starts_selected = starts, starts_counts = list(pass_five_start_rule = n_pass5, admissible_ten = n_adm10, required = need),
    B_selected = B_choice, B_counts = if (is.null(B_table)) NULL else as.list(colSums(B_table)), B_required = need_b,
    bootstrap_sets_complete = complete, bootstrap_sets_expected = n_boot_sets,
    bootstrap_failure_rate = if (length(brec)) list(five = mean(vapply(brec, function(x) x$fail5, 0)), ten = mean(vapply(brec, function(x) x$fail10, 0))) else NULL,
    normalized_cost_q95 = as.list(rate), projected_cpu_hours = as.list(round(hours, 2)), cpu_hour_cap = cap,
    pilot_cpu_hours_used = round(pilot_cpu_used(out) / 3600, 3), lca_start = ctrl_lca_start_record(),
    R = R.version.string, packages = lapply(c(mclust = "mclust", jsonlite = "jsonlite"), function(p) as.character(utils::packageVersion(p))),
    platform = R.version$platform, code_hashes = setNames(lapply(code, hash), basename(code)),
    design_hash = hash(file.path("..", "Protocol_2026-10-23", "analysis_specification.json")))
  writeLines(jsonlite::toJSON(dec, auto_unbox = TRUE, pretty = TRUE, null = "null", na = "null", digits = 10), file.path(out, "pilot_decisions.json"))
  utils::write.csv(fits, file.path(out, "pilot_fit_summary.csv"), row.names = FALSE)
  dec
}
ctrl_lca_start_record <- function() if (exists("ctrl", envir = globalenv())) get("ctrl", envir = globalenv())$lca_start else NA
