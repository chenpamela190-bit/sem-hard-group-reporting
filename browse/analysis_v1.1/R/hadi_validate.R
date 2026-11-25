# Validation: all 24 scenarios, per-dataset records for Evaluation B (protocol v1.2).
# Uses the pilot-tested fitting code unchanged. The inferential extension (P5) is not run:
# it was withheld by the pilot rule.

# Fill in defaults so every scenario can be handled the same way.
hadi_scenario_complete <- function(scen) {
  if (scen$family == "LPA") scen$fitted_model <- if (grepl("EEE", scen$fitted_model)) "EEE" else "EII"
  scen$has_classes <- !grepl("control", scen$role)
  if (is.null(scen$target_item_1_based)) scen$target_item_1_based <- 1L
  if (is.null(scen$contrast_orientation)) scen$contrast_orientation <- 1L
  if (scen$family == "LCA" && is.null(scen$target_category_0_based)) scen$target_category_0_based <- scen$categories - 1L
  scen
}

.seed <- function(seed) set.seed(seed, kind = "Mersenne-Twister", normal.kind = "Inversion", sample.kind = "Rejection")
.softmax_rows <- function(M) { M <- M - apply(M, 1, max); E <- exp(M); E / rowSums(E) }

# Data for any scenario. Returns X and, where true classes exist, the class labels z.
hadi_generate_any <- function(scen, seed) {
  role <- scen$role; N <- scen$N; J <- scen$J
  if (role == "correct_specification_benchmark" || identical(scen$id, "G10")) return(hadi_generate(scen, seed))
  .seed(seed)
  if (identical(scen$id, "G09")) {                       # heavy-tailed errors with the base covariance
    p <- hadi_params(scen); z <- sample.int(p$K, N, replace = TRUE, prob = p$pi)
    E <- matrix(stats::rt(N * J, df = 5) * sqrt(3 / 5), N, J)
    return(list(X = p$mu[z, , drop = FALSE] + E %*% chol(p$Sigma), z = z))
  }
  if (scen$family == "LPA") {                            # one-factor controls G11, G12: no classes
    lam <- as.numeric(unlist(scen$loadings)); Z <- stats::rnorm(N)
    E <- matrix(stats::rnorm(N * J), N, J)
    return(list(X = outer(Z, lam) + E * rep(sqrt(1 - lam^2), each = N), z = NULL))
  }
  C <- scen$categories
  if (grepl("local_dependence", role)) {                 # C09, C10: dependent item pairs within class
    p <- hadi_params(scen); z <- sample.int(p$K, N, replace = TRUE, prob = p$pi)
    X <- matrix(NA_integer_, N, J); paired <- integer(0)
    for (pt in scen$pair_tables) {
      it <- as.integer(unlist(pt$items_1_based)); paired <- c(paired, it); u <- stats::runif(N)
      for (k in seq_len(p$K)) {
        tab <- do.call(rbind, lapply(pt$probability_by_class[[k]], function(r) as.numeric(unlist(r))))  # rows: first item
        cp <- cumsum(as.vector(t(tab))); i <- which(z == k)
        cell <- pmin(findInterval(u[i], cp), C * C - 1L)
        X[i, it[1]] <- cell %/% C; X[i, it[2]] <- cell %% C
      }
    }
    for (j in setdiff(seq_len(J), paired)) {
      cp <- t(apply(p$rho[, j, , drop = FALSE], 1, cumsum)); u <- stats::runif(N)
      X[, j] <- as.integer(rowSums(u > cp[z, -C, drop = FALSE]))
    }
    return(list(X = X, z = z))
  }
  # continuous-trait controls C11, C12: no classes
  th <- stats::rnorm(N); a <- as.numeric(unlist(scen$item_intercepts)); lam <- as.numeric(unlist(scen$loadings))
  w <- as.numeric(unlist(scen$category_intercepts)); v <- as.numeric(unlist(scen$category_scores))
  X <- matrix(0L, N, J)
  for (j in seq_len(J)) {
    eta <- a[j] + lam[j] * th
    cp <- t(apply(.softmax_rows(outer(eta, v) + rep(w, each = N)), 1, cumsum)); u <- stats::runif(N)
    X[, j] <- as.integer(rowSums(u > cp[, -C, drop = FALSE]))
  }
  list(X = X, z = NULL)
}

# Generating component descriptions used as truth for scoring (never as a policy input).
hadi_truth <- function(scen) {
  if (!scen$has_classes) return(list(has_classes = FALSE))
  p <- hadi_params(scen); a <- scen$contrast_orientation; K <- p$K
  if (p$family == "LPA") {
    m <- colSums(p$pi * p$mu); sd0 <- sqrt(diag(p$Sigma) + colSums(p$pi * p$mu^2) - m^2)
    j <- scen$target_item_1_based
    list(has_classes = TRUE, p = p, pi0 = p$pi, theta0 = p$mu, sd0 = sd0, c0 = a * (p$mu[K, j] - p$mu[1, j]) / sd0[j])
  } else {
    if (!is.null(scen$actual_component_marginals)) p$rho <- .as_rho(scen$actual_component_marginals)
    th <- matrix(aperm(p$rho, c(1, 3, 2)), K)                # K x (J*C), same column layout as the indicators
    col <- hadi_target_column(scen)
    list(has_classes = TRUE, p = p, pi0 = p$pi, theta0 = th, sd0 = NULL, c0 = a * (th[K, col] - th[1, col]))
  }
}

# One validation dataset: fit, align, audit, and everything needed to score every policy later.
hadi_validation_record <- function(spec, ctrl, scen, rep, n_starts) {
  t0 <- proc.time(); scen <- hadi_scenario_complete(scen); lpa <- scen$family == "LPA"
  data_seed <- scen$seed_data_base + 20000 * rep
  d <- hadi_generate_any(scen, data_seed); X <- d$X; K <- scen$K
  out <- data.frame(id = scen$id, rep = rep, family = scen$family, role = scen$role, data_seed = data_seed, K = K, N = scen$N, stringsAsFactors = FALSE)
  fit <- hadi_fit_all(X, scen, data_seed + 1, n_starts, ctrl); sel <- hadi_select(fit, n_starts, ctrl)
  out$fit_ok <- sel$ok; out$n_admissible <- sel$n_admissible; out$n_nonconverged <- sel$n_nonconverged; out$fit_cpu <- fit$cpu
  na <- c("loglik", "replicated", "spread", "align_ratio", "hard_available", "entropy", "avepp_1", "avepp_K", "max_prev_disc",
          "t_prev", "t_prof", "t_con", paste0("permit_", c("P0", "P1", "P2", "P3", "P4", "P3_plus")), "n_modal_1", "n_modal_K",
          "wsum_1", "wsum_K", "sN", "cW", "cH", "c0", "accuracy", "prevW_mae", "prevH_mae", "profW_rmse", "profH_rmse", "fixed_point_diff")
  out[na] <- NA_real_
  if (!sel$ok) { out$task_cpu <- .cpu(t0); return(out) }
  tr <- hadi_truth(scen); sdv <- if (lpa) apply(X, 2, stats::sd) else NULL; col <- hadi_target_column(scen)
  if (tr$has_classes) { m <- hadi_match(hadi_cost_matrix(sel$p, tr$p, sdv)); perm <- m$perm; out$align_ratio <- m$ratio
  } else perm <- order(if (lpa) sel$p$mu[, col] else sel$p$rho[, scen$target_item_1_based, scen$target_category_0_based + 1L])
  p <- hadi_permute(sel$p, perm)
  post <- hadi_loglik_post(X, p)$post
  G <- if (lpa) X else hadi_lca_indicators(X, scen$categories)
  sm <- hadi_summaries(G, post); scale <- if (lpa) sdv[col] else 1
  tg <- hadi_primary_targets(sm, col, scen$contrast_orientation, scale)
  pol <- hadi_policies(sm, post, tg, hadi_fixed_tolerances(spec, scen$family))
  out$loglik <- sel$loglik; out$replicated <- sel$replicated; out$spread <- sel$spread
  out$hard_available <- pol$hard_available; out$entropy <- pol$entropy; out$avepp_1 <- pol$avepp[1]; out$avepp_K <- pol$avepp[K]
  out$max_prev_disc <- pol$max_prev_discrepancy; out$t_prev <- tg[[1]]; out$t_prof <- tg[[2]]; out$t_con <- tg[[3]]
  for (nm in c("P0", "P1", "P2", "P3", "P4", "P3_plus")) out[[paste0("permit_", nm)]] <- pol$permit[[nm]]
  out$n_modal_1 <- sm$n_modal[1]; out$n_modal_K <- sm$n_modal[K]; out$wsum_1 <- sm$w_sum[1]; out$wsum_K <- sm$w_sum[K]; out$sN <- scale
  a <- scen$contrast_orientation
  out$cW <- a * (sm$thetaW[K, col] - sm$thetaW[1, col]) / scale
  out$cH <- a * (sm$thetaH[K, col] - sm$thetaH[1, col]) / scale
  par <- if (lpa) p$mu else matrix(aperm(p$rho, c(1, 3, 2)), K)
  out$fixed_point_diff <- max(abs(sm$thetaW - par))
  if (tr$has_classes) {
    out$c0 <- tr$c0; out$accuracy <- mean(sm$h == d$z)
    out$prevW_mae <- mean(abs(sm$piW - tr$pi0)); out$prevH_mae <- mean(abs(sm$piH - tr$pi0))
    sc <- if (lpa) rep(tr$sd0, each = K) else 1
    out$profW_rmse <- sqrt(mean(((sm$thetaW - tr$theta0) / sc)^2)); out$profH_rmse <- sqrt(mean(((sm$thetaH - tr$theta0) / sc)^2))
  }
  out$task_cpu <- .cpu(t0); out
}

validation_file <- function(out, id, r1, r2) file.path(out, "records", sprintf("%s_r%03d-%03d.rds", id, r1, r2))
validation_task <- function(spec, ctrl, id, r1, r2, out, n_starts) {
  f <- validation_file(out, id, r1, r2); if (file.exists(f)) return("skip")
  scen <- hadi_scenario(spec, id)
  .atomic_save(do.call(rbind, lapply(r1:r2, function(r) hadi_validation_record(spec, ctrl, scen, r, n_starts))), f)
  "done"
}
validation_cpu_used <- function(out) {
  fs <- list.files(file.path(out, "records"), pattern = "\\.rds$", full.names = TRUE)
  if (!length(fs)) 0 else sum(vapply(fs, function(f) sum(readRDS(f)$task_cpu), 0))
}
