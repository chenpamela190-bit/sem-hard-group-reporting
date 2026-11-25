# Model fitting, admissibility, start selection, matching and bootstrap intervals (protocol v1.2).
# LPA: mclust::me with common covariance (EII or EEE). LCA: local-independence EM on response patterns.
suppressMessages(library(mclust))   # mclust must be attached: it calls its own functions by name

hadi_ctrl <- function(spec) {
  f <- spec$fitting; m <- spec$matching
  list(itmax = f$iterations_max, tol = f$relative_likelihood_tolerance,
       ll_rep_tol = f$best_replicated_ll_tolerance, min_weight = f$minimum_weight,
       eig_min = f$gaussian_covariance_eigenvalue_min_relative_to_mean_diagonal,
       cond_max = f$gaussian_covariance_condition_max,
       rowsum_tol = f$posterior_row_sum_tolerance,
       ll_recompute_tol = f$loglik_recompute_absolute_per_observation_tolerance,
       boundary_flag = f$LCA_boundary_flag,
       amb_min = m$ambiguity_ratio_min,
       max_match = m$maximum_matched_distance_over_minimum_original_pair_distance,
       min_pair = m$original_minimum_pair_distance,
       min_modal = m$minimum_modal_count, min_weighted = m$minimum_weighted_count,
       lca_start = "probabilities")      # amendment v1.2 (v1.0/v1.1 specified "responsibilities")
}

# Log-likelihood and posterior under parameters p. Optional case weights w (pattern counts).
hadi_loglik_post <- function(X, p, w = NULL) {
  N <- nrow(X); ll <- matrix(0, N, p$K)
  if (p$family == "LPA") {
    R <- chol(p$Sigma)
    const <- -0.5 * (p$J * log(2 * base::pi) + 2 * sum(log(diag(R))))
    for (k in seq_len(p$K)) {
      Z <- backsolve(R, t(sweep(X, 2, p$mu[k, ])), transpose = TRUE)
      ll[, k] <- log(p$pi[k]) + const - 0.5 * colSums(Z^2)
    }
  } else {
    for (k in seq_len(p$K)) {
      v <- rep(log(p$pi[k]), N)
      for (j in seq_len(p$J)) v <- v + log(p$rho[k, j, X[, j] + 1L])
      ll[, k] <- v
    }
  }
  m <- ll[, 1]; if (p$K > 1) for (k in 2:p$K) m <- pmax(m, ll[, k])
  e <- exp(ll - m); s <- rowSums(e)
  li <- m + log(s)
  list(post = e / s, loglik = if (is.null(w)) sum(li) else sum(w * li))
}

## ---- LPA ----
.lpa_start_z <- function(X, K, s) {
  if (s == 1) {
    cl <- mclust::hclass(mclust::hc(X), K)
  } else {
    c0 <- X[sample.int(nrow(X), K), , drop = FALSE]
    dd <- vapply(seq_len(K), function(k) rowSums(sweep(X, 2, c0[k, ])^2), numeric(nrow(X)))
    cl <- max.col(-dd, ties.method = "first")
  }
  mclust::unmap(cl, groups = seq_len(K))
}

.lpa_em <- function(X, model, z, ctrl) {
  f <- tryCatch(suppressWarnings(mclust::me(data = X, modelName = model, z = z,
         control = mclust::emControl(tol = c(ctrl$tol, sqrt(.Machine$double.eps)),
                                     itmax = c(as.integer(ctrl$itmax), .Machine$integer.max)))),
       error = function(e) NULL)
  if (is.null(f) || is.null(f$loglik) || !is.finite(f$loglik)) return(list(ok = FALSE))
  info <- attr(f, "info"); rc <- attr(f, "returnCode")
  it <- if (is.null(info)) NA_real_ else unname(info[1])
  list(ok = TRUE, loglik = f$loglik, iterations = abs(it),
       converged = isTRUE(rc == 0) && isTRUE(it > 0) && isTRUE(it < ctrl$itmax),
       p = list(family = "LPA", K = ncol(z), J = ncol(X), pi = as.numeric(f$parameters$pro),
                mu = t(f$parameters$mean), Sigma = f$parameters$variance$Sigma))
}

## ---- LCA ----
hadi_lca_prep <- function(X, C) {
  J <- ncol(X); code <- as.vector(X %*% C^(0:(J - 1)))
  u <- unique(code); idx <- match(code, u)
  U <- X[match(u, code), , drop = FALSE]
  list(U = U, w = tabulate(idx, length(u)), idx = idx, G = hadi_lca_indicators(U, C), C = C, J = J, N = nrow(X))
}

.lca_em <- function(prep, K, z, ctrl) {
  G <- prep$G; w <- prep$w; N <- prep$N; J <- prep$J; C <- prep$C
  ll_old <- -Inf; conv <- FALSE; it <- 0L; ll <- NA_real_; pik <- NULL; rhoM <- NULL
  repeat {
    it <- it + 1L
    wz <- z * w; nk <- colSums(wz)
    if (any(!is.finite(nk)) || any(nk <= 0)) return(list(ok = FALSE))
    pik <- nk / N
    rhoM <- t(crossprod(G, wz)) / nk                 # K x (J*C)
    lr <- log(rhoM); lr[rhoM <= 0] <- -1e200         # avoids 0 * -Inf
    L <- G %*% t(lr) + rep(log(pik), each = nrow(G))
    m <- L[, 1]; if (K > 1) for (k in 2:K) m <- pmax(m, L[, k])
    e <- exp(L - m); s <- rowSums(e)
    ll <- sum(w * (m + log(s))); z <- e / s
    if (!is.finite(ll)) return(list(ok = FALSE))
    if (abs(ll - ll_old) / (1 + abs(ll)) < ctrl$tol) { conv <- TRUE; break }
    if (it >= ctrl$itmax) break
    ll_old <- ll
  }
  rho <- aperm(array(rhoM, c(K, C, J)), c(1, 3, 2))  # K x J x C
  list(ok = TRUE, loglik = ll, iterations = it, converged = conv,
       p = list(family = "LCA", K = K, J = J, C = C, pi = as.numeric(pik), rho = rho))
}

## ---- admissibility ----
hadi_admissible <- function(cand, X, ctrl, w = NULL) {
  if (!isTRUE(cand$ok) || !isTRUE(cand$converged)) return(FALSE)   # nonconverged candidates are failed fits
  p <- cand$p
  if (any(!is.finite(p$pi)) || any(p$pi <= ctrl$min_weight)) return(FALSE)
  if (p$family == "LPA") {
    if (any(!is.finite(p$mu)) || any(!is.finite(p$Sigma))) return(FALSE)
    ev <- eigen(p$Sigma, symmetric = TRUE, only.values = TRUE)$values
    if (min(ev) <= ctrl$eig_min * mean(diag(p$Sigma)) || max(ev) / min(ev) > ctrl$cond_max) return(FALSE)
  } else if (any(!is.finite(p$rho))) return(FALSE)
  lp <- tryCatch(hadi_loglik_post(X, p, w), error = function(e) NULL)
  if (is.null(lp) || !is.finite(lp$loglik) || any(!is.finite(lp$post))) return(FALSE)
  n <- if (is.null(w)) nrow(X) else sum(w)
  if (max(abs(rowSums(lp$post) - 1)) > ctrl$rowsum_tol) return(FALSE)
  abs(lp$loglik - cand$loglik) / n <= ctrl$ll_recompute_tol
}

## ---- one fitting call: n_starts candidates from one seeded stream ----
# Start s uses the s-th block of the stream, so the first five of ten starts equal a five-start call.
hadi_fit_all <- function(X, scen, seed, n_starts, ctrl) {
  set.seed(seed, kind = "Mersenne-Twister", normal.kind = "Inversion", sample.kind = "Rejection")
  t0 <- proc.time(); K <- scen$K; lpa <- scen$family == "LPA"
  if (!lpa) prep <- hadi_lca_prep(X, scen$categories)
  cands <- vector("list", n_starts)
  for (s in seq_len(n_starts)) {
    if (lpa) {
      z <- tryCatch(.lpa_start_z(X, K, s), error = function(e) NULL)
      cd <- if (is.null(z) || ncol(z) != K) list(ok = FALSE) else .lpa_em(X, scen$fitted_model, z, ctrl)
      cd$admissible <- hadi_admissible(cd, X, ctrl)
    } else {
      if (identical(ctrl$lca_start, "probabilities")) {
        # random response probabilities and equal weights; first E-step gives the responsibilities
        C <- prep$C; J <- prep$J
        r0 <- array(runif(K * J * C), c(K, J, C)); r0 <- r0 / rep(apply(r0, c(1, 2), sum), C)
        zs <- hadi_loglik_post(prep$U, list(family = "LCA", K = K, J = J, C = C, pi = rep(1 / K, K), rho = r0))$post
      } else {
        z0 <- matrix(runif(nrow(X) * K), nrow(X), K); z0 <- z0 / rowSums(z0)   # strictly positive responsibilities
        zs <- rowsum(z0, prep$idx, reorder = TRUE) / prep$w
      }
      cd <- .lca_em(prep, K, zs, ctrl)
      cd$admissible <- hadi_admissible(cd, prep$U, ctrl, prep$w)
      if (isTRUE(cd$ok)) cd$n_boundary <- sum(cd$p$rho < ctrl$boundary_flag | cd$p$rho > 1 - ctrl$boundary_flag)
    }
    cands[[s]] <- cd
  }
  list(cands = cands, cpu = sum((proc.time() - t0)[1:2]))
}

# Best admissible candidate among the first n starts, with start diagnostics.
hadi_select <- function(fit, n, ctrl) {
  cs <- fit$cands[seq_len(n)]
  adm <- vapply(cs, function(c) isTRUE(c$admissible), TRUE)
  out <- list(ok = any(adm), n_starts = n, n_admissible = sum(adm),
              n_nonconverged = sum(vapply(cs, function(c) isTRUE(c$ok) && !isTRUE(c$converged), TRUE)),
              n_error = sum(vapply(cs, function(c) !isTRUE(c$ok), TRUE)))
  if (!out$ok) return(out)
  ll <- vapply(cs[adm], function(c) c$loglik, 0); b <- which.max(ll)
  out$loglik <- ll[b]; out$p <- cs[adm][[b]]$p
  out$replicated <- sum(abs(ll - ll[b]) <= ctrl$ll_rep_tol) >= 2
  out$spread <- ll[b] - min(ll)
  out
}

## ---- component correspondence ----
# cost[k, l]: distance between component k of pa and component l of pb.
hadi_cost_matrix <- function(pa, pb, sdv = NULL) {
  K <- pa$K; cst <- matrix(0, K, K)
  for (k in seq_len(K)) for (l in seq_len(K)) cst[k, l] <-
    if (pa$family == "LPA") mean(((pa$mu[k, ] - pb$mu[l, ]) / sdv)^2)
    else sum((sqrt(pa$rho[k, , ]) - sqrt(pb$rho[l, , ]))^2) / pa$J
  cst
}
.perms <- function(K) {
  if (K == 1) return(matrix(1L, 1, 1))
  sub <- .perms(K - 1L)
  do.call(rbind, lapply(seq_len(K), function(i) cbind(i, matrix(seq_len(K)[-i][sub], nrow(sub)))))
}
# perm[l] = component of the fitted model that takes identity l.
hadi_match <- function(cost) {
  K <- nrow(cost); P <- .perms(K)
  tot <- apply(P, 1, function(pm) sum(cost[cbind(pm, seq_len(K))]))
  o <- order(tot); perm <- P[o[1], ]
  list(perm = perm, total = tot[o[1]],
       ratio = if (length(o) > 1) (tot[o[2]] - tot[o[1]]) / max(tot[o[2]], 1e-12) else 1,
       matched = cost[cbind(perm, seq_len(K))])
}
hadi_permute <- function(p, perm) {
  p$pi <- p$pi[perm]
  if (p$family == "LPA") p$mu <- p$mu[perm, , drop = FALSE] else p$rho <- p$rho[perm, , , drop = FALSE]
  p
}
hadi_min_pair_distance <- function(p, sdv = NULL) {
  cst <- hadi_cost_matrix(p, p, sdv); sqrt(min(cst[upper.tri(cst)]))
}

# Summaries and the three primary targets for a fitted (already aligned) model.
hadi_eval_fit <- function(X, p, scen, ctrl) {
  post <- hadi_loglik_post(X, p)$post
  g <- if (p$family == "LPA") X[, scen$target_item_1_based]
       else as.numeric(X[, scen$target_item_1_based] == scen$target_category_0_based)
  scale <- if (p$family == "LPA") stats::sd(g) else 1
  sm <- hadi_summaries(matrix(g, ncol = 1), post)
  tg <- hadi_primary_targets(sm, 1, scen$contrast_orientation, scale)
  req <- c(1, p$K)
  defined <- all(sm$n_modal[req] >= ctrl$min_modal) && all(sm$w_sum[req] >= ctrl$min_weighted) && all(is.finite(tg))
  list(post = post, sm = sm, targets = tg, scale = scale, defined = defined, g = g)
}

## ---- bootstrap ----
# One resample-and-refit replicate. `orig` is a named list (one entry per start count, e.g. "5", "10"),
# each with the aligned original parameters p and its minimum pair distance.
hadi_boot_one <- function(X, scen, orig, sd_orig, b, data_seed, n_starts, ctrl) {
  set.seed(data_seed + 1000 + 2 * b, kind = "Mersenne-Twister", normal.kind = "Inversion", sample.kind = "Rejection")
  Xb <- X[sample.int(nrow(X), nrow(X), replace = TRUE), , drop = FALSE]
  fit <- hadi_fit_all(Xb, scen, data_seed + 1001 + 2 * b, n_starts, ctrl)
  res <- lapply(names(orig), function(nm) {
    o <- orig[[nm]]; na3 <- rep(NA_real_, 3)
    if (is.null(o$p)) return(list(t = na3, status = "original_unavailable"))
    if (!(o$min_pair > ctrl$min_pair[[scen$family]])) return(list(t = na3, status = "original_pair_too_close"))
    sel <- hadi_select(fit, as.integer(nm), ctrl)
    if (!sel$ok) return(list(t = na3, status = "fit_failed"))
    m <- hadi_match(hadi_cost_matrix(sel$p, o$p, sd_orig))
    if (m$ratio < ctrl$amb_min) return(list(t = na3, status = "match_ambiguous"))
    if (sqrt(max(m$matched)) / o$min_pair > ctrl$max_match) return(list(t = na3, status = "match_far"))
    ev <- hadi_eval_fit(Xb, hadi_permute(sel$p, m$perm), scen, ctrl)
    if (!ev$defined) return(list(t = na3, status = "target_undefined"))
    list(t = unname(ev$targets), status = "ok")
  })
  names(res) <- names(orig)
  list(res = res, cpu = fit$cpu)
}

# Percentile endpoints from the first B replicates. Tm: one row per replicate, columns
# prevalence, profile, contrast; a failed replicate is NA in all three and is kept in B.
hadi_endpoints <- function(Tm, B) {
  Tm <- Tm[seq_len(B), , drop = FALSE]
  q <- function(v, pr, lower) {
    v[is.na(v)] <- if (lower) -Inf else Inf
    sort(v)[min(max(ceiling(B * pr - 1e-9), 1), B)]
  }
  c(prev_lo90 = q(Tm[, 1], .05, TRUE),  prev_hi90 = q(Tm[, 1], .95, FALSE),
    prof_lo90 = q(Tm[, 2], .05, TRUE),  prof_hi90 = q(Tm[, 2], .95, FALSE),
    con_lo90  = q(Tm[, 3], .05, TRUE),  con_hi90  = q(Tm[, 3], .95, FALSE),
    con_lo95  = q(Tm[, 3], .025, TRUE), con_hi95  = q(Tm[, 3], .975, FALSE))
}

# Inferential decision: adequate / inadequate / indeterminate / unavailable.
hadi_decision <- function(ep, tol) {
  if (any(!is.finite(ep))) return("unavailable")
  inside <- ep[["prev_lo90"]] > -tol[1] && ep[["prev_hi90"]] < tol[1] &&
            ep[["prof_lo90"]] > -tol[2] && ep[["prof_hi90"]] < tol[2] &&
            ep[["con_lo90"]]  > -tol[3] && ep[["con_hi90"]]  < tol[3]
  if (inside) return("adequate")
  if (ep[["con_lo95"]] > tol[3] || ep[["con_hi95"]] < -tol[3]) return("inadequate")
  "indeterminate"
}
