# HADI core calculations (protocol v1.1). No model fitting here.
# Every function takes a posterior matrix `post` (N x K, rows sum to one).

# Modal assignment; exact ties go to the lowest component index.
hadi_assign <- function(post) {
  h <- rep(1L, nrow(post)); best <- post[, 1]
  if (ncol(post) > 1) for (k in 2:ncol(post)) {
    b <- post[, k] > best
    h[b] <- k; best[b] <- post[b, k]
  }
  h
}

# Hard and posterior-weighted summaries of the reporting statistics in G (N x M).
# LPA: G = X. LCA: G = hadi_lca_indicators(X, C).
hadi_summaries <- function(G, post, h = hadi_assign(post)) {
  G <- as.matrix(G); K <- ncol(post); N <- nrow(post)
  n_modal <- tabulate(h, nbins = K); w_sum <- colSums(post)
  Hm <- matrix(0, N, K); Hm[cbind(seq_len(N), h)] <- 1
  thetaH <- crossprod(Hm, G) / n_modal
  thetaH[n_modal == 0, ] <- NA_real_          # empty modal group: undefined, never zero
  thetaW <- crossprod(post, G) / w_sum
  list(K = K, N = N, h = h, n_modal = n_modal, w_sum = w_sum,
       piH = n_modal / N, piW = w_sum / N, thetaH = thetaH, thetaW = thetaW)
}

# One 0/1 column per item-category cell; categories are coded 0..C-1.
# Column of item j, category c is (j-1)*C + c + 1.
hadi_lca_indicators <- function(X, C) {
  X <- as.matrix(X); N <- nrow(X); J <- ncol(X)
  G <- matrix(0, N, J * C)
  for (j in seq_len(J)) G[cbind(seq_len(N), (j - 1L) * C + X[, j] + 1L)] <- 1
  G
}

# Column of G that holds the primary profile/contrast statistic.
hadi_target_column <- function(scen) {
  if (scen$family == "LPA") scen$target_item_1_based
  else (scen$target_item_1_based - 1L) * scen$categories + scen$target_category_0_based + 1L
}

# The three signed primary targets S: prevalence (class 1), profile (class 1),
# oriented contrast (class K minus class 1). `scale` is the sample SD of the
# target item for LPA and 1 for LCA.
hadi_primary_targets <- function(sm, col, orientation, scale = 1) {
  K <- sm$K; H <- sm$thetaH[, col]; W <- sm$thetaW[, col]
  if (!is.finite(scale) || scale <= 0) scale <- NA_real_
  c(prevalence = sm$piH[1] - sm$piW[1],
    profile    = (H[1] - W[1]) / scale,
    contrast   = orientation * ((H[K] - H[1]) - (W[K] - W[1])) / scale)
}

# Normalized entropy: 1 + sum(p log p) / (N log K), with 0 log 0 = 0.
hadi_entropy <- function(post) {
  pl <- ifelse(post > 0, post * log(post), 0)
  1 + sum(pl) / (nrow(post) * log(ncol(post)))
}

# Class-specific average posterior probability; NA for an empty modal group.
hadi_avepp <- function(post, h = hadi_assign(post)) {
  vapply(seq_len(ncol(post)), function(k) if (any(h == k)) mean(post[h == k, k]) else NA_real_, 0)
}

# Q[r, k]: mean posterior of class k among observations assigned to r.
hadi_Q <- function(post, h = hadi_assign(post)) {
  K <- ncol(post); Q <- matrix(NA_real_, K, K)
  for (r in seq_len(K)) if (any(h == r)) Q[r, ] <- colMeans(post[h == r, , drop = FALSE])
  Q
}

# Reporting policies. Returns TRUE where the policy permits the hard-summary vector.
# `tol` = c(prevalence, profile, contrast) fixed benchmark tolerances.
hadi_policies <- function(sm, post, targets, tol) {
  K <- sm$K; req <- c(1, K)
  avail <- all(sm$n_modal[req] >= 5) && all(sm$w_sum[req] >= 20) && all(is.finite(targets))
  ent <- hadi_entropy(post); ap <- hadi_avepp(post, sm$h)
  maxprev <- max(abs(sm$piH - sm$piW))
  within <- abs(targets) <= tol
  P1 <- avail && ent >= .80
  P2 <- avail && isTRUE(all(ap[req] >= .70))
  P3 <- P1 && P2 && maxprev <= .02
  list(hard_available = avail, entropy = ent, avepp = ap, max_prev_discrepancy = maxprev,
       permit = c(P0 = avail, P1 = P1, P2 = P2, P3 = P3,
                  P4 = avail && isTRUE(all(within)),
                  P3_plus = P3 && isTRUE(within[[2]]) && isTRUE(within[[3]]),
                  P6 = FALSE))
}

hadi_fixed_tolerances <- function(spec, family) {
  t <- spec$targets$fixed_tolerances
  if (family == "LPA") c(t$prevalence, t$LPA_profile, t$LPA_contrast)
  else c(t$prevalence, t$LCA_profile, t$LCA_contrast)
}
