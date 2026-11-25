# Data generation and true posteriors for the 16 correctly specified scenarios.
# Stress and control scenarios are added with the fitting module.

hadi_read_spec <- function(path) jsonlite::fromJSON(path, simplifyVector = FALSE)

hadi_scenario <- function(spec, id, pilot = FALSE) {
  lst <- if (pilot) spec$pilot_design else spec$scenario_design
  hit <- Filter(function(s) identical(s$id, id), lst)
  if (length(hit) != 1) stop("scenario not found or not unique: ", id)
  hit[[1]]
}

.as_mat <- function(l) do.call(rbind, lapply(l, function(r) as.numeric(unlist(r))))
.as_rho <- function(l) {            # K x J x C array from nested lists
  K <- length(l); J <- length(l[[1]]); C <- length(l[[1]][[1]])
  a <- array(NA_real_, c(K, J, C))
  for (k in seq_len(K)) for (j in seq_len(J)) a[k, j, ] <- as.numeric(unlist(l[[k]][[j]]))
  a
}

hadi_params <- function(scen) {
  p <- list(family = scen$family, K = scen$K, J = scen$J, pi = as.numeric(unlist(scen$pi)))
  if (scen$family == "LPA") {
    p$mu <- .as_mat(scen$means); p$Sigma <- .as_mat(scen$common_covariance)
  } else {
    p$rho <- .as_rho(scen$response_probabilities); p$C <- scen$categories
  }
  p
}

# Returns list(X, z). LCA categories are coded 0..C-1.
hadi_generate <- function(scen, seed, N = scen$N) {
  set.seed(seed, kind = "Mersenne-Twister", normal.kind = "Inversion", sample.kind = "Rejection")
  p <- hadi_params(scen)
  z <- sample.int(p$K, N, replace = TRUE, prob = p$pi)
  if (p$family == "LPA") {
    X <- p$mu[z, , drop = FALSE] + matrix(rnorm(N * p$J), N, p$J) %*% chol(p$Sigma)
  } else {
    X <- matrix(0L, N, p$J)
    for (j in seq_len(p$J)) {
      cp <- t(apply(p$rho[, j, , drop = FALSE], 1, cumsum))   # K x C cumulative probabilities
      u <- runif(N)
      X[, j] <- as.integer(rowSums(u > cp[z, -p$C, drop = FALSE]))
    }
  }
  list(X = X, z = z)
}

# Posterior under known parameters (used for truth checks, never as a policy input).
hadi_true_posterior <- function(X, p) {
  N <- nrow(X); ll <- matrix(0, N, p$K)
  if (p$family == "LPA") {
    Si <- solve(p$Sigma)
    for (k in seq_len(p$K)) {
      Xc <- sweep(X, 2, p$mu[k, ])
      ll[, k] <- log(p$pi[k]) - 0.5 * rowSums((Xc %*% Si) * Xc)
    }
  } else {
    for (k in seq_len(p$K)) {
      v <- rep(log(p$pi[k]), N)
      for (j in seq_len(p$J)) v <- v + log(p$rho[k, j, X[, j] + 1L])
      ll[, k] <- v
    }
  }
  m <- ll[, 1]; if (p$K > 1) for (k in 2:p$K) m <- pmax(m, ll[, k])
  post <- exp(ll - m)
  post / rowSums(post)
}

# Amendment v1.2: validation uses replications 2..501 in every scenario (replication 1 of six
# scenarios was fitted during code testing). Data seed = seed_data_base + 20000 * replication.
hadi_validation_replications <- function() 2:501
