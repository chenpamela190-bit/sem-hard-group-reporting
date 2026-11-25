# Checks for the fitting, matching and interval code. Run from the analysis_v1.1 folder:
#   Rscript tests/run_checks_fit.R        (or Source in RStudio)
# Uses its own check seeds; it never generates a pilot or validation dataset.
for (f in c("hadi_core", "hadi_generate", "hadi_fit")) source(file.path("R", paste0(f, ".R")))
spec <- hadi_read_spec(file.path("..", "Protocol_2026-10-23", "analysis_specification.json")); ctrl <- hadi_ctrl(spec)
fails <- 0
check <- function(ok, label) { cat(if (isTRUE(ok)) "PASS " else "FAIL ", label, "\n"); if (!isTRUE(ok)) fails <<- fails + 1 }

## LCA EM against poLCA (same maximum log-likelihood on well-identified data)
if (requireNamespace("poLCA", quietly = TRUE)) for (id in c("C03", "C02")) {
  s <- hadi_scenario(spec, id); X <- hadi_generate(s, 31337)$X
  mine <- hadi_select(hadi_fit_all(X, s, 31338, 10, ctrl), 10, ctrl)
  df <- as.data.frame(X + 1L); fo <- stats::as.formula(paste0("cbind(", paste(names(df), collapse = ","), ")~1"))
  set.seed(31339); pl <- poLCA::poLCA(fo, df, nclass = s$K, nrep = 10, maxiter = 5000, tol = 1e-10, verbose = FALSE)
  check(mine$ok && abs(mine$loglik - pl$llik) < 1e-4, sprintf("%s LCA EM matches poLCA (%.4f vs %.4f)", id, mine$loglik, pl$llik))
}
## LPA: at least as good as the mclust default fit; weighted means equal fitted means
for (id in c("G02", "G08")) {
  s <- hadi_scenario(spec, id); X <- hadi_generate(s, 31337)$X
  mine <- hadi_select(hadi_fit_all(X, s, 31338, 10, ctrl), 10, ctrl)
  mc <- mclust::Mclust(X, G = s$K, modelNames = s$fitted_model, verbose = FALSE)
  check(mine$ok && mine$loglik >= mc$loglik - 1e-6, sprintf("%s LPA fit at least as good as Mclust default (%.3f vs %.3f)", id, mine$loglik, mc$loglik))
  post <- hadi_loglik_post(X, mine$p)$post
  check(max(abs(crossprod(post, X) / colSums(post) - mine$p$mu)) < 1e-4, paste(id, "weighted means equal fitted means (EM fixed point)"))
}
## first five of ten starts equal a five-start call
s <- hadi_scenario(spec, "C08"); X <- hadi_generate(s, 31340)$X
a <- hadi_fit_all(X, s, 99, 10, ctrl); b <- hadi_fit_all(X, s, 99, 5, ctrl)
check(identical(vapply(a$cands[1:5], function(c) c$loglik, 0), vapply(b$cands, function(c) c$loglik, 0)), "ten-start call contains the five-start call as its prefix")
## nonconverged candidates are never selected
c2 <- ctrl; c2$itmax <- 3
check(!hadi_select(hadi_fit_all(X, s, 99, 3, c2), 3, c2)$ok, "nonconverged candidates are not admissible")
## permutations, matching, endpoints, decisions
check(nrow(.perms(4)) == 24 && nrow(unique(.perms(4))) == 24, "all 24 permutations for K = 4")
p <- hadi_params(hadi_scenario(spec, "C06")); pm <- c(3, 1, 4, 2); q <- hadi_permute(p, pm)
m <- hadi_match(hadi_cost_matrix(q, p)); check(all(hadi_permute(q, m$perm)$pi == p$pi) && m$total < 1e-12, "matching recovers a known permutation")
Tm <- cbind(1:199, 1:199, 1:199) / 1000; ep <- hadi_endpoints(Tm, 199)
check(ep[["con_lo95"]] == .005 && ep[["con_hi95"]] == .195 && ep[["con_lo90"]] == .010 && ep[["con_hi90"]] == .190, "B = 199 endpoints use ranks 5/195 and 10/190")
Tm[1:12, ] <- NA; ep <- hadi_endpoints(Tm, 199)
check(is.infinite(ep[["con_lo90"]]) && is.infinite(ep[["con_hi90"]]), "failed refits stay in B and give infinite endpoints when too many")
e0 <- c(prev_lo90 = -.01, prev_hi90 = .01, prof_lo90 = -.02, prof_hi90 = .03, con_lo90 = .01, con_hi90 = .04, con_lo95 = .005, con_hi95 = .045)
check(hadi_decision(e0, c(.02, .10, .10)) == "adequate", "decision: adequate")
e1 <- e0; e1[c("con_lo90", "con_hi90", "con_lo95", "con_hi95")] <- c(.13, .2, .12, .21); check(hadi_decision(e1, c(.02, .10, .10)) == "inadequate", "decision: inadequate")
e2 <- e0; e2[c("con_hi90", "con_hi95")] <- c(.12, .13); check(hadi_decision(e2, c(.02, .10, .10)) == "indeterminate", "decision: indeterminate")
e3 <- e0; e3["prev_lo90"] <- -Inf; check(hadi_decision(e3, c(.02, .10, .10)) == "unavailable", "decision: unavailable")
cat(if (fails == 0) "\nALL FIT CHECKS PASSED\n" else sprintf("\n%d FIT CHECK(S) FAILED\n", fails))
if (!interactive() && !nzchar(Sys.getenv("HADI_NO_QUIT"))) quit(status = if (fails == 0) 0 else 1)
