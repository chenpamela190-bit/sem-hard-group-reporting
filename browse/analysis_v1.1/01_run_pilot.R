# Step 1: run the pilot (protocol v1.2). In RStudio: open this file,
# Session > Set Working Directory > To Source File Location, then click "Source".
# It can be stopped and started again; finished pieces are not repeated.
if (!file.exists(file.path("R", "hadi_pilot.R"))) stop("Wrong working directory. Choose Session > Set Working Directory > To Source File Location, then Source again.")
suppressMessages(library(parallel))
out      <- Sys.getenv("HADI_PILOT_OUT", "pilot_out")
test     <- nzchar(Sys.getenv("HADI_PILOT_TEST"))          # developer test mode only
load_all <- function() { for (f in c("hadi_core", "hadi_generate", "hadi_fit", "hadi_pilot")) source(file.path("R", paste0(f, ".R")))
  spec <<- hadi_read_spec(file.path("..", "Protocol_2026-10-23", "analysis_specification.json")); ctrl <<- hadi_ctrl(spec)
  if (file.exists("settings.R")) source("settings.R") }
load_all()
# Safety check before any long run: one LPA and one LCA dataset must give an admissible fit.
for (id in c("PG02", "PC02")) { s0 <- hadi_scenario(spec, id, pilot = TRUE)
  f0 <- hadi_fit_all(hadi_generate(s0, 4242)$X, s0, 4243, 2, ctrl)
  if (!hadi_select(f0, 2, ctrl)$ok) stop("Fitting does not work on this computer for ", id, ". Send this message to Claude.") }
dir.create(file.path(out, "fits"), recursive = TRUE, showWarnings = FALSE); dir.create(file.path(out, "boot"), showWarnings = FALSE)
reps <- if (test) 2L else spec$pilot$replications_each
B    <- if (test) 20L else spec$pilot$bootstrap_max_each
blk  <- if (test) 10L else 37L
boot_reps <- if (test) 1L else 1:5
cap_sec <- spec$pilot$cpu_hour_cap * 3600
workers <- min(spec$validation$workers_max, max(1L, detectCores() - 1L))

ids <- vapply(spec$pilot_design, function(s) s$id, "")
t1 <- list(); for (id in ids) for (r in seq_len(reps)) if (!file.exists(pilot_fit_file(out, id, r))) t1[[length(t1) + 1]] <- list(id = id, rep = r)
t2 <- list(); for (id in c("PG01", "PG03", "PC01", "PC03")) for (r in boot_reps) for (b1 in seq(1, B, by = blk)) {
  b2 <- min(B, b1 + blk - 1); if (!file.exists(pilot_boot_file(out, id, r, b1, b2))) t2[[length(t2) + 1]] <- list(id = id, rep = r, b1 = b1, b2 = b2) }

cl <- makeCluster(workers)
invisible(clusterCall(cl, function(wd, f) { setwd(wd); Sys.setenv(OMP_NUM_THREADS = "1", OPENBLAS_NUM_THREADS = "1", VECLIB_MAXIMUM_THREADS = "1"); f(); NULL }, getwd(), load_all))
run_stage <- function(tasks, fun, label) {
  n <- length(tasks); if (!n) { cat(label, ": nothing left to do\n"); return(TRUE) }
  step <- workers * 2L; done <- 0L
  while (done < n) {
    used <- pilot_cpu_used(out)
    if (used >= cap_sec) { cat(sprintf("\nSTOPPED: the %g CPU-hour pilot limit is reached (%.2f h used).\n", cap_sec / 3600, used / 3600)); return(FALSE) }
    i <- (done + 1L):min(n, done + step)
    res <- parLapplyLB(cl, tasks[i], fun, out = out)
    bad <- vapply(res, function(x) !is.character(x), TRUE); if (any(bad)) stop("a pilot task failed; send the Console output to Claude")
    done <- max(i)
    cat(sprintf("%s: %d of %d pieces done | CPU used %.2f h | %s\n", label, done, n, pilot_cpu_used(out) / 3600, format(Sys.time(), "%H:%M")))
  }
  TRUE
}
ok <- tryCatch({
  ok1 <- run_stage(t1, function(t, out) pilot_fit_task(spec, ctrl, t$id, t$rep, out), "Stage 1 (300 datasets)")
  if (ok1) run_stage(t2, function(t, out) pilot_boot_task(spec, ctrl, t$id, t$rep, t$b1, t$b2, out), "Stage 2 (bootstrap timing)") else FALSE
}, finally = stopCluster(cl))
dec <- pilot_decide(spec, out, B_max = B, reps = reps, boot_reps = boot_reps,
                    B_cand = if (test) c(5, 10, 20) else unlist(spec$pilot$bootstrap_candidates_prefix))
cat("\n===== PILOT RESULT =====\n"); if (!ok) cat("The pilot is NOT complete. Source this file again to continue.\n")
cat("Status:", dec$scope, "\nStarts selected:", dec$starts_selected, "\nBootstrap size B selected:", dec$B_selected,
    "\nProjected validation CPU hours:", paste(names(dec$projected_cpu_hours), unlist(dec$projected_cpu_hours), collapse = " | "),
    "\nPilot CPU hours used:", dec$pilot_cpu_hours_used, "\nSaved:", file.path(out, "pilot_decisions.json"), "\n")
if (test) cat("(TEST MODE: reduced size; these are not pilot decisions)\n")
