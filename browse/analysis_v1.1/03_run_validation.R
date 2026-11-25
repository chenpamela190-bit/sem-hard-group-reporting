# Step 3: run the validation once (protocol v1.2). In RStudio: open this file,
# Session > Set Working Directory > To Source File Location, then click "Source".
# It can be stopped and started again; finished pieces are not repeated.
if (!file.exists(file.path("R", "hadi_validate.R"))) stop("Wrong working directory. Choose Session > Set Working Directory > To Source File Location, then Source again.")
suppressMessages(library(parallel))
test <- nzchar(Sys.getenv("HADI_VALID_TEST"))            # developer test mode only: uses replications 601+, never validation data
out  <- Sys.getenv("HADI_VALID_OUT", "validation_out")
load_all <- function() { for (f in c("hadi_core", "hadi_generate", "hadi_fit", "hadi_pilot", "hadi_validate", "hadi_summarize")) source(file.path("R", paste0(f, ".R")))
  spec <<- hadi_read_spec(file.path("..", "Protocol_2026-10-23", "analysis_specification.json")); ctrl <<- hadi_ctrl(spec) }
load_all()
if (!test) {
  if (!file.exists("freeze_record.json")) stop("Do the freeze first: Source 02_freeze.R.")
  fr <- jsonlite::fromJSON("freeze_record.json", simplifyVector = FALSE)
  now <- vapply(names(fr$code_sha256), function(f) unname(tools::sha256sum(f)), "")
  if (!all(now == unlist(fr$code_sha256))) stop("Code files changed after the freeze: ", paste(names(now)[now != unlist(fr$code_sha256)], collapse = ", "), ". Tell Claude; do not continue.")
  n_starts <- fr$validation_scope$starts
} else n_starts <- 10L
reps <- if (test) 601:606 else hadi_validation_replications(); blk <- if (test) 3L else 25L
dry <- nzchar(Sys.getenv("HADI_VALID_DRYRUN"))          # developer check of the freeze; generates nothing
start_file <- file.path(out, "validation_started.txt")
if (!dry) { dir.create(file.path(out, "records"), recursive = TRUE, showWarnings = FALSE)
  if (!file.exists(start_file)) writeLines(format(Sys.time(), "%Y-%m-%d %H:%M:%S"), start_file) }
started <- if (file.exists(start_file)) as.POSIXct(readLines(start_file)[1]) else Sys.time()
cap_sec <- spec$validation$cpu_hour_cap * 3600; wall_sec <- spec$validation$wallclock_hour_cap * 3600
workers <- min(spec$validation$workers_max, max(1L, detectCores() - 1L))
ids <- vapply(spec$scenario_design, function(s) s$id, "")
tasks <- list(); for (b1 in seq(1, length(reps), by = blk)) for (id in ids) { r1 <- reps[b1]; r2 <- reps[min(length(reps), b1 + blk - 1)]
  if (!file.exists(validation_file(out, id, r1, r2))) tasks[[length(tasks) + 1]] <- list(id = id, r1 = r1, r2 = r2) }
n <- length(tasks); done <- 0L; stopped <- NULL
if (dry) { cat("DRY RUN: freeze verified;", n, "pieces would run with", n_starts, "starts on", workers, "workers. Nothing was generated.\n"); n <- 0L }
if (n) {
  cl <- makeCluster(workers)
  invisible(clusterCall(cl, function(wd, f) { setwd(wd); Sys.setenv(OMP_NUM_THREADS = "1", OPENBLAS_NUM_THREADS = "1", VECLIB_MAXIMUM_THREADS = "1"); f(); NULL }, getwd(), load_all))
  tryCatch({
    step <- workers * 2L
    while (done < n) {
      used <- validation_cpu_used(out)
      if (used >= cap_sec) { stopped <- sprintf("the %g CPU-hour limit is reached", cap_sec / 3600); break }
      if (as.numeric(difftime(Sys.time(), started, units = "secs")) >= wall_sec) { stopped <- sprintf("the %g-hour elapsed-time limit is reached", wall_sec / 3600); break }
      i <- (done + 1L):min(n, done + step)
      res <- parLapplyLB(cl, tasks[i], function(t, out, n_starts) validation_task(spec, ctrl, t$id, t$r1, t$r2, out, n_starts), out = out, n_starts = n_starts)
      if (any(vapply(res, function(x) !is.character(x), TRUE))) stop("a validation task failed; send the Console output to Claude")
      done <- max(i)
      cat(sprintf("Validation: %d of %d pieces done | CPU used %.2f h | %s\n", done, n, validation_cpu_used(out) / 3600, format(Sys.time(), "%H:%M")))
    }
  }, finally = stopCluster(cl))
}
if (dry) { invisible(NULL)
} else if (!is.null(stopped)) {
  cat("\n===== VALIDATION STOPPED =====\nReason:", stopped, "\nThe study is INCOMPLETE. Do not summarize partial results. Tell Claude.\n")
} else {
  have <- length(list.files(file.path(out, "records"), pattern = "\\.rds$")); want <- length(ids) * ceiling(length(reps) / blk)
  cat("\n===== VALIDATION RUN FINISHED =====\nPieces saved:", have, "of", want, "| CPU hours used:", round(validation_cpu_used(out) / 3600, 2), "\n")
  if (have == want) { cat("Now computing the summaries...\n"); source("04_summarize.R") } else cat("Some pieces are missing. Source this file again.\n")
}
