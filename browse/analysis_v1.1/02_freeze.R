# Step 2: freeze. Records the pilot decisions, code, design and software before any validation data exist.
# In RStudio: open this file, Session > Set Working Directory > To Source File Location, then click "Source".
if (!file.exists(file.path("R", "hadi_validate.R"))) stop("Wrong working directory. Choose Session > Set Working Directory > To Source File Location, then Source again.")
if (file.exists("freeze_record.json")) stop("The freeze was already done (freeze_record.json exists). Do not repeat it. Go on to 03_run_validation.R.")
if (dir.exists(file.path("validation_out", "records")) && length(list.files(file.path("validation_out", "records")))) stop("Validation records already exist. Tell Claude before doing anything else.")
cat("Running all code checks on this computer first (about a minute)...\n")
Sys.setenv(HADI_NO_QUIT = "1")
for (tf in c("run_checks.R", "run_checks_fit.R", "run_checks_validation.R")) {
  fails <- NA; source(file.path("tests", tf))
  if (!identical(fails, 0)) stop("Checks failed in ", tf, ". Nothing was frozen. Send the Console output to Claude.")
}
dec <- jsonlite::fromJSON(file.path("pilot_out", "pilot_decisions.json"), simplifyVector = FALSE)
if (identical(dec$scope, "PILOT_INCOMPLETE")) stop("The pilot is not complete.")
hash <- function(f) unname(tools::sha256sum(f))
proto <- file.path("..", "Protocol_2026-10-23")
code <- c(list.files("R", full.names = TRUE), "03_run_validation.R", "04_summarize.R")
docs <- file.path(proto, c("analysis_specification.json", "HADI_Prospective_Analysis_Protocol_v1.2.docx", "protocol_amendment_v1.1.json",
                           "protocol_amendment_v1.2.json", "LPA_design_truth.json", "LCA_design_truth.json", "population_truth_verification.json"))
stopifnot(all(file.exists(c(code, docs))))
pk <- c("mclust", "jsonlite", "mvtnorm", "poLCA")
rec <- list(frozen_at = format(Sys.time(), "%Y-%m-%d %H:%M:%S %Z"), protocol = "v1.2",
  pilot = dec[c("date", "scope", "starts_selected", "starts_counts", "B_selected", "B_counts", "B_required", "bootstrap_failure_rate", "projected_cpu_hours", "pilot_cpu_hours_used", "lca_start")],
  validation_scope = list(configurations = 24, replications = "2..501 (500 per configuration)", starts = dec$starts_selected,
                          inferential_extension = "withheld by the pilot rule; P5 and Evaluation A are not run",
                          evaluation_B = "run on all 12,000 datasets", cpu_hour_cap = 120, wallclock_hour_cap = 72, workers_max = 4,
                          monte_carlo_intervals = list(resamples = 2000, seed = 20261113)),
  software = list(R = R.version.string, platform = R.version$platform, os = utils::sessionInfo()$running, blas = extSoftVersion()[["BLAS"]],
                  rng = RNGkind(), packages = lapply(setNames(pk, pk), function(p) as.character(utils::packageVersion(p)))),
  code_sha256 = as.list(setNames(vapply(code, hash, ""), code)), document_sha256 = as.list(setNames(vapply(docs, hash, ""), basename(docs))),
  deviations = "See protocol_amendment_v1.2 (validation replication 1 excluded) and implementation_notes.md.")
writeLines(jsonlite::toJSON(rec, auto_unbox = TRUE, pretty = TRUE, null = "null"), "freeze_record.json")
Sys.chmod("freeze_record.json", "0444")
cat("\n===== FREEZE DONE =====\nSaved: freeze_record.json\nStarts:", dec$starts_selected, "| Scope:", dec$scope, "\nFrom now on, do not edit any file in this folder. Next: 03_run_validation.R\n")
