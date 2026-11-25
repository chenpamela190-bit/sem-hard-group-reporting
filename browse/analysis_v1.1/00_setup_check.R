# Step 0: prepare this computer and confirm the HADI code works here.
# In RStudio: open this file, then Session > Set Working Directory > To Source File Location,
# then click "Source". Creates no study data.
if (!file.exists(file.path("tests", "run_checks.R")))
  stop("Wrong working directory. In RStudio choose: Session > Set Working Directory > To Source File Location, then click Source again.")
pk <- c("jsonlite", "mclust", "poLCA", "mvtnorm")
miss <- pk[!vapply(pk, requireNamespace, logical(1), quietly = TRUE)]
if (length(miss)) install.packages(miss, repos = "https://cloud.r-project.org")
still <- pk[!vapply(pk, requireNamespace, logical(1), quietly = TRUE)]
if (length(still)) stop("Could not install: ", paste(still, collapse = ", "))
info <- c(format(Sys.time(), "%Y-%m-%d %H:%M %Z"), R.version.string,
          paste("platform:", R.version$platform),
          paste("cores:", parallel::detectCores()),
          paste(pk, vapply(pk, function(p) as.character(packageVersion(p)), "")))
writeLines(info, "environment_record.txt")
cat(info, sep = "\n"); cat("\n")
source(file.path("tests", "run_checks.R"))
