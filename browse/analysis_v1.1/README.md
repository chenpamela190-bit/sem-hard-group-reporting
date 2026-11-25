# HADI analysis code, protocol v1.1

Status: core module only. No model fitting, no pilot, no validation data.

- `R/hadi_core.R`: hard and weighted summaries, the three primary targets, entropy, AvePP, Q, policies P0-P4, P3_plus, P6.
- `R/hadi_generate.R`: data generation and true posteriors for the 16 correctly specified scenarios.
- `tests/run_checks.R`: identities, bounds, reproduction of stored design truth, zone labels from amendment v1.1.
- `check_logic.py`: independent Python (numpy) check of the same target formulas against stored design truth.

## Run the checks

In Terminal, from this folder: `Rscript tests/run_checks.R`
(or in RStudio: set the working directory to this folder, then `source("tests/run_checks.R")`).
Needs R and the jsonlite package. Expected last line: `ALL CHECKS PASSED`.

## Verification status (13 November 2026)

- The Python check was run: all 16 scenarios matched stored design truth (largest difference 0.0032, scenario G04, within simulation error at N = 2,000,000).
- The R checks were run on 13 November 2026 and all 46 passed (R 4.5.3, jsonlite 2.0.0, Linux aarch64 workspace on the author's computer; mclust 6.1.3, poLCA 1.6.0.2 and mvtnorm 1.4.2 are installed there but not yet used). Largest difference from stored design truth: 0.0178 (G04, within 5 Monte Carlo SE at N = 500,000).

## Part 2 (fitting, bootstrap, pilot)

- `R/hadi_fit.R`: fitting with ten starts, admissibility, start selection, alignment, bootstrap matching, percentile endpoints, inferential decision.
- `R/hadi_pilot.R`, `01_run_pilot.R`: resumable pilot and the pilot decisions (starts, B, runtime projection).
- `tests/run_checks_fit.R`: 16 checks, all passed on 13 November 2026 (R 4.5.3, mclust 6.1.3, poLCA 1.6.0.2, Linux workspace).
- `implementation_notes.md`: interpretations, findings and one deviation. Read before the pilot.

The pilot has NOT been run. The decisions in implementation notes B and C were made on 13 November 2026 and are recorded in protocol amendment v1.2.

## Part 3 (validation and summaries)

- `R/hadi_validate.R`: stress and control generators, generating truth for scoring, one record per validation dataset.
- `R/hadi_summarize.R`, `04_summarize.R`: all tables, the two co-primary comparisons with the 10% margin, false reassurance and refusal rates, tolerance sensitivity.
- `02_freeze.R`: runs every check, then writes `freeze_record.json` (pilot decisions, code and document hashes, software).
- `03_run_validation.R`: the validation (24 configurations, replications 2-501), resumable, with the CPU and elapsed-time limits; refuses to run if code changed after the freeze.
- `tests/run_checks_validation.R`: 15 checks.

Order: `02_freeze.R` once, then `03_run_validation.R`. Do not edit files after the freeze.

## Empirical illustrations (after the validation)

- `illustrations/illustration_plan.md`: the plan, fixed on 15 November 2026 before either dataset was analysed (hash in `plan_sha256.txt`).
- `05_run_illustrations.R`: runs both illustrations with the frozen fitting code; refuses to run if the plan changed. Output in `illustrations/out/`.
- `posthoc/`: one descriptive analysis that was not prespecified (observed versus population discrepancy).
