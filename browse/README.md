# Materials for: Classification Quality Does Not Certify Hard-Group Class Descriptions: A Prespecified Simulation of Reporting Rules in Latent Profile and Latent Class Analysis

This deposit contains the analysis protocol and its amendments, the freeze record, the analysis code and tests, the pilot and validation outputs, the post hoc analyses, the code for the two figures and the empirical illustrations. "HADI" (hard-assignment distortion index) was the working name of the study and appears in file names; the manuscript does not use it.

## Folders

| Folder | Contents |
| --- | --- |
| `Protocol_2026-10-23/` | Protocol v1.0 (23 October 2026) as Word and Markdown; amendments v1.1 and v1.2 (13 November 2026, before the pilot); technical specification; machine-readable `analysis_specification.json`; generating ("design") truth for all benchmark configurations; independent verification of the population discrepancies; design-check scripts. `package_manifest.json` and `HADI_Prospective_Protocol_Package.zip` are the protocol package with SHA-256 hashes as sealed on 23 October 2026; `HADI_Prospective_Analysis_Protocol.docx` is that sealed copy. (A working copy re-saved in Word on 9 November differed only in one typographic character, a minus sign in an exponent, and is not included.) |
| `analysis_v1.1/` | Analysis code in R (`R/`, numbered scripts `00` to `05`), tests (`tests/`), `freeze_record.json`, `implementation_notes.md` (interpretations of the protocol, and the one deviation), `environment_record.txt`. |
| `analysis_v1.1/pilot_out/` | Pilot fits and bootstrap refits (one `.rds` file per dataset), `pilot_decisions.json` (the decisions applied under the prespecified rules). |
| `analysis_v1.1/validation_out/` | One record per validation dataset (`records/`, 12,000 datasets in 480 files) and the result tables (`results/`). |
| `analysis_v1.1/posthoc/` | Analyses that were **not prespecified**, written after the validation results were seen (each script says so in its first line): three exploratory analyses (16 November 2026); two descriptive checks (`family_summary.R`, 16 November; `eligibility_check.R`, 17 November); the exact population values of the LCA configurations and the analytic two-class illustration (`lca_exact_population.py`, `two_class_normal_illustration.py`, 1 December); and the selection and contamination decomposition, the two-class figure and the summary of matching margins (`selection_decomposition.py`, `two_class_figure.py`, `alignment_margins.py`, 2 December). |
| `analysis_v1.1/figures/` | `figure1_permission_by_configuration.py` draws Figure 1 of the manuscript from the prespecified result table `table_configuration_overview.csv` (8 December 2026; a display of existing results, no new analysis). Figure 2 is drawn by `posthoc/two_class_figure.py`. |
| `analysis_v1.1/illustrations/` | Analysis plan for the two empirical illustrations (fixed before either dataset was analysed; its hash is in `plan_sha256.txt`), the PISA data file used, and the outputs. |

`analysis_v1.1/README.md` is the development log kept while the code was written; its status lines describe the state on the day each part was added. The current status is described here.

## Timeline

| Date (China Standard Time) | Event | Record |
| --- | --- | --- |
| 23 Oct 2026 | Protocol v1.0 sealed | `Protocol_2026-10-23/package_manifest.json` |
| 13 Nov 2026 | Amendments v1.1 and v1.2, before the pilot | `protocol_amendment_v1.1.*`, `protocol_amendment_v1.2.*` |
| 13 Nov 2026, 18:09 | Pilot decisions | `analysis_v1.1/pilot_out/pilot_decisions.json` |
| 14 Nov 2026, 19:29 | Freeze: pilot decisions, code and document hashes, software | `analysis_v1.1/freeze_record.json` |
| 14 Nov 2026, 20:15 | Validation started (run once) | `analysis_v1.1/validation_out/validation_started.txt` |
| 15 Nov 2026, 11:26 | Empirical illustrations run under the fixed plan | `analysis_v1.1/illustrations/out/run_record.json` |
| 16 Nov 2026 | Exploratory (post hoc) analyses; family summary | `analysis_v1.1/posthoc/` |
| 17 Nov 2026 | Eligibility and direct-summary check | `analysis_v1.1/posthoc/eligibility_check.R` |
| 1 Dec 2026 | Exact population values of the LCA configurations; analytic two-class illustration (post hoc) | `posthoc/lca_exact_population.py`, `posthoc/two_class_normal_illustration.py` |
| 2 Dec 2026 | Selection and contamination decomposition; two-class figure; matching margins (post hoc) | `posthoc/selection_decomposition.py`, `posthoc/two_class_figure.py`, `posthoc/alignment_margins.py` |
| 8 Dec 2026 | Figure 1 drawn from the prespecified result table | `figures/figure1_permission_by_configuration.py` |

## Where each result in the manuscript comes from

Numbers follow the manuscript submitted to *Behavior Research Methods* (Tables 1 and 2, Figures 1 and 2) and its supplement (Tables S1 to S18; Supplementary Texts S1 and S2).

| Manuscript | File |
| --- | --- |
| Table 1 (reporting policies) | `Protocol_2026-10-23/analysis_specification.json`, `technical_specification.md` |
| Table 2 (pooled results by policy) | `analysis_v1.1/validation_out/results/table_pooled_core.csv`, `table_false_reassurance.csv`, `validation_summary.json` |
| Figure 1 (permission by configuration) | `analysis_v1.1/figures/figure1_permission_by_configuration.py` and its `.png`/`.pdf`, from `validation_out/results/table_configuration_overview.csv` |
| Figure 2 and Table S11 (two-class illustration, post hoc) | `analysis_v1.1/posthoc/two_class_figure.py` (output `figure1_two_class.*`, `two_class_figure.csv`), `posthoc/two_class_normal_illustration.py` |
| Tables S2 and S3 (design) | `Protocol_2026-10-23/analysis_specification.json`, `scenario_design.csv` |
| Population discrepancies, zones, D0 | `Protocol_2026-10-23/LPA_design_truth.json`, `LCA_design_truth.json`, `protocol_amendment_v1.1.json`, `population_truth_verification.json` |
| Table S4 (by model family, post hoc) | `analysis_v1.1/posthoc/family_summary.csv` (from `table_policy_by_configuration.csv`) |
| Table S5 (amendments) | `Protocol_2026-10-23/protocol_amendment_v1.1.*`, `protocol_amendment_v1.2.*` |
| Tables S6, S17 and S18 (empirical illustrations) | `analysis_v1.1/illustrations/illustration_plan.md`, `illustrations/out/` |
| Table S7 and Section 3.1 (pilot) | `analysis_v1.1/pilot_out/pilot_decisions.json`, `pilot_out/boot/` |
| Table S8 and Section 3.1 (configurations; datasets ineligible for hard reporting) | `analysis_v1.1/validation_out/results/table_configuration_overview.csv`; `posthoc/eligibility_check.csv` |
| Table S9 (co-primary comparison) | `validation_out/results/table_pooled_core.csv`, `validation_summary.json` |
| Table S10 and Section 3.3 (population values for C08 and the other LCA configurations, post hoc) | `analysis_v1.1/posthoc/lca_exact_population.py`, `lca_exact_population.csv` |
| Section 3.4 (selection and contamination, post hoc) | `analysis_v1.1/posthoc/selection_decomposition.py`, `selection_decomposition.csv`, `c08_item_discrepancies.csv` |
| Section 2.2 (matching margins, post hoc) | `analysis_v1.1/posthoc/alignment_margins.py`, `alignment_margins.csv` |
| Section 2.3 (weighted summaries equal the fitted parameters, post hoc) | `analysis_v1.1/posthoc/eligibility_check.csv` |
| Table S12 (reproduced-fit check, exploratory) | `analysis_v1.1/posthoc/local_maxima_check.csv` |
| Table S13 (fitted and generating entropy and AvePP, exploratory) | `analysis_v1.1/posthoc/fitted_vs_population_entropy.csv` |
| Table S14 (contrast discrepancy and error, exploratory) | `analysis_v1.1/posthoc/observed_vs_population.csv` |
| Table S15 (stress and control configurations) | `validation_out/results/table_configuration_overview.csv`, `table_policy_by_configuration.csv` |
| Table S16 (tolerance sensitivity) | `validation_out/results/table_tolerance_sensitivity.csv` |
| Secondary accuracy measures | `validation_out/results/table_policy_by_configuration.csv` |

## Reproducing the results

Requirements: R 4.5 or later with mclust (6.1.2 was used), jsonlite and poLCA (1.6.0.2); mvtnorm for the LPA population-truth program. The Python scripts in `posthoc/` and `figures/` need Python 3 with numpy, scipy, pandas and matplotlib, and `alignment_margins.py` also needs pyreadr. Keep `Protocol_2026-10-23/` and `analysis_v1.1/` side by side, because the scripts read `../Protocol_2026-10-23/`. Run everything from inside `analysis_v1.1/`.

1. `Rscript 00_setup_check.R`, then `Rscript tests/run_checks.R`, `Rscript tests/run_checks_fit.R` and `Rscript tests/run_checks_validation.R` (77 checks in total).
2. `Rscript 04_summarize.R` recomputes all result tables in `validation_out/results/` from the stored records, including the bootstrap intervals (a few minutes).
3. Post hoc analyses: `Rscript posthoc/observed_vs_population.R`, `Rscript posthoc/fitted_vs_population_entropy.R` (draws 1,000,000 observations per configuration; several minutes), then `Rscript posthoc/local_maxima_check.R`, `Rscript posthoc/family_summary.R` and `Rscript posthoc/eligibility_check.R`. The Python analyses run in seconds to minutes: `python3 posthoc/lca_exact_population.py`, `python3 posthoc/two_class_normal_illustration.py`, `python3 posthoc/selection_decomposition.py`, `python3 posthoc/two_class_figure.py`, `python3 posthoc/alignment_margins.py` and `python3 figures/figure1_permission_by_configuration.py`; each rewrites its own output files, which should be identical to those deposited.
4. Illustrations: `Rscript 05_run_illustrations.R` (refuses to run if the plan file has changed).
5. Full re-run of the validation: in a copy of the deposit, remove `analysis_v1.1/validation_out/` and run `Rscript 03_run_validation.R` (about 1 CPU hour with four workers; the script refuses to run if any frozen code file differs from its hash in `freeze_record.json`). Results should be identical on the same platform and package versions; small numerical differences are possible on other platforms.

## Checking integrity

`MANIFEST_SHA256.txt` lists the SHA-256 hash of every file in this deposit. On macOS run `shasum -a 256 -c MANIFEST_SHA256.txt` from this folder (on Linux, `sha256sum -c MANIFEST_SHA256.txt`). The code and document hashes recorded at the freeze (`analysis_v1.1/freeze_record.json`, fields `code_sha256` and `document_sha256`) can be checked the same way; all frozen files were deposited unchanged. Files added after the freeze are the post hoc analyses and the figure code listed in the timeline above.

## Terms

The frozen code and result tables call datasets in which hard-group summaries could not be permitted `hard_unavailable` (field `hard_available` is FALSE); the manuscript calls them *ineligible for hard reporting*. The rule is in `hadi_policies()` in `analysis_v1.1/R/hadi_core.R`: at least five modal observations and a posterior weight sum of at least 20 in classes 1 and K, and finite primary discrepancies. Direct reporting (policy P6, and the fallback of every policy) uses the posterior-weighted sample summaries (`thetaW` in `hadi_summaries()`).

## Data

No data were collected from human participants. The simulation data are generated by the code from the seeds in `analysis_specification.json`. The carcinoma data are distributed with the R package poLCA (Agresti, 2002, *Categorical Data Analysis*, 2nd ed.). The PISA 2015 United States data (`analysis_v1.1/illustrations/data/pisaUSA15.rda`) are distributed with the R package tidyLPA (MIT licence) and derive from the OECD PISA 2015 public-use files; see `illustrations/data/README.md`.

## Licence

Code: MIT licence. Documents and data outputs: CC BY 4.0.
