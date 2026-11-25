# HADI prospective protocol package

Dated 23 October 2026. This package completes the design stage for the next HADI study. It preserves continuous LPA and categorical LCA, while tying each claim to a specified target and test. It is not a completed validation study, a public preregistration, or a submission-ready results manuscript.

Read HADI_Prospective_Analysis_Protocol.docx first. HADI_Technical_Specification.docx provides exact generators, fitting and failure rules, bootstrap calculations, seeds and computing gates. The corresponding Markdown files are editable sources. analysis_specification.json is the authoritative numeric input, with scenario_design.csv and pilot_design.csv as compact schedules.

The primary design contains 24 configurations and 500 attempted datasets each, totalling 12,000. Eight fixed configurations (4,000 datasets) receive nested bootstrap validation only if the separate 300-dataset pilot and conservative runtime projection permit it. The pilot cap is 12 CPU hours; validation cap 120 CPU hours and 72 elapsed hours. Resources are proposed limits, not measured runtime promises. B is selected once from 199/499/999. A failed feasibility check withholds inference rather than automatically launching further redesigns.

## What has been verified

verify_protocol.py passed 448 deterministic checks, including dimensions, proportions, covariance validity, seed separation, target identities, numerical precision, budgets, coverage-screen arithmetic and failed-bootstrap endpoint rules. verification_report.json records the checks and source hashes.

verify_population_truth.py independently reproduced all 8 LCA exact-summation targets (largest difference 6.67e-14, tolerance 1e-10) and checked all 8 Gaussian targets against 200,000 known-parameter draws per configuration (largest difference 3.624 Monte Carlo SE, prespecified limit 5). population_truth_verification.json records results and hashes. These are design-truth checks; no pilot or fitted validation performance was generated. They do not establish HADI's utility or bootstrap validity.

The two Word documents were rendered with the bundled document renderer and every final page visually inspected. Rendered PNG/PDF intermediates are excluded from the delivery ZIP.

## Reproduce the design checks

Use Python3 with numpy. From this folder run `python3 verify_protocol.py` and `python3 verify_population_truth.py`. The latter generates numerical-check draws only and never fits a mixture. The reference Gaussian integration program is `Rscript lpa_population_truth.R`; it needs jsonlite and mvtnorm. Its default path is the script's own folder. Check installed package versions before running the pilot; poLCA was absent in the inspected environment.

To reconstruct inputs, create_scenario_parameters.py generates the original numeric templates and categorical exact sums; finalize_design.py applies the disclosed final stress modifications and pilot specification. These programs do not fit validation data. LPA_design_truth.json is produced by lpa_population_truth.R. add_primary_truth_targets.py assembles LCA_design_truth.json by adding the declared primary targets to the saved categorical exact sums and is independently verified. The final specification supersedes the explicitly labelled proposed_scenario_parameters.json input template. All actual pilot Gaussian signal metadata reflect the .85 multiplier.

To rebuild Word files use Python3 with python-docx and lxml, and run `python3 build_protocol_documents.py`. document_style.py and docx_math.py are local, portable helpers. The source documents contain native editable Word equations. Rendering requires a separate compatible Word/LibreOffice or the Codex document renderer; rebuilds must be rendered and checked again.

## Interpretation limits and completion rule

Evaluation A tests population discrepancy inference. Evaluation B independently tests reported contrasts against generating component truth. P4 versus P3 compares complete policies; P3_plus is the secondary incremental-gate ablation. Always-direct reporting is retained as a reference without inventing a cost that favours HADI.

The experiment assumes idealised component correspondence shared by all policies. It does not validate discovering class labels in applications. Fixed tolerances and truth-relative reporting margins are mathematical benchmarks, not universal or clinical cutoffs. The percentile bootstrap and matching gates are candidates being evaluated, not proven methods. Failed fits and unavailable outputs remain outcomes. The matching, interpretation and other scope limits are detailed in protocol_interpretation_note.md.

Next implementation work is to build and check the analysis runner, execute the single bounded pilot, record actual software versions/starts/B/runtime and code hashes, then freeze before any validation sampling. This design package deliberately contains no invented pilot decisions or validation results. After the fixed validation, report supported, mixed or negative findings and complete the two prespecified empirical illustrations. Do not repeat the study until HADI looks successful. Journal selection follows those results.
