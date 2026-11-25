# Implementation notes (pre-pilot, 13 November 2026)

These notes record every point where the code had to interpret the protocol or technical specification, the findings made while building the code, and one deviation. Nothing here is a pilot or validation result.

## A. Interpretations made in the code

1. **Alignment of the original fit to generating identities.** The specification says alignment is supplied by generating identities but gives no formula. The code chooses the permutation that minimises the same profile distance used for bootstrap matching (LPA: mean squared mean difference divided by the sample SD squared; LCA: mean over items of summed squared differences of square-root probabilities), computed between fitted and generating parameters. No gate is applied; the best-to-second-best ratio is stored.
2. **Starts rule.** "Choose five only if at least 285 of 300 ..." is read as: at least 285 datasets each satisfy all three conditions (admissible five- and ten-start fits; log-likelihood gain per observation at most 1e-6; all three target changes at most .02 times the fixed tolerance). A dataset with an undefined target under either start count is counted as not satisfying the rule.
3. **Matching gate.** "Maximum square root matched cost divided by the original minimum pair-profile distance" is computed as the largest per-component square-root matched cost divided by the smallest square-root cost between two components of the original aligned fit.
4. **Runtime projection.** Model subtypes are EII, EEE, LCA with two categories and LCA with three categories. For each subtype the rate is the larger of the 95th percentiles (inverse-CDF) of normalised ten-start CPU time among original pilot fits and among pilot bootstrap refits. Non-fitting overhead is the mean per original dataset times 12,000 plus the mean per bootstrap refit times the number of bootstrap calls. The sum is doubled.
5. **LPA starts.** Start 1 is the mclust default hierarchical partition (`hc`, then `hclass`). Starts 2 onward draw K observations as centres and assign every observation to its nearest centre (Euclidean). EM is `mclust::me` with relative tolerance 1e-9 and at most 2,000 iterations; mclust reports non-convergence through a non-zero return code.
6. **LCA estimation.** A local-independence EM written for this study, run on unique response patterns with counts (identical to running on rows). Convergence uses |change in log-likelihood| / (1 + |log-likelihood|) < 1e-9, the same form as mclust. It reproduces the poLCA maximum log-likelihood on test data (`tests/run_checks_fit.R`). poLCA itself is not used for the study fits because it cannot start from responsibilities and drops unobserved categories.
7. **Bootstrap task size.** Pilot bootstrap refits are saved in blocks of 37 so that an interrupted run can resume.

8. **Direct fitted summaries.** Where a policy falls back to direct reporting, the reported values are the posterior-weighted summaries of the fitted model. These equal the fitted parameters at the EM fixed point; the largest difference is stored for every dataset (`fixed_point_diff`).
9. **Scenarios without true classes (G11, G12, C11, C12).** Components are ordered by the fitted value of the target summary (item 1; highest category for LCA), lowest first; orientation is +1. No truth score is computed.
10. **Full description errors.** Prevalence error is the mean absolute error over all classes. Profile error is the root mean squared error over all class-by-indicator cells (LPA in population-SD units; LCA over all response-probability cells). If a hard group is empty, the hard profile error is recorded as unavailable.
11. **Monte Carlo intervals.** Losses are resampled among reportable datasets within configuration; permission, false-reassurance and refusal rates are resampled among all 500 attempted datasets within configuration. 2,000 resamples, seed 20261113, inverse-CDF percentiles.
12. **G09 generator.** Errors are independent t5 variables scaled to unit variance, multiplied by the Cholesky factor of the base covariance (X = mu + E R with R'R = Sigma), which is the specified X = mu + L z.
13. **Policy P5 and Evaluation A are not run**, because the pilot rule withheld the inferential extension.

## B. Findings from building the code (decided before the pilot)

1. **LCA starting values.** The specified start (random positive responsibilities) makes all candidate starts begin near the same point. In scenario C04 (rare class, weak signal) ten such starts missed a higher maximum in 3 of 8 test datasets (shortfalls 1.84, 0.25 and under 0.01 log-likelihood units); ten starts from random response probabilities missed none. In C01, C05, C06 and C08 both start types agreed in all 8 datasets. The five-versus-ten comparison in the pilot cannot detect this, because both share the weakness. The code supports both (`ctrl$lca_start`). **Decided 13 November 2026 (amendment v1.2): random response probabilities with equal starting weights are used.** Test datasets used check seeds (data seed base + 20000 r + 7), not validation seeds.
2. **Outlook for the inferential extension (development test only, 2 replications per pilot configuration, 20 refits).** Bootstrap refits often failed the matching gates in weakly separated configurations (PG01, PG03, PC01), which makes interval endpoints infinite, and the conservative runtime projection was far above the 120 CPU-hour cap. Under the protocol's own rules this would withhold the inferential extension. This is an expectation, not a pilot decision. **Decided 13 November 2026: the design is kept unchanged; if the pilot rules withhold the inferential extension, that outcome is reported.**

## C. Deviation to disclose

While testing the fitting code on 13 November 2026, validation replication 1 was generated and fitted for six scenarios (G01, G03, G06, C02, C03, C04), each as a single dataset with its protocol seed. Viewed: log-likelihoods, iteration counts, alignment, mixing proportions and the three target values; for G03 also fitted means and four bootstrap matches. No policy outcome, loss or error rate was computed. This breaks the rule that no validation data are fitted before the freeze. Remedy, approved by the author on 13 November 2026 (amendment v1.2): number validation replications 2 to 501 in all 24 scenarios, so that no dataset seen during testing enters the validation. Seed blocks remain disjoint (20000 x 501 is below the 20,000,000 spacing between scenarios).

The developer test of the pilot driver used pilot replications 1 and 2 (and 20 refits for replication 1 of four configurations). Pilot data are development-only and the real run recomputes these deterministically.

## D. Pilot outcome (13 November 2026, run once on the author's computer)

300 of 300 datasets and 20 of 20 bootstrap sets completed in 0.97 CPU hours. Starts: ten (the five-start rule was met in 260 datasets; 285 required). Bootstrap size: none selected; finite reference endpoints in 5 of 20 designated datasets (18 required), so the inferential extension is withheld by the pilot rule. Projected CPU hours: 6.2 for the basic study. Details: `pilot_out/pilot_decisions.json`.

## E. Developer test of the validation code (13 November 2026, before the freeze)

The validation and summary code was run end to end on check replications 601 to 606 of every configuration (144 datasets; these seeds are outside the validation range 2 to 501). The printed summary of that test was seen by the developer. No design, rule, tolerance or scoring choice was changed afterwards; the only later edits were a dry-run switch, the check-before-freeze step and documentation. Six datasets per configuration cannot indicate the study result.
