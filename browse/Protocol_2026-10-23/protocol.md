# HADI prospective analysis protocol

Version 1.0 dated 23 October 2026. Status: design specified before the new pilot and validation fits; not publicly preregistered. Earlier HADI analyses and the disclosed population-design calculations are development material. No fitted validation performance is reported here.

## Primary question and contribution test

Does a purpose-specific HADI audit distinguish when modal groups preserve specified component descriptions, with acceptable uncertainty and availability, and does its reporting policy reduce incorrect descriptions relative to conventional classification-quality rules?

The study has two primary evaluations. Evaluation A tests inference about a population assignment discrepancy. Evaluation B tests the consequences of reporting decisions against generating component parameters. The latter is essential: accurately calculating HADI, or detecting a discrepancy defined by HADI itself, is not sufficient evidence of practical contribution. Classification accuracy is recorded only as context. The design follows the separation of aims, generators, estimands, methods and performance measures described by Morris et al. (2019).

The validated scope sought is prevalence, fitting-indicator profiles and prespecified class contrasts in complete-data LPA/LCA. Individual referral, external-variable regression, networks, missing-data estimation and population class existence are outside this study. Direct component reporting is a reference solution that avoids substituting hard groups for components by construction. HADI is not required or expected to outperform that reference; its value concerns reports that also present or use modal groups.

## Independently defined population targets

Under each correctly specified generating mixture, calculate the true posterior function and its modal rule from the known generating parameters. The population discrepancy is the modal-group prevalence minus the true mixing proportion, or the modal-group indicator summary minus its true component summary. Weighted population summaries equal the component parameters in these generators. LPA differences use the population SD of the relevant indicator. The estimator uses the sample SD and recomputes that SD in each resample. LCA uses response probabilities, never arbitrary numeric category means.

The primary signed set S contains three quantities: the prevalence discrepancy for component 1; its profile discrepancy on item 1; and the assignment-induced change in the oriented component-K-versus-component-1 contrast on item 1. For LCA, the profile and contrast refer to the prespecified highest-labelled response category. Orientation is fixed by the generating profile template and stored in the design file. All classes, indicators, probability cells and item total-variation discrepancies remain descriptive secondary outputs. Their number does not enlarge the primary inferential target set.

Let T_s denote each true population discrepancy and let D0 be the maximum of |T_s| divided by its specified tolerance over S. Adequacy means D0 < 1; inadequacy means D0 > 1; exact boundary means D0 = 1. Undefined population targets form a separate not-assessable state. These truths are calculated from the generator, not from an observed HADI value, entropy threshold or fitted validation result.

For Evaluation A, set the primary contrast tolerance to lambda times its known absolute population discrepancy, with lambda = 0.8, 1 and 1.25. Set each nuisance-target tolerance to the greater of its fixed benchmark tolerance and four times its absolute population discrepancy. This creates outside, boundary and inside cases controlled by the same primary contrast, without additional fits. It is a mathematical boundary experiment, explicitly using design truth; these tolerances are not substantive recommendations. Oracle precision must resolve the contrast and boundary to within 0.1% of the smallest contrast tolerance. Otherwise the configuration is numerically unresolved and the inference claim is withheld rather than moving the boundary after fitting.

For Evaluation B, use fixed benchmark tolerances: .02 for prevalence, .10 population-SD units for continuous profile or contrast differences, and .05 probability units for categorical profiles or contrasts. Repeat descriptively at 0.5 and 2 times these tolerances. These are sensitivity benchmarks, not general Low/Moderate/High cutoffs.

## LPA and LCA benchmark design

The design comprises 24 configurations: eight correctly specified generators and four stress/control generators for each family. Each receives 500 independently seeded datasets, totalling 12,000. The eight paired base designs cover K = 2–4, J = 6/9/12 and N = 400/800/1,200, balanced or rare components, and severity or nonparallel profiles. Their complete matrices are supplied in analysis_specification.json. The design is a varied benchmark, not a factorial experiment estimating independent effects of N, J, separation or reliability.

{{table:core}}

Gaussian core models use the correct fixed K and common covariance family: spherical EII except G03/G06, which use common full covariance EEE with correlation .30. The Gaussian signal is minimum Mahalanobis separation divided by square root J. LCA core models fit the correct K and unrestricted locally independent binary or three-category response probabilities. Their signal is a logit/softmax amplitude, not the same scale as Gaussian separation. No separate reliability manipulation is claimed. These model families are described by Scrucca et al. (2016) and Linzer and Lewis (2011).

The LPA stress cases are transformed heavy-tailed errors, incorrect spherical covariance, and two continuous-factor controls. The LCA stress cases are two local-dependence generators and two continuous-trait controls. Their exact definitions appear in the technical specification. They assess representation sensitivity and the limits of reassuring discrepancies. They do not enter the correctly specified class-specific coverage claim. Wrong-K enumeration is not a further required experiment for this fixed study.

Full nested inference is evaluated in G01, G02, G03, G08, C01, C02, C03 and C08. This fixed subset includes K = 2/3/4, rarity, continuous covariance variation, and binary/polytomous indicators. All other configurations receive the basic audit. Population integration is used to establish known-generating design truth; no unbudgeted integration for every fitted model is required. Inference is not declared validated across untested configurations.

## Estimation and decision procedures

Use maximum-likelihood EM with a maximum of 2,000 iterations and likelihood tolerance 10^-9. Each fitting call retains the best finite admissible candidate among five or ten starts, selected once by the pilot rule. Gaussian candidates use hierarchical initialization plus random-centre partitions; LCA candidates use seeded random positive responsibilities. The ten-start sequence contains the five-start sequence as its prefix. Record successful starts, best-likelihood replication and likelihood spread. No global-optimum claim is made.

The technical specification fixes admissibility, matching distances, component-mass checks and numerical checks. The benchmark assumes externally anchored component identities for the fixed component 1 and K questions. True-parameter alignment supplies this idealised correspondence equally to all policies and is also used for scoring; numerical generating values, latent memberships and population discrepancies are not policy predictors. Consequently, this experiment does not validate discovering which applied classes correspond to these names. That additional source of uncertainty must be disclosed when transferring the rule to an application. Bootstrap matching compares estimated weighted profiles with the original fitted profiles. Ambiguous matches, empty required groups and unsuccessful fits remain recorded outcomes.

For uncertainty, use nonparametric resampling of independent observations in this simulation, refit the entire fixed model and recompute all three signed targets. Use one nested family of empirical percentile intervals: 90% for each target's equivalence assessment and 95% for the primary contrast's inadequacy assessment. This is a candidate procedure to be tested, not a claim that percentile bootstrap coverage is already valid for mixtures. The correspondence of a valid 90% interval and two one-sided equivalence tests is described by Lakens (2017).

Failed bootstrap fits are not silently discarded. Keep the planned B denominator and use worst-case missing-value envelopes for percentile endpoints, as specified in the supplement. Infinite required endpoints produce unavailable inference. This conservative computational safeguard is part of the evaluated algorithm, not a proof of statistical validity.

The inferential decision is adequate only when all three valid 90% intervals lie strictly inside their tolerances. It is inadequate only when the primary contrast's 95% interval lies wholly outside its tolerance. Other defined cases are indeterminate; failed identification or numerical prerequisites are unavailable. There is no confirmatory search for any failing cell across the full matrix and no extreme Bonferroni percentile quantiles with an insufficient bootstrap budget.

## Reporting policies compared on the same data

{{table:policies}}

All thresholds are fixed experimental comparison rules. They are not endorsed as substantive standards. P3 explicitly gives an existing-posterior-summary approach access to the prevalence discrepancy already determined by the full posterior matrix. P4 versus P3 compares complete reporting policies. P3_plus adds only the profile and contrast checks to P3, providing a secondary ablation that can assess their incremental information without new fitting. Neither comparison claims novel prevalence information. Each permission decision switches the complete reported summary vector between hard and direct fitted summaries; hybrid prevalence vectors are not formed. Unavailable or indeterminate P5 decisions fall back to direct reporting if a fitted model is available. If no admissible model exists, the policy returns no report, which is counted separately.

## Performance measures and denominators

Evaluation A reports, separately for each of the eight inference configurations and each lambda: false reassurance, erroneous inadequacy, adequate/inadequate decision rates, indeterminate rate, unavailable rate and bootstrap failure frequency. False reassurance is an adequate decision when D0 is at least one; erroneous inadequacy is an inadequate decision when D0 is at most one. Exact-boundary cases enter both null error evaluations. Use all 500 attempted datasets as each scenario's decision denominator. Unavailable inference is abstention, not success and not an exclusion.

Report 90% coverage for each of the three population targets and 95% coverage for the primary contrast among returned intervals, with their denominators. Also report the unconditional frequency of returning a covering interval and the no-interval rate. Conditional error among affirmative adequacy decisions is secondary and undefined if no adequacy decisions occur. It depends on the benchmark mix and is not a portable probability for an individual applied study.

Evaluation B uses the true oriented component contrast c0. For LPA, cR is the oriented reported mean difference divided by the dataset SD of item 1; c0 is the oriented generating mean difference divided by its population SD. Both are dimensionless. For LCA, both are differences in the highest-labelled category probability. Each reported contrast is scored by squared error against c0 and by incorrect interpretation of whether cR exceeds a reporting margin. Use margins c0 ± .05 for LPA and c0 ± .025 for LCA; fixed margins .50 and .20 respectively are secondary. These near-truth margin tasks are declared mathematical reporting experiments, not empirical clinical cutpoints. A wrong interpretation is not called a false-positive significance test. Also report full prevalence/profile errors, permission to report modal groups, fallback and no-report frequencies.

Conditional reporting risks use the number of reports actually issued; unconditional wrong-report counts use all attempts and are displayed with no-report frequencies. Squared-error comparisons use common reportable datasets for the policy pair and show that denominator. No-report outputs are not imputed as correct estimates. No invented cost for direct component reporting is introduced to make HADI appear superior.

For P4 versus P3, predeclare pooled paired differences in wrong-interpretation loss and contrast squared error, with equal weight for the 16 correctly specified configurations. Average the two near-truth margin losses within each dataset before pooling. Report configuration-specific estimates and stratified paired-bootstrap 95% intervals, with 2,000 resamples within configuration. These quantify Monte Carlo uncertainty for this fixed benchmark, not generalization to all research settings. P5 comparisons are secondary and confined to its eight configurations. Stress cases are reported separately.

An outcome-specific improvement claim requires its 97.5% interval for P4 minus P3 loss to lie wholly below zero. Joint superiority requires this result for both co-primary outcomes. An interval crossing zero does not demonstrate absence of harm; report the other outcome and any mixed evidence fully. The secondary P3_plus comparison cannot rescue a failed co-primary claim. If the rule almost never permits modal reporting, low error alone is not called an informative diagnostic benefit. Report the permission-risk tradeoff without selecting a favourable threshold afterwards.

## Fixed pilot and validation budgets

{{table:budget}}

The pilot uses 12 separate configurations at 25 datasets each, with smaller N and signal multiplied by .85 relative to their base templates. They are development data and cannot enter validation estimates. On 20 designated pilot datasets, generate a maximum of 999 bootstrap refits once. Compare the 199-, 499- and 999-prefix outputs. Choose 199 or 499 only if all required endpoints differ from the 999-reference endpoints by at most .10 of their fixed target tolerance on at least 18 of the 20 designated datasets. If neither passes, choose 999 only if at least 18 reference datasets return finite endpoints. Otherwise withhold inferential release. Choose five starts only if at least 95% of all 300 pilot datasets meet the likelihood and target-stability checks specified in the technical supplement; otherwise use ten if at least 95% have admissible ten-start fits. If that also fails, withhold inference. These are computational choices; no pilot search for favourable error or benefit rates is permitted. The same resample fits serve all targets, tolerances and comparisons.

The pilot has a cap of 12 CPU hours. Validation has a total cap of 120 CPU hours, no more than four workers, and a 72-hour elapsed-time guard. These are resource limits, not scientific standards. Before validation, a conservative runtime projection determines whether nested inference is feasible. If it exceeds the fixed cap, retain the basic 12,000-dataset audit study and withhold inferential release; do not begin a large nested run expecting to reduce replications after seeing its results. No external paid computing is assumed.

## Validation screens and stopping rules

For every nested configuration, the boundary/outside false-adequacy count and inside/boundary erroneous-inadequacy count must each be no greater than 37 of 500; unavailable inference must be no greater than 25 of 500. For m returned intervals, 90% coverage count must be at least ceiling[.90m − 2.5 square root(.09m)], and primary 95% coverage count at least ceiling[.95m − 2.5 square root(.0475m)]. At m = 500 these are 434 and 463. Report the exact binomial intervals and actual frequencies.

These are operational Monte Carlo screening allowances around nominal levels, not proof of strict finite-sample 5% control. At 500 replications, SE is approximately .010 for a 5% frequency and at most .022 near 50%. Every prespecified nested configuration must pass for the corresponding blanket release statement. Passing error screens through near-total indeterminacy does not establish usefulness; adequate-decision rates and reporting benefit remain separate results.

Before any validation sampling/fitting, save the pilot decisions, oracle-precision checks, selected starts/B, code and design hashes, and runtime projection. After that freeze, do not tune methods or replace difficult scenarios. If the fixed validation fails, report the failure and withhold the unsupported claim. A favourable domain selected retrospectively is exploratory. A changed method requires fresh validation and an explicit new-study decision; it is not another automatic revision cycle.

Pause on a genuine implementation error, record its scope and rerun all affected configurations with the same seeds. Do not count an unresolved numerical target or interrupted run as a favourable result. If the resource guard interrupts validation, report the prespecified study as incomplete and withhold release; do not rebrand a convenient partial subset as completed confirmation.

The finite empirical package is one LPA and one LCA illustration selected by authorization/open-access status, interpretable indicators and reproducibility, not by large HADI values. A small discrepancy is retained if that is what the eligible data show. No new reporting review, network extension or external-regression project is required. Completion means executing this fixed plan and writing its results, including negative results, rather than continuing until HADI appears successful.

## References

Lakens, D. (2017). Equivalence tests: A practical primer for t tests, correlations, and meta-analyses. Social Psychological and Personality Science, 8(4), 355–362. https://doi.org/10.1177/1948550617697177

Linzer, D. A., & Lewis, J. B. (2011). poLCA: An R package for polytomous variable latent class analysis. Journal of Statistical Software, 42(10), 1–29. https://doi.org/10.18637/jss.v042.i10

Morris, T. P., White, I. R., & Crowther, M. J. (2019). Using simulation studies to evaluate statistical methods. Statistics in Medicine, 38(11), 2074–2102. https://doi.org/10.1002/sim.8086

Scrucca, L., Fop, M., Murphy, T. B., & Raftery, A. E. (2016). mclust 5: Clustering, classification and density estimation using Gaussian finite mixture models. The R Journal, 8(1), 289–317. https://doi.org/10.32614/RJ-2016-021
