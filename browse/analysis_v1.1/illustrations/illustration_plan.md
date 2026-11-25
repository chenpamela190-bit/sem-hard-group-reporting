# Empirical illustrations: analysis plan

Written 15 November 2026, before either dataset was analysed with any audit quantity. Only the size, variable names, coding and missing-value counts of the two datasets were inspected. The validation results were already known when this plan was written.

## Purpose and limits

The illustrations show how the assignment audit is computed and reported on real data, and what each reporting policy would decide. Real data have no known component truth, so the illustrations cannot show whether any policy is correct. Both datasets are reported whatever they show.

## Datasets (selected for open access, interpretable indicators and a reproducible source; not for the size of any discrepancy)

| | LCA illustration | LPA illustration |
|---|---|---|
| Dataset | `carcinoma`, R package poLCA | `pisaUSA15`, R package tidyLPA |
| Content | Seven pathologists' yes/no ratings of 118 slides for carcinoma of the uterine cervix (Agresti, 2002, Table 13.1) | Composite questionnaire scores of United States students in PISA 2015 |
| Indicators | A to G, binary (recoded 0 = no, 1 = yes) | `broad_interest`, `enjoyment`, `self_efficacy` |
| Cases | All 118; no missing values | Complete cases on the three indicators: 5,375 of 5,712 |
| Documented analysis | The package documentation replicates Agresti's 2-, 3- and 4-class models | The package's main example fits 3 profiles with equal variances and zero covariances |

Complete cases are used for `pisaUSA15` because the framework assumes complete indicators; the package example instead imputes and uses the first 100 rows.

## Models

- **LCA:** unrestricted local-independence LCA with K = 2, 3 and 4. The audited model is the one with the lowest BIC among these three; BIC values of all three are reported. The choice does not use any audit quantity.
- **LPA:** K = 3 with equal variances and zero covariances (mclust model EEI), fixed as in the package example. EEI is a common-covariance model but was not one of the two covariance families in the simulation (EII, EEE); this is stated as a limitation.
- **Estimation:** the frozen study code (`R/hadi_fit.R`), ten starts, the same convergence and admissibility rules as the validation. Fit seed 20261115.

## Component labels and targets

There is no generating identity. Components are ordered by the fitted value of the target summary on the first listed indicator (LCA: probability of "yes" for pathologist A; LPA: mean of `broad_interest`), lowest first. Class 1 is the lowest and class K the highest.

The primary set is the same as in the simulation: the prevalence discrepancy of class 1, the profile discrepancy of class 1 on the first indicator, and the change in the contrast between class K and class 1 on the first indicator (orientation +1). The full discrepancy matrix for all classes and indicators is reported descriptively.

Tolerances are the simulation's benchmark conventions (.02 prevalence; .10 SD for LPA; .05 probability for LCA). They are not substantive tolerances for these datasets.

## Reported quantities

1. Fit: log-likelihood, BIC, admissible starts, whether the best log-likelihood was reached twice.
2. Classification summaries: normalised entropy, class-specific AvePP, the matrix of mean posterior probabilities by assigned class.
3. Hard and posterior-weighted prevalences and profiles, and their differences (LPA differences also in sample-SD units).
4. The three primary observed discrepancies and whether each is within tolerance.
5. The decision of policies P1, P2, P3, P4 and P3+.
6. **Model-implied discrepancies:** the same three discrepancies computed for the fitted model treated as the population. LCA: exact enumeration of the 128 response patterns. LPA: 2,000,000 simulated observations from the fitted mixture (seed 20261116), with a Monte Carlo standard error from 20 batches. This shows how far the observed discrepancy is from what the fitted model implies for a very large sample. It is not a population truth for the real data.

## Not done

No intervals, no bootstrap, no significance tests, no accuracy scores, no additional datasets, no change of model after seeing results.

## Limits to state in the paper

`carcinoma` is small (N = 118). `pisaUSA15` indicators are bounded composite scores with a limited number of distinct values, so within-class normality is an approximation. The documented LPA analysis is a software example and not a substantive study.
