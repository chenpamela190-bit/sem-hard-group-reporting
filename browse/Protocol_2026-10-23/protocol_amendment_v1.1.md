# Protocol amendment, Version 1.1 (13 November 2026)

Amends Version 1.0 (23 October 2026). Made before any pilot or validation data were generated. `analysis_specification.json` is unchanged and remains the authoritative input for every other setting. Version 1.0 files are kept unmodified.

## Amendment 1: minimum effect for the co-primary claims

Version 1.0 required only that the 97.5% interval for the P4-minus-P3 loss lie below zero. With about 8,000 paired datasets this could be met by a negligible difference. Version 1.1 requires a relative reduction of at least 10%: for each co-primary loss, M = L(P4) − 0.90 L(P3) must have a 97.5% interval wholly below zero. A relative margin was chosen because it can be fixed before the scale of the losses is known.

## Amendment 2: policy-level false reassurance (secondary, descriptive)

Version 1.0 defined false reassurance only for the inferential decision (Evaluation A). Version 1.1 adds, for every reporting policy, the rate of permitting hard summaries in clearly inadequate configurations and the rate of refusing them in clearly adequate configurations. Zones are fixed from design truth at the fixed benchmark tolerances:

| Configuration | D0 | Zone |
|---|---|---|
| G01 | 3.217 | clearly inadequate |
| G02 | 0.994 | boundary |
| G03 | 0.936 | boundary |
| G04 | 8.348 | clearly inadequate |
| G05 | 2.813 | clearly inadequate |
| G06 | 3.275 | clearly inadequate |
| G07 | 0.057 | clearly adequate |
| G08 | 1.322 | clearly inadequate |
| C01 | 5.887 | clearly inadequate |
| C02 | 0.018 | clearly adequate |
| C03 | 0.866 | boundary |
| C04 | 2.964 | clearly inadequate |
| C05 | 2.930 | clearly inadequate |
| C06 | 0.026 | clearly adequate |
| C07 | 0.066 | clearly adequate |
| C08 | 1.444 | clearly inadequate |

Boundary-zone configurations are reported separately. No threshold is attached, and these rates cannot rescue a failed co-primary claim.

## Not changed

Scenarios, seeds, targets, tolerances, policies P0–P6 and P3_plus, fitting and matching rules, interval rules, pilot rules, budgets, release screens and stopping rules.

## To verify

- The 10% margin is a judgment made by the authors before data generation; it has no external source.
- D0 values above were computed from `LPA_design_truth.json` and `LCA_design_truth.json`, taking `target_S` in the order prevalence, profile, contrast. The analysis code must reproduce them.
