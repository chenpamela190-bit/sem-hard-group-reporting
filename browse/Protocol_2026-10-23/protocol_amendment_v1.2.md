# Protocol amendment, Version 1.2 (13 November 2026)

Amends Version 1.1. Made before the pilot. `analysis_specification.json` is unchanged. Earlier versions are kept unmodified.

## Amendment 3: LCA starting values

LCA candidate starts now use seeded random response probabilities with equal class weights. Version 1.0 specified random positive responsibilities. In code testing on scenario C04 (check seeds, not validation seeds), ten random-responsibility starts missed a higher log-likelihood maximum in 3 of 8 datasets; ten random-probability starts missed none. The number of starts, the prefix property, and the convergence and admissibility rules are unchanged.

## Amendment 4: validation replications 2 to 501 (deviation disclosed)

During code testing on 13 November 2026, validation replication 1 of six configurations (G01, G03, G06, C02, C03, C04) was generated and fitted once each with its protocol seed. Viewed: log-likelihoods, iteration counts, alignment, mixing proportions and the three target values; for G03 also fitted means and four bootstrap matches. No policy outcome, loss, error rate or interval decision was computed. To keep every dataset seen in testing out of the validation, all 24 configurations use replications 2 to 501. The seed formula is unchanged and seed ranges stay disjoint.

## Decision recorded

The design is otherwise unchanged. A development test suggested that the pilot rules may withhold the inferential extension (frequent bootstrap matching failures in weakly separated configurations; projected run time above the cap). If so, that outcome is reported and the study proceeds with the basic audit and the policy comparison.

## To verify

- The technical specification (Version 1.0) still describes random-responsibility starts and replications 1 to 500; this amendment supersedes those two statements.
- The validation driver must use `hadi_validation_replications()` (2:501).
