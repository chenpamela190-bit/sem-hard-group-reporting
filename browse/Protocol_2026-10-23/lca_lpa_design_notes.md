# Proposed finite LPA/LCA benchmark design

Status: design advice, not a frozen protocol and not completed validation. Exact population sums below are design truth, not data-selected tolerances or validation outcomes. The parent protocol must approve and freeze the final scenarios once, before fitting validation samples.

## Scope and table

Use eight correctly specified inferential-core configurations per family, followed by four separately labelled misspecification/continuous-latent controls. This is a deliberately varied benchmark, not a factorial design for estimating independent main effects. Do not claim that the table identifies a causal effect of N, J, rarity or separation. Each configuration receives a fixed replication budget; do not replace difficult configurations after inspection.

| Index | K | J | LCA categories | N | Proportions | Shape | LCA logit amplitude | LPA min Mahalanobis separation / sqrt(J) |
|---|---:|---:|---:|---:|---|---|---:|---:|
| 01 | 2 | 6 | 2 | 400 | equal | severity | .65 | .40 |
| 02 | 2 | 12 | 3 | 1200 | .10, .90 | severity | 1.25 | .80 |
| 03 | 3 | 9 | 2 | 800 | equal | pattern | 1.25 | .80 |
| 04 | 3 | 6 | 3 | 400 | .08, .46, .46 | severity | .65 | .40 |
| 05 | 4 | 12 | 2 | 1200 | equal | pattern | .65 | .40 |
| 06 | 4 | 9 | 3 | 800 | .08, .92/3, .92/3, .92/3 | pattern | 1.25 | .80 |
| 07 | 3 | 12 | 3 | 1200 | equal | severity | 2.00 | 1.20 |
| 08 | 4 | 6 | 2 | 400 | .08, .92/3, .92/3, .92/3 | pattern | 2.00 | 1.20 |

LPA core common covariance is I except 03 and 06, where diagonal elements are one and off-diagonal elements .30. Fit EII in the former and EEE in the latter. K and the covariance family are fixed in the inferential core, so class enumeration is not simultaneously being validated. A fixed common covariance family avoids the unrestricted class-specific Gaussian likelihood singularity. Finite-budget EM still does not establish a global optimum.

## Fully specified inputs

Let a_j = -.8 + 1.6(j-1)/(J-1) + .031(j/J)^2, j=1,...,J. The small, fixed asymmetric term prevents artificial exact posterior ties caused by a perfectly symmetric intercept vector. Its motivation is a design check; it was not chosen by optimizing any HADI decision performance. It does not guarantee that estimated samples avoid near ties. The initial symmetric version and this change should remain in the design log.

Severity skeleton: z_k = linspace(-1,1,K), divided by sqrt(mean(z_k^2)), and S_kj=z_k. For nonparallel patterns, the three block signs are:

- K=3: (-1,-1,+1), (-1,+1,-1), (+1,-1,-1).
- K=4: (+1,+1,+1), (+1,-1,-1), (-1,+1,-1), (-1,-1,+1).

Repeat each block J/3 times. Class indices are part of the generating design; they do not come from sorting fitted hard summaries.

Binary LCA: eta_kj = a_j+d S_kj; rho_kj,1 = logistic(eta_kj), rho_kj,0 = 1-rho_kj,1. Fit a local-independence LCA with unrestricted item-response probabilities and fixed K.

Three-category LCA: v=(-1,0,+1), w=(-.25,.50,-.25), and rho_kjc = exp(w_c+v_c eta_kj)/sum_b exp(w_b+v_b eta_kj). Fit as unrestricted nominal categorical responses; a numeric category mean is not used in the HADI audit. The generator produces structured ordered response tendencies but the fitted model does not impose ordinal proportionality.

LPA: let Sigma be the common covariance above; m = min_{k<l} sqrt((S_k-S_l)' Sigma^{-1}(S_k-S_l)). Set mu_k = d sqrt(J) S_k/m, so minimum Mahalanobis separation is exactly d sqrt(J). Generate X|C=k ~ N(mu_k,Sigma). The categorical amplitude is not the same parameter as Gaussian separation and does not claim equal accuracy/information across families. No separate reliability parameter is introduced or confused with mean separation.

The JSON file `proposed_scenario_parameters.json` contains the actual eight LCA response-probability tensors and eight LPA mean/covariance matrices. The Python script independently verifies every probability-vector sum and the stipulated LPA separations.

## Exact LCA population truth

All core spaces contain at most 3^12 = 531,441 patterns, so enumerate every x. For given generating parameters define f_k(x)=product_j rho_kj,xj, F(x)=sum_k pi_k f_k(x), p_k(x)=pi_k f_k(x)/F(x), A(x)=argmax_k p_k(x). Exact ties use the lower fixed class index, with tied probability mass also reported; sensitivity to alternative tie rules is separate. Floating-point near ties must be logged using a declared tolerance, not silently converted to exact ties.

Compute q_k=sum_x F(x)1[A(x)=k] and rho^H_kjc=sum_x F(x)1[A(x)=k]1[x_j=c]/q_k. The weighted population response probabilities equal rho_kjc under the correctly specified generator; weighted prevalence equals pi_k. This gives exact discrepancies, item total variation, selected contrasts, entropy, AvePP and population group sizes. The hard profile is undefined if q_k=0. A zero population assignment region is retained as a representation failure, never replaced by zero discrepancy.

For a *fixed fitted* LCA model, the same algorithm uses its fitted probabilities. This is model-implied characterization. It is not the same as repeated-sampling inference, and it is not proof that the fitted distribution describes the real population.

`LCA_exact_design_truth.json` records exact-sum results for the proposed core. It is intentionally disclosed. It should not be mined to select convenient practical tolerances. For interval error-control experiments a separately labelled mathematical boundary grid may set tolerances relative to known T(F); that tests interval behavior, not an empirically justified substantive cutoff.

Important result of the design check: the rare weak three-class setting (04) has population modal mass approximately .021 for the .08 component. Empty finite-sample modal groups and unavailable results are therefore plausible and must stay in its denominator. Several core scenarios are deliberately difficult; blanket bootstrap validity must not be presumed.

## Four LCA stress/control configurations

C09: base C03 (K3,J9,N800), but introduce disjoint equal-response pair dependence on (1,2),(4,5),(7,8). Define each component density proportional to product_j rho_kj,xj times exp[.7 sum_(a,b) 1(x_a=x_b)]. Its normalizer factors into pair normalizers Z_k,ab=sum_uv rho_kau rho_kbv exp[.7 1(u=v)] and unpaired marginals. Sample the disjoint pairs from the exact normalized tables. Fit the *misspecified* unrestricted local-independence K3 model. The original rho tensor is now a loglinear base, not necessarily the resulting item marginal; compute actual component marginals from normalized pair tables before using them as DGP truths.

C10: K4,J6,N400, pi=(.08,.92/3,.92/3,.92/3), pattern skeleton and d=1.25, three categories. Same pair dependence for (1,2),(3,4),(5,6); fit LI K4. Do not inadvertently use the first six columns of a J9 skeleton: construct the J6 skeleton explicitly.

C11: no discrete generating classes. Let Z~N(0,1), b_j=.7+.6(j-1)/(J-1), J12,N1200. Given Z, generate independent binary responses with P(X_j=1|Z)=logistic(a_j+b_j Z). Fit LI K3.

C12: same continuous Z generator, J9,N800, but probabilities softmax_c[w_c+v_c(a_j+b_jZ)]; fit LI K3. The 80- and 160-point Gauss-Hermite population probability calculations can be compared for integration convergence; unlike the finite-mixture core, the normal integral is numerically approximated.

C09/C10 test how an assignment audit behaves under local-dependence misspecification. Do not treat the generating class parameters as the pseudo-true parameters of a misspecified fitted model. C11/C12 test whether low assignment discrepancy can coexist with a purely continuous latent trait; they have no true discrete class recovery target. Their only honest role is a negative control for any claim that HADI establishes discrete types or model adequacy. Report them separately from interval coverage and false-reassurance estimates for the inferential core.

## Four parallel LPA stress/control configurations

G09: K3,J9,N800 and means/pi from G03, independent Student t5 errors scaled by sqrt(3/5) so each has variance one. Fit Gaussian EEE K3. This changes the generating covariance from G03's correlated covariance to I; document that it is a heavy-tail stress case, not a one-factor matched comparison.

G10: DGP G06 unchanged (common correlation .30), but fit EII K4, so covariance misspecification is explicit.

G11: no discrete classes; J12,N1200, lambda_j=.5+.3(j-1)/(J-1), X_j=lambda_j Z+sqrt(1-lambda_j^2) epsilon_j with all latent variables independent N(0,1); fit EII K3.

G12: same continuous-factor DGP, J9,N800, fit EII K4. These Gaussian factor distributions can also be represented by a single unrestricted Gaussian. Their purpose is to show why apparent EII profiles or low discrepancy cannot establish discrete classes. Do not describe their fitted K as a recovery failure against a true mixture K.

## Tie, scale, truth and comparison cautions

1. Population uncertainty is a design descriptor, never the ground-truth definition of adequacy. Do not calibrate HADI against accuracy < .75 or choose amplitudes to manufacture a desired result.
2. Report posterior entropy and class-specific AvePP, not only minimum AvePP. Full Q plus q determines prevalence discrepancy algebraically, so no additional-information claim is possible for that target.
3. For LPA standardized targets, use a declared scale. A clean simulation truth scale is sqrt(Var_F X_j), but an estimator using an estimated SD must include that scaling in its bootstrap; it cannot hold sample SD fixed while claiming the population-standardized target.
4. Candidate class matching should use generating component parameters only for evaluation and estimated-to-estimated weighted parameters for bootstrap matching. Do not align using hard summaries whose displacement is being tested.
5. An unavailable fit or match is an outcome, not an exclusion. Report both availability and decision error, and include unconditional false-reassurance frequency and conditional precision among issued recommendations.

## Primary software sources consulted

- Linzer & Lewis (2011), *poLCA*, documents the locally independent polytomous mixture model and EM/Newton-Raphson implementation: https://www.jstatsoft.org/article/view/v042i10
- Scrucca et al. (2016), *mclust 5*, documents Gaussian mixture covariance families: https://journal.r-project.org/articles/RJ-2016-021/

These support the model families/software. The particular finite benchmark table and formulas above are proposed study design choices, not claims that existing literature has validated the HADI decisions.
