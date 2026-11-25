#!/usr/bin/env python3
"""Independently verify the prospective HADI specification without fitting models.

Uses only saved parameters, saved deterministic population calculations, and
small synthetic decision examples. No data are sampled and no validation
performance is estimated. Run with the bundled Python and NumPy runtime.
"""

from __future__ import annotations

import argparse
import hashlib
import json
import math
from pathlib import Path
import sys
from datetime import datetime, timezone

import numpy as np


CHECKS: list[dict] = []


def check(name: str, condition: bool, detail=None) -> None:
    item = {"name": name, "passed": bool(condition)}
    if detail is not None:
        item["detail"] = detail
    CHECKS.append(item)


def close(a, b, atol=1e-10, rtol=1e-10) -> bool:
    try:
        return bool(np.allclose(np.asarray(a, dtype=float),
                                np.asarray(b, dtype=float), atol=atol,
                                rtol=rtol, equal_nan=False))
    except (TypeError, ValueError):
        return False


def finite(a) -> bool:
    return bool(np.all(np.isfinite(np.asarray(a, dtype=float))))


def sha256(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def inverse_cdf_type1(values, probability: float) -> float:
    """Order statistic at ceil(n*p); no interpolation or random sampling."""
    values = sorted(float(x) for x in values)
    if not values or not 0 <= probability <= 1:
        raise ValueError("A nonempty sample and probability in [0,1] are required")
    return values[max(1, math.ceil(len(values) * probability)) - 1]


def endpoint_envelope(successful, planned_B: int, confidence: float):
    """Worst-case percentile endpoints, retaining every planned bootstrap slot."""
    missing = planned_B - len(successful)
    if missing < 0 or not 0 < confidence < 1:
        raise ValueError("Invalid planned denominator or confidence level")
    # Express declared nominal tails (.05/.025), rather than let subtraction
    # turn an exact order-statistic boundary into the next rank (e.g. B=40).
    alpha = round((1 - confidence) / 2, 15)
    lower = inverse_cdf_type1(list(successful) + [-math.inf] * missing, alpha)
    upper = inverse_cdf_type1(list(successful) + [math.inf] * missing, 1-alpha)
    return lower, upper


def verdict(intervals90, primary95, tolerances, prerequisites=True):
    if not prerequisites or len(intervals90) != len(tolerances):
        return "unavailable"
    endpoints = [x for pair in intervals90 for x in pair] + list(primary95)
    if not finite(endpoints):
        return "unavailable"
    if any(lo > hi for lo, hi in intervals90) or primary95[0] > primary95[1]:
        return "unavailable"
    if all(-t < lo and hi < t for (lo, hi), t in zip(intervals90, tolerances)):
        return "adequate"
    if primary95[0] > tolerances[2] or primary95[1] < -tolerances[2]:
        return "inadequate"
    return "indeterminate"


def check_parameters(s, prefix):
    sid = prefix + s["id"]
    k, j = s["K"], s["J"]
    check(sid + ": integer dimensions", isinstance(k, int) and 2 <= k <= 4
          and isinstance(j, int) and j > 0 and isinstance(s["N"], int)
          and s["N"] > 0)
    if "pi" in s:
        pi = np.asarray(s["pi"], dtype=float)
        check(sid + ": mixing probabilities", pi.shape == (k,) and finite(pi)
              and bool(np.all(pi > 0)) and close(pi.sum(), 1))
    if "means" in s:
        means = np.asarray(s["means"], dtype=float)
        cov = np.asarray(s["common_covariance"], dtype=float)
        check(sid + ": mean/covariance dimensions", means.shape == (k, j)
              and cov.shape == (j, j) and finite(means) and finite(cov))
        check(sid + ": positive-definite covariance", close(cov, cov.T)
              and float(np.linalg.eigvalsh(cov).min()) > 0)
        inv = np.linalg.inv(cov)
        actual_signal = min(math.sqrt(float((means[a]-means[b]) @ inv @
                               (means[a]-means[b])) / j)
                            for a in range(k) for b in range(a))
        declared = s["minimum_mahalanobis_separation_per_sqrt_J"]
        check(sid + ": actual Gaussian signal matches metadata",
              close(actual_signal, declared),
              {"actual": actual_signal, "declared": declared})
    if "response_probabilities" in s:
        c = s["categories"]
        response = np.asarray(s["response_probabilities"], dtype=float)
        check(sid + ": categorical probability tensor", response.shape == (k, j, c)
              and finite(response) and bool(np.all((response >= 0) & (response <= 1)))
              and close(response.sum(axis=2), 1))
        if "skeleton" in s:
            check(sid + ": categorical profile dimensions",
                  np.asarray(s["skeleton"]).shape == (k, j)
                  and len(s["item_intercept"]) == j)
    if "pair_tables" in s:
        c = s["categories"]
        actual = np.asarray(s["actual_component_marginals"], dtype=float)
        check(sid + ": local-dependence marginal tensor",
              actual.shape == (k, j, c) and close(actual.sum(axis=2), 1))
        seen = set()
        for number, pair in enumerate(s["pair_tables"], start=1):
            a, b = pair["items_1_based"]
            table = np.asarray(pair["probability_by_class"], dtype=float)
            valid = (1 <= a <= j and 1 <= b <= j and a != b
                     and a not in seen and b not in seen)
            seen.update((a, b))
            check(sid + f": dependent pair {number}", valid
                  and table.shape == (k, c, c) and finite(table)
                  and bool(np.all(table >= 0)) and close(table.sum(axis=(1, 2)), 1)
                  and close(table.sum(axis=2), actual[:, a-1, :])
                  and close(table.sum(axis=1), actual[:, b-1, :]))
    if "loadings" in s:
        loadings = np.asarray(s["loadings"], dtype=float)
        valid = loadings.shape == (j,) and finite(loadings)
        if s["family"] == "LPA":
            valid = valid and bool(np.all(np.abs(loadings) < 1))
        check(sid + ": continuous-reference loadings", valid)
    if "category_scores" in s:
        check(sid + ": latent-trait category specification",
              len(s["category_scores"]) == s["categories"]
              and len(s["category_intercepts"]) == s["categories"]
              and len(s["item_intercepts"]) == j)


def check_seed_blocks(scenarios, pilots):
    """Prove disjointness using stride/offset bounds rather than enumerate seeds."""
    max_b = 999
    offsets_max = 1001 + 2 * max_b
    check("Seeds: bootstrap resample/fitting offsets are disjoint by parity",
          1000 + 2 > 1 and (1000 + 2) % 2 == 0 and (1001 + 2) % 2 == 1)
    check("Seeds: replication stride exceeds every reserved offset", 20000 > offsets_max)
    spans = []
    expected_formula = ("data=data_base+replication*20000; fitting=data+1; "
                        "bootstrap_resample=data+1000+2*b; "
                        "bootstrap_fitting=data+1001+2*b; b=1..999")
    for s in scenarios + pilots:
        base, reps = int(s["seed_data_base"]), int(s["replications"])
        low = base + 20000
        high = base + reps * 20000 + offsets_max
        check("Seeds: " + s["id"] + " uses documented formula",
              s["seed_formula"] == expected_formula)
        check("Seeds: " + s["id"] + " valid R integer range",
              low > 0 and high <= 2**31-1)
        spans.append({"id": s["id"], "minimum": low, "maximum": high,
                      "reserved_seed_count": reps * (2 + 2 * max_b)})
    ordered = sorted(spans, key=lambda x: x["minimum"])
    check("Seeds: scenario/pilot bounding intervals are pairwise disjoint",
          all(a["maximum"] < b["minimum"] for a, b in zip(ordered, ordered[1:])),
          {"proof": "disjoint bounding intervals; replication stride > maximum offset; "
                    "bootstrap parity disjoint; data/fitting offsets below bootstrap offsets",
           "blocks": ordered})


def check_truth(truths, scenarios, fixed):
    lookup = {s["id"]: s for s in scenarios}
    for t in truths:
        sid = t["id"]
        s = lookup[sid]
        k, j = s["K"], s["J"]
        pi = np.asarray(s["pi"], dtype=float)
        q = np.asarray(t["q"], dtype=float)
        delta_pi = np.asarray(t["delta_prevalence"], dtype=float)
        check(sid + ": population assignment masses", q.shape == (k,) and finite(q)
              and bool(np.all(q > 0)) and close(q.sum(), 1, atol=1e-8)
              and close(delta_pi, q-pi, atol=1e-8))
        orient = s["contrast_orientation"]
        if s["family"] == "LPA":
            hard = np.asarray(t["hard_means"], dtype=float)
            means = np.asarray(s["means"], dtype=float)
            sd = np.asarray(t["population_SD"], dtype=float)
            dp = np.asarray(t["delta_standardized_means"], dtype=float)
            overall = pi @ means
            variance = np.diag(np.asarray(s["common_covariance"])) + pi @ (means-overall)**2
            expected_sd = np.sqrt(variance)
            check(sid + ": Gaussian population mean/SD identities",
                  hard.shape == (k, j) and dp.shape == (k, j)
                  and close(sd, expected_sd) and close(dp, (hard-means)/sd))
            assignment = np.asarray(t["conditional_assignment_probabilities"], dtype=float)
            check(sid + ": Gaussian assignment integration normalization",
                  assignment.shape == (k, k) and close(assignment.sum(axis=1), 1, atol=1e-8)
                  and close(pi @ assignment, q, atol=1e-8))
            contrast = orient * (means[-1, 0]-means[0, 0]) / sd[0]
            tolerance_profile = fixed["LPA_profile"]
            delta_profile = dp[0, 0]
            delta_contrast = orient * (dp[-1, 0]-dp[0, 0])
            integration_error = float(t["integration_check_256_vs512"])
        else:
            response = np.asarray(s["response_probabilities"], dtype=float)
            hard = np.asarray(t["hard_response_probabilities"], dtype=float)
            dp = np.asarray(t["delta_response_probabilities"], dtype=float)
            c = s["target_category_0_based"]
            check(sid + ": LCA population probability identities",
                  hard.shape == response.shape and dp.shape == response.shape
                  and close(hard.sum(axis=2), 1, atol=1e-8)
                  and close(dp, hard-response, atol=1e-8)
                  and t["patterns"] == s["categories"] ** j
                  and close(t["sum_mass"], 1, atol=1e-8))
            contrast = orient * (response[-1, 0, c]-response[0, 0, c])
            tolerance_profile = fixed["LCA_profile"]
            delta_profile = dp[0, 0, c]
            delta_contrast = orient * (dp[-1, 0, c]-dp[0, 0, c])
            integration_error = abs(float(t["sum_mass"])-1)
        targets = np.asarray(t["target_S"], dtype=float)
        check(sid + ": signed target/orientation identities",
              targets.shape == (3,) and close(targets,
                  [delta_pi[0], delta_profile, delta_contrast], atol=1e-8)
              and close(t["true_oriented_contrast"], contrast))
        check(sid + ": nonzero resolved primary contrast discrepancy",
              abs(targets[2]) > 0 and integration_error <= .001 * .8 * abs(targets[2]),
              {"absolute_contrast_discrepancy": abs(float(targets[2])),
               "saved_integration_check": integration_error})
        nuisance = np.maximum([fixed["prevalence"], tolerance_profile], 4*np.abs(targets[:2]))
        check(sid + ": nuisance targets cannot determine boundary experiment",
              bool(np.all(np.abs(targets[:2])/nuisance <= .25 + 1e-12)))
        states = []
        for lam in (.8, 1., 1.25):
            tau = np.r_[nuisance, lam * abs(targets[2])]
            d0 = float(np.max(np.abs(targets)/tau))
            state = "boundary" if math.isclose(d0, 1., abs_tol=1e-12) else (
                "outside" if d0 > 1 else "inside")
            states.append(state)
            check(sid + f": D0 at lambda={lam}", close(d0, 1/lam), {"D0": d0, "state": state})
        check(sid + ": all intended boundary states", states == ["outside", "boundary", "inside"])


def check_synthetic_decisions():
    check("Type1: order statistics do not interpolate",
          inverse_cdf_type1([1, 2, 3, 4], .26) == 2
          and inverse_cdf_type1([1, 2, 3, 4], .25) == 1
          and inverse_cdf_type1([1, 2, 3, 4], 0) == 1
          and inverse_cdf_type1([1, 2, 3, 4], 1) == 4)
    check("Envelope: no failures gives ordinary type1 percentile endpoints",
          endpoint_envelope(range(1, 200), 199, .90) == (10, 190)
          and endpoint_envelope(range(1, 200), 199, .95) == (5, 195))
    check("Envelope: exact nominal quantile boundary uses declared rank",
          endpoint_envelope(range(1, 41), 40, .95) == (1, 39))
    check("Envelope: four missing of199 retain finite95 endpoints",
          endpoint_envelope(range(1, 196), 199, .95) == (1, 195))
    check("Envelope: five missing of199 make both95 endpoints infinite",
          endpoint_envelope(range(1, 195), 199, .95) == (-math.inf, math.inf))
    check("Envelope: ten missing of199 make90 endpoints infinite",
          endpoint_envelope(range(1, 190), 199, .90) == (-math.inf, math.inf))
    # Check envelope inclusion against all small deterministic completions.
    for confidence in (.5, .8, .9, .95):
        bounds = endpoint_envelope([1, 2, 3, 4], 5, confidence)
        for completion in (-100, 0, 1.5, 4.5, 100):
            alpha = round((1-confidence)/2, 15)
            complete = [1, 2, 3, 4, completion]
            check(f"Envelope: completion={completion}, CI={confidence}",
                  bounds[0] <= inverse_cdf_type1(complete, alpha)
                  and inverse_cdf_type1(complete, 1-alpha) <= bounds[1])
    tau = [1, 1, 1]
    cases = [
        ("adequate", [(-.2, .2)]*3, (-.3, .3), True),
        ("inadequate", [(-.2, .2), (-.2, .2), (1.1, 1.4)], (1.05, 1.5), True),
        ("inadequate", [(-.2, .2), (-.2, .2), (-1.4, -1.1)], (-1.5, -1.05), True),
        ("indeterminate", [(-.2, .2), (-.2, .2), (.8, 1.2)], (.7, 1.3), True),
        ("indeterminate", [(-.2, .2), (-.2, .2), (-.2, 1.)], (-.3, 1.1), True),
        ("unavailable", [(-.2, .2)]*3, (-math.inf, math.inf), True),
        ("unavailable", [(-.2, .2)]*3, (-.3, .3), False),
    ]
    for i, (expected, intervals90, primary95, gate) in enumerate(cases, start=1):
        check(f"Decision fixture {i}: {expected}",
              verdict(intervals90, primary95, tau, gate) == expected)
    records = [("adequate", 1.2), ("adequate", .8), ("inadequate", .8),
               ("indeterminate", 1.2), ("unavailable", .8),
               ("adequate", 1.), ("inadequate", 1.)]
    n = len(records)
    fa = sum(v == "adequate" and d >= 1 for v, d in records)
    fi = sum(v == "inadequate" and d <= 1 for v, d in records)
    affirmative = sum(v == "adequate" for v, _ in records)
    check("Denominators: abstentions retained; exact boundary enters both nulls",
          n == 7 and fa == 2 and fi == 2 and affirmative == 3
          and close(fa/n, 2/7) and close(fa/affirmative, 2/3))
    check("Denominators: output states partition all attempts",
          sum(sum(v == state for v, _ in records) for state in
              ("adequate", "inadequate", "indeterminate", "unavailable")) == n)
    # The near-truth two-margin average is an absolute-error reporting loss,
    # not a significance-test outcome or a surrogate based on sample HADI.
    c0, margin_gap = .7, .05
    margins = [c0-margin_gap, c0+margin_gap]
    def loss(reported):
        return sum((reported > m) != (c0 > m) for m in margins)/2
    check("Reporting loss: truthful contrast versus large errors",
          loss(c0) == 0 and loss(c0+.1) == .5 and loss(c0-.1) == .5)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--directory", type=Path, default=Path(__file__).resolve().parent)
    args = parser.parse_args()
    root = args.directory.resolve()
    inputs = ["analysis_specification.json", "LPA_design_truth.json", "LCA_design_truth.json"]
    initial_hashes = {name: sha256(root/name) for name in inputs}
    spec = json.loads((root/inputs[0]).read_text())
    gaussian_truth = json.loads((root/inputs[1]).read_text())
    categorical_truth = json.loads((root/inputs[2]).read_text())
    scenarios, pilots = spec["scenario_design"], spec["pilot_design"]
    check("Budget:24 validation configurations,12per family", len(scenarios) == 24
          and sum(s["family"] == "LPA" for s in scenarios) == 12
          and sum(s["family"] == "LCA" for s in scenarios) == 12)
    check("Budget:24x500=12000 attempted validation datasets",
          all(s["replications"] == 500 for s in scenarios)
          and sum(s["replications"] for s in scenarios) == 12000
          and spec["validation"]["base_datasets"] == 12000)
    nested = {s["id"] for s in scenarios if s["nested_inference"]}
    expected_nested = {"G01", "G02", "G03", "G08", "C01", "C02", "C03", "C08"}
    check("Budget:eight frozen nested configurations,4000 datasets",
          nested == expected_nested == set(spec["validation"]["nested_ids"])
          and spec["validation"]["nested_datasets"] == 4000)
    check("Budget:12x25=300 pilot datasets", len(pilots) == 12
          and all(s["replications"] == 25 for s in pilots)
          and sum(s["replications"] for s in pilots) == spec["pilot"]["datasets"] == 300)
    check("Budget:20pilot bootstrap datasets and999 maximum",
          spec["pilot"]["timing_interval_datasets"] == [
              "PG01 reps1-5", "PG03 reps1-5", "PC01 reps1-5", "PC03 reps1-5"]
          and spec["pilot"]["bootstrap_max_each"] == 999
          and spec["pilot"]["bootstrap_candidates_prefix"] == [199, 499, 999])
    check("Budget:resource caps and no automatic extension",
          spec["pilot"]["cpu_hour_cap"] == 12
          and spec["validation"]["cpu_hour_cap"] == 120
          and spec["validation"]["workers_max"] == 4
          and spec["validation"]["wallclock_hour_cap"] == 72
          and not spec["pilot"]["repeat_pilot"]
          and not spec["validation"]["replication_extension"])
    check("IDs:unique across pilot and validation",
          len({s["id"] for s in scenarios+pilots}) == 36)
    for s in scenarios+pilots:
        try:
            check_parameters(s, "Parameters:")
        except Exception as exc:
            check("Parameters:"+s["id"]+": inspection completes", False, str(exc))
    base = {s["id"]: s for s in scenarios}
    for p in pilots:
        s = base[p["id"][1:]]
        if p["family"] == "LPA":
            check(p["id"]+":Gaussian pilot means=.85of template",
                  close(np.asarray(p["means"]), .85*np.asarray(s["means"]))
                  and close(p["minimum_mahalanobis_separation_per_sqrt_J"],
                            .85*s["minimum_mahalanobis_separation_per_sqrt_J"]))
        else:
            check(p["id"]+":LCA pilot amplitude=.85of template",
                  close(p["amplitude"], .85*s["amplitude"]))
    check_seed_blocks(scenarios, pilots)
    expected_truth_ids = {s["id"] for s in scenarios if s["role"] == "correct_specification_benchmark"}
    check("Truth:complete sixteen correctly specified generators",
          {t["id"] for t in gaussian_truth+categorical_truth} == expected_truth_ids
          and len(gaussian_truth) == len(categorical_truth) == 8)
    check_truth(gaussian_truth+categorical_truth, scenarios, spec["targets"]["fixed_tolerances"])
    c90 = math.ceil(.90*500-2.5*math.sqrt(.09*500))
    c95 = math.ceil(.95*500-2.5*math.sqrt(.0475*500))
    check("Release:independently calculated coverage counts434/463",
          [c90, c95] == [434, 463]
          and spec["release_screen"]["m500_coverage_counts"] == [c90, c95])
    check("Release:error/availability gates37/25of500",
          spec["release_screen"]["error_counts_max_of500"] == 37
          and spec["release_screen"]["unavailable_count_max_of500"] == 25)
    check_synthetic_decisions()
    final_hashes = {name: sha256(root/name) for name in inputs}
    check("Inputs:not changed during verification", final_hashes == initial_hashes)
    report = {
        "status": "PASS" if all(c["passed"] for c in CHECKS) else "FAIL",
        "checked_at_utc": datetime.now(timezone.utc).isoformat(),
        "scope": "Deterministic specification/identity/synthetic-decision verification only; "
                 "no new samples, no fitted validation models, no empirical error-rate validation.",
        "input_sha256": initial_hashes,
        "checks_passed": sum(c["passed"] for c in CHECKS),
        "checks_total": len(CHECKS),
        "checks": CHECKS,
    }
    output = root/"verification_report.json"
    output.write_text(json.dumps(report, indent=2, allow_nan=False)+"\n")
    print(f"{report['status']}: {report['checks_passed']}/{report['checks_total']} deterministic checks passed")
    for item in CHECKS:
        if not item["passed"]:
            print("FAIL:", item["name"], item.get("detail", ""))
    print("Report:", output)
    return 0 if report["status"] == "PASS" else 1


if __name__ == "__main__":
    sys.exit(main())
