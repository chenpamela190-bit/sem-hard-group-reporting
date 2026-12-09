# POST HOC, NOT PRESPECIFIED (written 1 December 2026, after the validation results were seen).
# Exact population classification quality for the eight LCA benchmark configurations.
# For each generating model, enumerates every response pattern, computes the true posterior
# probabilities and modal assignment, and reports the population normalized entropy, the
# class-specific AvePP, the prevalence discrepancies, the three primary discrepancies and the
# Bayes accuracy. It then checks every quantity that was already recorded in the sealed design
# truth (LCA_design_truth.json, sealed 23 October 2026) against the recomputed value; only AvePP
# is not in the design truth. Reads the protocol files; changes nothing.
#
# Usage (from inside analysis_v1.1/):  python3 posthoc/lca_exact_population.py
# Requires Python 3 and numpy.

import csv
import itertools
import json
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
PROTOCOL = HERE.parents[1] / "Protocol_2026-10-23"
OUT = HERE / "lca_exact_population.csv"

TOL_PREVALENCE = 0.02   # fixed benchmark tolerances (protocol)
TOL_CATEGORICAL = 0.05
P1_ENTROPY = 0.80       # conventional thresholds used by P1-P3 (Table 1)
P2_AVEPP = 0.70
P3_PREVALENCE = 0.02


def exact_quantities(cfg):
    pi = np.asarray(cfg["pi"], dtype=float)
    R = np.asarray(cfg["response_probabilities"], dtype=float)  # K x J x C
    K, J, C = R.shape
    patterns = np.array(list(itertools.product(range(C), repeat=J)))
    # joint probability of pattern and class
    joint = np.empty((len(patterns), K))
    for k in range(K):
        joint[:, k] = pi[k] * np.prod(R[k, np.arange(J), patterns], axis=1)
    px = joint.sum(axis=1)
    post = joint / px[:, None]
    modal = post.argmax(axis=1)  # ties go to the lowest index (protocol tie rule)
    with np.errstate(divide="ignore", invalid="ignore"):
        plogp = np.where(post > 0, post * np.log(post), 0.0)
    entropy = 1.0 - (px * -plogp.sum(axis=1)).sum() / np.log(K)
    q = np.array([px[modal == k].sum() for k in range(K)])
    avepp = np.array([(px[modal == k] * post[modal == k, k]).sum() / q[k] for k in range(K)])
    accuracy = joint[np.arange(len(patterns)), modal].sum()

    c1, cK = [i - 1 for i in cfg["target_classes_1_based"]]
    item = cfg["target_item_1_based"] - 1
    cat = cfg["target_category_0_based"]
    orient = cfg["contrast_orientation"]

    def hard_prob(k):
        m = modal == k
        return (px[m] * (patterns[m, item] == cat)).sum() / px[m].sum()

    s_prev = q[c1] - pi[c1]
    s_prof = hard_prob(c1) - R[c1, item, cat]
    true_contrast = R[cK, item, cat] - R[c1, item, cat]
    hard_contrast = hard_prob(cK) - hard_prob(c1)
    s_con = orient * (hard_contrast - true_contrast)
    return dict(
        K=K, J=J, patterns=len(patterns), entropy=entropy, avepp=avepp, q=q, pi=pi,
        delta_prevalence=q - pi, accuracy=accuracy, target_S=[s_prev, s_prof, s_con],
        avepp_c1=avepp[c1], avepp_cK=avepp[cK],
    )


def main():
    spec = json.loads((PROTOCOL / "analysis_specification.json").read_text())
    truth = {t["id"]: t for t in json.loads((PROTOCOL / "LCA_design_truth.json").read_text())}
    rows, worst = [], 0.0
    for cfg in spec["scenario_design"]:
        if cfg.get("family") != "LCA" or cfg.get("role") != "correct_specification_benchmark":
            continue
        x = exact_quantities(cfg)
        t = truth[cfg["id"]]
        diffs = [abs(x["entropy"] - t["population_normalized_entropy"]),
                 abs(x["accuracy"] - t["bayes_accuracy"])]
        diffs += [abs(a - b) for a, b in zip(x["delta_prevalence"], t["delta_prevalence"])]
        diffs += [abs(a - b) for a, b in zip(x["target_S"], t["target_S"])]
        worst = max(worst, max(diffs))
        assert max(diffs) < 1e-9, (cfg["id"], max(diffs))
        tols = [TOL_PREVALENCE, TOL_CATEGORICAL, TOL_CATEGORICAL]
        d0 = max(abs(s) / tl for s, tl in zip(x["target_S"], tols))
        zone = "clearly_inadequate" if d0 >= 1.25 else ("clearly_adequate" if d0 <= 0.80 else "boundary")
        maxprev = float(np.max(np.abs(x["delta_prevalence"])))
        p3 = (x["entropy"] >= P1_ENTROPY and x["avepp_c1"] >= P2_AVEPP and x["avepp_cK"] >= P2_AVEPP
              and maxprev <= P3_PREVALENCE)
        rows.append({
            "id": cfg["id"], "K": x["K"], "J": x["J"], "patterns": x["patterns"],
            "smallest_class_share": round(float(x["pi"].min()), 6),
            "population_entropy": round(float(x["entropy"]), 6),
            "population_avepp_all_classes": ";".join(f"{v:.6f}" for v in x["avepp"]),
            "population_avepp_class1": round(float(x["avepp_c1"]), 6),
            "population_avepp_classK": round(float(x["avepp_cK"]), 6),
            "max_abs_prevalence_discrepancy": round(maxprev, 6),
            "bayes_accuracy": round(float(x["accuracy"]), 6),
            "S_prevalence": round(float(x["target_S"][0]), 6),
            "S_profile": round(float(x["target_S"][1]), 6),
            "S_contrast": round(float(x["target_S"][2]), 6),
            "D0": round(d0, 6), "zone": zone,
            "P3_conditions_met_at_population_values": p3,
        })
    with OUT.open("w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)
    print(f"Wrote {OUT.name}: {len(rows)} configurations; largest difference from the sealed "
          f"design truth = {worst:.2e}")
    for r in rows:
        print(r["id"], r["zone"], "entropy", r["population_entropy"], "AvePP(1,K)",
              r["population_avepp_class1"], r["population_avepp_classK"], "max|dprev|",
              r["max_abs_prevalence_discrepancy"], "S_contrast", r["S_contrast"],
              "P3 met:", r["P3_conditions_met_at_population_values"])


if __name__ == "__main__":
    main()
