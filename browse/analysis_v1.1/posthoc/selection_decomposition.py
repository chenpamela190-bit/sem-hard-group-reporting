# POST HOC, NOT PRESPECIFIED (written 2 December 2026, after the validation results were seen).
# Exact decomposition of the population profile discrepancy of a modal (hard-assigned) group into
# selection (which members of the class are retained) and contamination (members of other classes
# assigned to it), for the eight LCA benchmark configurations:
#   hard value - class value = AvePP_k * (retained-member value - class value)
#                            + sum_{j != k} P(class j | assigned k) * (value among them - class value)
# Also reports, for C08, the class-1 profile discrepancy on every item. Reads the protocol files;
# changes nothing. Usage (from inside analysis_v1.1/): python3 posthoc/selection_decomposition.py
import csv, itertools, json
from pathlib import Path
import numpy as np

HERE = Path(__file__).resolve().parent
spec = json.loads((HERE.parents[1] / "Protocol_2026-10-23" / "analysis_specification.json").read_text())
rows, items = [], []
for cfg in spec["scenario_design"]:
    if cfg.get("family") != "LCA" or cfg.get("role", "correct_specification_benchmark") != "correct_specification_benchmark":
        continue
    pi = np.asarray(cfg["pi"], float); R = np.asarray(cfg["response_probabilities"], float); K, J, C = R.shape
    pats = np.array(list(itertools.product(range(C), repeat=J)))
    joint = np.stack([pi[k] * np.prod(R[k, np.arange(J), pats], axis=1) for k in range(K)], 1)
    px = joint.sum(1); modal = (joint / px[:, None]).argmax(1)
    item = cfg["target_item_1_based"] - 1; cat = cfg["target_category_0_based"]
    g = (pats[:, item] == cat).astype(float)
    for k in [c - 1 for c in cfg["target_classes_1_based"]]:
        m = modal == k; qk = px[m].sum(); comp = joint[m].sum(0) / qk
        e = (joint[m] * g[m, None]).sum(0) / np.maximum(joint[m].sum(0), 1e-300)
        theta = R[k, item, cat]; lost = ~m
        rows.append(dict(id=cfg["id"], class_=k + 1, class_share=round(pi[k], 4), modal_share=round(qk, 4),
                         avepp=round(comp[k], 4), retained_share=round(joint[m, k].sum() / pi[k], 4),
                         class_value=round(theta, 4), retained_value=round(e[k], 4),
                         lost_value=round((joint[lost, k] * g[lost]).sum() / joint[lost, k].sum(), 4),
                         hard_value=round((px[m] * g[m]).sum() / qk, 4),
                         selection=round(comp[k] * (e[k] - theta), 4),
                         contamination=round(sum(comp[j] * (e[j] - theta) for j in range(K) if j != k), 4)))
    if cfg["id"] == "C08":
        m = modal == 0
        for j in range(J):
            gj = (pats[:, j] == C - 1)
            items.append(dict(item=j + 1, class_value=round(R[0, j, C - 1], 4),
                              hard_value=round((px[m] * gj[m]).sum() / px[m].sum(), 4),
                              discrepancy=round((px[m] * gj[m]).sum() / px[m].sum() - R[0, j, C - 1], 4)))
for name, data in (("selection_decomposition.csv", rows), ("c08_item_discrepancies.csv", items)):
    with open(HERE / name, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(data[0])); w.writeheader(); w.writerows(data)
for r in rows:
    if r["id"] == "C08": print(r)
for r in items: print(r)
