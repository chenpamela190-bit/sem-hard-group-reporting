# POST HOC, NOT PRESPECIFIED (written 2 December 2026, after the validation results were seen).
# Extends the analytic two-class normal illustration (two_class_normal_illustration.py) to population
# normalized entropies .80, .85, .90 and .95, decomposes the shift of the smaller hard group into
# selection and contamination, and draws Figure 1 of the manuscript. No data are simulated.
# Note added 9 December 2026: in the submitted manuscript this figure is Figure 2; the output files keep
# the names figure1_two_class.png and figure1_two_class.pdf.
# Usage (from inside analysis_v1.1/): python3 posthoc/two_class_figure.py   (Python 3, numpy, matplotlib)
import csv, importlib.util, math
from pathlib import Path
import numpy as np

HERE = Path(__file__).resolve().parent
spec = importlib.util.spec_from_file_location("tc", HERE / "two_class_normal_illustration.py")
tc = importlib.util.module_from_spec(spec); spec.loader.exec_module(tc)
SHARES = (0.50, 0.40, 0.30, 0.25, 0.20, 0.15, 0.10, 0.075, 0.05)


def smaller_group_shift(d, p):
    x = np.linspace(-12.0, d + 12.0, tc.GRID); f1 = p * tc.phi(x); f2 = (1 - p) * tc.phi(x, d); f = f1 + f2
    a1 = f1 / f >= 0.5
    integ = lambda g, m: np.trapezoid(np.where(m, g, 0), x)
    ave1 = integ(f1, a1) / integ(f, a1)
    sd = math.sqrt(1 + p * (1 - p) * d * d)
    return dict(retained_share=integ(f1, a1) / p,
                selection_sd=ave1 * (integ(x * f1, a1) / integ(f1, a1)) / sd,
                contamination_sd=(1 - ave1) * (integ(x * f2, a1) / integ(f2, a1)) / sd)


rows = []
for ent in (0.80, 0.85, 0.90, 0.95):
    for p in SHARES:
        d = tc.separation_for_entropy(ent, p); r = tc.population(d, p); s = smaller_group_shift(d, p)
        dist = r["hard_contrast"] - r["true_contrast"]; prev = r["q1"] - p
        p3 = r["entropy"] >= 0.80 - 1e-9 and min(r["avepp1"], r["avepp2"]) >= 0.70 and abs(prev) <= 0.02
        rows.append(dict(target_entropy=ent, smaller_class_share=p, separation_d=round(d, 4),
                         contrast_distortion_sd=round(dist, 4), avepp_smaller=round(r["avepp1"], 4),
                         avepp_larger=round(r["avepp2"], 4), prevalence_discrepancy=round(prev, 4),
                         bayes_accuracy=round(r["accuracy"], 4), P3_conditions_met=p3,
                         retained_share_smaller=round(s["retained_share"], 4),
                         selection_shift_sd=round(s["selection_sd"], 4), contamination_shift_sd=round(s["contamination_sd"], 4)))
with open(HERE / "two_class_figure.csv", "w", newline="") as f:
    w = csv.DictWriter(f, fieldnames=list(rows[0])); w.writeheader(); w.writerows(rows)

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
style = {0.80: ("#84b9f3", "o", (0, (1, 1.5))), 0.85: ("#338ced", "s", (0, (4, 2))),
         0.90: ("#1b64be", "^", (0, (7, 2, 1, 2))), 0.95: ("#0e3d7e", "D", "-")}
plt.rcParams.update({"font.family": "DejaVu Serif", "font.size": 10})
fig, ax = plt.subplots(figsize=(6.5, 4.2))
for ent, (col, mk, ls) in style.items():
    rr = sorted([r for r in rows if r["target_entropy"] == ent], key=lambda r: r["smaller_class_share"])
    xs = [100 * r["smaller_class_share"] for r in rr]; ys = [r["contrast_distortion_sd"] for r in rr]
    ax.plot(xs, ys, color=col, lw=2, ls=ls, zorder=2)
    for xv, yv, r in zip(xs, ys, rr):
        ax.plot(xv, yv, marker=mk, ms=6.5, mew=1.5, color=col, mec=col, mfc=col if r["P3_conditions_met"] else "white",
                ls="none", zorder=3)
    ax.annotate(f"Entropy {ent:.2f}".replace("0.", "."), (xs[-1], ys[-1]), xytext=(6, 0), textcoords="offset points",
                va="center", fontsize=9, color="#333333")
ax.axhline(tc.TOL_CONTINUOUS, color="#777777", lw=1, ls="--", zorder=1)
ax.text(33, 0.112, "Tolerance (.10 SD)", fontsize=9, color="#555555")
ax.set_yscale("log"); ax.set_ylim(0.005, 2); ax.set_xlim(3, 62)
ax.set_xticks([5, 10, 15, 20, 25, 30, 40, 50]); ax.set_xticklabels(["5", "10", "15", "20", "25", "30", "40", "50"])
ax.set_yticks([0.01, 0.03, 0.1, 0.3, 1]); ax.set_yticklabels([".01", ".03", ".10", ".30", "1.00"])
ax.set_xlabel("Share of the smaller class (%)"); ax.set_ylabel("Hard-group contrast minus generating contrast (SD)")
for s in ("top", "right"):
    ax.spines[s].set_visible(False)
ax.grid(axis="y", color="#e6e6e6", lw=0.6, zorder=0)
ax.legend(handles=[Line2D([], [], marker="o", color="#555555", mfc="#555555", ls="none", ms=6, label="P3 conditions met"),
                   Line2D([], [], marker="o", color="#555555", mfc="white", ls="none", ms=6, label="P3 conditions not met")],
          loc="upper right", frameon=False, fontsize=9)
fig.tight_layout()
for ext in ("pdf", "png"):
    fig.savefig(HERE / f"figure1_two_class.{ext}", dpi=600 if ext == "png" else None)
print("rows", len(rows))
