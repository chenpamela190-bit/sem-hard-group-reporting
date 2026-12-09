"""Figure 1: how often P3 and P4 permitted hard-group summaries in each benchmark configuration.

Display of prespecified validation results (table_configuration_overview.csv); no new analysis.
Written 8 December 2026.
"""
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import pandas as pd
from matplotlib.lines import Line2D

HERE = Path(__file__).resolve().parent
SRC = HERE.parent / "validation_out" / "results" / "table_configuration_overview.csv"

d = pd.read_csv(SRC)
d = d[d["role"] == "correct_specification_benchmark"].sort_values("D0").reset_index(drop=True)
assert len(d) == 16

plt.rcParams.update({"font.family": "DejaVu Serif", "font.size": 10, "pdf.fonttype": 42, "ps.fonttype": 42,
                     "mathtext.fontset": "dejavuserif"})
fig, ax = plt.subplots(figsize=(6.5, 3.9))

zones = [("clearly_adequate", "Clearly adequate", "#f2f2f2"), ("boundary", "Boundary", "#ffffff"),
         ("clearly_inadequate", "Clearly inadequate", "#f2f2f2")]
for key, label, shade in zones:
    idx = d.index[d["zone"] == key]
    lo, hi = idx.min() - 0.5, idx.max() + 0.5
    ax.axvspan(lo, hi, color=shade, zorder=0, lw=0)
    ax.text((lo + hi) / 2, 109, label, ha="center", va="bottom", fontsize=9, color="#333333")

x = d.index.to_numpy()
p3, p4 = 100 * d["permit_rate_P3"], 100 * d["permit_rate_P4"]
off = 0.13
ax.plot(x + off, p4, ls="none", marker="s", ms=6.5, mew=1.5, color="#338ced", mfc="white", zorder=3)
ax.plot(x - off, p3, ls="none", marker="o", ms=6.5, color="#0e3d7e", zorder=4)

c08 = int(d.index[d["id"] == "C08"][0])
ax.annotate("C08: the conventional rule\npermitted hard groups in 92%",
            xy=(c08 - off, 100 * d.loc[c08, "permit_rate_P3"]), xytext=(c08 + 1.6, 88),
            fontsize=8.5, color="#333333", va="center",
            arrowprops=dict(arrowstyle="-", color="#777777", lw=0.8))

ax.set_xticks(x)
ax.set_xticklabels([f"{i}\n{v:.2f}" for i, v in zip(d["id"], d["D0"])], fontsize=7.5)
ax.set_xlabel("Benchmark configuration and its $D_0$, in increasing order of $D_0$", fontsize=9)
ax.set_xlim(-0.6, len(d) - 0.4)
ax.set_ylim(-4, 116)
ax.set_yticks([0, 25, 50, 75, 100])
ax.set_ylabel("Datasets in which hard groups\nwere permitted (%)")
ax.grid(axis="y", color="#e6e6e6", lw=0.6, zorder=0)
for s in ("top", "right"):
    ax.spines[s].set_visible(False)
ax.legend(handles=[Line2D([], [], ls="none", marker="o", ms=6.5, color="#0e3d7e", label="P3 (conventional rule)"),
                   Line2D([], [], ls="none", marker="s", ms=6.5, mew=1.5, color="#338ced", mfc="white",
                          label="P4 (observed discrepancies)")],
          loc="lower left", bbox_to_anchor=(0.0, 0.08), frameon=False, fontsize=8.5)
fig.tight_layout()
for ext in ("png", "pdf"):
    fig.savefig(HERE / f"figure1_permission_by_configuration.{ext}", dpi=600 if ext == "png" else None)
print(d[["id", "zone", "D0", "permit_rate_P3", "permit_rate_P4"]].to_string(index=False))
