# POST HOC, NOT PRESPECIFIED (written 1 December 2026, after the validation results were seen).
# Analytic illustration: in a two-class univariate normal mixture with unit variances, hold the
# population normalized entropy fixed and vary the share of the smaller class. For each case,
# computes (by numerical integration over the modal assignment regions) the generating contrast
# and the hard-group contrast in units of the marginal population SD, the class-specific AvePP,
# the prevalence discrepancy of the smaller class and the Bayes accuracy, and checks the three
# conditions of the conventional rule P3 at these population values. No data are simulated.
#
# Usage:  python3 two_class_normal_illustration.py
# Requires Python 3 and numpy.

import csv
import math
from pathlib import Path

import numpy as np

OUT = Path(__file__).resolve().parent / "two_class_normal_illustration.csv"
TOL_CONTINUOUS = 0.10   # benchmark tolerance for continuous contrasts (SD units)
GRID = 400_001


def phi(x, mu=0.0):
    return np.exp(-0.5 * (x - mu) ** 2) / math.sqrt(2 * math.pi)


def population(d, p):
    """Class 1 ~ N(0,1) with share p (smaller class); class 2 ~ N(d,1)."""
    x = np.linspace(-12.0, d + 12.0, GRID)
    f1, f2 = p * phi(x), (1 - p) * phi(x, d)
    f = f1 + f2
    p1 = f1 / f
    with np.errstate(divide="ignore", invalid="ignore"):
        h = -(np.where(p1 > 0, p1 * np.log(p1), 0) + np.where(p1 < 1, (1 - p1) * np.log(1 - p1), 0))
    entropy = 1 - np.trapezoid(f * h, x) / math.log(2)
    a1 = p1 >= 0.5  # modal region of class 1 (ties to the lower index)
    a2 = ~a1
    m1 = lambda g, m: np.trapezoid(np.where(m, g, 0), x)
    q1 = m1(f, a1)
    avepp1 = m1(f1, a1) / q1
    avepp2 = m1(f2, a2) / (1 - q1)
    mean_h1 = m1(x * f, a1) / q1
    mean_h2 = m1(x * f, a2) / (1 - q1)
    sd = math.sqrt(1 + p * (1 - p) * d ** 2)
    accuracy = m1(f1, a1) + m1(f2, a2)
    return dict(entropy=entropy, q1=q1, avepp1=avepp1, avepp2=avepp2,
                true_contrast=d / sd, hard_contrast=(mean_h2 - mean_h1) / sd, accuracy=accuracy)


def separation_for_entropy(target, p, lo=0.2, hi=12.0):
    for _ in range(80):  # bisection; entropy increases with separation
        mid = 0.5 * (lo + hi)
        if population(mid, p)["entropy"] < target:
            lo = mid
        else:
            hi = mid
    return 0.5 * (lo + hi)


def main():
    rows = []
    for target in (0.80, 0.85):
        for p in (0.50, 0.40, 0.30, 0.20, 0.15, 0.10, 0.05):
            d = separation_for_entropy(target, p)
            r = population(d, p)
            dist = r["hard_contrast"] - r["true_contrast"]
            prev = r["q1"] - p
            p3 = (r["entropy"] >= 0.80 - 1e-9 and min(r["avepp1"], r["avepp2"]) >= 0.70
                  and abs(prev) <= 0.02)
            rows.append({
                "target_entropy": target, "smaller_class_share": p, "separation_d": round(d, 4),
                "population_entropy": round(r["entropy"], 4),
                "true_contrast_sd": round(r["true_contrast"], 4),
                "hard_contrast_sd": round(r["hard_contrast"], 4),
                "contrast_distortion_sd": round(dist, 4),
                "distortion_over_tolerance": round(dist / TOL_CONTINUOUS, 2),
                "avepp_smaller_class": round(r["avepp1"], 4),
                "avepp_larger_class": round(r["avepp2"], 4),
                "prevalence_discrepancy_smaller_class": round(prev, 4),
                "bayes_accuracy": round(r["accuracy"], 4),
                "P3_conditions_met": p3,
            })
    with OUT.open("w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)
    for r in rows:
        print(r)


if __name__ == "__main__":
    main()
