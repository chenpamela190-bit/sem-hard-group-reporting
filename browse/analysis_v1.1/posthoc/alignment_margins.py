# POST HOC, NOT PRESPECIFIED (written 2 December 2026, after the validation results were seen).
# Summarizes how clearly each fitted model was aligned with the generating classes in the 8,000
# benchmark datasets. align_ratio = (second-best - best permutation distance) / second-best distance,
# stored for every fit by the frozen validation code; values below .05 are counted as ambiguous, the
# margin the protocol used to call a bootstrap match ambiguous. Reads the validation records; changes nothing.
# Usage (from inside analysis_v1.1/): python3 posthoc/alignment_margins.py   (Python 3, pandas, pyreadr)
import glob
from pathlib import Path
import pandas as pd
import pyreadr

HERE = Path(__file__).resolve().parent
files = sorted(glob.glob(str(HERE.parent / "validation_out" / "records" / "*.rds")))
df = pd.concat([next(iter(pyreadr.read_r(f).values())) for f in files])
b = df[df["role"] == "correct_specification_benchmark"]
out = b.groupby("id")["align_ratio"].agg(fits="size", ambiguous_lt_05=lambda s: int((s < 0.05).sum()),
                                         median="median", minimum="min").reset_index()
out.to_csv(HERE / "alignment_margins.csv", index=False)
print(f"benchmark fits {len(b)}; ambiguous (< .05) {int((b.align_ratio < .05).sum())} "
      f"({100 * (b.align_ratio < .05).mean():.1f}%)")
print(out.round(3).to_string(index=False))
