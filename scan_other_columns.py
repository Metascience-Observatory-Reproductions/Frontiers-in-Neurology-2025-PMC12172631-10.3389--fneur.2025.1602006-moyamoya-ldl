"""Look for the columns of Table_1_sheet1.csv that the recipe does not explain in the same NumPy stream.

The recipe (replay.py) explains Male, Age, BMI, Hyperlipemia, Diabetes and Coronary.heart.disease from
np.random.seed(123). This scan tries every other column against every window of N = 564 consecutive
uniform doubles of that stream (offsets 0 to 12 * N), using the same row selection as replay.py:
  * 0/1 columns: the smallest number of cells a single threshold on the draws gets wrong;
  * numeric and coded columns: the largest absolute correlation with the draws.
The same columns were also screened against every indexed generator and seed by `rngdetect screen`
(output in screen/full_sheet/); that screen found only Age, BMI, PreLDL and PostLDL.

Run:  python scan_other_columns.py    (needs numpy; about a minute)
"""
import csv
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
pub = list(csv.DictReader(open(HERE / "Table_1_sheet1.csv", encoding="utf-8")))
N = 564
ROWS = np.r_[0:64, 143:345]
S = np.random.RandomState(123).random_sample(13 * N)


def threshold_errors(u, v):
    o = np.argsort(u)
    vv = v[o]
    n, k = len(v), int(v.sum())
    ones_below = np.concatenate([[0], np.cumsum(vv)])
    e = ones_below + ((n - np.arange(n + 1)) - (k - ones_below))     # errors for "1 above the cut"
    return int(min(e.min(), (n - e).min()))


def best(col, f):
    return min(((f(S[k:k + N][ROWS], col), k) for k in range(0, 12 * N + 1)), key=lambda t: t[0])


code = lambda name: np.unique([r[name] for r in pub], return_inverse=True)[1].astype(float)
male = np.array([float(r["Male"]) for r in pub])
print("0/1 columns: fewest cells a single threshold on a window of draws gets wrong (of 266), and the offset")
for name in ("Hypertension", "Smoking", "Ischemic.Sympotoms"):
    v = np.array([float(r[name]) for r in pub])
    e, k = best(v, threshold_errors)
    print(f"  {name:20s} {e:3d} errors at offset {k}")
print("  (Male, Hyperlipemia, Diabetes and Coronary.heart.disease: 0, 1, 0 and 0 errors in the recipe's own windows)")
print("Numeric and coded columns: largest |correlation| with a window of draws")
for name, col in (("SBP", np.array([float(r["SBP"]) for r in pub])), ("DBP", np.array([float(r["DBP"]) for r in pub])),
                  ("Admission.mRS.score", np.array([float(r["Admission.mRS.score"]) for r in pub])),
                  ("Suzuki.Stage", code("Suzuki.Stage")), ("Surgical.type", code("Surgical.type"))):
    r, k = max(((abs(np.corrcoef(S[k:k + N][ROWS], col)[0, 1]), k) for k in range(0, 12 * N + 1)), key=lambda t: t[0])
    print(f"  {name:20s} |r| = {r:.3f} at offset {k}")
print("Smoking given Male (no female smokes): fewest errors among the 166 males for a threshold on any window")
m = male == 1
v = np.array([float(r["Smoking"]) for r in pub])
print("  ", min(((threshold_errors(S[k:k + N][ROWS][m], v[m]), k) for k in range(0, 12 * N + 1)), key=lambda t: t[0]), "(errors, offset) of 166 males")
