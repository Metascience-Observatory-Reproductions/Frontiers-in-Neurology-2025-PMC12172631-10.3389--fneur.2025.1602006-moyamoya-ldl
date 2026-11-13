"""Regenerate columns of the supplementary Table_1.xlsx of PMC12172631 from seed 123.

Paper: "Development and validation of a predictive model for perioperative low-density
lipoprotein as a risk factor for postoperative cerebral infarction in Moyamoya disease",
Frontiers in Neurology 2025, 16. https://doi.org/10.3389/fneur.2025.1602006

The supplementary workbook (Table_1.xlsx, sheet "Sheet1", transcribed in Table_1_sheet1.csv) has
266 patient rows: 64 "Group1" rows followed by 202 "Group2" rows. Two streams, both seeded with 123,
produce vectors of length N = 564: NumPy's legacy generator and R's. Sheet row i takes element
ROWS[i] of every vector: elements 0-63 for Group1 and 143-344 for Group2 (79 elements are skipped
between the groups, 219 are left over).

NumPy, np.random.seed(123), drawing in this order
    u_male     = rand(N)                              Male = 1 where u_male > 0.395
    Age        = trunc(clip(normal(51, 5, N), 45, 60))
    BMI        = round(clip(normal(23.2, 2, N), 20, 26), 1)
    u_unknown  = rand(N)                              (not matched to any published column)
    u_hyperlip = rand(N)                              Hyperlipemia = 1 where u > 0.675
    u_diabetes = rand(N)                              Diabetes     = 1 where u > 0.8495
    u_chd      = rand(N)                              Coronary.heart.disease = 1 where u > 0.95
R, set.seed(123), drawing in this order, all printed with 2 decimals
    PreLDL  = runif(N, 1, 6)
    PostLDL = runif(N, 1, 6)
    MinLDL  = pmin(PreLDL, PostLDL) - runif(N, 0.01, 0.5)
    MaxLDL  = pmax(PreLDL, PostLDL) + runif(N, 0.01, 0.5)
    MeanLDL = runif(N, MinLDL, MaxLDL)          (the unrounded Min and Max)

R's generator is rebuilt here in NumPy (R's own seed scrambling, 32-bit outputs scaled by 2^-32),
so this script needs only NumPy.

Age, BMI and the four 0/1 columns follow the recipe in every row but one (Hyperlipemia, sheet row
116). 94 of the 1,330 LDL cells differ from the recipe's output (listed in NOT_REPRODUCED below,
and in the README under "Not explained"). The script claims exactly the cells outside those lists,
and fails if a claimed cell differs, or if a listed cell turns out to match.

Run:  python replay.py      (needs only numpy; writes compare.csv; exits non-zero on any mismatch)
"""

import csv
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
N = 564                                           # length of every drawn vector
ROWS = np.r_[0:64, 143:345]                       # vector element behind each sheet row (64 + 202)
SEED = 123

# Sheet rows (Excel row numbers, header = row 1) whose published value differs from the recipe's
# output rounded to 2 decimals. These cells are not claimed.
NOT_REPRODUCED = {
    "PreLDL": [7, 16, 17, 19, 21, 22, 23, 30, 31, 36, 39, 46, 47, 55, 58, 63, 77, 115, 117, 120, 124, 128, 136],
    "PostLDL": [15, 16, 17, 23, 29, 31, 32, 37, 72, 233, 237, 240, 253, 259],
    "MinLDL": [5, 7, 15, 19, 22, 23, 29, 31, 36, 37, 46, 47, 55, 105, 178, 181, 182, 183, 187, 199, 212, 218, 243,
               249, 252, 259],
    "MaxLDL": [4, 10, 16, 24, 27, 29, 31, 37, 42, 46, 47, 50, 61, 66, 75, 78, 88, 168, 170],
    "MeanLDL": [9, 14, 15, 16, 18, 19, 23, 48, 57, 105, 125, 151],
}
NOT_REPRODUCED_BINARY = {"Hyperlipemia": [116]}

# --- NumPy stream: np.random.seed(123) -----------------------------------------------------------
rs = np.random.RandomState(SEED)
u_male = rs.random_sample(N)                      # np.random.rand(N)
age_draw = 51 + 5 * rs.standard_normal(N)         # = np.random.normal(51, 5, N)
bmi_draw = 23.2 + 2 * rs.standard_normal(N)       # = np.random.normal(23.2, 2, N)
u_unknown = rs.random_sample(N)                   # a vector of N uniforms that no published column uses
u_hyperlip = rs.random_sample(N)
u_diabetes = rs.random_sample(N)
u_chd = rs.random_sample(N)


# --- R stream: set.seed(123); runif(), rebuilt with NumPy's Mersenne Twister ---------------------
def r_runif_stream(seed, n):
    """The first n outputs of R's set.seed(seed); runif(n) with the default Mersenne-Twister."""
    s = seed & 0xFFFFFFFF
    for _ in range(50):                           # R's initial scrambling of the seed
        s = (69069 * s + 1) & 0xFFFFFFFF
    words = []
    for _ in range(625):                          # dummy[0] (mti) followed by the 624 state words
        s = (69069 * s + 1) & 0xFFFFFFFF
        words.append(s)
    bg = np.random.MT19937()
    bg.state = {"bit_generator": "MT19937", "state": {"key": np.array(words[1:], dtype=np.uint32), "pos": 624}}
    u = bg.random_raw(n).astype(np.float64) * 2.3283064365386963e-10   # R: 32-bit output * 2^-32
    return np.clip(u, 0.5 * 2.328306437080797e-10, 1 - 0.5 * 2.328306437080797e-10)   # R's fixup()


u = r_runif_stream(SEED, 5 * N)
pre_draw = 1 + 5 * u[0:N]                         # runif(N, 1, 6)
post_draw = 1 + 5 * u[N:2 * N]                    # runif(N, 1, 6)
lo, hi = np.minimum(pre_draw, post_draw), np.maximum(pre_draw, post_draw)
a, b = 0.01, 0.5
min_draw = lo - (a + (b - a) * u[2 * N:3 * N])    # lo - runif(N, 0.01, 0.5)
max_draw = hi + (a + (b - a) * u[3 * N:4 * N])    # hi + runif(N, 0.01, 0.5)
mean_draw = min_draw + (max_draw - min_draw) * u[4 * N:5 * N]   # runif(N, min, max)

# --- the columns -----------------------------------------------------------------------------
# generated = the recipe's exact output before rounding (clipping to the stated bounds is kept)
COLUMNS = [  # column, exact generated vector, how the value is printed
    ("Age", np.clip(age_draw, 45, 60), "trunc"),
    ("BMI", np.clip(bmi_draw, 20, 26), "round1"),
    ("PreLDL", pre_draw, "round2"),
    ("PostLDL", post_draw, "round2"),
    ("MinLDL", min_draw, "round2"),
    ("MaxLDL", max_draw, "round2"),
    ("MeanLDL", mean_draw, "round2"),
]
PRINT = {"trunc": np.trunc, "round1": lambda v: np.round(v, 1), "round2": lambda v: np.round(v, 2)}
# 0/1 columns: published 1 where the uniform draw exceeds a threshold. The thresholds are not given by
# the paper; each is the roundest value inside the interval the published values allow.
BINARY = [("Male", u_male, 0.395), ("Hyperlipemia", u_hyperlip, 0.675), ("Diabetes", u_diabetes, 0.8495),
          ("Coronary.heart.disease", u_chd, 0.95)]

# --- compare with the published workbook -----------------------------------------------------
pub = list(csv.DictReader(open(HERE / "Table_1_sheet1.csv", encoding="utf-8")))
assert len(pub) == len(ROWS) == 266

out = [{"sheet_row": i + 2, "Group": r["Group"], "vector_element": int(ROWS[i])} for i, r in enumerate(pub)]
failures = []                                     # claimed cells that differ, or listed cells that match
n_claimed = 0
tally = {}
for name, vec, how in COLUMNS:
    gen = vec[ROWS]
    printed = PRINT[how](gen)
    listed = set(NOT_REPRODUCED.get(name, []))
    ok = 0
    for i, r in enumerate(pub):
        p, g = float(r[name]), float(gen[i])
        d = p - g
        out[i][f"{name}_published"] = r[name]
        out[i][f"{name}_generated"] = repr(g)
        out[i][f"{name}_diff"] = "0" if d == 0 else f"{d:.2e}"
        same = abs(float(printed[i]) - p) < 1e-9
        ok += same
        if same == ((i + 2) in listed):
            failures.append(f"{name} sheet row {i + 2}: " + ("listed as not reproduced but matches" if same else "claimed but differs"))
    tally[name] = ok
    n_claimed += ok

bin_tally, thresholds = {}, {}
for name, vec, thr in BINARY:
    uu = vec[ROWS]
    v = np.array([int(r[name]) for r in pub])
    pred = (uu > thr).astype(int)
    thresholds[name] = (thr, uu[(v == 0) & (uu <= thr)].max(), uu[(v == 1) & (uu > thr)].min())
    listed = set(NOT_REPRODUCED_BINARY.get(name, []))
    for i, r in enumerate(pub):
        out[i][f"{name}_published"] = r[name]
        out[i][f"{name}_generated"] = repr(float(uu[i]))      # the uniform draw
        out[i][f"{name}_diff"] = ""                           # categorical: compared as text, see README
        same = pred[i] == v[i]
        if same == ((i + 2) in listed):
            failures.append(f"{name} sheet row {i + 2}: " + ("listed as not reproduced but matches" if same else "claimed but differs"))
    bin_tally[name] = int((pred == v).sum())
    n_claimed += bin_tally[name]

with open(HERE / "compare.csv", "w", newline="", encoding="utf-8") as f:
    w = csv.DictWriter(f, list(out[0]))
    w.writeheader()
    w.writerows(out)

print(f"Age draws clipped to the bounds: {int((age_draw[ROWS] < 45).sum())} below 45, {int((age_draw[ROWS] >= 60).sum())} at or above 60 (of 266 rows)")
print(f"BMI draws clipped to the bounds: {int((np.round(bmi_draw[ROWS], 1) < 20).sum())} below 20, {int((np.round(bmi_draw[ROWS], 1) > 26).sum())} above 26 (of 266 rows)")
for name, ok in tally.items():
    print(f"{name}: {ok} of {len(pub)} cells reproduced" + ("" if ok == len(pub) else f" ({len(pub) - ok} differ, listed in NOT_REPRODUCED)"))
for name, ok in bin_tally.items():
    thr, below, above = thresholds[name]
    print(f"{name}: {ok} of {len(pub)} cells equal (uniform draw > {thr}); draws of published 0s reach {below:.4f}, "
          f"draws of published 1s start at {above:.4f}" + ("" if ok == len(pub) else " (1 cell differs, listed)"))
# for comparison: Min, Max and Mean rebuilt from the published Pre and Post (the exact draw where a published
# cell equals the recipe, the published 2-decimal value where it does not) instead of the recipe's own Pre and Post
pre_pub = np.array([float(r["PreLDL"]) for r in pub])
post_pub = np.array([float(r["PostLDL"]) for r in pub])
pre_pub = np.where(np.round(pre_draw[ROWS], 2) == pre_pub, pre_draw[ROWS], pre_pub)
post_pub = np.where(np.round(post_draw[ROWS], 2) == post_pub, post_draw[ROWS], post_pub)
alt_min = np.minimum(pre_pub, post_pub) - (a + (b - a) * u[2 * N:3 * N][ROWS])
alt_max = np.maximum(pre_pub, post_pub) + (a + (b - a) * u[3 * N:4 * N][ROWS])
alt_mean = alt_min + (alt_max - alt_min) * u[4 * N:5 * N][ROWS]
alt = {"MinLDL": alt_min, "MaxLDL": alt_max, "MeanLDL": alt_mean}
print("Min/Max/Mean rebuilt from the published Pre and Post instead: " + ", ".join(
    f"{k} {int((np.round(v, 2) == np.array([float(r[k]) for r in pub])).sum())} of {len(pub)}" for k, v in alt.items())
    + " cells equal (the recipe's own draws: " + ", ".join(f"{k} {tally[k]}" for k in alt) + ")")
n_listed = sum(len(x) for x in NOT_REPRODUCED.values()) + sum(len(x) for x in NOT_REPRODUCED_BINARY.values())
if failures:
    print("\nFAIL:\n  " + "\n  ".join(failures))
    sys.exit(1)
print(f"\n{n_claimed} of {n_claimed} claimed cells reproduced exactly (Age, BMI, 0/1 columns at their thresholds, and the LDL "
      f"cells that follow the recipe); {n_listed} other cells are listed as not reproduced.")
sys.exit(0)
