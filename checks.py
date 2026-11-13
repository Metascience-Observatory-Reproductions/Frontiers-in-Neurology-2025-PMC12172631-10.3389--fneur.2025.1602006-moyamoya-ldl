"""Consistency checks on the supplementary Table_1.xlsx of PMC12172631 that need no generator.

Reads Table_1_sheet1.csv (the workbook's Sheet1) and compare.csv (written by replay.py, which holds the
recipe's output next to every published value). Run:  python checks.py   (needs numpy and scipy)
"""
import csv
from pathlib import Path

import numpy as np
from scipy import stats

HERE = Path(__file__).resolve().parent
pub = list(csv.DictReader(open(HERE / "Table_1_sheet1.csv", encoding="utf-8")))
cmp_ = list(csv.DictReader(open(HERE / "compare.csv", encoding="utf-8")))
assert len(pub) == len(cmp_) == 266
col = lambda name: np.array([float(r[name]) for r in pub])
g1 = np.array([r["Group"] == "Group1" for r in pub])           # 64 rows; Table 1's "Yes" column (infarction)
LDL = ["PreLDL", "PostLDL", "MinLDL", "MaxLDL", "MeanLDL"]
ms = lambda x: f"{x.mean():.2f} ± {x.std(ddof=1):.2f}"

print("1. Table 1 of the paper recomputed from the workbook (group 1 = 'Yes' column, 64 rows; group 2 = 'No', 202 rows)")
printed = {  # Table 1 as printed: (Yes, No, p)
    "Age": ("51.31 ± 4.33", "50.55 ± 4.37", 0.226), "BMI": ("23.27 ± 1.69", "23.17 ± 1.69", 0.685),
    "SBP": ("127.73 ± 19.26", "125.97 ± 21.27", 0.555), "DBP": ("78.02 ± 10.76", "78.18 ± 12.21", 0.922),
    "PreLDL": ("3.76 ± 1.19", "3.39 ± 1.35", 0.049), "PostLDL": ("3.85 ± 1.39", "3.39 ± 1.42", 0.027),
    "MinLDL": ("2.76 ± 1.21", "2.20 ± 0.99", 0.002), "MaxLDL": ("4.95 ± 0.98", "4.62 ± 1.09", 0.039),
    "MeanLDL": ("3.78 ± 1.21", "3.42 ± 1.17", 0.036)}
for c, (yes, no, p_printed) in printed.items():
    x = col(c)
    p_t = stats.ttest_ind(x[g1], x[~g1]).pvalue
    p_u = stats.mannwhitneyu(x[g1], x[~g1]).pvalue
    p_calc, test = (p_u, "Mann-Whitney") if c.endswith("LDL") else (p_t, "t test")
    ok = ms(x[g1]) == yes and ms(x[~g1]) == no and abs(p_calc - p_printed) < 0.0006
    print(f"   {c:8s} Yes {ms(x[g1])} (printed {yes}), No {ms(x[~g1])} (printed {no}), "
          f"p = {p_calc:.3f} by {test} (printed {p_printed}) {'-> match' if ok else '-> differs in the last digit(s)'}")
for c, (yes, no, p_printed) in {"Male": (45, 121, 0.134), "Smoking": (36, 112, 0.910), "Hypertension": (32, 79, 0.124),
                                "Hyperlipemia": (26, 61, 0.121), "Diabetes": (7, 26, 0.683),
                                "Coronary.heart.disease": (2, 9, 0.910), "Ischemic.Sympotoms": (54, 181, 0.256)}.items():
    x = col(c)
    a, b = int(x[g1].sum()), int(x[~g1].sum())
    p = stats.chi2_contingency([[a, 64 - a], [b, 202 - b]], correction=False)[1]
    print(f"   {c:22s} Yes {a}, No {b} (printed {yes}, {no}); chi-square p = {p:.3f} (printed {p_printed})"
          + ("" if abs(p - p_printed) < 0.0006 else "  <-- differs"))
for c, p_printed in {"Admission.mRS.score": 0.277, "Suzuki.Stage": 0.935, "Surgical.type": 0.586}.items():
    vals = sorted({r[c] for r in pub})
    t = [[sum(1 for r in pub if r[c] == v and (r["Group"] == "Group1") == k) for k in (True, False)] for v in vals]
    p = stats.chi2_contingency(t, correction=False)[1]
    print(f"   {c:22s} chi-square p = {p:.3f} (printed {p_printed})" + ("" if abs(p - p_printed) < 0.0006 else "  <-- not matched by a chi-square test"))
print("   Everything in Table 1 comes from this sheet, so the paper's group comparisons stand or fall with its cells.")

print("\n2. Pooled statistics quoted in the Results text")
for c, text in {"Age": "50.74 ± 4.36", "PreLDL": "3.48 ± 1.32", "PostLDL": "3.50 ± 1.43", "MinLDL": "2.33 ± 1.07",
                "MaxLDL": "4.70 ± 1.08", "MeanLDL": "3.51 ± 1.19"}.items():
    print(f"   {c:8s} workbook {ms(col(c))}   text {text}" + ("" if ms(col(c)) == text else "   <-- differs"))
print(f"   Male: {int(col('Male').sum())} of 266 = {100 * col('Male').mean():.2f}% (text: 166, 62.41%)")
isch = int(col("Ischemic.Sympotoms").sum())
print(f"   Ischemic symptoms: {isch} of 266 in the workbook and in Table 1 (54 + 181); the text says 202 ischemic-type and 64 "
      f"hemorrhagic-type, which are the two group sizes")

print("\n3. The group comparisons without the cells that differ from the recipe (recipe output rounded to 2 decimals)")
for c in LDL:
    gen = np.array([round(float(r[f"{c}_generated"]), 2) for r in cmp_])
    x = col(c)
    pg = stats.mannwhitneyu(gen[g1], gen[~g1]).pvalue
    pp = stats.mannwhitneyu(x[g1], x[~g1]).pvalue
    print(f"   {c:8s} Yes/No means: recipe {gen[g1].mean():.2f} / {gen[~g1].mean():.2f}, p = {pg:.3f};  "
          f"published {x[g1].mean():.2f} / {x[~g1].mean():.2f}, p = {pp:.3f}")

print("\n4. How the published LDL cells that differ from the recipe differ (published minus recipe, unrounded)")
tot_diff = tot_whole = 0
for c in LDL:
    d = np.array([float(r[f"{c}_published"]) - float(r[f"{c}_generated"]) for r in cmp_])
    bad = np.abs(np.round(np.array([float(r[f"{c}_generated"]) for r in cmp_]), 2) - col(c)) > 1e-9
    whole = bad & (np.abs(d - np.round(d)) < 0.0101)
    tot_diff += bad.sum(); tot_whole += whole.sum()
    print(f"   {c:8s} {bad.sum():2d} cells differ: {whole.sum():2d} by a whole number (±0.01), "
          f"{(bad & ~whole).sum():2d} by other amounts; group 1 {bad[g1].sum()} of 64, group 2 {bad[~g1].sum()} of 202; "
          f"mean difference of the changed cells: group 1 {d[bad & g1].mean():+.2f}, group 2 {d[bad & ~g1].mean():+.2f}")
print(f"   Total {tot_diff} cells, {tot_whole} of them a whole number from the recipe's value")
for c in ("PreLDL", "PostLDL"):
    d = np.array([float(r[f"{c}_published"]) - float(r[f"{c}_generated"]) for r in cmp_])
    bad = np.abs(np.round(np.array([float(r[f"{c}_generated"]) for r in cmp_]), 2) - col(c)) > 1e-9
    k = np.round(d[bad & (np.abs(d - np.round(d)) < 0.0101)]).astype(int)
    print(f"   {c}: whole-number shifts {dict((int(a), int(b)) for a, b in zip(*np.unique(k, return_counts=True)))}")

print("\n5. Internal order of the five LDL columns (Min <= Pre, Post <= Max; Min <= Mean <= Max), published vs recipe")
for label, get in (("published", lambda c, r: float(r[f"{c}_published"])), ("recipe   ", lambda c, r: float(r[f"{c}_generated"]))):
    v = {c: np.array([get(c, r) for r in cmp_]) for c in LDL}
    a = int((v["MinLDL"] > np.minimum(v["PreLDL"], v["PostLDL"]) + 0.005).sum())
    b = int((v["MaxLDL"] < np.maximum(v["PreLDL"], v["PostLDL"]) - 0.005).sum())
    c_ = int(((v["MeanLDL"] < v["MinLDL"] - 0.005) | (v["MeanLDL"] > v["MaxLDL"] + 0.005)).sum())
    print(f"   {label}: Min above the smaller of Pre/Post in {a} rows, Max below the larger in {b} rows, Mean outside [Min, Max] in {c_} rows")
print("   The Methods say Min, Max and Mean 'were calculated' from the measured values.")

print("\n6. Pile-up at the bounds of the clipped normal draws")
age, bmi = col("Age"), col("BMI")
print(f"   Age: {int((age == 45).sum())} rows equal 45 and {int((age == 60).sum())} equal 60 (the recipe clips to 45-60); "
      f"neighbours: 46 -> {int((age == 46).sum())}, 59 -> {int((age == 59).sum())}")
print(f"   BMI: {int((bmi == 20.0).sum())} rows equal 20.0 and {int((bmi == 26.0).sum())} equal 26.0 (clipped to 20-26); "
      f"neighbours: 20.1 -> {int((bmi == 20.1).sum())}, 25.9 -> {int((bmi == 25.9).sum())}")

print("\n7. Shape of the LDL columns")
for c in ("PreLDL", "PostLDL"):
    x = col(c)
    print(f"   {c}: range {x.min():.2f}-{x.max():.2f}; Kolmogorov-Smirnov distance to uniform(1, 6) {stats.kstest(x, 'uniform', args=(1, 5)).statistic:.3f} "
          f"(p = {stats.kstest(x, 'uniform', args=(1, 5)).pvalue:.2f}); share in each of 5 unit bins "
          f"{[round(float(((x >= lo) & (x < lo + 1)).mean()), 2) for lo in range(1, 6)]}")

print("\n8. Smoking and sex")
male, smoke = col("Male"), col("Smoking")
print(f"   Smoking = 1 in {int(smoke[male == 1].sum())} of {int(male.sum())} males and {int(smoke[male == 0].sum())} of {int((male == 0).sum())} females")

print("\n9. Row selection: Group 1 = vector elements 0-63, Group 2 = elements 143-344 of vectors of length 564")
el = [int(r["vector_element"]) for r in cmp_]
print(f"   consecutive within each group: {el[:64] == list(range(64)) and el[64:] == list(range(143, 345))}; "
      f"skipped between the groups: {143 - 64} elements; left over after the last row: {564 - 345}")

print("\n10. Table 2 (ROC cut-offs) against the sheet; the printed 'sensitivity' is the share of group 2 at or below the cut-off")
for c, cut, se, sp, auc_printed in (("PreLDL", 3.035, 0.45545, 0.78125, 0.607), ("PostLDL", 2.815, 0.38119, 0.84375, 0.616),
                                    ("MeanLDL", 3.615, 0.55941, 0.67188, 0.644)):
    x = col(c)
    gen = np.array([round(float(r[f"{c}_generated"]), 2) for r in cmp_])
    auc = lambda v: stats.mannwhitneyu(v[g1], v[~g1]).statistic / (g1.sum() * (~g1).sum())
    print(f"   {c:8s} cut-off {cut}: group 2 share <= cut-off {np.mean(x[~g1] <= cut):.5f} in the published cells, "
          f"{np.mean(gen[~g1] <= cut):.5f} in the recipe's (Table 2: {se}); group 1 share > cut-off "
          f"{np.mean(x[g1] > cut):.5f} (Table 2 specificity: {sp}); AUC from the sheet {auc(x):.3f} (Table 2: {auc_printed})")
