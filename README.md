# Reproducing data in "Development and validation of a predictive model for perioperative low-density lipoprotein as a risk factor for postoperative cerebral infarction in Moyamoya disease" with a random number generator

**Summary**

- 2,831 of the 2,926 cells in eleven columns of the paper's supplementary spreadsheet (266 patients) are reproduced exactly by two seed-123 streams: NumPy's legacy generator (Age, BMI and four 0/1 columns) and R's (five LDL columns).
- The 95 remaining cells (94 LDL cells, 1 Hyperlipemia cell) differ from the recipe, many by a whole number. They are listed under "Not explained".
- The paper presents the table as clinical data from "the hospital's electronic medical record system" and does not mention simulation.
- Table 1 (64 vs 202 patients) is recomputed exactly from this sheet. Its five significant LDL differences appear only with the 94 changed cells; with the recipe's values p = 0.23 to 0.89.

## Paper

Wu J., Xu Y., Zhang C., Mu C., Yu L., Xu H., Wang C., Cui Z. "Development and validation of a
predictive model for perioperative low-density lipoprotein as a risk factor for postoperative
cerebral infarction in Moyamoya disease." *Frontiers in Neurology* 2025; 16: 1602006.
[doi:10.3389/fneur.2025.1602006](https://doi.org/10.3389/fneur.2025.1602006) ·
[Europe PMC](https://europepmc.org/article/PMC/PMC12172631).

## Important

Findings discussed in this README file are presented for informational purposes only. Nothing shown or expressed is intended to be an accusation of misconduct against any party, nor should be used in place of an independent investigation by responsible authorities. We believe the material included here is accurate; however, this material has not been independently verified, audited, or tested. We cannot and do not guarantee that it is error-free. Everything here is based on publicly available information, which may be incomplete or in error. Additional information, such as raw data or clarification by the authors, could affect the information presented and any concerns expressed. So far as we know, none of the authors involved in the production of this material have any financial conflicts of interest with the research or researchers discussed.

## Dataset

The supplementary workbook `Table_1.xlsx` has one populated sheet, `Sheet1`, with 266 patient rows
and 20 columns (`Table_1_sheet1.csv` is a transcription of it; Sheet2 and Sheet3 are empty). `Group1`
(64 rows) and `Group2` (202 rows) are Table 1's "Yes" and "No" columns for postoperative cerebral
infarction. The paper describes the data this way:

- Methods, Study design: "This retrospective, single-center study included 266 MMD patients who underwent surgical treatment at The Affiliated Hospital of Qingdao University between 2015 and 2022."
- Methods, Data collection: "Patient demographic data, medical history, laboratory test results, and imaging information were collected from the hospital’s electronic medical record system." The Min, Max and Mean LDL values "were calculated" from these data.
- Data availability: "The original contributions presented in the study are included in the article/Supplementary material, further inquiries can be directed to the corresponding author."

No sentence of the paper says the values were simulated, random or illustrative.

## Finding

Sheet row *i* takes element `ROWS[i]` of vectors of length N = 564: elements 0-63 for Group 1 and
143-344 for Group 2. Both streams are seeded with 123.

```python
import numpy as np

np.random.seed(123); N = 564                                        # Python, NumPy legacy generator
u_male = np.random.rand(N)                                          # Male = 1 where u_male > 0.395
Age = np.trunc(np.clip(np.random.normal(51, 5, N), 45, 60))
BMI = np.round(np.clip(np.random.normal(23.2, 2, N), 20, 26), 1)
np.random.rand(N)                                                   # one vector no published column uses
u_hyperlipemia, u_diabetes, u_chd = (np.random.rand(N) for _ in range(3))   # 1 where > 0.675, 0.8495, 0.95
```

```r
set.seed(123); N <- 564                                             # R
PreLDL  <- runif(N, 1, 6);  PostLDL <- runif(N, 1, 6)               # all five LDL columns printed with 2 decimals
MinLDL  <- pmin(PreLDL, PostLDL) - runif(N, 0.01, 0.5)
MaxLDL  <- pmax(PreLDL, PostLDL) + runif(N, 0.01, 0.5)
MeanLDL <- runif(N, MinLDL, MaxLDL)                                 # uses the unrounded Min and Max
```

- **Age and BMI: 266 of 266 each.** Both are clipped normal draws, Age truncated to an integer. 44 rows
  equal 45 and 10 equal 60, against 13 at 46 and 6 at 59; BMI has 13 rows at 20.0 and 15 at 26.0.
- **Hyperlipemia, Diabetes, Coronary.heart.disease and Male.** Each is 1 where a uniform draw exceeds
  a cut-off; 1,063 of 1,064 cells agree. The paper gives no cut-offs; the four values above are the
  roundest ones the data allow.
- **LDL columns: 1,236 of 1,330.** Pre and Post are uniform on 1-6. Min, Max and Mean are derived from the
  recipe's unrounded Pre and Post draws plus further uniform draws. Built from the published Pre and
  Post instead, they match 226, 232 and 225 of 266 cells (the recipe: 240, 247, 254; `replay.py` prints both).
- Nothing is reseeded: the vectors follow each other in the order shown.

```
python replay.py        # exit 0
2831 of 2831 claimed cells reproduced exactly (Age, BMI, 0/1 columns at their thresholds, and the LDL cells that follow the recipe); 95 other cells are listed as not reproduced.
```

## Published vs generated values

Generated values are rounded as printed; bold marks a cell that differs. `compare.csv` has all
266 rows with the exact generated values and the differences. 0/1 columns show the uniform draw.

<table>
<tr><th>Sheet row</th><th></th><th>Age</th><th>BMI</th><th>PreLDL</th><th>PostLDL</th><th>MinLDL</th><th>MaxLDL</th><th>MeanLDL</th></tr>
<tr><td rowspan="2">2 (Group 1)</td><td>published</td><td>51</td><td>22.6</td><td>2.44</td><td>4.25</td><td>2.37</td><td>4.39</td><td>3.62</td></tr>
<tr><td>generated</td><td>51</td><td>22.6</td><td>2.44</td><td>4.25</td><td>2.37</td><td>4.39</td><td>3.62</td></tr>
<tr><td>generated</td><td>56</td><td>21.5</td><td>4.94</td><td>4.27</td><td>3.98</td><td>5.38</td><td>4.46</td></tr>
<tr><td rowspan="2">4 (Group 1)</td><td>published</td><td>50</td><td>23.4</td><td>3.04</td><td>2.98</td><td>2.70</td><td>4.47</td><td>2.75</td></tr>
<tr><td>generated</td><td>50</td><td>23.4</td><td>3.04</td><td>2.98</td><td>2.70</td><td><b>3.47</b></td><td>2.75</td></tr>
<tr><td rowspan="2">7 (Group 1)</td><td>published</td><td>48</td><td>23.6</td><td>2.23</td><td>5.43</td><td>2.23</td><td>5.76</td><td>5.09</td></tr>
<tr><td>generated</td><td>48</td><td>23.6</td><td><b>1.23</b></td><td>5.43</td><td><b>0.94</b></td><td>5.76</td><td>5.09</td></tr>
<tr><td rowspan="2">65 (Group 1)</td><td>published</td><td>47</td><td>23.7</td><td>2.37</td><td>5.25</td><td>2.09</td><td>5.51</td><td>4.10</td></tr>
<tr><td>generated</td><td>47</td><td>23.7</td><td>2.37</td><td>5.25</td><td>2.09</td><td>5.51</td><td>4.10</td></tr>
<tr><td rowspan="2">66 (Group 2)</td><td>published</td><td>47</td><td>23.8</td><td>1.92</td><td>2.88</td><td>1.55</td><td>4.05</td><td>2.90</td></tr>
<tr><td>generated</td><td>47</td><td>23.8</td><td>1.92</td><td>2.88</td><td>1.55</td><td><b>3.05</b></td><td>2.90</td></tr>
<tr><td rowspan="2">267 (Group 2)</td><td>published</td><td>46</td><td>23.7</td><td>3.43</td><td>5.10</td><td>3.06</td><td>5.41</td><td>3.60</td></tr>
<tr><td>generated</td><td>46</td><td>23.7</td><td>3.43</td><td>5.10</td><td>3.06</td><td>5.41</td><td>3.60</td></tr>
</table>

## Supporting observations (`python checks.py`)

1. **Table 1 comes from this sheet.** Its means, SDs, counts and p-values are recomputed from it,
   including the five LDL rows (Mann-Whitney p = 0.049, 0.027, 0.002, 0.039, 0.036). Small differences:
   two SDs differ by 0.01, the printed p for coronary heart disease (0.910) is 0.641 by chi-square,
   the admission mRS p (0.277) is 0.524, and the pooled MaxLDL SD is 1.07 (text 1.08).
2. **The significant LDL differences depend on the changed cells.** With the recipe's values, the
   group 1 / group 2 means and Mann-Whitney p are: PreLDL 3.48 / 3.45 (0.893), PostLDL 3.72 / 3.48
   (0.232), MinLDL 2.54 / 2.31 (0.381), MaxLDL 4.70 / 4.60 (0.439), MeanLDL 3.60 / 3.44 (0.366). The
   published cells give 0.049, 0.027, 0.002, 0.039 and 0.036.
3. **The 94 changed LDL cells.** 62 are a whole number (±0.01) away from the recipe's value, for example
   1.23 published as 2.23. 16 of 64 Group 1 PreLDL cells are changed against 7 of 202 in Group 2; their
   mean change is +1.11 in Group 1 and -1.70 in Group 2 (PostLDL: +1.04 and -2.83).
4. **The LDL columns disagree with each other.** Published MinLDL exceeds the smaller of Pre and Post in
   6 rows, MaxLDL is below the larger in 1 row, and MeanLDL lies outside [Min, Max] in 4 rows; the recipe's
   values have none.
5. **Table 2 uses the changed cells.** Its sensitivities (0.45545, 0.38119, 0.55941) equal the share of
   Group 2 at or below each cut-off in the published cells (92, 77 and 113 of 202); the recipe's cells give 0.44059, 0.35149 and 0.55446.
6. **Shape.** PreLDL and PostLDL are flat over 1-6 (Kolmogorov-Smirnov distance to uniform(1, 6): 0.073 and 0.031).
7. **Smoking and sex.** No female patient smokes (0 of 100) against 148 of 166 males.
8. **Text and table.** The Results say "202 (75.9%) had ischemic-type Moyamoya disease, and 64 (24.1%)
   had hemorrhagic-type"; the sheet and Table 1 give 235 patients with ischemic symptoms, and 202 and 64
   are the two group sizes.

## Not explained

- **94 LDL cells** (sheet rows, Excel numbering). Why they differ, and who changed them, is unknown.
  - PreLDL (23): 7, 16, 17, 19, 21, 22, 23, 30, 31, 36, 39, 46, 47, 55, 58, 63, 77, 115, 117, 120, 124, 128, 136.
  - PostLDL (14): 15, 16, 17, 23, 29, 31, 32, 37, 72, 233, 237, 240, 253, 259.
  - MinLDL (26): 5, 7, 15, 19, 22, 23, 29, 31, 36, 37, 46, 47, 55, 105, 178, 181, 182, 183, 187, 199, 212, 218, 243, 249, 252, 259.
  - MaxLDL (19): 4, 10, 16, 24, 27, 29, 31, 37, 42, 46, 47, 50, 61, 66, 75, 78, 88, 168, 170.
  - MeanLDL (12): 9, 14, 15, 16, 18, 19, 23, 48, 57, 105, 125, 151.
  - 32 of the 94 differ by amounts that are not whole numbers.
- **Hyperlipemia, sheet row 116.** Published 0 where the draw is 0.9127, above the cut-off.
- **Row selection.** Why Group 1 takes elements 0-63 and Group 2 elements 143-344 of vectors of 564, leaving 79 + 219 elements unused, is unknown. The vector between BMI and Hyperlipemia (`rand(N)`) matches no column.
- **Columns with no generator found:** Group, SBP, DBP, Hypertension, Smoking, Admission.mRS.score, Ischemic.Sympotoms, Suzuki.Stage, Surgical.type. The full-sheet `rngdetect screen` (`screen/full_sheet/`) found only Age, BMI, PreLDL and PostLDL; `python scan_other_columns.py` (`screen/other_columns_scan.txt`) found nothing for them in the NumPy stream. They may come from another procedure, or be real.
- **Table 2.** The specificities and AUCs (0.607, 0.616, 0.644) do not follow from the sheet (AUCs 0.582, 0.592, 0.587).

## Open checks

- Whether the workbook is the study's data or a processed or rebuilt table; the paper cites only "Supplementary material".
- Whether an earlier version of the work (a dissertation or preprint by these authors) exists; none was searched for.
- The original hospital records and the file's edit history, which could explain the changed cells.
- The paper's figures (LASSO, ROC curves, nomogram) were not recomputed.

## Status

- Found with `rngdetect` version 0.1.0 (PMC Open Access supplementary-spreadsheet screen, 2026-11-11).
- Reviewer verdict: *pending*.
- The authors and the journal have not been contacted.
- The repository documents a reproducible numerical match and does not establish how or why the values entered the paper.

## Technical notes

- NumPy's `random_sample` takes two 32-bit words per double and legacy `normal` is the polar method with a cached second value. In doubles of the NumPy stream: `u_male` 0-563, Age 564-1325, BMI 1326-2055, the unused vector 2056-2619, Hyperlipemia 2620-3183, Diabetes 3184-3747, Coronary heart disease 3748-4311.
- R's `runif` takes one 32-bit word per draw (PreLDL 0-563, PostLDL 564-1127, then the next three vectors). `replay.py` rebuilds R's seed scrambling in NumPy; `replay.R` rebuilds NumPy's seeding, doubles and normals in base R.
- The automatic screen's single affine fit left 3 Age values as near misses; the clip and truncation above remove them.

## About this reproduction

> This repository documents one paper. A short script reproduces values that the paper
> presents as data or results exactly from a standard random-number generator with a
> well-known seed. The scripts are self-contained (NumPy, and MATLAB/GNU Octave or R where the
> authors probably used that language), so you do not need to trust any detection tool: run
> them and compare the output with the published values.
>
> The match was replayed independently and reviewed against the paper's text. The scripts and
> this write-up were prepared with AI assistance (Claude Sonnet 5.5); `replay.py` fails unless every
> cell it reports as reproduced equals the published value, and any published cell that does
> not reproduce is listed under "Not explained".
>
> **Reading it.** A reproduced column shows that the published numbers equal a generator's
> output. It does not show how they got there. There can be innocent explanations, such as a
> placeholder table left in by mistake, a disclosed simulation we missed, or undisclosed
> anonymisation. The sections above state what the paper says about the values and what is
> still unexplained.

<!-- rngdetect-kit:start -->
## Generator details

Every block the `rngdetect` screen matched in this paper, with the call that regenerates it.
`rngdetect_replay_kit/` replays each block in a fresh session and checks it cell by cell against the
published values (`published_values.csv` gives each value's sheet and cell). The kit is
written automatically from the screen's fits and covers only those blocks; the sections above
cover the rest of the reproduction.

| block | where | Python (NumPy) | MATLAB / R | stream positions | values reproduced |
|---|---|---|---|---|---|
| F1B1 | Table_1.xlsx [Sheet1], column 'Age' | `np.random.seed(123)`, then `np.random.normal(50.47535175367554, 5.004558305978789, 523)` | — | 458–522 | 54 of 57 |
| F1B2 | Table_1.xlsx [Sheet1], column 'BMI' | `np.random.seed(123)`, then `np.random.normal(23.2, 2, 1086)` | — | 1022–1085 | 56 of 56 |
| F2B1 | Table_1.xlsx [Sheet1], column 'PostLDL' | — (R's generator) | R: `set.seed(123)`, then `runif(874, 1, 6.0)` | 714–873 | 160 of 160 |
| F2B2 | Table_1.xlsx [Sheet1], column 'PreLDL' | — (R's generator) | R: `set.seed(123)`, then `runif(345, 1, 6.0)` | 214–344 | 131 of 131 |
| F2B3 | Table_1.xlsx [Sheet1], column 'PreLDL' | — (R's generator) | R: `set.seed(123)`, then `runif(192, 1, 6.0)` | 155–191 | 37 of 37 |
| F2B4 | Table_1.xlsx [Sheet1], column 'PostLDL' | — (R's generator) | R: `set.seed(123)`, then `runif(628, 1, 6.0)` | 600–627 | 28 of 28 |
| F2B5 | Table_1.xlsx [Sheet1], column 'PostLDL' | — (R's generator) | R: `set.seed(123)`, then `runif(577, 1, 6.0)` | 564–576 | 13 of 13 |
| F2B6 | Table_1.xlsx [Sheet1], column 'PostLDL' | — (R's generator) | R: `set.seed(123)`, then `runif(894, 1, 6.0)` | 882–893 | 12 of 12 |

- **Stream positions** are 0-based draws after seeding. A block starting at position *k* takes
  the values that follow the first *k* draws; the code draws through the block's last position
  and keeps the block's slice (see `replay.py` and `replay.R`).
- **Consecutive blocks.** Blocks under one seed whose positions follow on from each other are
  consistent with one run of the generator drawing them in order.
- **Normal draws** count standard-normal values (NumPy's legacy polar method, generated in pairs).
<!-- rngdetect-kit:end -->

## Files

| file | contents |
|---|---|
| `Table_1_sheet1.csv` | the workbook's Sheet1, transcribed |
| `replay.py`, `replay.R` | the recipe in NumPy and in base R; exit non-zero on any mismatch |
| `compare.csv` | published, generated and difference for every cell |
| `checks.py` | recomputed Table 1, group tests, ordering and shape checks |
| `scan_other_columns.py` | search of the other columns in the NumPy stream |
| `screen/` | saved `rngdetect screen` output for the full sheet, and the scan output |
| `requirements.txt` | `numpy`, `scipy` |
| `rngdetect_replay_kit/` | the `rngdetect` replay kit: `published_values.csv` (each matched value with its sheet and cell), `replay.py`, `replay.R`, and the `compare.csv` they write |

## Run

```
pip install -r requirements.txt
python replay.py
python checks.py
python scan_other_columns.py
Rscript replay.R
cd rngdetect_replay_kit && python replay.py && Rscript replay.R
```

**Funding stated** (funding statement). "The author(s) declare that financial support was received for the research and/or publication of this article. This research was supported by grants from the National Natural Science Foundation of China (no. 82001322)."
