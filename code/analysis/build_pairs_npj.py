"""Build the 13-course matched set analyzed in the npj Precision Oncology manuscript.

Inputs (all in data/):
    pairs_final.csv          the matched courses of the earlier report
    npj_added_courses.csv    three FOLFIRINOX courses added for the npj manuscript
                             (clinical fields from chart abstraction; see DATA_DICTIONARY.md)
    mts_treated_pct_deid.csv per-well MTS values, % of the same-plate DMSO control

Output:
    pairs_npj.csv            13 courses from 9 patients; read by make_fig3_v5.py with
                             FIG3_PAIRS=pairs_npj.csv

Two changes from pairs_final.csv:
  1. PT-023 (Liver Bx 8) is removed. Its tissue was exhausted before the 48-hour readout,
     and the manuscript excludes that biopsy from every analysis.
  2. Three courses are added: PT-019 (PDAC Bx 7), PT-008 (Liver Bx 4) and PT-006 (PDAC Bx 3),
     all FOLFIRINOX. Their ex vivo values are NOT typed in: each is the mean of every 48-hour
     FOLFIRINOX well for that biopsy in mts_treated_pct_deid.csv, and the build fails if that
     mean differs from the value printed in the manuscript by more than 0.05 points.
"""
import pandas as pd

CUT = 70.0                      # >30% inhibition = viability below 70% of control
RANK = {"CR": 3, "PR": 2, "SD": 1, "PD": 0}

p = pd.read_csv("pairs_final.csv")
add = pd.read_csv("npj_added_courses.csv")
wells = pd.read_csv("mts_treated_pct_deid.csv")

n0 = len(p)
p = p[p.study_id != "PT-023"].copy()
assert n0 - len(p) == 3, "expected to remove PT-023's three courses"

rows = []
for _, a in add.iterrows():
    w = wells[(wells["sample"] == a.table2_sample) & (wells.timepoint == "48h")
              & (wells.drug == a.drug)]
    assert len(w), f"no 48-hour {a.drug} wells for {a.table2_sample}"
    val = float(w.pct_of_control.mean())
    assert abs(val - a.expected_mts_pct_of_control) <= 0.05, (
        f"{a.table2_sample}: wells give {val:.2f}, manuscript prints {a.expected_mts_pct_of_control}")
    print(f"  {a.study_id} {a.table2_sample:11s} {a.drug}: {len(w)} wells at 48 h, "
          f"mean {val:.2f}% of control")
    rows.append(dict(study_id=a.study_id, sample_label=a.sample_label, drug=a.drug,
                     mts_pct_of_control=val, regimen=a.regimen, day=a.day,
                     day_stop=a.day_stop, response=a.response, day_progression=None,
                     src=a.src, absday=abs(a.day), flag=False, sens=val < CUT,
                     benefit=a.response in ("CR", "PR", "SD"), rank=RANK[a.response]))

new = pd.DataFrame(rows).astype({"day_progression": "float64"})
out = pd.concat([p, new], ignore_index=True)[p.columns]
assert len(out) == 13 and out.study_id.nunique() == 9, (len(out), out.study_id.nunique())
assert not out.flag.astype(bool).any()
out.to_csv("pairs_npj.csv", index=False)
print(f"pairs_npj.csv: {len(out)} courses from {out.study_id.nunique()} patients")
