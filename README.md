# Organotypic slice culture of pancreatic cancer biopsies — analysis code and released data

Code and de-identified data for the analysis reported in the manuscript "Organotypic slice
culture of clinical biopsies for functional drug testing of metastatic pancreatic cancer",
submitted to *npj Precision Oncology* (Seo Laboratory, Medical College of Wisconsin).

Every statistic, table and quantitative figure panel in the manuscript is regenerated from
the tables in `data/` by `run_all.py`. `code/checks/verify_results.py` then compares the
regenerated values against the values printed in the manuscript (34 checks; see
"Verification" below).

The repository also still reproduces the earlier version of this report (submitted to
*Clinical Cancer Research* in September 2026), which analyzed a 10-course matched set that
included PT-023: `python code/checks/verify_results.py --earlier` checks those numbers.

## Layout

    data/                de-identified released data (CSV)
    figures/             figure files as submitted
    code/lib/            shared plotting and panel helpers
    code/analysis/       statistics; runs from data/
    code/figures/        figure builds; run from data/
    code/restricted/     stages requiring inputs not released here (see below)
    code/checks/         PHI screen and results verification
    docs/                data dictionary, de-identification statement, reproducibility notes,
                         statistical analysis plan
    run_all.py           runs every stage that can run from data/
    results/             created by run_all.py; not tracked

## Requirements

Python 3.10 or later and the packages in `requirements.txt`:

    python -m pip install -r requirements.txt

Arial is used for all figure type. Where Arial is absent, matplotlib substitutes a
metrically identical face and the vector output is still tagged Arial, so the PDF and SVG
render with Arial on a machine that has it.

## Reproducing the analysis

    python run_all.py
    python code/checks/verify_results.py            # npj Precision Oncology manuscript
    python code/checks/verify_results.py --earlier  # earlier (CCR) report

`run_all.py` copies `data/` into `results/work/`, runs each stage there, and collects
console output into `results/logs/`, figures into `results/figures/` and derived tables
into `results/tables/`. The released tables are never modified. `--list` prints the stages
and `--only <substring>` runs a subset.

Every resampling routine uses a fixed seed, so repeated runs give identical numbers.

### Where each npj result comes from

| Manuscript item | Stage | Script and settings |
|---|---|---|
| 13-course matched set | `npj_pairs` | `code/analysis/build_pairs_npj.py` writes `pairs_npj.csv`: `pairs_final.csv` without PT-023 (tissue exhausted, excluded from all analyses) plus the three FOLFIRINOX courses in `data/npj_added_courses.csv`, whose ex vivo values are recomputed from the 48-hour wells in `mts_treated_pct_deid.csv` |
| Primary endpoint (viability vs RECIST best response) | `npj_primary_endpoint` | `code/analysis/primary_endpoint_npj.py` |
| Figure 2 | `npj_fig2` | `make_fig2_v2.py` with `FIG2_TIMEPOINT=48 FIG2_EXCLUDE=PT-023 FIG2_ANNOT=minimal` |
| Figure 3 and the 2×2 classification | `npj_fig3` | `make_fig3_v5.py` with `FIG3_PAIRS=pairs_npj.csv FIG3_ANNOT=minimal FIG3_OUTCOME=response FIG3_LAYOUT=row FIG3_PANELC=heat FIG3_TICKS=short` |

The regenerated Figures 2 and 3 match the submitted figure files point for point.

### Verification

All 34 npj checks reproduce except one: the lower bound of the primary endpoint's 95% CI.
The patient-level cluster bootstrap here (4,000 resamples, seed 20260818, the same routine
that draws Figure 3) gives −0.20; the manuscript draft prints −0.23. The point estimate
(+0.54), the upper bound (+0.89) and the exact permutation p (0.20, 576 of 2,880
permutations) all agree.

## What runs here, and what does not

`code/analysis/` and `code/figures/` run from `data/` alone. `code/restricted/` holds the
stages that cannot: they read either the identified source workbooks, the clinical tables
withheld under the release policy, or the histology image files, none of which are part of
this repository. Those scripts are included because they are the provenance of the released
tables and of the figure panels built from images. `docs/REPRODUCIBILITY.md` lists each one
and states what it needs.

## Data

`data/` contains no protected health information. Dates are carried only as integers
relative to each patient's own biopsy, so intervals are preserved and no calendar date is
present. Patients are identified as `PT-001` through `PT-049` and specimens by laboratory
label. The clinical variables released are demographics, treatment intervals and
progression, best overall response, and the genomic findings recorded in the study
worksheet; other clinical metadata is withheld. `docs/PHI_AND_DEIDENTIFICATION.md` states
the procedure and the release policy in full, and `code/checks/check_no_phi.py` is the
screen that enforces it.

## Citation and license

See `CITATION.cff`. Code is released under the MIT License (`LICENSE`). The data files are
released under CC BY 4.0.
