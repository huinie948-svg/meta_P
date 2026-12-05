# Microbial inoculants and soil phosphorus: data and analysis

This repository supports the revised manuscript **Context-dependent effects of
microbial inoculants on soil phosphorus availability and plant performance: A
global meta-analysis** (JIA-2026-3878).

The dataset comprises 3,007 observations from 308 studies: 1,114 for soil
available phosphorus (AP), 1,706 for phosphatase activity, and 187 for total
phosphorus (TP). The public extraction workbook and analysis tables omit the
three inoculum-description columns. The inoculant-type moderator, study
identifiers, outcome measurements, effect sizes and sampling variances are
retained. Older inoculum-description subgroup blocks were removed from the
endpoint scripts because they do not run against the public tables.

## Data and scripts

| Analysis | Inputs and scripts |
| --- | --- |
| Overall models and endpoint analyses | `AP/`, `phosphatase/`, `TP/`; each folder contains its endpoint script, source table, effect-size table and dose-specific files |
| Assumed sampling correlations and missing variances | `robust_sensitivity_analysis.R`; archived results in `robustness_results/` |
| Three-level heterogeneity and dose | `JIA/revision/fit_comment3_three_level.R`, `JIA/revision/fit_comment1_dose_units.R` |
| Stress and amendment subgroups | `JIA/revision/stress_subgroups.R`, `JIA/revision/stress_cr2_checks.R`, `JIA/revision/co_amendment_subgroups.R` |
| Phosphatase assay types and substrates | `JIA/revision/fit_fig3_phosphatase_types.R`, `JIA/revision/fit_phosphatase_substrate_three_enzymes.R`; use `data_collection.xlsx` |
| Predictor importance and exploratory structural equation models | `JIA/revision/run_rfPermute_999.R`, `SEM/SEM.R` |
| Plant phosphorus accumulation | `JIA/revision/summarize_comment4_plant_p_accumulation.py` and `plant_p_observations.csv` in the same folder |
| Geography and field climate | `map/`, `JIA/revision/Geographic_coverage/`, and its `Field_climate/Original_coordinates/` subfolder |

The workbook is a values-only snapshot. Models use the archived effect-size
tables when those were the analysis inputs. In the endpoint scripts, `RR` is
the natural-log response ratio and `Vi` is its sampling variance. The plant
phosphorus input contains reported analysis values and the recorded
cross-endpoint matching decision. The public script reproduces the
study-weighted summaries from those decisions.

`reported_tables/` includes the submitted publication-bias tables (S2–S4),
the AP extraction-method table (S7), and supplementary reporting tables
(S8, S9, S13). These CSVs preserve the results reported in the supplement.
The original scripts for the final publication-bias and AP extraction-method
analyses are not included in this release.

## Running the analyses

Use R 4.5 and install the analysis packages used by each script. Key packages
include `metafor`, `clubSandwich`, `lmerTest`, `readxl`, `multcompView`,
`orchaRd`, `ggplot2`, `patchwork`, `maps`, `piecewiseSEM`, `randomForest`,
and `rfPermute`. The plant phosphorus script requires Python with SciPy and
Matplotlib. The archived session information is in `robustness_results/`.

Run the revision scripts and robustness analysis from the repository root:

```sh
Rscript robust_sensitivity_analysis.R
Rscript JIA/revision/co_amendment_subgroups.R
Rscript JIA/revision/fit_fig3_phosphatase_types.R
python JIA/revision/summarize_comment4_plant_p_accumulation.py
```

Pass `--plot` to the amendment script to generate the panels. Run the legacy
endpoint, SEM and map scripts from their respective directories. Some legacy
diagnostic sections use interactive file selection. The revised analyses and
analysis-ready tables are listed above.

The versioned archive is maintained on Figshare at
https://doi.org/10.6084/m9.figshare.31894483.
