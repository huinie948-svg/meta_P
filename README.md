# Data and code for the published figures and tables

This repository accompanies **Context-dependent effects of microbial
inoculants on soil phosphorus availability and plant performance: A global
meta-analysis** (JIA-2026-3878). It contains the public inputs, selected analysis
code and reported values for the manuscript and its supplement.

The extraction workbook contains 3,007 observations from 308 studies (AP:
1,114; phosphatase activity: 1,706; TP: 187). The public tables omit the three
inoculum-description columns and the workbook's trailing assay-review fields.
The analysis-ready assay type and substrate fields are available in the
workbook. In the analysis tables, `RR` is the natural-log response ratio and
`Vi` is its sampling variance.

| Figure or table | Files |
| --- | --- |
| Figs. 2–4, S4, S6–S10 | Endpoint scripts and data in `AP/`, `phosphatase/`, `TP/`; revised amendment, stress and enzyme panels in `analysis/` |
| Fig. 5A | `analysis/run_rfPermute_999.R` and the corresponding predictor-importance data |
| Fig. 5B–E | `SEM/SEM.R` and its input table |
| Fig. S2; Tables S10–S11 | `map/` and `analysis/Geographic_coverage/` |
| Fig. S5 | `analysis/fit_comment1_dose_units.R`, endpoint input tables and dose summary files |
| Fig. S12 | `analysis/Geographic_coverage/Field_climate/Original_coordinates/` |
| Figs. S13–S14 | Substrate analysis and the plant-phosphorus input, summary and plotting script in `analysis/` |
| Tables S1 and S5 | `robust_sensitivity_analysis.R`, `robustness_results/` and `analysis/fit_comment3_three_level.R` |
| Tables S1–S13 | `reported_tables/`, transcribed from the submitted Supplementary Materials |

Fig. 1 is a conceptual diagram and Fig. S1 summarizes screening. The
submitted numerical results for publication-bias and AP extraction-method
analyses are archived in Tables S2–S4 and S7. The original scripts for the
final Fig. S3 and Fig. S11 analyses are not included.

Run scripts in `analysis/` and `robust_sensitivity_analysis.R` from the
repository root. Run the endpoint, SEM and map scripts from their own
directories. For the stress panels, first run `analysis/stress_subgroups.R
--with-no-stress`, then `analysis/plot_stress_orchard.R`. R session
information for the sensitivity models is in `robustness_results/`.

Figshare: https://doi.org/10.6084/m9.figshare.31894483.
