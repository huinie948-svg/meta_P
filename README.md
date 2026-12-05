# Microbial inoculants and soil phosphorus: data and analysis

This repository accompanies the revised manuscript **Context-dependent effects
of microbial inoculants on soil phosphorus availability and plant performance:
A global meta-analysis** (JIA-2026-3878).

The dataset comprises 3,007 observations from 308 studies: 1,114 for soil
available phosphorus (AP), 1,706 for phosphatase activity, and 187 for total
phosphorus (TP). The public dataset omits the inoculum-description and
internal assay-review columns. The workbook retains the analysis-ready assay
type and substrate fields.

## Files

| Path | Contents |
| --- | --- |
| `data_collection.xlsx` | Values-only public extraction workbook |
| `AP/`, `phosphatase/`, `TP/` | Endpoint data, effect sizes, dose-specific inputs and analysis scripts |
| `SEM/` | Inputs and exploratory structural equation model code |
| `map/` | Study-level geographical data and map code |
| `robust_sensitivity_analysis.R` | Sensitivity analyses for assumed sampling correlations and missing variances |
| `robustness_results/` | Archived sensitivity results and R session information |
| `reported_tables/` | Selected tables from the submitted Supplementary Materials |

In the endpoint scripts, `RR` is the natural-log response ratio and `Vi` is
its sampling variance. The public endpoint scripts omit obsolete subgroup
code that depended on the removed inoculum-description fields. The
supplementary CSVs preserve reported results.

## Running the analyses

Run `Rscript robust_sensitivity_analysis.R` from the repository root. Run the
endpoint, SEM and map scripts from their respective directories. Some
endpoint diagnostic sections use interactive file selection. The archived R
versions and package information are in `robustness_results/session_info.txt`.

An archive of the data and code is maintained on Figshare at
https://doi.org/10.6084/m9.figshare.31894483.
