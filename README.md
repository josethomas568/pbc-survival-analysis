# Mayo Clinic PBC trial — clinical survival analysis in R

Reanalysis of the Mayo Clinic randomised trial of D-penicillamine vs placebo in
primary biliary cholangitis (`survival::pbc`), run as a regulated-style analysis:
plan first, scripted QC, documented analysis dataset, then a publication-style report.

**Result:** the drug did not improve survival (hazard ratio 1.06, 95% CI 0.75–1.50; adjusted 0.99, 0.67–1.45).
Bilirubin, age, albumin, oedema and prothrombin time are the strongest predictors of death.

The full report is [`output/pbc_report.html`](output/pbc_report.html). Download it and open it in a browser.

## Run it

```r
# from the project root
Rscript run_all.R
```

Requires R >= 4.3 with: survival, survminer, mice, dplyr, tidyr, ggplot2,
kableExtra, rmarkdown, bookdown, knitr (and pandoc, bundled with RStudio).
Runtime is about 30 seconds.

## Layout

| Path | What it is |
|---|---|
| `SAP.md` | Statistical analysis plan (design, populations, endpoints, methods, missing data, sensitivity analyses) |
| `R/01_build_analysis_data.R` | 54 QC checks (PASS/WARN/FAIL; any FAIL halts) and derivation of the ADPBC analysis dataset |
| `R/functions.R` | Table 1 builder, standardised mean differences, formatting helpers |
| `report/pbc_report.Rmd` | Publication-style report; every number in the text is computed inline |
| `report/style.css` | Report styling (three-line tables, serif body, print-friendly) |
| `run_all.R` | One-command pipeline: QC → dataset → SAP.html → report |
| `data/` | `adpbc.rds`, `adpbc.csv`, `data_dictionary.csv` (generated) |
| `output/` | `pbc_report.html`, `SAP.html`, `qc_log.csv` (generated) |

## Analysis at a glance

- **Population:** 312 randomised patients (ITT); 106 non-randomised patients described only.
- **Primary endpoint:** death, transplant censored. Secondary: transplant-free survival.
- **Methods:** Table 1 with SMDs (no baseline p-values, per CONSORT); Kaplan–Meier with
  log-rank; unadjusted Cox (primary) and prespecified 10-covariate adjusted Cox;
  Schoenfeld and martingale diagnostics; multiple imputation (mice, m = 20, Nelson–Aalen
  cumulative hazard in the imputation model); complete-case, composite-endpoint,
  time-varying-coefficient and competing-risks sensitivity analyses.

Deviations from the SAP (a refined QC threshold and a post hoc spline check) are
listed in Section 5 of the report.
