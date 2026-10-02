---
title: "Statistical Analysis Plan"
subtitle: "D-penicillamine versus placebo in primary biliary cholangitis: a reanalysis of the Mayo Clinic PBC trial"
author: "Jose Thomas"
date: "Version 1.0 — 2 October 2026 (finalised before any outcome analysis)"
---

# 1. Background and objective

Primary biliary cholangitis (PBC, formerly primary biliary cirrhosis) is a chronic,
progressive autoimmune liver disease. Between 1974 and 1984 the Mayo Clinic ran a
double-blind, placebo-controlled randomised trial of D-penicillamine (DPCA) in PBC.
The trial data are distributed with R's `survival` package as `pbc`
(Therneau & Grambsch 2000; Fleming & Harrington 1991, Appendix D).

**Primary objective.** Estimate the effect of randomisation to DPCA versus placebo
on overall survival.

**Secondary objectives.** (i) Describe baseline characteristics of the randomised
cohort; (ii) estimate the treatment effect adjusted for prespecified prognostic
factors; (iii) quantify the prognostic association of baseline clinical and
laboratory measures with survival.

# 2. Study design

| Item | Specification |
|---|---|
| Design | Randomised, double-blind, placebo-controlled, parallel-group, single centre |
| Arms | DPCA (`trt = 1`) vs placebo (`trt = 2`) |
| Enrolment | January 1974 – May 1984 |
| Data cut | July 1986 (end of follow-up in the distributed data) |
| Time origin | Date of registration (randomisation) |
| Time scale | Years since registration (days / 365.25) |

The `pbc` data contain 418 patients: 312 randomised trial participants and 106
eligible patients who declined randomisation but consented to baseline measurements
and survival follow-up. The non-randomised patients have no treatment assignment and
have most laboratory variables missing by design.

# 3. Analysis populations

* **Randomised (ITT) population — primary.** All 312 randomised patients, analysed
  in the arm to which they were randomised. Used for every treatment comparison.
* **Full cohort — descriptive only.** All 418 patients. Used only to describe the
  extent and pattern of missingness and to compare randomised and non-randomised
  patients on variables measured in both.

# 4. Endpoints

* **Primary endpoint: death from any cause.** Patients who received a liver
  transplant are censored at the date of transplant; patients alive without
  transplant are censored at last contact. This targets the cause-specific hazard
  of death.
* **Secondary endpoint: transplant-free survival** (composite of death or liver
  transplant, whichever occurs first).

# 5. Statistical methods

## 5.1 Baseline characteristics (Table 1)

Summarised by arm and overall. Continuous variables: mean (SD) for approximately
symmetric variables (age, albumin) and median [IQR] otherwise. Categorical
variables: n (%). The number of missing values is shown for each variable.
In line with CONSORT guidance, no hypothesis tests of baseline balance are
performed; standardised mean differences (SMD) are reported instead, with
|SMD| > 0.10 flagged as a notable imbalance.

## 5.2 Kaplan–Meier analysis

Survival curves by arm will be estimated using the Kaplan–Meier method, with
log–log 95% confidence intervals and a numbers-at-risk table. Median survival and
survival probabilities at 5 and 10 years will be reported. Arms will be compared
with the (unstratified) log-rank test. Median follow-up will be estimated with the
reverse Kaplan–Meier method.

## 5.3 Cox proportional hazards models

* **Primary model (unadjusted):** `Surv(time, death) ~ treatment`. The hazard ratio
  (DPCA vs placebo) with 95% Wald CI is the primary estimate.
* **Prespecified adjusted model:** treatment + age (per 10 years) + sex + oedema
  (none / untreated or resolved / despite diuretics) + log2 bilirubin + albumin +
  log2 prothrombin time + histologic stage (1–2 / 3 / 4) + log2 urine copper +
  log2 AST. Covariates were chosen a priori from the Mayo risk score and
  published PBC prognostic literature, not by data-driven selection. With roughly
  125 expected deaths and 12 model parameters, events per parameter exceed 10.
* Skewed laboratory variables are log2-transformed so each HR is per doubling.
  Ties are handled with the Efron approximation.

**Assumption checks.** Proportional hazards will be assessed using scaled
Schoenfeld residuals (`cox.zph`): global and per-covariate tests, plus plots.
Functional form of continuous covariates will be checked with martingale
residuals. If proportional hazards is clearly violated for a covariate, the
model will be refitted stratifying on that covariate (if categorical) or with a
time-varying coefficient, and both results reported. Violation for treatment
would lead to reporting restricted mean survival time (RMST) at 10 years.

## 5.4 Missing data

* **Assessment.** Missingness will be tabulated by variable and arm in both
  populations, and patterns examined. Missingness in the non-randomised cohort is
  structural (not collected) and is not imputed.
* **Primary handling.** For the adjusted model in the randomised population,
  missing covariate values will be handled by multiple imputation by chained
  equations (`mice`), assuming missing at random. Imputation model: all model
  covariates, treatment, the event indicator and the Nelson–Aalen estimate of
  cumulative hazard (White & Royston 2009), plus auxiliary variables (cholesterol,
  triglycerides, platelets, alkaline phosphatase, ascites, hepatomegaly, spiders).
  Predictive mean matching for continuous variables. m = 20 imputations, 20
  iterations, fixed seed. Estimates pooled with Rubin's rules.
  Convergence checked with trace plots; imputed values compared with observed.
* **Unadjusted primary analysis** has no missing data (treatment, time and status
  are complete).

## 5.5 Sensitivity analyses

1. Adjusted model, complete-case analysis.
2. Transplant-free survival (secondary endpoint): unadjusted and adjusted (MI).
3. Competing risks: Aalen–Johansen cumulative incidence of death and of
   transplant by arm, treating them as competing events.

## 5.6 General conventions

Two-sided tests at α = 0.05. Results are reported as estimates with 95% CIs. No
adjustment for multiplicity is made for secondary analyses; these are interpreted
as supportive. All analyses use R (≥ 4.3) with `survival`, `mice`,
`survminer`. The full analysis is reproducible from `run_all.R`.

# 6. Data quality control

Before analysis, a QC script (`R/01_build_analysis_data.R`) will check:
uniqueness of patient ID; allowed codes for categorical variables; positive
follow-up times; plausible ranges for laboratory values; internal consistency
(e.g. treatment missing iff patient is non-randomised); and agreement of record
counts with the published trial (418 total, 312 randomised). Each check is logged
as PASS / WARN / FAIL. FAIL halts the pipeline. Derived variables are documented
in a data dictionary.

# 7. Deviations

Any deviation from this plan will be listed, with reasons, in the final report.

# References

* Fleming TR, Harrington DP. *Counting Processes and Survival Analysis.* Wiley, 1991.
* Dickson ER, et al. Prognosis in primary biliary cirrhosis: model for decision
  making. *Hepatology* 1989;10:1–7.
* Therneau TM, Grambsch PM. *Modeling Survival Data: Extending the Cox Model.*
  Springer, 2000.
* White IR, Royston P. Imputing missing covariate values for the Cox model.
  *Stat Med* 2009;28:1982–98.
