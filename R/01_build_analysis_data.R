# =============================================================================
# 01_build_analysis_data.R
# Mayo Clinic PBC trial — data quality control and analysis dataset build
#
# Input : survival::pbc (raw, as distributed)
# Output: data/adpbc.rds        analysis dataset (all 418 patients, flagged)
#         data/adpbc.csv        same, CSV
#         data/data_dictionary.csv
#         output/qc_log.csv     one row per QC check, PASS / WARN / FAIL
#
# Any FAIL stops the pipeline. See SAP section 6.
# =============================================================================

suppressPackageStartupMessages({
  library(survival)
  library(dplyr)
})

dir.create("data",   showWarnings = FALSE)
dir.create("output", showWarnings = FALSE)

raw <- survival::pbc

# -----------------------------------------------------------------------------
# 1. QC framework
# -----------------------------------------------------------------------------
qc_log <- data.frame(
  id = integer(), domain = character(), check = character(),
  n_flagged = integer(), result = character(), detail = character(),
  stringsAsFactors = FALSE
)

qc <- function(domain, check, flagged, fail_if_any = TRUE, detail = "") {
  flagged <- as.logical(flagged)
  flagged[is.na(flagged)] <- FALSE
  n <- sum(flagged)
  result <- if (n == 0) "PASS" else if (fail_if_any) "FAIL" else "WARN"
  if (n > 0 && detail == "") {
    ids <- raw$id[flagged]
    detail <- paste0("ids: ", paste(head(ids, 15), collapse = ", "),
                     if (length(ids) > 15) ", ..." else "")
  }
  qc_log[nrow(qc_log) + 1, ] <<- list(nrow(qc_log) + 1L, domain, check,
                                      as.integer(n), result, detail)
  invisible(n)
}

# Helper for range checks: flags non-missing values outside [lo, hi]
out_of_range <- function(x, lo, hi) !is.na(x) & (x < lo | x > hi)

# -----------------------------------------------------------------------------
# 2. Structural checks
# -----------------------------------------------------------------------------
expected_vars <- c("id", "time", "status", "trt", "age", "sex", "ascites",
                   "hepato", "spiders", "edema", "bili", "chol", "albumin",
                   "copper", "alk.phos", "ast", "trig", "platelet", "protime",
                   "stage")

qc("Structure", "All expected variables present",
   !(expected_vars %in% names(raw)),
   detail = paste(setdiff(expected_vars, names(raw)), collapse = ", "))
qc("Structure", "Total records = 418 (published cohort size)",
   nrow(raw) != 418, detail = paste("n =", nrow(raw)))
qc("Structure", "Patient ID unique", duplicated(raw$id))
qc("Structure", "Patient ID non-missing", is.na(raw$id))

# -----------------------------------------------------------------------------
# 3. Randomisation / design consistency
# -----------------------------------------------------------------------------
qc("Design", "Randomised records = 312",
   sum(!is.na(raw$trt)) != 312,
   detail = paste("n randomised =", sum(!is.na(raw$trt))))
qc("Design", "Treatment code in {1, 2} when present",
   !is.na(raw$trt) & !(raw$trt %in% c(1, 2)))
qc("Design", "Treatment missing iff id > 312 (non-randomised block)",
   is.na(raw$trt) != (raw$id > 312))

# -----------------------------------------------------------------------------
# 4. Outcome checks
# -----------------------------------------------------------------------------
qc("Outcome", "Follow-up time non-missing", is.na(raw$time))
qc("Outcome", "Follow-up time > 0 days", !is.na(raw$time) & raw$time <= 0)
# Hard limit: nothing can exceed 15 years. Soft limit: enrolment began Jan 1974
# and the data cut is July 1986 (~12.5 years), so longer follow-up is flagged
# for review. (id 325, a non-randomised patient, is flagged at 13.1 years; it is
# retained and does not enter any treatment comparison.)
qc("Outcome", "Follow-up time <= 15 years (hard limit)",
   !is.na(raw$time) & raw$time > 15 * 365.25)
qc("Outcome", "Follow-up time <= 12.5 years (nominal Jan 1974 - Jul 1986 span)",
   !is.na(raw$time) & raw$time > 12.5 * 365.25, fail_if_any = FALSE)
qc("Outcome", "Status code in {0 censored, 1 transplant, 2 dead}",
   !(raw$status %in% c(0, 1, 2)))

# -----------------------------------------------------------------------------
# 5. Categorical code checks
# -----------------------------------------------------------------------------
qc("Coding", "Sex in {m, f}", !(as.character(raw$sex) %in% c("m", "f")))
for (v in c("ascites", "hepato", "spiders")) {
  qc("Coding", sprintf("%s in {0, 1} when present", v),
     !is.na(raw[[v]]) & !(raw[[v]] %in% c(0, 1)))
}
qc("Coding", "Edema in {0, 0.5, 1}", !(raw$edema %in% c(0, 0.5, 1)))
qc("Coding", "Histologic stage in {1, 2, 3, 4} when present",
   !is.na(raw$stage) & !(raw$stage %in% 1:4))

# -----------------------------------------------------------------------------
# 6. Plausible range checks (physiological limits; FAIL = impossible value)
# -----------------------------------------------------------------------------
ranges <- list(
  #          lo     hi      unit
  age      = c(18,   100),  # years
  bili     = c(0.1,  50),   # mg/dL
  albumin  = c(1,    6),    # g/dL
  protime  = c(7,    25),   # seconds
  copper   = c(0,    1000), # ug/day (urine)
  alk.phos = c(20,   20000),# U/L
  ast      = c(5,    1000), # U/mL
  chol     = c(50,   2500), # mg/dL
  trig     = c(10,   1000), # mg/dL
  platelet = c(10,   1000)  # x10^3 / mm^3
)
for (v in names(ranges)) {
  qc("Range", sprintf("%s within [%g, %g]", v, ranges[[v]][1], ranges[[v]][2]),
     out_of_range(raw[[v]], ranges[[v]][1], ranges[[v]][2]))
}

# -----------------------------------------------------------------------------
# 7. Statistical outlier screen (WARN only — values are kept, just reviewed)
#    Flag values more than 3 IQR beyond the quartiles on the log scale.
# -----------------------------------------------------------------------------
for (v in c("bili", "copper", "alk.phos", "ast", "chol", "trig", "protime")) {
  lx <- log(raw[[v]])
  q  <- quantile(lx, c(.25, .75), na.rm = TRUE)
  k  <- 3 * diff(q)
  qc("Outlier", sprintf("%s extreme on log scale (>3 IQR)", v),
     !is.na(lx) & (lx < q[1] - k | lx > q[2] + k), fail_if_any = FALSE)
}

# -----------------------------------------------------------------------------
# 8. Missingness checks
# -----------------------------------------------------------------------------
core <- c("id", "time", "status", "age", "sex", "edema", "bili", "albumin")
for (v in core) {
  qc("Missing", sprintf("%s complete in full cohort (core variable)", v),
     is.na(raw[[v]]))
}
rand <- !is.na(raw$trt)
for (v in c("ascites", "hepato", "spiders", "alk.phos", "ast", "protime",
            "stage")) {
  qc("Missing", sprintf("%s complete in randomised cohort", v),
     rand & is.na(raw[[v]]), fail_if_any = FALSE)
}
for (v in c("chol", "trig", "copper", "platelet")) {
  n_miss <- sum(rand & is.na(raw[[v]]))
  qc("Missing", sprintf("%s missing in randomised cohort (expected; imputed)", v),
     rand & is.na(raw[[v]]), fail_if_any = FALSE,
     detail = sprintf("%d of %d (%.1f%%)", n_miss, sum(rand),
                      100 * n_miss / sum(rand)))
}

# -----------------------------------------------------------------------------
# 9. Halt on failure
# -----------------------------------------------------------------------------
write.csv(qc_log, "output/qc_log.csv", row.names = FALSE)
cat(sprintf("QC: %d checks | PASS %d | WARN %d | FAIL %d\n",
            nrow(qc_log), sum(qc_log$result == "PASS"),
            sum(qc_log$result == "WARN"), sum(qc_log$result == "FAIL")))
if (any(qc_log$result == "FAIL")) {
  print(qc_log[qc_log$result == "FAIL", ])
  stop("QC failures found — see output/qc_log.csv. Pipeline halted.")
}

# -----------------------------------------------------------------------------
# 10. Derive analysis dataset (ADPBC)
# -----------------------------------------------------------------------------
yn <- function(x) factor(x, levels = c(0, 1), labels = c("No", "Yes"))

adpbc <- raw %>%
  transmute(
    id,
    randomised = !is.na(trt),
    arm = factor(trt, levels = c(2, 1),
                 labels = c("Placebo", "D-penicillamine")),
    # Outcomes
    time_days  = time,
    time_yr    = time / 365.25,
    status_raw = status,
    death      = as.integer(status == 2),       # primary: transplant censored
    death_tx   = as.integer(status %in% 1:2),   # secondary: death or transplant
    status_cr  = factor(status, levels = 0:2,
                        labels = c("Censored", "Transplant", "Death")),
    # Demographics
    age,
    age10 = age / 10,
    sex   = factor(sex, levels = c("f", "m"), labels = c("Female", "Male")),
    # Clinical signs
    ascites = yn(ascites),
    hepato  = yn(hepato),
    spiders = yn(spiders),
    edema   = factor(edema, levels = c(0, 0.5, 1),
                     labels = c("None", "Untreated or resolved",
                                "Despite diuretics")),
    # stage_grp must be derived from the numeric source BEFORE stage is
    # overwritten as a factor (transmute evaluates sequentially).
    stage_grp = factor(ifelse(stage <= 2, "1-2", as.character(stage)),
                       levels = c("1-2", "3", "4")),
    stage   = factor(stage, levels = 1:4),
    # Laboratory values (original units)
    bili, albumin, protime, copper, alk.phos, ast, chol, trig, platelet,
    # log2 transforms (HR per doubling)
    log2_bili    = log2(bili),
    log2_protime = log2(protime),
    log2_copper  = log2(copper),
    log2_ast     = log2(ast),
    log2_alkphos = log2(alk.phos),
    log2_chol    = log2(chol),
    log2_trig    = log2(trig)
  )

# Post-derivation consistency checks
stopifnot(
  sum(adpbc$randomised) == 312,
  all(adpbc$death + (adpbc$status_cr == "Transplant") <= 1),
  all(is.na(adpbc$arm) == !adpbc$randomised),
  all(adpbc$time_yr > 0),
  # stage_grp must agree with the numeric source stage
  identical(as.character(adpbc$stage_grp),
            ifelse(is.na(raw$stage), NA,
                   ifelse(raw$stage <= 2, "1-2", as.character(raw$stage)))),
  # derived outcomes must reproduce the source status code
  identical(adpbc$death, as.integer(raw$status == 2)),
  identical(as.integer(adpbc$status_cr) - 1L, as.integer(raw$status))
)

# Variable labels (used by the report)
labels <- c(
  id = "Patient identifier",
  randomised = "Randomised trial participant (TRUE) vs non-randomised follow-up cohort",
  arm = "Randomised treatment arm",
  time_days = "Days from registration to death, transplant or last contact",
  time_yr = "Years from registration (days / 365.25)",
  status_raw = "Original status code (0 censored, 1 transplant, 2 dead)",
  death = "Primary endpoint: death (1) vs censored incl. transplant (0)",
  death_tx = "Secondary endpoint: death or liver transplant (1) vs censored (0)",
  status_cr = "Competing-risks status",
  age = "Age at registration (years)",
  age10 = "Age at registration (per 10 years)",
  sex = "Sex",
  ascites = "Ascites present",
  hepato = "Hepatomegaly present",
  spiders = "Spider angiomata present",
  edema = "Oedema",
  stage = "Histologic stage (1-4)",
  stage_grp = "Histologic stage, grouped (1-2 / 3 / 4)",
  bili = "Serum bilirubin (mg/dL)",
  albumin = "Serum albumin (g/dL)",
  protime = "Prothrombin time (s)",
  copper = "Urine copper (ug/day)",
  alk.phos = "Alkaline phosphatase (U/L)",
  ast = "Aspartate aminotransferase (U/mL)",
  chol = "Serum cholesterol (mg/dL)",
  trig = "Triglycerides (mg/dL)",
  platelet = "Platelet count (x10^3/mm^3)",
  log2_bili = "log2 serum bilirubin",
  log2_protime = "log2 prothrombin time",
  log2_copper = "log2 urine copper",
  log2_ast = "log2 AST",
  log2_alkphos = "log2 alkaline phosphatase",
  log2_chol = "log2 serum cholesterol",
  log2_trig = "log2 triglycerides"
)
stopifnot(setequal(names(labels), names(adpbc)))
for (v in names(labels)) attr(adpbc[[v]], "label") <- labels[[v]]

source_map <- c(
  randomised = "!is.na(trt)", arm = "trt (2 = Placebo [ref], 1 = DPCA)",
  time_days = "time", time_yr = "time / 365.25", status_raw = "status",
  death = "status == 2", death_tx = "status %in% c(1, 2)",
  status_cr = "status", age10 = "age / 10",
  stage_grp = "stage (1 and 2 combined; n = 16 in stage 1)",
  log2_bili = "log2(bili)", log2_protime = "log2(protime)",
  log2_copper = "log2(copper)", log2_ast = "log2(ast)",
  log2_alkphos = "log2(alk.phos)", log2_chol = "log2(chol)",
  log2_trig = "log2(trig)"
)

dict <- data.frame(
  variable  = names(adpbc),
  label     = unname(labels[names(adpbc)]),
  type      = vapply(adpbc, function(x) class(x)[1], character(1)),
  derivation = ifelse(names(adpbc) %in% names(source_map),
                      source_map[names(adpbc)], "Copied from source"),
  n_missing_all  = vapply(adpbc, function(x) sum(is.na(x)), integer(1)),
  n_missing_rand = vapply(adpbc, function(x) sum(is.na(x[adpbc$randomised])),
                          integer(1)),
  stringsAsFactors = FALSE
)
dict$derivation[is.na(dict$derivation)] <- "Copied from source"

saveRDS(adpbc, "data/adpbc.rds")
write.csv(adpbc, "data/adpbc.csv", row.names = FALSE)
write.csv(dict, "data/data_dictionary.csv", row.names = FALSE)

cat(sprintf("ADPBC written: %d patients (%d randomised), %d variables\n",
            nrow(adpbc), sum(adpbc$randomised), ncol(adpbc)))
