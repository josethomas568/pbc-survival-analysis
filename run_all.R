# =============================================================================
# run_all.R — reproduce the full PBC analysis from raw data to report
#   Rscript run_all.R        (run from the project root)
# =============================================================================
required <- c("survival", "survminer", "mice", "dplyr", "tidyr", "ggplot2",
              "kableExtra", "rmarkdown", "bookdown", "knitr")
missing <- required[!vapply(required, requireNamespace, logical(1), quietly = TRUE)]
if (length(missing)) stop("Install missing packages: ", paste(missing, collapse = ", "))

# UTF-8 locale for correct rendering of en dashes and symbols
for (loc in c("C.UTF-8", "en_US.UTF-8", "English_United States.utf8")) {
  if (nzchar(suppressWarnings(Sys.setlocale("LC_CTYPE", loc)))) break
}

# 1. QC + analysis dataset (halts on any FAIL check)
source("R/01_build_analysis_data.R")

# 2. Statistical analysis plan -> HTML
rmarkdown::pandoc_convert("SAP.md", to = "html5", output = "output/SAP.html",
  options = c("--standalone", "--css=report/style.css", "--embed-resources",
              "--metadata=pagetitle:SAP"), wd = ".")

# 3. Report
rmarkdown::render("report/pbc_report.Rmd", output_dir = "output",
                  knit_root_dir = normalizePath("."), quiet = TRUE)
cat("Done: output/pbc_report.html, output/SAP.html, output/qc_log.csv\n")
