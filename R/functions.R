# =============================================================================
# functions.R — helpers for the PBC report (Table 1, SMD, formatting)
# =============================================================================

# ---- Number formatting ------------------------------------------------------
fmt_num <- function(x, d = 1) formatC(x, format = "f", digits = d, big.mark = ",")

fmt_p <- function(p) {
  ifelse(is.na(p), "",
         ifelse(p < 0.001, "<0.001", formatC(p, format = "f", digits = 3)))
}

fmt_ci <- function(est, lo, hi, d = 2, sep = "–") {
  sprintf("%s (%s%s%s)", fmt_num(est, d), fmt_num(lo, d), sep, fmt_num(hi, d))
}

fmt_pct <- function(n, N, d = 1) sprintf("%d (%s)", n, fmt_num(100 * n / N, d))

# ---- Standardised mean differences -----------------------------------------
# Continuous: difference in means / pooled SD (Austin 2009). For skewed labs
# the SMD is computed on the log scale, matching how they enter the models.
smd_cont <- function(x, g) {
  lv <- levels(g)
  a <- x[g == lv[1]]; b <- x[g == lv[2]]
  (mean(b, na.rm = TRUE) - mean(a, na.rm = TRUE)) /
    sqrt((var(a, na.rm = TRUE) + var(b, na.rm = TRUE)) / 2)
}

# Categorical (k levels): multivariate Mahalanobis SMD (Yang & Dalton 2012).
smd_cat <- function(x, g) {
  lv <- levels(g)
  x  <- droplevels(factor(x))
  pa <- prop.table(table(x[g == lv[1]]))
  pb <- prop.table(table(x[g == lv[2]]))
  pa <- pa[-1]; pb <- pb[-1]                 # drop reference level
  k  <- length(pa)
  S  <- matrix(0, k, k)
  for (i in seq_len(k)) for (j in seq_len(k)) {
    S[i, j] <- if (i == j) (pa[i] * (1 - pa[i]) + pb[i] * (1 - pb[i])) / 2
               else -(pa[i] * pa[j] + pb[i] * pb[j]) / 2
  }
  d <- as.numeric(pb - pa)
  sqrt(as.numeric(t(d) %*% solve(S) %*% d))
}

# ---- Table 1 ----------------------------------------------------------------
# spec: data.frame(var, label, type) with type in
#   "mean"   mean (SD)
#   "median" median [IQR]   (SMD computed on log scale)
#   "cat"    n (%) for every level
#   "bin"    n (%) for the "Yes" level only
make_table1 <- function(data, group, spec) {
  g    <- droplevels(data[[group]])
  grps <- c(levels(g), "Total")
  idx  <- c(lapply(levels(g), function(l) which(g == l)),
            list(seq_len(nrow(data))))
  Ns   <- vapply(idx, length, integer(1))

  rows <- list()
  add  <- function(label, vals, smd = NA, indent = FALSE, header = FALSE) {
    rows[[length(rows) + 1]] <<- data.frame(
      Characteristic = label, t(setNames(vals, grps)), SMD = smd,
      indent = indent, check.names = FALSE, stringsAsFactors = FALSE)
  }
  miss_row <- function(x) {
    nm <- vapply(idx, function(i) sum(is.na(x[i])), integer(1))
    if (sum(nm) > 0) add("Missing, n", as.character(nm), indent = TRUE)
  }

  for (r in seq_len(nrow(spec))) {
    v <- spec$var[r]; lab <- spec$label[r]; type <- spec$type[r]
    x <- data[[v]]
    if (type == "mean") {
      vals <- vapply(idx, function(i)
        sprintf("%s (%s)", fmt_num(mean(x[i], na.rm = TRUE), 1),
                fmt_num(sd(x[i], na.rm = TRUE), 1)), character(1))
      add(lab, vals, smd_cont(x, g))
      miss_row(x)
    } else if (type == "median") {
      d <- if (max(x, na.rm = TRUE) > 100) 0 else if (max(x, na.rm = TRUE) > 20) 1 else 1
      vals <- vapply(idx, function(i) {
        q <- quantile(x[i], c(.5, .25, .75), na.rm = TRUE)
        sprintf("%s [%s, %s]", fmt_num(q[1], d), fmt_num(q[2], d), fmt_num(q[3], d))
      }, character(1))
      add(lab, vals, smd_cont(log(x), g))
      miss_row(x)
    } else if (type == "bin") {
      vals <- vapply(idx, function(i) {
        xi <- x[i]; fmt_pct(sum(xi == "Yes", na.rm = TRUE), sum(!is.na(xi)))
      }, character(1))
      add(lab, vals, smd_cat(x, g))
      miss_row(x)
    } else if (type == "cat") {
      add(lab, rep("", length(grps)), smd_cat(x, g))
      for (l in levels(x)) {
        vals <- vapply(idx, function(i) {
          xi <- x[i]; fmt_pct(sum(xi == l, na.rm = TRUE), sum(!is.na(xi)))
        }, character(1))
        add(l, vals, indent = TRUE)
      }
      miss_row(x)
    }
  }
  out <- do.call(rbind, rows)
  names(out)[match(grps, names(out))] <- sprintf("%s (N = %d)", grps, Ns)
  out
}

# ---- Tidy a pooled / single Cox model into a display table ------------------
term_labels <- c(
  "armD-penicillamine"         = "D-penicillamine vs placebo",
  "age10"                      = "Age (per 10 years)",
  "sexMale"                    = "Male vs female",
  "edemaUntreated or resolved" = "Oedema: untreated or resolved vs none",
  "edemaDespite diuretics"     = "Oedema: despite diuretics vs none",
  "log2_bili"                  = "Bilirubin (per doubling)",
  "albumin"                    = "Albumin (per 1 g/dL)",
  "log2_protime"               = "Prothrombin time (per doubling)",
  "stage_grp3"                 = "Histologic stage 3 vs 1–2",
  "stage_grp4"                 = "Histologic stage 4 vs 1–2",
  "log2_copper"                = "Urine copper (per doubling)",
  "log2_ast"                   = "AST (per doubling)",
  "tt(log2_protime)"           = "Prothrombin time × log(time)"
)

tidy_cox <- function(fit) {
  s <- summary(fit)
  data.frame(term = rownames(s$coefficients),
             estimate = s$conf.int[, 1],
             conf.low = s$conf.int[, 3], conf.high = s$conf.int[, 4],
             p.value  = s$coefficients[, ncol(s$coefficients)],
             row.names = NULL)
}

tidy_pool <- function(pooled) {
  s <- summary(pooled, conf.int = TRUE, exponentiate = TRUE)
  data.frame(term = as.character(s$term), estimate = s$estimate,
             conf.low = s[["2.5 %"]], conf.high = s[["97.5 %"]],
             p.value = s$p.value, row.names = NULL)
}
