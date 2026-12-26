# Table 1: clinical characteristics by EPB41L5 group (Low vs High) in four LUAD cohorts.
# RStudio: Source, then choose TCGA, CPTAC, CAS, OncoSG master CSVs and an output folder.
# CLI: Rscript Table1_LUAD_EPB41L5_Clinical_Characteristics.R TCGA CPTAC CAS ONCOSG OUTPUT_DIR
#
# Clinical columns and normalisation are identical to Figure3_LUAD_Smoking_Final.R;
# overall-survival handling is identical to the KM/ROC and Cox scripts.
# Outputs: Table1_LUAD_EPB41L5_by_group.csv (formatted, ready to paste)
#          Table1_LUAD_EPB41L5_tests.csv     (test used and exact P for every row)
#          Table1_LUAD_EPB41L5_columns_used.csv
if (!requireNamespace("survival", quietly = TRUE)) stop("Install the survival package.")
library(survival)

cohorts <- c("TCGA-LUAD", "CPTAC-LUAD", "CAS-LUAD", "OncoSG-LUAD")
os_units <- setNames(c("days", "days", "months", "months"), cohorts)
age_cutoff <- 65

# ---- Same column candidates and normalisation as the Figure 3 script --------
clinical_candidates <- list(
  Age = c("AGE", "age_at_index.demographic", "age_at_index", "age_at_initial_pathologic_diagnosis",
          "age_at_diagnosis", "AGE_AT_DIAGNOSIS", "DIAGNOSIS_AGE", "Age_years"),
  Stage = c("TUMOR_STAGE", "GDC_AJCC_stage_I_IV", "GDC_AJCC_pathologic_stage",
            "ajcc_pathologic_stage.diagnoses", "ajcc_pathologic_stage", "ajcc_pathologic_tumor_stage",
            "AJCC_PATHOLOGIC_TUMOR_STAGE", "PATHOLOGIC_STAGE", "pathologic_stage", "STAGE",
            "tumor_stage", "CLINICAL_STAGE"),
  Sex = c("SEX", "gender.demographic", "gender", "GENDER")
)
smoking_field <- c("TCGA-LUAD" = "GDC_smoking_ever_never", "CPTAC-LUAD" = "GDC_smoking_ever_never",
                   "CAS-LUAD" = "SMOKING_STATUS", "OncoSG-LUAD" = "SMOKING_STATUS")
blank_to_na <- function(x) {
  x <- trimws(x)
  x[x %in% c("", "NA", "N/A", "NaN") | grepl("^\\[|not available|not reported|unknown|discrepan",
                                             x, ignore.case = TRUE)] <- NA
  x
}
norm_age <- function(x) {
  a <- suppressWarnings(as.numeric(gsub("[^0-9.]", "", blank_to_na(x))))
  if (sum(!is.na(a)) && median(a, na.rm = TRUE) > 150) a <- a / 365.25
  a
}
norm_stage <- function(x) {
  s <- toupper(gsub("[[:space:]]+", "", blank_to_na(x)))
  s <- sub("^STAGE", "", s)
  out <- rep(NA_character_, length(s))
  roman <- !is.na(s) & grepl("^(IV|III|II|I)", s)
  out[roman] <- sub("^(IV|III|II|I).*$", "\\1", s[roman])
  digit <- !is.na(s) & !roman & grepl("^[1-4]", s)
  out[digit] <- c("I", "II", "III", "IV")[as.integer(substr(s[digit], 1L, 1L))]
  out
}
norm_sex <- function(x) {
  s <- tolower(blank_to_na(x))
  ifelse(s %in% c("male", "m"), "Male", ifelse(s %in% c("female", "f"), "Female", NA))
}
norm_smoking <- function(x, cohort) {
  s <- tolower(blank_to_na(x))
  map <- switch(cohort,
    "CAS-LUAD" = c("non-smoker" = "No", "smoker" = "Yes"),
    "OncoSG-LUAD" = c("no" = "No", "yes" = "Yes"),
    c("never" = "No", "never smoker" = "No", "ever" = "Yes", "ever smoker" = "Yes"))
  out <- unname(map[s])
  unexpected <- unique(s[!is.na(s) & is.na(out)])
  if (length(unexpected)) warning(cohort, ": unmapped smoking labels treated as unknown: ",
                                  paste(unexpected, collapse = ", "))
  out
}

# ---- Inputs -------------------------------------------------------------------
args <- commandArgs(trailingOnly = TRUE)
if (interactive() && !length(args)) {
  paths <- vapply(cohorts, function(name) {
    message("Select the ", name, " master CSV")
    file.choose()
  }, character(1))
  out <- if (requireNamespace("rstudioapi", quietly = TRUE) && rstudioapi::isAvailable()) {
    rstudioapi::selectDirectory("Select output folder")
  } else if (.Platform$OS.type == "windows") {
    utils::choose.dir(caption = "Select output folder")
  } else readline("Enter output folder path: ")
} else {
  if (length(args) != 5L) stop("Supply four CSVs in cohort order and an output directory.")
  paths <- setNames(args[1:4], cohorts)
  out <- args[5L]
}
if (length(out) != 1L || is.na(out) || !nzchar(out)) stop("No output folder selected.")
if (!dir.exists(out) && !dir.create(out, recursive = TRUE)) stop("Cannot create output folder.")

read_cohort <- function(path, cohort) {
  d <- read.csv(path, check.names = FALSE, colClasses = "character")
  need <- c("Cohort", "Patient_ID", "EPB41L5_group", "OS_time", "OS", "OS_available",
            smoking_field[[cohort]])
  if (!all(need %in% names(d))) stop(cohort, ": missing columns: ",
                                     paste(setdiff(need, names(d)), collapse = ", "))
  if (!nrow(d) || anyNA(d$Patient_ID) || any(!nzchar(trimws(d$Patient_ID))) ||
      !all(d$Cohort %in% cohort) || anyDuplicated(trimws(d$Patient_ID)) ||
      !all(d$EPB41L5_group %in% c("Low", "High"))) stop(cohort, ": invalid master.")
  lower <- tolower(names(d))
  used <- vapply(names(clinical_candidates), function(v) {
    hit <- match(tolower(clinical_candidates[[v]]), lower)
    hit <- hit[!is.na(hit)]
    if (length(hit)) names(d)[hit[1L]] else NA_character_
  }, character(1))
  get <- function(v) if (is.na(used[[v]])) rep(NA_character_, nrow(d)) else d[[used[[v]]]]
  # OS exactly as in the KM / Cox scripts
  unit <- os_units[[cohort]]
  if ("OS_time_unit" %in% names(d) && !all(d$OS_time_unit %in% unit)) stop(cohort, ": OS unit mismatch.")
  time <- suppressWarnings(as.numeric(d$OS_time))
  event <- suppressWarnings(as.integer(d$OS))
  os_ok <- d$OS_available %in% "1" & is.finite(time) & time >= 0 & event %in% 0:1
  data.frame(
    group = factor(d$EPB41L5_group, levels = c("Low", "High")),
    age = norm_age(get("Age")), sex = norm_sex(get("Sex")),
    smoking = norm_smoking(d[[smoking_field[[cohort]]]], cohort),
    stage = norm_stage(get("Stage")),
    os_ok = os_ok,
    months = ifelse(os_ok, time / (if (unit == "days") 30.4375 else 1), NA_real_),
    event = ifelse(os_ok, event, NA_integer_),
    stringsAsFactors = FALSE
  ) -> x
  attr(x, "used") <- data.frame(Cohort = cohort,
                                Variable = c(names(used), "Smoking", "OS"),
                                Master_column = c(unname(used), smoking_field[[cohort]],
                                                  "OS_time / OS / OS_available"))
  x
}

# ---- Formatting helpers ---------------------------------------------------------
fmt_n <- function(k, n) if (n == 0) "0 (NA)" else sprintf("%d (%.1f)", k, 100 * k / n)
fmt_p <- function(p) {
  if (is.na(p)) return("")
  if (p < .001) return("<0.001")
  sprintf("%.3f", p)
}
cat_test <- function(var, group) {
  ok <- !is.na(var)
  tab <- table(factor(var[ok]), group[ok])
  if (nrow(tab) < 2L || any(colSums(tab) == 0)) return(c(P = NA, Test = "Not tested"))
  tryCatch({
    p <- fisher.test(tab, workspace = 2e7)$p.value
    c(P = p, Test = "Fisher's exact")
  }, error = function(e) {
    set.seed(2026)
    p <- fisher.test(tab, simulate.p.value = TRUE, B = 100000)$p.value
    c(P = p, Test = "Fisher test with Monte Carlo P (100000 replicates)")
  })
}
median_followup <- function(m, e) {  # reverse Kaplan-Meier
  ok <- !is.na(m)
  if (!any(ok)) return(NA_real_)
  fit <- survfit(Surv(m[ok], 1 - e[ok]) ~ 1)
  unname(summary(fit)$table["median"])
}

build_cohort <- function(x, cohort) {
  g <- x$group
  n <- table(g)
  rows <- list()
  add <- function(char, level, low, high, p = NA, test = "") {
    rows[[length(rows) + 1L]] <<- data.frame(Characteristic = char, Level = level,
                                            Low = low, High = high, P = p, Test = test,
                                            stringsAsFactors = FALSE)
  }
  add("Patients, n", "", as.character(n[["Low"]]), as.character(n[["High"]]))
  # Age
  med <- function(v) if (all(is.na(v))) "NA" else {
    q <- quantile(v, c(.5, .25, .75), na.rm = TRUE, names = FALSE)
    sprintf("%.0f (%.0f–%.0f)", q[1], q[2], q[3])
  }
  pa <- if (sum(!is.na(x$age[g == "Low"])) && sum(!is.na(x$age[g == "High"])))
    wilcox.test(age ~ group, data = x, exact = FALSE)$p.value else NA
  add("Age, years", "Median (IQR)", med(x$age[g == "Low"]), med(x$age[g == "High"]),
      pa, "Wilcoxon rank-sum")
  age_grp <- ifelse(is.na(x$age), NA, ifelse(x$age >= age_cutoff, "old", "young"))
  for (lv in c("young", "old")) {
    lab <- if (lv == "young") sprintf("<%d", age_cutoff) else sprintf("≥%d", age_cutoff)
    add("", lab, fmt_n(sum(age_grp[g == "Low"] %in% lv), n[["Low"]]),
        fmt_n(sum(age_grp[g == "High"] %in% lv), n[["High"]]))
  }
  add("", "Unknown", fmt_n(sum(is.na(x$age[g == "Low"])), n[["Low"]]),
      fmt_n(sum(is.na(x$age[g == "High"])), n[["High"]]))
  categorical <- list(
    list(var = "sex", title = "Sex", levels = c("Female", "Male")),
    list(var = "smoking", title = "Smoking status", levels = c("No", "Yes")),
    list(var = "stage", title = "Stage", levels = c("I", "II", "III", "IV")))
  for (cv in categorical) {
    v <- x[[cv$var]]
    tt <- cat_test(v, g)
    for (k in seq_along(cv$levels)) {
      lv <- cv$levels[k]
      add(if (k == 1L) cv$title else "", lv,
          fmt_n(sum(v[g == "Low"] %in% lv), n[["Low"]]),
          fmt_n(sum(v[g == "High"] %in% lv), n[["High"]]),
          if (k == 1L) as.numeric(tt[["P"]]) else NA, if (k == 1L) tt[["Test"]] else "")
    }
    miss <- c(sum(is.na(v[g == "Low"])), sum(is.na(v[g == "High"])))
    add("", "Unknown", fmt_n(miss[1], n[["Low"]]), fmt_n(miss[2], n[["High"]]))
  }
  # Survival follow-up
  os_n <- c(sum(x$os_ok & g == "Low"), sum(x$os_ok & g == "High"))
  add("Overall survival", "Patients with OS data", as.character(os_n[1]), as.character(os_n[2]))
  dead <- c(sum(x$event[g == "Low"] == 1, na.rm = TRUE), sum(x$event[g == "High"] == 1, na.rm = TRUE))
  # No test here: survival differences are tested with log-rank / Cox in Figures 1-2.
  add("", "Deaths", fmt_n(dead[1], os_n[1]), fmt_n(dead[2], os_n[2]))
  add("", "Censored", fmt_n(os_n[1] - dead[1], os_n[1]),
      fmt_n(os_n[2] - dead[2], os_n[2]))
  fu <- c(median_followup(x$months[g == "Low"], x$event[g == "Low"]),
          median_followup(x$months[g == "High"], x$event[g == "High"]))
  add("", "Median follow-up, months", sprintf("%.1f", fu[1]), sprintf("%.1f", fu[2]),
      NA, "Reverse Kaplan-Meier")
  out <- do.call(rbind, rows)
  out$Cohort <- cohort
  out
}

data <- Map(read_cohort, paths, cohorts)
long <- do.call(rbind, Map(build_cohort, data, cohorts))
# Every cohort yields the same rows in the same order, so columns bind by position.
parts <- split(long, factor(long$Cohort, levels = cohorts))
stopifnot(length(unique(vapply(parts, nrow, integer(1)))) == 1L,
          all(vapply(parts, function(p) identical(p$Level, parts[[1L]]$Level), logical(1))))
wide <- parts[[1L]][, c("Characteristic", "Level")]
for (cohort in cohorts) {
  part <- parts[[cohort]]
  short <- sub("-LUAD$", "", cohort)
  wide[[paste(short, "Low")]] <- part$Low
  wide[[paste(short, "High")]] <- part$High
  wide[[paste(short, "P")]] <- vapply(part$P, fmt_p, character(1))
}
# Drop "Unknown" rows that are zero in every cohort.
value_cols <- grep(" (Low|High)$", names(wide), value = TRUE)
empty <- wide$Level == "Unknown" & apply(wide[value_cols], 1, function(v) all(v == "0" | v == "0 (0.0)"))
wide <- wide[!empty, ]
names(wide)[1:2] <- c("Characteristic", "")
notes <- c(
  "Age is summarized as median (interquartile range). Age categories are descriptive.",
  "Categorical values are n (%) of all patients in the corresponding expression group, including patients with unknown values in the denominator.",
  "P values are unadjusted, two-sided, within-cohort comparisons using known values of each characteristic. Age was compared using the Wilcoxon rank-sum test. Categorical comparisons used Fisher's test, with Monte Carlo estimation if exact computation failed.",
  "Smoking (No/Yes) denotes never/ever in TCGA and CPTAC, non-smoker/smoker in CAS, and no/yes as reported in OncoSG.",
  "Stage is the overall stage recorded in each cohort. Death and censoring percentages use patients with evaluable overall survival as the denominator. Median follow-up was estimated by reverse Kaplan-Meier."
)
foot <- wide[rep(1L, length(notes)), , drop = FALSE]
foot[] <- ""
foot[[1L]] <- notes
wide <- rbind(wide, foot)
write.csv(wide, file.path(out, "Table1_LUAD_EPB41L5_by_group.csv"), row.names = FALSE,
          na = "", fileEncoding = "UTF-8")
tests <- long[!is.na(long$P), c("Cohort", "Characteristic", "Level", "Low", "High", "P", "Test")]
write.csv(tests, file.path(out, "Table1_LUAD_EPB41L5_tests.csv"), row.names = FALSE,
          fileEncoding = "UTF-8")
write.csv(do.call(rbind, lapply(data, attr, "used")),
          file.path(out, "Table1_LUAD_EPB41L5_columns_used.csv"), row.names = FALSE)
print(wide, row.names = FALSE)
message("\nValues are n (%) of each EPB41L5 group unless stated; P values compare Low vs High ",
        "within each cohort using known values only.")
message("Saved in: ", normalizePath(out))
