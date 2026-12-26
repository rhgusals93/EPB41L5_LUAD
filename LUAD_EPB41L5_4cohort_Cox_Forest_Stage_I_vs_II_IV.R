# RStudio: Source, then choose TCGA, CPTAC, CAS, OncoSG and an output folder.
# install.packages(c("survival", "rstudioapi"))
# CLI: Rscript LUAD_EPB41L5_4cohort_Cox_Forest_Stage_I_vs_II_IV.R TCGA CPTAC CAS ONCOSG OUTPUT_DIR

cohorts <- c("TCGA-LUAD", "CPTAC-LUAD", "CAS-LUAD", "OncoSG-LUAD")
units <- setNames(c("days", "days", "months", "months"), cohorts)
packages <- "survival"
missing <- packages[!vapply(packages, requireNamespace, logical(1), quietly = TRUE)]
if (length(missing)) stop("Install missing packages: ", paste(missing, collapse = ", "))
library(survival)
library(grid)

# AACR: minimum line thickness 0.5 pt. R grid lwd 1 = 1/96 in = 0.75 pt,
# so 0.5 pt = 0.667. Clamped inside the drawing helpers: no coordinate changes.
LWMIN <- 0.67

choose_folder <- function() {
  if (requireNamespace("rstudioapi", quietly = TRUE) && rstudioapi::isAvailable()) {
    return(rstudioapi::selectDirectory("Select output folder"))
  }
  if (.Platform$OS.type == "windows") return(utils::choose.dir(caption = "Select output folder"))
  readline("Enter output folder path: ")
}

args <- commandArgs(trailingOnly = TRUE)
if (interactive() && !length(args)) {
  paths <- vapply(cohorts, function(name) {
    message("Select the ", name, " master CSV")
    file.choose()
  }, character(1))
  out <- choose_folder()
} else {
  if (length(args) != 5L) stop("Supply four CSVs in cohort order and an output directory.")
  paths <- setNames(args[1:4], cohorts)
  out <- args[5L]
}
if (length(out) != 1L || is.na(out) || !nzchar(out)) stop("No output folder selected.")
if (!dir.exists(out) && !dir.create(out, recursive = TRUE)) stop("Cannot create output folder.")

fit_cohort <- function(path, cohort) {
  d <- read.csv(path, check.names = FALSE, na.strings = c("", "NA", "Not Reported", "--"))
  age_col <- "AGE"
  sex_col <- "SEX"
  if (cohort == "TCGA-LUAD") {
    prefix <- if ("age_at_index.demographic" %in% names(d)) "" else "Clinical_"
    age_col <- paste0(prefix, "age_at_index.demographic")
    sex_col <- paste0(prefix, "gender.demographic")
  }
  stage_col <- switch(cohort,
    "TCGA-LUAD" = paste0(prefix, "ajcc_pathologic_stage.diagnoses"),
    "CPTAC-LUAD" = "GDC_AJCC_pathologic_stage",
    "CAS-LUAD" = "TUMOR_STAGE",
    "OncoSG-LUAD" = "STAGE")
  stage_text <- toupper(trimws(d[[stage_col]]))
  stage_text <- sub("^STAGE[[:space:]]+", "", stage_text)
  stage_group <- rep(NA_character_, length(stage_text))
  stage_group[grepl("^I[ABC]?[123]?$", stage_text)] <- "I"
  stage_group[grepl("^(IV|III|II)[ABC]?[123]?$", stage_text)] <- "II-IV"
  smoking_col <- if (cohort %in% c("TCGA-LUAD", "CPTAC-LUAD")) {
    "GDC_smoking_ever_never"
  } else "SMOKING_STATUS"
  required <- c("Cohort", "Patient_ID", "OS_time", "OS", "OS_available",
                "EPB41L5_group", "EPB41L5_expression", age_col, sex_col, stage_col, smoking_col)
  if (!all(required %in% names(d))) {
    stop(cohort, ": missing columns: ", paste(setdiff(required, names(d)), collapse = ", "))
  }
  if (!nrow(d) || !all(d$Cohort %in% cohort) || anyNA(d$Patient_ID) ||
      anyDuplicated(d$Patient_ID)) stop(cohort, ": wrong cohort or invalid patient IDs.")
  smoking_text <- tolower(trimws(d[[smoking_col]]))
  smoking_codes <- switch(cohort,
    "CAS-LUAD" = c("non-smoker", "smoker"),
    "OncoSG-LUAD" = c("no", "yes"),
    c("never", "ever"))
  smoking <- factor(match(smoking_text, smoking_codes),
                    levels = 1:2, labels = c("Never", "Ever"))
  unit <- units[[cohort]]
  if ("OS_time_unit" %in% names(d) && !all(d$OS_time_unit %in% unit)) {
    stop(cohort, ": unexpected OS_time_unit.")
  }
  time <- as.numeric(d$OS_time)
  event <- as.integer(d$OS)
  os <- which(d$OS_available == 1 & is.finite(time) & time >= 0 & event %in% 0:1)
  a <- data.frame(
    months = time[os] / (if (unit == "days") 30.4375 else 1),
    event = event[os],
    smoking = smoking[os],
    group = factor(d$EPB41L5_group[os], levels = c("Low", "High")),
    expression = as.numeric(d$EPB41L5_expression[os]),
    stage = factor(stage_group[os], levels = c("I", "II-IV")),
    age10 = as.numeric(d[[age_col]][os]) / 10,
    sex = factor(tolower(trimws(d[[sex_col]][os])), levels = c("female", "male"))
  )
  a$age10[!is.finite(a$age10)] <- NA_real_
  a$expression[!is.finite(a$expression)] <- NA_real_
  specifications <- list(
    "Univariable: High vs Low" = Surv(months, event) ~ group,
    "Univariable: per 1 SD increase" = Surv(months, event) ~ expression_higher_sd,
    "Adjusted for age and sex" = Surv(months, event) ~ group + age10 + sex,
    "Adjusted for age, sex and stage" = Surv(months, event) ~ group + age10 + sex + stage,
    "Adjusted for age, sex, stage and smoking" =
      Surv(months, event) ~ group + age10 + sex + stage + smoking
  )
  do.call(rbind, lapply(names(specifications), function(model) {
    formula <- specifications[[model]]
    variables <- setdiff(all.vars(formula), "expression_higher_sd")
    continuous <- "expression_higher_sd" %in% all.vars(formula)
    if (continuous) variables <- c(variables, "expression")
    sample <- droplevels(a[complete.cases(a[, variables, drop = FALSE]), , drop = FALSE])
    categorical <- intersect(variables, c("group", "sex", "stage", "smoking"))
    if (!nrow(sample) || !sum(sample$event) ||
        any(vapply(sample[categorical], nlevels, integer(1)) < 2L)) {
      stop(cohort, ": insufficient complete cases or events for ", model)
    }
    expression_sd <- NA_real_
    if (continuous) {
      expression_sd <- sd(sample$expression)
      if (!is.finite(expression_sd) || expression_sd <= 0) stop(cohort, ": invalid expression SD.")
      sample$expression_higher_sd <- (sample$expression - mean(sample$expression)) / expression_sd
    }
    fit <- coxph(formula, data = sample, ties = "efron", na.action = na.fail,
                 singular.ok = FALSE, x = TRUE)
    stopifnot(fit$n == nrow(sample), fit$nevent == sum(sample$event))
    stats <- summary(fit)
    ph <- cox.zph(fit)$table
    terms <- rownames(stats$coefficients)
    ph_terms <- c(groupHigh = "group", expression_higher_sd = "expression_higher_sd",
                  age10 = "age10", sexmale = "sex", `stageII-IV` = "stage",
                  smokingEver = "smoking")
    data.frame(
      Cohort = cohort, Model = model, Term = terms, OS_N = length(os),
      N = fit$n, Events = fit$nevent,
      Excluded_from_OS = length(os) - fit$n,
      Low_N = sum(sample$group == "Low", na.rm = TRUE),
      High_N = sum(sample$group == "High", na.rm = TRUE),
      Low_events = sum(sample$event[sample$group %in% "Low"]),
      High_events = sum(sample$event[sample$group %in% "High"]),
      Smoking_source = smoking_col,
      Never_N = sum(sample$smoking == "Never", na.rm = TRUE),
      Ever_N = sum(sample$smoking == "Ever", na.rm = TRUE),
      Unknown_smoking_N = sum(is.na(sample$smoking)),
      Expression_SD = expression_sd,
      HR = stats$conf.int[terms, "exp(coef)"],
      Lower95 = stats$conf.int[terms, "lower .95"],
      Upper95 = stats$conf.int[terms, "upper .95"],
      P = stats$coefficients[terms, "Pr(>|z|)"],
      PH_P = ph[unname(ph_terms[terms]), "p"],
      PH_Global_P = ph["GLOBAL", "p"], Age_source = age_col, Sex_source = sex_col, Stage_source = stage_col,
      Stage_I_N = sum(sample$stage == "I", na.rm = TRUE), Stage_II_IV_N = sum(sample$stage == "II-IV", na.rm = TRUE),
      row.names = NULL
    )
  }))
}

results <- do.call(rbind, Map(fit_cohort, paths, cohorts))
forest <- results[results$Term %in% c("groupHigh", "expression_higher_sd"), ]
if (any(!is.finite(as.matrix(forest[, c("HR", "Lower95", "Upper95", "P")]))) ||
    any(forest$Lower95 <= 0)) stop("A forest estimate has an invalid confidence interval.")
write.csv(results, file.path(out, "LUAD_EPB41L5_Cox_stage_I_vs_II_IV_results.csv"), row.names = FALSE)

draw_forest <- function() {
  grid.newpage()
  ink <- "#202124"
  soft <- "#5F6368"
  label <- function(text, x, y, size = 5.5, just = "centre", bold = FALSE, col = ink) {
    grid.text(text, unit(x, "mm"), unit(y, "mm"), just = just,
              gp = gpar(fontsize = max(size, 5), fontfamily = "sans",
                        fontface = if (bold) "bold" else "plain", col = col))
  }
  rule <- function(x, y, color = "#CED3D7", width = .65, style = 1, arrow = NULL) {
    grid.lines(unit(x, "mm"), unit(y, "mm"), arrow = arrow,
               gp = gpar(col = color, fill = color, lwd = max(width, LWMIN), lty = style, lineend = "butt"))
  }
  band <- function(y0, y1, fill) {
    grid.rect(unit(5, "mm"), unit(y0, "mm"), unit(174, "mm"), unit(y1 - y0, "mm"),
              just = c("left", "bottom"), gp = gpar(fill = fill, col = NA))
  }
  style <- list(
    binary     = list(col = "#BC492B", pch = 21, text = "High vs Low"),
    continuous = list(col = "#356D9A", pch = 22, text = "Per 1 SD increase"),
    age_sex    = list(col = "#BC492B", pch = 21, text = "Age + sex"),
    stage      = list(col = "#007C78", pch = 23, text = "Age + sex + stage"),
    smoking    = list(col = "#614495", pch = 24, text = "Age + sex + stage + smoking"))

  # Log-scale axis with readable ticks
  nice <- c(0.01, 0.02, 0.05, 0.1, 0.2, 0.5, 1, 2, 5, 10)
  lo <- max(nice[nice <= min(1, forest$Lower95)])
  hi <- min(nice[nice >= max(1, forest$Upper95)])
  fx0 <- 86; fx1 <- 138
  xmap <- function(hr) fx0 + (log(hr) - log(lo)) / (log(hi) - log(lo)) * (fx1 - fx0)
  ticks <- nice[nice >= lo & nice <= hi]

  # Header
  label("EPB41L5 expression and overall survival (Cox proportional hazards)", 5, 125, 7, "left", TRUE)
  head_y <- 118
  label("Cohort", 6, head_y, 5.5, "left", TRUE)
  label("Model", 33, head_y, 5.5, "left", TRUE)
  label("N (deaths)", 81, head_y, 5.5, "right", TRUE)
  label("Hazard ratio (95% CI)", (fx0 + fx1) / 2, head_y, 5.5, "centre", TRUE)
  label("HR (95% CI)", 157, head_y, 5.5, "centre", TRUE)
  grid.text(expression(bolditalic(P)), unit(178, "mm"), unit(head_y, "mm"), just = "right",
            gp = gpar(fontsize = 5.5, fontfamily = "sans", col = ink))
  rule(c(5, 179), c(head_y - 2.2, head_y - 2.2), ink, .6)

  row_step <- 3.5
  draw_row <- function(r, y, st) {
    sig <- r$P < .05
    rule(xmap(pmax(c(r$Lower95, r$Upper95), lo)), rep(y, 2), st$col, 1.3)
    grid.points(unit(xmap(r$HR), "mm"), unit(y, "mm"), pch = st$pch,
                size = unit(if (st$pch == 23) 2.1 else 1.8, "mm"),
                gp = gpar(col = st$col, fill = if (sig) st$col else "white", lwd = max(1.1, LWMIN)))
    label(st$text, 33, y, 5.5, "left")
    label(sprintf("%d (%d)", r$N, r$Events), 81, y, 5.5, "right")
    label(sprintf("%.3f (%.3f–%.3f)", r$HR, r$Lower95, r$Upper95), 157, y, 5.5)
    label(format.pval(r$P, digits = 2, eps = .001), 178, y, 5.5, "right", bold = sig)
  }
  section <- function(title, letter, y_top, models) {
    label(letter, 5, y_top, 8, "left", TRUE)
    label(title, 10, y_top, 6.5, "left", TRUE)
    y <- y_top - 4.2
    first <- y + 1.6
    for (i in seq_along(cohorts)) {
      block <- forest[forest$Cohort == cohorts[i], ]
      rows <- lapply(models, function(m) block[block$Model == m$model, ])
      stopifnot(all(vapply(rows, nrow, integer(1)) == 1L))
      height <- length(models) * row_step
      label(cohorts[i], 6, y - (length(models) - 1) * row_step / 2, 5.5, "left", TRUE)
      for (k in seq_along(models)) draw_row(rows[[k]], y - (k - 1) * row_step, style[[models[[k]]$style]])
      y <- y - height - .8
    }
    rule(rep(xmap(1), 2), c(y + .4, first), "#80868B", .6, 2)
    y
  }
  y_end_a <- section("Univariable Cox regression", "a", 112, list(
    list(model = "Univariable: High vs Low", style = "binary"),
    list(model = "Univariable: per 1 SD increase", style = "continuous")))
  y_end_b <- section("Multivariable Cox regression (High vs Low)", "b", y_end_a - 4, list(
    list(model = "Adjusted for age and sex", style = "age_sex"),
    list(model = "Adjusted for age, sex and stage", style = "stage"),
    list(model = "Adjusted for age, sex, stage and smoking", style = "smoking")))

  # Axis
  ay <- y_end_b - 1.5
  rule(c(fx0, fx1), c(ay, ay), ink, .7)
  for (t in ticks) {
    rule(rep(xmap(t), 2), c(ay - .9, ay), ink, .7)
    label(format(t, trim = TRUE, scientific = FALSE, drop0trailing = TRUE), xmap(t), ay - 2.6, 5)
  }
  label("Hazard ratio (log scale)", (fx0 + fx1) / 2, ay - 5.4, 5.5)
  arr <- grid::arrow(length = unit(1.1, "mm"), type = "closed")
  rule(c(xmap(1) - 1.5, xmap(1) - 15), rep(ay - 8.6, 2), soft, .7, arrow = arr)
  rule(c(xmap(1) + 1.5, xmap(1) + 8), rep(ay - 8.6, 2), soft, .7, arrow = arr)
  label("Lower risk in High", xmap(1) - 16, ay - 8.6, 5, "right", col = soft)
  label("Higher risk in High", xmap(1) + 9, ay - 8.6, 5, "left", col = soft)

  # Key
  ky <- ay - 13.5
  kx <- 6
  for (nm in names(style)[-3]) {
    st <- style[[nm]]
    grid.points(unit(kx + 1, "mm"), unit(ky, "mm"), pch = st$pch, size = unit(1.8, "mm"),
                gp = gpar(col = st$col, fill = st$col, lwd = max(1.1, LWMIN)))
    lab <- if (nm == "binary") "High vs Low / age + sex" else st$text
    label(lab, kx + 2.8, ky, 5, "left")
    kx <- kx + 6 + nchar(lab) * 1.05
  }
  grid.points(unit(kx + 1, "mm"), unit(ky, "mm"), pch = 21, size = unit(1.8, "mm"),
              gp = gpar(col = soft, fill = "white", lwd = max(1.1, LWMIN)))
  label("Open symbol: P ≥ 0.05", kx + 2.8, ky, 5, "left")
  label("Stage: I vs II–IV; smoking: no (never) vs yes (ever); age per 10 years.", 6, ky - 3.6, 5,
        "left", col = soft)
}

save_plot <- function(open_device) {
  open_device()
  on.exit(dev.off(), add = TRUE)
  draw_forest()
}
fig_w <- 183
fig_h <- 131
stem <- file.path(out, "LUAD_EPB41L5_Cox_forest_stage_I_vs_II_IV")
save_plot(function() {
  if (capabilities("cairo")) cairo_pdf(paste0(stem, ".pdf"), fig_w / 25.4, fig_h / 25.4)
  else pdf(paste0(stem, ".pdf"), fig_w / 25.4, fig_h / 25.4, useDingbats = FALSE)
})
save_plot(function() png(paste0(stem, ".png"), width = fig_w, height = fig_h,
                         units = "mm", res = 600, bg = "white"))
print(forest[, c("Cohort", "Model", "N", "Events", "HR", "Lower95", "Upper95", "P")], row.names = FALSE)
