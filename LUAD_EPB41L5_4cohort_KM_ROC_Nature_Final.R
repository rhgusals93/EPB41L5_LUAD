# RStudio: Source, then choose TCGA, CPTAC, CAS, OncoSG and an output folder.
# install.packages(c("survival", "timeROC", "rstudioapi"))
# CLI: Rscript LUAD_EPB41L5_4cohort_KM_ROC_Nature_Final.R TCGA CPTAC CAS ONCOSG OUTPUT_DIR

cohorts <- c("TCGA-LUAD", "CPTAC-LUAD", "CAS-LUAD", "OncoSG-LUAD")
units <- setNames(c("days", "days", "months", "months"), cohorts)
horizons <- c(12, 24, 36)
group_colors <- c(Low = "#356D9A", High = "#BC492B")
roc_colors <- setNames(c("#007C78", "#B65A13", "#614495"), paste(horizons, "months"))
packages <- c("survival", "timeROC")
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

read_master <- function(path, cohort) {
  d <- read.csv(path, check.names = FALSE, na.strings = c("", "NA"))
  required <- c("Cohort", "Patient_ID", "OS_time", "OS", "OS_available",
                "EPB41L5_group", "EPB41L5_expression")
  if (!all(required %in% names(d))) stop(cohort, ": missing required master columns.")
  if (!nrow(d) || !all(d$Cohort %in% cohort)) stop("Wrong file for ", cohort)
  if (anyNA(d$Patient_ID) || anyDuplicated(d$Patient_ID)) stop(cohort, ": invalid patient IDs.")
  unit <- units[[cohort]]
  if ("OS_time_unit" %in% names(d) && !all(d$OS_time_unit %in% unit)) {
    stop(cohort, ": OS_time_unit disagrees with the expected ", unit)
  }
  time <- as.numeric(d$OS_time)
  valid <- is.finite(time) & time >= 0 & d$OS %in% c(0, 1)
  if (!all(d$OS_available %in% c(0, 1)) || any((d$OS_available == 1) != valid)) {
    stop(cohort, ": OS_available disagrees with OS time or event.")
  }
  result <- data.frame(
    Patient_ID = d$Patient_ID[valid],
    months = time[valid] / (if (unit == "days") 30.4375 else 1),
    event = as.integer(d$OS[valid]),
    group = factor(d$EPB41L5_group[valid], levels = c("Low", "High")),
    expression = as.numeric(d$EPB41L5_expression[valid])
  )
  if (anyNA(result$group) || any(!is.finite(result$expression)) ||
      length(unique(result$group)) != 2L || length(unique(result$expression)) < 2L) {
    stop(cohort, ": invalid group assignments or expression values.")
  }
  attr(result, "master_n") <- nrow(d)
  result
}

analyze <- function(d, cohort) {
  fit <- survfit(Surv(months, event) ~ group, data = d)
  s <- summary(fit, censored = TRUE)
  km <- rbind(
    data.frame(time = 0, survival = 1, censored = 0, lower = 1, upper = 1,
               group = levels(d$group)),
    data.frame(time = s$time, survival = s$surv, censored = s$n.censor,
               lower = s$lower, upper = s$upper,  # 95% CI (log), drawn as ribbons
               group = sub("^group=", "", s$strata))
  )
  test <- survdiff(Surv(months, event) ~ group, data = d)
  p <- pchisq(test$chisq, df = length(test$n) - 1L, lower.tail = FALSE)
  cox <- summary(coxph(Surv(months, event) ~ group, data = d))
  cox_result <- data.frame(Cohort = cohort, Comparison = "High vs Low",
                           HR = cox$conf.int[1, "exp(coef)"],
                           Lower95 = cox$conf.int[1, "lower .95"],
                           Upper95 = cox$conf.int[1, "upper .95"],
                           P = cox$coefficients[1, "Pr(>|z|)"], Logrank_P = p)
  step <- if (max(d$months) <= 72) 12 else if (max(d$months) <= 150) 24 else 48
  breaks <- seq(0, ceiling(max(d$months) / step) * step, by = step)
  rs <- summary(fit, times = breaks, extend = TRUE)
  risk <- data.frame(time = rs$time, n = rs$n.risk, group = sub("^group=", "", rs$strata))
  # Higher risk marker means lower expression in every cohort.
  auc <- data.frame(Cohort = cohort, Time_months = horizons, AUC = NA_real_,
                    Cases = vapply(horizons, function(t) sum(d$months < t & d$event == 1), integer(1)),
                    Controls = vapply(horizons, function(t) sum(d$months > t), integer(1)))
  usable <- auc$Cases > 0 & auc$Controls > 0
  auc$Status <- ifelse(auc$Cases == 0, "No events before horizon",
                       ifelse(auc$Controls == 0, "No controls beyond horizon", "Estimated"))
  points <- data.frame(Time_months = numeric(), FPR = numeric(), TPR = numeric())
  if (any(usable)) {
    roc <- timeROC::timeROC(T = d$months, delta = d$event, marker = -d$expression,
                            cause = 1, weighting = "marginal",
                            times = horizons[usable], ROC = TRUE, iid = FALSE)
    idx <- match(horizons[usable], roc$times)
    stopifnot(!anyNA(idx))
    auc$AUC[usable] <- as.numeric(roc$AUC[idx])
    auc$Status[usable & !is.finite(auc$AUC)] <- "AUC unavailable"
    points <- do.call(rbind, lapply(seq_along(idx), function(i) {
      j <- idx[i]
      data.frame(Time_months = horizons[usable][i], FPR = roc$FP[, j], TPR = roc$TP[, j])
    }))
    points <- points[is.finite(points$FPR) & is.finite(points$TPR), ]
  }
  namesafe <- sub("-LUAD$", "", cohort)
  write.csv(km, file.path(out, paste0(namesafe, "_KM_coordinates.csv")), row.names = FALSE)
  write.csv(risk, file.path(out, paste0(namesafe, "_risk_table.csv")), row.names = FALSE)
  write.csv(points, file.path(out, paste0(namesafe, "_ROC_coordinates.csv")), row.names = FALSE)
  list(km = km, risk = risk, breaks = breaks, points = points,
       auc = auc, cox = cox_result, p = p,
       qc = data.frame(Cohort = cohort, Master_N = attr(d, "master_n"),
                       OS_N = nrow(d), High_N = sum(d$group == "High"),
                       Low_N = sum(d$group == "Low"), Deaths = sum(d$event),
                       Censored = sum(d$event == 0)))
}

data <- Map(read_master, paths, cohorts)
results <- Map(analyze, data, cohorts)
for (key in c("auc", "cox", "qc")) {
  write.csv(do.call(rbind, lapply(results, "[[", key)),
            file.path(out, paste0("LUAD_4cohort_", toupper(key), ".csv")), row.names = FALSE)
}
# Coordinates are in millimetres on the final page. Plotting rectangles
# have identical dimensions, and the risk table uses the KM x transformation.
line_mm <- function(x, y, color = "#222222", width = .7, style = 1) {
  grid.lines(unit(x, "mm"), unit(y, "mm"),
             gp = gpar(col = color, lwd = max(width, LWMIN), lty = style, lineend = "butt"))
}

label_mm <- function(label, x, y, size = 6, just = "centre", bold = FALSE, rot = 0) {
  grid.text(label, unit(x, "mm"), unit(y, "mm"), just = just, rot = rot,
            gp = gpar(fontsize = size, fontfamily = "sans",
                      fontface = if (bold) "bold" else "plain", col = "#222222"))
}

step_mm <- function(x, y, color) {
  if (length(x) < 2L) return(invisible(NULL))
  line_mm(c(x[1L], rep(x[-1L], each = 2L)),
          c(rep(y[-length(y)], each = 2L), tail(y, 1L)),
          color, 1.15)
}

draw_figure <- function(results) {
  grid.newpage()
  ink <- "#202124"
  soft <- "#5F6368"
  grid_col <- "#ECEEF1"
  shade <- function(col, alpha) grDevices::adjustcolor(col, alpha.f = alpha)
  rect_mm <- function(x, y, w, h, fill, border = NA) {
    grid.rect(unit(x, "mm"), unit(y, "mm"), unit(w, "mm"), unit(h, "mm"),
              just = c("left", "bottom"), gp = gpar(fill = fill, col = border))
  }
  poly_mm <- function(x, y, fill) {
    grid.polygon(unit(x, "mm"), unit(y, "mm"), gp = gpar(fill = fill, col = NA))
  }
  step_xy <- function(x, y) {
    list(x = c(x[1L], rep(x[-1L], each = 2L)), y = c(rep(y[-length(y)], each = 2L), tail(y, 1L)))
  }
  carry <- function(v) {  # fill NA bounds forward so ribbons stay closed
    for (k in seq_along(v)[-1L]) if (is.na(v[k])) v[k] <- v[k - 1L]
    v
  }
  p_label <- function(p, prefix) {
    if (p < .001) bquote(.(prefix) ~ italic(P) < 0.001)
    else bquote(.(prefix) ~ italic(P) == .(formatC(p, digits = 2, format = "g")))
  }

  w <- 33
  h <- 32
  col_x <- 14 + (seq_along(results) - 1L) * 44.5
  km_bottom <- 76
  roc_bottom <- 12

  # Header, legend and row labels
  label_mm("Overall survival by EPB41L5 expression (median split)", 3, 122.5, 7, "left", TRUE)
  for (j in seq_along(group_colors)) {
    x <- c(140, 160)[j]
    line_mm(c(x, x + 4.5), c(122.5, 122.5), group_colors[j], 1.6)
    label_mm(paste(names(group_colors)[j], "EPB41L5"), x + 5.5, 122.5, 5.5, "left")
  }
  label_mm("Time-dependent ROC (marker: lower EPB41L5 expression)", 3, 56.5, 7, "left", TRUE)
  for (k in seq_along(horizons)) {
    x <- 120 + (k - 1L) * 20
    line_mm(c(x, x + 4.5), c(56.5, 56.5), roc_colors[k], 1.6)
    label_mm(sprintf("%d months", horizons[k]), x + 5.5, 56.5, 5.5, "left")
  }

  for (i in seq_along(results)) {
    r <- results[[i]]
    x0 <- col_x[i]
    # ---------------- KM ----------------
    xmax <- tail(r$breaks, 1L)
    xm <- function(t) x0 + w * t / xmax
    ym <- function(s) km_bottom + h * s
    label_mm(letters[i], x0 - 11, km_bottom + h + 8.5, 8, "left", TRUE)
    label_mm(cohorts[i], x0, km_bottom + h + 8.5, 6.5, "left", TRUE)
    label_mm(sprintf("n = %d, %d deaths", r$qc$OS_N, r$qc$Deaths), x0, km_bottom + h + 5,
             5, "left")
    for (k in seq_along(group_colors)) {
      km <- r$km[r$km$group == names(group_colors)[k], ]
      lo <- carry(km$lower); hi <- carry(km$upper)
      a <- step_xy(km$time, hi); b <- step_xy(km$time, lo)
      poly_mm(c(xm(a$x), rev(xm(b$x))), c(ym(a$y), rev(ym(b$y))), shade(group_colors[k], .13))
    }
    for (k in seq_along(group_colors)) {
      km <- r$km[r$km$group == names(group_colors)[k], ]
      s <- step_xy(km$time, km$survival)
      line_mm(xm(s$x), ym(s$y), group_colors[k], 1.5)
      cz <- km[km$censored > 0, ]
      for (z in seq_len(nrow(cz))) {
        line_mm(rep(xm(cz$time[z]), 2), ym(cz$survival[z]) + c(-.55, .55), group_colors[k], .7)
      }
    }
    line_mm(c(x0, x0, x0 + w), c(ym(1), ym(0), ym(0)), ink, .7)
    for (g in c(0, .25, .5, .75, 1)) {
      line_mm(c(x0 - .9, x0), rep(ym(g), 2), ink, .7)
      label_mm(as.character(100 * g), x0 - 1.5, ym(g), 5, "right")
    }
    for (t in r$breaks) {
      line_mm(rep(xm(t), 2), ym(0) - c(.9, 0), ink, .7)
      label_mm(as.character(t), xm(t), ym(0) - 2.4, 5)
    }
    label_mm("Survival (%)", x0 - 8.2, ym(.5), 5.5, rot = 90)
    label_mm("Months", x0 + w / 2, ym(0) - 5.1, 5.5)
    # HR / log-rank annotation (bottom-left is empty: every curve starts at 100%)
    cx <- r$cox
    # Put the HR / log-rank box in the corner the curves leave empty.
    grid_t <- seq(0, xmax, length.out = 200)
    surv_at <- lapply(names(group_colors), function(g) {
      km <- r$km[r$km$group == g, ]
      v <- km$survival[findInterval(grid_t, km$time)]
      v[grid_t > max(km$time)] <- NA
      v
    })
    corners <- list(c(0, .62, 0, .25, 0), c(.38, 1, .75, 1, 1), c(.38, 1, 0, .25, 1))
    hits <- vapply(corners, function(b) {
      inx <- grid_t >= b[1L] * xmax & grid_t <= b[2L] * xmax
      sum(vapply(surv_at, function(v) sum(inx & !is.na(v) & v >= b[3L] - .03 & v <= b[4L] + .03),
                 numeric(1)))
    }, numeric(1))
    b <- corners[[which.min(hits)]]
    right <- b[5L] == 1
    tx <- if (right) x0 + w - 1.2 else x0 + 1.5
    ty <- if (b[3L] > .5) c(ym(.93), ym(.83)) else c(ym(.17), ym(.065))
    label_mm(sprintf("HR %.3f (%.3f–%.3f)", cx$HR, cx$Lower95, cx$Upper95),
             tx, ty[1L], 5, if (right) "right" else "left")
    label_mm(p_label(r$p, "Log-rank"), tx, ty[2L], 5, if (right) "right" else "left")
    # Number at risk
    label_mm("No. at risk", x0 - 3.2, ym(0) - 8.6, 5, "right", TRUE)
    for (k in seq_along(group_colors)) {
      risk <- r$risk[r$risk$group == names(group_colors)[k], ]
      y <- ym(0) - 11.3 - (k - 1L) * 2.7
      grid.text(names(group_colors)[k], unit(x0 - 3.2, "mm"), unit(y, "mm"), just = "right",
                gp = gpar(fontsize = 5, fontfamily = "sans", fontface = "bold", col = group_colors[k]))
      label_mm(as.character(risk$n), xm(risk$time), y, 5)
    }

    # ---------------- ROC ----------------
    rx <- function(v) x0 + w * v
    ry <- function(v) roc_bottom + h * v
    label_mm(letters[i + 4L], x0 - 11, roc_bottom + h + 5.5, 8, "left", TRUE)
    label_mm(cohorts[i], x0, roc_bottom + h + 5.5, 6.5, "left", TRUE)
    for (g in c(.25, .5, .75)) {
    }
    line_mm(rx(c(0, 1)), ry(c(0, 1)), "#9AA0A6", .6, 2)
    for (k in seq_along(horizons)) {
      if (!is.finite(r$auc$AUC[k])) next
      pts <- r$points[r$points$Time_months == horizons[k], ]
      pts <- pts[order(pts$FPR, pts$TPR), ]
      s <- step_xy(pts$FPR, pts$TPR)
    }
    for (k in seq_along(horizons)) {
      if (!is.finite(r$auc$AUC[k])) next
      pts <- r$points[r$points$Time_months == horizons[k], ]
      pts <- pts[order(pts$FPR, pts$TPR), ]
      s <- step_xy(pts$FPR, pts$TPR)
      line_mm(rx(s$x), ry(s$y), roc_colors[k], 1.3)
    }
    line_mm(c(rx(0), rx(0), rx(1)), c(ry(1), ry(0), ry(0)), ink, .7)
    for (g in c(0, .5, 1)) {
      line_mm(c(rx(0) - .9, rx(0)), rep(ry(g), 2), ink, .7)
      label_mm(format(g), rx(0) - 1.5, ry(g), 5, "right")
      line_mm(rep(rx(g), 2), ry(0) - c(.9, 0), ink, .7)
      label_mm(format(g), rx(g), ry(0) - 2.4, 5)
    }
    label_mm("True-positive rate", x0 - 8.2, ry(.5), 5.5, rot = 90)
    label_mm("False-positive rate", x0 + w / 2, ry(0) - 5.1, 5.5)
    # AUC key inside the empty lower-right triangle
    rect_mm(rx(.47), ry(.03), w * .51, h * .29, "white")
    label_mm("AUC", rx(.97), ry(.27), 5, "right", TRUE)
    for (k in seq_along(horizons)) {
      y <- ry(.20 - (k - 1L) * .075)
      value <- r$auc$AUC[k]
      line_mm(rx(c(.50, .58)), rep(y, 2), if (is.finite(value)) roc_colors[k] else "#BDC1C6", 1.3)
      label_mm(sprintf("%d mo", horizons[k]), rx(.61), y, 5, "left")
      label_mm(if (is.finite(value)) sprintf("%.3f", value) else "NA†", rx(.97), y, 5, "right")
    }
    if (any(!is.finite(r$auc$AUC))) {
      label_mm("† No deaths before this time point", x0, ry(0) - 7.6, 5, "left")
    }
  }
}

save_figure <- function(filename, open_device) {
  open_device(filename)
  on.exit(grDevices::dev.off(), add = TRUE)
  draw_figure(results)
}

fig_w <- 183
fig_h <- 126
stem <- file.path(out, "LUAD_EPB41L5_KM_ROC_Nature_Final")
save_figure(paste0(stem, ".pdf"), function(path) {
  if (capabilities("cairo")) grDevices::cairo_pdf(path, width = fig_w / 25.4, height = fig_h / 25.4)
  else grDevices::pdf(path, width = fig_w / 25.4, height = fig_h / 25.4, useDingbats = FALSE)
})
save_figure(paste0(stem, ".png"), function(path) {
  grDevices::png(path, width = fig_w, height = fig_h, units = "mm", res = 600, bg = "white")
})
message("Results saved to ", normalizePath(out))
