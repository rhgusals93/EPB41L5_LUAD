# Figure 4: copy-number alterations by EPB41L5 expression group (TCGA, CPTAC, OncoSG).
# CAS-LUAD is not included because its cBioPortal release has no copy-number data.
#
# RStudio: Source, then choose the inputs in the order printed in the console.
# CLI: Rscript Figure4_LUAD_CNA_by_EPB41L5.R TCGA_MASTER CPTAC_MASTER ONCOSG_MASTER \
#        TCGA_DATA_CNA TCGA_ARMLEVEL CPTAC_ZIP ONCOSG_TAR OUTPUT
#   TCGA_DATA_CNA  : data_cna.txt from cBioPortal luad_tcga_pan_can_atlas_2018 (GISTIC2 thresholded)
#   TCGA_ARMLEVEL  : data_armlevel_cna.txt from the same study
#   CPTAC_ZIP / ONCOSG_TAR : the same study archives used for Figure 3
#
# Definitions (identical in every cohort)
#   GISTIC2 thresholded calls: -2 deep deletion, -1 shallow loss, 0 neutral, +1 gain, +2 amplification.
#   CNA burden: fraction of genes with a non-zero GISTIC call in each tumour.
#   Focal events: amplification = +2, deep deletion = -2 (Fisher's exact test, BH within cohort).
#   EPB41L5 cis copy number: loss (<= -1), neutral (0), gain (>= +1); Spearman correlation between
#   the GISTIC value and EPB41L5 mRNA expression.
#   Arm level (TCGA only): PanCancer Atlas arm calls (Gain / Loss / Unchanged); Fisher, BH over all arms.
library(grid)

# AACR: minimum line thickness 0.5 pt. R grid lwd 1 = 1/96 in = 0.75 pt,
# so 0.5 pt = 0.667. Clamped inside the drawing helpers: no coordinate changes.
LWMIN <- 0.67

cohorts <- c("TCGA-LUAD", "CPTAC-LUAD", "OncoSG-LUAD")
group_colors <- c(Low = "#356D9A", High = "#BC492B")
amp_genes <- c("NKX2-1", "TERT", "MYC", "MDM2", "CDK4", "EGFR", "MET", "ERBB2", "KRAS", "CCND1")
del_genes <- c("CDKN2A", "PTEN", "SMAD4", "STK11")
target <- "EPB41L5"
cn_colors <- c(Loss = "#4A7FB0", Neutral = "#A7ADB4", Gain = "#C2524A")

select_inputs <- function() {
  prompts <- c(paste(cohorts, "master CSV"), "TCGA PanCancer Atlas data_cna.txt",
               "TCGA PanCancer Atlas data_armlevel_cna.txt", "CPTAC study ZIP", "OncoSG study TAR.GZ")
  paths <- vapply(prompts, function(p) { message("Select ", p); file.choose() }, character(1),
                  USE.NAMES = FALSE)
  out <- if (requireNamespace("rstudioapi", quietly = TRUE) && rstudioapi::isAvailable()) {
    rstudioapi::selectDirectory("Choose Figure 4 output folder")
  } else if (.Platform$OS.type == "windows") {
    utils::choose.dir(caption = "Choose Figure 4 output folder")
  } else readline("Enter Figure 4 output folder path: ")
  if (length(out) != 1L || is.na(out) || !nzchar(out)) stop("No output folder selected.")
  c(paths, out)
}

read_table <- function(path) {
  read.delim(path, check.names = FALSE, colClasses = "character", quote = "", comment.char = "#",
             na.strings = c("", "NA"))
}

read_master <- function(path, cohort) {
  m <- read.csv(path, check.names = FALSE, colClasses = "character")
  need <- c("Cohort", "RNA_Sample_ID", "EPB41L5_group", "EPB41L5_expression")
  if (!all(need %in% names(m)) || !all(m$Cohort %in% cohort) ||
      anyDuplicated(m$RNA_Sample_ID) || !all(m$EPB41L5_group %in% names(group_colors))) {
    stop(cohort, ": invalid master.")
  }
  data.frame(sample = m$RNA_Sample_ID, group = factor(m$EPB41L5_group, levels = c("Low", "High")),
             expression = suppressWarnings(as.numeric(m$EPB41L5_expression)), stringsAsFactors = FALSE)
}

# GISTIC table -> numeric matrix (genes x samples), first row kept for duplicated symbols
gistic_matrix <- function(tab, symbols, first_sample_col) {
  keep <- !is.na(symbols) & nzchar(symbols) & !duplicated(symbols)
  vals <- as.matrix(tab[keep, first_sample_col:ncol(tab), drop = FALSE])
  storage.mode(vals) <- "numeric"
  dimnames(vals) <- list(symbols[keep], names(tab)[first_sample_col:ncol(tab)])
  vals
}

extract_member <- function(archive, member, folder, zip) {
  if (zip) unzip(archive, files = member, exdir = folder) else untar(archive, files = member, exdir = folder)
  path <- file.path(folder, member)
  if (!file.exists(path)) stop("Could not extract ", member, " from ", archive)
  path
}

cohort_data <- function(master, cna, cohort, sample_key = identity) {
  key <- sample_key(master$sample)
  hit <- match(key, colnames(cna))
  audit <- data.frame(Cohort = cohort, RNA_Sample_ID = master$sample, CNA_Sample_ID = key,
                      EPB41L5_group = master$group, CNA_available = !is.na(hit))
  d <- master[!is.na(hit), ]
  m <- cna[, hit[!is.na(hit)], drop = FALSE]
  missing_genes <- setdiff(c(amp_genes, del_genes, target), rownames(m))
  if (length(missing_genes)) stop(cohort, ": genes absent from CNA matrix: ",
                                  paste(missing_genes, collapse = ", "))
  d$burden <- colMeans(m != 0, na.rm = TRUE)
  for (g in c(amp_genes, del_genes, target)) d[[g]] <- unname(m[g, ])
  n <- table(d$group)
  if (any(n == 0)) stop(cohort, ": a group has no CNA-profiled samples.")
  message(sprintf("  %-11s CNA matched %d / %d (Low %d, High %d)", cohort, nrow(d), nrow(master),
                  n[["Low"]], n[["High"]]))
  list(cohort = cohort, data = d, audit = audit)
}

fisher_row <- function(x, g) {
  ok <- !is.na(x)
  a <- sum(x[ok & g == "Low"]); b <- sum(ok & g == "Low")
  c <- sum(x[ok & g == "High"]); d <- sum(ok & g == "High")
  p <- if ((a + c) > 0 && (a + c) < (b + d)) fisher.test(matrix(c(a, b - a, c, d - c), 2))$p.value else NA
  c(Low_altered = a, Low_N = b, High_altered = c, High_N = d,
    Low_fraction = a / b, High_fraction = c / d, Difference_pp = 100 * (a / b - c / d), Fisher_P = p)
}

analyse <- function(cd) {
  d <- cd$data
  g <- d$group
  # Burden
  w <- wilcox.test(burden ~ group, data = d, exact = FALSE)
  burden <- data.frame(Cohort = cd$cohort,
                       Low_N = sum(g == "Low"), High_N = sum(g == "High"),
                       Low_median = median(d$burden[g == "Low"]),
                       High_median = median(d$burden[g == "High"]),
                       Wilcoxon_P = w$p.value)
  # Focal events + EPB41L5 cis
  events <- c(setNames(lapply(amp_genes, function(x) d[[x]] >= 2), paste(amp_genes, "amplification")),
              setNames(lapply(del_genes, function(x) d[[x]] <= -2), paste(del_genes, "deep deletion")),
              list(`EPB41L5 gain (>= +1)` = d[[target]] >= 1, `EPB41L5 loss (<= -1)` = d[[target]] <= -1))
  focal <- do.call(rbind, lapply(names(events), function(e) {
    data.frame(Cohort = cd$cohort, Event = e, t(fisher_row(events[[e]], g)), check.names = FALSE)
  }))
  focal$Type <- ifelse(grepl("amplification", focal$Event), "Amplification",
                       ifelse(grepl("deep deletion", focal$Event), "Deep deletion", "EPB41L5 copy number"))
  focal$BH_FDR <- p.adjust(focal$Fisher_P, method = "BH")
  # EPB41L5 cis
  cn <- d[[target]]
  cat3 <- factor(ifelse(cn <= -1, "Loss", ifelse(cn >= 1, "Gain", "Neutral")),
                 levels = c("Loss", "Neutral", "Gain"))
  ok <- !is.na(cn) & is.finite(d$expression)
  sp <- suppressWarnings(cor.test(cn[ok], d$expression[ok], method = "spearman", exact = FALSE))
  z <- (d$expression - mean(d$expression[ok])) / sd(d$expression[ok])
  cis <- data.frame(Cohort = cd$cohort, N = sum(ok),
                    Loss_N = sum(cat3[ok] == "Loss"), Neutral_N = sum(cat3[ok] == "Neutral"),
                    Gain_N = sum(cat3[ok] == "Gain"),
                    Spearman_rho = unname(sp$estimate), Spearman_P = sp$p.value)
  list(cohort = cd$cohort, data = d, burden = burden, focal = focal, cis = cis,
       cis_points = data.frame(cat = cat3[ok], z = z[ok]))
}

arm_analysis <- function(arm, master) {
  arm_names <- arm$NAME
  vals <- as.matrix(arm[, -(1:3), drop = FALSE])
  key <- substr(master$sample, 1L, 15L)
  hit <- match(key, colnames(vals))
  d <- master[!is.na(hit), ]
  v <- vals[, hit[!is.na(hit)], drop = FALSE]
  rows <- list()
  for (i in seq_along(arm_names)) for (type in c("Gain", "Loss")) {
    x <- ifelse(is.na(v[i, ]), NA, v[i, ] == type)
    rows[[length(rows) + 1L]] <- data.frame(Arm = arm_names[i], Type = type,
                                            t(fisher_row(x, d$group)), check.names = FALSE)
  }
  out <- do.call(rbind, rows)
  out$BH_FDR <- p.adjust(out$Fisher_P, method = "BH")
  attr(out, "n") <- table(d$group)
  out
}

# ---- Drawing -------------------------------------------------------------------
fig_width <- 183
fig_height <- 200

draw_figure <- function(res, arms) {
  grid.newpage()
  ink <- "#202124"; soft <- "#5F6368"; grid_col <- "#ECEEF1"
  label <- function(s, x, y, size = 5.5, just = "centre", face = "plain", rot = 0, col = ink) {
    grid.text(s, unit(x, "mm"), unit(y, "mm"), just = just, rot = rot,
              gp = gpar(fontsize = max(size, 5), fontfamily = "sans", fontface = face, col = col))
  }
  rect <- function(x, y, w, h, fill, border = NA, lwd = .5) {
    grid.rect(unit(x, "mm"), unit(y, "mm"), unit(w, "mm"), unit(h, "mm"),
              just = c("left", "bottom"), gp = gpar(fill = fill, col = border, lwd = max(lwd, LWMIN)))
  }
  line <- function(x, y, col = ink, lwd = .7, lty = 1) {
    grid.lines(unit(x, "mm"), unit(y, "mm"), gp = gpar(col = col, lwd = max(lwd, LWMIN), lty = lty, lineend = "butt"))
  }
  pts <- function(x, y, col, size = .55) {
    grid.points(unit(x, "mm"), unit(y, "mm"), pch = 16, size = unit(size, "mm"),
                gp = gpar(col = grDevices::adjustcolor(col, .45)))
  }
  fmt_p <- function(p, prefix = "") {
    if (is.na(p)) return(paste0(prefix, "NA"))
    if (p < .001) bquote(.(prefix) * italic(P) < 0.001)
    else bquote(.(prefix) * italic(P) == .(formatC(p, digits = 2, format = "g")))
  }
  # box with points; returns nothing
  box <- function(x, w, v, ymap, col) {
    set.seed(1)
    jit <- runif(length(v), -w * .32, w * .32)
    pts(x + jit, ymap(v), col)
    q <- quantile(v, c(.25, .5, .75), names = FALSE)
    rect(x - w / 2, ymap(q[1]), w, ymap(q[3]) - ymap(q[1]), NA, border = ink, lwd = .7)
    line(c(x - w / 2, x + w / 2), rep(ymap(q[2]), 2), ink, 1.3)
  }

  # ---- a: CNA burden ----
  top_a <- 194
  label("a", 3, top_a, 8, "left", "bold")
  label("CNA burden", 9, top_a, 7, "left", "bold")
  ymax <- ceiling(max(vapply(res, function(r) quantile(r$data$burden, .99), numeric(1))) * 10) / 10
  a_bottom <- 154; a_h <- 30
  ymap_a <- function(v) a_bottom + a_h * pmin(v, ymax) / ymax
  ax <- 17
  line(c(ax, ax), c(ymap_a(0), ymap_a(ymax)))
  for (t in pretty(c(0, ymax), 4)) if (t <= ymax) {
    line(c(ax - .9, ax), rep(ymap_a(t), 2)); label(format(t), ax - 1.5, ymap_a(t), 5, "right")
  }
  label("Fraction of genes altered", ax - 9, ymap_a(ymax / 2), 5.5, rot = 90)
  for (i in seq_along(res)) {
    r <- res[[i]]; cx <- ax + 6 + (i - 1) * 21
    for (k in 1:2) {
      gname <- names(group_colors)[k]
      box(cx + (k - 1) * 8, 6, r$data$burden[r$data$group == gname], ymap_a, group_colors[k])
    }
    line(c(cx - 3.5, cx + 11.5), rep(ymap_a(0), 2))
    label(sub("-LUAD", "", r$cohort), cx + 4, a_bottom - 3, 5.5, face = "bold")
    label(as.character(r$burden$Low_N), cx, a_bottom - 6.4, 6, col = group_colors[["Low"]], face = "bold")
    label(as.character(r$burden$High_N), cx + 8, a_bottom - 6.4, 6, col = group_colors[["High"]], face = "bold")
    label(fmt_p(r$burden$Wilcoxon_P), cx + 4, ymap_a(ymax) + 2.2, 5)
  }
  for (k in 1:2) {
    x <- 24 + (k - 1) * 14
    rect(x, a_bottom - 11.6, 2.4, 1.6, group_colors[k])
    label(names(group_colors)[k], x + 3.2, a_bottom - 10.8, 5.5, "left")
  }
  label("n", ax - 1.5, a_bottom - 6.4, 6, "right", face = "italic")

  # ---- b: EPB41L5 cis copy number vs expression ----
  bx0 <- 92
  label("b", bx0 - 4, top_a, 8, "left", "bold")
  label("EPB41L5 copy number and mRNA expression", bx0 + 2, top_a, 7, "left", "bold")
  yl <- c(-3, 3)
  ymap_b <- function(v) a_bottom + a_h * (pmin(pmax(v, yl[1]), yl[2]) - yl[1]) / diff(yl)
  bax <- bx0 + 8
  line(c(bax, bax), c(ymap_b(yl[1]), ymap_b(yl[2])))
  for (t in c(-3, -2, -1, 0, 1, 2, 3)) {
    line(c(bax - .9, bax), rep(ymap_b(t), 2)); label(format(t), bax - 1.5, ymap_b(t), 5, "right")
  }
  label("Expression (z-score)", bax - 6.5, ymap_b(0), 5.5, rot = 90)
  for (i in seq_along(res)) {
    r <- res[[i]]; px <- bax + 5 + (i - 1) * 27
    for (k in seq_along(cn_colors)) {
      v <- r$cis_points$z[r$cis_points$cat == names(cn_colors)[k]]
      x <- px + (k - 1) * 8
      if (length(v) >= 5) {
        box(x, 6, v, ymap_b, cn_colors[k])
      } else if (length(v)) {  # too few tumours for a box: points and a median tick only
        grid.points(unit(rep(x, length(v)), "mm"), unit(ymap_b(v), "mm"), pch = 16,
                    size = unit(.9, "mm"), gp = gpar(col = cn_colors[k]))
        line(c(x - 2.2, x + 2.2), rep(ymap_b(median(v)), 2), ink, 1.3)
      }
      label(as.character(length(v)), x, a_bottom - 6.4, 6,
            col = if (k == 2L) ink else cn_colors[k], face = "bold")
    }
    line(c(px - 3.5, px + 19.5), rep(ymap_b(yl[1]), 2))
    label(sub("-LUAD", "", r$cohort), px + 8, a_bottom - 3, 5.5, face = "bold")
    rho <- r$cis$Spearman_rho
    label(bquote(rho == .(sprintf("%.2f", rho)) * "," ~ .(fmt_p(r$cis$Spearman_P))),
          px + 8, ymap_b(yl[2]) + 2.2, 5)
  }
  for (k in seq_along(cn_colors)) {
    x <- bx0 + 10 + (k - 1) * 17
    rect(x, a_bottom - 11.6, 2.4, 1.6, cn_colors[k])
    label(c("Loss (≤ −1)", "Neutral (0)", "Gain (≥ +1)")[k], x + 3.2, a_bottom - 10.8, 5.5, "left")
  }
  label("n", bax - 1.5, a_bottom - 6.4, 6, "right", face = "italic")
  label("EPB41L5 GISTIC2 call", bx0 + 62, a_bottom - 10.8, 5.5, "left", col = soft)
  label("Boxes, median and IQR (groups with n < 5 shown as points and median); |z| > 3 drawn at the axis limit.",
        bx0 - 1, a_bottom - 14.6, 5, "left", col = soft)

  # ---- c: focal events heatmap ----
  top_c <- 134
  label("c", 3, top_c, 8, "left", "bold")
  label("Focal copy-number events (% of tumours)", 9, top_c, 7, "left", "bold")
  focal <- do.call(rbind, lapply(res, `[[`, "focal"))
  events <- unique(focal$Event)
  types <- c("Amplification", "Deep deletion", "EPB41L5 copy number")
  type_label <- c("Amplification (GISTIC +2)", "Deep deletion (GISTIC −2)", "EPB41L5 copy number")
  row_h <- 3.1
  bx <- 33; bw <- 49.5; cw <- c(13, 13, 15)
  head_y <- top_c - 5
  for (i in seq_along(res)) {
    x <- bx + (i - 1) * bw
    label(sprintf("%s (n = %d)", res[[i]]$cohort, nrow(res[[i]]$data)), x + sum(cw) / 2, head_y, 5.5,
          face = "bold")
    label("Low", x + cw[1] / 2, head_y - 3.3, 5.5, col = group_colors[["Low"]], face = "bold")
    label("High", x + cw[1] + cw[2] / 2, head_y - 3.3, 5.5, col = group_colors[["High"]], face = "bold")
    label("Δ (pp)", x + cw[1] + cw[2] + cw[3] / 2, head_y - 3.3, 5.5, face = "bold")
  }
  line(c(4, 180), rep(head_y - 5.2, 2), ink, .5)
  lim <- max(5, ceiling(max(abs(focal$Difference_pp), na.rm = TRUE) / 5) * 5)
  div <- grDevices::colorRampPalette(c("#D69074", "#FAFAFA", "#8FB5D0"))(101)
  amp_pal <- grDevices::colorRampPalette(c("#FFFFFF", "#C2524A"))(101)
  del_pal <- grDevices::colorRampPalette(c("#FFFFFF", "#4A7FB0"))(101)
  fmax <- max(c(focal$Low_fraction, focal$High_fraction), na.rm = TRUE)
  y <- head_y - 5.2
  for (t in seq_along(types)) {
    y <- y - row_h
    label(type_label[t], 5, y + row_h / 2 - .3, 5.5, "left", "bold")
    for (e in events[focal$Type[match(events, focal$Event)] == types[t]]) {
      y <- y - row_h
      gene <- sub(" .*$", "", e)
      lab <- if (t == 3) sub("<=", "\u2264", sub(">=", "\u2265", sub("^EPB41L5 ", "", e), fixed = TRUE),
                             fixed = TRUE) else gene
      lab <- sub("-1)", "\u22121)", lab, fixed = TRUE)
      grid.text(lab, unit(8, "mm"), unit(y + row_h / 2, "mm"), just = "left",
                gp = gpar(fontsize = 5.5, fontfamily = "sans", fontface = if (t == 3) "plain" else "italic",
                          col = ink))
      for (i in seq_along(res)) {
        f <- focal[focal$Cohort == res[[i]]$cohort & focal$Event == e, ]
        x <- bx + (i - 1) * bw
        pal <- if (t == 2 || grepl("loss", e)) del_pal else amp_pal
        for (k in 1:2) {
          v <- c(f$Low_fraction, f$High_fraction)[k]
          rect(x + c(0, cw[1])[k], y + .15, cw[k] - .3, row_h - .3, pal[1 + round(100 * v / fmax)])
          label(sprintf("%.1f", 100 * v), x + c(0, cw[1])[k] + cw[k] / 2, y + row_h / 2, 5.5)
        }
        dlt <- f$Difference_pp
        rect(x + cw[1] + cw[2], y + .15, cw[3] - .3, row_h - .3,
             div[1 + round(50 * (max(-lim, min(lim, dlt)) / lim + 1))])
        txt <- if (round(dlt, 1) == 0) "0.0" else sprintf("%+.1f", dlt)
        if (!is.na(f$BH_FDR) && f$BH_FDR < .1) txt <- paste0(txt, "*")
        label(txt, x + cw[1] + cw[2] + cw[3] / 2, y + row_h / 2, 5.5,
              face = if (!is.na(f$Fisher_P) && f$Fisher_P < .05) "bold" else "plain")
      }
    }
  }
  c_bottom <- y
  label("Δ = Low minus High (percentage points); bold, nominal P < 0.05; *, BH FDR < 0.1 within cohort (Fisher's exact test).",
        5, c_bottom - 3, 5, "left", col = soft)

  # ---- d: TCGA arm-level ----
  top_d <- c_bottom - 9
  label("d", 3, top_d, 8, "left", "bold")
  n <- attr(arms, "n")
  label(sprintf("Arm-level copy number, TCGA-LUAD (Low n = %d, High n = %d)", n[["Low"]], n[["High"]]),
        9, top_d, 7, "left", "bold")
  arm_names <- unique(arms$Arm)
  base <- top_d - 23
  hmax <- 17
  fm <- max(c(arms$Low_fraction, arms$High_fraction), na.rm = TRUE)
  fm <- ceiling(fm * 10) / 10
  ymap_d <- function(v, sign) base + sign * hmax * v / fm
  dx0 <- 20; step <- (180 - dx0) / length(arm_names)
  for (t in c(-fm, -fm / 2, fm / 2, fm)) line(c(dx0, 180), rep(ymap_d(abs(t), sign(t)), 2), grid_col, .5)
  line(c(dx0, 180), c(base, base), ink, .6)
  line(c(dx0, dx0), c(ymap_d(fm, -1), ymap_d(fm, 1)))
  for (t in c(-fm, -fm / 2, 0, fm / 2, fm)) {
    line(c(dx0 - .9, dx0), rep(ymap_d(abs(t), sign(t)), 2))
    label(sprintf("%.0f", 100 * abs(t)), dx0 - 1.5, ymap_d(abs(t), sign(t)), 5, "right")
  }
  label("Gain (%)", dx0 - 8, base + hmax / 2, 5.5, rot = 90)
  label("Loss (%)", dx0 - 8, base - hmax / 2, 5.5, rot = 90)
  bwid <- step * .36
  for (j in seq_along(arm_names)) {
    cx <- dx0 + (j - .5) * step
    for (type in c("Gain", "Loss")) {
      s <- if (type == "Gain") 1 else -1
      a <- arms[arms$Arm == arm_names[j] & arms$Type == type, ]
      for (k in 1:2) {
        v <- c(a$Low_fraction, a$High_fraction)[k]
        x <- cx + c(-bwid, 0)[k]
        y0 <- min(base, ymap_d(v, s)); h <- abs(ymap_d(v, s) - base)
        rect(x, y0, bwid, h, group_colors[k])
      }
      if (!is.na(a$BH_FDR) && a$BH_FDR < .1) {
        top <- ymap_d(max(a$Low_fraction, a$High_fraction), s)
        label("*", cx, top + s * 1.2 - .4, 6.5, face = "bold")
      }
    }
    label(arm_names[j], cx, ymap_d(fm, -1) - 2.3, 5)
  }
  ly <- ymap_d(fm, -1) - 6.3
  for (k in 1:2) {
    x <- dx0 + (k - 1) * 22
    rect(x, ly - .8, 2.4, 1.6, group_colors[k])
    label(paste(names(group_colors)[k], "EPB41L5"), x + 3.2, ly, 5.5, "left")
  }
  label("*, BH FDR < 0.1 (Fisher's exact test across all arms). CAS-LUAD lacks copy-number data and is not shown.",
        dx0 + 46, ly, 5, "left", col = soft)
}

run <- function(args) {
  if (length(args) != 8L) stop("Provide three masters, four CNA inputs and an output folder.")
  out <- args[8L]
  if (!dir.exists(out) && !dir.create(out, recursive = TRUE)) stop("Cannot create output folder.")
  work <- tempfile("luad_cna_"); dir.create(work)
  on.exit(unlink(work, recursive = TRUE), add = TRUE)
  masters <- Map(read_master, args[1:3], cohorts)

  message("Reading copy-number matrices ...")
  tcga_tab <- read_table(args[4L])
  if (!all(c("Hugo_Symbol", "Entrez_Gene_Id") %in% names(tcga_tab))) stop("TCGA data_cna.txt schema mismatch.")
  tcga <- gistic_matrix(tcga_tab, tcga_tab$Hugo_Symbol, 3L)
  entrez_to_symbol <- setNames(tcga_tab$Hugo_Symbol, tcga_tab$Entrez_Gene_Id)

  cptac_tab <- read_table(extract_member(args[6L], "luad_cptac_gdc/data_cna.txt", work, TRUE))
  if (names(cptac_tab)[1L] == "Hugo_Symbol") {
    cptac <- gistic_matrix(cptac_tab, cptac_tab$Hugo_Symbol, 3L)
  } else if (names(cptac_tab)[1L] == "Entrez_Gene_Id") {
    # CPTAC release lists Entrez IDs only; symbols are taken from the TCGA table.
    cptac <- gistic_matrix(cptac_tab, unname(entrez_to_symbol[cptac_tab$Entrez_Gene_Id]), 2L)
  } else stop("CPTAC data_cna.txt schema mismatch.")

  onco_tab <- read_table(extract_member(args[7L], "luad_oncosg_2020/data_cna.txt", work, FALSE))
  if (!"Hugo_Symbol" %in% names(onco_tab)) stop("OncoSG data_cna.txt schema mismatch.")
  onco <- gistic_matrix(onco_tab, onco_tab$Hugo_Symbol, 3L)

  message("Matching samples:")
  cds <- list(
    cohort_data(masters[[1L]], tcga, cohorts[1L], function(s) substr(s, 1L, 15L)),
    cohort_data(masters[[2L]], cptac, cohorts[2L]),
    cohort_data(masters[[3L]], onco, cohorts[3L]))
  res <- lapply(cds, analyse)
  arm_tab <- read_table(args[5L])
  if (!all(c("ENTITY_STABLE_ID", "NAME") %in% names(arm_tab))) stop("Arm-level file schema mismatch.")
  # Arm-level analysis uses the same TCGA tumours as the GISTIC panels.
  tcga_cna_master <- masters[[1L]][masters[[1L]]$sample %in% cds[[1L]]$data$sample, ]
  arms <- arm_analysis(arm_tab, tcga_cna_master)

  write.csv(do.call(rbind, lapply(res, `[[`, "burden")),
            file.path(out, "Figure4_CNA_burden_stats.csv"), row.names = FALSE)
  write.csv(do.call(rbind, lapply(res, `[[`, "focal")),
            file.path(out, "Figure4_CNA_focal_event_stats.csv"), row.names = FALSE)
  write.csv(do.call(rbind, lapply(res, `[[`, "cis")),
            file.path(out, "Figure4_EPB41L5_cis_copy_number_stats.csv"), row.names = FALSE)
  write.csv(arms, file.path(out, "Figure4_TCGA_arm_level_stats.csv"), row.names = FALSE)
  write.csv(do.call(rbind, lapply(cds, `[[`, "audit")),
            file.path(out, "Figure4_CNA_sample_audit.csv"), row.names = FALSE)

  stem <- file.path(out, "Figure4_LUAD_CNA_by_EPB41L5")
  devs <- list(
    function() if (capabilities("cairo")) cairo_pdf(paste0(stem, ".pdf"), fig_width / 25.4, fig_height / 25.4)
               else pdf(paste0(stem, ".pdf"), fig_width / 25.4, fig_height / 25.4, useDingbats = FALSE),
    function() png(paste0(stem, ".png"), width = fig_width, height = fig_height, units = "mm",
                   res = 600, bg = "white"))
  for (open_device in devs) { open_device(); tryCatch(draw_figure(res, arms), finally = dev.off()) }
  message("Saved in: ", normalizePath(out))
}
args <- commandArgs(trailingOnly = TRUE)
run(if (interactive() && !length(args)) select_inputs() else args)
