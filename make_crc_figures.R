# =============================================================================
# EPB41L5 LUAD | Cancer Research Communications (AACR) figures (R)
# Builds main Figures 1-4 and Supplementary Figures S2-S7 from the final figure PDFs
# (previous Figures 1-7) and the single-cell / Visium images in the manuscript insert.
# Figure 2D (expression subtypes, grouped bars) is drawn here from Figure5_subtype_tests.csv.
# No other statistic is recomputed. The panel map is unchanged from the earlier JAMA version.
#
# Panel map (previous -> new)
#   Fig 1a-d KM -> Figure 1A          Fig 1e-h ROC -> Figure 1B
#   Fig 2a univariable Cox -> 1C      Fig 2b multivariable Cox -> 1D
#   Fig 3a-d oncoprints -> 2A         Fig 3e mutation difference -> 2B    Fig 3f -> Suppl Fig S2
#   Fig 4b EPB41L5 copy number -> 2C  Fig 4a, c, d -> Suppl Fig S3A-C
#   Fig 5f subtypes (redrawn) -> 2D
#   Fig 5a overview + 5b Hallmark -> 3A   5c Reactome -> 3B   5d TF -> 3C   5e TME/EMT scores -> 3D
#   Fig 6a, 6b -> 4A, 4B              Fig 6c-e -> Suppl Fig S4A-C
#   Fig 7a, 7b, 7f -> 4C              Fig 7d, 7c, 7e -> Suppl Fig S5A-C
#   Insert Suppl Fig 2A, B -> 4D      Insert Suppl Fig 2C (PRISM) -> Suppl Fig S6 (2D not used)
#   Insert Suppl Fig 3 (Visium) -> Suppl Fig S7
#
# Packages : install.packages(c("magick", "pdftools", "ggplot2", "systemfonts"))
# Usage    : source("make_crc_figures.R"); select the 9 input files when prompted, then the output folder
# Output   : CRC_figures/ — Figure_N.tiff + .pdf, Supplementary_Figure_SN.tiff + .pdf
#
# AACR format handled HERE
#   - output naming (Figure N / Supplementary Figure SN) and TIFF at DPI for submission
#   - US spelling inside the figures ("tumour" -> "tumor"), see FIX_SPELLING
#   - Figure 2D is redrawn with text at MIN_PT (it is the only panel this script draws itself)
#   - a text-size audit of every source figure, written to CRC_text_size_audit.csv
#
# AACR format that must be fixed in the Figure 1-7 SCRIPTS, not here (this script only crops rendered
# pages, so it cannot change type size, line weight, fills or colours inside them):
#   1. Text below 6 pt. AACR: text in a graph must be 6-12 pt; the sources use 5-5.5 pt.
#      The audit below lists every item and the scripts that need changing.
#   2. Lines thinner than 0.5 pt, which AACR warns may be lost in print. R grid lwd 1 = 0.75 pt,
#      so lwd must be >= 0.67; the source scripts use lwd 0.3-0.5 for axes, rules and grids.
#   3. Background shading ("Avoid background shading"): the Cox forest row bands (Fig 1C, D),
#      the tinted half-planes of the RPPA panels (Fig 4C, Suppl Fig S5B) and the dark box in Fig 3A.
#   4. Red with green ("avoid the use of red and green for contrast"): the oncoprint variant key in
#      Fig 2A uses red for truncating and green for splice-site.
#   5. Grid lines ("Remove unnecessary tick marks and grid lines"): the KM and ROC panels of Fig 1.
# Italics  : gene symbols and the statistical symbols P, n, N, t and z that are set in roman type in the source
#            PDFs are redrawn in italic (text found with pdftools::pdf_data). Names of gene sets and pathways
#            (eg, "MYC targets", "KRAS signaling", Reactome "SREBF") stay roman. Greek symbols (rho) stay roman.
#            Text inside the insert images (single-cell, PRISM, Visium) is raster and cannot be changed here.
# Notes    : pages are rendered at DPI (default 450) and composed as images (600 dpi gives sharper text, larger files).
#            Crop boxes (pt, top-left origin) are tied to the final 183-mm versions of Figures 1-7.
# =============================================================================
suppressPackageStartupMessages({ library(magick); library(pdftools); library(ggplot2); library(systemfonts) })

# ----------------------------------------------------------------------------- choose input files
pick <- function(msg, ext) {
  cat("\n", msg, "\n", sep = "")
  p <- file.choose()
  if (!grepl(paste0("\\.", ext, "$"), p, ignore.case = TRUE))
    warning("Expected a .", ext, " file: ", basename(p), call. = FALSE)
  cat("   -> ", basename(p), "\n", sep = "")
  p
}
INPUTS <- list(
  F1_kmroc   = pick("1/9. Select previous Figure 1 PDF (KM + ROC; LUAD_EPB41L5_KM_ROC_Nature_Final.pdf)", "pdf"),
  F1_cox     = pick("2/9. Select previous Figure 2 PDF (Cox forest; LUAD_EPB41L5_Cox_forest_stage_I_vs_II_IV.pdf)", "pdf"),
  F3_somatic = pick("3/9. Select previous Figure 3 PDF (Figure3_LUAD_Somatic_Combined.pdf)", "pdf"),
  F4_cna     = pick("4/9. Select previous Figure 4 PDF (Figure4_LUAD_CNA_by_EPB41L5.pdf)", "pdf"),
  F5         = pick("5/9. Select previous Figure 5 PDF (Figure5_LUAD_transcriptome_EPB41L5.pdf)", "pdf"),
  F6         = pick("6/9. Select previous Figure 6 PDF (Figure6_LUAD_EMT_markers_immune_EPB41L5.pdf)", "pdf"),
  F7         = pick("7/9. Select previous Figure 7 PDF (Figure7_LUAD_proteome_EPB41L5.pdf; CPTAC n = 110 version)", "pdf"),
  SUBTYPE    = pick("8/9. Select Figure5_subtype_tests.csv (written by the Figure 5 script)", "csv"),
  INSERT     = pick("9/9. Select the manuscript insert (EPB41L5_Manuscript_Insert.docx)", "docx")
)

# ----------------------------------------------------------------------------- choose output folder
choose_output_dir <- function() {
  if (.Platform$OS.type == "windows") {
    out <- utils::choose.dir(default = getwd(), caption = "Select folder for CRC figure outputs")
    if (!is.na(out) && nzchar(out)) return(out)
  }
  if (requireNamespace("rstudioapi", quietly = TRUE) && rstudioapi::isAvailable()) {
    out <- rstudioapi::selectDirectory(caption = "Select folder for CRC figure outputs", path = getwd())
    if (!is.null(out) && nzchar(out)) return(out)
  }
  getwd()
}
OUT_DIR <- file.path(choose_output_dir(), "CRC_figures")
cat("\nOutputs will be written to: ", OUT_DIR, "\n", sep = "")

DPI     <- 600        # combination art (text + tone): 600 dpi. Line-only art may be asked for at 1200.
FONT    <- "Arial"    # use "Helvetica" or "Liberation Sans" if Arial is not installed
MIN_PT  <- 6          # AACR minimum type size in a graph (maximum 12)
FIX_SPELLING <- TRUE  # redraw "tumour(s)" as "tumor(s)" inside the figures
MAIN_NAME <- function(i) sprintf("Figure_%d", i)              # output file names
SUPP_NAME <- function(i) sprintf("Supplementary_Figure_S%d", i)
f       <- DPI / 72   # pixels per point

for (k in names(INPUTS)) if (!file.exists(INPUTS[[k]])) stop(k, ": file not found: ", INPUTS[[k]])
dir.create(OUT_DIR, showWarnings = FALSE)
tmp <- file.path(OUT_DIR, "_tmp"); dir.create(tmp, showWarnings = FALSE)

# ----------------------------------------------------------------------------- text-size audit
# AACR asks for 6-12 pt type in a graph. This reports what the source figures actually use, so the
# Figure 1-7 scripts can be corrected; nothing here can enlarge text that is already rendered.
audit_text_size <- function() {
  src <- setdiff(names(INPUTS), c("SUBTYPE", "INSERT", "F2D"))
  out <- do.call(rbind, lapply(src, function(k) {
    d <- pdf_data(INPUTS[[k]], font_info = TRUE)[[1]]
    t <- table(round(d$font_size, 1))
    data.frame(Source = k, File = basename(INPUTS[[k]]), Size_pt = as.numeric(names(t)),
               Items = as.integer(t), Below_minimum = as.numeric(names(t)) < MIN_PT - 0.05)
  }))
  write.csv(out, file.path(OUT_DIR, "CRC_text_size_audit.csv"), row.names = FALSE)
  bad <- out[out$Below_minimum, ]
  if (nrow(bad)) {
    message("\nType size below ", MIN_PT, " pt (AACR minimum). Fix these in the Figure 1-7 scripts:")
    for (k in unique(bad$Source))
      message(sprintf("  %-11s %s  (%d items at %s pt)", k, basename(INPUTS[[k]]),
                      sum(bad$Items[bad$Source == k]),
                      paste(bad$Size_pt[bad$Source == k], collapse = ", ")))
    message("  full list: CRC_text_size_audit.csv\n")
  } else message("\nAll source text is at least ", MIN_PT, " pt.\n")
  invisible(out)
}
audit_text_size()

# ----------------------------------------------------------------------------- Figure 2D
draw_fig2d <- function(csv, out) {
  st <- read.csv(csv)
  long <- do.call(rbind, lapply(c("TRU", "PP", "PI"), function(s)
    data.frame(Cohort = st$Cohort, Group = st$Group, Subtype = s, n = st[[s]])))
  tot <- aggregate(n ~ Cohort + Group, long, sum); names(tot)[3] <- "N"
  long <- merge(long, tot); long$pct <- 100 * long$n / long$N
  coh <- c("TCGA-LUAD", "CPTAC-LUAD", "CAS-LUAD", "OncoSG-LUAD")
  long$Cohort  <- factor(sub("-LUAD", "", long$Cohort), levels = sub("-LUAD", "", coh))
  long$Subtype <- factor(long$Subtype, levels = c("TRU", "PP", "PI"))
  long$Group   <- factor(long$Group, levels = c("Low", "High"))
  fp <- function(p) ifelse(p < 0.001, "italic(P) < 0.001",
                           sprintf("italic(P) == %s", formatC(p, digits = 2, format = "fg")))
  lab <- unique(st[, c("Cohort", "Fisher_P")])
  lab$Cohort <- factor(sub("-LUAD", "", lab$Cohort), levels = levels(long$Cohort)); lab$txt <- fp(lab$Fisher_P)
  p <- ggplot(long, aes(Subtype, pct, fill = Group)) +
    geom_col(position = position_dodge(width = .78), width = .72) +
    geom_text(data = lab, aes(x = 2, y = 78, label = txt), parse = TRUE, inherit.aes = FALSE,
              size = MIN_PT / 2.845, colour = "#222222") +
    facet_wrap(~Cohort, nrow = 1) +
    scale_fill_manual(values = c(Low = "#356D9A", High = "#BC492B"), breaks = c("Low", "High"),
                      labels = c(expression(Low ~ italic("EPB41L5")), expression(High ~ italic("EPB41L5"))), name = NULL) +
    scale_y_continuous(limits = c(0, 82), breaks = seq(0, 80, 20), expand = c(0, 0)) +
    labs(x = NULL, y = "Tumors (%)", title = "Expression subtype (Wilkerson 2012 centroids)") +
    theme_classic(base_size = MIN_PT, base_family = FONT) +
    # linewidth is in mm here: 0.25 mm = 0.71 pt, above the 0.5 pt minimum
    theme(plot.title = element_text(face = "bold", size = 8, margin = margin(b = 4)),
          strip.background = element_blank(), strip.text = element_text(face = "bold", size = MIN_PT),
          axis.text = element_text(size = MIN_PT, colour = "#222222"), axis.title.y = element_text(size = MIN_PT),
          axis.line = element_line(linewidth = .25), axis.ticks = element_line(linewidth = .25),
          legend.position = "bottom", legend.text = element_text(size = MIN_PT), legend.key.size = unit(2.4, "mm"),
          legend.margin = margin(0, 0, 0, 0), legend.box.margin = margin(-4, 0, 0, 0),
          panel.spacing = unit(1.2, "mm"), plot.margin = margin(2, 3, 1, 2))
  ggsave(out, p, width = 86, height = 55, units = "mm", device = cairo_pdf)
}
INPUTS$F2D <- file.path(tmp, "Fig2D_subtype_bars.pdf")
draw_fig2d(INPUTS$SUBTYPE, INPUTS$F2D)

# ----------------------------------------------------------------------------- helpers
render_page <- function(key)                 # whole source page as an image at DPI
  image_read(pdf_render_page(INPUTS[[key]], page = 1, dpi = DPI))
old_labels <- function(key) {                # bold lower-case single-letter panel labels (8 pt)
  d <- pdf_data(INPUTS[[key]], font_info = TRUE)[[1]]
  d[nchar(d$text) == 1 & d$text %in% letters & grepl("Bold", d$font_name) & abs(d$font_size - 8) < 0.6, ]
}
px <- function(v) round(v * f)

# ----------------------------------------------------------------------------- italics for genes and statistics
GENES <- c("EPB41L5", "EGFR", "KRAS", "TP53", "STK11", "KEAP1", "NF1", "BRAF", "MET", "ERBB2", "RB1", "SMARCA4",
           "NKX2-1", "TERT", "MYC", "MDM2", "CDK4", "CCND1", "CDKN2A", "PTEN", "SMAD4", "EPCAM", "CDH1", "CLDN3",
           "CLDN4", "CLDN7", "OCLN", "GRHL2", "VIM", "FN1", "ZEB1", "ZEB2", "SNAI1", "SNAI2", "TWIST1", "NCOA1",
           "NCOA2", "ARID2", "FOXJ2", "MEIS2", "TEAD1", "GABPA", "SMAD5", "FOXK2", "MEF2A", "SMAD3", "SPI1",
           "FOXP1", "JUN", "HIF1A", "SP1", "RELA", "ETS1", "NFKB1", "LYL1", "FOXM1", "HNF1B", "STAT3")
GENE_RE  <- paste0("(?<![A-Za-z0-9])(", paste(GENES, collapse = "|"), ")(?![A-Za-z0-9])")
STAT_RE  <- "^([(|]?)([PnNtz])([)|,]?)$"          # P, n, N, t, z alone or with a bracket / pipe / comma
SET_WORD <- c("targets", "signaling")              # gene-set names (eg, "MYC targets") stay roman

split_italic <- function(tok) {                    # -> data.frame(txt, it): pieces of one word
  m <- regmatches(tok, regexec(STAT_RE, tok))[[1]]
  if (length(m)) return(data.frame(txt = m[2:4], it = c(FALSE, TRUE, FALSE))[nzchar(m[2:4]), ])
  pos <- gregexpr(GENE_RE, tok, perl = TRUE)[[1]]
  if (pos[1] < 0) return(NULL)
  cut <- sort(unique(c(1, pos, pos + attr(pos, "match.length"), nchar(tok) + 1)))
  out <- data.frame(txt = substring(tok, head(cut, -1), tail(cut, -1) - 1), it = FALSE)
  out$it <- head(cut, -1) %in% pos
  out[nzchar(out$txt), ]
}
italic_cache <- list()
italic_words <- function(key) {                    # roman words in the source PDF that need italics
  if (!is.null(italic_cache[[key]])) return(italic_cache[[key]])
  d <- pdf_data(INPUTS[[key]], font_info = TRUE)[[1]]
  d$keep <- !grepl("Italic|Oblique|Symbol", d$font_name, ignore.case = TRUE)
  d$pieces <- lapply(d$text, split_italic)
  # An italic gene symbol written by R plotmath as a bare name (eg, italic(EPB41L5)) can come out letter-spaced
  # on Windows ("E P B 41 L 5"); such split italic symbols are joined and redrawn as one word.
  it_tok <- grepl("Italic|Oblique", d$font_name)
  extra <- list()
  for (i in which(it_tok)) {
    j <- i; txt <- d$text[i]
    while (j < nrow(d) && abs(d$y[j + 1] - d$y[i]) < 1 && d$x[j + 1] >= d$x[j] &&
           d$x[j + 1] - (d$x[j] + d$width[j]) <= 2.5 && any(startsWith(GENES, paste0(txt, d$text[j + 1])))) {
      j <- j + 1; txt <- paste0(txt, d$text[j])
    }
    if (j > i && txt %in% GENES) {
      r <- d[i, ]; r$text <- txt; r$width <- d$x[j] + d$width[j] - d$x[i]; r$height <- max(d$height[i:j])
      r$keep <- TRUE; r$pieces <- list(data.frame(txt = txt, it = TRUE)); extra[[length(extra) + 1]] <- r
    }
  }
  if (length(extra)) d <- rbind(d, do.call(rbind, extra))
  d <- d[d$keep & !vapply(d$pieces, is.null, TRUE), ]
  nxt <- pdf_data(INPUTS[[key]])[[1]]
  set_name <- vapply(seq_len(nrow(d)), function(i) {
    w <- nxt[abs(nxt$y - d$y[i]) < 1 & nxt$x > d$x[i] + d$width[i] & nxt$x < d$x[i] + d$width[i] + 5, ]
    any(w$text %in% SET_WORD) || any(grepl("^p[STY][0-9]", w$text))   # gene-set name or antibody (eg, STAT3 pY705)
  }, TRUE)
  same <- function(i) nxt[abs(nxt$y - d$y[i]) < 1 & !(nxt$x == d$x[i] & nxt$text == d$text[i]), ]
  d$right <- vapply(seq_len(nrow(d)), function(i) { s <- same(i); s <- s$x[s$x >= d$x[i] + d$width[i] - 0.5]
                                                   if (length(s)) min(s) - 0.2 else Inf }, 1)
  d$left  <- vapply(seq_len(nrow(d)), function(i) { s <- same(i); e <- (s$x + s$width)[s$x + s$width <= d$x[i] + 0.5]
                                                   if (length(e)) max(e) + 0.2 else -Inf }, 1)
  d <- d[!set_name, ]
  d$bold <- grepl("Bold", d$font_name)
  # vertical text: a tall, narrow box, or a short word stacked on the same x as a tall, narrow word (eg, "Score (z)")
  tall <- nxt$height > 1.5 * nxt$width & nchar(nxt$text) > 2
  d$rot <- vapply(seq_len(nrow(d)), function(i)
    (d$height[i] > 1.5 * d$width[i] && nchar(d$text[i]) > 2) ||
      any(tall & abs(nxt$x - d$x[i]) <= 1 & abs(nxt$y - d$y[i]) < 40), TRUE)
  italic_cache[[key]] <<- d
  d
}
ink_colors <- function(pg, x, y, w, h) {           # background and text colour inside a box (pt)
  a <- as.integer(image_data(image_crop(pg, geometry_area(max(1, px(w)), max(1, px(h)), px(x), px(y))), "rgb"))
  m <- matrix(a, ncol = 3); key <- paste(m[, 1], m[, 2], m[, 3])
  bg <- as.integer(strsplit(names(which.max(table(key))), " ")[[1]])
  ink <- m[which.max(colSums((t(m) - bg)^2)), ]
  c(bg = rgb(bg[1], bg[2], bg[3], maxColorValue = 255), ink = rgb(ink[1], ink[2], ink[3], maxColorValue = 255))
}
ink_span <- function(pg, x, y, w, h, size, rot = FALSE, bg = "#FFFFFF", lim = c(-Inf, Inf)) {
  # pdf_data() rounds boxes to whole points, so find the word's true extent from the rendered ink:
  # grow from the rounded box until a blank gap wider than a letter gap (about 0.18 em) is reached.
  pad <- 3
  # only the middle of the line box is scanned, so neighbouring lines, tiles and rules do not count
  if (!rot) { bx <- c(x - pad, y + 0.2 * h, w + 2 * pad, 0.7 * h) } else { bx <- c(x + 0.2 * w, y - pad, 0.7 * w, h + 2 * pad) }
  bx[1:2] <- pmax(bx[1:2], 0)
  a <- as.integer(image_data(image_crop(pg, geometry_area(px(bx[3]), px(bx[4]), px(bx[1]), px(bx[2]))), "rgb"))
  b <- col2rgb(bg)[, 1]
  ink <- sqrt((a[, , 1] - b[1])^2 + (a[, , 2] - b[2])^2 + (a[, , 3] - b[3])^2) > 60   # [row, col]
  prof <- if (!rot) colSums(ink) > 0 else rowSums(ink) > 0   # along the reading direction
  n <- length(prof); lo <- px(if (!rot) x - bx[1] else y - bx[2]) + 1; hi <- min(n, lo + px(if (!rot) w else h))
  core <- which(prof[lo:hi]) + lo - 1
  if (!length(core)) return(if (!rot) c(x, x + w) else c(y, y + h))
  gap <- max(2, px(0.18 * size)); L <- min(core); R <- max(core)
  repeat { nx <- which(prof[seq_len(n) > R]) ; nx <- if (length(nx)) min(nx) + R else NA
           if (is.na(nx) || nx - R > gap) break; R <- max(which(prof[1:min(n, nx + gap)])) }
  repeat { pv <- which(prof[seq_len(n) < L]); pv <- if (length(pv)) max(pv) else NA
           if (is.na(pv) || L - pv > gap) break; L <- pv }
  o <- if (!rot) bx[1] else bx[2]
  c(max(o + (L - 1) / f, lim[1]), min(o + R / f, lim[2]))   # never run into the neighbouring words
}
ink_rows <- function(pg, x0, x1, y, h, bg) {    # vertical extent and baseline of a word's ink (pt)
  top <- max(0, y - 1.5); a <- as.integer(image_data(image_crop(pg, geometry_area(max(1, px(x1 - x0)), px(h + 3), px(x0), px(top))), "rgb"))
  b <- col2rgb(bg)[, 1]
  ink <- sqrt((a[, , 1] - b[1])^2 + (a[, , 2] - b[2])^2 + (a[, , 3] - b[3])^2) > 60
  cnt <- rowSums(ink); core <- seq(px(y + 0.2 * h - top) + 1, min(length(cnt), px(y + 0.9 * h - top)))
  if (!any(cnt[core] > 0)) return(NULL)
  T <- B <- core[which.max(cnt[core])]             # grow one ink block from the densest row of the word
  lo <- max(1, px(y - 0.8 - top)); hi <- min(length(cnt), px(y + h + 1.2 - top))
  while (T > lo && cnt[T - 1] > 0) T <- T - 1
  while (B < hi && cnt[B + 1] > 0) B <- B + 1
  blk <- T:B; strong <- blk[cnt[blk] >= 0.35 * max(cnt[blk])]   # thin brackets / pipes do not set the baseline
  c(top = top + (T - 1) / f, bottom = top + B / f, base = top + max(strong) / f)
}
ink_cols <- function(pg, y0, y1, x, w, bg) {      # vertical text: horizontal extent and baseline (right side)
  left <- max(0, x - 1.5); a <- as.integer(image_data(image_crop(pg, geometry_area(px(w + 3), max(1, px(y1 - y0)), px(left), px(y0))), "rgb"))
  b <- col2rgb(bg)[, 1]
  ink <- sqrt((a[, , 1] - b[1])^2 + (a[, , 2] - b[2])^2 + (a[, , 3] - b[3])^2) > 60
  cnt <- colSums(ink); core <- seq(px(x + 0.2 * w - left) + 1, min(length(cnt), px(x + 0.9 * w - left)))
  if (!any(cnt[core] > 0)) return(NULL)
  L <- R <- core[which.max(cnt[core])]
  while (L > 1 && cnt[L - 1] > 0) L <- L - 1
  while (R < length(cnt) && cnt[R + 1] > 0) R <- R + 1
  blk <- L:R; strong <- blk[cnt[blk] >= 0.35 * max(cnt[blk])]
  c(left = left + (L - 1) / f, right = left + R / f, base = left + max(strong) / f)
}
base_cache <- list()
base_off <- function(size, it, bold) {             # px from annotate location to the baseline, measured once
  k <- paste(size, it, bold)
  if (is.null(base_cache[[k]])) {
    im <- image_annotate(image_blank(px(size * 3), px(size * 3), "white"), "H", font = FONT, size = px(size),
                         style = if (it) "italic" else "normal", weight = if (bold) 700 else 400,
                         color = "black", location = geometry_point(px(size / 2), 0))
    a <- as.integer(image_data(im, "rgb"))[, , 1]
    base_cache[[k]] <<- max(which(rowSums(a < 128) > 0))
  }
  base_cache[[k]]
}
str_w <- function(s, size, it, bold) {             # advance width in pt, measured with magick itself so that
  ink_w <- function(txt) {                         # it matches the text magick draws (trailing spaces kept by "|")
    im <- image_annotate(image_blank(px(size * (nchar(txt) + 4)), px(size * 3), "white"), txt, font = FONT,
                         style = if (it) "italic" else "normal", weight = if (bold) 700 else 400, size = px(size),
                         color = "black", location = geometry_point(px(size), px(size / 2)))
    image_info(image_trim(im))$width
  }
  (ink_w(paste0("|", s, "|")) - ink_w("||")) / f              # bars keep leading and trailing spaces
}
draw_pieces <- function(img, pcs, x, y, size, bold, col) {   # x, y in px of the canvas
  for (j in seq_len(nrow(pcs))) {
    img <- image_annotate(img, pcs$txt[j], font = FONT, style = if (pcs$it[j]) "italic" else "normal",
                          weight = if (bold) 700 else 400, size = px(size), color = col,
                          location = geometry_point(x, y))
    x <- x + px(str_w(pcs$txt[j], size, pcs$it[j], bold))
  }
  img
}
italicize <- function(cv, pg, key, cr) {           # redraw roman genes / statistics inside one crop (cv)
  d <- italic_words(key)
  for (i in seq_len(nrow(d))) {
    x <- d$x[i]; y <- d$y[i]; w <- d$width[i]; h <- d$height[i]
    if (x < cr[1] || x + w > cr[3] || y < cr[2] || y + h > cr[4]) next
    sz <- d$font_size[i]; pcs <- d$pieces[[i]]
    rot <- d$rot[i]                                  # vertical text (reads bottom to top)
    cl <- ink_colors(pg, x, y, w, h)
    X <- x - cr[1]; Y <- y - cr[2]
    sp <- ink_span(pg, x, y, w, h, sz, rot, cl["bg"], if (rot) c(-Inf, Inf) else c(d$left[i], d$right[i]))
    if (!rot) {
      X <- sp[1] - cr[1]
      vr <- ink_rows(pg, sp[1], sp[2], y, h, cl["bg"])
      if (is.null(vr)) vr <- c(top = y, bottom = y + h, base = y + 0.8 * h)
      # baseline = bottom of the gene symbol / statistic letter itself (no descenders); brackets are ignored
      rw <- vapply(pcs$txt, str_w, 1, size = sz, it = FALSE, bold = d$bold[i]); sc <- (sp[2] - sp[1]) / sum(rw)
      j <- which(pcs$it)[1]; c0 <- sp[1] + sum(rw[seq_len(j - 1)]) * sc
      vb <- ink_rows(pg, c0 + 0.1, c0 + rw[j] * sc - 0.1, y, h, cl["bg"])
      if (!is.null(vb)) vr["base"] <- vb["bottom"]
      cv <- image_composite(cv, image_blank(px(sp[2] - sp[1] + 0.5), px(vr["bottom"] - vr["top"] + 0.5), cl["bg"]),
                            offset = geometry_point(px(X - 0.25), px(vr["top"] - cr[2] - 0.25)))
      cv <- draw_pieces(cv, pcs, px(X), px(vr["base"] - cr[2]) - base_off(sz, TRUE, d$bold[i]), sz, d$bold[i], cl["ink"])
    } else {
      hc <- ink_cols(pg, sp[1], sp[2], x, w, cl["bg"])
      if (is.null(hc)) hc <- c(left = x, right = x + w, base = x + 0.8 * w)
      cv <- image_composite(cv, image_blank(px(hc["right"] - hc["left"] + 0.5), px(sp[2] - sp[1] + 0.5), cl["bg"]),
                            offset = geometry_point(px(hc["left"] - cr[1] - 0.25), px(sp[1] - cr[2] - 0.25)))
      len <- sp[2] - sp[1] + 2; Bt <- px(1.25 * sz)          # tile: text left to right, baseline at row Bt
      tile <- draw_pieces(image_blank(px(len), px(1.6 * sz), "none"), pcs, px(0.5), Bt - base_off(sz, TRUE, d$bold[i]),
                          sz, d$bold[i], cl["ink"])
      cv <- image_composite(cv, image_rotate(tile, 270),     # rotated: reads bottom to top, baseline on the right
                            offset = geometry_point(px(hc["base"] - cr[1]) - Bt, px(sp[2] - cr[2] + 0.5 - len)))
    }
    if (i %% 4 == 0) invisible(gc())               # release intermediate images (ImageMagick cache limits)
  }
  cv
}
white_box <- function(w, h) image_blank(max(1, px(w)), max(1, px(h)), "white")

# items : list(src, crop = c(x0, y0, x1, y1), at = c(x, y), cover = TRUE) in pt, top-left origin
# labels: list(c(letter, x, y)); texts: list(list(text, x, y, size, bold)); white: list(c(x, y, w, h))
# images: list(list(img, x, y, w, h))
# ----------------------------------------------------------------------------- text swaps (panel references)
# A swap finds a run of words in the source PDF (eg, "(b," "c)") and redraws it with new text (eg, "(A, B)"),
# so it follows the words wherever the source figure places them. Use = which words of the run are replaced.
swap_text <- function(cv, pg, key, cr, sw) {
  d <- pdf_data(INPUTS[[key]], font_info = TRUE)[[1]]
  n <- length(sw$find); use <- if (is.null(sw$use)) seq_len(n) else sw$use
  hit <- NULL
  for (i in seq_len(nrow(d) - n + 1)) {
    j <- i:(i + n - 1)
    if (all(d$text[j] == sw$find) && all(abs(d$y[j] - d$y[i]) < 1) &&
        d$x[i] >= cr[1] && d$x[j[n]] <= cr[3] && d$y[i] >= cr[2] && d$y[i] <= cr[4]) { hit <- j[use]; found <- j; break }
  }
  if (is.null(hit)) { message("  note: text '", paste(sw$find, collapse = " "), "' not found in ", key, "; left as is"); return(cv) }
  # The whole phrase on that line (words joined by normal spaces) is redrawn with the new text, so the cover
  # starts and ends in clear space and the baseline comes from the full line; italic words stay italic.
  # words of that line in left-to-right order (pdf_data does not always list them in that order)
  ln <- which(abs(d$y - d$y[found[1]]) < 1 & d$x >= cr[1] & d$x + d$width <= cr[3])
  ln <- ln[order(d$x[ln])]
  a <- min(match(found, ln)); b <- max(match(found, ln))
  # pdf_data() rounds x and width to whole points, so a one-space gap can measure up to about 3 pt;
  # real gaps between separate labels in these figures are far wider.
  gap <- function(u, v) d$x[ln[v]] - (d$x[ln[u]] + d$width[ln[u]])
  while (a > 1 && gap(a - 1, a) <= 3.2) a <- a - 1
  while (b < length(ln) && gap(b, b + 1) <= 3.2) b <- b + 1
  chain <- ln[a:b]
  word <- function(r) {
    w <- if (grepl("Italic|Oblique", d$font_name[r])) data.frame(txt = d$text[r], it = TRUE) else split_italic(d$text[r])
    if (is.null(w)) data.frame(txt = d$text[r], it = FALSE) else w
  }
  pcs <- data.frame(txt = character(0), it = logical(0)); first <- TRUE
  for (r in chain) {
    if (r %in% hit && r != hit[1]) next
    if (!first) pcs <- rbind(pcs, data.frame(txt = " ", it = FALSE))
    pcs <- rbind(pcs, if (r == hit[1]) data.frame(txt = sw$new, it = FALSE) else word(r)); first <- FALSE
  }
  g <- cumsum(c(TRUE, diff(pcs$it) != 0))                     # merge runs of the same style into one string
  pcs <- data.frame(txt = tapply(pcs$txt, g, paste, collapse = ""), it = tapply(pcs$it, g, `[`, 1))
  same <- d[setdiff(ln, chain), ]
  lo <- max(c(-Inf, (same$x + same$width)[same$x + same$width <= d$x[chain[1]]])) + 1
  hi <- min(c(Inf, same$x[same$x >= d$x[chain[length(chain)]] + d$width[chain[length(chain)]]])) - 1
  hit <- chain
  x0 <- min(d$x[hit]); x1 <- max(d$x[hit] + d$width[hit]); y <- d$y[hit[1]]; h <- max(d$height[hit])
  sz <- d$font_size[hit[1]]; bold <- grepl("Bold", d$font_name[hit[1]])
  cl <- ink_colors(pg, x0, y, x1 - x0, h)
  sp <- ink_span(pg, x0, y, x1 - x0, h, sz, FALSE, cl["bg"], c(lo, hi))
  vr <- ink_rows(pg, sp[1], sp[2], y, h, cl["bg"])
  if (is.null(vr)) vr <- c(top = y, bottom = y + h, base = y + 0.8 * h)
  cv <- image_composite(cv, image_blank(px(sp[2] - sp[1] + 0.5), px(vr["bottom"] - vr["top"] + 0.5), cl["bg"]),
                        offset = geometry_point(px(sp[1] - cr[1] - 0.25), px(vr["top"] - cr[2] - 0.25)))
  draw_pieces(cv, pcs, px(sp[1] - cr[1]),
              px(vr["base"] - cr[2]) - base_off(sz, FALSE, bold), sz, bold, cl["ink"])
}

# y (pt) of the first run of words in a source PDF, so crops follow the layout of the figures you made
find_y <- function(key, words, default) {
  d <- pdf_data(INPUTS[[key]])[[1]]; n <- length(words)
  for (i in seq_len(nrow(d) - n + 1)) if (all(d$text[i:(i + n - 1)] == words)) return(d$y[i])
  message("  note: '", paste(words, collapse = " "), "' not found in ", key, "; default crop used"); default
}

compose <- function(name, W, H, items = list(), labels = list(), texts = list(), white = list(), images = list(),
                    post = NULL) {
  cv <- image_blank(px(W), px(H), "white")
  for (it in items) {
    cr <- it$crop; at <- it$at
    pg <- image_flatten(image_background(render_page(it$src), "white"))
    im <- image_crop(pg, geometry_area(px(cr[3] - cr[1]), px(cr[4] - cr[2]), px(cr[1]), px(cr[2])))
    if (is.null(it$italic) || it$italic) im <- italicize(im, pg, it$src, cr)
    for (sw in it$swaps) im <- swap_text(im, pg, it$src, cr, sw)
    cv <- image_composite(cv, im, offset = geometry_point(px(at[1]), px(at[2])))
    rm(pg, im); invisible(gc())
    if (is.null(it$cover) || it$cover) {
      ol <- old_labels(it$src)
      for (i in seq_len(nrow(ol))) {
        lx <- ol$x[i]; ly <- ol$y[i]
        if (lx + ol$width[i] >= cr[1] && lx <= cr[3] && ly + ol$height[i] >= cr[2] && ly <= cr[4])   # touches the crop
          # pdf_data() rounds boxes to whole points, so the cover is padded to hide every edge of the old letter
          cv <- image_composite(cv, white_box(ol$width[i] + 4.5, ol$height[i] + 3),
                                offset = geometry_point(px(at[1] + lx - cr[1] - 1.5), px(at[2] + ly - cr[2] - 1)))
      }
    }
  }
  for (g in images)
    cv <- image_composite(cv, image_resize(g[[1]], geometry_size_pixels(px(g[[4]]), px(g[[5]]), preserve_aspect = FALSE)),
                          offset = geometry_point(px(g[[2]]), px(g[[3]])))
  for (b in white) cv <- image_composite(cv, white_box(b[3], b[4]), offset = geometry_point(px(b[1]), px(b[2])))
  for (L in labels)
    cv <- image_annotate(cv, L[[1]], font = FONT, weight = 700, size = px(9), color = "black",
                         location = geometry_point(px(as.numeric(L[[2]])), px(as.numeric(L[[3]]) - 1.2)))
  for (t in texts)
    cv <- image_annotate(cv, t[[1]], font = FONT, weight = if (isTRUE(t[[5]])) 700 else 400, size = px(t[[4]]),
                         color = if (isTRUE(t[[5]])) "black" else "#5F5F5F",
                         location = geometry_point(px(t[[2]]), px(t[[3]] - 0.2)))
  if (!is.null(post)) cv <- post(cv)
  cv <- image_background(cv, "white") |> image_flatten()
  image_write(cv, file.path(OUT_DIR, paste0(name, ".tiff")), format = "tiff", density = DPI, compression = "LZW")
  image_write(image_convert(cv, colorspace = "sRGB"), file.path(OUT_DIR, paste0(name, ".pdf")), format = "pdf",
              density = DPI, compression = "Zip")   # lossless (JPEG blurred the text)
  rm(cv); invisible(gc())
  message("saved ", name, sprintf(" (%.0f x %.0f pt = %.0f x %.0f mm)", W, H, W / 72 * 25.4, H / 72 * 25.4))
}

# ----------------------------------------------------------------------------- insert images
# Images are taken in the order they appear in the document (1st = single-cell/PRISM, 2nd = Visium),
# whatever their file names inside the .docx (Word renames them, eg, image3.png, image4.png).
insert_images <- function(docx) {
  xml <- c("word/document.xml", "word/_rels/document.xml.rels")
  unzip(docx, files = xml, exdir = file.path(tmp, "docx"))
  rd <- function(m) { f <- file.path(tmp, "docx", m); readChar(f, file.size(f), useBytes = TRUE) }
  doc <- rd("word/document.xml"); rels <- rd("word/_rels/document.xml.rels")
  ids <- unique(gsub('r:embed="|"', "", regmatches(doc, gregexpr('r:embed="[^"]+"', doc))[[1]]))
  el  <- regmatches(rels, gregexpr("<Relationship [^>]*>", rels))[[1]]
  rid <- sub('.*Id="([^"]+)".*', "\\1", el); tgt <- sub('.*Target="([^"]+)".*', "\\1", el)
  media <- paste0("word/", sub("^/?(word/)?", "", tgt[match(ids, rid)]))
  media <- media[!is.na(match(ids, rid)) & grepl("\\.(png|jpe?g|tiff?)$", media, ignore.case = TRUE)]
  if (length(media) < 2) stop("The insert .docx must contain the single-cell and Visium figures as images (found ",
                              length(media), ").")
  unzip(docx, files = media[1:2], exdir = tmp, junkpaths = TRUE)
  im <- lapply(file.path(tmp, basename(media[1:2])), image_read)
  sz <- vapply(im, function(x) c(image_info(x)$width, image_info(x)$height), numeric(2))
  if (any(sz[1, ] < 2318) || any(sz[2, ] < 1890))
    stop("Insert images are ", paste(sz[1, ], sz[2, ], sep = " x ", collapse = " and "),
         " px; the crop boxes below need the 2318 x 1947 px figures.")
  cat("Insert images used: ", paste(basename(media[1:2]), collapse = ", "), "\n", sep = "")
  im
}
ins <- insert_images(INPUTS$INSERT); sc <- ins[[1]]; sp <- ins[[2]]; rm(ins)
crop_mask <- function(im, box, masks = list()) {           # box/masks in source pixels: x0, y0, x1, y1
  im <- image_crop(im, geometry_area(box[3] - box[1], box[4] - box[2], box[1], box[2]))
  for (m in masks) im <- image_composite(im, image_blank(m[3] - m[1], m[4] - m[2], "white"),
                                         offset = geometry_point(m[1], m[2]))   # remove old panel letter
  im
}
scA  <- crop_mask(sc, c(60, 270, 1200, 940),  list(c(222, 2, 268, 46)))                      # Suppl 2A
scB  <- crop_mask(sc, c(1290, 270, 2270, 940), list(c(132, 2, 175, 46)))                     # Suppl 2B
scC  <- crop_mask(sc, c(55, 1020, 1155, 1748), list(c(230, 4, 268, 50)))                    # Suppl 2C (PRISM) only
spat <- crop_mask(sp, c(150, 270, 2200, 1890))                                               # Suppl 3

W <- 518   # 183 mm
# ----------------------------------------------------------------------------- Figure 1
compose(MAIN_NAME(1), W, 357 + 363,
  items = list(list(src = "F1_kmroc", crop = c(0, 0, 518, 357), at = c(0, 0)),
               list(src = "F1_cox",   crop = c(0, 8, 518, 371), at = c(0, 357))),
  labels = list(c("A", 8, 23.3), c("B", 8, 213.2), c("C", 13.5, 357 + 42.1), c("D", 13.5, 357 + 153.8)))

# ----------------------------------------------------------------------------- Figure 2
yB <- 388; yC <- 502
compose(MAIN_NAME(2), W, yC + 172,
  items = list(list(src = "F3_somatic", crop = c(0, 0, 518, 388),   at = c(0, 0)),
               list(src = "F3_somatic", crop = c(0, 389, 518, 500), at = c(0, yB)),
               list(src = "F4_cna",     crop = c(245, 8, 518, 180), at = c(0, yC)),
               list(src = "F2D",        crop = c(0, 0, 243.8, 155.9), at = c(274, yC + 4), cover = FALSE)),
  labels = list(c("A", 16.5, 4.6), c("B", 16.5, yB + 3.9), c("C", 3, yC + 4.6), c("D", 268, yC + 4.6)))

# ----------------------------------------------------------------------------- Figure 3
us <- function(find, new) if (FIX_SPELLING) list(list(find = find, new = new)) else list()
compose(MAIN_NAME(3), W, 607,
  items = list(list(src = "F5", crop = c(0, 5, 518, 442),   at = c(0, 0),                # panel refs in overview
                    swaps = list(list(find = c("(b,", "c)"), new = "(A, B)"), list(find = "(d)", new = "(C)"))),
               list(src = "F5", crop = c(0, 444, 383, 612), at = c(0, 439),
                    swaps = us("Tumour", "Tumor"))),
  labels = list(c("A", 8, 11.5), c("B", 8, 222), c("C", 271.6, 222), c("D", 8, 443.4)))

# ----------------------------------------------------------------------------- Figure 4
yE <- find_y("F7", c("TCGA", "RPPA:", "all"), 193)        # Figure 7 panel e title
yF <- find_y("F7", c("TCGA", "RPPA:", "pathway"), 350)    # Figure 7 panel f title
yT <- find_y("F7", c("Tumours", "of"), 481)              # Figure 7 footnote
r1 <- 0; r2 <- 191; r3 <- r2 + (yE - 7 - 8) + 4
k <- (518 - 6) / (1140 + 980); wA <- 1140 * k; wB <- 980 * k; hD <- 670 * k
compose(MAIN_NAME(4), W, r3 + hD + 2,
  items = list(list(src = "F6", crop = c(0, 8, 518, 197),     at = c(0, r1),             # "markers in a" -> "in A"
                    swaps = list(list(find = c("a", "(genes"), use = 1, new = "A"))),
               list(src = "F7", crop = c(4, 8, 308, yE - 7),  at = c(0, r2)),
               list(src = "F7", crop = c(288, yF - 2, 503, yT - 1), at = c(303, r2 + 2))),
  white = list(c(302.5, r2 + 5, 2.5, 8)),                                                     # remnant of old label "f"
  labels = list(c("A", 8, r1 + 5.4), c("B", 274.5, r1 + 5.4), c("C", 8, r2 + 5.2), c("D", 4, r3 + 1)),
  images = list(list(scA, 0, r3, wA, hD), list(scB, wA + 6, r3, wB, hD)))

# ----------------------------------------------------------------------------- eFigures 2-7
compose(SUPP_NAME(2), W, 186, items = list(list(src = "F3_somatic", crop = c(0, 507, 518, 693), at = c(0, 0))))

compose(SUPP_NAME(3), W, 560,
  items = list(list(src = "F4_cna", crop = c(0, 8, 247, 180),   at = c(0, 0)),
               list(src = "F4_cna", crop = c(0, 178, 518, 566), at = c(0, 172),
                    swaps = us("tumours)", "tumors)"))),
  labels = list(c("A", 8, 4.6), c("B", 8, 176.6), c("C", 8, 398)))

compose(SUPP_NAME(4), W, 333,
  items = list(list(src = "F6", crop = c(0, 204, 518, 537), at = c(0, 0),
                    swaps = c(list(list(find = c("c", "or", "d;"), new = "A or B;")),
                              us("tumours;", "tumors;")))),
  labels = list(c("A", 8, 5), c("B", 263, 5), c("C", 8, 212)))

yBend <- local({                                           # lowest text of Figure 7 panel c (its 2-line footnote)
  d <- pdf_data(INPUTS$F7)[[1]]; d <- d[d$x >= 304 & d$y < yE - 3, ]; max(d$y + d$height)
})
yC5 <- (yBend - 8) + 4                                      # panel C starts below the whole of panel B
# The Figure 7 footnote (sample sizes) is left out here; the numbers are given in the eFigure 5 legend.
compose(SUPP_NAME(5), W, max(yT - 2 - (yE - 3), yC5 + (yF - yE + 1.5)),
  items = list(list(src = "F7", crop = c(0, yE - 3, 288, yT - 2), at = c(0, 0)),
               list(src = "F7", crop = c(304, 8, 518, yBend + 1), at = c(290, 0),       # "Fig. 5d" -> "Fig. 3C"
                    swaps = list(list(find = c("Fig.", "5d"), new = "Fig. 3C"))),
               list(src = "F7", crop = c(288, yE - 1, 518, yF + 0.5), at = c(290, yC5))),
  white = list(c(290, 145, 6, 9)),                                                            # cut-off "0.05"
  labels = list(c("A", 8, 1), c("B", 290, 1), c("C", 290, yC5 + 1)))

k <- 518 / 2263                                     # same scale as before: text size unchanged
compose(SUPP_NAME(6), 1100 * k, 728 * k, images = list(list(scC, 0, 0, 1100 * k, 728 * k)))   # PRISM only

k <- 518 / 2050
compose(SUPP_NAME(7), W, 1620 * k, images = list(list(spat, 0, 0, 518, 1620 * k)))

unlink(tmp, recursive = TRUE)
message("Done: ", normalizePath(OUT_DIR))
