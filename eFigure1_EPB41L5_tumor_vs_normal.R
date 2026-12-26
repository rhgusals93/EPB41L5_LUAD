# =============================================================================
# eFigure 1 | EPB41L5 mRNA and protein in LUAD tumors vs normal lung
#   A  TCGA-LUAD mRNA  : solid tissue normal (raw data) vs tumor (master patients)  - Wilcoxon rank-sum
#   B  TCGA-LUAD mRNA  : matched normal-tumor pairs (master patients)                 - Wilcoxon signed-rank
#   B  CAS-LUAD protein: normal adjacent tissue (raw data) vs tumor (master patients) - Wilcoxon rank-sum
#   C  CPTAC-LUAD protein: NAT vs tumor (master patients)                             - Wilcoxon rank-sum
#   D-F  the matched normal-tumor pairs of A-C                                        - Wilcoxon signed-rank
# mRNA  : log2(TPM + 1), GDC STAR counts (TCGA-LUAD_STAR_TPM_annotated.csv)
# Protein (CAS)  : log2 iBAQ, Xu et al. Cell 2020 Table S4B (same values as Figure 7)
# Protein (CPTAC): log2 two-component normalized TMT ratio to the common reference,
#   Gillette et al. Cell 2020 Table S3A (mmc3.xlsx, sheet "Table S3A"), which holds the 110 tumours
#   AND the 101 NATs. The 110 tumour values are IDENTICAL to the cBioPortal luad_cptac_2020 release
#   used in Figure 7 (checked sample by sample: 110/110, maximum difference 0). EPB41L5 appears twice;
#   the entry with more spectra (NP_065960.2, 612) is used, which is the one cBioPortal carries.
# Tumors are restricted to master-file patients; normals are all normal samples in the raw data.
# Packages: install.packages(c("data.table", "readxl", "ggplot2"))
# Usage   : source("eFigure1_EPB41L5_tumor_vs_normal.R"); select the 7 inputs, then the output folder
# =============================================================================
suppressPackageStartupMessages({ library(data.table); library(readxl); library(ggplot2); library(grid) })
GENE <- "EPB41L5"
N_CPTAC_SAMPLES <- 211L     # Table S3A: 110 tumours + 101 NATs, in the last columns
FONT <- "Arial"      # use "Helvetica" or "Liberation Sans" if Arial is not installed
COL  <- c(Normal = "#7F9DB9", Tumor = "#BC492B")

# Each selection is checked; a wrong file is reported and the prompt repeats (up to 3 times).
hdr_of <- function(p) tryCatch(names(fread(p, nrows = 0, showProgress = FALSE)), error = function(e) character(0))
pick <- function(msg, ok, need) {
  for (try in 1:3) {
    cat("\n", msg, "\n", sep = ""); p <- file.choose(); cat("   -> ", basename(p), "\n", sep = "")
    if (isTRUE(tryCatch(ok(p), error = function(e) FALSE))) return(p)
    cat("   !! This does not look like the right file (", need, "). Please select again.\n", sep = "")
  }
  stop("Wrong file selected 3 times for: ", msg)
}
f_tpm   <- pick("1/8. Select TCGA-LUAD expression CSV (TCGA-LUAD_STAR_TPM_annotated.csv; Gene_Symbol + samples, log2(TPM+1))",
                function(p) all(c("Gene_Symbol") %in% hdr_of(p)) && any(grepl("^TCGA-.*-11[A-Z]$", hdr_of(p))),
                "needs a Gene_Symbol column and TCGA-...-11A normal samples")
f_tmast <- pick("2/8. Select TCGA master CSV (TCGA_LUAD_EPB41L5_MASTER_MRNA_MEDIAN_HIGH_LOW_FINAL.csv)",
                function(p) all(c("RNA_Sample_ID", "EPB41L5_expression") %in% hdr_of(p)) &&
                  any(grepl("^TCGA-", fread(p, select = "RNA_Sample_ID", nrows = 5)[[1]])),
                "needs RNA_Sample_ID and EPB41L5_expression with TCGA IDs")
f_tclin <- pick("3/8. Select TCGA clinical TSV (TCGA-LUAD.clinical.tsv.gz; used to confirm 'Solid Tissue Normal')",
                function(p) all(c("sample", "sample_type.samples") %in% hdr_of(p)),
                "needs columns 'sample' and 'sample_type.samples'")
f_cmast <- pick("4/8. Select CAS master CSV (CAS_LUAD_EPB41L5_master.csv)",
                function(p) all(c("Patient_ID", "EPB41L5_expression") %in% hdr_of(p)) &&
                  any(grepl("^LUAD_[0-9]+$", fread(p, select = "Patient_ID", nrows = 5)[[1]])),
                "needs Patient_ID with CAS IDs such as LUAD_17")
f_cprot <- pick("5/8. Select CAS proteome Excel (1-s2.0-S0092867420306760-mmc4.xlsx; sheet Table S4B)",
                function(p) grepl("\\.xlsx$", p, ignore.case = TRUE) && "Table S4B" %in% readxl::excel_sheets(p),
                "needs an .xlsx file with sheet 'Table S4B'")
f_pmast <- pick("6/7. Select CPTAC master CSV (CPTAC_LUAD_EPB41L5_master...csv)",
                function(p) all(c("Patient_ID", "EPB41L5_expression") %in% hdr_of(p)) &&
                  any(grepl("^C3[LN]-|^11LU", fread(p, select = "Patient_ID", nrows = 5)[[1]])),
                "needs Patient_ID with CPTAC IDs such as C3N-01799")
f_ps3   <- pick("7/7. Select CPTAC Table S3 Excel (mmc3.xlsx; sheet 'Table S3A')",
                function(p) grepl("\\.xlsx$", p, ignore.case = TRUE) &&
                  "Table S3A" %in% readxl::excel_sheets(p),
                "needs an .xlsx file with sheet 'Table S3A'")

choose_output_dir <- function() {
  if (.Platform$OS.type == "windows") {
    out <- utils::choose.dir(default = getwd(), caption = "Select folder for eFigure 1 outputs")
    if (!is.na(out) && nzchar(out)) return(out)
  }
  if (requireNamespace("rstudioapi", quietly = TRUE) && rstudioapi::isAvailable()) {
    out <- rstudioapi::selectDirectory(caption = "Select folder for eFigure 1 outputs", path = getwd())
    if (!is.null(out) && nzchar(out)) return(out)
  }
  getwd()
}
OUT <- file.path(choose_output_dir(), "eFigure1_tumor_vs_normal"); dir.create(OUT, showWarnings = FALSE, recursive = TRUE)

# ----------------------------------------------------------------------------- TCGA mRNA
hdr <- names(fread(f_tpm, nrows = 0))
tpm <- fread(f_tpm, select = c("Gene_Symbol", hdr[grepl("^TCGA-", hdr)]))
row <- tpm[Gene_Symbol == GENE]
if (nrow(row) != 1) stop("TCGA: expected one ", GENE, " row, found ", nrow(row))
expr <- unlist(row[, -1]); names(expr) <- toupper(names(expr))
samp <- data.frame(sample = names(expr), value = as.numeric(expr), stringsAsFactors = FALSE)
samp$patient <- substr(samp$sample, 1, 12); samp$code <- substr(samp$sample, 14, 15)

tm <- fread(f_tmast, data.table = FALSE)
tm$RNA_Sample_ID <- toupper(tm$RNA_Sample_ID)
tum <- samp[samp$sample %in% tm$RNA_Sample_ID, ]
if (nrow(tum) != nrow(tm)) warning("TCGA: ", nrow(tm) - nrow(tum), " master tumor samples not found in the TPM file")
# check: TPM-derived values reproduce the master expression column
chk <- merge(tum, tm[, c("RNA_Sample_ID", "EPB41L5_expression")], by.x = "sample", by.y = "RNA_Sample_ID")
cat(sprintf("\nTCGA master check: max |TPM file - master| = %.2e over %d tumors\n",
            max(abs(chk$value - chk$EPB41L5_expression)), nrow(chk)))

cl <- fread(f_tclin, data.table = FALSE)
cl_st <- setNames(cl[["sample_type.samples"]], toupper(cl[["sample"]]))
nor <- samp[samp$code == "11", ]
st  <- cl_st[nor$sample]
nor <- nor[is.na(st) | st == "Solid Tissue Normal", ]           # keep confirmed (or unlisted) normals
cat(sprintf("TCGA normals: %d solid tissue normal samples (%d confirmed in clinical file)\n",
            nrow(nor), sum(!is.na(st) & st == "Solid Tissue Normal")))
nor <- nor[order(nor$patient, nor$sample), ]; nor <- nor[!duplicated(nor$patient), ]   # one normal per patient (11A first)

tcga_unp <- rbind(data.frame(Group = "Normal", value = nor$value), data.frame(Group = "Tumor", value = tum$value))
pair_t <- merge(nor[, c("patient", "value")], tum[, c("patient", "value")], by = "patient", suffixes = c("_N", "_T"))

# ----------------------------------------------------------------------------- CAS protein
cm <- fread(f_cmast, data.table = FALSE)
pr <- as.data.frame(read_excel(f_cprot, sheet = "Table S4B", na = "NA"))
pr <- pr[!is.na(pr[["Gene name"]]) & pr[["Gene name"]] == GENE, ]
if (nrow(pr) != 1) stop("CAS: expected one ", GENE, " row, found ", nrow(pr))
cols <- grep("^iBAQ LUAD_[0-9]+[TN]$", names(pr), value = TRUE)
v <- as.numeric(unlist(pr[1, cols])); v[!is.finite(v) | v <= 0] <- NA
cas <- data.frame(id = sub("^iBAQ (LUAD_[0-9]+)[TN]$", "\\1", cols), type = sub("^.*([TN])$", "\\1", cols),
                  value = log2(v), stringsAsFactors = FALSE)
cas_t <- cas[cas$type == "T" & cas$id %in% cm$Patient_ID & !is.na(cas$value), ]
cas_n <- cas[cas$type == "N" & !is.na(cas$value), ]
cat(sprintf("CAS: %d master tumors with protein (of %d), %d normals with protein (of %d)\n",
            nrow(cas_t), sum(cm$Patient_ID %in% cas$id[cas$type == "T"]), nrow(cas_n), sum(cas$type == "N")))
cas_unp <- rbind(data.frame(Group = "Normal", value = cas_n$value), data.frame(Group = "Tumor", value = cas_t$value))
pair_c <- merge(cas_n[, c("id", "value")], cas_t[, c("id", "value")], by = "id", suffixes = c("_N", "_T"))

# ----------------------------------------------------------------------------- CPTAC protein
read_cptac_s3a <- function(path) {          # Table S3A -> named vector by sample column
  x <- readxl::read_excel(path, sheet = "Table S3A", skip = 2, col_types = "text",
                          .name_repair = "minimal")
  i <- which(x[["geneSymbol"]] == GENE)
  if (!length(i)) stop("CPTAC: ", GENE, " not found in Table S3A")
  if (length(i) > 1) {                      # keep the entry with the most spectra (= the cBioPortal one)
    n <- suppressWarnings(as.numeric(x[["numSpectraProteinObserved"]][i]))
    i <- i[which.max(n)]
  }
  S <- ncol(x) - N_CPTAC_SAMPLES
  v <- suppressWarnings(as.numeric(unlist(x[i, (S + 1):ncol(x)])))
  setNames(v, names(x)[(S + 1):ncol(x)])
}
cp <- read_cptac_s3a(f_ps3)
# Excel prefixes IDs that start with a digit with "X"; dots in the header stand for hyphens
cid <- function(s) sub("^X(?=[0-9])", "", gsub(".", "-", s, fixed = TRUE), perl = TRUE)
is_nat <- grepl("-N$", gsub(".", "-", names(cp), fixed = TRUE))
pt_all <- setNames(cp[!is_nat], cid(names(cp)[!is_nat]))
pn_all <- setNames(cp[is_nat],  sub("-N$", "", cid(names(cp)[is_nat])))
pm <- fread(f_pmast, data.table = FALSE)
keep_t <- names(pt_all) %in% pm$Patient_ID & !is.na(pt_all)
keep_n <- !is.na(pn_all)
cpt_t <- data.frame(id = names(pt_all)[keep_t], value = unname(pt_all[keep_t]), stringsAsFactors = FALSE)
cpt_n <- data.frame(id = names(pn_all)[keep_n], value = unname(pn_all[keep_n]), stringsAsFactors = FALSE)
cat(sprintf("CPTAC: %d master tumors with protein (of %d in file), %d NATs with protein (of %d)\n",
            nrow(cpt_t), sum(!is.na(pt_all)), nrow(cpt_n), sum(!is.na(pn_all))))
cpt_unp <- rbind(data.frame(Group = "Normal", value = cpt_n$value),
                 data.frame(Group = "Tumor",  value = cpt_t$value))
pair_p <- merge(cpt_n, cpt_t, by = "id", suffixes = c("_N", "_T"))

# ----------------------------------------------------------------------------- statistics
fmtp <- function(p) if (p < 0.001) "italic(P) < 0.001" else sprintf("italic(P) == '%s'", formatC(p, digits = 2, format = "fg"))
unp_test <- function(d) wilcox.test(value ~ Group, data = d, exact = FALSE)$p.value
pr_test  <- function(d) wilcox.test(d$value_T, d$value_N, paired = TRUE, exact = FALSE)$p.value
stats <- data.frame(
  Panel = LETTERS[1:6],
  Comparison = c("TCGA mRNA: normal vs tumor", "CAS protein: normal vs tumor", "CPTAC protein: NAT vs tumor",
                 "TCGA mRNA: matched pairs", "CAS protein: matched pairs", "CPTAC protein: matched pairs"),
  Test = rep(c("Wilcoxon rank-sum", "Wilcoxon signed-rank"), each = 3),
  n_Normal = c(sum(tcga_unp$Group == "Normal"), sum(cas_unp$Group == "Normal"), sum(cpt_unp$Group == "Normal"),
               nrow(pair_t), nrow(pair_c), nrow(pair_p)),
  n_Tumor  = c(sum(tcga_unp$Group == "Tumor"),  sum(cas_unp$Group == "Tumor"),  sum(cpt_unp$Group == "Tumor"),
               nrow(pair_t), nrow(pair_c), nrow(pair_p)),
  Median_Normal = c(median(nor$value), median(cas_n$value), median(cpt_n$value),
                    median(pair_t$value_N), median(pair_c$value_N), median(pair_p$value_N)),
  Median_Tumor  = c(median(tum$value), median(cas_t$value), median(cpt_t$value),
                    median(pair_t$value_T), median(pair_c$value_T), median(pair_p$value_T)),
  P = c(unp_test(tcga_unp), unp_test(cas_unp), unp_test(cpt_unp),
        pr_test(pair_t), pr_test(pair_c), pr_test(pair_p)))
stats$Median_diff_Tumor_minus_Normal <- c(
  stats$Median_Tumor[1] - stats$Median_Normal[1],
  stats$Median_Tumor[2] - stats$Median_Normal[2],
  stats$Median_Tumor[3] - stats$Median_Normal[3],
  median(pair_t$value_T - pair_t$value_N),
  median(pair_c$value_T - pair_c$value_N),
  median(pair_p$value_T - pair_p$value_N))
print(stats, digits = 3)
write.csv(stats, file.path(OUT, "eFigure1_statistics.csv"), row.names = FALSE)
write.csv(rbind(cbind(Cohort = "TCGA-LUAD", Data = "mRNA log2(TPM+1)",
                      rbind(data.frame(ID = nor$sample, Group = "Normal", value = nor$value),
                            data.frame(ID = tum$sample, Group = "Tumor", value = tum$value))),
                cbind(Cohort = "CAS-LUAD", Data = "protein log2 iBAQ",
                      rbind(data.frame(ID = paste0(cas_n$id, "N"), Group = "Normal", value = cas_n$value),
                            data.frame(ID = paste0(cas_t$id, "T"), Group = "Tumor", value = cas_t$value))),
                cbind(Cohort = "CPTAC-LUAD", Data = "protein log2 TMT ratio (Table S3A)",
                      rbind(data.frame(ID = cpt_n$id, Group = "Normal", value = cpt_n$value),
                            data.frame(ID = cpt_t$id, Group = "Tumor", value = cpt_t$value)))),
          file.path(OUT, "eFigure1_values.csv"), row.names = FALSE)

# ----------------------------------------------------------------------------- plots
th <- theme_classic(base_size = 6, base_family = FONT) +
  theme(plot.title = element_text(face = "bold", size = 7, hjust = 0, margin = margin(b = 1)),
        plot.subtitle = element_text(size = 5.5, colour = "#444444", margin = margin(b = 3)),
        axis.text = element_text(size = 5.5, colour = "#222222"), axis.title = element_text(size = 6),
        axis.line = element_line(linewidth = .3), axis.ticks = element_line(linewidth = .3),
        legend.position = "none", plot.margin = margin(4, 6, 2, 4))
ylab_m <- expression(italic("EPB41L5")~"mRNA, log"[2]*"(TPM + 1)")   # gene as a string: no letter spacing on Windows
ylab_p <- expression(italic("EPB41L5")~"protein, log"[2]*" iBAQ")
ylab_c <- expression(italic("EPB41L5")~"protein, log"[2]*" TMT ratio")

unpaired_plot <- function(d, p, title, sub, ylab) {
  d$Group <- factor(d$Group, levels = c("Normal", "Tumor"))
  n <- table(d$Group)
  lab <- lapply(names(n), function(g) bquote(.(g) ~ "(" * italic(n) == .(as.integer(n[[g]])) * ")"))   # italic n
  top <- max(d$value) + 0.08 * diff(range(d$value))
  set.seed(1)
  ggplot(d, aes(Group, value, fill = Group, colour = Group)) +
    geom_jitter(width = .18, size = .45, alpha = .45, stroke = 0) +
    geom_boxplot(width = .46, outlier.shape = NA, alpha = .25, linewidth = .35, colour = "#222222") +
    annotate("segment", x = 1, xend = 2, y = top, yend = top, linewidth = .3) +
    annotate("text", x = 1.5, y = top, label = fmtp(p), parse = TRUE, vjust = -.4, size = 5.5 / 2.845, family = FONT) +
    scale_fill_manual(values = COL) + scale_colour_manual(values = COL) +
    scale_x_discrete(labels = lab) +
    scale_y_continuous(expand = expansion(mult = c(.04, .12))) +
    labs(title = title, subtitle = sub, x = NULL, y = ylab) + th
}
paired_plot <- function(d, p, title, sub, ylab) {
  long <- rbind(data.frame(id = d[[1]], Group = "Normal", value = d$value_N),
                data.frame(id = d[[1]], Group = "Tumor", value = d$value_T))
  long$Group <- factor(long$Group, levels = c("Normal", "Tumor"))
  dirn <- setNames(ifelse(d$value_T < d$value_N, "down", "up"), d[[1]]); long$dir <- dirn[long$id]
  top <- max(long$value) + 0.08 * diff(range(long$value))
  ggplot(long, aes(Group, value)) +
    geom_line(aes(group = id, colour = dir), linewidth = .25, alpha = .6) +
    geom_point(aes(fill = Group), shape = 21, size = .9, stroke = .353, colour = "white") +  # AACR: 0.353 * 1.41732 = 0.5 pt, the minimum line thickness (was .15 = 0.21 pt)
    annotate("segment", x = 1, xend = 2, y = top, yend = top, linewidth = .3) +
    annotate("text", x = 1.5, y = top, label = fmtp(p), parse = TRUE, vjust = -.4, size = 5.5 / 2.845, family = FONT) +
    scale_fill_manual(values = COL) +
    scale_colour_manual(values = c(down = "#7F9DB9", up = "#D9A08F")) +
    scale_y_continuous(expand = expansion(mult = c(.04, .12))) +
    labs(title = title, subtitle = sprintf("%d pairs; %d lower in tumor", nrow(d), sum(d$value_T < d$value_N)),
         x = NULL, y = ylab) + th
}
# Row 1, all tumours vs all normals; row 2, the matched pairs. Columns: TCGA, CAS, CPTAC.
ps <- list(
  unpaired_plot(tcga_unp, stats$P[1], "TCGA-LUAD mRNA",      "All normal vs tumors", ylab_m),
  unpaired_plot(cas_unp,  stats$P[2], "CAS-LUAD protein",    "All NAT vs tumors",    ylab_p),
  unpaired_plot(cpt_unp,  stats$P[3], "CPTAC-LUAD protein",  "All NAT vs tumors",    ylab_c),
  paired_plot(pair_t,     stats$P[4], "TCGA-LUAD mRNA, matched",     "", ylab_m),
  paired_plot(pair_c,     stats$P[5], "CAS-LUAD protein, matched",   "", ylab_p),
  paired_plot(pair_p,     stats$P[6], "CPTAC-LUAD protein, matched", "", ylab_c))

draw <- function() {
  grid.newpage()
  pushViewport(viewport(layout = grid.layout(2, 3, widths = unit(rep(1, 3), "null"),
                                             heights = unit(rep(1, 2), "null"))))
  for (i in seq_along(ps)) {
    r <- (i - 1L) %/% 3L + 1L; cc <- (i - 1L) %% 3L + 1L
    print(ps[[i]], vp = viewport(layout.pos.row = r, layout.pos.col = cc,
                                 y = .47, height = .94, just = "center"))
    pushViewport(viewport(layout.pos.row = r, layout.pos.col = cc))
    grid.text(LETTERS[i], x = unit(1.5, "mm"), y = unit(1, "npc") - unit(1.2, "mm"),
              just = c("left", "top"),
              gp = gpar(fontfamily = FONT, fontface = "bold", fontsize = 9))
    popViewport()
  }
  popViewport()
}
W <- 183; H <- 132
cairo_pdf(file.path(OUT, "eFigure1_EPB41L5_tumor_vs_normal.pdf"), width = W / 25.4, height = H / 25.4, family = FONT); draw(); invisible(dev.off())
png(file.path(OUT, "eFigure1_EPB41L5_tumor_vs_normal.png"), width = W, height = H, units = "mm", res = 600, type = "cairo"); draw(); invisible(dev.off())
cat("\nSaved to: ", normalizePath(OUT), "\n", sep = "")
