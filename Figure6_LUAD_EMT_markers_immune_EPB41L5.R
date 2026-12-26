# Figure 6: EPB41L5, epithelial/mesenchymal markers and the immune microenvironment in four LUAD cohorts.
#
# RStudio: Source, then choose the inputs in the order printed in the console.
# CLI: Rscript Figure6_LUAD_EMT_markers_immune_EPB41L5.R \
#        TCGA_MASTER CPTAC_MASTER CAS_MASTER ONCOSG_MASTER \
#        TCGA_TPM_CSV CPTAC_ZIP CAS_TAR ONCOSG_TAR LUAD_immune_cell_signatures.csv OUTPUT
#
# Packages: install.packages(c("data.table", "msigdbr", "tidyestimate"))
#   (msigdbr is used only to map CPTAC Entrez IDs to gene symbols.)
#
# Expression inputs are the same files as Figure 5 (nothing to pre-process):
#   TCGA log2(TPM + 1); CPTAC log2(TPM + 1); CAS log2(FPKM + 1); OncoSG RSEM z-scores.
#   Unlike Figure 5, no detection filter is applied here: marker genes and immune signature genes
#   are used whenever present (genes absent from a cohort's released matrix are reported as NA).
#
# Methods (identical in every cohort)
#   Markers: Spearman rho of EPB41L5 with 7 epithelial (EPCAM, CDH1, CLDN3, CLDN4, CLDN7, OCLN, GRHL2)
#     and 7 mesenchymal (VIM, FN1, ZEB1, ZEB2, SNAI1, SNAI2, TWIST1) genes. Purity-adjusted partial
#     Spearman rho: ranks of both genes residualised on the rank of the ESTIMATE score (tidyestimate;
#     higher score = lower tumour purity); t test with n - 3 df. BH across the 14 markers per cohort.
#   Epithelial and mesenchymal scores: mean within-cohort z-score of the available marker genes.
#   Immune cells: MCP-counter (Becht et al., Genome Biol 2016; mean log expression of the published
#     marker genes) and ssGSEA (Barbie et al., Nature 2009; alpha = 0.25, scores scaled by their range
#     as in GSVA) of the Bindea et al. (Immunity 2013) immune cell signatures. Spearman rho with
#     EPB41L5, BH across cell types per cohort and method; consensus = FDR < 0.05, same sign, >= 3 cohorts.
#     High vs Low EPB41L5: two-sided Wilcoxon rank-sum test.
library(grid)
# AACR: minimum line thickness 0.5 pt. R grid lwd 1 = 1/96 in = 0.75 pt,
# so 0.5 pt = 0.667. Clamped inside the drawing helpers: no coordinate changes.
LWMIN <- 0.67

cohorts <- c("TCGA-LUAD", "CPTAC-LUAD", "CAS-LUAD", "OncoSG-LUAD")
group_colors <- c(Low = "#356D9A", High = "#BC492B")
target <- "EPB41L5"
fdr_cut <- 0.05
consensus_min <- 3L
epithelial <- c("EPCAM", "CDH1", "CLDN3", "CLDN4", "CLDN7", "OCLN", "GRHL2")
mesenchymal <- c("VIM", "FN1", "ZEB1", "ZEB2", "SNAI1", "SNAI2", "TWIST1")

need <- c("data.table", "msigdbr", "tidyestimate")
miss <- need[!vapply(need, requireNamespace, logical(1), quietly = TRUE)]
if (length(miss)) stop("Install missing packages: ", paste(miss, collapse = ", "))

# ---- Expression loaders (same as Figure 5) ----
entrez_map <- function() {
  all <- as.data.frame(msigdbr::msigdbr(species = "Homo sapiens"))
  if (!"ncbi_gene" %in% names(all)) all$ncbi_gene <- all$entrez_gene
  sym <- unique(all[, c("ncbi_gene", "gene_symbol")])
  sym[!duplicated(sym$ncbi_gene), ]
}
collapse_symbols <- function(mat, symbols) {
  ok <- !is.na(symbols) & nzchar(symbols)
  mat <- mat[ok, , drop = FALSE]; symbols <- symbols[ok]
  ord <- order(-rowMeans(mat, na.rm = TRUE))
  keep <- !duplicated(symbols[ord])
  mat <- mat[ord, , drop = FALSE][keep, , drop = FALSE]
  rownames(mat) <- symbols[ord][keep]
  mat
}
read_matrix <- function(path, id_cols) {
  d <- data.table::fread(path, data.table = FALSE, check.names = FALSE, showProgress = FALSE)
  m <- as.matrix(d[, -seq_len(length(id_cols)), drop = FALSE])
  storage.mode(m) <- "numeric"
  list(ids = d[, id_cols, drop = FALSE], m = m)
}
extract_member <- function(archive, member, folder, zip) {
  if (zip) unzip(archive, files = member, exdir = folder) else untar(archive, files = member, exdir = folder)
  p <- file.path(folder, member)
  if (!file.exists(p)) stop("Could not extract ", member, " from ", archive)
  p
}
read_master <- function(path, cohort) {
  m <- read.csv(path, check.names = FALSE, colClasses = "character")
  if (!all(c("Cohort", "RNA_Sample_ID", "EPB41L5_group") %in% names(m)) || !all(m$Cohort %in% cohort))
    stop(cohort, ": invalid master.")
  data.frame(sample = m$RNA_Sample_ID, group = factor(m$EPB41L5_group, levels = c("Low", "High")),
             stringsAsFactors = FALSE)
}
load_cohort <- function(cohort, master, expr) {
  hit <- match(master$sample, colnames(expr))
  if (anyNA(hit)) message(sprintf("  %s: %d master samples absent from expression matrix (dropped)",
                                  cohort, sum(is.na(hit))))
  master <- master[!is.na(hit), ]
  x <- expr[, hit[!is.na(hit)], drop = FALSE]
  if (!target %in% rownames(x)) stop(cohort, ": EPB41L5 missing from expression matrix.")
  x <- x[rowSums(!is.na(x)) == ncol(x) & apply(x, 1, stats::sd) > 0, , drop = FALSE]
  message(sprintf("  %-11s %d tumours (Low %d, High %d), %d genes", cohort, ncol(x),
                  sum(master$group == "Low"), sum(master$group == "High"), nrow(x)))
  list(cohort = cohort, master = master, x = x)
}

# ---- Statistics ----
spearman <- function(a, b) {
  r <- suppressWarnings(stats::cor(a, b, method = "spearman"))
  n <- length(a); t <- r * sqrt((n - 2) / max(1e-12, 1 - r^2))
  c(rho = r, p = 2 * stats::pt(-abs(t), n - 2))
}
partial_spearman <- function(a, b, z) {          # rank-based partial correlation given covariate z
  rz <- rank(z)
  ra <- stats::resid(stats::lm(rank(a) ~ rz)); rb <- stats::resid(stats::lm(rank(b) ~ rz))
  r <- stats::cor(ra, rb)
  n <- length(a); t <- r * sqrt((n - 3) / max(1e-12, 1 - r^2))
  c(rho = r, p = 2 * stats::pt(-abs(t), n - 3))
}
zrow <- function(v) (v - mean(v)) / stats::sd(v)
mean_z <- function(x, genes) {
  g <- intersect(genes, rownames(x))
  if (!length(g)) return(rep(NA_real_, ncol(x)))
  colMeans(t(apply(x[g, , drop = FALSE], 1, zrow)))
}
estimate_score <- function(x) {
  df <- data.frame(gene = rownames(x), x, check.names = FALSE)
  f <- suppressMessages(tidyestimate::filter_common_genes(df, id = "hgnc_symbol", tidy = FALSE,
                                                          tell_missing = FALSE, find_alias = FALSE))
  s <- as.data.frame(suppressWarnings(suppressMessages(tidyestimate::estimate_score(f, is_affymetrix = FALSE))))
  s$estimate[match(colnames(x), s$sample)]
}
# ssGSEA (Barbie et al. 2009), as in GSVA: genes ranked within each sample (highest = N), hit weights
# |rank|^alpha; the enrichment score is the sum over the ranked list of P_hit - P_miss, which equals
# sum(w * r_hit) / sum(w) - (N(N+1)/2 - sum(r_hit)) / (N - n_hit). Scores are divided by their range.
ssgsea <- function(x, sets, alpha = 0.25, min_size = 5L) {
  N <- nrow(x)
  all_sets <- names(sets)
  idx <- lapply(sets, function(g) which(rownames(x) %in% g))
  idx <- idx[lengths(idx) >= min_size]
  es <- vapply(seq_len(ncol(x)), function(j) {
    r <- rank(x[, j], ties.method = "average")
    vapply(idx, function(h) {
      w <- r[h]^alpha
      sum(w * r[h]) / sum(w) - (N * (N + 1) / 2 - sum(r[h])) / (N - length(h))
    }, numeric(1))
  }, numeric(length(idx)))
  es <- matrix(es, nrow = length(idx), dimnames = list(names(idx), colnames(x)))
  es <- es / diff(range(es))
  out <- matrix(NA_real_, length(all_sets), ncol(x), dimnames = list(all_sets, colnames(x)))
  out[rownames(es), ] <- es
  out
}

analyse_cohort <- function(cd, sig) {
  x <- cd$x; e <- x[target, ]; grp <- cd$master$group
  message("  ", cd$cohort, ": markers, ESTIMATE, MCP-counter, ssGSEA ...")
  est <- estimate_score(x)
  mk <- do.call(rbind, lapply(c(epithelial, mesenchymal), function(g) {
    present <- g %in% rownames(x)
    r <- if (present) spearman(e, x[g, ]) else c(rho = NA, p = NA)
    pr <- if (present) partial_spearman(e, x[g, ], est) else c(rho = NA, p = NA)
    data.frame(Cohort = cd$cohort, Gene = g, Class = if (g %in% epithelial) "Epithelial" else "Mesenchymal",
               rho = r[["rho"]], p = r[["p"]], partial_rho = pr[["rho"]], partial_p = pr[["p"]])
  }))
  mk$FDR <- stats::p.adjust(mk$p, "BH"); mk$partial_FDR <- stats::p.adjust(mk$partial_p, "BH")
  # immune signatures
  mcp_sets <- split(sig$Gene[sig$Source == "MCP-counter"], sig$Cell_type[sig$Source == "MCP-counter"])
  mcp <- t(vapply(mcp_sets, function(g) {
    g <- intersect(g, rownames(x)); if (length(g)) colMeans(x[g, , drop = FALSE]) else rep(NA_real_, ncol(x))
  }, numeric(ncol(x))))
  mcp_n <- vapply(mcp_sets, function(g) sum(g %in% rownames(x)), integer(1))
  bsets <- split(sig$Gene[sig$Source != "MCP-counter"], sig$Cell_type[sig$Source != "MCP-counter"])
  # ssGSEA ranks genes within each sample, so the gene universe matters: use expressed genes
  # (detected in >= 50% of tumours for log-scale data; all genes for OncoSG z-scores), as in Figure 5
  universe <- if (cd$cohort == "OncoSG-LUAD") rownames(x) else rownames(x)[rowMeans(x > 0) >= 0.5]
  bind <- ssgsea(x[universe, , drop = FALSE], bsets)
  imm <- function(m, method, ngenes) {
    out <- do.call(rbind, lapply(rownames(m), function(k) {
      v <- m[k, ]
      r <- if (all(is.na(v))) c(rho = NA, p = NA) else spearman(e, v)
      w <- if (all(is.na(v))) NA else stats::wilcox.test(v ~ grp, exact = FALSE)$p.value
      data.frame(Cohort = cd$cohort, Method = method, Cell_type = k, n_genes = ngenes[[k]],
                 rho = r[["rho"]], p = r[["p"]], Wilcoxon_p_High_vs_Low = w)
    }))
    out$FDR <- stats::p.adjust(out$p, "BH")
    out
  }
  bn <- vapply(bsets, function(g) sum(g %in% universe), integer(1))
  scores <- data.frame(Cohort = cd$cohort, Sample = colnames(x), group = grp, EPB41L5 = e,
                       ESTIMATE = est, Epithelial_score = mean_z(x, epithelial),
                       Mesenchymal_score = mean_z(x, mesenchymal),
                       setNames(as.data.frame(t(mcp)), paste0("MCP_", rownames(mcp))),
                       setNames(as.data.frame(t(bind)), paste0("ssGSEA_", rownames(bind))), check.names = FALSE)
  list(cohort = cd$cohort, markers = mk, immune = rbind(imm(mcp, "MCP-counter", mcp_n),
                                                        imm(bind, "ssGSEA (Bindea 2013)", bn)),
       scores = scores)
}

wide <- function(d, key, value) {
  m <- tapply(d[[value]], list(d[[key]], d$Cohort), identity)
  m[, cohorts, drop = FALSE]
}
consensus <- function(rho, fdr) {
  up <- rowSums(fdr < fdr_cut & rho > 0, na.rm = TRUE); dn <- rowSums(fdr < fdr_cut & rho < 0, na.rm = TRUE)
  ifelse(up >= consensus_min, "Positive", ifelse(dn >= consensus_min, "Negative", ""))
}


# Lineage of each cell type (rows of panels c and d are grouped by lineage)
lineage_of <- function(x) {
  myeloid <- c("Monocytic lineage", "Myeloid dendritic cells", "Neutrophils", "Macrophages", "DC", "aDC", "iDC",
               "Mast_cells", "Eosinophils")
  stromal <- c("Fibroblasts", "Endothelial cells")
  ifelse(x %in% stromal, "Stromal", ifelse(x %in% myeloid, "Myeloid", "Lymphoid"))
}

# High vs Low comparison for every consensus cell type (panel e): difference in mean within-cohort
# z-score (High - Low) and two-sided Wilcoxon P
high_low_table <- function(S, I) {
  rows <- list()
  for (m in c("MCP-counter", "ssGSEA (Bindea 2013)")) {
    d <- I[I$Method == m, ]
    rho <- wide(d, "Cell_type", "rho"); fdr <- wide(d, "Cell_type", "FDR")
    cons <- consensus(rho, fdr)
    keep <- names(cons)[nzchar(cons)]
    keep <- keep[order(match(lineage_of(keep), c("Lymphoid", "Myeloid", "Stromal")),
                       rowMeans(rho[keep, , drop = FALSE], na.rm = TRUE))]
    pre <- if (m == "MCP-counter") "MCP_" else "ssGSEA_"
    for (ct in keep) for (k in cohorts) {
      s <- S[S$Cohort == k, ]; v <- s[[paste0(pre, ct)]]
      if (is.null(v) || all(is.na(v))) { diff <- NA; p <- NA } else {
        z <- (v - mean(v)) / stats::sd(v)
        diff <- mean(z[s$group == "High"]) - mean(z[s$group == "Low"])
        p <- stats::wilcox.test(z ~ s$group, exact = FALSE)$p.value
      }
      rows[[length(rows) + 1]] <- data.frame(Method = m, Cell_type = ct, Cohort = k, diff = diff, p = p,
                                             order = length(unique(sapply(rows, `[[`, "Cell_type"))))
    }
  }
  out <- do.call(rbind, rows)
  out$order <- match(paste(out$Method, out$Cell_type), unique(paste(out$Method, out$Cell_type)))
  out
}

# ---- Figure 6 drawing (183 x 190 mm, Nature Portfolio; all text >= 5 pt) ----
fig_width <- 183
fig_height <- 190
cell_names <- c(B_cells = "B cells", CD8_T_cells = "CD8+ T cells", Cytotoxic_cells = "Cytotoxic cells",
                DC = "DCs", Eosinophils = "Eosinophils", Macrophages = "Macrophages", Mast_cells = "Mast cells",
                NK_CD56dim_cells = "NK CD56dim cells", NK_CD56bright_cells = "NK CD56bright cells",
                NK_cells = "NK cells", Neutrophils = "Neutrophils",
                TFH = "TFH cells", T_cells = "T cells", T_helper_cells = "T helper cells", Tcm = "TCM cells",
                Tem = "TEM cells", Tgd = "Tγδ cells", Th17_cells = "TH17 cells", Th1_cells = "TH1 cells",
                Th2_cells = "TH2 cells", Treg = "Treg cells", aDC = "aDCs", iDC = "iDCs", pDC = "pDCs",
                `CD8 T cells` = "CD8+ T cells", `Myeloid dendritic cells` = "Myeloid DCs")
pretty_cell <- function(x) ifelse(x %in% names(cell_names), cell_names[x], x)

draw_figure <- function(res) {
  grid.newpage()
  ink <- "#202124"; soft <- "#5F6368"; grid_col <- "#ECEEF1"; na_col <- "#C9CDD2"
  short <- sub("-LUAD", "", cohorts)
  label <- function(s, x, y, size = 5.5, just = "centre", face = "plain", rot = 0, col = ink) {
    grid.text(s, unit(x, "mm"), unit(y, "mm"), just = just, rot = rot,
              gp = gpar(fontsize = max(size, 5), fontfamily = "sans", fontface = face, col = col))
  }
  rect <- function(x, y, w, h, fill, border = NA, lwd = .5) {
    grid.rect(unit(x, "mm"), unit(y, "mm"), unit(w, "mm"), unit(h, "mm"),
              just = c("left", "bottom"), gp = gpar(fill = fill, col = border, lwd = max(lwd, LWMIN)))
  }
  line <- function(x, y, col = ink, lwd = .7) {
    grid.lines(unit(x, "mm"), unit(y, "mm"), gp = gpar(col = col, lwd = max(lwd, LWMIN), lineend = "butt"))
  }
  dot <- function(x, y, r, fill, col = NA) grid.circle(unit(x, "mm"), unit(y, "mm"), unit(r, "mm"),
                                                       gp = gpar(fill = fill, col = col, lwd = max(.3, LWMIN)))
  it_gene <- function(before, gene = target, after = "") bquote(.(before) * italic(.(gene)) * .(after))
  title_gene <- function(before, gene = target, after = "")
    bquote(bold(.(before)) * bolditalic(.(gene)) * bold(.(after)))
  div <- grDevices::colorRampPalette(c(group_colors[["Low"]], "#F7F7F7", group_colors[["High"]]))(101)
  dcol <- function(v, lim) div[1 + round(50 * (pmax(-lim, pmin(lim, v)) / lim + 1))]
  colorbar <- function(x, y, w, lim, title) {
    for (k in seq_along(div)) rect(x + (k - 1) * w / length(div), y, w / length(div) + .02, 1.5, div[k])
    label(sprintf("−%s", format(lim)), x, y - 1.8, 5)
    label("0", x + w / 2, y - 1.8, 5)
    label(sprintf("+%s", format(lim)), x + w, y - 1.8, 5)
    label(title, x + w / 2, y + 3.2, 5.5)
  }
  # heatmap block: vals/fdr are rows x 4 cohorts
  block <- function(x0, ytop, vals, fdr, lim, cw = 7.6, rh = 2.55, header = TRUE, italic_cols = FALSE) {
    if (header) for (j in seq_along(short)) label(short[j], x0 + (j - .5) * cw, ytop + 1.6, 5.5, face = "bold")
    for (i in seq_len(nrow(vals))) {
      y <- ytop - i * rh
      for (j in seq_along(short)) {
        v <- vals[i, j]
        rect(x0 + (j - 1) * cw, y + .12, cw - .25, rh - .24, if (is.na(v)) na_col else dcol(v, lim))
        if (!is.na(fdr[i, j]) && fdr[i, j] < fdr_cut) dot(x0 + (j - .5) * cw, y + rh / 2, .42, ink)
      }
    }
    ytop - nrow(vals) * rh
  }
  M <- do.call(rbind, lapply(res, `[[`, "markers"))
  I <- do.call(rbind, lapply(res, `[[`, "immune"))
  S <- do.call(rbind, lapply(res, `[[`, "scores"))

  # ===== a: marker correlations =====
  top <- fig_height - 6
  label("a", 3, top, 8, "left", "bold")
  label(title_gene("Epithelial and mesenchymal markers vs "), 8, top, 7, "left")
  genes <- c(epithelial, mesenchymal)
  R1 <- wide(M, "Gene", "rho")[genes, ]; F1 <- wide(M, "Gene", "FDR")[genes, ]
  R2 <- wide(M, "Gene", "partial_rho")[genes, ]; F2 <- wide(M, "Gene", "partial_FDR")[genes, ]
  ax <- 22; cw <- 7.6; gap <- 4; ytop <- top - 12; rh <- 2.55; lim <- 0.6
  label("Spearman ρ", ax + 2 * cw, ytop + 4.8, 5.5, col = soft)
  label("Purity-adjusted ρ", ax + 4 * cw + gap + 2 * cw, ytop + 4.8, 5.5, col = soft)
  line(c(ax + .5, ax + 4 * cw - .5), rep(ytop + 3.4, 2), soft, .4)
  line(c(ax + 4 * cw + gap + .5, ax + 8 * cw + gap - .5), rep(ytop + 3.4, 2), soft, .4)
  a_end <- block(ax, ytop, R1, F1, lim)
  block(ax + 4 * cw + gap, ytop, R2, F2, lim)
  for (i in seq_along(genes)) {
    y <- ytop - i * rh + rh / 2
    label(genes[i], ax - 1, y, 5.5, "right", face = "italic")
  }
  for (k in 1:2) {                                      # class brackets
    y1 <- ytop - (k - 1) * 7 * rh - .3; y0 <- ytop - k * 7 * rh + .3
    rect(6.2, y0, 1.1, y1 - y0, c("#2E7D5B", "#8E5A2B")[k])
    label(c("Epithelial", "Mesenchymal")[k], 3.8, (y0 + y1) / 2, 5.5, rot = 90, face = "bold",
          col = c("#2E7D5B", "#8E5A2B")[k])
  }
  colorbar(ax + 2, a_end - 5, 24, lim, "ρ")
  dot(ax + 34, a_end - 4.2, .42, ink); label("FDR < 0.05", ax + 35.2, a_end - 4.2, 5, "left")
  label("Grey, gene absent from that cohort's expression data. Purity adjustment: partial ρ given",
        3, a_end - 9.6, 5, "left", col = soft)
  label("the ESTIMATE score (stromal + immune content).", 3, a_end - 12, 5, "left", col = soft)

  # ===== b: epithelial / mesenchymal scores (scatter) =====
  bx0 <- 100
  label("b", bx0 - 3, top, 8, "left", "bold")
  label("Marker scores", bx0 + 2, top, 7, "left", "bold")
  pw <- 17.5; pg <- 2.6; ph <- 17.5
  ycols <- c(Epithelial_score = "#2E7D5B", Mesenchymal_score = "#8E5A2B")
  ylabs <- c("Epithelial score", "Mesenchymal score")
  for (r in 1:2) {
    py <- top - 10 - r * (ph + 8) + 8
    label(ylabs[r], bx0 - 4.6, py + ph / 2, 5.5, rot = 90, col = ycols[r])
    for (k in seq_along(cohorts)) {
      s <- S[S$Cohort == cohorts[k], ]
      px <- bx0 + (k - 1) * (pw + pg)
      xv <- s$EPB41L5; yv <- s[[names(ycols)[r]]]
      if (r == 1) label(short[k], px + pw / 2, py + ph + 2.2, 5.5, face = "bold")
      rect(px, py, pw, ph, "white", "#BDC1C6", .3)
      if (all(is.na(yv))) { label("NA", px + pw / 2, py + ph / 2, 5, col = soft); next }
      xr <- range(xv); yr <- range(yv, na.rm = TRUE)
      sx <- function(v) px + .8 + (pw - 1.6) * (v - xr[1]) / diff(xr)
      sy <- function(v) py + .8 + (ph - 1.6) * (v - yr[1]) / diff(yr)
      grid.points(unit(sx(xv), "mm"), unit(sy(yv), "mm"), pch = 16, size = unit(.45, "mm"),
                  gp = gpar(col = grDevices::adjustcolor(ycols[r], .45)))
      f <- stats::lm(yv ~ xv); xs <- range(xv)
      line(sx(xs), sy(stats::predict(f, data.frame(xv = xs))), ink, .7)
      ct <- spearman(xv, yv)
      pp <- ct[["p"]]
      ptxt <- if (pp < .001) "< 0.001" else paste("=", signif(pp, 2))
      label(bquote(rho == .(sprintf("%.2f", ct[["rho"]])) * ",  " * italic(P) ~ .(ptxt)),
            px + pw / 2, py - 2, 5)
    }
  }
  b_end <- top - 10 - 2 * (ph + 8) + 8
  label(it_gene("", after = " expression"), bx0 + 2 * (pw + pg) - pg / 2, b_end - 5, 5.5)
  label("Scores: mean z-score of the markers in a (genes present in each cohort).",
        bx0 - 6, b_end - 8.4, 5, "left", col = soft)

  # ===== c, d: cell types grouped by lineage =====
  lin_col <- c(Lymphoid = "#5B4A9B", Myeloid = "#C07A2A", Stromal = "#5E7F5A")
  grouped <- function(R, F) {                         # order rows by lineage, then by mean rho
    lin <- lineage_of(rownames(R))
    o <- order(match(lin, names(lin_col)), rowMeans(R, na.rm = TRUE))
    list(R = R[o, , drop = FALSE], F = F[o, , drop = FALSE], lin = lin[o])
  }
  draw_grouped <- function(G, xb, ytop, brx) {
    gap <- 2.6; y <- ytop; lab_x <- xb - 1
    for (j in seq_along(short)) label(short[j], xb + (j - .5) * cw, ytop + 1.6, 5.5, face = "bold")
    cons <- consensus(G$R, G$F)
    for (L in unique(G$lin)) {
      ii <- which(G$lin == L)
      y_end <- block(xb, y, G$R[ii, , drop = FALSE], G$F[ii, , drop = FALSE], 0.6, header = FALSE)
      for (q in seq_along(ii)) {
        yy <- y - q * rh + rh / 2
        label(pretty_cell(rownames(G$R)[ii[q]]), lab_x, yy, 5.5, "right")
        cq <- cons[ii[q]]
        if (nzchar(cq)) label(if (cq == "Negative") "↓" else "↑", xb + 4 * cw + 1.6, yy, 6, face = "bold",
                              col = if (cq == "Negative") group_colors[["Low"]] else group_colors[["High"]])
      }
      rect(brx, y_end + .3, 1.1, y - y_end - .6, lin_col[[L]])
      label(L, brx - 2.4, (y + y_end) / 2, 5.5, rot = 90, face = "bold", col = lin_col[[L]])
      y <- y_end - gap
    }
    y + gap
  }
  top_c <- min(a_end - 18, b_end - 14) - 2
  label("c", 3, top_c, 8, "left", "bold")
  label("Immune and stromal cells (MCP-counter)", 8, top_c, 7, "left", "bold")
  mc <- I[I$Method == "MCP-counter", ]
  Gm <- grouped(wide(mc, "Cell_type", "rho"), wide(mc, "Cell_type", "FDR"))
  c_end <- draw_grouped(Gm, 32, top_c - 9, 7.2)

  dx <- 96
  label("d", dx - 3, top_c, 8, "left", "bold")
  label("Immune cell types (ssGSEA, Bindea 2013)", dx + 2, top_c, 7, "left", "bold")
  bd <- I[I$Method != "MCP-counter", ]
  Gb <- grouped(wide(bd, "Cell_type", "rho"), wide(bd, "Cell_type", "FDR"))
  d_end <- draw_grouped(Gb, dx + 26, top_c - 9, dx + 3.2)
  leg_y <- c_end - 7
  colorbar(10, leg_y - 1, 24, 0.6, it_gene("Spearman ρ with "))
  dot(40, leg_y - .3, .42, ink); label("FDR < 0.05", 41.2, leg_y - .3, 5, "left")
  label("↓", 10.5, leg_y - 6, 6, face = "bold", col = group_colors[["Low"]])
  label("↑", 12.5, leg_y - 6, 6, face = "bold", col = group_colors[["High"]])
  label("consensus (FDR < 0.05, same direction in ≥ 3 cohorts)", 14, leg_y - 6, 5, "left", col = soft)
  label("Rows grouped by lineage, then ordered by mean ρ; grey, not available in that cohort.",
        10, leg_y - 8.6, 5, "left", col = soft)

  # ===== e: High vs Low for every consensus cell type in c and d (bubble plot) =====
  top_e <- min(leg_y - 8.6, d_end) - 8
  label("e", 3, top_e, 8, "left", "bold")
  label(title_gene("Consensus cell types: High vs Low "), 8, top_e, 7, "left")
  hl <- high_low_table(S, I)
  types <- unique(hl[, c("Method", "Cell_type", "order")]); types <- types[order(types$order), ]
  nt <- nrow(types)
  ex0 <- 22; ecw <- min(19, (178 - ex0) / max(nt, 1)); erh <- 4.6; eytop <- top_e - 13
  elim <- 0.8; pcap <- 6
  rad <- function(p) .45 + 1.35 * min(-log10(p), pcap) / pcap
  # method brackets
  for (m in unique(types$Method)) {
    jj <- which(types$Method == m)
    x1 <- ex0 + (min(jj) - 1) * ecw + .8; x2 <- ex0 + max(jj) * ecw - .8
    line(c(x1, x2), rep(eytop + 6.2, 2), soft, .4)
    label(m, (x1 + x2) / 2, eytop + 7.6, 5.5, col = soft)
  }
  for (j in seq_len(nt)) {
    xx <- ex0 + (j - .5) * ecw
    lab <- pretty_cell(types$Cell_type[j])
    if (nchar(lab) > 13 && grepl(" ", lab)) {                 # two-line labels for long names
      sp <- regexpr(" [^ ]*$", lab)
      label(substr(lab, 1, sp - 1), xx, eytop + 3.6, 5.5, face = "bold")
      label(substr(lab, sp + 1, nchar(lab)), xx, eytop + 1.4, 5.5, face = "bold")
    } else label(lab, xx, eytop + 2.4, 5.5, face = "bold")
  }
  for (k in seq_along(cohorts)) {
    yy <- eytop - (k - .5) * erh
    label(short[k], ex0 - 2, yy, 5.5, "right", face = "bold")
    line(c(ex0, ex0 + nt * ecw), rep(yy, 2), grid_col, .4)
    for (j in seq_len(nt)) {
      r <- hl[hl$Cohort == cohorts[k] & hl$Method == types$Method[j] & hl$Cell_type == types$Cell_type[j], ]
      xx <- ex0 + (j - .5) * ecw
      if (!nrow(r) || is.na(r$diff)) { label("NA", xx, yy, 5, col = soft); next }
      dot(xx, yy, rad(r$p), dcol(r$diff, elim), if (r$p < .05) ink else NA)
    }
  }
  e_end <- eytop - length(cohorts) * erh
  colorbar(ex0 + 2, e_end - 6.5, 24, elim, "High − Low (mean z)")
  sx <- ex0 + 40
  label(quote("Wilcoxon " * italic(P)), sx, e_end - 3.3, 5.5, "left")
  for (q in seq_along(pv <- c(.05, .001, 1e-6))) {
    xq <- sx + 1.5 + (q - 1) * 10
    dot(xq, e_end - 7.2, rad(pv[q]), "#BDC1C6", ink)
    label(list("0.05", "0.001", quote("" <= 10^-6))[[q]], xq + 2.4, e_end - 7.2, 5, "left")   # plotmath: no special glyphs
  }
  label(quote("Outlined, " * italic(P) * " < 0.05. Cell types with a consensus arrow in c or d; scores z-scored within cohort."),
        sx + 34, e_end - 3.3, 5, "left", col = soft)
  label(it_gene("Positive values, higher in High-", after = " tumours; negative values, higher in Low."),
        sx + 34, e_end - 6, 5, "left", col = soft)
}

select_inputs <- function() {
  prompts <- c(paste(cohorts, "master CSV"), "TCGA log2(TPM+1) CSV (Ensembl_ID, Gene_Symbol, samples)",
               "CPTAC study ZIP", "CAS study TAR.GZ", "OncoSG study TAR.GZ", "LUAD_immune_cell_signatures.csv")
  paths <- vapply(prompts, function(p) { message("Select ", p); file.choose() }, character(1), USE.NAMES = FALSE)
  out <- if (requireNamespace("rstudioapi", quietly = TRUE) && rstudioapi::isAvailable()) {
    rstudioapi::selectDirectory("Choose Figure 6 output folder")
  } else if (.Platform$OS.type == "windows") {
    utils::choose.dir(caption = "Choose Figure 6 output folder")
  } else readline("Enter Figure 6 output folder path: ")
  if (length(out) != 1L || is.na(out) || !nzchar(out)) stop("No output folder selected.")
  c(paths, out)
}

run <- function(args) {
  if (length(args) != 10L) stop("Provide 4 masters, TCGA TPM, 3 study archives, signature CSV, output.")
  out <- args[10L]
  if (!dir.exists(out) && !dir.create(out, recursive = TRUE)) stop("Cannot create output folder.")
  work <- tempfile("luad_fig6_"); dir.create(work)
  on.exit(unlink(work, recursive = TRUE), add = TRUE)
  masters <- Map(read_master, args[1:4], cohorts)
  sig <- read.csv(args[9L], check.names = FALSE, stringsAsFactors = FALSE)
  if (!all(c("Source", "Cell_type", "Gene") %in% names(sig))) stop("Signature file needs Source, Cell_type, Gene.")
  message("Reading expression matrices ...")
  tc <- read_matrix(args[5L], c("Ensembl_ID", "Gene_Symbol"))
  tcga <- collapse_symbols(tc$m, tc$ids$Gene_Symbol); rm(tc)
  cp <- read_matrix(extract_member(args[6L], "luad_cptac_gdc/data_mrna_seq_tpm.txt", work, TRUE), "Entrez_Gene_Id")
  em <- entrez_map()
  cptac <- collapse_symbols(log2(cp$m + 1), em$gene_symbol[match(as.character(cp$ids$Entrez_Gene_Id),
                                                                 as.character(em$ncbi_gene))]); rm(cp)
  ca <- read_matrix(extract_member(args[7L], "luad_cas_2020/data_mrna_seq_fpkm.txt", work, FALSE), "Hugo_Symbol")
  cas <- collapse_symbols(log2(ca$m + 1), ca$ids$Hugo_Symbol); rm(ca)
  on <- read_matrix(extract_member(args[8L], "luad_oncosg_2020/data_mrna_seq_v2_rsem_zscores_ref_all_samples.txt",
                                   work, FALSE), c("Hugo_Symbol", "Entrez_Gene_Id"))
  onco <- collapse_symbols(on$m, on$ids$Hugo_Symbol); rm(on)
  cds <- Map(load_cohort, cohorts, masters, list(tcga, cptac, cas, onco))
  rm(tcga, cptac, cas, onco)
  res <- lapply(cds, analyse_cohort, sig = sig)
  M <- do.call(rbind, lapply(res, `[[`, "markers"))
  I <- do.call(rbind, lapply(res, `[[`, "immune"))
  S <- do.call(rbind, lapply(res, `[[`, "scores"))
  absent <- unique(M$Gene[is.na(M$rho)])
  if (length(absent)) message("Markers absent from at least one cohort: ", paste(absent, collapse = ", "))
  w <- function(x, f) write.csv(x, file.path(out, f), row.names = FALSE)
  w(M, "Figure6_marker_correlations.csv")
  w(I, "Figure6_immune_cell_correlations.csv")
  w(S, "Figure6_sample_scores.csv")
  hl <- high_low_table(S, I); hl$order <- NULL
  names(hl)[names(hl) == "diff"] <- "High_minus_Low_mean_z"; names(hl)[names(hl) == "p"] <- "Wilcoxon_p"
  w(hl, "Figure6_consensus_cells_High_vs_Low.csv")
  stem <- file.path(out, "Figure6_LUAD_EMT_markers_immune_EPB41L5")
  devs <- list(
    function() if (capabilities("cairo")) cairo_pdf(paste0(stem, ".pdf"), fig_width / 25.4, fig_height / 25.4)
               else pdf(paste0(stem, ".pdf"), fig_width / 25.4, fig_height / 25.4, useDingbats = FALSE),
    function() png(paste0(stem, ".png"), width = fig_width, height = fig_height, units = "mm", res = 600, bg = "white"))
  for (open_device in devs) { open_device(); tryCatch(draw_figure(res), finally = dev.off()) }
  message("Saved in: ", normalizePath(out))
  invisible(res)
}

if (!exists("FIG6_NO_RUN")) {
  args <- commandArgs(trailingOnly = TRUE)
  run(if (interactive() && !length(args)) select_inputs() else args)
}
