# Figure 5: transcriptome programmes associated with EPB41L5 in four LUAD cohorts.
#
# RStudio: Source, then choose the inputs in the order printed in the console.
# CLI: Rscript Figure5_LUAD_Transcriptome_EPB41L5.R \
#        TCGA_MASTER CPTAC_MASTER CAS_MASTER ONCOSG_MASTER \
#        TCGA_TPM_CSV CPTAC_ZIP CAS_TAR ONCOSG_TAR \
#        LUAD_Wilkerson2012_centroids.csv DoRothEA_hs_ABC_regulons.csv OUTPUT
#
# Packages: install.packages(c("data.table", "msigdbr", "tidyestimate"))
#           BiocManager::install("fgsea")
#   (msigdbr >= 10 downloads its gene-set data once on first use; internet access is needed then.)
#
# Expression inputs (as distributed; nothing to pre-process)
#   TCGA   : GDC STAR log2(TPM + 1) matrix, columns Ensembl_ID, Gene_Symbol, sample barcodes
#   CPTAC  : luad_cptac_gdc/data_mrna_seq_tpm.txt (Entrez IDs -> symbols via msigdbr), log2(TPM + 1)
#   CAS    : luad_cas_2020/data_mrna_seq_fpkm.txt, log2(FPKM + 1)
#   OncoSG : luad_oncosg_2020/data_mrna_seq_v2_rsem_zscores_ref_all_samples.txt (only z-scores released)
#
# Methods (identical in every cohort)
#   Genes: detected (> 0) in >= 50% of tumours (z-score data: <= 20% missing); duplicated symbols
#     collapsed to the most highly expressed row.
#   Ranking: Spearman rho of every gene with EPB41L5, centred on the cohort median rho (removes
#     global shifts such as tumour purity that otherwise unbalance the ranked list).
#   GSEA: fgseaMultilevel (eps = 0, nPermSimple = 10,000, set size 15-500) on MSigDB Hallmark and
#     Reactome; BH within cohort and collection.
#   TF activity: DoRothEA A-C signed regulons (>= 10 targets detected); univariate linear model of the
#     ranking statistic on regulon weights (decoupleR "ulm"); t value = activity; BH within cohort.
#   Consensus: FDR < 0.05 with the same sign in >= 3 of 4 cohorts. Candidate regulator: consensus TF
#     whose own mRNA correlates with EPB41L5 in the same direction (P < 0.05) in >= 3 cohorts.
#   Scores: EMT = mean within-cohort gene z-score of HALLMARK_EPITHELIAL_MESENCHYMAL_TRANSITION;
#     stromal, immune and ESTIMATE scores from tidyestimate (higher ESTIMATE = lower tumour purity).
#     High vs Low by Wilcoxon rank-sum.
#   Subtypes: nearest Wilkerson 2012 centroid (Pearson, genes median-centred within cohort):
#     bronchioid = TRU, magnoid = PP, squamoid = PI; Fisher's exact test by EPB41L5 group.
library(grid)
# AACR: minimum line thickness 0.5 pt. R grid lwd 1 = 1/96 in = 0.75 pt,
# so 0.5 pt = 0.667. Clamped inside the drawing helpers: no coordinate changes.
LWMIN <- 0.67

cohorts <- c("TCGA-LUAD", "CPTAC-LUAD", "CAS-LUAD", "OncoSG-LUAD")
group_colors <- c(Low = "#356D9A", High = "#BC492B")
target <- "EPB41L5"
fdr_cut <- 0.05
consensus_min <- 3L       # significant, same direction, in >= 3 of 4 cohorts
gsea_seed <- 2026L

need <- c("data.table", "fgsea", "msigdbr", "tidyestimate")
miss <- need[!vapply(need, requireNamespace, logical(1), quietly = TRUE)]
if (length(miss)) stop("Install missing packages: ", paste(miss, collapse = ", "),
                       "\n  install.packages(c('data.table','msigdbr','tidyestimate'));",
                       " BiocManager::install('fgsea')")

# ---- Gene sets (works with msigdbr 7.x and >= 10.x) ----
msig <- function(collection, sub = NULL) {
  f <- names(formals(msigdbr::msigdbr))
  x <- if ("collection" %in% f) msigdbr::msigdbr(species = "Homo sapiens", collection = collection,
                                                 subcollection = sub)
       else msigdbr::msigdbr(species = "Homo sapiens", category = collection, subcategory = sub)
  x <- as.data.frame(x)
  if (!"ncbi_gene" %in% names(x) && "entrez_gene" %in% names(x)) x$ncbi_gene <- x$entrez_gene
  x
}
load_gene_sets <- function() {
  h <- msig("H")
  r <- msig("C2", "CP:REACTOME")
  to_list <- function(x) lapply(split(x$gene_symbol, x$gs_name), unique)
  all <- as.data.frame(msigdbr::msigdbr(species = "Homo sapiens"))   # all collections: ID map
  if (!"ncbi_gene" %in% names(all)) all$ncbi_gene <- all$entrez_gene
  sym <- unique(all[, c("ncbi_gene", "gene_symbol")])
  sym <- sym[!duplicated(sym$ncbi_gene), ]
  desc <- unique(rbind(h[, c("gs_name", "gs_description")], r[, c("gs_name", "gs_description")]))
  list(Hallmark = to_list(h), Reactome = to_list(r),
       description = setNames(desc$gs_description, desc$gs_name),
       emt = unique(h$gene_symbol[h$gs_name == "HALLMARK_EPITHELIAL_MESENCHYMAL_TRANSITION"]),
       entrez_symbol = sym)
}

# ---- Expression loaders: genes x samples numeric matrix with symbol rownames ----
collapse_symbols <- function(mat, symbols) {
  ok <- !is.na(symbols) & nzchar(symbols)
  mat <- mat[ok, , drop = FALSE]; symbols <- symbols[ok]
  keep <- !duplicated(symbols[order(-rowMeans(mat, na.rm = TRUE))])
  ord <- order(-rowMeans(mat, na.rm = TRUE))
  mat <- mat[ord, , drop = FALSE][keep, , drop = FALSE]
  rownames(mat) <- symbols[ord][keep]
  mat
}
read_matrix <- function(path, id_cols) {
  d <- data.table::fread(path, data.table = FALSE, check.names = FALSE, showProgress = FALSE)
  ids <- d[, id_cols, drop = FALSE]
  m <- as.matrix(d[, -seq_len(length(id_cols)), drop = FALSE])
  storage.mode(m) <- "numeric"
  list(ids = ids, m = m)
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

load_cohort <- function(cohort, master, expr, scale_type) {
  hit <- match(master$sample, colnames(expr))
  if (anyNA(hit)) message(sprintf("  %s: %d master samples absent from expression matrix (dropped)",
                                  cohort, sum(is.na(hit))))
  master <- master[!is.na(hit), ]
  x <- expr[, hit[!is.na(hit)], drop = FALSE]
  if (!target %in% rownames(x)) stop(cohort, ": EPB41L5 missing from expression matrix.")
  # Gene filter: expressed (log scale > 1 in >= 20% of tumours) or, for z-scores, complete & variable
  if (scale_type == "log") {
    keep <- rowMeans(x > 0, na.rm = TRUE) >= 0.5      # detected in >= 50% of tumours
  } else {
    keep <- rowMeans(is.na(x)) <= 0.2
  }
  keep <- keep & apply(x, 1, function(v) stats::sd(v, na.rm = TRUE)) > 0
  keep[target] <- TRUE
  x <- x[keep, , drop = FALSE]
  message(sprintf("  %-11s %d tumours (Low %d, High %d), %d genes after filtering",
                  cohort, ncol(x), sum(master$group == "Low"), sum(master$group == "High"), nrow(x)))
  list(cohort = cohort, master = master, x = x, scale = scale_type)
}

# ---- Spearman correlation of every gene with EPB41L5 (vectorised) ----
spearman_all <- function(x) {
  y <- rank(x[target, ])
  rk <- t(apply(x, 1, rank, na.last = "keep"))
  ok <- stats::complete.cases(rk)
  rk <- rk[ok, , drop = FALSE]
  rc <- rk - rowMeans(rk); yc <- y - mean(y)
  rho <- as.numeric(rc %*% yc) / sqrt(rowSums(rc^2) * sum(yc^2))
  n <- ncol(x)
  tt <- rho * sqrt((n - 2) / pmax(1e-12, 1 - rho^2))
  data.frame(gene = rownames(rk), rho = rho, p = 2 * stats::pt(-abs(tt), n - 2), stringsAsFactors = FALSE)
}

# Ranking statistic: Spearman rho centred on the cohort median. Global shifts in rho (e.g. purity
# or library composition) otherwise make the ranked list unbalanced, which biases enrichment scores
# and leaves fgsea unable to estimate P values for many sets.
rank_stat <- function(cor_tab) {
  keep <- cor_tab$gene != target
  stats <- cor_tab$rho[keep] - stats::median(cor_tab$rho[keep])
  names(stats) <- cor_tab$gene[keep]
  stats + seq_along(stats) * 1e-12   # break exact ties deterministically
}
run_gsea <- function(cor_tab, sets, min_size, max_size) {
  stats <- rank_stat(cor_tab)
  set.seed(gsea_seed)
  res <- suppressWarnings(fgsea::fgseaMultilevel(sets, stats, minSize = min_size, maxSize = max_size,
                                                 eps = 0, nPermSimple = 10000, nproc = 1))
  if (any(is.na(res$NES))) warning(sum(is.na(res$NES)), " gene sets without NES")
  res <- as.data.frame(res)
  res$leadingEdge <- vapply(res$leadingEdge, function(v) paste(head(v, 25), collapse = ";"), character(1))
  res[order(res$padj), c("pathway", "size", "NES", "pval", "padj", "leadingEdge")]
}

# ---- TF activity: univariate linear model (decoupleR "ulm") on DoRothEA A-C signed regulons ----
# For each TF, regress the centred correlation statistic of all genes on the regulon weights
# (+1 activated target, -1 repressed target, 0 otherwise); the t value is the activity score.
tf_activity <- function(cor_tab, regulons, min_targets = 10L) {
  stats <- rank_stat(cor_tab)
  genes <- names(stats)
  rows <- lapply(split(regulons, regulons$tf), function(r) {
    w <- numeric(length(genes))
    hit <- match(r$target, genes)
    ok <- !is.na(hit)
    if (sum(ok) < min_targets) return(NULL)
    w[hit[ok]] <- r$mor[ok]
    f <- stats::lm.fit(cbind(1, w), stats)
    df <- length(stats) - 2
    se <- sqrt(sum(f$residuals^2) / df / sum((w - mean(w))^2))
    t <- f$coefficients[2] / se
    data.frame(TF = r$tf[1], n_targets = sum(ok), score = unname(t), p = 2 * stats::pt(-abs(t), df))
  })
  out <- do.call(rbind, rows)
  out$padj <- stats::p.adjust(out$p, method = "BH")
  out[order(out$p), ]
}

# ---- Sample scores ----
zscore_rows <- function(x) (x - rowMeans(x, na.rm = TRUE)) / apply(x, 1, stats::sd, na.rm = TRUE)
mean_z <- function(x, genes) {
  g <- intersect(genes, rownames(x))
  colMeans(zscore_rows(x[g, , drop = FALSE]), na.rm = TRUE)
}
estimate_scores <- function(x) {
  df <- data.frame(gene = rownames(x), x, check.names = FALSE)
  f <- suppressMessages(tidyestimate::filter_common_genes(df, id = "hgnc_symbol", tidy = FALSE,
                                                          tell_missing = FALSE, find_alias = FALSE))
  # tidyestimate coerces its gene-name column internally (harmless "NAs introduced by coercion")
  s <- suppressWarnings(suppressMessages(tidyestimate::estimate_score(f, is_affymetrix = FALSE)))
  s <- as.data.frame(s)
  s[match(colnames(x), s$sample), c("stromal", "immune", "estimate")]
}
wilkerson_subtype <- function(x, centroids) {
  g <- intersect(rownames(centroids), rownames(x))
  m <- x[g, , drop = FALSE]
  m <- m - apply(m, 1, stats::median, na.rm = TRUE)
  cc <- stats::cor(m, as.matrix(centroids[g, ]), use = "pairwise.complete.obs")
  lab <- c(bronchioid = "TRU", magnoid = "PP", squamoid = "PI")[colnames(centroids)]
  list(call = factor(lab[max.col(cc, ties.method = "first")], levels = c("TRU", "PP", "PI")),
       genes = length(g))
}

analyse_cohort <- function(cd, sets, centroids, regulons) {
  message("  ", cd$cohort, ": correlations and GSEA ...")
  ct <- spearman_all(cd$x)
  gs <- list(Hallmark = run_gsea(ct, sets$Hallmark, 15, 500),
             Reactome = run_gsea(ct, sets$Reactome, 15, 500))
  tf <- tf_activity(ct, regulons)
  est <- estimate_scores(cd$x)
  sub <- wilkerson_subtype(cd$x, centroids)
  scores <- data.frame(Cohort = cd$cohort, sample = colnames(cd$x), group = cd$master$group,
                       EPB41L5 = as.numeric(cd$x[target, ]),
                       EMT = mean_z(cd$x, sets$emt),
                       Stromal = est$stromal, Immune = est$immune, ESTIMATE = est$estimate,
                       Subtype = sub$call, stringsAsFactors = FALSE)
  list(cohort = cd$cohort, cor = ct, gsea = gs, tf = tf, scores = scores, subtype_genes = sub$genes)
}

consensus_table <- function(res, collection) {
  all <- do.call(rbind, lapply(res, function(r) cbind(Cohort = r$cohort, r$gsea[[collection]])))
  wide_nes <- tapply(all$NES, list(all$pathway, all$Cohort), identity)[, cohorts, drop = FALSE]
  wide_q <- tapply(all$padj, list(all$pathway, all$Cohort), identity)[, cohorts, drop = FALSE]
  sig_up <- rowSums(wide_q < fdr_cut & wide_nes > 0, na.rm = TRUE)
  sig_dn <- rowSums(wide_q < fdr_cut & wide_nes < 0, na.rm = TRUE)
  out <- data.frame(Collection = collection, Pathway = rownames(wide_nes),
                    setNames(as.data.frame(wide_nes), paste0("NES_", sub("-LUAD", "", cohorts))),
                    setNames(as.data.frame(wide_q), paste0("FDR_", sub("-LUAD", "", cohorts))),
                    N_sig_positive = sig_up, N_sig_negative = sig_dn,
                    Mean_NES = rowMeans(wide_nes, na.rm = TRUE), check.names = FALSE,
                    stringsAsFactors = FALSE)
  out$Consensus <- ifelse(out$N_sig_positive >= consensus_min, "Positive",
                          ifelse(out$N_sig_negative >= consensus_min, "Negative", ""))
  out[order(-abs(out$Mean_NES)), ]
}

tf_table <- function(res) {
  all <- do.call(rbind, lapply(res, function(r) cbind(Cohort = r$cohort, r$tf)))
  sc <- tapply(all$score, list(all$TF, all$Cohort), identity)[, cohorts, drop = FALSE]
  q <- tapply(all$padj, list(all$TF, all$Cohort), identity)[, cohorts, drop = FALSE]
  tf <- rownames(sc)
  rho <- sapply(res, function(r) r$cor$rho[match(tf, r$cor$gene)])
  pv <- sapply(res, function(r) r$cor$p[match(tf, r$cor$gene)])
  short <- sub("-LUAD", "", cohorts)
  colnames(rho) <- colnames(pv) <- short
  up <- rowSums(q < fdr_cut & sc > 0, na.rm = TRUE)
  dn <- rowSums(q < fdr_cut & sc < 0, na.rm = TRUE)
  out <- data.frame(TF = tf, setNames(as.data.frame(sc), paste0("Activity_", short)),
                    setNames(as.data.frame(q), paste0("FDR_", short)),
                    N_sig_positive = up, N_sig_negative = dn,
                    Mean_activity = rowMeans(sc, na.rm = TRUE),
                    setNames(as.data.frame(rho), paste0("mRNA_rho_", short)),
                    setNames(as.data.frame(pv), paste0("mRNA_P_", short)),
                    check.names = FALSE, stringsAsFactors = FALSE)
  out$Consensus <- ifelse(up >= consensus_min, "Positive", ifelse(dn >= consensus_min, "Negative", ""))
  dir <- sign(out$Mean_activity)
  out$N_mRNA_concordant <- rowSums(sign(rho) == dir & pv < 0.05, na.rm = TRUE)
  out$Candidate_regulator <- out$Consensus != "" & out$N_mRNA_concordant >= consensus_min
  out[order(-abs(out$Mean_activity)), ]
}

score_tests <- function(res) {
  do.call(rbind, lapply(res, function(r) {
    s <- r$scores
    do.call(rbind, lapply(c("EMT", "Stromal", "Immune", "ESTIMATE"), function(v) {
      w <- stats::wilcox.test(s[[v]] ~ s$group, exact = FALSE)
      sp <- suppressWarnings(stats::cor.test(s[[v]], s$EPB41L5, method = "spearman", exact = FALSE))
      data.frame(Cohort = r$cohort, Score = v,
                 Low_median = stats::median(s[[v]][s$group == "Low"]),
                 High_median = stats::median(s[[v]][s$group == "High"]),
                 Wilcoxon_P = w$p.value, Spearman_rho_with_EPB41L5 = unname(sp$estimate),
                 Spearman_P = sp$p.value)
    }))
  }))
}
subtype_tests <- function(res) {
  do.call(rbind, lapply(res, function(r) {
    tb <- table(r$scores$group, r$scores$Subtype)
    data.frame(Cohort = r$cohort, Group = rownames(tb), TRU = tb[, "TRU"], PP = tb[, "PP"],
               PI = tb[, "PI"], Fisher_P = stats::fisher.test(tb)$p.value,
               Centroid_genes_used = r$subtype_genes, row.names = NULL)
  }))
}
# ---- Figure 5 drawing (183 x 240 mm, Nature Portfolio; all text >= 5 pt) -------------
fig_width <- 183
fig_height <- 216
subtype_colors <- c(TRU = "#4E9A6B", PP = "#8C6BB1", PI = "#D9A441")

# ---- Publication names for gene sets -------------------------------------------------
# Hallmark: curated names (MSigDB identifiers kept in the CSV outputs).
hallmark_names <- c(
  ADIPOGENESIS = "Adipogenesis", ALLOGRAFT_REJECTION = "Allograft rejection",
  ANDROGEN_RESPONSE = "Androgen response", ANGIOGENESIS = "Angiogenesis",
  APICAL_JUNCTION = "Apical junction", APICAL_SURFACE = "Apical surface", APOPTOSIS = "Apoptosis",
  BILE_ACID_METABOLISM = "Bile acid metabolism", CHOLESTEROL_HOMEOSTASIS = "Cholesterol homeostasis",
  COAGULATION = "Coagulation", COMPLEMENT = "Complement", DNA_REPAIR = "DNA repair",
  E2F_TARGETS = "E2F targets", EPITHELIAL_MESENCHYMAL_TRANSITION = "Epithelial–mesenchymal transition",
  ESTROGEN_RESPONSE_EARLY = "Estrogen response (early)", ESTROGEN_RESPONSE_LATE = "Estrogen response (late)",
  FATTY_ACID_METABOLISM = "Fatty acid metabolism", G2M_CHECKPOINT = "G2/M checkpoint",
  GLYCOLYSIS = "Glycolysis", HEDGEHOG_SIGNALING = "Hedgehog signaling", HEME_METABOLISM = "Heme metabolism",
  HYPOXIA = "Hypoxia", IL2_STAT5_SIGNALING = "IL-2–STAT5 signaling",
  IL6_JAK_STAT3_SIGNALING = "IL-6–JAK–STAT3 signaling", INFLAMMATORY_RESPONSE = "Inflammatory response",
  INTERFERON_ALPHA_RESPONSE = "IFN-α response", INTERFERON_GAMMA_RESPONSE = "IFN-γ response",
  KRAS_SIGNALING_DN = "KRAS signaling (down)", KRAS_SIGNALING_UP = "KRAS signaling (up)",
  MITOTIC_SPINDLE = "Mitotic spindle", MTORC1_SIGNALING = "mTORC1 signaling",
  MYC_TARGETS_V1 = "MYC targets v1", MYC_TARGETS_V2 = "MYC targets v2", MYOGENESIS = "Myogenesis",
  NOTCH_SIGNALING = "Notch signaling", OXIDATIVE_PHOSPHORYLATION = "Oxidative phosphorylation",
  P53_PATHWAY = "p53 pathway", PANCREAS_BETA_CELLS = "Pancreatic β cells", PEROXISOME = "Peroxisome",
  PI3K_AKT_MTOR_SIGNALING = "PI3K–AKT–mTOR signaling", PROTEIN_SECRETION = "Protein secretion",
  REACTIVE_OXYGEN_SPECIES_PATHWAY = "Reactive oxygen species pathway", SPERMATOGENESIS = "Spermatogenesis",
  TGF_BETA_SIGNALING = "TGF-β signaling", TNFA_SIGNALING_VIA_NFKB = "TNF-α signaling via NF-κB",
  UNFOLDED_PROTEIN_RESPONSE = "Unfolded protein response", UV_RESPONSE_DN = "UV response (down)",
  UV_RESPONSE_UP = "UV response (up)", WNT_BETA_CATENIN_SIGNALING = "Wnt–β-catenin signaling",
  XENOBIOTIC_METABOLISM = "Xenobiotic metabolism")
greek <- function(x) {
  rules <- c("NF-kappaB" = "NF-κB", "NF-kappa-B" = "NF-κB", "NF-kB" = "NF-κB", "NFkB" = "NF-κB",
             "TNF-alpha" = "TNF-α", "TNFalpha" = "TNF-α", "IFN-gamma" = "IFN-γ",
             "IFN-alpha" = "IFN-α", "IFN-beta" = "IFN-β", "TGF-beta" = "TGF-β",
             "beta-catenin" = "β-catenin")
  for (k in names(rules)) x <- gsub(k, rules[[k]], x, fixed = TRUE)
  letters_gr <- c(alpha = "α", beta = "β", gamma = "γ", delta = "δ", kappa = "κ")
  for (k in names(letters_gr))   # stand-alone words only, e.g. "PPAR alpha", "integrin beta"
    x <- gsub(paste0("(?i)(?<![A-Za-z])", k, "(?![A-Za-z])"), letters_gr[[k]], x, perl = TRUE)
  x
}
sentence_case <- function(x) {
  keep <- c("Golgi", "Rho", "Toll", "Notch", "Hedgehog", "Wnt", "Ras", "Rab", "Rac", "Robo", "Slit",
            "Fc", "Smad", "Nef", "Vpr", "Vpu", "Ephrin", "Hippo", "Cajal", "Lewis", "Sema", "Plexin")
  vapply(strsplit(x, " ", fixed = TRUE), function(w) {
    for (j in seq_along(w)) {               # also handles hyphenated words, e.g. "non-Lymphoid"
      part <- strsplit(w[j], "-", fixed = TRUE)[[1]]
      first <- j == 1 & seq_along(part) == 1
      i <- !first & grepl("^[A-Z][a-z]+$", part) & !part %in% keep
      part[i] <- tolower(part[i])
      w[j] <- paste(part, collapse = "-")
    }
    paste(w, collapse = " ")
  }, character(1))
}
# Shortened labels for the figure only (full Reactome names are kept in the CSV outputs)
reactome_short <- c(
  "Immunoregulatory interactions between a lymphoid and a non-lymphoid cell" =
    "Immunoregulatory lymphoid–non-lymphoid cell interactions",
  "Antigen activates B cell receptor (BCR) leading to generation of second messengers" =
    "BCR activation and second-messenger generation",
  "Assembly of collagen fibrils and other multimeric structures" =
    "Assembly of collagen fibrils and multimeric structures")
display_names <- function(id, desc) {
  out <- ifelse(grepl("^HALLMARK_", id), hallmark_names[sub("^HALLMARK_", "", id)], desc[id])
  missing <- is.na(out)
  out[missing] <- gsub("_", " ", sub("^[A-Z]+_", "", id[missing]))
  greek(ifelse(grepl("^REACTOME_", id), sentence_case(out), out))
}
figure_label <- function(name, max_chars = 58) {
  x <- ifelse(name %in% names(reactome_short), reactome_short[name], name)
  ifelse(nchar(x) > max_chars, paste0(substr(x, 1, max_chars - 1), "…"), x)
}
it_gene <- function(before, gene = "EPB41L5", after = "") {
  bquote(.(before) * italic(.(gene)) * .(after))
}

draw_figure <- function(res, H, R, TF, scores, sub_tests) {
  grid.newpage()
  ink <- "#202124"; soft <- "#5F6368"; grid_col <- "#ECEEF1"
  na_col <- "#C9CDD2"                                   # not available (distinct from values near 0)
  label <- function(s, x, y, size = 5.5, just = "centre", face = "plain", rot = 0, col = ink) {
    grid.text(s, unit(x, "mm"), unit(y, "mm"), just = just, rot = rot,
              gp = gpar(fontsize = max(size, 5), fontfamily = "sans", fontface = face, col = col))
  }
  star <- function(x, y, r = 1.05, col = ink) {   # vector star: renders identically with any font
    a <- pi / 2 + seq(0, 2 * pi, length.out = 11)[-11]
    rr <- rep(c(r, r * .42), 5)
    grid.polygon(unit(x + rr * cos(a), "mm"), unit(y + rr * sin(a), "mm"), gp = gpar(fill = col, col = NA))
  }
  rect <- function(x, y, w, h, fill, border = NA, lwd = .5) {
    grid.rect(unit(x, "mm"), unit(y, "mm"), unit(w, "mm"), unit(h, "mm"),
              just = c("left", "bottom"), gp = gpar(fill = fill, col = border, lwd = max(lwd, LWMIN)))
  }
  line <- function(x, y, col = ink, lwd = .7) {
    grid.lines(unit(x, "mm"), unit(y, "mm"), gp = gpar(col = col, lwd = max(lwd, LWMIN), lineend = "butt"))
  }
  dot <- function(x, y, r, fill) grid.circle(unit(x, "mm"), unit(y, "mm"), unit(r, "mm"),
                                             gp = gpar(fill = fill, col = NA))
  div <- grDevices::colorRampPalette(c(group_colors[["Low"]], "#F7F7F7", group_colors[["High"]]))(101)
  dcol <- function(v, lim) div[1 + round(50 * (pmax(-lim, pmin(lim, v)) / lim + 1))]
  short <- sub("-LUAD", "", cohorts)
  fmt_p <- function(p) if (is.na(p)) "NA" else if (p < .001) "<0.001" else formatC(p, digits = 2, format = "g")

  # Generic heatmap: rows (labels), matrix of values, matrix of FDR
  heat <- function(x0, ytop, labels, vals, fdr, lim, cw = 9, rh = 2.55, label_w = 50, extra = NULL) {
    for (j in seq_along(short)) label(short[j], x0 + label_w + (j - .5) * cw, ytop + 1.6, 5.5, face = "bold")
    for (i in seq_along(labels)) {
      y <- ytop - i * rh
      label(labels[i], x0 + label_w - 1, y + rh / 2, 5.5, "right")
      for (j in seq_along(short)) {
        v <- vals[i, j]
        rect(x0 + label_w + (j - 1) * cw, y + .12, cw - .25, rh - .24,
             if (is.na(v)) na_col else dcol(v, lim), border = NA, lwd = .3)
        if (!is.na(fdr[i, j]) && fdr[i, j] < fdr_cut) dot(x0 + label_w + (j - .5) * cw, y + rh / 2, .42, ink)
      }
      if (!is.null(extra)) extra(i, y, x0 + label_w + length(short) * cw)
    }
    ytop - length(labels) * rh
  }
  colorbar <- function(x, y, w, lim, title) {
    for (k in seq_along(div)) rect(x + (k - 1) * w / length(div), y, w / length(div) + .02, 1.5, div[k])
    label(sprintf("−%s", format(lim)), x, y - 1.8, 5)
    label("0", x + w / 2, y - 1.8, 5)
    label(sprintf("+%s", format(lim)), x + w, y - 1.8, 5)
    label(title, x + w / 2, y + 3.2, 5.5)
  }

  # ===== a: analysis overview and how many results replicate =====
  top <- 209
  label("a", 3, top, 8, "left", "bold")
  label("Analysis overview", 8, top, 7, "left", "bold")
  box <- function(x, y, w, h, fill, border = NA, r = .8) {
    grid.roundrect(unit(x, "mm"), unit(y, "mm"), unit(w, "mm"), unit(h, "mm"), r = unit(r, "mm"),
                   just = c("left", "bottom"), gp = gpar(fill = fill, col = border, lwd = max(.5, LWMIN)))
  }
  arr <- function(x1, y1, x2, y2) {
    grid.lines(unit(c(x1, x2), "mm"), unit(c(y1, y2), "mm"),
               arrow = arrow(length = unit(1, "mm"), type = "closed", angle = 25),
               gp = gpar(col = soft, fill = soft, lwd = max(.6, LWMIN)))
  }
  ax0 <- 3; aw <- 68; mid <- ax0 + aw / 2
  # 1. cohorts
  cw4 <- 15.5; gap4 <- (aw - 4 * cw4) / 3; y1 <- top - 13.5
  for (i in seq_along(res)) {
    bx <- ax0 + (i - 1) * (cw4 + gap4)
    box(bx, y1, cw4, 7, "white", "#BDC1C6")
    label(sub("-LUAD", "", res[[i]]$cohort), bx + cw4 / 2, y1 + 4.6, 5.5, face = "bold")
    label(sprintf("n = %d", nrow(res[[i]]$scores)), bx + cw4 / 2, y1 + 1.9, 5, col = soft)
    arr(bx + cw4 / 2, y1, bx + cw4 / 2, y1 - 2.3)
  }
  # 2. ranking
  y2 <- y1 - 9.3
  box(ax0, y2, aw, 7, "white", "#BDC1C6")
  label(it_gene("1  Rank every gene by Spearman ρ with "), ax0 + 2, y2 + 4.6, 5.5, "left")
  label("(within each cohort)", ax0 + 5.6, y2 + 1.9, 5, "left", col = soft)
  for (k in seq_along(div)) rect(ax0 + 45 + (k - 1) * 18 / length(div), y2 + 1.1, 18 / length(div) + .02, 1.5, div[k])
  label("−ρ", ax0 + 44.2, y2 + 1.85, 5, "right", col = soft)
  label("+ρ", ax0 + 63.8, y2 + 1.85, 5, "left", col = soft)
  # 3. two analyses
  y3 <- y2 - 10.3; hw <- (aw - 2) / 2
  arr(ax0 + hw / 2, y2, ax0 + hw / 2, y3 + 7.3); arr(ax0 + hw + 2 + hw / 2, y2, ax0 + hw + 2 + hw / 2, y3 + 7.3)
  box(ax0, y3, hw, 7, "white", "#BDC1C6"); box(ax0 + hw + 2, y3, hw, 7, "white", "#BDC1C6")
  label("2  Pre-ranked GSEA", ax0 + 2, y3 + 4.6, 5.5, "left")
  label("Hallmark, Reactome (b, c)", ax0 + 5.6, y3 + 1.9, 5, "left", col = soft)
  label("3  TF activity", ax0 + hw + 4, y3 + 4.6, 5.5, "left")
  label("DoRothEA regulons, ULM (d)", ax0 + hw + 7.6, y3 + 1.9, 5, "left", col = soft)
  # 4. consensus filter
  y4 <- y3 - 9.3
  arr(ax0 + hw / 2, y3, ax0 + hw / 2, y4 + 6.3); arr(ax0 + hw + 2 + hw / 2, y3, ax0 + hw + 2 + hw / 2, y4 + 6.3)
  box(ax0, y4, aw, 6, "#3C4043")
  label("4  Consensus: FDR < 0.05 in the same direction in ≥ 3 of 4 cohorts", mid, y4 + 3, 5.5,
        face = "bold", col = "white")
  # 5. counts table
  cols <- list(Hallmark = H, Reactome = R, TF = TF)
  tx <- c(ax0 + 1, ax0 + 24, ax0 + 39, ax0 + 53, ax0 + 63)   # name | tested | >=1 cohort | lower | higher
  ty <- y4 - 4.2
  label("Tested", tx[2], ty, 5, col = soft)
  label("FDR < 0.05", tx[3], ty + 1.2, 5, col = soft); label("in ≥ 1 cohort", tx[3], ty - 1.2, 5, col = soft)
  label("Consensus", mean(tx[4:5]), ty + 1.2, 5, face = "bold")
  label("Lower", tx[4], ty - 1.2, 5, col = group_colors[["Low"]])
  label("Higher", tx[5], ty - 1.2, 5, col = group_colors[["High"]])
  line(c(ax0, ax0 + aw), rep(ty - 2.8, 2), "#BDC1C6", .4)
  for (i in seq_along(cols)) {
    d <- cols[[i]]; yy <- ty - 5.6 - (i - 1) * 3.4
    label(names(cols)[i], tx[1], yy, 5.5, "left", "bold")
    label(nrow(d), tx[2], yy, 5.5)
    label(sum(d$N_sig_positive + d$N_sig_negative > 0), tx[3], yy, 5.5)
    label(sum(d$Consensus == "Negative"), tx[4], yy, 6, face = "bold", col = group_colors[["Low"]])
    label(sum(d$Consensus == "Positive"), tx[5], yy, 6, face = "bold", col = group_colors[["High"]])
  }
  ly <- ty - 5.6 - 2 * 3.4 - 1.5
  line(c(ax0, ax0 + aw), rep(ly, 2), "#BDC1C6", .4)
  label(it_gene("Lower or higher: negatively or positively associated with "), ax0, ly - 2.4, 5, "left", col = soft)
  ly <- ly + 1.6                                            # keeps panel c placement (top_c uses ly - 8)

  # ===== b: Hallmark consensus heatmap =====
  label("b", 64, top, 8, "left", "bold")
  label("Hallmark gene sets (NES; consensus in ≥ 3 cohorts)", 69, top, 7, "left", "bold")
  hb <- H[H$Consensus != "", ]
  hb <- hb[order(-hb$Mean_NES), ]
  vals <- as.matrix(hb[, paste0("NES_", short)]); fdr <- as.matrix(hb[, paste0("FDR_", short)])
  hb_end <- heat(64, top - 6, hb$Figure_label, vals, fdr, 3, cw = 9, rh = 2.45,
                 label_w = 47)
  colorbar(150, top - 12, 26, 3, "NES")
  label(it_gene("Positive: higher with "), 163, top - 17.5, 5, col = group_colors[["High"]])
  label(it_gene("Negative: lower with "), 163, top - 20.3, 5, col = group_colors[["Low"]])
  dot(147.5, top - 24, .42, ink); label("FDR < 0.05", 149, top - 24, 5.5, "left")

  # ===== c: Reactome consensus (top 10 each direction) =====
  top_c <- min(hb_end, ly - 8) - 7
  label("c", 3, top_c, 8, "left", "bold")
  label("Reactome pathways (top consensus sets)", 8, top_c, 7, "left", "bold")
  rc <- R[R$Consensus != "", ]
  rc <- rbind(head(rc[rc$Consensus == "Positive", ][order(-rc$Mean_NES[rc$Consensus == "Positive"]), ], 10),
              head(rc[rc$Consensus == "Negative", ][order(rc$Mean_NES[rc$Consensus == "Negative"]), ], 10))
  rc <- rc[order(-rc$Mean_NES), ]
  c_end <- heat(3, top_c - 9, rc$Figure_label,
                as.matrix(rc[, paste0("NES_", short)]), as.matrix(rc[, paste0("FDR_", short)]), 3,
                cw = 6.6, rh = 2.45, label_w = 62)

  label("Dot, FDR < 0.05; grey, gene set not tested (< 15 genes detected in that cohort).",
        3, c_end - 3, 5, "left", col = soft)

  # ===== d: TF activity consensus with mRNA concordance =====
  label("d", 96, top_c, 8, "left", "bold")
  label("Transcription factor activity (DoRothEA, ULM)", 101, top_c, 7, "left", "bold")
  tc <- TF[TF$Consensus != "", ]
  tc <- rbind(head(tc[tc$Consensus == "Positive", ][order(-tc$Mean_activity[tc$Consensus == "Positive"]), ], 10),
              head(tc[tc$Consensus == "Negative", ][order(tc$Mean_activity[tc$Consensus == "Negative"]), ], 10))
  tc <- tc[order(-tc$Mean_activity), ]
  tlim <- 8
  rho_cols <- as.matrix(tc[, paste0("mRNA_rho_", short)])
  rlim <- .5
  rw <- 7
  extra <- function(i, y, xr) {
    for (j in seq_along(short)) {
      v <- rho_cols[i, j]
      rect(xr + 2.5 + (j - 1) * rw, y + .12, rw - .25, 2.45 - .24, if (is.na(v)) na_col else dcol(v, rlim),
           border = NA, lwd = .3)
    }
    if (isTRUE(tc$Candidate_regulator[i])) star(xr + 2.5 + 4 * rw + 2.3, y + 1.15)
  }
  hy <- top_c - 9
  d_end <- heat(96, hy, tc$TF, as.matrix(tc[, paste0("Activity_", short)]),
                as.matrix(tc[, paste0("FDR_", short)]), tlim, cw = 7.5, rh = 2.45, label_w = 13, extra = extra)
  xr <- 96 + 13 + 4 * 7.5
  for (j in seq_along(short)) label(short[j], xr + 2.5 + (j - .5) * rw, hy + 1.6, 5.5, face = "bold")
  label("TF activity (regulon)", 96 + 13 + 2 * 7.5, hy + 4.6, 5.5, col = soft)
  label("TF mRNA ρ", xr + 2.5 + 2 * rw, hy + 4.6, 5.5, col = soft)
  line(c(96 + 13.5, 96 + 13 + 4 * 7.5 - .5), rep(hy + 3.3, 2), soft, .4)
  line(c(xr + 3, xr + 2.5 + 4 * rw - .5), rep(hy + 3.3, 2), soft, .4)
  colorbar(98, d_end - 5, 22, tlim, quote("Activity (" * italic(t) * ")"))
  colorbar(128, d_end - 5, 22, rlim, it_gene("mRNA ρ with "))
  star(96.9, d_end - 10.2, .85, soft)
  label(quote("Candidate regulator: TF activity and TF mRNA concordant in ≥ 3 cohorts (" *
              italic(P) * " < 0.05)."),
        98.4, d_end - 10.5, 5, "left", col = soft)
  rect(96, d_end - 13.8, 1.8, 1.4, na_col)
  label("Not available: < 10 regulon targets detected, or TF gene absent from that cohort's expression data.",
        98.4, d_end - 13.1, 5, "left", col = soft)

  # ===== e: sample scores =====
  top_e <- min(c_end - 3, d_end - 13.1) - 7
  label("e", 3, top_e, 8, "left", "bold")
  label("Tumour microenvironment and EMT scores", 8, top_e, 7, "left", "bold")
  vars <- c("EMT", "Stromal", "Immune", "ESTIMATE")
  vlab <- c("EMT (Hallmark)", "Stromal", "Immune", "ESTIMATE")
  e_bottom <- top_e - 37; e_h <- 26; yl <- c(-3, 3)
  ym <- function(v) e_bottom + e_h * (pmin(pmax(v, yl[1]), yl[2]) - yl[1]) / diff(yl)
  pw <- 27
  for (v in seq_along(vars)) {
    px <- 14 + (v - 1) * (pw + 3.5)
    label(vlab[v], px + pw / 2, ym(yl[2]) + 4.5, 5.5, face = "bold")
    if (v == 1) {
      line(c(px - 1.5, px - 1.5), c(ym(yl[1]), ym(yl[2])))
      for (t in c(-3, 0, 3)) { line(c(px - 2.4, px - 1.5), rep(ym(t), 2)); label(t, px - 3, ym(t), 5, "right") }
      label("Score (z)", px - 8, ym(0), 5.5, rot = 90)
    }
    line(c(px - 1, px + pw), rep(ym(0), 2), grid_col, .5)
    for (k in seq_along(cohorts)) {
      s <- scores[scores$Cohort == cohorts[k], ]
      z <- (s[[vars[v]]] - mean(s[[vars[v]]])) / stats::sd(s[[vars[v]]])
      cx <- px + (k - 1) * pw / 4 + 1.2
      for (gi in 1:2) {
        g <- names(group_colors)[gi]
        q <- stats::quantile(z[s$group == g], c(.25, .5, .75), names = FALSE)
        x <- cx + (gi - 1) * 2.9
        rect(x, ym(q[1]), 2.5, ym(q[3]) - ym(q[1]), grDevices::adjustcolor(group_colors[gi], .35),
             border = group_colors[gi], lwd = .6)
        line(c(x, x + 2.5), rep(ym(q[2]), 2), group_colors[gi], 1.3)
      }
      p <- stats::wilcox.test(z ~ s$group, exact = FALSE)$p.value
      label(if (p < .001) "***" else if (p < .01) "**" else if (p < .05) "*" else "ns",
            cx + 2.7, ym(yl[2]) + 1.2, if (p < .05) 6.5 else 5, col = if (p < .05) ink else soft)
      label(short[k], cx + 2.7, ym(yl[1]) - 2, 5, rot = 0)
    }
  }
  label(quote("Boxes: IQR and median (z-scored within cohort). Wilcoxon: * " * italic(P) * " < 0.05, ** " *
              italic(P) * " < 0.01, *** " * italic(P) * " < 0.001; ns, not significant."),
        14, e_bottom - 6.5, 5, "left", col = soft)
  for (gi in 1:2) {
    rect(14 + (gi - 1) * 20, e_bottom - 10.6, 2.5, 1.6, grDevices::adjustcolor(group_colors[gi], .35),
         border = group_colors[gi], lwd = .6)
    label(it_gene(paste0(names(group_colors)[gi], " ")), 17.5 + (gi - 1) * 20, e_bottom - 9.8, 5.5, "left")
  }

  # ===== f: LUAD expression subtypes =====
  fx <- 140
  label("f", fx - 4, top_e, 8, "left", "bold")
  label("Expression subtype", fx + 1, top_e, 7, "left", "bold")
  fb <- e_bottom; fh <- e_h + 3
  for (k in seq_along(cohorts)) {
    st <- sub_tests[sub_tests$Cohort == cohorts[k], ]
    cx <- fx + (k - 1) * 10.5
    for (gi in 1:2) {
      r <- st[st$Group == names(group_colors)[gi], c("TRU", "PP", "PI")]
      fr <- unlist(r) / sum(r); y <- fb
      for (s in names(subtype_colors)) { rect(cx + (gi - 1) * 4.4, y, 4, fh * fr[[s]], subtype_colors[[s]]); y <- y + fh * fr[[s]] }
      label(c("L", "H")[gi], cx + (gi - 1) * 4.4 + 2, fb - 1.8, 5, col = group_colors[gi], face = "bold")
    }
    label(short[k], cx + 4.2, fb - 4.4, 5)
    label(fmt_p(st$Fisher_P[1]), cx + 4.2, fb + fh + 1.6, 5)
  }
  sub_names <- c(TRU = "TRU, terminal respiratory unit", PP = "PP, proximal proliferative",
                 PI = "PI, proximal inflammatory")
  for (s in seq_along(subtype_colors)) {
    yy <- fb - 9.8 - (s - 1) * 2.7
    rect(fx, yy - .8, 2.4, 1.6, subtype_colors[s])
    label(sub_names[[s]], fx + 3.2, yy, 5.5, "left")
  }
  label(quote("Wilkerson 2012 centroids; Fisher " * italic(P)), fx, fb - 18.3, 5, "left", col = soft)
}

# ---- Main -------------------------------------------------------------------------------
select_inputs <- function() {
  prompts <- c(paste(cohorts, "master CSV"), "TCGA log2(TPM+1) CSV (Ensembl_ID, Gene_Symbol, samples)",
               "CPTAC study ZIP", "CAS study TAR.GZ", "OncoSG study TAR.GZ",
               "LUAD_Wilkerson2012_centroids.csv", "DoRothEA_hs_ABC_regulons.csv")
  paths <- vapply(prompts, function(p) { message("Select ", p); file.choose() }, character(1),
                  USE.NAMES = FALSE)
  out <- if (requireNamespace("rstudioapi", quietly = TRUE) && rstudioapi::isAvailable()) {
    rstudioapi::selectDirectory("Choose Figure 5 output folder")
  } else if (.Platform$OS.type == "windows") {
    utils::choose.dir(caption = "Choose Figure 5 output folder")
  } else readline("Enter Figure 5 output folder path: ")
  if (length(out) != 1L || is.na(out) || !nzchar(out)) stop("No output folder selected.")
  c(paths, out)
}

run <- function(args) {
  if (length(args) != 11L) stop("Provide 4 masters, TCGA TPM, 3 study archives, centroids, regulons, output.")
  out <- args[11L]
  if (!dir.exists(out) && !dir.create(out, recursive = TRUE)) stop("Cannot create output folder.")
  work <- tempfile("luad_rna_"); dir.create(work)
  on.exit(unlink(work, recursive = TRUE), add = TRUE)
  masters <- Map(read_master, args[1:4], cohorts)
  sets <- load_gene_sets()
  centroids <- read.csv(args[9L], check.names = FALSE)
  rownames(centroids) <- centroids$Gene; centroids$Gene <- NULL
  regulons <- read.csv(args[10L])
  if (!all(c("tf", "target", "mor") %in% names(regulons))) stop("Regulon file needs tf, target, mor.")
  message("Reading expression matrices ...")
  tc <- read_matrix(args[5L], c("Ensembl_ID", "Gene_Symbol"))
  tcga <- collapse_symbols(tc$m, tc$ids$Gene_Symbol); rm(tc)          # already log2(TPM + 1)
  cp <- read_matrix(extract_member(args[6L], "luad_cptac_gdc/data_mrna_seq_tpm.txt", work, TRUE),
                    "Entrez_Gene_Id")
  sym <- sets$entrez_symbol$gene_symbol[match(as.character(cp$ids$Entrez_Gene_Id),
                                              as.character(sets$entrez_symbol$ncbi_gene))]
  message(sprintf("  CPTAC Entrez IDs mapped to symbols: %d / %d", sum(!is.na(sym)), length(sym)))
  cptac <- collapse_symbols(log2(cp$m + 1), sym); rm(cp)
  ca <- read_matrix(extract_member(args[7L], "luad_cas_2020/data_mrna_seq_fpkm.txt", work, FALSE),
                    "Hugo_Symbol")
  cas <- collapse_symbols(log2(ca$m + 1), ca$ids$Hugo_Symbol); rm(ca)
  on <- read_matrix(extract_member(args[8L], "luad_oncosg_2020/data_mrna_seq_v2_rsem_zscores_ref_all_samples.txt",
                                   work, FALSE), c("Hugo_Symbol", "Entrez_Gene_Id"))
  onco <- collapse_symbols(on$m, on$ids$Hugo_Symbol); rm(on)
  message("Filtering genes:")
  cds <- list(load_cohort(cohorts[1], masters[[1]], tcga, "log"),
              load_cohort(cohorts[2], masters[[2]], cptac, "log"),
              load_cohort(cohorts[3], masters[[3]], cas, "log"),
              load_cohort(cohorts[4], masters[[4]], onco, "z"))
  rm(tcga, cptac, cas, onco)
  message("Analysing (correlations, GSEA, TF activity, scores, subtypes):")
  res <- lapply(cds, analyse_cohort, sets = sets, centroids = centroids, regulons = regulons)

  H <- consensus_table(res, "Hallmark"); R <- consensus_table(res, "Reactome"); TF <- tf_table(res)
  for (nm in c("H", "R")) {
    d <- get(nm)
    d$Display_name <- display_names(d$Pathway, sets$description)
    d$Figure_label <- figure_label(d$Display_name)
    assign(nm, d)
  }
  scores <- do.call(rbind, lapply(res, `[[`, "scores"))
  st <- score_tests(res); sb <- subtype_tests(res)
  w <- function(x, f) write.csv(x, file.path(out, f), row.names = FALSE)
  w(do.call(rbind, lapply(res, function(r) cbind(Cohort = r$cohort, r$cor))), "Figure5_gene_correlations_with_EPB41L5.csv")
  for (col in c("Hallmark", "Reactome"))
    w(do.call(rbind, lapply(res, function(r) cbind(Cohort = r$cohort, r$gsea[[col]]))),
      sprintf("Figure5_GSEA_%s_by_cohort.csv", col))
  w(rbind(H, R), "Figure5_GSEA_consensus.csv")
  w(do.call(rbind, lapply(res, function(r) cbind(Cohort = r$cohort, r$tf))), "Figure5_TF_activity_by_cohort.csv")
  w(TF, "Figure5_TF_activity_consensus.csv")
  w(scores, "Figure5_sample_scores_and_subtypes.csv")
  w(st, "Figure5_score_tests.csv"); w(sb, "Figure5_subtype_tests.csv")

  tryCatch({                                             # record versions for the Methods section
    ver <- function(p) as.character(utils::packageVersion(p))
    mc <- suppressWarnings(as.data.frame(msigdbr::msigdbr_collections()))
    db <- if ("db_version" %in% names(mc)) as.character(mc$db_version[1]) else "bundled with this msigdbr release"
    writeLines(c(sprintf("R %s", as.character(getRversion())),
                 sprintf("msigdbr %s (MSigDB database: %s)", ver("msigdbr"), db),
                 sprintf("fgsea %s", ver("fgsea")), sprintf("tidyestimate %s", ver("tidyestimate")),
                 sprintf("Gene sets available: Hallmark %d, Reactome %d", length(sets$Hallmark), length(sets$Reactome))),
               file.path(out, "Figure5_software_versions.txt"))
  }, error = function(e) message("Note: software versions not written (", conditionMessage(e), ")"))
  stem <- file.path(out, "Figure5_LUAD_transcriptome_EPB41L5")
  devs <- list(
    function() if (capabilities("cairo")) cairo_pdf(paste0(stem, ".pdf"), fig_width / 25.4, fig_height / 25.4)
               else pdf(paste0(stem, ".pdf"), fig_width / 25.4, fig_height / 25.4, useDingbats = FALSE),
    function() png(paste0(stem, ".png"), width = fig_width, height = fig_height, units = "mm", res = 600, bg = "white"))
  for (open_device in devs) { open_device(); tryCatch(draw_figure(res, H, R, TF, scores, sb), finally = dev.off()) }
  message(sprintf("Consensus (>= %d cohorts, FDR < %.2f): Hallmark %d, Reactome %d, TF %d",
                  consensus_min, fdr_cut, sum(H$Consensus != ""), sum(R$Consensus != ""), sum(TF$Consensus != "")))
  message("Saved in: ", normalizePath(out))
  invisible(res)
}

if (!exists("FIG5_NO_RUN")) {
  args <- commandArgs(trailingOnly = TRUE)
  run(if (interactive() && !length(args)) select_inputs() else args)
}
