# Figure 7: EPB41L5 at the protein level (TCGA RPPA, CPTAC and CAS proteomes and phosphoproteomes).
#
# RStudio: Source, then choose the inputs in the order printed in the console.
# CLI: Rscript Figure7_LUAD_proteome_EPB41L5.R \
#        TCGA_MASTER CPTAC_MASTER CAS_MASTER TCGA_RPPA CPTAC2020_TAR CAS_PROTEOME_XLSX CAS_PHOSPHO_XLSX OUTPUT
#
# Packages: install.packages(c("data.table", "readxl", "msigdbr")); BiocManager::install("fgsea")
#
# Inputs (downloaded as provided; nothing to pre-process)
#   TCGA_RPPA          cBioPortal luad_tcga_pan_can_atlas_2018/data_rppa.txt (log2 RPPA, "GENE|Antibody" rows)
#   CPTAC2020_TAR      cBioPortal luad_cptac_2020 study archive (Gillette et al., Cell 2020):
#                        data_protein_quantification.txt, data_phosphoprotein_quantification.txt (log2 ratios)
#   CAS_PROTEOME_XLSX  Xu et al., Cell 2020 Table S4 (mmc4), sheet "Table S4B": gene-level iBAQ (quantile normalised)
#   CAS_PHOSPHO_XLSX   Xu et al., Cell 2020 Table S5 (mmc5), sheet "Table S5A": phosphosite intensities
#                        (LUAD_phos_XX corresponds to patient LUAD_XX; see Figure7_notes.txt)
# Only tumours of patients in each cohort's master file are analysed (the EPB41L5 cohorts of Figs 1-6).
#
# Methods
#   Proteins/sites quantified in >= 50% of the master-matched tumours are kept; CAS intensities are log2
#   transformed (zero = missing) and phosphosite intensities median-centred per sample.
#   EPB41L5 variable: protein abundance (CPTAC, CAS); mRNA from the master file for TCGA, as EPB41L5 is not on
#   the RPPA panel. Associations: Spearman rho on pairwise-complete values; BH FDR within cohort and panel.
#   Protein-level GSEA: proteins ranked by Spearman rho with EPB41L5 protein (centred on the cohort median),
#   fgseaMultilevel on MSigDB Hallmark (15-500 detected proteins), as in Fig. 5.
#   TCGA RPPA Hallmark score: mean within-cohort z-score of the total-protein RPPA antibodies whose genes belong
#   to the Hallmark set (>= 3 antibodies; phospho-, cleaved- and acetyl-specific antibodies excluded).
library(grid)
# AACR: minimum line thickness 0.5 pt. R grid lwd 1 = 1/96 in = 0.75 pt,
# so 0.5 pt = 0.667. Clamped inside the drawing helpers: no coordinate changes.
LWMIN <- 0.67

cohorts <- c("TCGA-LUAD", "CPTAC-LUAD", "CAS-LUAD")
group_colors <- c(Low = "#356D9A", High = "#BC492B")
target <- "EPB41L5"
fdr_cut <- 0.05
min_detect <- 0.5
gsea_seed <- 20240501
epithelial <- c("EPCAM", "CDH1", "CLDN3", "CLDN4", "CLDN7", "OCLN", "GRHL2")
mesenchymal <- c("VIM", "FN1", "ZEB1", "ZEB2", "SNAI1", "SNAI2", "TWIST1")
# Panel e: transcription factors from Fig. 5d (consensus activity) and their activating phosphosites
tf_rows <- data.frame(
  label = c("STAT3", "STAT3 pY705", "RELA (p65)", "NF-κB p65 pS536", "NFKB1 (p105/p50)", "SMAD3", "SPI1",
            "FOXM1", "GRHL2", "NCOA1", "NCOA2", "ARID2", "GABPA", "SMAD5", "HNF1B"),
  gene = c("STAT3", "STAT3", "RELA", "RELA", "NFKB1", "SMAD3", "SPI1", "FOXM1", "GRHL2", "NCOA1", "NCOA2",
           "ARID2", "GABPA", "SMAD5", "HNF1B"),
  site = c(NA, "Y705", NA, "S536", NA, NA, NA, NA, NA, NA, NA, NA, NA, NA, NA),
  rppa = c(NA, "STAT3_pY705", NA, "NF-kB-p65_pS536", NA, "Smad3", NA, "FoxM1", NA, NA, NA, NA, NA, NA, NA),
  direction = c(rep("Lower activity in High (Fig. 5d)", 8), rep("Higher activity in High (Fig. 5d)", 7)),
  stringsAsFactors = FALSE)

need <- c("data.table", "readxl", "msigdbr", "fgsea")
miss <- need[!vapply(need, requireNamespace, logical(1), quietly = TRUE)]
if (length(miss)) stop("Install missing packages: ", paste(miss, collapse = ", "))

# ---- Loaders ----------------------------------------------------------------------------------
read_master <- function(path, cohort) {
  m <- read.csv(path, check.names = FALSE, colClasses = "character")
  if (!all(c("Cohort", "Patient_ID", "RNA_Sample_ID", "EPB41L5_group", "EPB41L5_expression") %in% names(m)) ||
      !all(m$Cohort %in% cohort)) stop(cohort, ": invalid master.")
  data.frame(patient = m$Patient_ID, sample = m$RNA_Sample_ID,
             group = factor(m$EPB41L5_group, levels = c("Low", "High")),
             mrna = as.numeric(m$EPB41L5_expression), stringsAsFactors = FALSE)
}
keep_detected <- function(x) x[rowMeans(!is.na(x)) >= min_detect & apply(x, 1, function(v) stats::sd(v, na.rm = TRUE)) > 0, , drop = FALSE]
collapse_rows <- function(m, ids) {                    # duplicated IDs: keep the row with fewest NAs
  o <- order(rowSums(is.na(m)))
  m <- m[o, , drop = FALSE]; ids <- ids[o]
  keep <- !duplicated(ids) & !is.na(ids) & nzchar(ids)
  m <- m[keep, , drop = FALSE]; rownames(m) <- ids[keep]
  m
}
load_tcga <- function(rppa_path, master) {
  d <- data.table::fread(rppa_path, data.table = FALSE, check.names = FALSE, showProgress = FALSE)
  m <- as.matrix(d[, -1]); storage.mode(m) <- "numeric"
  ids <- d[[1]]
  rownames(m) <- ids
  master$rppa_id <- substr(master$sample, 1, 15)
  hit <- match(master$rppa_id, colnames(m))
  mm <- master[!is.na(hit), ]
  x <- m[, hit[!is.na(hit)], drop = FALSE]
  colnames(x) <- mm$patient
  ann <- data.frame(id = ids, gene = trimws(sub("\\|.*$", "", ids)), antibody = sub("^.*\\|", "", ids),
                    stringsAsFactors = FALSE)
  ann$modified <- grepl("_p[STY]|_cleaved|Acetyl|-pS", ann$antibody)
  x <- keep_detected(x)
  list(cohort = "TCGA-LUAD", master = mm, prot = x, ann = ann[match(rownames(x), ann$id), ],
       epb = setNames(mm$mrna, mm$patient), epb_source = "mRNA")
}
load_cptac <- function(tar, master, work) {
  files <- paste0("luad_cptac_2020/", c("data_protein_quantification.txt", "data_phosphoprotein_quantification.txt"))
  utils::untar(tar, files = files, exdir = work)
  p <- data.table::fread(file.path(work, files[1]), data.table = FALSE, check.names = FALSE, showProgress = FALSE)
  pm <- as.matrix(p[, -1]); storage.mode(pm) <- "numeric"
  pm <- collapse_rows(pm, sub("\\|.*$", "", p[[1]]))
  s <- data.table::fread(file.path(work, files[2]), data.table = FALSE, check.names = FALSE, showProgress = FALSE)
  sm <- as.matrix(s[, -(1:4)]); storage.mode(sm) <- "numeric"
  site <- sub("^([^_]+)_", "\\1 ", s$NAME)            # "STAT3_Y705y" -> "STAT3 Y705y"
  site <- gsub("([STY][0-9]+)[sty]", "\\1", site)       # drop the lower-case residue suffix
  sm <- collapse_rows(sm, site)
  # the cBioPortal files prefix IDs that start with a digit with "X" (e.g. X11LU013 = patient 11LU013)
  colnames(pm) <- sub("^X(?=[0-9])", "", colnames(pm), perl = TRUE)
  colnames(sm) <- sub("^X(?=[0-9])", "", colnames(sm), perl = TRUE)
  mm <- master[master$patient %in% colnames(pm), ]
  pm <- keep_detected(pm[, mm$patient, drop = FALSE])
  sm <- keep_detected(sm[, intersect(mm$patient, colnames(sm)), drop = FALSE])
  if (!target %in% rownames(pm)) stop("CPTAC: EPB41L5 protein not quantified in >= 50% of tumours.")
  list(cohort = "CPTAC-LUAD", master = mm, prot = pm, phos = sm, epb = pm[target, ], epb_source = "protein")
}
load_cas <- function(prot_xlsx, phos_xlsx, master) {
  p <- as.data.frame(readxl::read_excel(prot_xlsx, sheet = "Table S4B", na = "NA"))
  tcols <- grep("^iBAQ LUAD_[0-9]+T$", names(p), value = TRUE)
  pm <- as.matrix(p[, tcols]); storage.mode(pm) <- "numeric"
  pm[!is.finite(pm) | pm <= 0] <- NA; pm <- log2(pm)
  colnames(pm) <- sub("^iBAQ (LUAD_[0-9]+)T$", "\\1", tcols)
  pm <- collapse_rows(pm, p[["Gene name"]])
  s <- as.data.frame(readxl::read_excel(phos_xlsx, sheet = "Table S5A", na = "NA"))
  scols <- grep("^Intensity LUAD_phos_[0-9]+T$", names(s), value = TRUE)
  sm <- as.matrix(s[, scols]); storage.mode(sm) <- "numeric"
  sm[!is.finite(sm) | sm <= 0] <- NA; sm <- log2(sm)
  sm <- sweep(sm, 2, apply(sm, 2, stats::median, na.rm = TRUE))      # median-centre each sample
  colnames(sm) <- sub("^Intensity LUAD_phos_([0-9]+)T$", "LUAD_\\1", scols)
  gene <- sub(";.*$", "", s[["Gene names"]])
  aa <- if ("Amino acid" %in% names(s)) s[["Amino acid"]] else NA
  pos <- sub(";.*$", "", as.character(s[["Positions.within.proteins"]]))
  sm <- collapse_rows(sm, ifelse(is.na(gene), NA, paste0(gene, " ", ifelse(is.na(aa), "", aa), pos)))
  mm <- master[master$patient %in% colnames(pm), ]
  pm <- keep_detected(pm[, mm$patient, drop = FALSE])
  sm <- keep_detected(sm[, intersect(mm$patient, colnames(sm)), drop = FALSE])
  if (!target %in% rownames(pm)) stop("CAS: EPB41L5 protein not quantified in >= 50% of tumours.")
  list(cohort = "CAS-LUAD", master = mm, prot = pm, phos = sm, epb = pm[target, ], epb_source = "protein")
}

# ---- Statistics ---------------------------------------------------------------------------------
spearman_rows <- function(x, y) {                      # rho of every row of x with y (pairwise complete)
  out <- t(vapply(seq_len(nrow(x)), function(i) {
    ok <- !is.na(x[i, ]) & !is.na(y)
    n <- sum(ok)
    if (n < 10) return(c(NA, NA, n))
    r <- suppressWarnings(stats::cor(x[i, ok], y[ok], method = "spearman"))
    t <- r * sqrt((n - 2) / max(1e-12, 1 - r^2))
    c(r, 2 * stats::pt(-abs(t), n - 2), n)
  }, numeric(3)))
  data.frame(id = rownames(x), rho = out[, 1], p = out[, 2], n = out[, 3], stringsAsFactors = FALSE)
}
hallmark_sets <- function() {
  f <- names(formals(msigdbr::msigdbr))
  h <- if ("collection" %in% f) msigdbr::msigdbr(species = "Homo sapiens", collection = "H")
       else msigdbr::msigdbr(species = "Homo sapiens", category = "H")
  h <- as.data.frame(h)
  lapply(split(h$gene_symbol, h$gs_name), unique)
}
protein_gsea <- function(cd, sets) {
  ct <- spearman_rows(cd$prot[rownames(cd$prot) != target, , drop = FALSE], cd$epb)
  ct <- ct[!is.na(ct$rho), ]
  stats <- ct$rho - stats::median(ct$rho); names(stats) <- ct$id
  stats <- sort(stats + seq_along(stats) * 1e-12, decreasing = TRUE)
  set.seed(gsea_seed)
  res <- suppressWarnings(fgsea::fgseaMultilevel(sets, stats, minSize = 15, maxSize = 500, eps = 0,
                                                 nPermSimple = 10000, nproc = 1))
  res <- as.data.frame(res)
  res$leadingEdge <- vapply(res$leadingEdge, function(v) paste(head(v, 20), collapse = ";"), character(1))
  data.frame(Cohort = cd$cohort, res[, c("pathway", "size", "NES", "pval", "padj", "leadingEdge")])
}
rppa_hallmark <- function(cd, sets) {
  tot <- cd$ann[!cd$ann$modified, ]
  z <- t(apply(cd$prot[tot$id, , drop = FALSE], 1, function(v) (v - mean(v, na.rm = TRUE)) / stats::sd(v, na.rm = TRUE)))
  genes <- strsplit(tot$gene, " ")
  out <- lapply(names(sets), function(s) {
    rows <- which(vapply(genes, function(g) any(g %in% sets[[s]]), logical(1)))
    if (length(rows) < 3) return(NULL)
    sc <- colMeans(z[rows, , drop = FALSE], na.rm = TRUE)
    r <- spearman_rows(matrix(sc, 1, dimnames = list(s, names(sc))), cd$epb)
    data.frame(Cohort = cd$cohort, pathway = s, n_antibodies = length(rows),
               antibodies = paste(tot$antibody[rows], collapse = ";"), rho = r$rho, p = r$p)
  })
  out <- do.call(rbind, out); out$FDR <- stats::p.adjust(out$p, "BH")
  out
}
# TCGA RPPA pathway scores (Akbani et al., Nat Commun 2014, Supplementary Table 13; all 10 scores).
# Score = sum of z-scored positive members - sum of z-scored negative members (antibody names normalised
# to upper-case alphanumerics to match the cBioPortal RPPA labels).
akbani_members <- list(
  "Apoptosis" = c(BAK = 1, BAX = 1, BID = 1, BIM = 1, CASPASE7CLEAVEDD198 = 1, BADPS112 = -1, BCL2 = -1,
                  BCLXL = -1, CIAP = -1),
  "Cell cycle" = c(CDK1 = 1, CYCLINB1 = 1, CYCLIND1 = 1, CYCLINE1 = 1, CYCLINE2 = 1, P27PT157 = 1, P27PT198 = 1,
                   PCNA = 1),
  "DNA damage response" = c(`53BP1` = 1, ATM = 1, BRCA2 = 1, CHK1PS345 = 1, CHK2PT68 = 1, KU80 = 1, MRE11 = 1,
                            P53 = 1, RAD50 = 1, RAD51 = 1, XRCC1 = 1),
  "EMT" = c(FIBRONECTIN = 1, NCADHERIN = 1, COLLAGENVI = 1, CLAUDIN7 = -1, ECADHERIN = -1),
  "PI3K/AKT" = c(AKTPS473 = 1, AKTPT308 = 1, GSK3ALPHABETAPS21S9 = 1, GSK3PS9 = 1, P27PT157 = 1, P27PT198 = 1,
                 PRAS40PT246 = 1, TUBERINPT1462 = 1, INPP4B = -1, PTEN = -1),
  "RAS/MAPK" = c(ARAFPS299 = 1, CJUNPS73 = 1, CRAFPS338 = 1, JNKPT183Y185 = 1, MAPKPT202Y204 = 1, MEK1PS217S221 = 1,
                 P38PT180Y182 = 1, P90RSKPT359S363 = 1, SHCPY317 = 1, YB1PS102 = 1),
  "Hormone receptor" = c(ERALPHA = 1, ERALPHAPS118 = 1, PR = 1),
  "Hormone signaling" = c(AR = 1, INPP4B = 1, GATA3 = 1, BCL2 = 1),
  "RTK" = c(EGFRPY1068 = 1, EGFRPY1173 = 1, HER2PY1248 = 1, HER3PY1298 = 1, SHCPY317 = 1, SRCPY416 = 1, SRCPY527 = 1),
  "TSC/mTOR" = c(`4EBP1PS65` = 1, `4EBP1PT37T46` = 1, `4EBP1PT70` = 1, P70S6KPT389 = 1, MTORPS2448 = 1,
                 S6PS235S236 = 1, S6PS240S244 = 1, RICTORPT1135 = 1))
rppa_pathways <- function(cd) {
  key <- toupper(gsub("[^A-Za-z0-9]", "", cd$ann$antibody))
  z <- t(apply(cd$prot, 1, function(v) (v - mean(v, na.rm = TRUE)) / stats::sd(v, na.rm = TRUE)))
  out <- lapply(names(akbani_members), function(pw) {
    m <- akbani_members[[pw]]
    hit <- match(names(m), key)
    found <- !is.na(hit)
    zz <- z[hit[found], , drop = FALSE] * m[found]
    sc <- colSums(zz, na.rm = TRUE)
    r <- spearman_rows(matrix(sc, 1, dimnames = list(pw, names(sc))), cd$epb)
    data.frame(Cohort = cd$cohort, Pathway = pw, n_members = length(m), n_found = sum(found),
               missing = paste(names(m)[!found], collapse = ";"), rho = r$rho, p = r$p)
  })
  out <- do.call(rbind, out); out$FDR <- stats::p.adjust(out$p, "BH")
  out
}
marker_table <- function(cd) {
  genes <- c(epithelial, mesenchymal)
  if (cd$cohort == "TCGA-LUAD") {
    tot <- cd$ann[!cd$ann$modified, ]
    rows <- lapply(genes, function(g) tot$id[vapply(strsplit(tot$gene, " "), function(v) g %in% v, logical(1))][1])
    ids <- unlist(lapply(rows, function(v) if (length(v)) v else NA))
  } else ids <- ifelse(genes %in% rownames(cd$prot), genes, NA)
  r <- lapply(seq_along(genes), function(i) {
    if (is.na(ids[i])) return(data.frame(rho = NA, p = NA, n = NA))
    spearman_rows(cd$prot[ids[i], , drop = FALSE], cd$epb)[, c("rho", "p", "n")]
  })
  out <- data.frame(Cohort = cd$cohort, Gene = genes, Feature = ids,
                    Class = ifelse(genes %in% epithelial, "Epithelial", "Mesenchymal"), do.call(rbind, r))
  out$FDR <- stats::p.adjust(out$p, "BH")
  out
}
tf_table <- function(cd) {
  out <- lapply(seq_len(nrow(tf_rows)), function(i) {
    tr <- tf_rows[i, ]
    v <- NULL; feat <- NA
    if (cd$cohort == "TCGA-LUAD") {
      if (!is.na(tr$rppa)) { id <- cd$ann$id[cd$ann$antibody == tr$rppa]; if (length(id)) { feat <- id[1]; v <- cd$prot[feat, ] } }
    } else if (is.na(tr$site)) {
      if (tr$gene %in% rownames(cd$prot)) { feat <- tr$gene; v <- cd$prot[feat, ] }
    } else {
      id <- c(paste(tr$gene, tr$site), paste(tr$gene, sub("^[STY]", "", tr$site)))   # CAS sites lack the residue
      id <- id[id %in% rownames(cd$phos)]
      if (length(id)) { feat <- id[1]; v <- cd$phos[feat, ] }
    }
    if (is.null(v)) return(data.frame(Cohort = cd$cohort, Row = tr$label, Feature = NA, rho = NA, p = NA, n = NA))
    v <- v[names(cd$epb)[names(cd$epb) %in% names(v)]]
    r <- spearman_rows(matrix(v, 1, dimnames = list(feat, names(v))), cd$epb[names(v)])
    data.frame(Cohort = cd$cohort, Row = tr$label, Feature = feat, rho = r$rho, p = r$p, n = r$n)
  })
  out <- do.call(rbind, out); out$FDR <- stats::p.adjust(out$p, "BH")
  out
}

analyse <- function(cds, sets) {
  message("Statistics ...")
  a <- do.call(rbind, lapply(cds[-1], function(cd) {
    mr <- setNames(cd$master$mrna, cd$master$patient)[names(cd$epb)]
    r <- spearman_rows(matrix(cd$epb, 1, dimnames = list("EPB41L5", names(cd$epb))), mr)
    data.frame(Cohort = cd$cohort, Patient = names(cd$epb), EPB41L5_mRNA = mr, EPB41L5_protein = cd$epb,
               rho = r$rho, p = r$p)
  }))
  markers <- do.call(rbind, lapply(cds, marker_table))
  gsea <- do.call(rbind, lapply(cds[-1], protein_gsea, sets = sets))
  rppa_h <- rppa_hallmark(cds[[1]], sets)
  rppa_pw <- rppa_pathways(cds[[1]])
  rp <- spearman_rows(cds[[1]]$prot, cds[[1]]$epb)
  rp$FDR <- stats::p.adjust(rp$p, "BH")
  rp$antibody <- cds[[1]]$ann$antibody[match(rp$id, cds[[1]]$ann$id)]
  tfs <- do.call(rbind, lapply(cds, tf_table))
  list(mrna_protein = a, markers = markers, gsea = gsea, rppa_hallmark = rppa_h, rppa_pathways = rppa_pw,
       rppa_all = rp, tf = tfs,
       n = vapply(cds, function(cd) length(cd$epb), integer(1)),
       n_phos = c(NA, vapply(cds[-1], function(cd) ncol(cd$phos), integer(1))))
}

# ---- Figure 7 drawing (183 x 177 mm, Nature Portfolio; all text >= 5 pt) -------------------------
fig_width <- 183
fig_height <- 177
hallmark_names <- c(
  ADIPOGENESIS = "Adipogenesis", ALLOGRAFT_REJECTION = "Allograft rejection", ANDROGEN_RESPONSE = "Androgen response",
  ANGIOGENESIS = "Angiogenesis", APICAL_JUNCTION = "Apical junction", APICAL_SURFACE = "Apical surface",
  APOPTOSIS = "Apoptosis", BILE_ACID_METABOLISM = "Bile acid metabolism",
  CHOLESTEROL_HOMEOSTASIS = "Cholesterol homeostasis", COAGULATION = "Coagulation", COMPLEMENT = "Complement",
  DNA_REPAIR = "DNA repair", E2F_TARGETS = "E2F targets",
  EPITHELIAL_MESENCHYMAL_TRANSITION = "Epithelial–mesenchymal transition",
  ESTROGEN_RESPONSE_EARLY = "Estrogen response (early)", ESTROGEN_RESPONSE_LATE = "Estrogen response (late)",
  FATTY_ACID_METABOLISM = "Fatty acid metabolism", G2M_CHECKPOINT = "G2/M checkpoint", GLYCOLYSIS = "Glycolysis",
  HEDGEHOG_SIGNALING = "Hedgehog signaling", HEME_METABOLISM = "Heme metabolism", HYPOXIA = "Hypoxia",
  IL2_STAT5_SIGNALING = "IL-2–STAT5 signaling", IL6_JAK_STAT3_SIGNALING = "IL-6–JAK–STAT3 signaling",
  INFLAMMATORY_RESPONSE = "Inflammatory response", INTERFERON_ALPHA_RESPONSE = "IFN-α response",
  INTERFERON_GAMMA_RESPONSE = "IFN-γ response", KRAS_SIGNALING_DN = "KRAS signaling (down)",
  KRAS_SIGNALING_UP = "KRAS signaling (up)", MITOTIC_SPINDLE = "Mitotic spindle", MTORC1_SIGNALING = "mTORC1 signaling",
  MYC_TARGETS_V1 = "MYC targets v1", MYC_TARGETS_V2 = "MYC targets v2", MYOGENESIS = "Myogenesis",
  NOTCH_SIGNALING = "Notch signaling", OXIDATIVE_PHOSPHORYLATION = "Oxidative phosphorylation",
  P53_PATHWAY = "p53 pathway", PANCREAS_BETA_CELLS = "Pancreatic β cells", PEROXISOME = "Peroxisome",
  PI3K_AKT_MTOR_SIGNALING = "PI3K–AKT–mTOR signaling", PROTEIN_SECRETION = "Protein secretion",
  REACTIVE_OXYGEN_SPECIES_PATHWAY = "Reactive oxygen species pathway", SPERMATOGENESIS = "Spermatogenesis",
  TGF_BETA_SIGNALING = "TGF-β signaling", TNFA_SIGNALING_VIA_NFKB = "TNF-α signaling via NF-κB",
  UNFOLDED_PROTEIN_RESPONSE = "Unfolded protein response", UV_RESPONSE_DN = "UV response (down)",
  UV_RESPONSE_UP = "UV response (up)", WNT_BETA_CATENIN_SIGNALING = "Wnt–β-catenin signaling",
  XENOBIOTIC_METABOLISM = "Xenobiotic metabolism")
pretty_hallmark <- function(x) unname(hallmark_names[sub("^HALLMARK_", "", x)])

draw_figure <- function(res) {
  grid.newpage()
  ink <- "#202124"; soft <- "#5F6368"; grid_col <- "#ECEEF1"; na_col <- "#C9CDD2"
  short <- c("TCGA", "CPTAC", "CAS")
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
  dot <- function(x, y, r, fill, col = NA) grid.circle(unit(x, "mm"), unit(y, "mm"), unit(r, "mm"),
                                                       gp = gpar(fill = fill, col = col, lwd = max(.3, LWMIN)))
  it_gene <- function(before, gene = target, after = "") bquote(.(before) * italic(.(gene)) * .(after))
  title_gene <- function(before, gene = target, after = "")
    bquote(bold(.(before)) * bolditalic(.(gene)) * bold(.(after)))
  div <- grDevices::colorRampPalette(c(group_colors[["Low"]], "#F7F7F7", group_colors[["High"]]))(101)
  dcol <- function(v, lim) div[1 + round(50 * (pmax(-lim, pmin(lim, v)) / lim + 1))]
  colorbar <- function(x, y, w, lim, title, digits = 1) {
    for (k in seq_along(div)) rect(x + (k - 1) * w / length(div), y, w / length(div) + .02, 1.5, div[k])
    label(sprintf("−%s", format(lim)), x, y - 1.8, 5)
    label("0", x + w / 2, y - 1.8, 5)
    label(sprintf("+%s", format(lim)), x + w, y - 1.8, 5)
    label(title, x + w / 2, y + 3.2, 5.5)
  }
  heat <- function(x0, ytop, vals, fdr, lim, cw = 7.6, rh = 2.5, heads = short) {
    for (j in seq_along(heads)) label(heads[j], x0 + (j - .5) * cw, ytop + 1.6, 5.5, face = "bold")
    for (i in seq_len(nrow(vals))) {
      y <- ytop - i * rh
      for (j in seq_len(ncol(vals))) {
        v <- vals[i, j]
        rect(x0 + (j - 1) * cw, y + .12, cw - .25, rh - .24, if (is.na(v)) na_col else dcol(v, lim))
        if (!is.na(fdr[i, j]) && fdr[i, j] < fdr_cut) dot(x0 + (j - .5) * cw, y + rh / 2, .42, ink)
      }
    }
    ytop - nrow(vals) * rh
  }
  pfmt <- function(p) if (p < .001) "< 0.001" else paste("=", signif(p, 2))
  top <- fig_height - 6

  # ===== a: mRNA vs protein =====
  label("a", 3, top, 8, "left", "bold")
  label(title_gene("", after = " mRNA vs protein"), 8, top, 7, "left")
  mp <- res$mrna_protein; pw <- 24; ph <- 24
  for (k in 1:2) {
    d <- mp[mp$Cohort == cohorts[k + 1] & !is.na(mp$EPB41L5_protein) & !is.na(mp$EPB41L5_mRNA), ]
    px <- 11 + (k - 1) * (pw + 6); py <- top - 10 - ph
    label(sprintf("%s (n = %d)", short[k + 1], nrow(d)), px + pw / 2, py + ph + 2.2, 5.5, face = "bold")
    rect(px, py, pw, ph, "white", "#BDC1C6", .3)
    xr <- range(d$EPB41L5_mRNA); yr <- range(d$EPB41L5_protein)
    sx <- function(v) px + 1 + (pw - 2) * (v - xr[1]) / diff(xr)
    sy <- function(v) py + 1 + (ph - 2) * (v - yr[1]) / diff(yr)
    grid.points(unit(sx(d$EPB41L5_mRNA), "mm"), unit(sy(d$EPB41L5_protein), "mm"), pch = 16,
                size = unit(.6, "mm"), gp = gpar(col = grDevices::adjustcolor(group_colors[["High"]], .5)))
    f <- stats::lm(EPB41L5_protein ~ EPB41L5_mRNA, d); xs <- xr
    line(sx(xs), sy(stats::predict(f, data.frame(EPB41L5_mRNA = xs))), ink, .7)
    label(bquote(rho == .(sprintf("%.2f", d$rho[1])) * ",  " * italic(P) ~ .(pfmt(d$p[1]))), px + pw / 2, py - 2.2, 5)
    if (k == 1) label("Protein (log2)", px - 2.5, py + ph / 2, 5.5, rot = 90)
  }
  label(it_gene("", after = " mRNA"), 11 + pw + 3, top - 10 - ph - 5.6, 5.5)
  a_end <- top - 10 - ph - 7

  # ===== b: marker proteins =====
  bx <- 70
  label("b", bx - 6, top, 8, "left", "bold")
  label("Marker proteins", bx - 1, top, 7, "left", "bold")
  M <- res$markers; genes <- c(epithelial, mesenchymal)
  vals <- sapply(cohorts, function(k) M$rho[M$Cohort == k][match(genes, M$Gene[M$Cohort == k])])
  fdr <- sapply(cohorts, function(k) M$FDR[M$Cohort == k][match(genes, M$Gene[M$Cohort == k])])
  rhb <- 2.6; ytop_b <- top - 9
  b_end <- heat(bx + 12, ytop_b, vals, fdr, 0.6, cw = 7, rh = rhb)
  for (i in seq_along(genes)) label(genes[i], bx + 11, ytop_b - i * rhb + rhb / 2, 5.5, "right", face = "italic")
  for (k in 1:2) {
    y1 <- ytop_b - (k - 1) * 7 * rhb - .3; y0 <- ytop_b - k * 7 * rhb + .3
    rect(bx - .4, y0, 1, y1 - y0, c("#2E7D5B", "#8E5A2B")[k])
    label(c("Epithelial", "Mesenchymal")[k], bx - 2.8, (y0 + y1) / 2, 5.5, rot = 90, face = "bold",
          col = c("#2E7D5B", "#8E5A2B")[k])
  }

  # shared colour key for b and c
  bc <- bx + 12 + 1.5 * 7                                   # centre of the heatmap columns
  colorbar(bc - 17, b_end - 5.5, 20, 0.6, it_gene("ρ with ", after = ""))
  dot(bc + 6, b_end - 5, .42, ink); label("FDR < 0.05", bc + 7.2, b_end - 5, 5, "left")
  label(quote("TCGA: RPPA vs " * italic("EPB41L5") * " mRNA;"), bc, b_end - 9.6, 5, col = soft)
  label(quote("CPTAC, CAS: vs " * italic("EPB41L5") * " protein."), bc, b_end - 12, 5, col = soft)
  b_leg <- b_end - 12

  # ===== c: TFs from Fig. 5d (bubble plot) =====
  ccen <- 144.5; ex <- ccen - 2
  label("c", 108, top, 8, "left", "bold")
  label("Fig. 5d TFs: protein and phosphorylation", 113, top, 7, "left", "bold")
  TT <- res$tf
  rows <- tf_rows$label
  v <- sapply(cohorts, function(k) TT$rho[TT$Cohort == k][match(rows, TT$Row[TT$Cohort == k])])
  f <- sapply(cohorts, function(k) TT$FDR[TT$Cohort == k][match(rows, TT$Row[TT$Cohort == k])])
  pv <- sapply(cohorts, function(k) TT$p[TT$Cohort == k][match(rows, TT$Row[TT$Cohort == k])])
  ytop_e <- top - 9; rhe <- 2.5; gap <- 2; y <- ytop_e; ecw <- 7
  for (j in seq_along(short)) label(short[j], ex + (j - .5) * ecw, ytop_e + 1.6, 5.5, face = "bold")
  for (dname in unique(tf_rows$direction)) {
    ii <- which(tf_rows$direction == dname)
    colr <- if (grepl("^Lower", dname)) group_colors[["Low"]] else group_colors[["High"]]
    for (q in seq_along(ii)) {
      yy <- y - (q - .5) * rhe
      line(c(ex, ex + 3 * ecw), rep(yy, 2), grid_col, .5)
      label(rows[ii[q]], ex - 1, yy, 5.5, "right", face = if (!is.na(tf_rows$site[ii[q]])) "italic" else "plain")
      for (j in 1:3) {
        xx <- ex + (j - .5) * ecw
        if (is.na(v[ii[q], j])) { grid.points(unit(xx, "mm"), unit(yy, "mm"), pch = 4, size = unit(.9, "mm"),
                                               gp = gpar(col = "#BDC1C6", lwd = max(.6, LWMIN))); next }
        r <- .4 + .9 * min(-log10(pv[ii[q], j]), 6) / 6
        dot(xx, yy, r, dcol(v[ii[q], j], .6), if (f[ii[q], j] < fdr_cut) ink else NA)
      }
    }
    y_end <- y - length(ii) * rhe
    rect(ex + 3 * ecw + 1.2, y_end + .3, 1, y - y_end - .6, colr)
    label(if (grepl("^Lower", dname)) "Lower in High" else "Higher in High", ex + 3 * ecw + 4.2, (y + y_end) / 2, 5,
          rot = 90, col = colr)
    y <- y_end - gap
  }
  e_end <- y + gap
  lx0 <- ccen - 16                                          # size key, centred in the column
  label(quote(italic(P)), lx0 - 3, e_end - 3.5, 5.5, "left")
  for (q in 1:3) {
    pq <- c(.05, 1e-3, 1e-6)[q]; r <- .4 + .9 * min(-log10(pq), 6) / 6
    dot(lx0 + 1.5 + (q - 1) * 10, e_end - 3.5, r, "#BDC1C6", NA)
    label(list("0.05", "0.001", quote("" <= 10^-6))[[q]], lx0 + 3.1 + (q - 1) * 10, e_end - 3.5, 5, "left")
  }
  label("Outlined, FDR < 0.05; ×, not quantified; italic, phosphosite.", ccen, e_end - 7.4, 5, col = soft)
  label(quote("TCGA: RPPA vs " * italic("EPB41L5") * " mRNA; CPTAC, CAS: vs " * italic("EPB41L5") * " protein."), ccen, e_end - 9.8, 5, col = soft)

  top2 <- min(a_end, b_leg, e_end - 9.8) - 6
  # ===== e: TCGA RPPA volcano =====
  dx0 <- 114; dw <- 42; dh <- 36; dy0 <- top2 - 9 - dh
  label("e", 101, top2, 8, "left", "bold")
  label("TCGA RPPA: all antibodies", 106, top2, 7, "left", "bold")
  rp <- res$rppa_all[!is.na(res$rppa_all$rho), ]
  xl <- c(-.35, .35); yv <- -log10(rp$FDR); ymax <- max(4, ceiling(max(yv)))
  vx <- function(v) dx0 + dw * (pmax(xl[1], pmin(xl[2], v)) - xl[1]) / diff(xl); vy <- function(v) dy0 + dh * v / ymax
  thr <- vy(-log10(fdr_cut))
  line(c(dx0, dx0 + dw), c(dy0, dy0)); line(c(dx0, dx0), c(dy0, dy0 + dh))
  for (t in c(-.3, -.15, 0, .15, .3)) { line(rep(vx(t), 2), c(dy0, dy0 - .8)); label(format(t), vx(t), dy0 - 2.3, 5) }
  for (t in seq(0, ymax, by = if (ymax > 6) 2 else 1)) { line(c(dx0 - .8, dx0), rep(vy(t), 2)); label(t, dx0 - 1.3, vy(t), 5, "right") }
  line(c(dx0, dx0 + dw), rep(thr, 2), soft, .5, 2)
  label("FDR = 0.05", dx0 + dw - .5, thr + 1, 5, "right", col = soft)
  sig <- rp$FDR < fdr_cut
  o <- order(sig)                                                             # significant points on top
  cols <- ifelse(sig, dcol(rp$rho, .3), "#C4C8CC")
  grid.points(unit(vx(rp$rho[o]), "mm"), unit(vy(yv[o]), "mm"), pch = 21,
              size = unit(ifelse(sig[o], .7 + 1.1 * pmin(yv[o], ymax) / ymax, .7), "mm"),
              gp = gpar(fill = cols[o], col = ifelse(sig[o], "white", NA), lwd = max(.3, LWMIN)))
  label(sprintf("%d lower", sum(sig & rp$rho < 0)), dx0 + 1, dy0 + dh - 1.2, 5.5, "left", "bold", col = group_colors[["Low"]])
  label(sprintf("%d higher", sum(sig & rp$rho > 0)), dx0 + dw - 1, dy0 + dh - 1.2, 5.5, "right", "bold",
        col = group_colors[["High"]])
  label(it_gene("Spearman ρ with ", after = " mRNA"), dx0 + dw / 2, dy0 - 5.2, 5.5)
  label(quote(-log[10] * " FDR"), dx0 - 5.5, dy0 + dh / 2, 5.5, rot = 90)
  key <- c("E-Cadherin", "Claudin-7", "Fibronectin", "STAT3_pY705", "NF-kB-p65_pS536")
  ord <- rp[order(rp$p), ]
  lab <- unique(c(head(ord$antibody[ord$rho > 0 & ord$FDR < fdr_cut], 3), head(ord$antibody[ord$rho < 0 & ord$FDR < fdr_cut], 3), key))
  lab <- rp[rp$antibody %in% lab, ]
  pretty_ab <- function(a) { a <- sub("NF-kB-p65", "NF-κB p65", a); a <- gsub("_p", " p", a); gsub("_", "/", a) }
  for (side in c(1, -1)) {
    L <- lab[sign(lab$rho) == side, ]; if (!nrow(L)) next
    L <- L[order(-log10(L$FDR), decreasing = TRUE), ]
    px <- vx(L$rho); py <- vy(-log10(L$FDR))
    ty <- pmin(py, dy0 + dh - 4)
    for (i in seq_along(ty)[-1]) ty[i] <- min(ty[i], ty[i - 1] - 2.3)
    for (i in rev(seq_along(ty)))                              # keep the lowest labels above the x axis
      ty[i] <- max(ty[i], if (i == length(ty)) dy0 + 2 else ty[i + 1] + 2.3)
    tx <- if (side > 0) pmax(px + 2.5, vx(.2)) else rep(vx(-.11), length(px))
    for (i in seq_len(nrow(L))) {
      line(c(px[i] + .6, tx[i] - .4), c(py[i], ty[i]), "#80868B", .3)
      label(pretty_ab(L$antibody[i]), tx[i], ty[i], 5, "left", face = if (L$antibody[i] %in% key) "bold" else "plain")
    }
  }

  # ===== d: Hallmark at the protein level (dumbbell) =====
  top_c <- top2
  label("d", 3, top_c, 8, "left", "bold")
  label("Hallmark programmes at the protein level", 8, top_c, 7, "left", "bold")
  G <- res$gsea
  pw_all <- unique(G$pathway)
  NES <- sapply(cohorts[-1], function(k) G$NES[G$Cohort == k][match(pw_all, G$pathway[G$Cohort == k])])
  PAD <- sapply(cohorts[-1], function(k) G$padj[G$Cohort == k][match(pw_all, G$pathway[G$Cohort == k])])
  rownames(NES) <- rownames(PAD) <- pw_all
  keep <- rowSums(PAD < fdr_cut, na.rm = TRUE) >= 1
  NES <- NES[keep, , drop = FALSE]; PAD <- PAD[keep, , drop = FALSE]
  o <- order(rowMeans(NES, na.rm = TRUE)); NES <- NES[o, , drop = FALSE]; PAD <- PAD[o, , drop = FALSE]
  both <- rowSums(PAD < fdr_cut & sign(NES) == sign(NES[, 1]), na.rm = TRUE) == 2
  cx <- 46; cw_ <- 46; rhc <- 2.2; ytop_c <- top_c - 11; nlim <- 3.2
  nx <- function(v) cx + cw_ * (pmax(-nlim, pmin(nlim, v)) + nlim) / (2 * nlim)
  c_end <- ytop_c - nrow(NES) * rhc
  # compact key under the title
  ky <- top_c - 4.6; kx <- 8
  grid.points(unit(kx + 1, "mm"), unit(ky, "mm"), pch = 21, size = unit(1.7, "mm"), gp = gpar(fill = "#80868B", col = ink, lwd = max(.5, LWMIN)))
  label("CPTAC", kx + 2.6, ky, 5.5, "left")
  grid.points(unit(kx + 13, "mm"), unit(ky, "mm"), pch = 23, size = unit(1.9, "mm"), gp = gpar(fill = "#80868B", col = ink, lwd = max(.5, LWMIN)))
  label("CAS", kx + 14.6, ky, 5.5, "left")
  grid.points(unit(kx + 23, "mm"), unit(ky, "mm"), pch = 21, size = unit(1.7, "mm"), gp = gpar(fill = "white", col = "#80868B", lwd = max(.5, LWMIN)))
  label("FDR ≥ 0.05", kx + 24.6, ky, 5.5, "left")
  label("Bold, FDR < 0.05 in both", kx + 39, ky, 5.5, "left", col = soft)
  for (t in c(-3, -2, -1, 1, 2, 3)) line(rep(nx(t), 2), c(c_end, ytop_c), grid_col, .6)
  line(rep(nx(0), 2), c(c_end, ytop_c), "#80868B", .5)
  label(it_gene("Lower with ", after = ""), nx(0) - 1.2, ytop_c + 1.8, 5.5, "right", col = group_colors[["Low"]])
  label(it_gene("Higher with ", after = ""), nx(0) + 1.2, ytop_c + 1.8, 5.5, "left", col = group_colors[["High"]])
  shp <- c(21, 23)
  for (i in seq_len(nrow(NES))) {
    yy <- ytop_c - i * rhc + rhc / 2
    label(pretty_hallmark(rownames(NES)[i]), cx - 1, yy, 5.5, "right", face = if (both[i]) "bold" else "plain")
    if (all(!is.na(NES[i, ]))) line(nx(NES[i, ]), rep(yy, 2), "#9AA0A6", .6)
    for (k in 1:2) {
      if (is.na(NES[i, k])) next
      s <- PAD[i, k] < fdr_cut
      fill <- if (!s) "white" else if (NES[i, k] < 0) group_colors[["Low"]] else group_colors[["High"]]
      grid.points(unit(nx(NES[i, k]), "mm"), unit(yy, "mm"), pch = shp[k], size = unit(if (k == 2) 1.9 else 1.7, "mm"),
                  gp = gpar(fill = fill, col = if (s) "white" else "#80868B", lwd = max(.5, LWMIN)))
    }
  }
  line(c(cx, cx + cw_), rep(c_end, 2))
  for (t in -3:3) { line(rep(nx(t), 2), c(c_end, c_end - .8)); label(if (t > 0) paste0("+", t) else t, nx(t), c_end - 2.3, 5) }
  label(it_gene("Protein GSEA NES (ranked by ρ with ", after = " protein)"), cx + cw_ / 2, c_end - 5.2, 5.5)

  # ===== f: TCGA RPPA pathway scores (Akbani 2014) =====
  top_f <- dy0 - 10.5
  label("f", 101, top_f, 8, "left", "bold")
  label("TCGA RPPA: pathway scores (Akbani 2014)", 106, top_f, 7, "left", "bold")
  P <- res$rppa_pathways; P <- P[!is.na(P$rho), ]; P <- P[order(P$rho), ]   # scores with no antibody found are dropped
  fx0 <- 136; fw <- 38; frh <- 2.6; fytop <- top_f - 6; flim <- .3
  fx <- function(v) fx0 + fw * (pmax(-flim, pmin(flim, v)) + flim) / (2 * flim)
  f_end <- fytop - nrow(P) * frh
  line(rep(fx(0), 2), c(f_end, fytop), "#80868B", .5)
  for (i in seq_len(nrow(P))) {
    yy <- fytop - (i - .5) * frh
    s <- P$FDR[i] < fdr_cut
    colr <- if (P$rho[i] < 0) group_colors[["Low"]] else group_colors[["High"]]
    label(P$Pathway[i], fx0 - 1, yy, 5.5, "right", face = if (s) "bold" else "plain")
    line(c(fx(0), fx(P$rho[i])), rep(yy, 2), if (s) colr else "#BDC1C6", 1.4)
    dot(fx(P$rho[i]), yy, .75, if (s) colr else "white", if (s) "white" else "#80868B")
  }
  line(c(fx0, fx0 + fw), rep(f_end, 2))
  for (t in c(-.3, -.15, 0, .15, .3)) { line(rep(fx(t), 2), c(f_end, f_end - .8)); label(format(t), fx(t), f_end - 2.3, 5) }
  label(it_gene("Spearman ρ with ", after = " mRNA"), fx0 + fw / 2, f_end - 5.2, 5.5)
  label("Score: sum of positive minus negative member z-scores; open, FDR ≥ 0.05.",
        fx0 + fw / 2 - 8, f_end - 8.6, 5, col = soft)

  label(sprintf("Tumours of study patients only: TCGA n = %d (RPPA), CPTAC n = %d, CAS n = %d (phosphosites n = %d).",
                res$n[1], res$n[2], res$n[3], res$n_phos[3]), 3, min(c_end - 7, f_end - 8.6) - 5, 5, "left", col = soft)
}

select_inputs <- function() {
  prompts <- c(paste(cohorts, "master CSV"), "TCGA RPPA data_rppa.txt", "CPTAC luad_cptac_2020 TAR.GZ",
               "CAS proteome Excel (Table S4, mmc4)", "CAS phosphoproteome Excel (Table S5, mmc5)")
  paths <- vapply(prompts, function(p) { message("Select ", p); file.choose() }, character(1), USE.NAMES = FALSE)
  out <- if (requireNamespace("rstudioapi", quietly = TRUE) && rstudioapi::isAvailable()) {
    rstudioapi::selectDirectory("Choose Figure 7 output folder")
  } else if (.Platform$OS.type == "windows") {
    utils::choose.dir(caption = "Choose Figure 7 output folder")
  } else readline("Enter Figure 7 output folder path: ")
  if (length(out) != 1L || is.na(out) || !nzchar(out)) stop("No output folder selected.")
  c(paths, out)
}

run <- function(args) {
  if (length(args) != 8L) stop("Provide 3 masters, TCGA RPPA, CPTAC 2020 archive, CAS proteome and phospho Excel, output.")
  out <- args[8L]
  if (!dir.exists(out) && !dir.create(out, recursive = TRUE)) stop("Cannot create output folder.")
  work <- tempfile("luad_fig7_"); dir.create(work)
  on.exit(unlink(work, recursive = TRUE), add = TRUE)
  ms <- Map(read_master, args[1:3], cohorts)
  message("Reading protein data ...")
  cds <- list(load_tcga(args[4L], ms[[1]]), load_cptac(args[5L], ms[[2]], work), load_cas(args[6L], args[7L], ms[[3]]))
  for (cd in cds) message(sprintf("  %-11s %d master tumours with %s data, %d features", cd$cohort,
                                  length(cd$epb), if (cd$cohort == "TCGA-LUAD") "RPPA" else "proteome", nrow(cd$prot)))
  if (length(cds[[1]]$epb) != 357 || nrow(cds[[1]]$prot) != 191)
    warning("The manuscript uses the TCGA PanCancer Atlas RPPA file (cBioPortal luad_tcga_pan_can_atlas_2018/",
            "data_rppa.txt: 357 study tumours, 191 antibodies). The selected RPPA file gives ", length(cds[[1]]$epb),
            " tumours and ", nrow(cds[[1]]$prot), " antibodies - check that the right file was chosen.", call. = FALSE)
  res <- analyse(cds, hallmark_sets())
  w <- function(x, f) write.csv(x, file.path(out, f), row.names = FALSE)
  w(res$mrna_protein, "Figure7_EPB41L5_mRNA_protein.csv")
  w(res$markers, "Figure7_marker_proteins.csv")
  g <- res$gsea; g$Hallmark <- pretty_hallmark(g$pathway); w(g, "Figure7_protein_GSEA_Hallmark.csv")
  h <- res$rppa_hallmark; h$Hallmark <- pretty_hallmark(h$pathway); w(h, "Figure7_TCGA_RPPA_Hallmark_scores.csv")
  w(res$rppa_all, "Figure7_TCGA_RPPA_all_antibodies.csv")
  w(res$rppa_pathways, "Figure7_TCGA_RPPA_pathway_scores_Akbani2014.csv")
  w(res$tf, "Figure7_TF_protein_phosphosite.csv")
  writeLines(c("CAS phosphosite columns 'LUAD_phos_XX' were matched to proteome/RNA patient 'LUAD_XX'.",
               "Check: per-protein Spearman correlation between phosphoprotein (Table S5B) and protein (Table S4B)",
               "intensities is higher for matched IDs than for permuted IDs (median rho ~0.19 vs ~0)."),
             file.path(out, "Figure7_notes.txt"))
  stem <- file.path(out, "Figure7_LUAD_proteome_EPB41L5")
  devs <- list(
    function() if (capabilities("cairo")) cairo_pdf(paste0(stem, ".pdf"), fig_width / 25.4, fig_height / 25.4)
               else pdf(paste0(stem, ".pdf"), fig_width / 25.4, fig_height / 25.4, useDingbats = FALSE),
    function() png(paste0(stem, ".png"), width = fig_width, height = fig_height, units = "mm", res = 600, bg = "white"))
  for (open_device in devs) { open_device(); tryCatch(draw_figure(res), finally = dev.off()) }
  message("Saved in: ", normalizePath(out))
  invisible(res)
}

if (!exists("FIG7_NO_RUN")) {
  args <- commandArgs(trailingOnly = TRUE)
  run(if (interactive() && !length(args)) select_inputs() else args)
}
