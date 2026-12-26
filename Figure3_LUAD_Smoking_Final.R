# RStudio: Source, then choose the inputs in the order printed in the console.
# CLI: Rscript Figure3_LUAD_Somatic_Combined.R TCGA CPTAC CAS ONCOSG TCGA_WXS TCGA_LIST CPTAC_ZIP CAS_TAR ONCOSG_TAR OUTPUT
#
# Outputs (in OUTPUT):
#   Figure3_LUAD_Somatic_Combined.pdf/.png         one 183 x 245 mm figure (Nature Portfolio double column,
#                                                  all text >= 5 pt): a-d oncoplots + Age/Stage/Sex/Smoking
#                                                  tracks, e Low-High heatmap, f alteration x clinical dots
#   Figure3_LUAD_Somatic_With_Frequency_Stats.csv  per-gene Low vs High frequencies
#   Figure3_LUAD_Clinical_Association_Stats.csv    every alteration x feature Fisher test (panel f)
#   Figure3_LUAD_Clinical_Columns_Used.csv         which master column fed each clinical track
#   Figure3_LUAD_Somatic_Sample_Audit.csv          all master samples, profiling flag, normalized clinical values
library(grid)

# AACR: minimum line thickness 0.5 pt. R grid lwd 1 = 1/96 in = 0.75 pt,
# so 0.5 pt = 0.667. Clamped inside the drawing helpers: no coordinate changes.
LWMIN <- 0.67

cohorts <- c("TCGA-LUAD", "CPTAC-LUAD", "CAS-LUAD", "OncoSG-LUAD")
genes <- c("EGFR", "KRAS", "TP53", "STK11", "KEAP1", "NF1", "BRAF", "MET",
           "ERBB2", "RB1", "SMARCA4", "EPB41L5")
# AACR: avoid red+green, and blue vs purple collided under deuteranopia (dE 8.9).
# Splice-site teal-green -> amber, Multiple purple -> black; worst pairwise dE now 18.6.
variant_colors <- c("#F0F1F3", "#3678A6", "#B94543", "#E69F00", "#AD6A27", "#000000")
variant_labels <- c("No included variant", "Missense", "Truncating", "Splice-site",
                    "Other coding", "Multiple classes")
group_colors <- c(Low = "#356D9A", High = "#BC492B")
classes <- list(
  Missense = c("missense_mutation", "missense_variant"),
  Truncating = c("nonsense_mutation", "stop_gained", "frame_shift_ins",
                 "frame_shift_del", "frameshift_variant"),
  Splice = c("splice_site", "splice_acceptor_variant", "splice_donor_variant"),
  Other = c("in_frame_ins", "in_frame_del", "inframe_insertion", "inframe_deletion",
            "protein_altering_variant", "translation_start_site", "start_lost",
            "stop_lost", "nonstop_mutation")
)
class_map <- setNames(rep(seq_along(classes), lengths(classes)), unlist(classes, use.names = FALSE))

# ---- Clinical annotation settings ------------------------------------------
# Master columns are matched case-insensitively, first hit wins. If a cohort's
# master uses another name, add it here; the console and
# Figure3_LUAD_Clinical_Columns_Used.csv show what was picked.
clinical_candidates <- list(
  Age = c("AGE", "age_at_index.demographic", "age_at_index", "age_at_initial_pathologic_diagnosis", "age_at_diagnosis",
          "AGE_AT_DIAGNOSIS", "DIAGNOSIS_AGE", "Age_years"),
  Stage = c("TUMOR_STAGE", "GDC_AJCC_stage_I_IV", "GDC_AJCC_pathologic_stage",
            "ajcc_pathologic_stage.diagnoses", "ajcc_pathologic_stage", "ajcc_pathologic_tumor_stage",
            "AJCC_PATHOLOGIC_TUMOR_STAGE", "PATHOLOGIC_STAGE", "pathologic_stage", "STAGE",
            "tumor_stage", "CLINICAL_STAGE"),
  Sex = c("SEX", "gender.demographic", "gender", "GENDER"),
  Smoking = c("SMOKING_STATUS", "GDC_smoking_ever_never", "GDC_tobacco_smoking_status", "tobacco_smoking_history", "TOBACCO_SMOKING_HISTORY",
              "tobacco_smoking_history_indicator", "SMOKING_HISTORY", "SMOKING", "SMOKER")
)
age_cutoff <- 65   # Age split for the association panel (<65 vs >=65)
age_range <- c(30, 90)
age_palette <- grDevices::colorRampPalette(c("#EAF3E6", "#2E7D4F"))(diff(age_range) + 1)
stage_colors <- c(I = "#E6DCEE", II = "#C59BCB", III = "#B14A8C", IV = "#6E1745")
sex_colors <- c(Male = "#6F9BC6", Female = "#F1C1C8")
smoking_colors <- c(No = "#D9EDD5", Yes = "#5E6870")
na_color <- "#BDBDBD"
track_names <- c("Age", "Stage", "Sex", "Smoking")

select_inputs <- function() {
  prompts <- c(paste(cohorts, "master CSV"), "TCGA somatic mutation TSV or TSV.GZ",
               "TCGA profiled sample list (the pasted .md or .txt file)",
               "CPTAC study ZIP", "CAS study TAR.GZ", "OncoSG study TAR.GZ")
  paths <- vapply(prompts, function(prompt) {
    message("Select ", prompt)
    file.choose()
  }, character(1), USE.NAMES = FALSE)
  out <- if (requireNamespace("rstudioapi", quietly = TRUE) && rstudioapi::isAvailable()) {
    rstudioapi::selectDirectory("Choose Figure 3 output folder")
  } else if (.Platform$OS.type == "windows") {
    utils::choose.dir(caption = "Choose Figure 3 output folder")
  } else readline("Enter Figure 3 output folder path: ")
  if (length(out) != 1L || is.na(out) || !nzchar(out)) stop("No output folder selected.")
  c(paths, out)
}

read_tsv <- function(path) {
  read.delim(path, check.names = FALSE, colClasses = "character", quote = "",
             comment.char = "#", na.strings = "", fill = FALSE)
}

read_case_list <- function(path) {
  line <- grep("^case_list_ids:", readLines(path, warn = FALSE), value = TRUE)
  if (length(line) != 1L) stop("Invalid mutation case list: ", path)
  unique(strsplit(trimws(sub("^case_list_ids:", "", line)), "[[:space:]]+")[[1L]])
}

extract_study <- function(archive, root, folder, is_zip = FALSE) {
  members <- paste0(root, "/", c("data_mutations.txt", "case_lists/cases_sequenced.txt",
                                if (is_zip) "data_gene_panel_matrix.txt"))
  inventory <- if (is_zip) unzip(archive, list = TRUE)$Name else untar(archive, list = TRUE)
  if (!all(members %in% inventory)) stop("Expected mutation files missing in ", archive)
  if (is_zip) unzip(archive, files = members, exdir = folder)
  else untar(archive, files = members, exdir = folder)
  paths <- file.path(folder, members)
  if (!all(file.exists(paths))) stop("Could not extract mutation files from ", archive)
  paths
}

# ---- Clinical normalisation -------------------------------------------------
blank_to_na <- function(x) {
  x <- trimws(x)
  x[x %in% c("", "NA", "N/A", "NaN") | grepl("^\\[|not available|not reported|unknown|discrepan",
                                             x, ignore.case = TRUE)] <- NA
  x
}
norm_age <- function(x) {
  a <- suppressWarnings(as.numeric(gsub("[^0-9.]", "", blank_to_na(x))))
  if (sum(!is.na(a)) && median(a, na.rm = TRUE) > 150) a <- a / 365.25  # given in days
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
smoking_definition <- c(
  "TCGA-LUAD" = "Smoking status: No = never; Yes = ever (current or former)",
  "CPTAC-LUAD" = "Smoking status: No = never; Yes = ever (current or former)",
  "CAS-LUAD" = "Smoking status: No = non-smoker; Yes = smoker (as reported)",
  "OncoSG-LUAD" = "Smoking status: No vs Yes (as reported)"
)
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
read_clinical <- function(master, cohort) {
  lower <- tolower(names(master))
  used <- vapply(names(clinical_candidates), function(v) {
    if (v == "Smoking") {
      field <- if (cohort %in% c("TCGA-LUAD", "CPTAC-LUAD")) "GDC_smoking_ever_never" else "SMOKING_STATUS"
      if (!field %in% names(master))
        stop(cohort, ": select a master containing ", field)
      return(field)
    }
    hit <- match(tolower(clinical_candidates[[v]]), lower)
    hit <- hit[!is.na(hit)]
    if (length(hit)) names(master)[hit[1L]] else NA_character_
  }, character(1))
  get <- function(v) if (is.na(used[[v]])) rep(NA_character_, nrow(master)) else master[[used[[v]]]]
  clin <- data.frame(
    Age = norm_age(get("Age")), Stage = norm_stage(get("Stage")),
    Sex = norm_sex(get("Sex")),
    Smoking = norm_smoking(get("Smoking"), cohort),
    stringsAsFactors = FALSE)
  report <- data.frame(Cohort = cohort, Track = names(used), Master_column = unname(used),
                       N_master = nrow(master),
                       N_available = vapply(clin, function(v) sum(!is.na(v)), integer(1)),
                       row.names = NULL)
  for (k in seq_len(nrow(report))) {
    message(sprintf("  %-11s %-8s <- %-32s %d/%d non-missing", cohort, report$Track[k],
                    ifelse(is.na(report$Master_column[k]), "(no matching column)",
                           report$Master_column[k]), report$N_available[k], report$N_master[k]))
  }
  list(clin = clin, report = report)
}

make_panel <- function(master_file, mutation_file, coverage, cohort) {
  master <- read.csv(master_file, check.names = FALSE, colClasses = "character")
  required <- c("Cohort", "Patient_ID", "RNA_Sample_ID", "EPB41L5_group")
  if (!all(required %in% names(master)) || !nrow(master) ||
      !all(master$Cohort %in% cohort) || anyDuplicated(master$Patient_ID) ||
      anyDuplicated(master$RNA_Sample_ID) || anyNA(master$Patient_ID) ||
      anyNA(master$RNA_Sample_ID) || any(!nzchar(master$Patient_ID)) ||
      any(!nzchar(master$RNA_Sample_ID)) || !all(master$EPB41L5_group %in% names(group_colors))) {
    stop(cohort, ": invalid master or duplicate patient/sample IDs.")
  }
  clinical <- read_clinical(master, cohort)
  mut <- read_tsv(mutation_file)
  cols <- if (cohort == "TCGA-LUAD") c("sample", "gene", "effect")
          else c("Tumor_Sample_Barcode", "Hugo_Symbol", "Variant_Classification")
  if (!all(cols %in% names(mut))) stop(cohort, ": mutation file schema mismatch.")
  eligible <- master$RNA_Sample_ID %in% coverage
  data <- master[eligible, required, drop = FALSE]
  clin <- clinical$clin[eligible, , drop = FALSE]
  n <- table(factor(data$EPB41L5_group, levels = names(group_colors)))
  if (any(n == 0L)) stop(cohort, ": an expression group has no profiled samples.")
  observed <- unique(mut[[cols[1L]]])
  selected <- mut[[cols[1L]]] %in% data$RNA_Sample_ID & mut[[cols[2L]]] %in% genes
  mut <- mut[selected, cols, drop = FALSE]
  names(mut) <- c("Sample", "Gene", "Effect")
  by_cell <- split(tolower(mut$Effect), interaction(mut$Gene, mut$Sample, drop = TRUE))
  matrix <- matrix(0L, length(genes), nrow(data), dimnames = list(genes, data$RNA_Sample_ID))
  for (key in names(by_cell)) {
    key_parts <- strsplit(key, ".", fixed = TRUE)[[1L]]
    effects <- unlist(strsplit(by_cell[[key]], "[&;,]"), use.names = FALSE)
    codes <- unique(unname(class_map[effects]))
    codes <- codes[!is.na(codes)]
    if (length(codes)) matrix[key_parts[1L], key_parts[2L]] <- if (length(codes) > 1L) 5L else codes[1L]
  }
  # Low then High; within each group order by mutation presence in gene order.
  order_keys <- lapply(seq_along(genes), function(i) matrix[i, ] == 0L)
  idx <- do.call(order, c(list(data$EPB41L5_group != "Low"), order_keys,
                         list(data$RNA_Sample_ID, method = "radix")))
  matrix <- matrix[, idx, drop = FALSE]
  group <- data$EPB41L5_group[idx]
  clin <- clin[idx, , drop = FALSE]
  is_low <- group == "Low"
  low_mut <- rowSums(matrix[, is_low, drop = FALSE] > 0L)
  high_mut <- rowSums(matrix[, !is_low, drop = FALSE] > 0L)
  p <- vapply(seq_along(genes), function(i) {
    fisher.test(matrix(c(low_mut[i], n[1L] - low_mut[i],
                         high_mut[i], n[2L] - high_mut[i]), nrow = 2L))$p.value
  }, numeric(1))
  freqs <- data.frame(
    Cohort = cohort, Gene = genes, Low_N = as.integer(n[1L]), High_N = as.integer(n[2L]),
    Low_mutated = low_mut, High_mutated = high_mut,
    Low_fraction = low_mut / as.integer(n[1L]), High_fraction = high_mut / as.integer(n[2L]),
    Difference_pp = 100 * (low_mut / as.integer(n[1L]) - high_mut / as.integer(n[2L])),
    Fisher_P = p, BH_FDR = p.adjust(p, method = "BH"), row.names = NULL
  )
  audit <- transform(master[, required], Mutation_profiled = eligible,
                     Any_source_variant_record = RNA_Sample_ID %in% observed)
  audit <- cbind(audit, setNames(clinical$clin, paste0("Clinical_", names(clinical$clin))))
  list(matrix = matrix, n = n, freqs = freqs, audit = audit, cohort = cohort,
       group = group, clin = clin, clinical_report = clinical$report)
}

# ---- Fig. 1e-style association ---------------------------------------------
association_features <- function(r) {
  clin <- r$clin
  ge <- !is.na(clin$Age) & clin$Age >= age_cutoff
  age_levels <- c(paste0("<", age_cutoff), paste0(">=", age_cutoff))
  list(
    Age = factor(ifelse(is.na(clin$Age), NA, ifelse(ge, age_levels[2L], age_levels[1L])),
                 levels = age_levels),
    Sex = factor(clin$Sex, levels = c("Female", "Male")),
    Smoking = factor(clin$Smoking, levels = c("No", "Yes")),
    Stage = factor(ifelse(is.na(clin$Stage), NA, ifelse(clin$Stage == "I", "I", "II-IV")),
                   levels = c("I", "II-IV"))
  )
}
association_tests <- function(r) {
  features <- association_features(r)
  alterations <- c(list(`EPB41L5-High` = r$group == "High"),
                   setNames(lapply(genes, function(g) r$matrix[g, ] > 0L), genes))
  rows <- list()
  for (a in names(alterations)) for (f in names(features)) {
    alt <- alterations[[a]]
    feat <- features[[f]]
    lv <- levels(feat)
    ok <- !is.na(feat)
    nA <- sum(ok & feat == lv[1L]); nB <- sum(ok & feat == lv[2L])
    mA <- sum(alt & ok & feat == lv[1L]); mB <- sum(alt & ok & feat == lv[2L])
    testable <- nA > 0L && nB > 0L && (mA + mB) > 0L && (mA + mB) < (nA + nB)
    ft <- if (testable) fisher.test(matrix(c(mB, nB - mB, mA, nA - mA), 2L)) else NULL
    fA <- if (nA) mA / nA else NA_real_
    fB <- if (nB) mB / nB else NA_real_
    enriched <- if (!testable || isTRUE(fA == fB)) NA_character_ else if (fB > fA) lv[2L] else lv[1L]
    rows[[length(rows) + 1L]] <- data.frame(
      Cohort = r$cohort, Alteration = a, Feature = f, Level_A = lv[1L], Level_B = lv[2L],
      N_A = nA, N_B = nB, Altered_A = mA, Altered_B = mB, Fraction_A = fA, Fraction_B = fB,
      Enriched_level = enriched,
      Odds_ratio_B_vs_A = if (testable) unname(ft$estimate) else NA_real_,
      Fisher_P = if (testable) ft$p.value else NA_real_, stringsAsFactors = FALSE)
  }
  out <- do.call(rbind, rows)
  out$BH_FDR <- p.adjust(out$Fisher_P, method = "BH")  # NA tests are excluded from n
  out$Feature_definition <- c(
    Age = sprintf("Age at diagnosis, <%d vs >=%d years", age_cutoff, age_cutoff),
    Sex = "Female vs Male", Smoking = smoking_definition[[r$cohort]],
    Stage = "Pathologic stage I vs II-IV"
  )[out$Feature]
  out
}

# ---- Combined figure (183 x 245 mm; Nature Portfolio double column) ---------
# All text is 5-8 pt: body 5.5 pt, panel titles 7 pt, panel letters 8 pt bold.
fig_width <- 183
fig_height <- 245

draw_figure <- function(results, assoc) {
  grid.newpage()
  label <- function(s, x, y, size = 5.5, just = "centre", face = "plain", rot = 0,
                    col = "#202124") {
    grid.text(s, unit(x, "mm"), unit(y, "mm"), just = just, rot = rot,
              gp = gpar(fontsize = max(size, 5), fontfamily = "sans", fontface = face, col = col))
  }
  rect <- function(x, y, w, h, fill) {
    grid.rect(unit(x, "mm"), unit(y, "mm"), unit(w, "mm"), unit(h, "mm"),
              just = c("left", "bottom"), gp = gpar(fill = fill, col = NA))
  }
  dot <- function(x, y, r, fill) {
    grid.circle(unit(x, "mm"), unit(y, "mm"), unit(r, "mm"), gp = gpar(fill = fill, col = NA))
  }
  track_fill <- function(clin, track) {
    v <- clin[[track]]
    out <- switch(track,
      Age = age_palette[pmin(length(age_palette),
                             pmax(1L, round(v) - age_range[1L] + 1L))],
      Stage = unname(stage_colors[v]), Sex = unname(sex_colors[v]),
      Smoking = unname(smoking_colors[v]))
    out[is.na(v) | is.na(out)] <- na_color
    out
  }

  # ---- a-d: oncoplots with clinical tracks ----
  row_height <- 2.6
  track_h <- 1.7
  track_step <- 2.05
  for (i in seq_along(results)) {
    r <- results[[i]]
    x <- c(19, 111)[(i - 1L) %% 2L + 1L]
    top <- if (i <= 2L) 232 else 178
    width <- 60
    m <- r$matrix
    dx <- width / ncol(m)
    cell_x <- x + (seq_len(ncol(m)) - 1L) * dx
    label(letters[i], x - 13, top + 10, 8, "left", "bold")
    label(r$cohort, x, top + 10, 7, "left", "bold")
    left_width <- width * r$n[1L] / sum(r$n)
    label(sprintf("Low (%d)", r$n[1L]), x + left_width / 2, top + 4.9)
    label(sprintf("High (%d)", r$n[2L]), x + (width + left_width) / 2, top + 4.9)
    rect(x, top + 1, left_width, 1, group_colors["Low"])
    rect(x + left_width, top + 1, width - left_width, 1, group_colors["High"])
    for (j in seq_along(genes)) {
      y <- top - j * row_height
      rect(cell_x, y, dx, row_height, variant_colors[m[j, ] + 1L])
      label(genes[j], x - 1.3, y + row_height / 2, 5.5, "right", "italic")
      label(sprintf("%.0f%%", 100 * mean(m[j, ] != 0L)),
            x + width + 1.6, y + row_height / 2, 5.5, "left")
    }
    track_top <- top - length(genes) * row_height - 1.2
    for (k in seq_along(track_names)) {
      y <- track_top - k * track_step
      rect(cell_x, y, dx, track_h, track_fill(r$clin, track_names[k]))
      label(track_names[k], x - 1.3, y + track_h / 2, 5.5, "right")
      avail <- mean(!is.na(r$clin[[track_names[k]]]))
      if (avail < 1) label(sprintf("%.0f%% NA", 100 * (1 - avail)), x + width + 1.6,
                           y + track_h / 2, 5, "left")
    }
    bottom <- track_top - length(track_names) * track_step
    rect(x + left_width - .11, bottom, .22, top + 2 - bottom, "white")
  }

  # ---- legends for a-d ----
  for (i in seq_along(variant_labels)) {
    x <- c(33, 78, 118)[(i - 1L) %% 3L + 1L]
    y <- if (i <= 3L) 131 else 126.5
    rect(x, y - .75, 3.5, 1.5, variant_colors[i])
    label(variant_labels[i], x + 4.6, y, 5.5, "left")
  }
  key <- function(x, y, fill, text) {
    rect(x, y - .75, 3, 1.5, fill)
    label(text, x + 3.8, y, 5.5, "left")
    x + 3.8 + 1.25 * nchar(text) + 2.5
  }
  y <- 120
  label("Stage", 19, y, 5.5, "left", "bold")
  xx <- 30
  for (s in names(stage_colors)) xx <- key(xx, y, stage_colors[[s]], s)
  label("Sex", xx + 3, y, 5.5, "left", "bold")
  xx <- xx + 10
  for (s in names(sex_colors)) xx <- key(xx, y, sex_colors[[s]], s)
  label("Smoking status", xx + 3, y, 5.5, "left", "bold")
  xx <- xx + 21
  for (s in names(smoking_colors)) xx <- key(xx, y, smoking_colors[[s]], s)
  key(xx + 3, y, na_color, "Unknown")
  y <- 114.5
  label("Age (years)", 19, y, 5.5, "left", "bold")
  for (j in seq_along(age_palette)) {
    rect(33 + (j - 1L) * 30 / length(age_palette), y - .75,
         30 / length(age_palette) + .02, 1.5, age_palette[j])
  }
  label(as.character(age_range[1L]), 33, y - 2.5, 5)
  label(as.character(age_range[2L]), 63, y - 2.5, 5)

  label("Smoking status (No / Yes): TCGA and CPTAC, never / ever; CAS, non-smoker / smoker; OncoSG, no / yes as reported.", 19, 109.5, 5.5, "left")

  # ---- e: Low minus High heatmap (one scale for all cohorts) ----
  e_top <- 105
  delta <- do.call(rbind, lapply(results, function(r) r$freqs$Difference_pp))
  stopifnot(ncol(delta) == length(genes), all(is.finite(delta)))
  limit <- max(1, ceiling(max(abs(delta)) / 5) * 5)
  palette <- grDevices::colorRampPalette(c("#D69074", "#FAFAFA", "#8FB5D0"))(101)
  color_index <- 1L + round(50 * (delta / limit + 1))
  label("e", 6, e_top, 8, "left", "bold")
  label("Mutation frequency difference (Low minus High, percentage points)", 19, e_top, 7,
        "left", "bold")
  cell_width <- 12
  for (j in seq_along(genes)) {
    label(genes[j], 28 + (j - 0.5) * cell_width, e_top - 5.5, 5.5, face = "italic")
  }
  for (i in seq_along(results)) {
    y <- e_top - 10.5 - (i - 1L) * 4.6
    label(results[[i]]$cohort, 6, y, 5.5, "left")
    for (j in seq_along(genes)) {
      x <- 28 + (j - 1L) * cell_width
      rect(x, y - 2.1, cell_width - .25, 4.2, palette[color_index[i, j]])
      value <- round(delta[i, j], 1)
      q <- results[[i]]$freqs$BH_FDR[j]
      text <- if (value == 0) "0.0" else sprintf("%+.1f", value)
      if (is.finite(q) && q < .05) text <- paste0(text, "*")
      label(text, x + cell_width / 2, y, 5.5)
    }
  }
  bar_y <- e_top - 10.5 - 3 * 4.6 - 6.5
  for (j in seq_along(palette)) {
    rect(28 + (j - 1L) * 42 / length(palette), bar_y,
         42 / length(palette) + .02, 1.6, palette[j])
  }
  label(sprintf("−%d", limit), 28, bar_y - 2, 5.5)
  label("0", 49, bar_y - 2, 5.5)
  label(sprintf("+%d", limit), 70, bar_y - 2, 5.5)
  label("Higher in High", 28, bar_y + 3.3, 5, "left", col = "#5F6368")
  label("Higher in Low", 70, bar_y + 3.3, 5, "right", col = "#5F6368")
  label("* BH FDR < 0.05 (within cohort)", 86, bar_y + 0.8, 5.5, "left")

  # ---- f: Chen et al. 2020 Fig. 1e-style alteration x clinical feature ----
  f_top <- 64
  alts <- c("EPB41L5-High", genes)
  feats <- c("Age", "Sex", "Smoking", "Stage")
  cell <- 2.7
  feat_gap <- 1.0
  panel_w <- length(alts) * cell + 0.9
  x0 <- 27
  panel_gap <- 3.2
  label("f", 6, f_top, 8, "left", "bold")
  label("Alteration enrichment by clinical feature (two-sided Fisher's exact test)",
        19, f_top, 7, "left", "bold")
  grid_top <- f_top - 8
  row_y <- numeric(0)
  y <- grid_top
  for (f in seq_along(feats)) {
    row_y <- c(row_y, y - cell / 2, y - 1.5 * cell)
    y <- y - 2 * cell - feat_gap
  }
  pretty <- function(s) sub("II-IV", "II–IV", sub("^>=", "≥", s), fixed = TRUE)
  first <- assoc[assoc$Cohort == assoc$Cohort[1L], ]
  for (f in seq_along(feats)) {
    lv <- unlist(first[first$Feature == feats[f], c("Level_A", "Level_B")][1L, ])
    label(feats[f], 6, mean(row_y[2 * f - 1:0]), 5.5, "left", "bold")
    label(pretty(lv[1L]), x0 - 1.5, row_y[2 * f - 1L], 5.5, "right")
    label(pretty(lv[2L]), x0 - 1.5, row_y[2 * f], 5.5, "right")
  }
  for (i in seq_along(cohorts)) {
    a <- assoc[assoc$Cohort == cohorts[i], ]
    px <- x0 + (i - 1L) * (panel_w + panel_gap)
    label(cohorts[i], px + panel_w / 2, grid_top + 2.6, 6, face = "bold")
    for (j in seq_along(alts)) {
      cx <- px + (j - 0.5) * cell + if (j > 1L) 0.9 else 0
      label(alts[j], cx, row_y[length(row_y)] - cell, 5.5, "right",
            if (j > 1L) "italic" else "plain", rot = 90,
            col = if (j == 1L) group_colors[["High"]] else "#202124")
      for (f in seq_along(feats)) {
        rec <- a[a$Alteration == alts[j] & a$Feature == feats[f], ]
        for (k in 1:2) {
          level <- c(rec$Level_A, rec$Level_B)[k]
          hit <- !is.na(rec$Enriched_level) && rec$Enriched_level == level
          q <- rec$BH_FDR; p <- rec$Fisher_P
          fill <- if (hit && !is.na(q) && q < 0.05) "#D7301F"
                  else if (hit && !is.na(p) && p < 0.05) "#F4A582"
                  else "#E3E7EC"
          dot(cx, row_y[2 * f - 2L + k], if (fill == "#E3E7EC") 0.75 else 1.05, fill)
        }
      }
    }
  }
  ly <- 4
  legend <- list(c("#D7301F", "BH FDR < 0.05 (within cohort)"),
                 c("#F4A582", "Nominal P < 0.05"),
                 c("#E3E7EC", "NS or not tested"))
  lx <- c(27, 64, 92)
  for (k in seq_along(legend)) {
    dot(lx[k], ly, 1.05, legend[[k]][1L])
    label(legend[[k]][2L], lx[k] + 2, ly, 5.5, "left")
  }
  label("Coloured dot: level in which the alteration is more frequent", 117, ly, 5,
        "left", col = "#5F6368")
}

run <- function(args) {
  if (length(args) != 10L) stop("Provide four masters, five mutation inputs and an output folder.")
  out <- args[10L]
  if (!dir.exists(out) && !dir.create(out, recursive = TRUE)) stop("Cannot create output folder.")
  work <- tempfile("luad_somatic_")
  dir.create(work)
  on.exit(unlink(work, recursive = TRUE), add = TRUE)
  tcga_ids <- trimws(readLines(args[6L], warn = FALSE, encoding = "UTF-8"))
  tcga_ids <- unique(tcga_ids[grepl("^TCGA-[A-Z0-9-]+$", tcga_ids)])
  if (!length(tcga_ids)) stop("No TCGA sample IDs in the selected text list.")
  cptac <- extract_study(args[7L], "luad_cptac_gdc", work, is_zip = TRUE)
  cas <- extract_study(args[8L], "luad_cas_2020", work)
  oncosg <- extract_study(args[9L], "luad_oncosg_2020", work)
  panels <- read_tsv(cptac[3L])
  stopifnot(all(c("SAMPLE_ID", "mutations") %in% names(panels)))
  cptac_cases <- read_case_list(cptac[2L])
  cptac_wxs <- unique(panels$SAMPLE_ID[panels$mutations %in% "WXS"])
  if (!setequal(cptac_cases, cptac_wxs)) warning("CPTAC coverage lists differ; using their intersection.")
  coverage <- list(tcga_ids, intersect(cptac_cases, cptac_wxs),
                   read_case_list(cas[2L]), read_case_list(oncosg[2L]))
  message("Clinical columns picked from each master:")
  results <- Map(make_panel, args[1:4], c(args[5L], cptac[1L], cas[1L], oncosg[1L]),
                 coverage, cohorts)
  write.csv(do.call(rbind, lapply(results, "[[", "freqs")),
            file.path(out, "Figure3_LUAD_Somatic_With_Frequency_Stats.csv"), row.names = FALSE)
  write.csv(do.call(rbind, lapply(results, "[[", "audit")),
            file.path(out, "Figure3_LUAD_Somatic_Sample_Audit.csv"), row.names = FALSE)
  write.csv(do.call(rbind, lapply(results, "[[", "clinical_report")),
            file.path(out, "Figure3_LUAD_Clinical_Columns_Used.csv"), row.names = FALSE)
  assoc <- do.call(rbind, lapply(results, association_tests))
  write.csv(assoc, file.path(out, "Figure3_LUAD_Clinical_Association_Stats.csv"),
            row.names = FALSE)
  save_plot <- function(stem, height, draw) {
    pdf_dev <- function() {
      if (capabilities("cairo")) cairo_pdf(paste0(stem, ".pdf"), fig_width / 25.4, height / 25.4)
      else pdf(paste0(stem, ".pdf"), fig_width / 25.4, height / 25.4, useDingbats = FALSE)
    }
    png_dev <- function() png(paste0(stem, ".png"), width = fig_width, height = height,
                              units = "mm", res = 600, bg = "white")
    for (open_device in list(pdf_dev, png_dev)) {
      open_device()
      tryCatch(draw(), finally = dev.off())
    }
  }
  save_plot(file.path(out, "Figure3_LUAD_Somatic_Combined"), fig_height,
            function() draw_figure(results, assoc))
  for (r in results) message(r$cohort, ": Low ", r$n[1L], ", High ", r$n[2L])
  message("Saved in: ", normalizePath(out))
}
args <- commandArgs(trailingOnly = TRUE)
run(if (interactive() && !length(args)) select_inputs() else args)
