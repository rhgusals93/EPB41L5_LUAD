# EPB41L5 LUAD — Cancer Research Communications figure pipeline

All scripts are the AACR-edited versions. Changes vs the JAMA versions: line widths
raised to the 0.5 pt minimum, decorative background shading and gridlines removed,
the oncoprint palette made colour-vision safe. **No coordinate, statistic or panel
layout was changed.** eFigure1 is unchanged from your original (it already passed).

Verified: all 8 analysis scripts and the composite were run end to end on the real
data; outputs matched the originals except for the intended changes.

## Step 1 — run the analysis scripts

Each can be sourced in RStudio (file pickers) or run from the command line.
Argument order is in each script's header. `OUT` is one shared output folder.

| Script | CLI arguments after the script name |
|---|---|
| `LUAD_EPB41L5_4cohort_KM_ROC_Nature_Final.R` | TCGA CPTAC CAS OncoSG OUT |
| `LUAD_EPB41L5_4cohort_Cox_Forest_Stage_I_vs_II_IV.R` | TCGA CPTAC CAS OncoSG OUT |
| `Figure3_LUAD_Smoking_Final.R` | TCGA CPTAC CAS OncoSG TCGA_WXS TCGA_LIST CPTAC_ZIP CAS_TAR ONCOSG_TAR OUT |
| `Figure4_LUAD_CNA_by_EPB41L5.R` | TCGA CPTAC OncoSG DATA_CNA ARMLEVEL_CNA CPTAC_ZIP ONCOSG_TAR OUT  *(no CAS)* |
| `Figure5_LUAD_Transcriptome_EPB41L5.R` | TCGA CPTAC CAS OncoSG TCGA_TPM CPTAC_ZIP CAS_TAR ONCOSG_TAR CENTROIDS REGULONS OUT |
| `Figure6_LUAD_EMT_markers_immune_EPB41L5.R` | TCGA CPTAC CAS OncoSG TCGA_TPM CPTAC_ZIP CAS_TAR ONCOSG_TAR SIGNATURES OUT |
| `Figure7_LUAD_proteome_EPB41L5.R` | TCGA CPTAC CAS RPPA CPTAC2020_TAR CAS_PROTEOME_XLSX CAS_PHOSPHO_XLSX OUT  *(3 masters)* |
| `eFigure8_LUAD_TopMutated_by_EPB41L5.R` | same 10 as Figure3 |
| `eFigure1_EPB41L5_tumor_vs_normal.R` | interactive only (7 file pickers, then an output folder) — see below |

### eFigure 1 inputs, in order

1 TCGA TPM CSV · 2 TCGA master · 3 TCGA clinical `.tsv.gz` · 4 CAS master · 5 CAS proteome `mmc4.xlsx`
· 6 CPTAC master · 7 CPTAC `mmc3.xlsx` (Gillette et al. Cell 2020 Table S3)

Input 7 is sheet "Table S3A" of the CPTAC paper's supplementary Table S3. It holds the 110 tumours
and the 101 NATs. Its 110 tumour values are identical to the cBioPortal release used in Figure 7
(checked sample by sample: 110/110, maximum difference 0), so eFigure 1 and Figure 7 report the same
CPTAC tumour data and no extra wording is needed in the Methods.

**Figure 5 must run before step 2** — it writes `Figure5_subtype_tests.csv`, which the
composite needs to redraw Figure 2D.

## Step 2 — build the submission figures

`source("make_crc_figures.R")`, then pick these 9 files in order:

1. `LUAD_EPB41L5_KM_ROC_Nature_Final.pdf`
2. `LUAD_EPB41L5_Cox_forest_stage_I_vs_II_IV.pdf`
3. `Figure3_LUAD_Somatic_Combined.pdf`
4. `Figure4_LUAD_CNA_by_EPB41L5.pdf`
5. `Figure5_LUAD_transcriptome_EPB41L5.pdf`
6. `Figure6_LUAD_EMT_markers_immune_EPB41L5.pdf`
7. `Figure7_LUAD_proteome_EPB41L5.pdf`
8. `Figure5_subtype_tests.csv`
9. the manuscript insert `.docx`

Output: `CRC_figures/` with `Figure_1`–`Figure_4` and
`Supplementary_Figure_S2`–`S7`, each as `.pdf` and `.tiff`, plus
`CRC_text_size_audit.csv`.

## Step 3 — the two standalone supplements

`eFigure1` (now 183 x 132 mm, six panels) and `eFigure8` are **not** composite inputs.
The composite leaves S1 and S8 free, so they fit there — but confirm that numbering
against your supplement before submitting.

## Known deviations from the AACR guidance

- **Text is 5.5 pt, not 6 pt.** The 6-12 pt rule is stated for a figure reduced to
  single column. These are 183 mm double-column figures, so if they run at full width
  nothing is reduced. Check the journal's double-column width; if the figures will be
  reduced, the Figure 1-7 scripts need a text relayout, which is a larger job.
- **Some gridlines are kept** (Figure 4 arm-level, Figure 6 and 7 bubble rows). They
  span 160 mm away from their axis, so removing them would make values unreadable.
  The AACR wording is "unnecessary" gridlines.
- **One 3.5 pt glyph remains** in Figure 6e and Figure 7c: the exponent of 10^-6 in the
  P-value size key. It is a superscript, not body text.

## Note on fonts

The scripts use `fontfamily = "sans"` (and `FONT <- "Arial"` in eFigure1 and
make_crc_figures.R). The composite measures text positions to cover and redraw labels,
so after the first run check Figure 3A near "(A, B)" and the Figure 2D title.
