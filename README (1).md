# EPB41L5 in lung adenocarcinoma — analysis code

R code for the analyses in:

> Ko HM, Zhong H, Liu S, Xian J, Chen SR, Kim SY.
> *EPB41L5 expression in lung adenocarcinoma.* Cancer Research Communications (submitted).

Four public LUAD cohorts (TCGA, CPTAC, CAS, OncoSG) are analysed independently.
**No new data were generated.** All inputs are public and listed below; none are
redistributed here.

> File names are internal working names carried over from earlier drafts. They do not
> correspond to the figure numbers in the article.

## What each script does

| Script | Analysis |
|---|---|
| `LUAD_EPB41L5_4cohort_KM_ROC_Nature_Final.R` | Kaplan–Meier curves, log-rank tests, time-dependent ROC at 12/24/36 months |
| `LUAD_EPB41L5_4cohort_Cox_Forest_Stage_I_vs_II_IV.R` | Cox proportional hazards models, sequential adjustment, forest plots, stage I vs II–IV |
| `Table1_LUAD_EPB41L5_Final.R` | Clinical characteristics by EPB41L5 group: age, sex, smoking, stage, follow-up |
| `Figure3_LUAD_Smoking_Final.R` | Somatic mutations in 12 genes, oncoprints, alteration–clinical associations |
| `Figure4_LUAD_CNA_by_EPB41L5.R` | GISTIC2 copy-number calls, copy-number burden, arm-level gains and losses |
| `Figure5_LUAD_Transcriptome_EPB41L5.R` | Gene set enrichment (Hallmark, Reactome), transcription factor activity, Wilkerson subtypes |
| `Figure6_LUAD_EMT_markers_immune_EPB41L5.R` | Epithelial/mesenchymal markers, purity adjustment, MCP-counter, ssGSEA |
| `Figure7_LUAD_proteome_EPB41L5.R` | TCGA RPPA, CPTAC and CAS proteome and phosphoproteome |
| `eFigure1_EPB41L5_tumor_vs_normal.R` | Tumour vs normal lung, mRNA and protein, unpaired and matched pairs |
| `make_crc_figures.R` | Assembles the rendered PDFs into the submission figure files |

> Code for the single-cell, spatial, and cell-line analyses was produced by co-authors and
> will be added to this repository. Those analyses are described in the Supplementary Methods
> of the article.

## Data sources

| Cohort | Data | Source |
|---|---|---|
| TCGA-LUAD | RNA (log2 TPM+1), clinical, solid tissue normal | NCI Genomic Data Commons, https://portal.gdc.cancer.gov |
| TCGA-LUAD | Mutation, GISTIC2 copy number, arm-level CN, RPPA | cBioPortal `luad_tcga_pan_can_atlas_2018` |
| CPTAC-LUAD | RNA (log2 TPM+1), clinical | GDC CPTAC-3 |
| CPTAC-LUAD | Mutation, copy number | cBioPortal `luad_cptac_gdc` |
| CPTAC-LUAD | Proteome, phosphoproteome | cBioPortal `luad_cptac_2020`; Gillette et al, *Cell* 2020, Table S3 (`mmc3.xlsx`) |
| CAS-LUAD | RNA (log2 FPKM+1), mutation | cBioPortal `luad_cas_2020` |
| CAS-LUAD | Proteome (iBAQ), phosphosites | Xu et al, *Cell* 2020, Tables S4B and S5A (`mmc4.xlsx`) |
| OncoSG-LUAD | RNA (RSEM z score), mutation, copy number | cBioPortal `luad_oncosg_2020` |
| Single cell | scRNA-seq | GEO `GSE131907` |
| Spatial | Visium | GEO `GSE189487` |
| Cell lines | Dependency, PRISM Repurposing 19Q4 | DepMap 26Q3, https://depmap.org |
| Gene sets | Hallmark, Reactome | MSigDB via `msigdbr` |
| Subtypes | 506-gene centroids | Wilkerson et al, 2012 |
| Immune | Marker signatures | Bindea et al, *Immunity* 2013 |

## Running the analyses

See **[RUN_ORDER.md](RUN_ORDER.md)** for the order, the command-line arguments of each
script and the input order for the interactive ones.

In short: run the analysis scripts, then `make_crc_figures.R` to assemble the composite
files. `Figure5_LUAD_Transcriptome_EPB41L5.R` must run before the composite, because it
writes `Figure5_subtype_tests.csv`.

`Table1_LUAD_EPB41L5_Final.R` is standalone and is not a composite input:

```
Rscript Table1_LUAD_EPB41L5_Final.R TCGA CPTAC CAS ONCOSG OUTPUT_DIR
```

Every script can also be sourced in RStudio, which opens file pickers in the order given
in the script header.

## Requirements

R 4.5.3.

```r
install.packages(c("data.table", "ggplot2", "readxl", "survival", "timeROC",
                   "magick", "pdftools", "systemfonts", "msigdbr",
                   "tidyestimate", "rstudioapi", "BiocManager"))
BiocManager::install("fgsea")
```

## Implemented in base R

Three analyses are implemented directly in these scripts rather than taken from a
package, following the published algorithms:

- **ssGSEA** — `ssgsea()` in `Figure6_LUAD_EMT_markers_immune_EPB41L5.R`; Barbie et al,
  *Nature* 2009, alpha = 0.25, scores scaled by their range.
- **Transcription factor activity** — `tf_activity()` in
  `Figure5_LUAD_Transcriptome_EPB41L5.R`; a univariate linear model equivalent to the
  decoupleR `ulm` method, fitted with `stats::lm.fit` on DoRothEA A–C signed regulons.
- **MCP-counter** scores — mean log expression of the published marker genes.

## Research resource identifiers

R Project for Statistical Computing (RRID:SCR_001905) ·
survival (RRID:SCR_021137) ·
fgsea (RRID:SCR_020938) ·
msigdbr (RRID:SCR_022870) ·
STAR (RRID:SCR_004463) ·
Genomic Data Commons Data Portal (RRID:SCR_014514) ·
The Cancer Genome Atlas (RRID:SCR_003193) ·
cBioPortal (RRID:SCR_014555) ·
Gene Expression Omnibus (RRID:SCR_005012) ·
Molecular Signatures Database (RRID:SCR_016863) ·
Reactome (RRID:SCR_003485) ·
Cancer Dependency Map Portal (RRID:SCR_017655)

## License

MIT — see [LICENSE](LICENSE).
