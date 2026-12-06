# QBIO 490 Final Project: MSI-high vs MSS Colon Adenocarcinoma (TCGA-COAD)

Multi-omic comparison of microsatellite-instability-high (MSI-H) and microsatellite-stable (MSS)
colon adenocarcinomas from The Cancer Genome Atlas, asking which clinical and molecular features
distinguish the two groups and whether an immune-active subgroup exists within MSS tumors.

## Code

| File | What it does |
|---|---|
| `COAD_MSI_clinical_RNAseq_analysis.R` | Clinical and RNA-seq analysis. Downloads all data from the GDC, then makes Figures 1 and 2 below. |

### How to run

Open the script in RStudio and click **Source**, or from a terminal:

```bash
Rscript COAD_MSI_clinical_RNAseq_analysis.R
```

The script installs any missing R packages, downloads all data itself (GDCquery, GDCdownload,
GDCprepare), and writes every output to `outputs/`. The first run downloads ~0.7 GB and takes
roughly 10–20 minutes. Raw downloads go to `outputs/GDCdata/`, which is not committed.

## Outputs (`outputs/`)

| File | Contents |
|---|---|
| `Figure1_clinical_features_MSIH_vs_MSS.png` | Forest plot: odds of MSI-H for 9 clinical features (162 colon tumors) |
| `Figure1_clinical_features_MSIH_vs_MSS_stats.csv` | Odds ratios, 95% CIs, Fisher p-values and BH q-values behind Figure 1 |
| `Figure2_immune_expression_MSIH_vs_MSS.png` | Immune, checkpoint and TGF-β stromal expression, MSI-H vs MSS (160 tumors) |
| `Figure2_immune_expression_MSIH_vs_MSS_stats.csv` | Group medians, Wilcoxon p-values and BH q-values behind Figure 2 |

## Data

All data are public TCGA-COAD data from the NCI Genomic Data Commons:
clinical supplement (BCR Biotab), RNA-seq gene expression (STAR - Counts), and curated MSI
status from the TCGA colorectal study (Cancer Genome Atlas Network, *Nature* 2012).
