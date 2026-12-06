# QBIO 490 Final Project: MSI-high vs MSS Colon Adenocarcinoma (TCGA-COAD)

Multi-omic comparison of microsatellite-instability-high (MSI-H) and microsatellite-stable (MSS)
colon adenocarcinomas from The Cancer Genome Atlas. We ask which genomic, epigenomic, clinical
and transcriptomic features distinguish the two groups, and whether an immune-active subgroup
exists within MSS tumors.

## Repository layout

```
COAD_MSI_combined_analysis.R   the full analysis (one script, runs end to end)
outputs/                       figures and statistics tables made by the script
README.md                      this file
```

## Code

| File | What it does |
|---|---|
| `COAD_MSI_combined_analysis.R` | Downloads all data from the GDC and makes every figure below. **Part A** (Noah): tumor mutation burden, driver-gene co-oncoplot, and MLH1 promoter methylation vs expression. **Part B** (Rei): clinical features and immune/stromal expression in MSI-H vs MSS tumors. |

### How to run

Open the script in RStudio and click **Source**, or from a terminal:

```bash
Rscript COAD_MSI_combined_analysis.R
```

The script installs any missing R packages (TCGAbiolinks, maftools, SummarizedExperiment,
GenomicRanges, sesame, sesameData, ggplot2, data.table), downloads all data itself (GDCquery, GDCdownload,
GDCprepare), and writes every output to `outputs/`.

The first run downloads about 7 GB (4.6 GB of 450K methylation, 2.2 GB of RNA-seq, plus mutation
and clinical files), needs about 10 GB of free disk space for downloads and caches, and takes
roughly 45–60 minutes depending on the GDC's speed. Loading the methylation data is
memory-hungry: the script ran on a laptop with 9 GB of RAM, but 16 GB is more comfortable.
If the GDC returns a server error, the script retries and resumes the download automatically.
Raw downloads go to `outputs/GDCdata/` and the prepared data are cached as `.rds` files in
`outputs/`, so later runs take only a few minutes. None of these are committed.

## Outputs (`outputs/`)

| File | Part | Contents |
|---|---|---|
| `tmb_violin.png` | A | Tumor mutation burden (mutations/Mb), MSI-H vs MSS, with POLE-ultramutated MSS tumors marked |
| `cooncoplot_msi_mss.png` | A | Mutation frequency of 12 colorectal driver and MSI-associated genes, MSI-H vs MSS |
| `mlh1_meth_vs_expr.png` | A | MLH1 promoter methylation vs MLH1 expression across primary tumors |
| `Figure1_clinical_features_MSIH_vs_MSS.png` | B | Forest plot: odds of MSI-H for 9 clinical features (162 colon tumors) |
| `Figure1_clinical_features_MSIH_vs_MSS_stats.csv` | B | Odds ratios, 95% CIs, Fisher p-values and BH q-values behind Figure 1 |
| `Figure2_immune_expression_MSIH_vs_MSS.png` | B | Immune, checkpoint and TGF-β stromal expression, MSI-H vs MSS (160 tumors) |
| `Figure2_immune_expression_MSIH_vs_MSS_stats.csv` | B | Group medians, Wilcoxon p-values and BH q-values behind Figure 2 |

## Data

All data are public TCGA-COAD data from the NCI Genomic Data Commons: masked somatic mutations
(MAF), DNA methylation (Illumina HumanMethylation450 beta values), RNA-seq gene expression
(STAR - Counts), the clinical supplement (BCR Biotab), and curated MSI status from the TCGA
colorectal study (Cancer Genome Atlas Network, *Nature* 2012).


Earlier exploratory notebooks (including the original `msi_mss_mutation_methylation.Rmd`,
now Part A of the combined script) are in the git history.
