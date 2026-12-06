# =============================================================================
# QBIO 490 Fall 2026 Final Project: TCGA Colon Adenocarcinoma (TCGA-COAD)
# Part: Clinical and RNA-seq comparison of MSI-high vs microsatellite-stable tumors
#
# Research question
#   Which clinical and transcriptomic features distinguish MSI-high (MSI-H) from
#   microsatellite-stable (MSS) colon tumors? MSI-H tumors have defective DNA mismatch
#   repair, accumulate many mutations, and respond to immune-checkpoint therapy; most MSS
#   tumors do not. This script tests (1) which clinical features are enriched in MSI-H
#   tumors and (2) whether MSI-H tumors are more immune-active, and whether MSS tumors
#   instead show stronger TGF-beta stromal signaling.
#
# Data (all downloaded by this script from the NCI Genomic Data Commons via TCGAbiolinks)
#   - Clinical:  TCGA-COAD Clinical Supplement, BCR Biotab format (patient table)
#   - RNA-seq:   TCGA-COAD Gene Expression Quantification, STAR - Counts workflow
#   - MSI status: curated TCGA colorectal subtype calls (TCGA Network, Nature 2012),
#                 bundled with TCGAbiolinks and read with TCGAquery_subtype()
#
# Outputs (written to the "outputs" folder next to this script)
#   Figure1_clinical_features_MSIH_vs_MSS.png       forest plot of 9 clinical features
#   Figure1_clinical_features_MSIH_vs_MSS_stats.csv odds ratios, 95% CIs, p- and q-values
#   Figure2_immune_expression_MSIH_vs_MSS.png       12-panel immune/checkpoint/stromal plot
#   Figure2_immune_expression_MSIH_vs_MSS_stats.csv group medians, p- and q-values
#
# How to run
#   RStudio: open this file and click "Source".  Terminal: Rscript COAD_MSI_clinical_RNAseq_analysis.R
#   Runs from a clean R session: missing packages are installed automatically.
#   The first run downloads ~0.7 GB and takes roughly 10-20 minutes; later runs reuse the download.
# =============================================================================


# ---- 1. Install and load packages ------------------------------------------
options(repos = c(CRAN = "https://cloud.r-project.org"))
if (!require("BiocManager", quietly = TRUE)) install.packages("BiocManager")
if (!require("TCGAbiolinks", quietly = TRUE)) BiocManager::install("TCGAbiolinks", update = FALSE, ask = FALSE)
if (!require("SummarizedExperiment", quietly = TRUE)) BiocManager::install("SummarizedExperiment", update = FALSE, ask = FALSE)
if (!require("ggplot2", quietly = TRUE)) install.packages("ggplot2")
library(TCGAbiolinks)          # GDC queries/downloads and TCGA subtype tables
library(SummarizedExperiment)  # container returned by GDCprepare for RNA-seq
library(ggplot2)               # plotting


# ---- 2. Create the outputs folder and set it as the working directory -------
# The outputs folder is created next to this script using an absolute path, and the
# working directory is set there, so every file below is saved with a relative path.
# The script's own location is found whether it is run with Rscript, source(), or RStudio;
# if none of those apply, the current working directory is used.
find_script_dir <- function() {
  file_arg <- sub("^--file=", "", grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE))
  if (length(file_arg) == 1) return(dirname(normalizePath(file_arg)))           # Rscript
  for (i in rev(seq_len(sys.nframe()))) {                                       # source()
    of <- sys.frame(i)$ofile
    if (!is.null(of)) return(dirname(normalizePath(of)))
  }
  if (requireNamespace("rstudioapi", quietly = TRUE) && rstudioapi::isAvailable()) {   # RStudio editor
    p <- rstudioapi::getSourceEditorContext()$path
    if (nzchar(p)) return(dirname(normalizePath(p)))
  }
  normalizePath(getwd())
}
outputs_dir <- file.path(find_script_dir(), "outputs")
dir.create(outputs_dir, showWarnings = FALSE)
setwd(outputs_dir)
cat("Writing outputs to:", outputs_dir, "\n")

# Shared plot style used by both figures: MSS in blue, MSI-H in red
msi_cols <- c("MSS" = "steelblue", "MSI-H" = "firebrick")
theme_set(theme_bw(base_size = 12) + theme(plot.title = element_text(size = 14),
                                           panel.grid.minor = element_blank()))
# Formats p/q-values for plot labels: scientific notation below 0.001, 2 significant digits otherwise
fmt_p <- function(p) ifelse(p < 0.001, formatC(p, format = "e", digits = 2), signif(p, 2))


# ---- 3. MSI status for each patient -----------------------------------------
# Each patient's MSI call comes from the curated TCGA colorectal subtype table.
# MSI-low and "not evaluable" tumors are excluded so the comparison is MSI-H vs MSS only.
subtype <- TCGAquery_subtype(tumor = "coad")
msi <- subtype[subtype$MSI_status %in% c("MSI-H", "MSS"), c("patient", "MSI_status")]
msi$MSI_status <- factor(msi$MSI_status, levels = c("MSS", "MSI-H"))


# ---- 4. Clinical data: download and clean -----------------------------------
# The BCR Biotab clinical supplement is a set of tab-separated tables (patient, drug,
# radiation, follow-up). The patient table has one row per patient; its first two rows
# are column descriptions rather than patients, so they are dropped.
clin_query <- GDCquery(project = "TCGA-COAD",
                       data.category = "Clinical",
                       data.type = "Clinical Supplement",
                       data.format = "BCR Biotab")
GDCdownload(clin_query)
clinical_tables <- GDCprepare(clin_query)
clinic <- as.data.frame(clinical_tables$clinical_patient_coad[-c(1, 2), ])

# Missing values are stored as bracketed codes such as "[Not Available]"; convert them to NA
na_codes <- c("[Not Available]", "[Discrepancy]", "[Unknown]", "[Not Applicable]", "[Not Evaluated]", "")
clinic[] <- lapply(clinic, function(col) { col[col %in% na_codes] <- NA; col })

# Joining on patient barcode keeps only colon tumors that have an MSI-H or MSS call
# (the subtype table also lists rectal tumors, which are not in the COAD clinical table).
clin <- merge(clinic, msi, by.x = "bcr_patient_barcode", by.y = "patient")
cat("Clinical cohort:", nrow(clin), "tumors\n"); print(table(clin$MSI_status))


# ---- 5. Clinical features tested for association with MSI-H ------------------
# Each feature is coded TRUE/FALSE (NA when not recorded).
# Right-sided (proximal) colon = cecum, ascending colon, hepatic flexure, transverse colon;
# left-sided (distal) colon    = splenic flexure, descending colon, sigmoid colon, rectosigmoid junction.
site <- clin$anatomic_neoplasm_subdivision
clin$right <- ifelse(site %in% c("Cecum", "Ascending Colon", "Hepatic Flexure", "Transverse Colon"), TRUE,
              ifelse(site %in% c("Splenic Flexure", "Descending Colon", "Sigmoid Colon", "Rectosigmoid Junction"), FALSE, NA))
clin$mucinous <- clin$histologic_diagnosis == "Colon Mucinous Adenocarcinoma"   # >50% of tumor is mucus
clin$female   <- clin$gender == "FEMALE"
clin$age70    <- as.numeric(clin$age_at_initial_pathologic_diagnosis) >= 70
# Distant metastasis at diagnosis (AJCC M1) and >= 4 positive lymph nodes (AJCC N2);
# "MX"/"NX" mean the stage could not be assessed and are treated as missing.
clin$m1 <- ifelse(is.na(clin$ajcc_metastasis_pathologic_pm) | clin$ajcc_metastasis_pathologic_pm == "MX", NA,
                  clin$ajcc_metastasis_pathologic_pm %in% c("M1", "M1a", "M1b"))
clin$n2 <- ifelse(is.na(clin$ajcc_nodes_pathologic_pn) | clin$ajcc_nodes_pathologic_pn == "NX", NA,
                  grepl("^N2", clin$ajcc_nodes_pathologic_pn))
clin$lvi    <- clin$lymphovascular_invasion_indicator == "YES"
clin$famhx  <- suppressWarnings(as.numeric(clin$family_history_colorectal_cancer)) > 0   # count of affected relatives
clin$polyps <- clin$history_colon_polyps == "YES"


# ---- 6. Figure 1: clinical forest plot --------------------------------------
# For each feature, a 2x2 table (feature yes/no x MSI-H/MSS) gives:
#   - an odds ratio (OR) for MSI-H with a 95% Wald confidence interval (OR > 1 = more common in MSI-H)
#   - a p-value from Fisher's exact test, which suits small groups such as the 37 MSI-H tumors
# p-values are adjusted for testing 9 features with Benjamini-Hochberg (BH), giving q-values.
# When a cell is zero (no MSI-H tumor had distant metastasis) the OR is undefined, so 0.5 is
# added to every cell (Haldane correction) so the point can be drawn.
feats <- c(right = "Right-sided (proximal) tumor", mucinous = "Mucinous histology", female = "Female sex",
           age70 = "Age ≥ 70 at diagnosis", famhx = "Family history of CRC", polyps = "History of colon polyps",
           lvi = "Lymphovascular invasion", n2 = "≥ 4 positive lymph nodes (N2)", m1 = "Distant metastasis (M1)")
forest <- do.call(rbind, lapply(names(feats), function(f) {
  ok <- !is.na(clin[[f]])
  tab <- table(factor(clin[[f]][ok], c(TRUE, FALSE)), clin$MSI_status[ok])
  a <- tab["TRUE", "MSI-H"]; b <- tab["FALSE", "MSI-H"]; c0 <- tab["TRUE", "MSS"]; d0 <- tab["FALSE", "MSS"]
  if (min(a, b, c0, d0) == 0) { a <- a + .5; b <- b + .5; c0 <- c0 + .5; d0 <- d0 + .5 }
  or <- (a * d0) / (b * c0); se <- sqrt(1/a + 1/b + 1/c0 + 1/d0)
  data.frame(feature = feats[[f]], n_tumors = sum(ok),
             pct_MSIH = round(100 * tab["TRUE", "MSI-H"] / sum(tab[, "MSI-H"])),
             pct_MSS  = round(100 * tab["TRUE", "MSS"] / sum(tab[, "MSS"])),
             odds_ratio = or, ci95_low = exp(log(or) - 1.96 * se), ci95_high = exp(log(or) + 1.96 * se),
             p_fisher = fisher.test(tab)$p.value)
}))
forest$q_BH <- p.adjust(forest$p_fisher, "BH")
forest <- forest[order(forest$odds_ratio), ]
print(forest, row.names = FALSE)
write.csv(forest, "Figure1_clinical_features_MSIH_vs_MSS_stats.csv", row.names = FALSE)

# Plot labels: features ordered by odds ratio, colored by direction/significance
forest$feature <- factor(forest$feature, levels = forest$feature)
forest$dir <- ifelse(forest$q_BH >= 0.05, "n.s. (q ≥ 0.05)",
                     ifelse(forest$odds_ratio > 1, "Enriched in MSI-H", "Enriched in MSS"))
forest$lab <- sprintf("%d%% vs %d%%   q = %s", forest$pct_MSIH, forest$pct_MSS, fmt_p(forest$q_BH))

p_forest <- ggplot(forest, aes(odds_ratio, feature, colour = dir)) +
  geom_vline(xintercept = 1, linetype = "dashed", colour = "grey50") +
  geom_errorbar(aes(xmin = ci95_low, xmax = ci95_high), width = 0.25, orientation = "y") +
  geom_point(size = 3) +
  geom_text(aes(x = 260, label = lab), hjust = 0, colour = "grey20", size = 3.4) +   # right-hand text column
  scale_x_log10(breaks = c(0.01, 0.03, 0.1, 0.3, 1, 3, 10, 30, 100),
                labels = c("0.01", "0.03", "0.1", "0.3", "1", "3", "10", "30", "100")) +
  coord_cartesian(xlim = c(0.004, 100), clip = "off") +
  scale_colour_manual(values = c("Enriched in MSI-H" = "firebrick", "Enriched in MSS" = "steelblue",
                                 "n.s. (q ≥ 0.05)" = "grey55")) +
  annotate("text", x = 260, y = nrow(forest) + 0.75, label = "% with feature: MSI-H vs MSS",
           hjust = 0, fontface = "bold", size = 3.4) +
  labs(title = "Clinical profile of MSI-H vs MSS colon adenocarcinoma",
       subtitle = sprintf("Odds ratio for MSI-H (95%% CI), n = %d tumors; Fisher exact, BH-adjusted q", nrow(clin)),
       x = "Odds ratio (log scale)", y = NULL, colour = NULL,
       caption = "M1: no MSI-H tumor had distant metastasis, so its OR uses a +0.5 (Haldane) correction; its Wald CI is wide, but Fisher's exact test is significant.") +
  theme(legend.position = "bottom", plot.margin = margin(10, 230, 10, 10),
        plot.caption = element_text(size = 8.5, colour = "grey30", hjust = 0))
ggsave("Figure1_clinical_features_MSIH_vs_MSS.png", p_forest, width = 11, height = 5.8, dpi = 200)


# ---- 7. RNA-seq data: download and prepare ----------------------------------
# Expression files are downloaded only for primary tumors of patients with an MSI-H or MSS
# call, which keeps the download to ~170 files instead of ~520.
rna_query <- GDCquery(project = "TCGA-COAD",
                      data.category = "Transcriptome Profiling",
                      data.type = "Gene Expression Quantification",
                      workflow.type = "STAR - Counts",
                      sample.type = "Primary Tumor",
                      barcode = msi$patient)
GDCdownload(rna_query, method = "api", files.per.chunk = 20)
rna_se <- GDCprepare(rna_query)

# Keep protein-coding genes and use TPM (transcripts per million), which is normalized for
# gene length and sequencing depth so expression is comparable across tumors.
genes <- as.data.frame(rowData(rna_se))
pc <- genes$gene_type == "protein_coding"
tpm <- assay(rna_se, "tpm_unstrand")[pc, ]
rownames(tpm) <- make.unique(genes$gene_name[pc])

# A few patients were sequenced more than once. Keep one sample per patient: the primary
# "01A" vial when present, then the alphabetically first barcode, so the choice is reproducible.
bc <- sort(colnames(tpm))
bc <- bc[order(substr(bc, 14, 16) != "01A", bc)]
bc <- bc[!duplicated(substr(bc, 1, 12))]
tpm <- tpm[, bc]
grp <- msi$MSI_status[match(substr(bc, 1, 12), msi$patient)]
cat("RNA-seq cohort:", ncol(tpm), "tumors\n"); print(table(grp))

# log2(TPM + 1) compresses the very wide range of expression values
expr <- log2(tpm + 1)
# Per-gene z-scores across tumors, so genes on different scales can be averaged into one score
z <- t(scale(t(expr)))
signature_score <- function(gene_set) colMeans(z[gene_set, , drop = FALSE])


# ---- 8. Figure 2: immune, checkpoint and stromal expression -----------------
# Markers chosen to test whether MSI-H tumors are more immune-active:
#   - cytotoxic T cells and their killing machinery: CD8A, GZMA (granzyme A), PRF1 (perforin)
#   - interferon-gamma signaling: IFNG and the T-cell-attracting chemokine CXCL9
#   - immune checkpoints targeted by immunotherapy: CD274 (PD-L1), PDCD1 (PD-1), CTLA4, LAG3
#   - TGFB1 and a TGF-beta stromal score, testing the alternative idea that MSS tumors keep
#     T cells out through TGF-beta-driven fibroblast (stromal) activity
# Signature scores are the mean z-score of their genes:
#   - IFN-gamma 6-gene signature (Ayers et al., J Clin Invest 2017)
#   - pan-fibroblast TGF-beta response signature, 19 genes (Mariathasan et al., Nature 2018)
ifng_genes <- c("IFNG", "STAT1", "IDO1", "CXCL9", "CXCL10", "HLA-DRA")
tgfb_genes <- c("ACTA2", "ACTG2", "ADAM12", "ADAM19", "CNN1", "COL4A1", "CCN2", "CTPS1", "RFLNB", "FSTL3",
                "HSPB1", "IGFBP3", "PXDC1", "SEMA7A", "SH3PXD2A", "TAGLN", "TGFBI", "TNS1", "TPM1")
stopifnot(all(c(ifng_genes, tgfb_genes) %in% rownames(z)))   # stop early if a gene name is missing

features <- list("CD8A" = expr["CD8A", ], "GZMA" = expr["GZMA", ], "PRF1" = expr["PRF1", ],
                 "IFNG" = expr["IFNG", ], "CXCL9" = expr["CXCL9", ], "CD274 (PD-L1)" = expr["CD274", ],
                 "PDCD1 (PD-1)" = expr["PDCD1", ], "CTLA4" = expr["CTLA4", ], "LAG3" = expr["LAG3", ],
                 "TGFB1" = expr["TGFB1", ],
                 "IFN-γ score" = signature_score(ifng_genes),
                 "TGF-β stromal score" = signature_score(tgfb_genes))

# Wilcoxon rank-sum test (MSI-H vs MSS) for each feature: compares the two groups by ranks,
# so it is robust to outliers and skewed expression. BH-adjusted across the 12 features.
immune_stats <- data.frame(feature = names(features),
                           median_MSS  = sapply(features, function(v) median(v[grp == "MSS"])),
                           median_MSIH = sapply(features, function(v) median(v[grp == "MSI-H"])),
                           p_wilcoxon  = sapply(features, function(v) wilcox.test(v ~ grp, exact = FALSE)$p.value))
immune_stats$q_BH <- p.adjust(immune_stats$p_wilcoxon, "BH")
print(immune_stats, row.names = FALSE)
write.csv(immune_stats, "Figure2_immune_expression_MSIH_vs_MSS_stats.csv", row.names = FALSE)

# Long format (one row per tumor per feature) for a faceted box plot
long <- do.call(rbind, lapply(names(features), function(n)
  data.frame(feature = n, value = features[[n]], MSI_status = grp)))
long$feature <- factor(long$feature, levels = names(features))
q_lab <- data.frame(feature = factor(names(features), levels = names(features)),
                    label = paste0("q = ", fmt_p(immune_stats$q_BH)))

set.seed(490)   # fixes the jitter of the points so the figure is identical on every run
p_immune <- ggplot(long, aes(MSI_status, value, fill = MSI_status)) +
  geom_boxplot(alpha = 0.6, outlier.shape = NA, width = 0.6) +
  geom_jitter(width = 0.15, size = 0.6, alpha = 0.4) +
  geom_text(data = q_lab, aes(x = 1.5, y = Inf, label = label), inherit.aes = FALSE, vjust = 1.4, size = 3.3) +
  facet_wrap(~feature, scales = "free_y", nrow = 2) +
  scale_y_continuous(expand = expansion(mult = c(0.05, 0.18))) +
  scale_fill_manual(values = msi_cols, guide = "none") +
  labs(title = "Immune, checkpoint and TGF-β stromal expression by MSI status",
       subtitle = sprintf("MSS n = %d, MSI-H n = %d primary tumors; genes = log2(TPM+1), scores = mean z; Wilcoxon, BH-adjusted q",
                          sum(grp == "MSS"), sum(grp == "MSI-H")),
       x = NULL, y = "Expression") +
  theme(strip.background = element_rect(fill = "grey95"), strip.text = element_text(face = "bold"))
ggsave("Figure2_immune_expression_MSIH_vs_MSS.png", p_immune, width = 13, height = 6.5, dpi = 200)

cat("\nDone. Figures and statistics saved in:", outputs_dir, "\n")
print(list.files(outputs_dir, pattern = "^Figure"))
