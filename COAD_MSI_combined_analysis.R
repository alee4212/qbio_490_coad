# =============================================================================
# QBIO 490 Fall 2026 Final Project: TCGA Colon Adenocarcinoma (TCGA-COAD)
# Combined analysis: MSI-high (MSI-H) vs microsatellite-stable (MSS) colon tumors
#
# Research question
#   Which genomic, epigenomic, clinical and transcriptomic features distinguish MSI-high
#   from microsatellite-stable colon tumors? MSI-H tumors have defective DNA mismatch repair
#   (often because the MLH1 promoter is methylated), accumulate many mutations, and respond
#   to immune-checkpoint therapy; most MSS tumors do not.
#
# The script has two parts, each written by a group member and run one after the other:
#   Part A  Mutation and methylation (Noah, GitHub nmkim28)
#           A1-A3  tumor mutation burden and co-oncoplot of driver genes (MAF)
#           A4-A6  MLH1 promoter methylation vs MLH1 expression (450K methylation + RNA-seq)
#   Part B  Clinical and RNA-seq (Rei, GitHub Reishuen)
#           B1-B4  clinical features enriched in MSI-H tumors (forest plot)
#           B5-B6  immune, checkpoint and TGF-beta stromal expression (box plots)
#   Each part builds its own MSI table and data objects, so the parts do not depend on
#   each other's variables.
#
# Data (all downloaded by this script from the NCI Genomic Data Commons via TCGAbiolinks)
#   - Mutations:   Masked Somatic Mutation (MAF), Aliquot Ensemble Somatic Variant Merging and Masking
#   - Methylation: DNA methylation beta values, Illumina HumanMethylation450
#   - RNA-seq:     Gene Expression Quantification, STAR - Counts workflow
#   - Clinical:    Clinical Supplement, BCR Biotab format (patient table)
#   - MSI status:  curated TCGA colorectal subtype calls (TCGA Network, Nature 2012),
#                  bundled with TCGAbiolinks and read with TCGAquery_subtype()
#
# Outputs (written to the "outputs" folder next to this script)
#   tmb_violin.png                                   Part A: tumor mutation burden by MSI status
#   cooncoplot_msi_mss.png                           Part A: driver-gene mutations, MSI-H vs MSS
#   mlh1_meth_vs_expr.png                            Part A: MLH1 promoter methylation vs expression
#   Figure1_clinical_features_MSIH_vs_MSS.png        Part B: forest plot of 9 clinical features
#   Figure1_clinical_features_MSIH_vs_MSS_stats.csv  Part B: odds ratios, 95% CIs, p- and q-values
#   Figure2_immune_expression_MSIH_vs_MSS.png        Part B: 12-panel immune/checkpoint/stromal plot
#   Figure2_immune_expression_MSIH_vs_MSS_stats.csv  Part B: group medians, p- and q-values
#
# How to run
#   RStudio: open this file and click "Source".  Terminal: Rscript COAD_MSI_combined_analysis.R
#   Runs from a clean R session: missing packages are installed automatically.
#   The first run downloads ~7 GB (mostly methylation and RNA-seq) and takes roughly 45-60 minutes;
#   later runs reuse the downloads and the .rds caches saved in outputs/ and take a few minutes.
# =============================================================================


# ---- 1. Install and load packages ------------------------------------------
options(repos = c(CRAN = "https://cloud.r-project.org"))
if (!require("BiocManager", quietly = TRUE)) install.packages("BiocManager")
if (!require("TCGAbiolinks", quietly = TRUE)) BiocManager::install("TCGAbiolinks", update = FALSE, ask = FALSE)
if (!require("maftools", quietly = TRUE)) BiocManager::install("maftools", update = FALSE, ask = FALSE)
if (!require("SummarizedExperiment", quietly = TRUE)) BiocManager::install("SummarizedExperiment", update = FALSE, ask = FALSE)
if (!require("GenomicRanges", quietly = TRUE)) BiocManager::install("GenomicRanges", update = FALSE, ask = FALSE)
# sesame and sesameData supply the probe annotation GDCprepare needs to build the methylation
# object (A4); they also install AnnotationHub and ExperimentHub, which that step uses
if (!require("sesameData", quietly = TRUE)) BiocManager::install("sesameData", update = FALSE, ask = FALSE)
if (!require("sesame", quietly = TRUE)) BiocManager::install("sesame", update = FALSE, ask = FALSE)
if (!require("ggplot2", quietly = TRUE)) install.packages("ggplot2")
if (!require("data.table", quietly = TRUE)) install.packages("data.table")
library(TCGAbiolinks)          # GDC queries/downloads and TCGA subtype tables
library(maftools)              # mutation (MAF) summaries and oncoplots
library(SummarizedExperiment)  # container returned by GDCprepare for RNA-seq and methylation
library(GenomicRanges)         # genomic intervals (MLH1 promoter region)
library(ggplot2)               # plotting
library(data.table)            # fast reading of the MAF files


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

# The GDC server occasionally answers a download chunk with "internal server error", which
# makes GDCdownload stop with an error. Files already downloaded are kept and skipped on the
# next attempt, so retrying simply resumes the download. All downloads below use this wrapper.
gdc_download <- function(query, ..., tries = 5) {
  for (i in seq_len(tries)) {
    ok <- tryCatch({ GDCdownload(query, ...); TRUE }, error = function(e) {
      message("GDCdownload failed (", conditionMessage(e), "); attempt ", i, " of ", tries)
      FALSE
    })
    unlink(list.files(pattern = "\\.tar\\.gz$"))   # remove partial archives left by a failed chunk
    if (ok) return(invisible(TRUE))
    Sys.sleep(30)
  }
  stop("GDC download failed after ", tries, " attempts; the GDC may be down. Rerun the script later.")
}


# =============================================================================
# PART A. Mutation and methylation (Noah)
# =============================================================================

# ---- A1. MSI status ---------------------------------------------------------
# MSI calls from the curated TCGA colorectal subtype table; MSI-low and not-evaluable
# tumors are dropped so the comparison is MSI-H vs MSS only.
sub <- TCGAquery_subtype(tumor = "coad")
sub <- sub[sub$MSI_status %in% c("MSI-H", "MSS"), ]

msi <- data.frame(patient = sub$patient,
                  MSI = factor(sub$MSI_status, levels = c("MSS", "MSI-H")))
print(table(msi$MSI))


# ---- A2. Mutation data ------------------------------------------------------
# GDCprepare runs out of memory on these files, so the MAFs are read directly with only
# the columns maftools needs. Only primary tumors (sample code "01") are kept.
# The combined table is cached as coad_maf_df.rds so later runs skip this step.
if (file.exists("coad_maf_df.rds")) {
  maf_df <- readRDS("coad_maf_df.rds")
} else {
  maf_query <- GDCquery(project = "TCGA-COAD",
                        data.category = "Simple Nucleotide Variation",
                        access = "open",
                        data.type = "Masked Somatic Mutation",
                        workflow.type = "Aliquot Ensemble Somatic Variant Merging and Masking")
  gdc_download(maf_query)

  maf_files <- list.files("GDCdata/TCGA-COAD", pattern = "\\.maf\\.gz$",
                          recursive = TRUE, full.names = TRUE)
  maf_cols <- c("Hugo_Symbol", "Chromosome", "Start_Position", "End_Position",
                "Reference_Allele", "Tumor_Seq_Allele2", "Variant_Classification",
                "Variant_Type", "Tumor_Sample_Barcode")
  maf_df <- rbindlist(lapply(maf_files, fread, skip = "Hugo_Symbol", select = maf_cols))
  maf_df <- maf_df[substr(maf_df$Tumor_Sample_Barcode, 14, 15) == "01", ]
  saveRDS(maf_df, "coad_maf_df.rds")
}

maf_clin <- data.frame(Tumor_Sample_Barcode = msi$patient, MSI = msi$MSI)
maf_obj <- read.maf(maf = maf_df, clinicalData = maf_clin, isTCGA = TRUE, verbose = FALSE)


# ---- A3a. Plot 1: tumor mutation burden (TMB) -------------------------------
# TMB = nonsynonymous mutations per Mb, assuming a ~38 Mb exome. MSS tumors with a POLE
# mutation and TMB > 50 are marked as POLE ultramutated (hypermutated without MSI).
counts <- getSampleSummary(maf_obj)
tmb_df <- data.frame(patient = as.character(counts$Tumor_Sample_Barcode),
                     tmb = counts$total / 38)
tmb_df <- merge(tmb_df, msi, by = "patient")

pole_pts <- unique(as.character(maf_obj@data$Tumor_Sample_Barcode[maf_obj@data$Hugo_Symbol == "POLE"]))
tmb_df$POLE <- ifelse(tmb_df$patient %in% pole_pts & tmb_df$MSI == "MSS" & tmb_df$tmb > 50,
                      "POLE ultramutated", "other")

print(table(tmb_df$MSI))
print(tapply(tmb_df$tmb, tmb_df$MSI, median))
tmb_test <- wilcox.test(tmb ~ MSI, data = tmb_df)   # Wilcoxon rank-sum test, MSI-H vs MSS
print(tmb_test)

n_mss <- sum(tmb_df$MSI == "MSS")
n_msih <- sum(tmb_df$MSI == "MSI-H")

p1 <- ggplot(tmb_df, aes(x = MSI, y = tmb, fill = MSI)) +
  geom_violin(alpha = 0.5) +
  geom_jitter(aes(shape = POLE), width = 0.12, size = 1.6) +
  scale_y_log10() +
  scale_fill_manual(values = c("MSS" = "grey60", "MSI-H" = "firebrick")) +
  scale_shape_manual(values = c("other" = 16, "POLE ultramutated" = 17), name = NULL) +
  labs(x = NULL, y = "TMB (mutations/Mb, log scale)",
       title = "Tumor mutation burden by MSI status",
       subtitle = paste0("MSS n = ", n_mss, ", MSI-H n = ", n_msih,
                         "; Wilcoxon p = ", signif(tmb_test$p.value, 3))) +
  theme_bw() +
  guides(fill = "none")
print(p1)
ggsave("tmb_violin.png", p1, width = 6, height = 5, dpi = 300)


# ---- A3b. Plot 2: co-oncoplot -----------------------------------------------
# Side-by-side oncoplots of common colorectal driver genes and MSI-associated genes
# (ACVR2A, RNF43, B2M, JAK1) in MSI-H vs MSS tumors.
in_maf <- as.character(counts$Tumor_Sample_Barcode)
msih_maf <- subsetMaf(maf_obj, tsb = intersect(msi$patient[msi$MSI == "MSI-H"], in_maf))
mss_maf <- subsetMaf(maf_obj, tsb = intersect(msi$patient[msi$MSI == "MSS"], in_maf))

genes <- c("APC", "TP53", "KRAS", "PIK3CA", "BRAF", "FBXW7", "SMAD4",
           "ACVR2A", "RNF43", "B2M", "JAK1", "POLE")

coOncoplot(m1 = msih_maf, m2 = mss_maf, m1Name = "MSI-H", m2Name = "MSS",
           genes = genes, removeNonMutated = FALSE)

png("cooncoplot_msi_mss.png", width = 10, height = 7, units = "in", res = 300)
coOncoplot(m1 = msih_maf, m2 = mss_maf, m1Name = "MSI-H", m2Name = "MSS",
           genes = genes, removeNonMutated = FALSE)
dev.off()


# ---- A4. Methylation --------------------------------------------------------
# 450K beta values for primary tumors, cached as coad_meth_se.rds so later runs skip this step.
if (file.exists("coad_meth_se.rds")) {
  meth_se <- readRDS("coad_meth_se.rds")
} else {
  meth_query <- GDCquery(project = "TCGA-COAD",
                         data.category = "DNA Methylation",
                         data.type = "Methylation Beta Value",
                         platform = "Illumina Human Methylation 450")
  gdc_download(meth_query, files.per.chunk = 20)
  meth_se <- GDCprepare(meth_query)
  meth_se <- meth_se[, substr(colnames(meth_se), 14, 15) == "01"]
  saveRDS(meth_se, "coad_meth_se.rds")
}

# MLH1 promoter, ~1 kb around TSS (hg38); mean beta of the probes in it, one value per patient
mlh1_region <- GRanges("chr3", IRanges(36992300, 36994300))
mlh1_probes <- names(subsetByOverlaps(rowRanges(meth_se), mlh1_region))
print(length(mlh1_probes))

beta <- assay(meth_se)[mlh1_probes, , drop = FALSE]
mlh1_meth <- data.frame(patient = substr(colnames(beta), 1, 12),
                        meth = colMeans(beta, na.rm = TRUE))
mlh1_meth <- mlh1_meth[!duplicated(mlh1_meth$patient), ]
rm(meth_se); invisible(gc())   # free the large methylation object before loading RNA-seq


# ---- A5. RNA-seq (MLH1 expression) ------------------------------------------
# All TCGA-COAD STAR - Counts files, cached as coad_rna_se.rds so later runs skip this step.
if (file.exists("coad_rna_se.rds")) {
  rna_se <- readRDS("coad_rna_se.rds")
} else {
  rna_query <- GDCquery(project = "TCGA-COAD",
                        data.category = "Transcriptome Profiling",
                        data.type = "Gene Expression Quantification",
                        workflow.type = "STAR - Counts")
  gdc_download(rna_query, files.per.chunk = 50)
  rna_se <- GDCprepare(rna_query)
  saveRDS(rna_se, "coad_rna_se.rds")
}
rna_se <- rna_se[, substr(colnames(rna_se), 14, 15) == "01"]

mlh1_row <- which(rowData(rna_se)$gene_name == "MLH1")
mlh1_expr <- data.frame(patient = substr(colnames(rna_se), 1, 12),
                        expr = log2(assay(rna_se, "tpm_unstrand")[mlh1_row, ] + 1))
mlh1_expr <- mlh1_expr[!duplicated(mlh1_expr$patient), ]


# ---- A6. Plot 3: MLH1 methylation vs expression ------------------------------
# Only a few patients have an MSI label, 450K methylation and RNA (most of the subtype cohort
# was run on the 27K array), so all tumors with methylation and RNA are plotted and the
# labeled ones are colored.
df_all <- merge(mlh1_meth, mlh1_expr, by = "patient")
df_all <- merge(df_all, msi, by = "patient", all.x = TRUE)
df_all$MSI <- factor(ifelse(is.na(df_all$MSI), "Unknown", as.character(df_all$MSI)),
                     levels = c("Unknown", "MSS", "MSI-H"))
df_all <- df_all[order(df_all$MSI), ]
print(table(df_all$MSI))

ct <- cor.test(df_all$meth, df_all$expr, method = "spearman", exact = FALSE)
print(ct)

print(table(df_all$MSI[df_all$meth > 0.3]))
print(tapply(df_all$expr, df_all$meth > 0.3, median))

p3 <- ggplot(df_all, aes(x = meth, y = expr, color = MSI)) +
  geom_point(aes(size = MSI, alpha = MSI)) +
  geom_vline(xintercept = 0.3, linetype = "dashed", color = "grey40") +
  scale_color_manual(values = c("Unknown" = "grey75", "MSS" = "steelblue", "MSI-H" = "firebrick"),
                     name = "MSI status") +
  scale_size_manual(values = c("Unknown" = 1.4, "MSS" = 2.4, "MSI-H" = 2.8), guide = "none") +
  scale_alpha_manual(values = c("Unknown" = 0.6, "MSS" = 0.9, "MSI-H" = 1), guide = "none") +
  labs(x = "MLH1 promoter methylation (mean beta)",
       y = "MLH1 expression (log2 TPM + 1)",
       title = "MLH1 promoter methylation vs expression",
       subtitle = paste0("n = ", nrow(df_all), " primary tumors; Spearman rho = ",
                         round(ct$estimate, 2), ", p = ", signif(ct$p.value, 2))) +
  theme_bw()
print(p3)
ggsave("mlh1_meth_vs_expr.png", p3, width = 7, height = 5, dpi = 300)

# Free Part A's large objects before Part B (Part B rebuilds everything it needs)
rm(maf_df, maf_obj, msih_maf, mss_maf, rna_se); invisible(gc())


# =============================================================================
# PART B. Clinical and RNA-seq (Rei)
# =============================================================================

# Shared plot style for Part B figures: MSS in blue, MSI-H in red
msi_cols <- c("MSS" = "steelblue", "MSI-H" = "firebrick")
theme_set(theme_bw(base_size = 12) + theme(plot.title = element_text(size = 14),
                                           panel.grid.minor = element_blank()))
# Formats p/q-values for plot labels: scientific notation below 0.001, 2 significant digits otherwise
fmt_p <- function(p) ifelse(p < 0.001, formatC(p, format = "e", digits = 2), signif(p, 2))


# ---- B1. MSI status for each patient ----------------------------------------
# Each patient's MSI call comes from the curated TCGA colorectal subtype table.
# MSI-low and "not evaluable" tumors are excluded so the comparison is MSI-H vs MSS only.
# (Same calls as A1; Part B keeps its own table with the column name MSI_status.)
subtype <- TCGAquery_subtype(tumor = "coad")
msi <- subtype[subtype$MSI_status %in% c("MSI-H", "MSS"), c("patient", "MSI_status")]
msi$MSI_status <- factor(msi$MSI_status, levels = c("MSS", "MSI-H"))


# ---- B2. Clinical data: download and clean ----------------------------------
# The BCR Biotab clinical supplement is a set of tab-separated tables (patient, drug,
# radiation, follow-up). The patient table has one row per patient; its first two rows
# are column descriptions rather than patients, so they are dropped.
clin_query <- GDCquery(project = "TCGA-COAD",
                       data.category = "Clinical",
                       data.type = "Clinical Supplement",
                       data.format = "BCR Biotab")
gdc_download(clin_query)
clinical_tables <- GDCprepare(clin_query)
clinic <- as.data.frame(clinical_tables$clinical_patient_coad[-c(1, 2), ])

# Missing values are stored as bracketed codes such as "[Not Available]"; convert them to NA
na_codes <- c("[Not Available]", "[Discrepancy]", "[Unknown]", "[Not Applicable]", "[Not Evaluated]", "")
clinic[] <- lapply(clinic, function(col) { col[col %in% na_codes] <- NA; col })

# Joining on patient barcode keeps only colon tumors that have an MSI-H or MSS call
# (the subtype table also lists rectal tumors, which are not in the COAD clinical table).
clin <- merge(clinic, msi, by.x = "bcr_patient_barcode", by.y = "patient")
cat("Clinical cohort:", nrow(clin), "tumors\n"); print(table(clin$MSI_status))


# ---- B3. Clinical features tested for association with MSI-H -----------------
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


# ---- B4. Figure 1: clinical forest plot -------------------------------------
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


# ---- B5. RNA-seq data: download and prepare ---------------------------------
# Expression files for primary tumors of patients with an MSI-H or MSS call. These files were
# already downloaded in A5 (which takes every COAD sample), so GDCdownload reuses them.
rna_query <- GDCquery(project = "TCGA-COAD",
                      data.category = "Transcriptome Profiling",
                      data.type = "Gene Expression Quantification",
                      workflow.type = "STAR - Counts",
                      sample.type = "Primary Tumor",
                      barcode = msi$patient)
gdc_download(rna_query, method = "api", files.per.chunk = 20)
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


# ---- B6. Figure 2: immune, checkpoint and stromal expression ----------------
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
print(list.files(outputs_dir, pattern = "\\.(png|csv)$"))
