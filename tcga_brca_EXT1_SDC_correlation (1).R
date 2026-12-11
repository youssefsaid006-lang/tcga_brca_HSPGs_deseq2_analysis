# TCGA-BRCA: DESeq2 analysis and EXT1-syndecan co-expression


library(TCGAbiolinks)
library(SummarizedExperiment)
library(DESeq2)
library(ppcor)   
library(dplyr)
library(tidyr)
library(ggplot2)


# ---- Download and prepare data ----
query_BRCA <- GDCquery(project = "TCGA-BRCA",
                       data.category = "Transcriptome Profiling",
                       data.type = "Gene Expression Quantification",
                       workflow.type = "STAR - Counts")

options(timeout = 1800)
GDCdownload(query_BRCA, method = "api", files.per.chunk = 50)
brca_data <- GDCprepare(query_BRCA)

clinical_data_df <- as.data.frame(colData(brca_data))
counts_matrix <- assay(brca_data, "unstranded")
gene_metadata <- as.data.frame(rowData(brca_data))

table(clinical_data_df$paper_BRCA_Subtype_PAM50)
table(clinical_data_df$sample_type)


# ---- Define groups ----
# Note: "Solid Tissue Normal" is tumour-adjacent tissue, not tissue from healthy donors
clinical_data_df <- clinical_data_df %>%
  mutate(AnalysisGroup = case_when(
    sample_type == "Solid Tissue Normal" ~ "Normal",
    sample_type == "Primary Tumor" & paper_BRCA_Subtype_PAM50 == "Basal" ~ "Basal_Tumor",
    sample_type == "Primary Tumor" & paper_BRCA_Subtype_PAM50 == "LumA" ~ "LumA_Tumor",
    TRUE ~ NA_character_))

# Keep one sample per patient per group (removes duplicate aliquots)
analysis_clinical <- clinical_data_df %>%
  filter(!is.na(AnalysisGroup)) %>%
  arrange(barcode) %>%
  distinct(patient, AnalysisGroup, .keep_all = TRUE) %>%
  mutate(AnalysisGroup = factor(AnalysisGroup,
                                levels = c("Normal", "Basal_Tumor", "LumA_Tumor")))
rownames(analysis_clinical) <- analysis_clinical$barcode
table(analysis_clinical$AnalysisGroup)

final_counts <- counts_matrix[, analysis_clinical$barcode]
stopifnot(identical(colnames(final_counts), rownames(analysis_clinical)))


# ---- DESeq2 ----
dds <- DESeqDataSetFromMatrix(countData = final_counts,
                              colData = analysis_clinical,
                              design = ~ AnalysisGroup)

# Remove low-count genes (>= 10 counts in at least 10 samples)
dds <- dds[rowSums(counts(dds) >= 10) >= 10, ]
dds <- DESeq(dds)

# Variance-stabilised counts for PCA and correlation
vsd <- vst(dds, blind = FALSE)


# ---- PCA plots ----
pca_theme <- theme_bw(base_size = 16) +
  theme(axis.title = element_text(size = 20, face = "bold"),
        axis.text = element_text(size = 16, color = "black"),
        legend.title = element_text(size = 16, face = "bold"),
        legend.text = element_text(size = 14))

# PCA 1: analysis group
p1 <- plotPCA(vsd, intgroup = "AnalysisGroup") +
  scale_color_manual(values = c("Normal" = "#F8766D",
                                "Basal_Tumor" = "#00BA38",
                                "LumA_Tumor" = "#619CFF")) +
  pca_theme
print(p1)

# PCA 2: tissue source site (characters 6-7 of the TCGA barcode)
vsd$tissue_site <- factor(substr(colnames(vsd), 6, 7))
p2 <- plotPCA(vsd, intgroup = "tissue_site") + pca_theme
print(p2)

# PCA 3: preservation method (FFPE / OCT) and tissue type
preservation <- ifelse(is.na(vsd$preservation_method), "Unknown",
                       as.character(vsd$preservation_method))
vsd$sample_preservation <- paste0(preservation, ":",
                                  ifelse(vsd$AnalysisGroup == "Normal", "Normal", "Tumor"))
p3 <- plotPCA(vsd, intgroup = "sample_preservation") + pca_theme
print(p3)


# ---- Differential expression results ----
get_results <- function(group1, group2) {
  res <- as.data.frame(results(dds, contrast = c("AnalysisGroup", group1, group2)))
  res$Ensembl_ID <- rownames(res)
  res$gene_symbol <- gene_metadata$gene_name[match(res$Ensembl_ID, gene_metadata$gene_id)]
  res
}

res_Basal_vs_Normal <- get_results("Basal_Tumor", "Normal")
res_LumA_vs_Normal  <- get_results("LumA_Tumor", "Normal")
res_Basal_vs_LumA   <- get_results("Basal_Tumor", "LumA_Tumor")


# ---- EXT1 and syndecan expression ----
target_genes <- c("EXT1", "SDC1", "SDC2", "SDC3", "SDC4")
sdc_genes <- c("SDC1", "SDC2", "SDC3", "SDC4")

target_ids <- gene_metadata$gene_id[match(target_genes, gene_metadata$gene_name)]
stopifnot(!anyNA(target_ids), all(target_ids %in% rownames(vsd)))

exp_df <- as.data.frame(t(assay(vsd)[target_ids, ]))
colnames(exp_df) <- target_genes
exp_df$AnalysisGroup <- vsd$AnalysisGroup
exp_df$barcode <- colnames(vsd)


# ---- Spearman correlation EXT1 vs each SDC, per group 
cor_results_list <- list()

for (grp in levels(exp_df$AnalysisGroup)) {
  sub_data <- filter(exp_df, AnalysisGroup == grp)

  for (gene in sdc_genes) {
    test <- cor.test(sub_data$EXT1, sub_data[[gene]], method = "spearman", exact = FALSE)

    cor_results_list[[length(cor_results_list) + 1]] <- data.frame(
      Subtype = grp,
      Gene1 = "EXT1",
      Gene2 = gene,
      Correlation = unname(test$estimate),
      P_value = test$p.value,
      N = sum(complete.cases(sub_data$EXT1, sub_data[[gene]])))
  }
}

correlation_results <- bind_rows(cor_results_list) %>%
  mutate(P_adj = p.adjust(P_value, method = "BH"))


# ---- Compare correlations between groups (Fisher z-test) ----
# Variance of z for Spearman rho: (1 + rho^2/2) / (n - 3)  (Bonett & Wright, 2000)
fisher_z_diff <- function(r1, n1, r2, n2) {
  se <- sqrt((1 + r1^2 / 2) / (n1 - 3) + (1 + r2^2 / 2) / (n2 - 3))
  (atanh(r1) - atanh(r2)) / se
}

comparisons <- list(c("LumA_Tumor", "Normal"),
                    c("Basal_Tumor", "LumA_Tumor"),
                    c("Basal_Tumor", "Normal"))

diff_list <- list()
for (pair in comparisons) {
  a <- filter(correlation_results, Subtype == pair[1])
  b <- filter(correlation_results, Subtype == pair[2])
  ab <- inner_join(a, b, by = c("Gene1", "Gene2"), suffix = c("_1", "_2"))

  diff_list[[length(diff_list) + 1]] <- data.frame(
    Gene1 = ab$Gene1,
    Gene2 = ab$Gene2,
    Comparison = paste(pair[1], "vs", pair[2]),
    r1 = ab$Correlation_1,
    r2 = ab$Correlation_2,
    z_score = fisher_z_diff(ab$Correlation_1, ab$N_1, ab$Correlation_2, ab$N_2))
}

diff_table <- bind_rows(diff_list) %>%
  mutate(p_value_diff = 2 * pnorm(-abs(z_score)),
         p_adj_diff = p.adjust(p_value_diff, method = "BH"))


# ---- Bar plots of correlation differences ----

diff_table <- diff_table %>%
  mutate(Pair_Label = paste(Gene1, "-", Gene2),
         Sig_Stars = case_when(p_adj_diff < 0.001 ~ "***",
                               p_adj_diff < 0.01 ~ "**",
                               p_adj_diff < 0.05 ~ "*",
                               TRUE ~ "ns"),
         Color_Group = case_when(p_adj_diff < 0.05 & z_score > 0 ~ "Positive Significant",
                                 p_adj_diff < 0.05 & z_score < 0 ~ "Negative Significant",
                                 TRUE ~ "Non-Significant"),
         label_y = ifelse(z_score >= 0, z_score + 0.35, z_score - 0.45))

custom_colors <- c("Positive Significant" = "#e31a1c",
                   "Negative Significant" = "#2b8cbe",
                   "Non-Significant" = "black")

plot_diff <- function(comparison, title) {
  diff_table %>%
    filter(Comparison == comparison) %>%
    ggplot(aes(x = reorder(Pair_Label, z_score), y = z_score, fill = Color_Group)) +
    geom_col(width = 0.55) +
    geom_text(aes(y = label_y, label = Sig_Stars), size = 5, fontface = "bold") +
    coord_flip() +
    scale_fill_manual(values = custom_colors) +
    theme_bw(base_size = 12) +
    theme(panel.grid.minor = element_blank(),
          plot.title = element_text(face = "bold", hjust = 0.5),
          plot.subtitle = element_text(hjust = 0.5)) +
    labs(title = title,
         subtitle = "Change in EXT1-Syndecan Correlation",
         x = "Gene Pairs", y = "Z-score of Correlation Difference",
         fill = "Significance (BH-adjusted)")
}

plot_lum_norm   <- plot_diff("LumA_Tumor vs Normal", "LumA Tumor vs  Normal")
plot_basal_lum  <- plot_diff("Basal_Tumor vs LumA_Tumor", "Basal Tumor vs LumA Tumor")
plot_basal_norm <- plot_diff("Basal_Tumor vs Normal", "Basal Tumor vs  Normal")

print(plot_lum_norm)
print(plot_basal_lum)
print(plot_basal_norm)


# ---- Scatter plots EXT1 vs SDC, per group 
group_order <- c("Normal", "LumA_Tumor", "Basal_Tumor")

plot_long <- exp_df %>%
  pivot_longer(cols = all_of(sdc_genes), names_to = "SDC_Gene", values_to = "SDC_Expression") %>%
  mutate(AnalysisGroup = factor(AnalysisGroup, levels = group_order))

# Labels taken from correlation_results (same values as above)
cor_labels <- correlation_results %>%
  transmute(SDC_Gene = Gene2,
            AnalysisGroup = factor(Subtype, levels = group_order),
            label = sprintf("rho = %.3f\nadj. p = %.3g", Correlation, P_adj),
            text_color = case_when(P_adj < 0.05 & Correlation > 0 ~ "#e31a1c",
                                   P_adj < 0.05 & Correlation < 0 ~ "#2b8cbe",
                                   TRUE ~ "black"))

p_scatter <- ggplot(plot_long, aes(x = EXT1, y = SDC_Expression, color = AnalysisGroup)) +
  geom_point(alpha = 0.4, size = 1.5) +
  geom_smooth(method = "lm", formula = y ~ x, color = "black", se = FALSE, linewidth = 0.8) +
  geom_text(data = cor_labels,
            aes(x = -Inf, y = Inf, label = label),
            colour = cor_labels$text_color,
            hjust = -0.1, vjust = 1.2, size = 5.5, fontface = "bold",
            inherit.aes = FALSE) +
  facet_grid(SDC_Gene ~ AnalysisGroup, scales = "free") +
  scale_color_manual(values = c("Normal" = "#2ca25f",
                                "LumA_Tumor" = "#2b8cbe",
                                "Basal_Tumor" = "#dd1c77")) +
  theme_bw(base_size = 14) +
  labs(title = "Co-expression of EXT1 and syndecans in breast cancer subtypes",
       subtitle = "Spearman correlation (VST-normalised counts, BH-adjusted p)",
       x = "EXT1 Expression", y = "Syndecan Expression") +
  theme(legend.position = "none",
        strip.text = element_text(face = "bold", size = 14),
        axis.title = element_text(face = "bold", size = 14),
        axis.text = element_text(size = 12),
        plot.title = element_text(face = "bold", size = 16, hjust = 0.5),
        plot.subtitle = element_text(size = 13, hjust = 0.5),
        panel.spacing = unit(1, "lines"))
print(p_scatter)


# ---- Purity-adjusted correlation (tumours only) ----
# Consensus purity estimate (CPE; Aran et al., 2015)  taken with TCGAbiolinks
data("Tumor.purity", package = "TCGAbiolinks")

brca_purity <- Tumor.purity %>%
  filter(Cancer.type == "BRCA") %>%
  mutate(sample_prefix = substr(Sample.ID, 1, 15),
         CPE = as.numeric(gsub(",", ".", as.character(CPE)))) %>%   # decimal comma in source
  filter(!is.na(CPE)) %>%
  distinct(sample_prefix, .keep_all = TRUE) %>%
  dplyr::select(sample_prefix, CPE)

cor_purity_df <- exp_df %>%
  filter(AnalysisGroup %in% c("LumA_Tumor", "Basal_Tumor")) %>%
  mutate(sample_prefix = substr(barcode, 1, 15),
         AnalysisGroup = droplevels(AnalysisGroup)) %>%
  inner_join(brca_purity, by = "sample_prefix")

table(cor_purity_df$AnalysisGroup)

# Spearman before and after adjusting for purity, on the same samples
partial_cor_list <- list()

for (grp in c("LumA_Tumor", "Basal_Tumor")) {
  sub_data <- filter(cor_purity_df, AnalysisGroup == grp)

  for (gene in sdc_genes) {
    valid_df <- na.omit(data.frame(EXT1 = sub_data$EXT1, target = sub_data[[gene]], CPE = sub_data$CPE))

    raw_test <- cor.test(valid_df$EXT1, valid_df$target, method = "spearman", exact = FALSE)
    pcor_res <- pcor.test(valid_df$EXT1, valid_df$target, valid_df$CPE, method = "spearman")

    partial_cor_list[[length(partial_cor_list) + 1]] <- data.frame(
      Subtype = grp,
      Gene1 = "EXT1",
      Gene2 = gene,
      N_matched = nrow(valid_df),
      Unadjusted_Rho = unname(raw_test$estimate),
      Unadjusted_P = raw_test$p.value,
      Purity_Adj_Rho = pcor_res$estimate,
      Purity_Adj_P = pcor_res$p.value)
  }
}

purity_adjusted_results <- bind_rows(partial_cor_list) %>%
  mutate(Unadjusted_P_adj = p.adjust(Unadjusted_P, method = "BH"),
         Purity_Adj_P_adj = p.adjust(Purity_Adj_P, method = "BH"))
print(purity_adjusted_results, digits = 4)





# ---- Citations and session info ----
citation("TCGAbiolinks")
citation("SummarizedExperiment")
citation("DESeq2")
citation("dplyr")
citation("tidyr")
citation("ppcor")
citation("ggplot2")
sessionInfo()
