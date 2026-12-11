# TMBH_PDAC_All_Plots.R
# Copyright (C) 2026 Lestat Ali
# 
# This program is free software: you can redistribute it and/or modify
# it under the terms of the GNU General Public License as published by
# the Free Software Foundation, either version 3 of the License, or
# (at your option) any later version.
# 
# This program is distributed in the hope that it will be useful,
# but WITHOUT ANY WARRANTY; without even the implied warranty of
# MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
# GNU General Public License for more details.
# 
# You should have received a copy of the GNU General Public License
# along with this program.  If not, see <https://www.gnu.org/licenses/>.

library(Seurat)
library(ggplot2)
library(MAST)
library(fgsea)
library(data.table)
library(ggrepel)
library(ggpp)
library(see)
library(outliers)
library(ggpattern)

stub <- function() {}
get_current_path <- function() {
  cmdArgs <- commandArgs(trailingOnly = FALSE)
  if (length(grep("^-f$", cmdArgs)) > 0) {
    # R console option
    normalizePath(dirname(cmdArgs[grep("^-f", cmdArgs) + 1]))[1]
  } else if (length(grep("^--file=", cmdArgs)) > 0) {
    # Rscript/R console option
    scriptPath <- normalizePath(dirname(sub("^--file=", "", cmdArgs[grep("^--file=", cmdArgs)])))[1]
  } else if (Sys.getenv("RSTUDIO") == "1") {
    # RStudio
    dirname(rstudioapi::getSourceEditorContext()$path)
  } else if (is.null(attr(stub, "srcref")) == FALSE) {
    # 'source'd via R console
    dirname(normalizePath(attr(attr(stub, "srcref"), "srcfile")$filename))
  } else {
    stop("Cannot find file path")
  }
}

setwd(get_current_path())

source("LA_Common_Plotting_Utilities.R")

#### Data Dependencies ####

# Copy provided locally for convenience, matching MSigDB
load("reference/hallmark_pathways.RData")

# Generate the following with TMBH_PDAC_SingleCell_Processing.R
msi_tumor_t_seurat <- readRDS("processed_data/msi_tumor_t_seurat.Rds")
msi_tumor_nont_seurat <- readRDS("processed_data/msi_tumor_nont_seurat.Rds")
msi_gct_tumor_t_seurat <- readRDS("processed_data/msi_gct_tumor_t_seurat.Rds")
msi_blood_t_seurat <- readRDS("processed_data/msi_blood_t_seurat.Rds")
msi_gct_tumor_tcr_cell_df <- read.csv("processed_data/msi_gct_tumor_tcr_cell_df.csv", row.names = 1)
msi_tumor_tcr_cell_df <- read.csv("processed_data/msi_tumor_tcr_cell_df.csv", row.names = 1)
msi_blood_tcr_cell_df <- read.csv("processed_data/msi_blood_tcr_cell_df.csv", row.names = 1)
msi_blood_gzmh_cells <- read.csv("processed_data/msi_blood_gzmh_cells.csv")$x
tumor_t_act_tx_hi_v_low_deg_df <- read.csv("processed_data/tumor_t_act_tx_hi_v_low_deg_df.csv", row.names = 1)
tumor_t_act_tx_all_deg_df <- read.csv("processed_data/tumor_t_act_tx_all_deg_df.csv", row.names = 1)
tumor_t_res_tx_deg_df <- read.csv("processed_data/tumor_t_res_tx_deg_df.csv", row.names = 1)
t_act_hgsea_df <- read.csv("processed_data/t_act_hgsea_df.csv", row.names = 1)
t_res_hgsea_df <- read.csv("processed_data/t_res_hgsea_df.csv", row.names = 1)
msi_xmatch_plus_clonotype_df <- read.csv("processed_data/msi_xmatch_plus_clonotype_df.csv", row.names = 1)
msi_blood_xmatch_tr_vs_ntr_deg_df <- read.csv("processed_data/msi_blood_xmatch_tr_vs_ntr_deg_df.csv", row.names = 1)
msi_blood_xmatch_vs_eff_deg_df <- read.csv("processed_data/msi_blood_xmatch_vs_eff_deg_df.csv", row.names = 1)
blood_gmzh_on_vs_off_combined_deg_df <- read.csv("processed_data/blood_gmzh_on_vs_off_combined_deg_df.csv", row.names = 1)
blood_hi_gzmh_on_vs_off_deg <- read.csv("processed_data/blood_hi_gzmh_on_vs_off_deg.csv", row.names = 1)
blood_low_gzmh_on_vs_off_deg <- read.csv("processed_data/blood_low_gzmh_on_vs_off_deg.csv", row.names = 1)
msi_blood_xmatch_roc_df <- read.csv("processed_data/msi_blood_xmatch_roc_df.csv", row.names = 1)

# Generate the following with TMBH_PDAC_AlphaFold_Processing.R
af3_mvr_fitted_df <- read.csv("processed_data/alphafold3/af3_mvr_fitted_df.csv", row.names = 1)

# Generate with the Python package tcrdist3: 
# TCRrep(..., organism = 'human', chains = ['alpha','beta'], compute_distances = TRUE) 
tcrdist_all_tact_tres_pairs_df <- read.csv("processed_data/tcrdist_all_tact_tres_pairs_df.csv", row.names = 1)

# Provided statically, no script needed
msi_vs_mss_deg_df <- read.csv("processed_data/deg_MMRd_vs_MMRp_TMB_L.csv")
p3952_cea_df <- read.csv("processed_data/P3952_CEA.csv")
p3952_wes_df <- read.csv("processed_data/P3952_WES.csv")
blood_meta_df <- read.csv("blood_metadata.csv", colClasses = "character")


#### 2F: Caris MMRd DEG Volcano ####

rownames(msi_vs_mss_deg_df) <- msi_vs_mss_deg_df$X
colnames(msi_vs_mss_deg_df) <- c("Gene", "MMRd.TPM", "MMRp.TPM", "p_val", "p_val_adj")
msi_vs_mss_deg_df$FC <- (msi_vs_mss_deg_df$MMRd.TPM + 1) / (msi_vs_mss_deg_df$MMRp.TPM + 1)
msi_vs_mss_deg_df$avg_log2FC <- log2(msi_vs_mss_deg_df$FC)

# preview
draw_volcano(msi_vs_mss_deg_df, 
             n_label = 30, 
             up_color = "orange", 
             dn_color = "grey30")

draw_volcano(msi_vs_mss_deg_df, 
             label = F,  
             up_color = "orange", 
             dn_color = "grey30",
             save = "MSI_vs_MSS_nolabel_2F")



#### 3B: Tumor UMAP - Clusters ####

msi_tt_cluster_colors <- default_cluster_color_panel

msi_tt_cluster_colors["0"] <- "cyan4"    # T-M
msi_tt_cluster_colors["1"] <- "steelblue3" # T-res
msi_tt_cluster_colors["2"] <- "grey75"    # T-apo
msi_tt_cluster_colors["3"] <- "skyblue2"   # T-em
msi_tt_cluster_colors["4"] <- "khaki2"   # T-N
msi_tt_cluster_colors["5"] <- "lightsalmon3"   # Treg
msi_tt_cluster_colors["6"] <- "#68397A"   # NK-CD16+ 
msi_tt_cluster_colors["7"] <- "hotpink3"  # T-act
msi_tt_cluster_colors["8"] <- "#5C8691"   # NK-CD16-
msi_tt_cluster_colors["9"] <- "skyblue4"  # T-tex
msi_tt_cluster_colors["10"] <- "grey35" # unknown
msi_tt_cluster_colors["11"] <- "#DF0000"  # cycling
msi_tt_cluster_colors["12"] <- "white"    # myeloid/B contaminant (not shown)

# preview
draw_cluster_umap(msi_tumor_t_seurat, 
                  colors = msi_tt_cluster_colors, 
                  pt_size = 0.6, 
                  alpha = 0.9, 
                  label = T)

draw_cluster_umap(msi_tumor_t_seurat, 
                  colors = msi_tt_cluster_colors, 
                  pt_size = 0.6, 
                  alpha = 0.9, 
                  label = F, 
                  save = "blank_3B")


#### 3C: Tumor UMAP - Reactivity ####

draw_meta_cat_umap(msi_tumor_t_seurat, 
                   "TRClass", 
                   colors = c("grey80", "bisque2", "grey20"), 
                   pt_size = 0.7, 
                   alpha = 0.75, 
                   bg_fg = T, 
                   fg_multiplier = 1.1, 
                   show_legend = F, 
                   save = "3C")


#### 3D: Tumor UMAP - Clonal Expansion  ####


# preview
draw_clonal_expansion_umap(msi_tumor_t_seurat, 
                           msi_tumor_tcr_cell_df,
                           max_cells = 175,
                           pt_size = 0.7)

draw_clonal_expansion_umap(msi_tumor_t_seurat,
                           msi_tumor_tcr_cell_df,
                           max_cells = 175,
                           pt_size = 0.7,
                           save = "t_3D")


#### 3E: TEX vs RES vs ACT Markers - Violins  ####

draw_tcell_expression_violins <- function(gene, save = F) {
  tcell_violin_exp_df <- data.frame(msi_tumor_t_seurat$RNA$data[gene, ])
  colnames(tcell_violin_exp_df) <- c("Exp")
  tcell_violin_exp_df$Cell <- rownames(tcell_violin_exp_df)
  tcell_violin_exp_df$Cluster <- Idents(msi_tumor_t_seurat)
  tcell_violin_exp_df <- subset(tcell_violin_exp_df, Cluster %in% c(1, 7, 9))
  tcell_violin_exp_df$Cluster <- factor(tcell_violin_exp_df$Cluster, levels = c(1, 9, 7))
  
  tcell_violin_plot <- ggplot(tcell_violin_exp_df, aes(x = Cluster, y = Exp, fill = Cluster, color = Cluster)) +
    geom_jitter(shape = 16, width = 0.2, alpha = 0.3) +
    geom_violin(alpha = 0.95) +
    scale_fill_manual(values = msi_tt_cluster_colors, aesthetics = c("color", "fill"), guide = "none") +
    scale_y_continuous(name = "Expression (log)", expand = expansion(0)) +
    scale_x_discrete(name = "", labels = c("RES", "EX", "ACT")) + 
    ggtitle(gene) +
    theme_la() +
    theme(axis.line.x = element_line(),
          axis.line.y = element_line(arrow = arrow(length = unit(10, "pt"))),
          axis.title.y = element_blank(),
          axis.text.y = element_text(size = 16),
          axis.text.x = element_text(size = 20),
          plot.title = element_text(hjust = 0.5, size = 21))
  
  if (save) {
    .save_plot(paste0("plots/", gene, "_violins"), tcell_violin_plot, width = 4, height = 4.2)
  }
  
  tcell_violin_plot
}

tcell_violin_genes <- c("GZMB", "PRF1", "GZMH", 
                        "TOX", "PDCD1", "LAG3", 
                        "CX3CR1", "ZNF683", "CXCL13")

for (g in tcell_violin_genes) {
  draw_tcell_expression_violins(g, save = T)
}


#### 3F: Tumor-Blood Clonotype Expansion - Scatterplots  ####

draw_xmatch_freq_scatterplot <- function(tumor_cluster, save = NULL) {
  plot_data <- subset(msi_xmatch_plus_clonotype_df, DominantTumorCluster == tumor_cluster)
  xmatch_freq_scatterplot <- ggplot(plot_data, aes(x = FreqTumor, y = FreqBlood)) +
    geom_hline(yintercept = 0, color = "grey90") +
    geom_vline(xintercept = 0, color = "grey90") +
    geom_point(alpha  = 0.7, aes(size = FreqTumor), color = msi_tt_cluster_colors[as.character(tumor_cluster)]) +
    geom_smooth(method = "lm", se = F, linetype = "dashed", fullrange = T, size = 0.8, color = "grey50") +
    scale_size(guide = "none", range = c(1.5, 6)) + 
    scale_y_continuous(limits = c(0, 650), trans = "sqrt", expand = expansion(mult = c(0.05, 0.1))) +
    scale_x_continuous(limits = c(0, 325),trans = "sqrt", expand = expansion(mult = c(0.05, 0.1))) +
    xlab("Number of clones in tumor") +
    ylab("Number of clones in blood") +
    theme_la_bar() +
    theme(axis.title.x = element_blank(),
          axis.title.y = element_blank(),
          axis.line.y = element_line(arrow = arrow(length = unit(8, "pt"))),
          axis.line.x = element_line(arrow = arrow(length = unit(8, "pt"))))
  if (!is.null(save)) {
    .save_plot(paste0("plots/", save, "_xmatch_freq_scatterplot"), xmatch_freq_scatterplot, width = 3, height = 3)
  }
  
  corr <- cor.test(plot_data$FreqTumor, plot_data$FreqBlood, method = "spearman")
  print(paste0("Rho: ", corr$estimate, " P = ", corr$p.value))
  
  xmatch_freq_scatterplot
}

# preview
draw_xmatch_freq_scatterplot(1) # T_res
draw_xmatch_freq_scatterplot(9) # T_tex
draw_xmatch_freq_scatterplot(7) # T_act
draw_xmatch_freq_scatterplot(3) # T_em

draw_xmatch_freq_scatterplot(1, save = "res") # T_res
draw_xmatch_freq_scatterplot(9, save = "tex") # T_tex
draw_xmatch_freq_scatterplot(7, save = "act") # T_act
draw_xmatch_freq_scatterplot(3, save = "em") # T_em


#### 4A: Tumor Composition Differences by Group - Barplots  ####

msi_group_colors <- c("HiUntx" = "brown4", "HiTx" = "gold2", "LowUntx" = "snow2", "LowTx" = "grey65")

msi_group_pt_mapping_df <- data.frame(Patient = msi_tumor_t_seurat$Patient, Group = msi_tumor_t_seurat$TMBTxClass)
msi_group_pt_mapping_df <- msi_group_pt_mapping_df[!duplicated(msi_group_pt_mapping_df),]
msi_group_pt_map <- msi_group_pt_mapping_df$Group
names(msi_group_pt_map) <- msi_group_pt_mapping_df$Patient

# Attention: maintain uniform nomenclature with H8's clustering
cluster_num_to_label <- c("6" = "NK", "8" = "NK", "7" = "TACT", "1" = "TRES", "9" = "TEX", "3" = "TEM", 
                          "2" = "TAPO", "10" = "TAPO", "5" = "TREG", "0" = "TM", "11" = "TPROL")
msi_tumor_cell_ids_df <- data.frame("Cell" = Cells(msi_tumor_t_seurat),
                                    "ClusterID" = Idents(msi_tumor_t_seurat),
                                    "PatientID" = msi_tumor_t_seurat$Patient)
msi_tumor_cell_ids_df <- subset(msi_tumor_cell_ids_df, ClusterID %in% as.numeric(names(cluster_num_to_label)) & PatientID != "H8")
msi_tumor_cell_ids_df$ClusterID <- cluster_num_to_label[as.character(msi_tumor_cell_ids_df$ClusterID)]
  
# Attention: maintain uniform nomenclature with all other patient clustering
h8_cluster_num_to_label <- c("0" = "TACT", "1" = "TM", "2" = "NK", "3" = "TPROL", "4" = "TRES", "5" = "TAPO", "6" = "TREG")
msi_h8_tumor_cell_ids_df <- data.frame("Cell" = Cells(msi_gct_tumor_t_seurat),
                                       "ClusterID" = Idents(msi_gct_tumor_t_seurat),
                                       "PatientID" = "H8")
msi_h8_tumor_cell_ids_df <- subset(msi_h8_tumor_cell_ids_df, ClusterID %in% as.numeric(names(h8_cluster_num_to_label)))
msi_h8_tumor_cell_ids_df$ClusterID <- h8_cluster_num_to_label[as.character(msi_h8_tumor_cell_ids_df$ClusterID)]
msi_tumor_cell_ids_df <- rbind(msi_tumor_cell_ids_df, msi_h8_tumor_cell_ids_df)

per_pt_sample_size <- table(msi_tumor_t_seurat$Patient)
per_pt_sample_size["H8"] <- ncol(msi_gct_tumor_t_seurat)
per_pt_sample_size <- as.vector(per_pt_sample_size)

ordered_phenotypes <- c("NK", "TACT", "TRES", "TEX", "TEM", "TPROL", "TREG", "TM", "TAPO")
msi_tumor_cell_ids_df$ClusterID <- factor(msi_tumor_cell_ids_df$ClusterID, levels = ordered_phenotypes)

msi_tumor_cluster_patient_df <- aggregate(Cell ~ ClusterID + PatientID, data = msi_tumor_cell_ids_df, FUN = length, drop = F)
msi_tumor_cluster_patient_df$Group <- factor(msi_group_pt_map[msi_tumor_cluster_patient_df$PatientID], 
                                             levels = c("LowUntx", "LowTx", "HiUntx", "HiTx"))
msi_tumor_cluster_patient_df$Size <- unlist(lapply(per_pt_sample_size, rep, length(unique(msi_tumor_cell_ids_df$ClusterID))))
msi_tumor_cluster_patient_df$Percent <- 100 * msi_tumor_cluster_patient_df$Cell / msi_tumor_cluster_patient_df$Size

# Prep aggregate stats
msi_tumor_cluster_group_df <- aggregate(Percent ~ Group + ClusterID, msi_tumor_cluster_patient_df, FUN = mean, drop = F)
colnames(msi_tumor_cluster_group_df)[3] <- "PercentMean"
msi_tumor_cluster_group_df$PercentSEM <- aggregate(Percent ~ Group + ClusterID, msi_tumor_cluster_patient_df, FUN = sem, drop = F)[,3]

# Plot
msi_tumor_cluster_group_barplot <- ggplot(msi_tumor_cluster_group_df, aes(x = ClusterID, y = PercentMean)) + 
  geom_errorbar(aes(ymin = PercentMean - PercentSEM, ymax = PercentMean + PercentSEM, group = Group), 
                color = "grey50", width = 0.4, position = position_dodge(width = 0.8)) +
  geom_bar(aes(fill = Group, group = Group, color = Group), 
           color = NA, alpha = 1, position = position_dodge2(padding = 0), stat = "identity", width = 0.8) +
  scale_fill_manual(values = msi_group_colors,  guide = "none", aesthetics = c("color", "fill")) +
  scale_y_continuous(expand = expansion(add = c(0, 6)), name = "% of Patient Cells", position = "left") +
  theme_la_bar() +
  theme(axis.title.x = element_blank(),
        axis.title.y = element_blank(),
        axis.text.x = element_blank(),
        axis.text.y = element_text(size = 11),
        axis.line.y = element_line(arrow = arrow(length = unit(0.1, "in"))))
msi_tumor_cluster_group_barplot
.save_plot("plots/msi_tumor_cluster_group_barplot", msi_tumor_cluster_group_barplot, width = 6, height = 3.8)

for (phenotype in ordered_phenotypes)  {
  print(paste0("--- Testing differences in: ", phenotype))
  print(wilcox.test(subset(msi_tumor_cluster_patient_df, ClusterID == phenotype & Group %in% c("LowTx", "LowUntx"))$Percent, 
                    subset(msi_tumor_cluster_patient_df, ClusterID == phenotype & Group == "HiTx")$Percent))
}


#### 4A: Tumor UMAP - Groups  ####

# cluster 12 myeloid/B contaminant
tumor_embeddings_df <- as.data.frame(Embeddings(msi_tumor_t_seurat[, Idents(msi_tumor_t_seurat) != 12], "umap"))
tumor_embeddings_df$TMBTxClass <- as.character(msi_tumor_t_seurat$TMBTxClass[Idents(msi_tumor_t_seurat) != 12])

msi_tumor_group_plot <- ggplot(data = tumor_embeddings_df, aes(x = umap_1, y = umap_2, color = TMBTxClass, fill = TMBTxClass)) +
  geom_point(data = subset(tumor_embeddings_df, TMBTxClass == "LowUntx"), shape = 16, alpha = 0.7, size = 1) +
  geom_point(data = subset(tumor_embeddings_df, TMBTxClass == "HiTx"), shape = 16, alpha = 0.7, size = 1) +
  geom_point(data = subset(tumor_embeddings_df, TMBTxClass == "LowTx"), shape = 16, alpha = 0.8, size = 1) +
  geom_point(data = subset(tumor_embeddings_df, TMBTxClass == "HiUntx"), shape = 16, alpha = 0.8, size = 1.1) +
  scale_color_manual(values = msi_group_colors, guide = "none") + 
  scale_fill_manual(values = msi_group_colors, guide = "none") +
  xlab("UMAP Dim 1") + 
  ylab("UMAP Dim 2") +
  theme_la_umap() 
msi_tumor_group_plot

.save_plot("plots/MSItumor_unified_tx_group_umap_4A", msi_tumor_group_plot, EMBEDDING_WIDTH, EMBEDDING_HEIGHT)


#### 4B: Tumor UMAPs - Cycling Clonotypes ####

# cluster 12 myeloid/B contaminant
msi_tumor_embeddings_df <- .get_embeddings(msi_tumor_t_seurat[, Idents(msi_tumor_t_seurat) != 12], "umap")
msi_tumor_embeddings_df$Patient <- msi_tumor_t_seurat$Patient[Idents(msi_tumor_t_seurat) != 12]
msi_tumor_embeddings_df$IsCycling <- msi_tumor_t_seurat$IsCycling[Idents(msi_tumor_t_seurat) != 12]

draw_tumor_clonotype_cycling_plot <- function(pts, save = NULL) {
  tumor_cycling_plot <- ggplot(msi_tumor_embeddings_df, aes(x = umap_1, y = umap_2)) +
    geom_point(data = subset(msi_tumor_embeddings_df, !IsCycling), 
               shape = 21, colour = "ivory2", fill = "ivory2", alpha = 0.3, size = 1) +
    geom_point(data = subset(msi_tumor_embeddings_df, Patient %in% pts & IsCycling), 
               shape = 21, colour = "firebrick1", fill = "firebrick1", alpha = 0.6, size = 1.5) +
    guides(colour = "none") +
    theme_la_umap()
  if (!is.null(save)) {
    .save_plot(paste0("plots/tumor_", save,"_cycling_plot"), tumor_cycling_plot, width = EMBEDDING_WIDTH, height = EMBEDDING_HEIGHT)
  }
  tumor_cycling_plot
}

tmb_hi_untx_tumor_patients <- unique(msi_tumor_t_seurat$Patient[msi_tumor_t_seurat$TMBTxClass == "HiUntx"])
tmb_hi_tx_tumor_patients <- unique(msi_tumor_t_seurat$Patient[msi_tumor_t_seurat$TMBTxClass == "HiTx"])
tmb_hi_tumor_patients <- union(tmb_hi_untx_tumor_patients, tmb_hi_tx_tumor_patients)

tmb_lo_untx_tumor_patients <- unique(msi_tumor_t_seurat$Patient[msi_tumor_t_seurat$TMBTxClass == "LowUntx"])
tmb_lo_tx_tumor_patients <- unique(msi_tumor_t_seurat$Patient[msi_tumor_t_seurat$TMBTxClass == "LowTx"])
tmb_lo_tumor_patients <- union(tmb_lo_tx_tumor_patients, tmb_lo_untx_tumor_patients)

# preview
draw_tumor_clonotype_cycling_plot(tmb_hi_tumor_patients)
draw_tumor_clonotype_cycling_plot(tmb_lo_tumor_patients)
draw_tumor_clonotype_cycling_plot(tmb_hi_untx_tumor_patients)
draw_tumor_clonotype_cycling_plot(tmb_lo_untx_tumor_patients)
draw_tumor_clonotype_cycling_plot(tmb_hi_tx_tumor_patients)
draw_tumor_clonotype_cycling_plot(tmb_lo_tx_tumor_patients)

# save
draw_tumor_clonotype_cycling_plot(tmb_hi_tx_tumor_patients, "Hi")
draw_tumor_clonotype_cycling_plot(tmb_lo_tx_tumor_patients, "Low")
draw_tumor_clonotype_cycling_plot(tmb_lo_untx_tumor_patients, "Low-Untx")


#### 4C: Cycling Clone Phenotypes Barplot ####

get_cycling_cluster_breakdown <- function(some_seurat, group = "") {
  print(paste0("Summarizing ", ncol(some_seurat), " cells..."))
  cycling_counts_df <- aggregate(IsCycling ~ seurat_clusters, some_seurat@meta.data, FUN = sum)
  total_cycling <- sum(cycling_counts_df$IsCycling)
  breakout_clusters <- c(1, 3, 7, 9) # T-res, T-em, T-act, and T-tex
  cluster_names <- c("1" = "Tres", "3" = "Tem", "7" = "Tact", "9" = "Tex", "Other" = "Other")
  nonbreakout_cycling <- sum(subset(cycling_counts_df, !(seurat_clusters %in% breakout_clusters))$IsCycling)
  cycling_counts_df <- rbind(cycling_counts_df, data.frame("seurat_clusters" = "Other", "IsCycling" = nonbreakout_cycling))
  cycling_counts_df$PercentCycling <- round(100 * cycling_counts_df$IsCycling / total_cycling, 1)
  cycling_counts_df <- subset(cycling_counts_df, seurat_clusters %in% c(breakout_clusters, "Other"))
  cycling_counts_df$seurat_clusters <- cluster_names[as.character(cycling_counts_df$seurat_clusters)]
  cycling_counts_df$Group <- group
  cycling_counts_df
}

cycling_breakdown_df <- rbind(get_cycling_cluster_breakdown(subset(msi_tumor_t_seurat, Patient %in% tmb_hi_tx_tumor_patients), group = "HT"),
                              get_cycling_cluster_breakdown(subset(msi_tumor_t_seurat, Patient %in% tmb_hi_untx_tumor_patients), group = "HUT"),
                              get_cycling_cluster_breakdown(subset(msi_tumor_t_seurat, Patient %in% tmb_lo_tx_tumor_patients), group = "LT"),
                              get_cycling_cluster_breakdown(subset(msi_tumor_t_seurat, Patient %in% tmb_lo_untx_tumor_patients), group = "LUT"))

cycling_breakdown_df$Group <- factor(cycling_breakdown_df$Group, levels = c("LUT", "HUT", "LT", "HT"))

cycling_breakdown_bar_plot <- ggplot(cycling_breakdown_df, aes(x = Group, y = PercentCycling)) +
  geom_col_pattern(aes(pattern_type = seurat_clusters, pattern_fill = seurat_clusters), 
                   pattern = "magick", color = "white", fill = "white", linewidth = 0.5, width = 0.7) +
  scale_y_continuous(expand = expansion(0)) +
  scale_pattern_type_manual(values = c("Tres" = "gray0",
                                       "Tem" = "gray0",
                                       "Tact" = "gray0",
                                       "Tex" = "gray0",
                                       "Other" = "right45"), 
                            guide = "none") +
  scale_pattern_fill_manual(values = c("Tres" = "steelblue3",
                               "Tem" = "skyblue2",
                               "Tact" = "hotpink3",
                               "Tex" = "steelblue4",
                               "Other" = "firebrick1"), 
                            guide = "none") +
  theme_la_bar() +
  theme(axis.title.y = element_blank(),
        axis.title.x = element_blank(),
        axis.text.x = element_blank(),
        axis.text.y = element_blank()) 
cycling_breakdown_bar_plot

.save_plot("plots/cycling_breakdown_bar_plot", cycling_breakdown_bar_plot, width = 3, height = 8)


#### 4D: Tumor GSEA T_act ####

# preview
draw_gsea_pathway_running_plot(hallmark_pathways[["HALLMARK_INTERFERON_GAMMA_RESPONSE"]], 
                               tumor_t_act_tx_hi_v_low_deg_df, 
                               show_lfc_gradient = F, 
                               hide_axis_labels = T)

# save
draw_gsea_pathway_running_plot(hallmark_pathways[["HALLMARK_INTERFERON_GAMMA_RESPONSE"]], 
                               tumor_t_act_tx_hi_v_low_deg_df, 
                               show_lfc_gradient = F, 
                               hide_axis_labels = T, 
                               save = "ifng_tact_4D")


#### 4E: Tumor non-T cytokine response genes - Violins ####

draw_score_comparison_by_group_violins <- function(seurat, genes, clusters = NULL, cells = NULL, save = NULL) {
  cell_scores <- score_cells_for_markers(seurat, genes)
  cell_score_df <- data.frame("Cell" = names(cell_scores), 
                              "Score" = cell_scores,
                              "Patient" = seurat$Patient,
                              "TMBTxClass" = seurat$TMBTxClass,
                              "Cluster" = Idents(seurat))
  if (!is.null(clusters)) {
    cell_score_df <- subset(cell_score_df, Cluster %in% clusters)
  }
  
  if (!is.null(cells)) {
    cell_score_df <- subset(cell_score_df, Cell %in% cells)
  }
  
  cell_score_df$TMBTxClass <- factor(cell_score_df$TMBTxClass, levels = c("LowUntx", "LowTx", "HiUntx", "HiTx"))
  
  score_violin_plot <- ggplot(cell_score_df, aes(x = TMBTxClass, y = Score)) +
    geom_violin(aes(fill = TMBTxClass, color = TMBTxClass), alpha = 0.8, draw_quantiles = 0.5, size = 0.5) +
    scale_fill_manual(values = msi_group_colors, aesthetics = c("fill", "color"), guide = "none") +
    theme_la_bar() +
    ylab("Expression Score") +
    theme(axis.title.x = element_blank(),
          axis.text.x = element_blank(),
          axis.line.y = element_line(arrow = arrow(length = unit(0.1, "in"))),
          axis.title.y = element_blank())
  
  if (!is.null(save)) {
    .save_plot(paste0("plots/", save, "_score_violins"), score_violin_plot, width = 3.5, height = 2.8)
  }
  
  print(wilcox.test(x = subset(cell_score_df, TMBTxClass == "LowTx")$Score,
                    y = subset(cell_score_df, TMBTxClass == "HiTx")$Score))
  
  score_violin_plot
}

# clusters 1 & 2 = macros/monos; 11 = DC; 6 = endothelial; 5 & 7 & 17 = fibroblasts
nontcell_receiver_clusters <- c(1, 2, 11, 6, 5, 7, 17) 

draw_score_comparison_by_group_violins(msi_tumor_nont_seurat, 
                                       hallmark_pathways[["HALLMARK_INTERFERON_GAMMA_RESPONSE"]], 
                                       clusters = nontcell_receiver_clusters, 
                                       save = "ifng")

draw_score_comparison_by_group_violins(msi_tumor_nont_seurat, 
                                       hallmark_pathways[["HALLMARK_TNFA_SIGNALING_VIA_NFKB"]],
                                       nontcell_receiver_clusters, 
                                       save = "tnf")

#### 5B: UCOGC Tumor UMAP - Site ####

# preview
draw_meta_cat_umap(msi_gct_tumor_t_seurat, 
                   "Sample", 
                   colors = c("H8-TX" = "gold3", "H8-TR" = "steelblue4"), 
                   pt_size = 1, 
                   alpha = 0.5,
                   show_legend = F)

draw_meta_cat_umap(msi_gct_tumor_t_seurat, 
                   "Sample", 
                   colors = c("H8-TX" = "gold3", "H8-TR" = "steelblue4"), 
                   pt_size = 1, 
                   alpha = 0.5,
                   show_legend = F,
                   save = "side")


#### 5C: UCOGC Tumor UMAP - Clusters ####

gct_tumor_colors <- default_cluster_color_panel
gct_tumor_colors["0"] <- "hotpink3" # T-act
gct_tumor_colors["1"] <- "khaki2" # T-naive and T-mem
gct_tumor_colors["3"] <- "#DF0000" # cycling
gct_tumor_colors["4"] <- "steelblue3" # T-res
gct_tumor_colors["5"] <- "hotpink" # T-act2
gct_tumor_colors["6"] <- "lightsalmon3" # T-reg

draw_cluster_umap(msi_gct_tumor_t_seurat, colors = gct_tumor_colors, pt_size = 1, alpha = 0.85)
draw_cluster_umap(msi_gct_tumor_t_seurat, colors = gct_tumor_colors, pt_size = 1, alpha = 0.85, label = F, save = "blank_5C")


#### 5D: UCOGC Tumor Cluster Markers - Violins ####

gct_tumor_int_cluster_markers <- c( "CD8A", 
                                    "LEF1",
                                    "IL7R",
                                    "TCF7",
                                    "ITGAE",
                                    "CX3CR1",
                                    "PRF1",
                                    "ZNF683",
                                    "FOXP3",
                                    "MKI67",
                                    "EPAS1",
                                    "FOSB",
                                    "AREG")

gct_cluster_names <- sort(unique(Idents(msi_gct_tumor_t_seurat)))

# preview
draw_violin_sandwich_rev(msi_gct_tumor_t_seurat, 
                         gct_tumor_int_cluster_markers, 
                         ordered_clusters = gct_cluster_names,
                         cluster_name_map = gct_cluster_names,
                         colors = gct_tumor_colors)

draw_violin_sandwich_rev(msi_gct_tumor_t_seurat, 
                         gct_tumor_int_cluster_markers, 
                         ordered_clusters = 0:6,
                         cluster_name_map = gct_cluster_names,
                         colors = gct_tumor_colors, 
                         save = "gct_violin_h")


#### 5E: UCOGC Tumor UMAP - Cycling Clonotypes ####

# preview
draw_highlight_umap(msi_gct_tumor_t_seurat, subset(msi_gct_tumor_tcr_cell_df, IsCyclingClonotype)$Cell,
                    pt_size = 0.9, alpha = 0.6, fill = "firebrick1", color = "tomato")

draw_highlight_umap(msi_gct_tumor_t_seurat, subset(msi_gct_tumor_tcr_cell_df, IsCyclingClonotype)$Cell, 
                    pt_size = 0.9, alpha = 0.6, fill = "firebrick1", color = "tomato", save = "cycling")


#### 6B: Blood UMAP - Tumor Crossmatching Clones ####

# preview
draw_meta_cat_umap(msi_blood_t_seurat, 
                   "XMatchClass", 
                   pt_size = 0.5,
                   alpha = 0.6,
                   colors = c("MatchedReactive" = "firebrick4", "MatchedUnreactive" = "indianred1", "Unmatched" = "grey90"), 
                   bg_fg = T,
                   fg_multiplier = 1.5,
                   show_legend = F)

draw_meta_cat_umap(msi_blood_t_seurat, 
                   "XMatchClass", 
                   pt_size = 0.5,
                   alpha = 0.6,
                   colors = c("MatchedReactive" = "firebrick4", "MatchedUnreactive" = "indianred1", "Unmatched" = "grey90"), 
                   bg_fg = T,
                   fg_multiplier = 1.5,
                   show_legend = F,
                   save = "XMatch")


#### 6C: Blood UMAP - GZMH Expression ####

# preview
draw_scaled_counts_umap(msi_blood_t_seurat, "GZMH", color_pos = "black", color_neg = "ivory3", pt_size = 0.4)

draw_scaled_counts_umap(msi_blood_t_seurat, "GZMH", color_pos = "black", color_neg = "ivory3", pt_size = 0.4, show_title = F, save = "GZMH_legend")
draw_scaled_counts_umap(msi_blood_t_seurat, "GZMH", color_pos = "black", color_neg = "ivory3", pt_size = 0.4, show_title = F, show_legend = F, save = "GZMH_nolegend")


#### 6D: Blood Treatment DEG Volcanoes ####


# TMB-H
draw_volcano(blood_hi_gzmh_on_vs_off_deg, up_color = "gold2", dn_color = "brown4", n_label = 20)
draw_volcano(blood_hi_gzmh_on_vs_off_deg, label = F, up_color = "gold2", dn_color = "brown4", save = "tmbh_gzmh_on_vs_off")

# TMB-L
draw_volcano(subset(blood_low_gzmh_on_vs_off_deg, abs(avg_log2FC) < 6), up_color = "grey35", dn_color = "snow3" ) # TUBA3C indicated manually with arrow
draw_volcano(subset(blood_low_gzmh_on_vs_off_deg, abs(avg_log2FC) < 6), up_color = "grey35", dn_color = "snow3", label = F, save = "tmblo_gmzh_on_vs_off") 


#### 6E: Blood-Tumor Treatment Correlation  ####

draw_lfc_blood_tumor_corr_plot <- function(tumor_degs, blood_degs, up_genes, dn_genes, line_color, genes_to_label, save = NULL) {
  tumor_degs$gene <- rownames(tumor_degs)
  blood_degs$gene <- rownames(blood_degs)  
  tumor_degs <- subset(tumor_degs, gene %in% c(up_genes, dn_genes))
  
  exp_corr_df <- data.frame("Gene" = c(up_genes, dn_genes),
                            "LFC" = c(blood_degs[up_genes, "avg_log2FC"], 
                                      blood_degs[dn_genes, "avg_log2FC"]),
                            "TumorExp" = c(tumor_degs[up_genes, "avg_log2FC"],
                                           tumor_degs[dn_genes, "avg_log2FC"]))
  
  limiting_y <- max(abs(tumor_degs$avg_log2FC), na.rm = T) * 1.15
  limiting_x <- max(abs(exp_corr_df$LFC), na.rm = T) * 1.15
  
  tmb_pval <- summary(lm(TumorExp ~ LFC + 0, exp_corr_df))$coefficients[4]
  tmb_lfc <- summary(lm(TumorExp ~ LFC + 0, exp_corr_df))$coefficients[1]
  print(paste0("LM with P: ", format(tmb_pval, digits = 3)))
  print(paste0("LM with LFC: ", format(tmb_lfc, digits = 3)))
  
  print(subset(exp_corr_df, LFC > 0 & TumorExp > 0)[1:30,])
  
  corr_plot <- ggplot(exp_corr_df, aes(x = LFC, y = TumorExp)) +
    geom_hline(yintercept = 0, linetype = "dotted") + 
    geom_vline(xintercept = 0, linetype = "dotted") +
    geom_smooth(data = exp_corr_df, method = "lm", se = T, fullrange = T, size = 0.5, alpha = 0.1, formula = y ~ x + 0, 
                color = line_color, fill = line_color) +
    geom_point(color = "black", alpha = 0.4) +
    geom_label_repel(data = subset(exp_corr_df, Gene %in% genes_to_label), fill = alpha("white", 0.5),
                     aes(label = Gene), color = "black", size = 3, alpha = 0.7, fontface = "bold",
                     position = position_nudge_center(x = 0.25, y = 0.25, center_x = 0, center_y = 0, direction = "radial")) +
    scale_color_manual(values = c("gold3", "grey30"), guide = "none") +
    scale_x_continuous(expand = expansion(mult = 0), limits = c(-limiting_x, limiting_x)) +
    scale_y_continuous(expand = expansion(mult = 0), limits = c(-limiting_y, limiting_y)) +
    theme_la_bar() +
    theme(axis.title.x = element_blank(),
          axis.title.y = element_blank(),
          axis.line.y = element_line(arrow = arrow(length = unit(0.1, "in"))),
          axis.line.x = element_line(arrow = arrow(length = unit(0.1, "in"))))
  
  if (!is.null(save)) {
    .save_plot(paste0("plots/tumor_vs_blood_lfcs_corr_", save), corr_plot, 4, 4)
  }
  corr_plot
}

# TMB-H
sig_tr_hi_tx_genes_up <- na.omit(rownames(subset(blood_hi_gzmh_on_vs_off_deg, pct.1 > 0.25 & avg_log2FC > 0.25 & p_val_adj < 1e-20))[1:500])
sig_tr_hi_tx_genes_dn <- na.omit(rownames(subset(blood_hi_gzmh_on_vs_off_deg, pct.2 > 0.25 & avg_log2FC < -0.25 & p_val_adj < 1e-20))[1:500])
hi_genes_to_label <- c("HLA-G", "XAF1",  "CD38", "LAG3", "IFI6", "TRAF3", "LRBA", "STAT1",
                       "IL7R", "TXNIP", "CD2", "CD320",
                       "APOO", "JUN", 
                       "ITGB1", "LTB", "TCF7", "IL10RA")
draw_lfc_blood_tumor_corr_plot(tumor_t_act_tx_all_deg_df, blood_hi_gzmh_on_vs_off_deg, 
                               sig_tr_hi_tx_genes_up, sig_tr_hi_tx_genes_dn, "gold3", hi_genes_to_label, save = "tmbh")


# TMB-L
sig_tr_low_tx_genes_up <- na.omit(rownames(subset(blood_low_gzmh_on_vs_off_deg, pct.1 > 0.25 & avg_log2FC > 0.25 & p_val_adj < 1e-20))[1:500])
sig_tr_low_tx_genes_dn <- na.omit(rownames(subset(blood_low_gzmh_on_vs_off_deg, pct.2 > 0.25 & avg_log2FC < -0.25 & p_val_adj < 1e-20))[1:500])
low_genes_to_label <- c("JUN", "FOS", "TNFAIP3", "FKBP5", "CD69", "HLA-DRB5", "PRDM1",
                        "TCF7", "HLA-C", "SELL", "LTB",
                        "GIMAP4", "KLRC4", "TRAT1", "ICAM2",
                        "ZEB2", "JUND", "KLF3")
draw_lfc_blood_tumor_corr_plot(tumor_t_act_tx_all_deg_df, blood_low_gzmh_on_vs_off_deg, 
                               sig_tr_low_tx_genes_up, sig_tr_low_tx_genes_dn, "grey30", low_genes_to_label, save = "tmbl")


#### 7A: T-act to T-res pairwise TCR distances - Boxplot ####

tcrdist_plot <- ggplot(tcrdist_all_tact_tres_pairs_df, aes(x = patient, y = tcrdist_paired)) +
  geom_hline(yintercept = 100, linetype = "dashed") +
  geom_boxplot(aes(color = patient, fill = patient), alpha = 0.3) +
  scale_color_manual(values = c(rep("orange", 4), rep("grey30", 50)), aesthetics = c("fill", "color"), guide = "none") +
  theme_la_bar() +
  theme(axis.title.x = element_blank(),
        axis.title.y = element_blank(),
        axis.line.x = element_line(color = "black"),
        axis.line.y = element_line(color = "black", arrow = arrow(length = unit(0.1, "in"))))
tcrdist_plot
.save_plot("tcrdist_plot", tcrdist_plot, width = 9, height = 3)


#### 7D: AlphaFold3 Results Linear Regression - Forest Plot ####

mvr_coeff_labels <- rownames(af3_mvr_fitted_df)
names(mvr_coeff_labels) <- rownames(af3_mvr_fitted_df)

mvr_coeff_labels[1] <- "offset_peptide***"
mvr_coeff_labels[2] <- "offset_tcr***"

mvr_coeff_labels[3] <- "neoantigen**"
mvr_coeff_labels[4] <- "TAA"
mvr_coeff_labels[5] <- "viral"

mvr_coeff_labels[6] <- "T-act"
mvr_coeff_labels[7] <- "T-em***"
mvr_coeff_labels[8] <- "T-res"

mvr_coeff_labels[9] <- "T-act x neoantigen**"
mvr_coeff_labels[10] <- "T-act x TAA*"
mvr_coeff_labels[11] <- "T-act x viral"

mvr_coeff_labels[12] <- "T-em x neoantigen"
mvr_coeff_labels[13] <- "T-em x TAA"
mvr_coeff_labels[14] <- "T-em x viral"

mvr_coeff_labels[15] <- "T-res x neoantigen"
mvr_coeff_labels[16] <- "T-res x TAA"
mvr_coeff_labels[17] <- "T-res x viral**"

label_faces <- rep("plain", length(mvr_coeff_labels))
label_faces[c(9, 10, 17)] <- "bold"

mvr_forest_plot <- ggplot(af3_mvr_fitted_df, aes(y = factor(Name, levels = rev(names(mvr_coeff_labels))), x = Value, color = Significant)) +
  geom_vline(xintercept = 0) +
  geom_hline(yintercept = 15.5, linetype = "dotted") +
  geom_hline(yintercept = 12.5, linetype = "dotted") +
  geom_hline(yintercept = 9.5, linetype = "dotted") +
  geom_errorbarh(aes(xmin = LowCI, xmax = HighCI), height = 0.3) +
  geom_point() +
  scale_x_continuous(limits = c(-2, 2.2), name = "Coefficient (effect on PAE)") +
  scale_y_discrete(labels = rev(mvr_coeff_labels)) +
  scale_color_manual(values = c("black", "black"), guide = "none") +
  theme_la_bar() +
  theme(axis.title.y = element_blank(),
        axis.text.y = element_text(face = rev(label_faces), color = "black"),
        axis.line.y = element_blank(),
        axis.ticks.y = element_blank(),
        axis.title.x = element_text(size = 12))
mvr_forest_plot
.save_plot("plots/af3_mvr_forest_plot_7D", mvr_forest_plot, width = 6, height = 5)


#### S2A: Tumor Cluster Marker Expression - Violins ####

msi_tumor_cluster_names <- 0:11
names(msi_tumor_cluster_names) <- 0:11

msi_tumor_cluster_markers <- c("CD8A", "CD4", "TCF7", "CCR7", "IL7R", "AQP3", "FOXP3", 
                               "CD27", "CD74",
                               "CCL5", "GZMK", "KLRD1", "GZMB", "CX3CR1", "ZNF683", "CXCL13", "FCGR3A", "MKI67",
                               "CXCL13", "TOX", "PDCD1", "LAG3", "CD200")

# preview
draw_violin_sandwich_rev(msi_tumor_t_seurat, 
                         msi_tumor_cluster_markers, 
                         msi_tumor_cluster_names,
                         cluster_name_map = msi_tumor_cluster_names, 
                         colors = msi_tt_cluster_colors)

draw_violin_sandwich_rev(msi_tumor_t_seurat, 
                         msi_tumor_cluster_markers, 
                         msi_tumor_cluster_names,
                         cluster_name_map = msi_tumor_cluster_names, 
                         colors = msi_tt_cluster_colors, 
                         save = "tumor_cluster_markers_S2A")


#### S2B: Tumor Cluster Distribution by Patient - Bars ####

tumor_ordered_patients <- c(tmb_hi_tumor_patients, tmb_lo_tumor_patients)

per_pt_clean_sample_size <- table(msi_tumor_t_seurat$Patient[Idents(msi_tumor_t_seurat) != 12]) # 12 is myeloid/B contaminant
per_pt_clean_sample_size <- per_pt_clean_sample_size[names(per_pt_clean_sample_size) != "H8"]  # data for H8 shown in separate UMAP
per_pt_clean_sample_size <- as.vector(per_pt_clean_sample_size)

msi_all_tumor_cell_ids_df <- data.frame("Cell" = Cells(msi_tumor_t_seurat),
                                        "ClusterID" = Idents(msi_tumor_t_seurat),
                                        "PatientID" = msi_tumor_t_seurat$Patient)

msi_all_tumor_cell_ids_df <- subset(msi_all_tumor_cell_ids_df, PatientID != "H8")
msi_all_tumor_cell_ids_df <- subset(msi_all_tumor_cell_ids_df, ClusterID != 12) 

msi_tumor_cluster_num_patient_df <- aggregate(Cell ~ ClusterID + PatientID, data = msi_all_tumor_cell_ids_df, FUN = length, drop = F)
msi_tumor_cluster_num_patient_df <- subset(msi_tumor_cluster_num_patient_df, PatientID != "H8" & ClusterID != 12) 
msi_tumor_cluster_num_patient_df$PatientID <- factor(msi_tumor_cluster_num_patient_df$PatientID, levels = tumor_ordered_patients)
msi_tumor_cluster_num_patient_df$ClusterID <- factor(msi_tumor_cluster_num_patient_df$ClusterID, levels = 0:11)

msi_tumor_cluster_num_patient_df$Size <- unlist(lapply(per_pt_clean_sample_size, rep, length(unique(msi_tumor_cluster_num_patient_df$ClusterID))))
msi_tumor_cluster_num_patient_df$Percent <- 100 * msi_tumor_cluster_num_patient_df$Cell / msi_tumor_cluster_num_patient_df$Size

msi_tumor_cluster_patient_barplot <- ggplot(msi_tumor_cluster_num_patient_df, aes(x = PatientID, y = Percent)) +
  geom_col(aes(fill = ClusterID), color = "white") +
  scale_fill_manual(values = msi_tt_cluster_colors, guide = "none") +
  scale_y_continuous(expand = expansion(0)) +
  ylab("% of Patient Sample") +
  theme_la_bar() +
  theme(axis.title.x = element_blank(),
        axis.title.y = element_blank(),
        axis.text.x = element_text(angle = 45, hjust = 1),
        axis.text.y = element_text(size = 11))
msi_tumor_cluster_patient_barplot
.save_plot("plots/msi_tumor_cluster_patient_barplot_S2B", msi_tumor_cluster_patient_barplot, width = 6, height = 5)


#### S2C: Tumor TCRs by Patient - Bars ####

msi_tumor_tcr_cell_noh8_df <- subset(msi_tumor_tcr_cell_df, Patient != "H8")

msi_tumor_clonotypes_per_pt_df <- aggregate(msi_tumor_tcr_cell_noh8_df, 
                                            Clonotype ~ Patient, 
                                            FUN = function(y) { length(unique(y)) })
colnames(msi_tumor_clonotypes_per_pt_df)[2] <- "TotalClonotypes"

df_singleton <- aggregate(Clonotype ~ Patient,
                          subset(msi_tumor_tcr_cell_noh8_df, CloneFrequency == 1), 
                          FUN = function(y) { length(unique(y)) })
colnames(df_singleton)[2] <- "SingletonClonotypes"
msi_tumor_clonotypes_per_pt_df <- merge(msi_tumor_clonotypes_per_pt_df, df_singleton, all.x = T)

df_expanded <- aggregate(Clonotype ~ Patient,
                         data = subset(msi_tumor_tcr_cell_noh8_df, CloneFrequency > 1),
                         FUN = function(y) { length(unique(y)) })
colnames(df_expanded)[2] <- "ExpandedClonotypes"
msi_tumor_clonotypes_per_pt_df <- merge(msi_tumor_clonotypes_per_pt_df, df_expanded, all.x = T)

df_hyperexpanded <- aggregate(Clonotype ~ Patient,
                              data = subset(msi_tumor_tcr_cell_noh8_df, CloneFrequency >= 5),
                              FUN = function(y) { length(unique(y)) })
colnames(df_hyperexpanded)[2] <- "HyperexpandedClonotypes"
msi_tumor_clonotypes_per_pt_df <- merge(msi_tumor_clonotypes_per_pt_df, df_hyperexpanded, all.x = T)

msi_tumor_clonotypes_per_pt_df$Patient <- factor(msi_tumor_clonotypes_per_pt_df$Patient, levels = tumor_ordered_patients)

msi_tumor_tcr_patient_barplot <- ggplot(msi_tumor_clonotypes_per_pt_df, aes(x = Patient)) +
  geom_col(aes(y = TotalClonotypes), fill = "#C0ECBA", color = "white", width = 0.8) +
  geom_col(aes(y = ExpandedClonotypes), fill = "#B0C2DE", color = "white", width = 0.8) +
  geom_col(aes(y = HyperexpandedClonotypes), fill = "#426489", color = "white", width = 0.8) +
  scale_y_continuous(transform = "log10", expand = expansion(0)) +
  theme_la_bar() +
  theme(axis.line.y = element_line(arrow = arrow(length = unit(0.1, "in"))),
        axis.title.x = element_blank(),
        axis.title.y = element_blank())
msi_tumor_tcr_patient_barplot
.save_plot("plots/msi_tumor_tcr_patient_barplot_S2C", msi_tumor_tcr_patient_barplot, width = 6, height = 4)


#### S3A: Tumor Reactivity by Cluster - Bars ####

tumor_reactivity_clusters_df <- aggregate(Clonotype ~ Cluster, 
                                          subset(msi_tumor_tcr_cell_df, TRClass == "LikelyTR"), 
                                          FUN = function(c) { length(unique(c)) }, drop = F)
colnames(tumor_reactivity_clusters_df) <- c("Cluster", "TumorReactiveTCRs")
tumor_reactivity_clusters_df$TumorReactiveTCRs[is.na(tumor_reactivity_clusters_df$TumorReactiveTCRs)] <- 0
tumor_reactivity_clusters_df$AllClonotypes <- aggregate(Clonotype ~ Cluster, 
                                                        msi_tumor_tcr_cell_df, 
                                                        FUN = function(c) { length(unique(c)) })$Clonotype
tumor_reactivity_clusters_df$PercentTR <- 100 * tumor_reactivity_clusters_df$TumorReactiveTCRs / tumor_reactivity_clusters_df$AllClonotypes
tumor_reactivity_clusters_df <- tumor_reactivity_clusters_df[!(tumor_reactivity_clusters_df$Cluster %in% c(6, 8, 12)),] # not T cells
tumor_reactivity_clusters_df$Cluster <- factor(tumor_reactivity_clusters_df$Cluster, levels = 0:11)

tumor_reactivity_clusters_bar_plot <- ggplot(tumor_reactivity_clusters_df, aes(x = Cluster)) +
  geom_col(aes(y = 100), color = "white", fill = "grey90", linewidth = 0.5, width = 0.8) +
  geom_col(aes(y = PercentTR), color = "white", fill = "grey20", linewidth = 0.5, width = 0.8) +
  scale_y_continuous(expand = expansion(add = c(0, 5)), name = "% Clonotypes in cluster") +
  theme_la_bar() +
  theme(axis.text.x = element_blank(),
        axis.title.x = element_blank(),
        axis.title.y = element_text(size = 12),
        axis.text.y = element_text(size = 10),
        axis.line.y = element_line(arrow = arrow(length = unit("0.1","in"))))
tumor_reactivity_clusters_bar_plot
.save_plot("plots/tumor_reactivity_clusters_bar_plot_S3A", tumor_reactivity_clusters_bar_plot, width = 4.5, height = 3)


#### S3B: Clonal Expansion by Cluster - Bars ####

expanded_tcr_clusters_df <- aggregate(Clonotype ~ Cluster, 
                                      subset(msi_tumor_tcr_cell_df, CloneFrequency > 4), 
                                      FUN = function(c) { length(unique(c)) }, 
                                      drop = F)
colnames(expanded_tcr_clusters_df) <- c("Cluster", "ExpandedTCRs")
expanded_tcr_clusters_df$AllClonotypes <- aggregate(Clonotype ~ Cluster,
                                                    msi_tumor_tcr_cell_df, 
                                                    FUN = function(c) { length(unique(c)) })$Clonotype
expanded_tcr_clusters_df$PercentExpanded <- 100 * expanded_tcr_clusters_df$ExpandedTCRs / expanded_tcr_clusters_df$AllClonotypes
expanded_tcr_clusters_df <- expanded_tcr_clusters_df[!(expanded_tcr_clusters_df$Cluster %in%  c(6, 8, 12)),] # not T cells
expanded_tcr_clusters_df$Cluster <- factor(expanded_tcr_clusters_df$Cluster, levels = 0:11)

clonal_expansion_clusters_bar_plot <- ggplot(expanded_tcr_clusters_df, aes(x = Cluster)) +
  geom_col(aes(y = 100), color = "white", fill = "grey90", linewidth = 0.5, width = 0.8) +
  geom_col(aes(y = PercentExpanded), color = "white", fill = "steelblue4", linewidth = 0.5, width = 0.8) +
  scale_y_continuous(expand = expansion(add = c(0, 5)), name = "% Clonotypes in cluster") +
  theme_la_bar() +
  theme(axis.text.x = element_blank(),
        axis.title.x = element_blank(),
        axis.title.y = element_text(size = 12),
        axis.text.y = element_text(size = 10),
        axis.line.y = element_line(arrow = arrow(length = unit("0.1","in"))))
clonal_expansion_clusters_bar_plot
.save_plot("plots/clonal_expansion_clusters_bar_plot_S3B", clonal_expansion_clusters_bar_plot, width = 4.5, height = 3)


#### S3C: Tumor UMAP - Viral TCRs ####

# preview
draw_meta_cat_umap(msi_tumor_t_seurat, 
                   "ViralPotential",
                   colors = c("grey85", "grey30", "grey10"), 
                   pt_size = 1, 
                   alpha = 0.5, 
                   show_legend = F)


draw_meta_cat_umap(msi_tumor_t_seurat, 
                   "ViralPotential",
                   colors = c("grey85", "grey30", "grey10"), 
                   pt_size = 1, 
                   alpha = 0.5, 
                   show_legend = F,
                   save = "virality_S3C")


#### S3D: Viral TCRs by Cluster - Bars ####

viral_tcr_clusters_df <- aggregate(Clonotype ~ Cluster, 
                                   subset(msi_tumor_tcr_cell_df, LikelyViralChains > 0), 
                                   FUN = function(c) { length(unique(c)) }, 
                                   drop = F)
colnames(viral_tcr_clusters_df) <- c("Cluster", "ViralTCRs")
viral_tcr_clusters_df$AllClonotypes <- aggregate(Clonotype ~ Cluster, 
                                                 msi_tumor_tcr_cell_df, 
                                                 FUN = function(c) { length(unique(c)) })$Clonotype
viral_tcr_clusters_df$PercentViral <- 100 * viral_tcr_clusters_df$ViralTCRs / viral_tcr_clusters_df$AllClonotypes
viral_tcr_clusters_df <- viral_tcr_clusters_df[!(viral_tcr_clusters_df$Cluster %in% c(6, 8, 12)),] # not T cells
viral_tcr_clusters_df$Cluster <- factor(viral_tcr_clusters_df$Cluster, levels = 0:11)

viral_tcr_clusters_bar_plot <- ggplot(viral_tcr_clusters_df, aes(x = Cluster)) +
  geom_col(aes(y = 100), color = "white", fill = "grey90", linewidth = 0.5, width = 0.8) +
  geom_col(aes(y = PercentViral), color = "white", fill = "grey35", linewidth = 0.5, width = 0.8) +
  scale_y_continuous(expand = expansion(add = c(0, 5)), name = "% Clonotypes in cluster") +
  theme_la_bar() +
  theme(axis.text.x = element_blank(),
        axis.title.x = element_blank(),
        axis.title.y = element_text(size = 12),
        axis.text.y = element_text(size = 10),
        axis.line.y = element_line(arrow = arrow(length = unit("0.1","in"))))
viral_tcr_clusters_bar_plot
.save_plot("plots/viral_tcr_clusters_bar_plot_S3D", viral_tcr_clusters_bar_plot, width = 4.5, height = 3)


#### S3E: Tumor UMAP of Cytotoxicity Score ####

# preview
draw_scaled_counts_umap(msi_tumor_t_seurat, 
                        c("GZMB", "PRF1", "KLRD1", "GNLY", "GZMA"), 
                        limit_pos = 4, 
                        limit_neg = -0.5, 
                        pt_size = 0.8, 
                        show_title = F,
                        show_legend = F)

draw_scaled_counts_umap(msi_tumor_t_seurat,
                        c("GZMB", "PRF1", "KLRD1", "GNLY", "GZMA"), 
                        limit_pos = 4, 
                        limit_neg = -0.5, 
                        pt_size = 0.8, 
                        show_title = F,
                        show_legend = F,
                        save = "cytotox_score_umap_nolegend_S3E")

draw_scaled_counts_umap(msi_tumor_t_seurat, 
                        c("GZMB", "PRF1", "KLRD1", "GNLY", "GZMA"), 
                        limit_pos = 4, 
                        limit_neg = -0.5, 
                        pt_size = 0.8, 
                        show_title = F,
                        show_legend = T,
                        save = "cytotox_score_umap_legend_S3E")


#### S3F: Blood Crossmatching TCRs by Cluster - Bars ####

tumor_percluster_xmatch_df <- aggregate(Clonotype ~ Cluster, 
                                        subset(msi_tumor_tcr_cell_df, ChainsFoundInBlood > 1), 
                                        FUN = function(c) { length(unique(c)) }, drop = F)
colnames(tumor_percluster_xmatch_df) <- c("Cluster", "MatchingClonotypes")
tumor_percluster_xmatch_df$AllClonotypes <- aggregate(Clonotype ~ Cluster, 
                                                      msi_tumor_tcr_cell_df, 
                                                      FUN = function(c) { length(unique(c)) })$Clonotype
tumor_percluster_xmatch_df$PercentMatching <- 100 * tumor_percluster_xmatch_df$MatchingClonotypes / tumor_percluster_xmatch_df$AllClonotypes
tumor_percluster_xmatch_df <- tumor_percluster_xmatch_df[!(tumor_percluster_xmatch_df$Cluster %in%  c(6, 8, 12)),] # not T cells
tumor_percluster_xmatch_df$Cluster <- factor(tumor_percluster_xmatch_df$Cluster, levels = 0:11)

tumor_xmatch_bar_plot <- ggplot(tumor_percluster_xmatch_df, aes(x = factor(Cluster))) +
  geom_col(aes(y = 100), color = "white", fill = "grey90", linewidth = 0.5, width = 0.8) +
  geom_col(aes(y = PercentMatching), color = "white", fill = "firebrick", linewidth = 0.5, width = 0.8) +
  scale_y_continuous(expand = expansion(add = c(0, 5)), name = "% Clonotypes found in blood") +
  theme_la_bar() +
  theme(axis.text.x = element_blank(),
        axis.title.x = element_blank(),
        axis.title.y = element_text(size = 12),
        axis.text.y = element_text(size = 10),
        axis.line.y = element_line(arrow = arrow(length = unit("0.1","in"))))
tumor_xmatch_bar_plot
.save_plot("plots/tumor_xmatch_bar_plot_S3F", tumor_xmatch_bar_plot, width = 4.5, height = 3)


#### S4: Tumor UMAPs by TMB-L Patient ####

for (p in tmb_lo_untx_tumor_patients) {
  draw_subset_cluster_umap(msi_tumor_t_seurat, 
                           cell_subset = Cells(msi_tumor_t_seurat)[msi_tumor_t_seurat$Patient %in% p],
                           label = F,
                           colors = msi_tt_cluster_colors, 
                           pt_size = 2, 
                           save = p)
}


#### S5: Tumor UMAPs Effect of CRT ####


# 4116 (L4), 4228 (L11), 4271 (L12), 4114 (L19)
rt_hx_patients <- c("L11", "L12", "L4", "L19")
nonrt_hx_patients <- setdiff(unique(msi_tumor_t_seurat$Patient[msi_tumor_t_seurat$Group == "LUT"]), rt_hx_patients)

pd1_rt_hx_patients <- c("L8", "L9", "L10")
pd1_nonrt_hx_patients <- c("L1", "L2")

draw_subset_cluster_umap(msi_tumor_t_seurat, 
                         cell_subset = Cells(msi_tumor_t_seurat)[msi_tumor_t_seurat$Patient %in% rt_hx_patients],
                         colors = msi_tt_cluster_colors, 
                         label = F,
                         pt_size = 1.3,
                         save = "rt_lo")

draw_subset_cluster_umap(msi_tumor_t_seurat, 
                         cell_subset = Cells(msi_tumor_t_seurat)[msi_tumor_t_seurat$Patient %in% nonrt_hx_patients],
                         colors = msi_tt_cluster_colors, 
                         label = F,
                         pt_size = 1.1,
                         save = "nonrt_lo")


draw_tumor_clonotype_cycling_plot(nonrt_hx_patients, "LO_noRT")
draw_tumor_clonotype_cycling_plot(rt_hx_patients, "LO_RT")

draw_subset_cluster_umap(msi_tumor_t_seurat, 
                         cell_subset = Cells(msi_tumor_t_seurat)[msi_tumor_t_seurat$Patient %in% pd1_rt_hx_patients],
                         colors = msi_tt_cluster_colors, 
                         label = F,
                         pt_size = 1.3,
                         save = "rt_lt")

draw_subset_cluster_umap(msi_tumor_t_seurat, 
                         cell_subset = Cells(msi_tumor_t_seurat)[msi_tumor_t_seurat$Patient %in% pd1_nonrt_hx_patients],
                         colors = msi_tt_cluster_colors, 
                         label = F,
                         pt_size = 1.1,
                         save = "nonrt_lt")


draw_tumor_clonotype_cycling_plot(pd1_nonrt_hx_patients, "LT_noRT")
draw_tumor_clonotype_cycling_plot(pd1_rt_hx_patients, "LT_RT")


#### S6A: T_act DEG Volcano ####

# preview 
draw_volcano(tumor_t_act_tx_hi_v_low_deg_df, n_label = 30)

# save
draw_volcano(tumor_t_act_tx_hi_v_low_deg_df, n_label = 30, save = "tact_S6A")


#### S6B: T_act GSEA ####

draw_enrichment_cols(t_act_hgsea_df, save = "t_act_hallmark_S6B")


#### S6C: T_res DEG Volcano ####

# preview
draw_volcano(tumor_t_res_tx_deg_df, n_label = 20) 

# save
draw_volcano(tumor_t_res_tx_deg_df, n_label = 20, save = "trm_S6C")


#### S6D: T_res GSEA ####

draw_enrichment_cols(t_res_hgsea_df, save = "t_res_hallmark_S6D")


#### S7A: Non-T cell Tumor UMAPs ####

msi_tumor_nont_colors <- c("4" = "grey20", "8"= "grey20", "13" = "grey20", "14" = "grey20", # tumor
                           "5" = "rosybrown3", "7" = "rosybrown2", "17" = "rosybrown2", # fibro
                           "6" = "lightpink4 ", # endothelial
                           "0" = "plum4", "10" = "plum4",  "16" = "plum4", "11" = "plum3", # B
                           "9" = "red1", # cycling
                           "1" = "seagreen", "2" = "lightgoldenrod3", # macro
                           "12" = "salmon2", # mast
                           "3" = "bisque3", "15" = "turquoise4") # plasma

# preview
draw_cluster_umap(msi_tumor_nont_seurat, colors = msi_tumor_nont_colors, label = T)

# save
draw_cluster_umap(msi_tumor_nont_seurat, colors = msi_tumor_nont_colors, label = F, save = "blank_S7A")


# Colored by Patient Group
nont_tumor_embeddings_df <- as.data.frame(Embeddings(msi_tumor_nont_seurat, "umap"))
nont_tumor_embeddings_df$TMBTxClass <- as.character(msi_tumor_nont_seurat@meta.data[, "TMBTxClass"])

unified_nont_group_plot <- ggplot(data = nont_tumor_embeddings_df, aes(x = umap_1, y = umap_2, color = TMBTxClass, fill = TMBTxClass)) +
  geom_point(data = subset(nont_tumor_embeddings_df, TMBTxClass == "HiTx"), shape = 16, alpha = 0.7, size = 0.7) +
  geom_point(data = subset(nont_tumor_embeddings_df, TMBTxClass == "LowUntx"), shape = 16, alpha = 0.7, size = 0.6) +
  geom_point(data = subset(nont_tumor_embeddings_df, TMBTxClass == "LowTx"), shape = 16, alpha = 0.8, size = 0.6) +
  geom_point(data = subset(nont_tumor_embeddings_df, TMBTxClass == "HiUntx"), shape = 16, alpha = 0.8, size = 0.8) +
  scale_color_manual(values = msi_group_colors, guide = "none") + 
  scale_fill_manual(values = msi_group_colors, guide = "none") +
  xlab("UMAP Dim 1") + 
  ylab("UMAP Dim 2") +
  theme_la_umap() 
unified_nont_group_plot
.save_plot("plots/MSINontumor_unified_tx_group_umap", unified_nont_group_plot, EMBEDDING_WIDTH, EMBEDDING_HEIGHT)


#### S7B: Gene Set Expression Scores - Violins ####

draw_score_comparison_by_group_violins(msi_tumor_nont_seurat, 
                                       hallmark_pathways[["HALLMARK_INTERFERON_ALPHA_RESPONSE"]], 
                                       clusters = nontcell_receiver_clusters, 
                                       save = "ifna")

draw_score_comparison_by_group_violins(msi_tumor_nont_seurat, 
                                       hallmark_pathways[["HALLMARK_TGF_BETA_SIGNALING"]],
                                       clusters = nontcell_receiver_clusters, 
                                       save = "tgf")

draw_score_comparison_by_group_violins(msi_tumor_nont_seurat, 
                                       hallmark_pathways[["HALLMARK_IL2_STAT5_SIGNALING"]], 
                                       clusters = nontcell_receiver_clusters, 
                                       save = "il2")


#### S8A: Blood Clusters by Patient - Bars ####

msi_blood_cluster_colors <- default_cluster_color_panel

msi_blood_cluster_colors["0"] <- "cyan4" # mem-1
msi_blood_cluster_colors["1"] <- "skyblue4" # eff
msi_blood_cluster_colors["2"] <- "#ECE564" # naive CD4
msi_blood_cluster_colors["3"] <- "skyblue2" # eff mem
msi_blood_cluster_colors["4"] <- "aquamarine4" # mem-2
msi_blood_cluster_colors["5"] <- "#68397A" # NK/NK-like CD8
msi_blood_cluster_colors["6"] <- "grey90" # distressed/low RNA CD4
msi_blood_cluster_colors["7"] <- "lightsalmon3" # Treg
msi_blood_cluster_colors["8"] <- "grey90" # distressed/low RNA CD8
msi_blood_cluster_colors["9"] <- "#66B6A7" # naive CD8
msi_blood_cluster_colors["10"] <- "grey25" # gdT / MAIT
msi_blood_cluster_colors["11"] <- "#DF0000" # Cycling

msi_pbmc_cluster_patient_df <- data.frame("Cell" = Cells(msi_blood_t_seurat),
                                          "ClusterID" = Idents(msi_blood_t_seurat),
                                          "PatientID" = msi_blood_t_seurat$Patient)

msi_pbmc_cluster_patient_df <- aggregate(Cell ~ ClusterID + PatientID, data = msi_pbmc_cluster_patient_df, FUN = length, drop = F)
msi_pbmc_cluster_patient_df$Size <- unlist(lapply(as.vector(table(msi_blood_t_seurat$Patient)), rep, length(unique(Idents(msi_blood_t_seurat))) ))
msi_pbmc_cluster_patient_df$Percent <- 100 * msi_pbmc_cluster_patient_df$Cell / msi_pbmc_cluster_patient_df$Size

msi_pbmc_cluster_patient_barplot <- ggplot(msi_pbmc_cluster_patient_df, aes(x = PatientID, y = Percent)) +
  geom_col(aes(fill = ClusterID), color = "white") +
  scale_fill_manual(values = msi_blood_cluster_colors, guide = "none") +
  scale_y_continuous(expand = expansion(0)) +
  ylab("% of Patient Sample") +
  theme_la_bar() +
  theme(axis.title.x = element_blank(),
        axis.title.y = element_blank(), #element_text(size = 14),
        axis.text.x = element_text(angle = 45, hjust = 1),
        axis.text.y = element_text(size = 11))
msi_pbmc_cluster_patient_barplot
.save_plot("plots/msi_blood_cluster_patient_barplot_S8A", msi_pbmc_cluster_patient_barplot, width = 6, height = 5)


#### S8B: Blood UMAPs by Group ####

# preview all
draw_cluster_umap(msi_blood_t_seurat, 
                  colors = msi_blood_cluster_colors,
                  pt_size = 0.4)

draw_cluster_umap(msi_blood_t_seurat[, msi_blood_t_seurat$TMBTxClass == "LowUntx"], 
                  colors = msi_blood_cluster_colors,
                  label = F,         
                  pt_size = 0.5,
                  alpha = 0.8,
                  save = "LUT_S8B")

draw_cluster_umap(msi_blood_t_seurat[, msi_blood_t_seurat$TMBTxClass == "LowTx"], 
                  colors = msi_blood_cluster_colors, 
                  label = F,        
                  pt_size = 0.5,
                  alpha = 0.8, 
                  save = "LT_S8B")

draw_cluster_umap(msi_blood_t_seurat[, msi_blood_t_seurat$TMBTxClass == "HiTx"],
                  colors = msi_blood_cluster_colors, 
                  label = F, 
                  pt_size = 0.5,
                  alpha = 0.8, 
                  save = "HT_S8B")

draw_cluster_umap(msi_blood_t_seurat[, msi_blood_t_seurat$TMBTxClass == "HiUntx"], 
                  colors = msi_blood_cluster_colors, 
                  label = F, 
                  pt_size = 0.5,
                  alpha = 0.8,
                  save = "HUT_S8B")


#### S8C: Blood Cluster Marker Violins ####

msi_blood_cluster_names <- 0:11
names(msi_blood_cluster_names) <- 0:11

msi_blood_cluster_markers <- c("CD4", "CD8A", "FOXP3", "MKI67", "LEF1", "CCR7", "IL7R", "CCL5", "GZMK", "GZMB", "NKG7", "TRDV2", "SLC4A10")

draw_violin_sandwich_rev(msi_blood_t_seurat, 
                         msi_blood_cluster_markers, 
                         msi_blood_cluster_names,
                         cluster_name_map = msi_blood_cluster_names, 
                         colors = msi_blood_cluster_colors, 
                         save = "blood_markers_S8C")


#### S9A: Blood UMAP - TCR Frequency ####

draw_clonal_expansion_umap(msi_blood_t_seurat, msi_blood_tcr_cell_df, max_cells = 500, pt_size = 0.2, save = "all_S9A")


#### S9B: Blood Clonal Expansion by Patient ####

msi_blood_clonotypes_per_pt_df <- aggregate(msi_blood_tcr_cell_df, 
                                            Clonotype ~ Patient, 
                                            FUN = function(y) { length(unique(y)) })
colnames(msi_blood_clonotypes_per_pt_df)[2] <- "TotalClonotypes"

df_singleton <- aggregate(Clonotype ~ Patient,
                          subset(msi_blood_tcr_cell_df, CloneFrequency == 1), 
                          FUN = function(y) { length(unique(y)) })
colnames(df_singleton)[2] <- "SingletonClonotypes"
msi_blood_clonotypes_per_pt_df <- merge(msi_blood_clonotypes_per_pt_df, df_singleton, all.x = T)

df_expanded <- aggregate(Clonotype ~ Patient,
                         data = subset(msi_blood_tcr_cell_df, CloneFrequency > 1),
                         FUN = function(y) { length(unique(y)) })
colnames(df_expanded)[2] <- "ExpandedClonotypes"
msi_blood_clonotypes_per_pt_df <- merge(msi_blood_clonotypes_per_pt_df, df_expanded, all.x = T)

df_hyperexpanded <- aggregate(Clonotype ~ Patient,
                              data = subset(msi_blood_tcr_cell_df, CloneFrequency >= 5),
                              FUN = function(y) { length(unique(y)) })
colnames(df_hyperexpanded)[2] <- "HyperexpandedClonotypes"
msi_blood_clonotypes_per_pt_df <- merge(msi_blood_clonotypes_per_pt_df, df_hyperexpanded, all.x = T)

msi_blood_tcr_patient_barplot <- ggplot(msi_blood_clonotypes_per_pt_df, aes(x = Patient)) +
  geom_col(aes(y = TotalClonotypes), fill = "#C0ECBA", color = "white", width = 0.8) +
  geom_col(aes(y = ExpandedClonotypes), fill = "#B0C2DE", color = "white", width = 0.8) +
  geom_col(aes(y = HyperexpandedClonotypes), fill = "#426489", color = "white", width = 0.8) +
  scale_y_continuous(transform = "log10", expand = expansion(0)) +
  theme_la_bar() +
  theme(axis.line.y = element_line(arrow = arrow(length = unit(0.1, "in"))),
        axis.title.x = element_blank(),
        axis.title.y = element_blank(),
        axis.text.x = element_text(angle = 45, hjust = 1))
msi_blood_tcr_patient_barplot
.save_plot("plots/msi_blood_tcr_patient_barplot_S9B", msi_blood_tcr_patient_barplot, width = 7, height = 5)


#### S9C: Gene Expression Correlation TR vs NTR - Scatterplot ####

tr_ntr_diff_exp_plot <- ggplot(msi_blood_xmatch_tr_vs_ntr_deg_df, aes(x = 100 * pct.2, y = 100 * pct.1)) +
  geom_abline(slope = 1, intercept = 0) +
  geom_point(data = subset(msi_blood_xmatch_tr_vs_ntr_deg_df, p_val_adj > 0.05), color = "grey30", fill = "grey80", alpha = 0.25, shape = 21, size = 1) +
  geom_point(data = subset(msi_blood_xmatch_tr_vs_ntr_deg_df, p_val_adj <= 0.05), color = "grey10", fill = "grey30", alpha = 0.5, shape = 21, size = 2) +
  scale_x_continuous(limits = c(0, 102), expand = expansion(0)) +
  scale_y_continuous(limits = c(0, 102), expand = expansion(0)) +
  theme_la_bar() +
  theme(axis.title.x = element_blank(), 
        axis.title.y = element_blank())
tr_ntr_diff_exp_plot
.save_plot(file = "plots/tr_ntr_gene_exp_corr_plot_S9C", tr_ntr_diff_exp_plot, width = 4, height = 4)


#### S9D: Blood GZMH ROC - Scatterplot ####

blood_roc_scatterplot <- ggplot(msi_blood_xmatch_roc_df, aes(x = myAUC, y = avg_log2FC)) +
  geom_hline(yintercept = 0, linetype = "dashed") +
  geom_vline(xintercept = 0.5, linetype = "dashed") +
  geom_point(color = "grey10", fill = "grey30", alpha = 0.5, shape = 21, size = 2) +
  scale_x_continuous(limits = c(0.1, 0.9)) +
  scale_y_continuous(limits = c(-2.5, 2.5)) +
  theme_bw() +
  theme(text = element_text(size = 12),
        axis.title = element_text(size = 12),
        panel.grid = element_blank(),
        axis.title.x = element_blank(),
        axis.title.y = element_blank())
blood_roc_scatterplot
.save_plot(file = "plots/blood_roc_scatterplot_S9D", blood_roc_scatterplot, width = 4, height = 4)


#### S9E: GMZH and IL32 Logistic Regression ####

pt_with_tumor <- unique(subset(blood_meta_df, TumorAvailable == "TRUE")$Patient)
pt_with_tumor <- pt_with_tumor[pt_with_tumor != "H8"]

gzmh_xmatch_df <- data.frame(Cell = Cells(msi_blood_t_seurat),
                             Patient = msi_blood_t_seurat$Patient,
                             GZMHExpression = msi_blood_t_seurat$RNA$data["GZMH",],
                             ControlExpression = msi_blood_t_seurat$RNA$data["IL32",],
                             BloodCellCount = 0,
                             TumorCellCount = 0,
                             IsTumorInfilitrate = msi_blood_t_seurat$XMatch)
gzmh_xmatch_df <- subset(gzmh_xmatch_df, Patient %in% pt_with_tumor)

pt_blood_cell_yields <- table(msi_blood_t_seurat$Patient)
pt_tumor_cell_yields <- table(msi_tumor_t_seurat$Patient)

gzmh_xmatch_df$TumorCellCount <- pt_tumor_cell_yields[gzmh_xmatch_df$Patient]
gzmh_xmatch_df$BloodCellCount <- pt_blood_cell_yields[gzmh_xmatch_df$Patient]

gzmh_xmatch_df$TumorInfiltrateProb <- 0
gzmh_xmatch_df$TumorInfiltrateProb[gzmh_xmatch_df$IsTumorInfilitrate] <- 1

gzmh_logit_model <- glm(IsTumorInfilitrate ~ GZMHExpression + TumorCellCount + BloodCellCount, data = gzmh_xmatch_df, family = binomial())
summary(gzmh_logit_model)
with(gzmh_logit_model, pchisq(null.deviance - deviance, df.null - df.residual, lower.tail = F))

control_logit_model <- glm(IsTumorInfilitrate ~ ControlExpression + TumorCellCount + BloodCellCount, data = gzmh_xmatch_df, family = binomial())
summary(control_logit_model)
with(control_logit_model, pchisq(null.deviance - deviance, df.null - df.residual, lower.tail = F))

gzmh_predicted_df <- data.frame(GZMHExpression = seq(min(gzmh_xmatch_df$GZMHExpression), max(gzmh_xmatch_df$GZMHExpression), len=500))
gzmh_predicted_df$TumorCellCount <- 4e3
gzmh_predicted_df$BloodCellCount <- 6e3
gzmh_predicted_df$TumorInfiltrateProb = predict(gzmh_logit_model, gzmh_predicted_df, type = "response", se.fit = T)$fit
gzmh_predicted_df$TumorInfiltrateProbSE = predict(gzmh_logit_model, gzmh_predicted_df, type = "response", se.fit = T)$se.fit

control_predicted_df <- data.frame(ControlExpression = seq(min(gzmh_xmatch_df$ControlExpression), max(gzmh_xmatch_df$ControlExpression), len=500))
control_predicted_df$TumorCellCount <- 4e3
control_predicted_df$BloodCellCount <- 6e3
control_predicted_df$TumorInfiltrateProb = predict(control_logit_model, control_predicted_df, type = "response", se.fit = T)$fit
control_predicted_df$TumorInfiltrateProbSE = predict(control_logit_model, control_predicted_df, type = "response", se.fit = T)$se.fit

gzmh_alone_logit_plot <- ggplot(gzmh_xmatch_df, aes(y = GZMHExpression, x = TumorInfiltrateProb)) + 
  geom_line(data = gzmh_predicted_df, linetype = "solid") +
  geom_violinhalf(data = subset(gzmh_xmatch_df, IsTumorInfilitrate), mapping = aes(y = GZMHExpression, x = 1), width = 0.7, fill = "grey45", color = "pink4") +
  geom_violinhalf(data = subset(gzmh_xmatch_df, !IsTumorInfilitrate), aes(y = GZMHExpression, x = 0), flip = T, width = 0.7, fill = "grey90", color = "grey80") +
  annotate(geom = "segment", y = 0, x = 0, xend = 1) +
  geom_vline(xintercept = 0) +
  geom_vline(xintercept = 1) +
  scale_x_continuous(limits = c(-0.5, 1.5), breaks = c(0, 0.5, 1)) +
  scale_y_continuous(expand = expansion(0)) +
  coord_flip() +
  theme_la_bar() +
  theme(axis.title.x = element_blank(),
        axis.title.y = element_blank(),
        axis.line.y = element_blank(),
        axis.text.x = element_text(color = "black", family = "Arial", size = 13),
        axis.text.y = element_text(color = "black", family = "Arial", size = 13),
        axis.line.x = element_line(arrow = arrow(length = unit(0.1, "in"))))
gzmh_alone_logit_plot
.save_plot("plots/gzmh_logit_plot_S9E", gzmh_alone_logit_plot, width = 3.3, height = 4)

il32_logit_plot <- ggplot(gzmh_xmatch_df, aes(y = GZMHExpression, x = TumorInfiltrateProb)) + 
  geom_line(data = control_predicted_df, aes(y = ControlExpression), linetype = "dotted") +
  geom_violinhalf(data = subset(gzmh_xmatch_df, IsTumorInfilitrate), mapping = aes(y = ControlExpression, x = 1), width = 0.7, fill = "grey45", color = "pink4") +
  geom_violinhalf(data = subset(gzmh_xmatch_df, !IsTumorInfilitrate), aes(y = ControlExpression, x = 0), flip = T, width = 0.7, fill = "grey90", color = "grey80") +
  annotate(geom = "segment", y = 0, x = 0, xend = 1) +
  geom_vline(xintercept = 0) +
  geom_vline(xintercept = 1) +
  scale_x_continuous(limits = c(-0.5, 1.5), breaks = c(0, 0.5, 1)) +
  scale_y_continuous(expand = expansion(0)) +
  coord_flip() +
  theme_la_bar() +
  theme(axis.title.x = element_blank(),
        axis.title.y = element_blank(),
        axis.line.y = element_blank(),
        axis.text.x = element_text(color = "black", family = "Arial", size = 13),
        axis.text.y = element_text(color = "black", family = "Arial", size = 13),
        axis.line.x = element_line(arrow = arrow(length = unit(0.1, "in"))))
il32_logit_plot
.save_plot("plots/il32_logit_plot_S9E", il32_logit_plot, width = 3.3, height = 4)


#### S9F: XMatch vs CCL5+ CD8+ Circulating Cells - Volcano ####

# preview
draw_volcano(msi_blood_xmatch_vs_eff_deg_df,
             up_color = "firebrick1", 
             dn_color = "skyblue4", 
             labeled_up_genes = c("GZMH", "GNLY", "NKG7", "S100B", "IFITM3", "HLA-B", "IL32", "LGALS1"),
             labeled_dn_genes = c("CD27", "NELL2", "TCF7", "RBFOX2", "KLRC4", "SELL"),
             label_size = 3.5)

draw_volcano(msi_blood_xmatch_vs_eff_deg_df,
             up_color = "firebrick1", 
             dn_color = "skyblue4", 
             labeled_up_genes = c("GZMH", "NKG7", "S100B", "IFITM3", "HLA-B", "IL32", "LGALS1"),
             labeled_dn_genes = c("CD27", "NELL2", "TCF7", "RBFOX2", "KLRC4", "SELL"),
             label_size = 3.5,
             save = "xmatch_vs_eff_S9F")


#### S10A: PD1-treatment DEGs - Per Patient Expression Heatmap ####

ordered_samples <- c("H0-UT", "H1-UT", "H2-UT", "H3-UT", "H4-UT",
                     "H1-T", "H2-TR", "H5-T1", "H5-T2", "H6-T1", "H6-T2", 
                     "L1-T", "L2-T", "L8-T", "L9-T", "L10-T")
all_samples <- unique(msi_blood_t_seurat$Sample) # any sample other than one listed above can appear in whatever order
all_ordered_samples <- c(ordered_samples, setdiff(all_samples, ordered_samples))
# remove H7 (no tumor since 2008, no aPD1) and the H2 resistance timepoint (explored separately)
all_ordered_samples <- all_ordered_samples[!(all_ordered_samples %in% c("H7-UTO", "H2-TX"))]

genes_for_heat <- c("STAT1", "CD38", "GBP1", "LAG3", "OAS1", "XAF1", "EPSTI1", 
                    "ETV7", "CD74", "SIRPG", "CORO1A", "PLAAT4", "PSMB9", "PLEK", "ISG15",
                    "FOS", "JUND", "JUN", "TNFAIP3", "FKBP5", "PARP8", "DUSP1", "ZFP36", 
                    "SYTL3", "ZFP36L2", "CELF2", "CEMIP2", "KLRD1")

pd1_deg_heatmap_mat <- AverageExpression(msi_blood_t_seurat[, msi_blood_gzmh_cells], 
                                         features = genes_for_heat, 
                                         group.by = "Sample")$RNA
pd1_deg_heatmap_mat <- pd1_deg_heatmap_mat[, all_ordered_samples]
pd1_deg_heatmap_mat <- t(scale(t(pd1_deg_heatmap_mat)))
pd1_deg_heatmap_df <- as.data.frame(pd1_deg_heatmap_mat)
pd1_deg_heatmap_df$Gene <- rownames(pd1_deg_heatmap_df)
pd1_deg_heatmap_df <- reshape2::melt(pd1_deg_heatmap_df)
colnames(pd1_deg_heatmap_df)[2] <- "Sample" 

pd1_deg_heatmap_df$Sample <- factor(pd1_deg_heatmap_df$Sample, levels = all_ordered_samples)

pd1_deg_heatmap_df$Gene <- factor(pd1_deg_heatmap_df$Gene, levels = genes_for_heat)

pd1_deg_heatmap <- ggplot(pd1_deg_heatmap_df, aes(x = Sample, y = Gene, fill = value)) +
  geom_tile(color = "white") +
  geom_vline(xintercept = 5.5, color = "white", size = 2) +
  geom_vline(xintercept = 11.5, color = "white", size = 2) +
  geom_vline(xintercept = 16.5, color = "white", size = 2) +
  scale_fill_gradient2(low = "dodgerblue3", high = "red3", mid = "white", limits = c(-2, 2), oob = scales::squish, name = "") +
  scale_y_discrete(expand = expansion(0)) +
  theme_la() +
  theme(axis.ticks.x = element_blank(),
        axis.text.x = element_text(angle = 45, hjust = 1),
        axis.text.y = element_text(size = 13),
        axis.ticks.y = element_blank(),
        axis.title.x = element_blank(),
        axis.line.x = element_line(size = 0.5),
        legend.frame = element_rect(color = "black"),
        legend.ticks = element_line(color = "black"),
        axis.title.y = element_blank())
pd1_deg_heatmap
.save_plot("plots/pd1_deg_heatmap_S10A", pd1_deg_heatmap, 15, 7)


#### S10B: Correlation of PD1-treatment DEGs TMB-H vs MSI-H - Scatterplot ####

blood_gmzh_on_vs_off_combined_deg_df <- subset(blood_gmzh_on_vs_off_combined_deg_df, MSIH.pct.1 > 0.09 | MSIH.pct.2 > 0.09 | MSS.pct.1 > 0.09 | MSS.pct.2 > 0.09)
blood_gmzh_on_vs_off_combined_deg_df$SigLevel <- "None"
blood_gmzh_on_vs_off_combined_deg_df$SigLevel[blood_gmzh_on_vs_off_combined_deg_df$MSIH.p_val_adj > 0.05 & blood_gmzh_on_vs_off_combined_deg_df$MSS.p_val_adj <= 0.05] <- "Single"
blood_gmzh_on_vs_off_combined_deg_df$SigLevel[blood_gmzh_on_vs_off_combined_deg_df$MSIH.p_val_adj <= 0.05 & blood_gmzh_on_vs_off_combined_deg_df$MSS.p_val_adj > 0.05] <- "Single"
blood_gmzh_on_vs_off_combined_deg_df$SigLevel[blood_gmzh_on_vs_off_combined_deg_df$MSIH.p_val_adj <= 0.05 & blood_gmzh_on_vs_off_combined_deg_df$MSS.p_val_adj <= 0.05] <- "Double"

blood_gmzh_on_vs_off_combined_deg_df$Label <- F
interesting_genes <- c("CD38", "BCL3", "DUSP10", 
                       "DDIT4", "NR4A2", "ZFP36", 
                       "HLA-G", "CD69", "ISG15", 
                       "LAG3", "ETF1", "TRAF3", 
                       "IFNG", "STX11", 
                       "CSRNP1", "PMAIP1", "GZMK", 
                       "TXNIP", "TCF7",
                       "PZP", "RBFOX2", "JUN")
blood_gmzh_on_vs_off_combined_deg_df[interesting_genes, "Label"] <- T

tmbhigh_msihi_scatterplot <- ggplot(blood_gmzh_on_vs_off_combined_deg_df, aes(x = MSIH.avg_log2FC, y = MSS.avg_log2FC)) +
  geom_hline(yintercept = 0, linetype = "dotted", size = 0.5) +
  geom_vline(xintercept = 0, linetype = "dotted", size = 0.5) +
  geom_point(data = subset(blood_gmzh_on_vs_off_combined_deg_df, SigLevel == "Single"), fill = "grey60", size = 1.25, shape = 21, color = "grey80", alpha = 0.5) +
  geom_point(data = subset(blood_gmzh_on_vs_off_combined_deg_df, SigLevel == "Double"), fill = "black", size = 1.5, shape = 21, color = "grey30", alpha = 0.5) +
  geom_label_repel(data = subset(blood_gmzh_on_vs_off_combined_deg_df, Label), fill = alpha("white", 0.5), max.overlaps = 100,
                   aes(label = Gene), color = "black", size = 3, alpha = 0.7, fontface = "bold", segment.color = "grey70",
                   position = position_nudge_center(x = 0.5, y = 0.5, center_x = 0, center_y = 0, direction = "radial")) +
  scale_x_continuous(limits = c(-3, 7.5)) +
  scale_y_continuous(limits = c(-2.5, 5)) +
  theme_la() +
  theme(panel.border = element_rect(fill = NA),
        axis.text.x = element_text(size = 10),
        axis.title.x = element_blank(),
        axis.title.y = element_blank(),
        axis.text.y = element_text(size = 10))
tmbhigh_msihi_scatterplot
.save_plot("plots/tmbhigh_msihi_deg_scatterplot_S10B", tmbhigh_msihi_scatterplot, width = 5, height = 5)


#### S11A: TMB-H MSS Patient CEA Levels Curve ####

p3952_cea_df <- p3952_cea_df[!is.na(p3952_cea_df$CEA),]
p3952_cea_plot <- ggplot(p3952_cea_df, aes(x = Day, y = CEA)) +
  geom_point() +
  geom_line() +
  theme_la_bar() +
  theme(axis.line.y = element_line(arrow = arrow(length = unit(0.1, "in"))))
p3952_cea_plot
.save_plot("plots/p3952_cea_plot_S11A", p3952_cea_plot, width = 4, height = 2.5)


#### S11C: TMB-H MSS Patient WES ####

# simplify a few very long consequence strings
p3952_wes_df$Consequence[p3952_wes_df$Consequence == "splice_acceptor_variant&coding_sequence_variant&intron_variant"] <- "splice_acceptor_variant_coding"
p3952_wes_df$Consequence[p3952_wes_df$Consequence == "splice_region_variant&intron_variant"] <- "splice_region_variant_intron"
p3952_wes_df$Consequence[p3952_wes_df$Consequence == "missense_variant&splice_region_variant"] <- "missense_splice_region_variant "

p3952_wes_plot <- ggplot(p3952_wes_df, aes(x = Consequence, y = VariantFreq/100)) +
  geom_jitter(aes(size = totalDepth), alpha = 0.75, width = 0.2, color = "black", fill = "grey90", shape = 21) +
  scale_y_continuous(limits = c(0, 0.5), expand = expansion(0), name = "Variant Allele Frequency") +
  scale_x_discrete(labels = c("3'_UTR", "5'_UTR", "downstream\ngene", "frameshift", "intergenic", "intron",
                              "missense\nsplice", "missense", "noncoding\nexon", 
                              "splice\nacceptor", "splice acceptor\ncoding", "splice\nregion",
                              "stop\ngained", "synonymous", "upstream\ngene")) +
  scale_size_area(name = "Depth (reads)") +
  annotate("text", label = "346 total variants\n(226 coding non-synonymous)",
           x = 0.7, y = 0.44, size = 3, hjust = 0, fontface = "bold") + 
  theme_bw() +
  theme(axis.text.x = element_text(angle = 60, hjust = 1),
        axis.title.x = element_blank(),
        panel.grid.minor.y = element_blank(),
        panel.grid.major.y = element_blank())
p3952_wes_plot
.save_plot("plots/p3952_wes_plot_S11C", p3952_wes_plot, width = 8, height = 3)


