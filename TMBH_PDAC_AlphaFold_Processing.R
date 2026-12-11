# TMBH_PDAC_AlphaFold_Processing.R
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

library(MatrixGenerics)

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

finalized_pvac_neopeptides_df <- read.table("processed_data/alphafold3/pvac_neopeptides.tsv", sep = "\t")

af3_decoy_df <- subset(read.table("processed_data/alphafold3/af3_decoy_summary.tsv", sep = "\t", header = T), model == "top")
colnames(af3_decoy_df)[4] <- "tcell_phenotype"

af3_viral_df <- subset(read.table("processed_data/alphafold3/af3_viral_summary.tsv", sep = "\t", header = T), model == "top")
af3_viral_pred_df <- subset(read.table("processed_data/alphafold3/af3_viral_v2_summary.tsv", sep = "\t", header = T), model == "top")
af3_viral_pred_df$peptide_type <- "viral"
af3_viral_df <- rbind(af3_viral_df, af3_viral_pred_df)
colnames(af3_viral_df)[4] <- "tcell_phenotype"

af3_antigen_df <- subset(read.table("processed_data/alphafold3/af3_antigen_summary.tsv", sep = "\t", header = T), model == "top")
af3_taa_df <- subset(af3_antigen_df, peptide_type == "taa")
af3_neoantigen_df <- subset(af3_antigen_df, peptide_type != "taa")
af3_neoantigen_df <- subset(af3_neoantigen_df, peptide %in% finalized_pvac_neopeptides_df$MT.Epitope.Seq)
af3_neoantigen_df$peptide_type <- "neoantigen"
af3_taa_df$peptide_type <- "TAA"
af3_antigen_df <- rbind(af3_taa_df, af3_neoantigen_df)
colnames(af3_antigen_df)[4] <- "tcell_phenotype"

af3_antigen_df$median_pae_tcr_mhc <- rowMedians(as.matrix(af3_antigen_df[, c("pae_min_A_D", 
                                                                             "pae_min_A_E", 
                                                                             "pae_min_D_A", 
                                                                             "pae_min_E_A")]))
af3_decoy_df$median_pae_tcr_mhc <- rowMedians(as.matrix(af3_decoy_df[, c("pae_min_A_D", 
                                                                         "pae_min_A_E", 
                                                                         "pae_min_D_A",
                                                                         "pae_min_E_A")]))
af3_viral_df$median_pae_tcr_mhc <- rowMedians(as.matrix(af3_viral_df[, c("pae_min_A_D", 
                                                                         "pae_min_A_E",
                                                                         "pae_min_D_A", 
                                                                         "pae_min_E_A")]))

wanted_cols <- c(1:9, 15, 16, 79, 80)
af3_antigen_df <- af3_antigen_df[, wanted_cols]
af3_decoy_df <- af3_decoy_df[, wanted_cols]
af3_viral_df <- af3_viral_df[, wanted_cols]
af3_all_pep_df <- rbind(rbind(af3_antigen_df, af3_decoy_df), af3_viral_df)

af3_all_pep_df$tcr_id_mhc <- paste0(af3_all_pep_df$tcr_id, "_", af3_all_pep_df$mhc)

peptide_offset_map <- rep(0, length(unique(af3_all_pep_df$peptide)))
names(peptide_offset_map) <- unique(af3_all_pep_df$peptide)
for (pep in names(peptide_offset_map)) {
  peptide_offset_map[pep] <- mean(subset(af3_all_pep_df, peptide == pep & tcell_phenotype == "naive_CD8")$min_pae_tcr_pep)
}

tcr_offset_map <- rep(0, length(unique(af3_antigen_df$tcr_id)))
names(tcr_offset_map) <- unique(af3_antigen_df$tcr_id)
for (tcr in names(tcr_offset_map)) {
  tcr_offset_map[tcr] <- mean(subset(af3_decoy_df, tcr_id == tcr)$min_pae_tcr_pep)
}

af3_all_pep_df$peptide_offset <- peptide_offset_map[af3_all_pep_df$peptide]
af3_all_pep_df$tcr_offset <- tcr_offset_map[af3_all_pep_df$tcr_id]

#### MHC restriction per TCR

tcr_id_phenotype_map <- af3_decoy_df$tcell_phenotype
names(tcr_id_phenotype_map) <- af3_decoy_df$tcr_id
tcr_id_phenotype_map <- tcr_id_phenotype_map[unique(names(tcr_id_phenotype_map))]

all_tcrs <- unique(af3_all_pep_df$tcr_id)
all_mhc <- unique(af3_all_pep_df$mhc)
tcr_mhc_summary_df <- expand.grid(all_tcrs, all_mhc)
colnames(tcr_mhc_summary_df) <- c("TCR", "MHC")
tcr_mhc_summary_df$PairID <- paste0(tcr_mhc_summary_df$TCR, "_", tcr_mhc_summary_df$MHC)
tcr_mhc_summary_df$Phenotype <- tcr_id_phenotype_map[tcr_mhc_summary_df$TCR]
tcr_mhc_summary_df$MedianPAE <- NA
for (i in 1:nrow(tcr_mhc_summary_df)) {
  cur_tcr <- tcr_mhc_summary_df$TCR[i]
  cur_mhc <- tcr_mhc_summary_df$MHC[i]
  all_pae <- subset(af3_all_pep_df, tcr_id == cur_tcr & mhc == cur_mhc)$median_pae_tcr_mhc
  tcr_mhc_summary_df$MedianPAE[i] <- median(all_pae)
}

tcr_mhc_restricted_df <- data.frame()
for (tcr in all_tcrs) {
  curr_tcr_subset_df <- subset(tcr_mhc_summary_df, TCR == tcr)
  curr_tcr_paes <- curr_tcr_subset_df$MedianPAE
  winner_index <- which.min(curr_tcr_paes)
  tcr_mhc_restricted_df <- rbind(tcr_mhc_restricted_df, curr_tcr_subset_df[winner_index, ])
}


### Multivariate Regression

mvr_reg_df <- subset(af3_all_pep_df, tcr_id_mhc %in% tcr_mhc_restricted_df$PairID)
af3_mvr_fitted_model <- lm(min_pae_tcr_pep ~ peptide_offset + tcr_offset + peptide_type*tcell_phenotype,  data = mvr_reg_df)
summary(af3_mvr_fitted_model)

af3_mvr_fitted_df <- data.frame(confint(af3_mvr_fitted_model))
af3_mvr_fitted_df$Coeff <- unlist(coefficients(af3_mvr_fitted_model))
colnames(af3_mvr_fitted_df) <- c("LowCI", "HighCI", "Value")
af3_mvr_fitted_df <- af3_mvr_fitted_df[-c(1),] # remove intercept
af3_mvr_fitted_df$Significant <- F
af3_mvr_fitted_df$Significant[c(1, 2, 3, 7, 9, 10, 17)] <- T
af3_mvr_fitted_df$Name <- rownames(af3_mvr_fitted_df)

write.csv(af3_mvr_fitted_df, "processed_data/alphafold3/af3_mvr_fitted_df.csv")




