# TMBH_PDAC_SingleCell_Processing.R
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

## Executing this file in full will generate the following Seurat objects (saved as Rds files):
## - msi_tumor_t_seurat
## - msi_tumor_nont_seurat
## - msi_gct_tumor_seurat
## - msi_blood_t_seurat
## 
## It will also generate data frames of TCR data and DEGs (saved as CSVs), including:
## - msi_tumor_tcr_cell_df
## - msi_blood_tcr_cell_df
## - msi_xmatch_clonotype_df
## - msi_xmatch_plus_clonotype_df
## - blood_gmzh_on_vs_off_combined_deg_df
## - blood_hi_gzmh_on_vs_off_deg
## - blood_low_gzmh_on_vs_off_deg
## - tumor_t_act_tx_all_deg_df
## - tumor_t_act_tx_hi_v_low_deg_df
## - tumor_t_res_tx_deg_df
## - msi_blood_xmatch_vs_eff_deg_df
## - t_res_hgsea_df
## - t_act_hgsea_df
## - msi_blood_xmatch_roc_df
## - msi_blood_gzmh_cells


library(Seurat)
library(MAST)
library(fgsea)
library(DropletUtils)
library(harmony)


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

source("LA_Common_TCR_Utilities.R")

load("reference/hallmark_pathways.RData")

RERUN_CLUSTERING <- FALSE # setting to true will force all Seurat objects to re-compute UMAP and SLM clustering

#### *** Tumor ***  ####

tumor_meta_df <- read.csv("tumor_metadata.csv", colClasses = "character")
rownames(tumor_meta_df) <- tumor_meta_df$Sample


#### Old Tumor GEX Data (CCR 2024 Paper) ####

ccr24_meta_sub_df <- subset(tumor_meta_df, Lib1 == "ccr24_til")
ccr24_raw_data <- Read10X("raw_data/ccr24_til/raw_feature_bc_matrix/")
cc24_known_til_cellbarcodes_df <- read.csv("processed_data/ccr24_til_known_barcodes.csv")
ccr24_raw_data <- ccr24_raw_data[, cc24_known_til_cellbarcodes_df[,1]]
ccr24_raw_seurat <- CreateSeuratObject(counts = ccr24_raw_data, project = "ccr24_til", min.cells = 3)
ccr24_raw_seurat$Patient <- cc24_known_til_cellbarcodes_df[,2]
ccr24_raw_seurat$PanID <- NA
ccr24_raw_seurat$Sample <- NA
ccr24_raw_seurat$Treatment <- NA
ccr24_raw_seurat$HxRT <- NA
ccr24_raw_seurat$TMBClass <- NA
ccr24_raw_seurat$MSClass <- NA
for (i in 1:nrow(ccr24_meta_sub_df)) {
  print("Annotating...")
  meta_id_i <- ccr24_meta_sub_df$Patient[i]
  ccr24_raw_seurat$Patient[ccr24_raw_seurat$Patient == meta_id_i] <- ccr24_meta_sub_df$Patient[i]
  ccr24_raw_seurat$Sample[ccr24_raw_seurat$Patient == meta_id_i] <- ccr24_meta_sub_df$Sample[i]
  ccr24_raw_seurat$Treatment[ccr24_raw_seurat$Patient == meta_id_i] <- ccr24_meta_sub_df$Treatment[i]
  ccr24_raw_seurat$HxRT[ccr24_raw_seurat$Patient == meta_id_i] <- ccr24_meta_sub_df$HxRT[i]
  ccr24_raw_seurat$TMBClass[ccr24_raw_seurat$Patient == meta_id_i] <- ccr24_meta_sub_df$TMBclass[i]
  ccr24_raw_seurat$MSClass[ccr24_raw_seurat$Patient == meta_id_i] <- ccr24_meta_sub_df$MSClass[i]
}
ccr24_raw_seurat <- RenameCells(ccr24_raw_seurat, add.cell.id = ccr24_raw_seurat$Sample)


#### New Tumor GEX Data ####

create_seurat_for_lib <- function(lib_name) {
  raw_counts <- Read10X(paste0("raw_data/", tolower(lib_name), "/raw_feature_bc_matrix"))
  droplet_df <- emptyDrops(raw_counts)
  true_cell_droplets <- rownames(droplet_df)[which(droplet_df$FDR <= 0.01)]
  print(paste0(lib_name, ": detected ", length(true_cell_droplets), " cell-containing droplets."))
  raw_seurat <- CreateSeuratObject(counts = raw_counts[, true_cell_droplets], project = lib_name, min.cells = 3)
  return(raw_seurat)
}

individual_tumor_seurat_list <- list()

for (i in 1:nrow(tumor_meta_df)) {
  print(paste0("Processing ", rownames(tumor_meta_df)[i], "..."))
  cur_tumor_lib <- tumor_meta_df$Lib1[i]
  
  # CCR-2024 samples need special processing to be done (see above)
  if (cur_tumor_lib == "ccr24_til") {
    next()
  }
  
  cur_pt <- tumor_meta_df$Patient[i]
  cur_raw_seurat <- create_seurat_for_lib(tumor_meta_df$Lib1[i])
  
  additional_tumor_lib <- tumor_meta_df$Lib2[i]
  if (!is.na(additional_tumor_lib)) {
    print("Extra library detected...")
    additional_seurat <- create_seurat_for_lib(additional_tumor_lib)
    cur_raw_seurat <- RenameCells(cur_raw_seurat, new.names = paste0(Cells(cur_raw_seurat), "_1"))
    additional_seurat <- RenameCells(additional_seurat, new.names = paste0(Cells(additional_seurat), "_2"))
    cur_raw_seurat <- merge(cur_raw_seurat, additional_seurat)
  }
  
  print("Annotating...")
  cur_raw_seurat$Sample <- tumor_meta_df$Sample[i] 
  cur_raw_seurat$Patient <- cur_pt
  cur_raw_seurat$Treatment <- tumor_meta_df$Treatment[i]
  cur_raw_seurat$HxRT <- tumor_meta_df$HxRT[i]
  cur_raw_seurat$PanID <- tumor_meta_df$PanID[i]
  cur_raw_seurat$TMBClass <- tumor_meta_df$TMBclass[i]
  cur_raw_seurat$MSClass <- tumor_meta_df$MSClass[i]
  
  cur_raw_seurat <- RenameCells(cur_raw_seurat, add.cell.id = cur_raw_seurat$Sample)
  
  # There could be multiple samples from the same patient (e.g. different timepoints)
  # But we need per-patient seurat objects for integration down the line
  if (is.null(individual_tumor_seurat_list[[cur_pt]])) {
    individual_tumor_seurat_list[[cur_pt]] <- subset(cur_raw_seurat, Patient == cur_pt)
  } else {
    individual_tumor_seurat_list[[cur_pt]] <- merge(individual_tumor_seurat_list[[cur_pt]], subset(cur_raw_seurat, Patient == cur_pt))
  }
}

individual_tumor_seurat_list[["L8"]] <- subset(ccr24_raw_seurat, Patient == "L8")
individual_tumor_seurat_list[["L9"]] <- subset(ccr24_raw_seurat, Patient == "L9")
individual_tumor_seurat_list[["L10"]] <- subset(ccr24_raw_seurat, Patient == "L10")

trimmed_individual_tumor_seurat_list <- lapply(individual_tumor_seurat_list, function(s) {
  print(paste0("Before filtering: ", ncol(s), " cells."))
  s$PercentMT <- PercentageFeatureSet(s, "^MT")
  print(summary(s$PercentMT))
  print(summary(s$nCount_RNA))
  print(summary(s$nFeature_RNA))
  high_rna_cutoff <- mean(s$nCount_RNA) + 3 * sd(s$nCount_RNA)
  s <- subset(s, PercentMT < 20 & nCount_RNA <= high_rna_cutoff & nFeature_RNA >= 300)
  s <- JoinLayers(s, assay = "RNA", layers = "counts")
  print(paste0("After filtering: ", ncol(s), " cells."))
  return(s)
})

msi_tumor_seurat <- merge(trimmed_individual_tumor_seurat_list[[1]],
                          trimmed_individual_tumor_seurat_list[2:length(trimmed_individual_tumor_seurat_list)])
msi_tumor_seurat@project.name <- "MSItumor"

msi_tumor_seurat$Group <- gsub("[0-9]*-", "", msi_tumor_seurat$Sample)
msi_tumor_seurat$TMBTxClass <- "Unknown"
msi_tumor_seurat$TMBTxClass[msi_tumor_seurat$Group == "LUT"] <- "LowUntx"
msi_tumor_seurat$TMBTxClass[msi_tumor_seurat$Group == "LT"] <- "LowTx"
msi_tumor_seurat$TMBTxClass[msi_tumor_seurat$Group == "HUT"] <- "HiUntx"
msi_tumor_seurat$TMBTxClass[msi_tumor_seurat$Group %in% c("HT", "HTR", "HTX")] <- "HiTx"

msi_tumor_seurat <- NormalizeData(msi_tumor_seurat)
msi_tumor_seurat <- FindVariableFeatures(msi_tumor_seurat, nfeatures = 3000)
msi_tumor_seurat <- ScaleData(msi_tumor_seurat)
msi_tumor_seurat$RNA <- JoinLayers(msi_tumor_seurat$RNA)
msi_tumor_seurat <- RunPCA(msi_tumor_seurat, npcs = 50)

apply_known_embedding <- function(some_seurat, umap_to_apply_df, cluster_labels_to_apply_df) {
  valid_cells <- intersect(Cells(some_seurat), rownames(umap_to_apply_df))
  some_seurat <- some_seurat[, valid_cells]
  some_seurat[["umap"]] <- CreateDimReducObject(as.matrix(umap_to_apply_df[valid_cells,]), key = "umap_", assay = "RNA")
  cluster_ids <- cluster_labels_to_apply_df[Cells(some_seurat), "Cluster"]
  Idents(some_seurat) <- factor(cluster_ids)
  some_seurat$seurat_clusters <- factor(cluster_ids)
  return(some_seurat)
}

# To avoid the unpredictability of heuristic embedding/clustering, 
# import UMAP coordinates and cluster assignments from published analysis
if (RERUN_CLUSTERING) {
  msi_tumor_seurat <- RunUMAP(msi_tumor_seurat, reduction = "pca", dims = 1:50)
  msi_tumor_seurat <- FindNeighbors(msi_tumor_seurat, reduction = "umap", dims = 1:2, k.param = 20)
  msi_tumor_seurat <- FindClusters(msi_tumor_seurat, resolution = 0.1, algorithm = 3)
} else {
  msi_tumor_umap_embeddings_df <- read.csv("processed_data/msi_tumor_umap_embeddings.csv", row.names = 1)
  msi_tumor_cluster_mapping_df <- read.csv("processed_data/msi_tumor_cluster_mapping.csv", row.names = 1)
  msi_tumor_seurat <- apply_known_embedding(msi_tumor_seurat, 
                                            msi_tumor_umap_embeddings_df, 
                                            msi_tumor_cluster_mapping_df)
}


#### Tumor T cell Seurat ####

msi_tumor_t_umap_embeddings_df <- read.csv("processed_data/msi_tumor_t_umap_embeddings.csv", row.names = 1)
msi_tumor_t_cluster_mapping_df <- read.csv("processed_data/msi_tumor_t_cluster_mapping.csv", row.names = 1)

# Original
# tumor_tcells <- Cells(msi_tumor_seurat)[Idents(msi_tumor_seurat) %in% c(0, 2, 4, 6, 7, 9, 10, 11, 18, 20, 22, 25)]
tumor_tcells <- intersect(Cells(msi_tumor_seurat), rownames(msi_tumor_t_umap_embeddings_df))

# Remove TCR variable genes to prevent clustering by clones
tumor_nontcr_genes <-  rownames(msi_tumor_seurat)[!grepl("^TR[AB]V", rownames(msi_tumor_seurat))]
msi_tumor_t_seurat <- msi_tumor_seurat[tumor_nontcr_genes, tumor_tcells]
msi_tumor_t_seurat@project.name <- "MSItumorT"

msi_tumor_t_seurat <- FindVariableFeatures(msi_tumor_t_seurat, nfeatures = 2000)
msi_tumor_t_seurat <- ScaleData(msi_tumor_t_seurat)
msi_tumor_t_seurat <- RunPCA(msi_tumor_t_seurat)

# To avoid the unpredictability of heuristic embedding/clustering, 
# import UMAP coordinates and cluster assignments from published analysis
if (RERUN_CLUSTERING) {
  msi_tumor_t_seurat <- RunHarmony(msi_tumor_t_seurat, group.by.vars = c("Patient"), dims.use = 1:20, theta = 1.5, lambda = NULL, sigma = 0.1)
  msi_tumor_t_seurat <- RunUMAP(msi_tumor_t_seurat, reduction = "harmony", dims = 1:20, seed.use = 11)
  msi_tumor_t_seurat <- FindNeighbors(msi_tumor_t_seurat, reduction = "harmony", dims = 1:20, k.param = 15)
  msi_tumor_t_seurat <- FindClusters(msi_tumor_t_seurat, resolution = 0.5, algorithm = 3, random.seed = 22)
} else {
  msi_tumor_t_seurat <- apply_known_embedding(msi_tumor_t_seurat, 
                                              msi_tumor_t_umap_embeddings_df,
                                              msi_tumor_t_cluster_mapping_df)
}

msi_tumor_t_cluster_marker_df <- FindAllMarkers(msi_tumor_t_seurat, only.pos = T)


#### Tumor Non-T cells Seurat ####

msi_tumor_nont_umap_embeddings_df <- read.csv("processed_data/msi_tumor_nont_umap_embeddings.csv", row.names = 1)
msi_tumor_nont_cluster_mapping_df <- read.csv("processed_data/msi_tumor_nont_cluster_mapping.csv", row.names = 1)

# tumor_nontcells <- setdiff(Cells(msi_tumor_seurat), Cells(msi_tumor_t_seurat))
tumor_nontcells <- intersect(Cells(msi_tumor_seurat), rownames(msi_tumor_nont_umap_embeddings_df))

msi_tumor_nont_seurat <- msi_tumor_seurat[, tumor_nontcells]
msi_tumor_nont_seurat@project.name <- "MSItumorNonT"

msi_tumor_nont_seurat <- FindVariableFeatures(msi_tumor_nont_seurat)
msi_tumor_nont_seurat <- ScaleData(msi_tumor_nont_seurat)
msi_tumor_nont_seurat <- RunPCA(msi_tumor_nont_seurat)

# To avoid the unpredictability of heuristic embedding/clustering, 
# import UMAP coordinates and cluster assignments from published analysis
if (RERUN_CLUSTERING) {
  msi_tumor_nont_seurat <- RunHarmony(msi_tumor_nont_seurat, group.by.vars = c("Patient"), dims.use = 1:20)
  msi_tumor_nont_seurat <- RunUMAP(msi_tumor_nont_seurat, reduction = "harmony", dims = 1:20)
  msi_tumor_nont_seurat <- FindNeighbors(msi_tumor_nont_seurat, reduction = "harmony", dims = 1:20)
  msi_tumor_nont_seurat <- FindClusters(msi_tumor_nont_seurat, resolution = 0.3, algorithm = 3, random.seed = 11)
} else {
  msi_tumor_nont_seurat <- apply_known_embedding(msi_tumor_nont_seurat, 
                                                 msi_tumor_nont_umap_embeddings_df,
                                                 msi_tumor_nont_cluster_mapping_df) 
}

msi_tumor_nont_cluster_markers_df <- FindAllMarkers(msi_tumor_nont_seurat, only.pos = T)


#### Tumor TCR Data ####

read_tumor_tcr_chain_data <- function(library, pt, sample, suffix = NULL, strict = T) {
  pt_seurat <- individual_tumor_seurat_list[[pt]]
  print(pt_seurat)
  valid_barcodes <- Cells(pt_seurat)[pt_seurat$Sample == sample]
  valid_barcodes_trimmed <- unlist(lapply(strsplit(valid_barcodes, "_", fixed = T), `[`, 2))
  tcr_chain_df <- read.csv(paste0("raw_data/", tolower(library), "/all_contig_annotations.csv"))
  if (strict) {
    tcr_chain_df <- subset(tcr_chain_df, barcode %in% valid_barcodes_trimmed & productive == "true" & high_confidence == "true")
  } else {
    tcr_chain_df <- subset(tcr_chain_df, barcode %in% valid_barcodes_trimmed & productive == "true")
  }
  if (nrow(tcr_chain_df) > 0) {
    tcr_chain_df <- tcr_chain_df[,-c(2, 4, 11, 12, 29, 30, 31)]
    if (is.null(suffix)) {
      tcr_chain_df$barcode <- paste0(sample, "_", tcr_chain_df$barcode)
    } else {
      tcr_chain_df$barcode <- paste0(sample, "_", tcr_chain_df$barcode, "_", suffix)
    }
    tcr_chain_df$Patient <- pt
    tcr_chain_df$Sample <- sample
  }
  
  return(tcr_chain_df)
}


msi_tumor_tcr_chain_df <- NULL
for (i in 1:nrow(tumor_meta_df)) {
  print("Reading next TCR library...")
  suffix <- NULL
  additional_lib <- tumor_meta_df$Lib2[i]
  if (!is.na(additional_lib)) {
    suffix <- 1
  }
  curr_tcr_chain_df <- read_tumor_tcr_chain_data(tumor_meta_df$Lib1[i], 
                                                 pt = tumor_meta_df$Patient[i], 
                                                 sample = tumor_meta_df$Sample[i],
                                                 suffix = suffix)
  print(nrow(curr_tcr_chain_df))
  if (!is.na(additional_lib)) {
    additional_tcr_df <- read_tumor_tcr_chain_data(additional_lib, 
                                                   pt = tumor_meta_df$Patient[i], 
                                                   sample = tumor_meta_df$Sample[i],
                                                   suffix = 2)
    print(nrow(additional_tcr_df))
    curr_tcr_chain_df <- rbind(curr_tcr_chain_df, additional_tcr_df)
  }
  
  if (is.null(msi_tumor_tcr_chain_df)) {
    msi_tumor_tcr_chain_df <- curr_tcr_chain_df
  } else {
    msi_tumor_tcr_chain_df <- rbind(msi_tumor_tcr_chain_df, curr_tcr_chain_df)
  }
}

msi_tumor_tcr_cell_df <- aggregate_tcr_chains_by_cell(msi_tumor_tcr_chain_df)
msi_tumor_tcr_cell_df <- annotate_cell_tcr_chains(msi_tumor_tcr_cell_df)
rownames(msi_tumor_tcr_cell_df) <- msi_tumor_tcr_cell_df$Cell

msi_tumor_chain_clonotype_df <- assign_clonotypes(msi_tumor_tcr_cell_df)

msi_tumor_tcr_cell_df$Clonotype <- msi_tumor_chain_clonotype_df[msi_tumor_tcr_cell_df$ChainSet, "FinalClonotype"]
msi_tumor_tcr_cell_df$Patient <- sapply(strsplit(rownames(msi_tumor_tcr_cell_df), "-"), `[`, 1)
msi_tumor_tcr_cell_df$Cluster <- Idents(msi_tumor_t_seurat)[msi_tumor_tcr_cell_df$Cell]
msi_tumor_tcr_cell_df$Sample <- msi_tumor_t_seurat$Sample[msi_tumor_tcr_cell_df$Cell]
msi_tumor_tcr_cell_df$Group <- msi_tumor_t_seurat$Group[msi_tumor_tcr_cell_df$Cell]

# Feed back cluster info to the chain data frame
msi_tumor_tcr_chain_df$Cluster <- Idents(msi_tumor_t_seurat)[msi_tumor_tcr_chain_df$barcode]

msi_tumor_clonotype_df <- aggregate(Cell ~ Clonotype, msi_tumor_tcr_cell_df, FUN = length)
rownames(msi_tumor_clonotype_df) <- msi_tumor_clonotype_df$Clonotype
colnames(msi_tumor_clonotype_df)[2] <- "CloneFreq"

msi_tumor_tcr_cell_df$CloneFrequency <- msi_tumor_clonotype_df[msi_tumor_tcr_cell_df$Clonotype, "CloneFreq"]


#### VDJmatch for viral TCRs ####

export_tcrs_for_vdjmatch <- function(tcr_df, filename) {
  .export_tcr_chains_for_vdjmatch(tcr_df, "TRA", filename)
  .export_tcr_chains_for_vdjmatch(tcr_df, "TRB", filename)
}

.export_tcr_chains_for_vdjmatch <- function(tcr_df, chaintype, filename) {
  tcr_df <- subset(tcr_df, chain == chaintype)
  brief_tcr_df <- tcr_df[, c("cdr3", "v_gene",  "j_gene")]
  brief_tcr_df$ComboID <- paste0(brief_tcr_df$v_gene, brief_tcr_df$j_gene, brief_tcr_df$cdr3)
  brief_tcr_df <- brief_tcr_df[!duplicated(brief_tcr_df$ComboID),]
  
  exportable_tcr_df <- data.frame(sequence_id = paste0("seq", rownames(brief_tcr_df)),
                                  clonotype_id = paste0("clone", rownames(brief_tcr_df)), 
                                  locus = chaintype,
                                  v_call = brief_tcr_df$v_gene,
                                  j_call = brief_tcr_df$j_gene,
                                  junction_aa = brief_tcr_df$cdr3)
  
  write.table(exportable_tcr_df, paste0("processed_data/vdjmatch/", filename, "_", chaintype, ".txt"), sep = "\t", quote = F, row.names = F)
}

# For reference,  VDJmatch was run in Python: 
# export_tcrs_for_vdjmatch(msi_tumor_tcr_chain_df, "msi_tumor_tcrs")
# export_tcrs_for_vdjmatch(msi_blood_tcr_chain_df, "msi_blood_tcrs")
# > vdjmatch match msi_tumor_tcrs_TRA.txt --locus TRA --search-mode ball --max-radius 1 --threads 4
# > vdjmatch match msi_tumor_tcrs_TRB.txt --locus TRB --search-mode ball --max-radius 1 --threads 4

vdj_match_tumor_tra_df <- read.csv("processed_data/vdjmatch/output_A_tumor/vdjmatch_out.msi_tumor_tcrs_TRA.hits.txt", sep = "\t", header = T)
vdj_match_tumor_tra_df <- subset(vdj_match_tumor_tra_df, query_cdr3 == db_cdr3) # filter for exact matches
vdj_match_tumor_tra_df <- subset(vdj_match_tumor_tra_df, antigen_species != "HomoSapiens") # filter out human antigens (only want viral)
vdj_match_tumor_tra_df <- subset(vdj_match_tumor_tra_df, vdjdb_score > 0) # filter out low confidence hits
msi_tumor_viral_cdr3_alphas <- unique(vdj_match_tumor_tra_df$query_cdr3)

vdj_match_tumor_trb_df <- read.csv("processed_data/vdjmatch/output_B_tumor/vdjmatch_out.msi_tumor_tcrs_TRB.hits.txt", sep = "\t", header = T)
vdj_match_tumor_trb_df <- subset(vdj_match_tumor_trb_df, query_cdr3 == db_cdr3) # filter for exact matches
vdj_match_tumor_trb_df <- subset(vdj_match_tumor_trb_df, antigen_species != "HomoSapiens") # filter out human antigens (only want viral)
vdj_match_tumor_trb_df <- subset(vdj_match_tumor_trb_df, vdjdb_score > 0) # filter out low confidence hits
msi_tumor_viral_cdr3_betas <- unique(vdj_match_tumor_trb_df$query_cdr3)

msi_tumor_tcr_chain_df$LikelyViral <- F
msi_tumor_tcr_chain_df$LikelyViral[msi_tumor_tcr_chain_df$cdr3 %in% c(msi_tumor_viral_cdr3_alphas, msi_tumor_viral_cdr3_betas)] <- T

msi_tumor_tcr_cell_df$LikelyViralChains <- 0
for (i in 1:nrow(msi_tumor_tcr_cell_df)) {
  current_cell <- msi_tumor_tcr_cell_df$Cell[i]
  msi_tumor_tcr_cell_df$LikelyViralChains[i] <- sum(subset(msi_tumor_tcr_chain_df, barcode == current_cell)$LikelyViral, na.rm = T)
}

msi_tumor_t_seurat$ViralPotential <- "None"
msi_tumor_t_seurat$ViralPotential[subset(msi_tumor_tcr_cell_df, LikelyViralChains > 0)$Cell] <- "Possible"
msi_tumor_t_seurat$ViralPotential[subset(msi_tumor_tcr_cell_df, LikelyViralChains > 1)$Cell] <- "VeryLikely"


#### Tumor Cycling Clonotypes #####

msi_tumor_cycling_clonotypes <- na.omit(unique(subset(msi_tumor_tcr_cell_df, Cluster == 11)$Clonotype))
msi_tumor_clonotype_df$IsCycling <- F
msi_tumor_clonotype_df[msi_tumor_cycling_clonotypes , "IsCycling"] <- T
msi_tumor_tcr_cell_df$IsCyclingClonotype <- F
msi_tumor_tcr_cell_df$IsCyclingClonotype[msi_tumor_tcr_cell_df$Clonotype %in% msi_tumor_cycling_clonotypes] <- T

msi_tumor_t_seurat$IsCycling <- F
msi_tumor_t_seurat$IsCycling[rownames(subset(msi_tumor_tcr_cell_df, IsCyclingClonotype))] <- T


#### Tumor Reactive Signature (Offringa) #####

tr_genes <- read.csv("reference/TR_genes.csv", header = F)$V1
ntr_genes <- read.csv("reference/NTR_genes.csv", header = F)$V1

msi_tumor_t_seurat <- AddModuleScore(msi_tumor_t_seurat, features = list(tr_genes), name = "TRScore")
msi_tumor_t_seurat <- AddModuleScore(msi_tumor_t_seurat, features = list(ntr_genes), name = "NTRScore")

tr_score_cutoff <- quantile(msi_tumor_t_seurat$TRScore1)[4]
ntr_score_cutoff <- quantile(msi_tumor_t_seurat$NTRScore1)[4]

msi_tumor_t_seurat$TRClass <- "Ambiguous"
msi_tumor_t_seurat$TRClass[msi_tumor_t_seurat$TRScore1 >= tr_score_cutoff & msi_tumor_t_seurat$NTRScore1 < median(msi_tumor_t_seurat$NTRScore1)] <- "LikelyTR"
msi_tumor_t_seurat$TRClass[msi_tumor_t_seurat$NTRScore1 > ntr_score_cutoff & msi_tumor_t_seurat$TRScore1 < median(msi_tumor_t_seurat$TRScore1)] <- "LikelyNTR"

msi_tumor_tcr_cell_df$TRClass <- "Ambiguous"
common_tr_cells <- intersect(Cells(msi_tumor_t_seurat)[msi_tumor_t_seurat$TRClass == "LikelyTR"], msi_tumor_tcr_cell_df$Cell)
msi_tumor_tcr_cell_df[common_tr_cells, "TRClass"] <- "LikelyTR"
common_ntr_cells <- intersect(Cells(msi_tumor_t_seurat)[msi_tumor_t_seurat$TRClass == "LikelyNTR"], msi_tumor_tcr_cell_df$Cell)
msi_tumor_tcr_cell_df[common_ntr_cells, "TRClass"] <- "LikelyNTR"


#### UCOGC Tumor GEX Seurat ####

msi_gct_tumor_t_umap_embeddings_df <- read.csv("processed_data/msi_gct_tumor_t_umap_embeddings.csv", row.names = 1)
msi_gct_tumor_t_cluster_mapping_df <- read.csv("processed_data/msi_gct_tumor_t_cluster_mapping.csv", row.names = 1)

msi_gct_tumor_seurat <- individual_tumor_seurat_list[["H8"]]
msi_gct_tumor_seurat@project.name <- "UCTumor"

msi_gct_tumor_seurat$PercentMT <- PercentageFeatureSet(msi_gct_tumor_seurat, "^MT")
msi_gct_tumor_seurat <- subset(msi_gct_tumor_seurat, PercentMT < 20 & nFeature_RNA >= 200)
msi_gct_tumor_seurat <- NormalizeData(msi_gct_tumor_seurat)
msi_gct_tumor_seurat <- FindVariableFeatures(msi_gct_tumor_seurat)
msi_gct_tumor_seurat <- ScaleData(msi_gct_tumor_seurat)
msi_gct_tumor_seurat <- RunPCA(msi_gct_tumor_seurat)
msi_gct_tumor_seurat <- RunUMAP(msi_gct_tumor_seurat, dims = 1:35, seed.use = 11)

msi_gct_tumor_seurat <- FindNeighbors(msi_gct_tumor_seurat, reduction = "pca", dims = 1:35, k.param = 10)
msi_gct_tumor_seurat <- FindClusters(msi_gct_tumor_seurat, resolution = 0.5, algorithm = 2)

msi_gct_tumor_seurat <- JoinLayers(msi_gct_tumor_seurat, "RNA")

# Original selection of cells:
# gct_tumor_tcells <- Cells(msi_gct_tumor_seurat)[Idents(msi_gct_tumor_seurat) %in% c(0:3, 5, 6, 8)]
gct_tumor_tcells <-  rownames(msi_gct_tumor_t_umap_embeddings_df)

# Remove TCR variable genes to prevent clustering by clones
gct_tumor_nontcr_genes <-  rownames(msi_gct_tumor_seurat)[!grepl("^TR[AB]V", rownames(msi_gct_tumor_seurat))]
msi_gct_tumor_t_seurat <- msi_gct_tumor_seurat[gct_tumor_nontcr_genes, gct_tumor_tcells]

msi_gct_tumor_t_seurat <- FindVariableFeatures(msi_gct_tumor_t_seurat)
msi_gct_tumor_t_seurat <- ScaleData(msi_gct_tumor_t_seurat)
msi_gct_tumor_t_seurat <- RunPCA(msi_gct_tumor_t_seurat)

# To avoid the unpredictability of heuristic embedding/clustering, 
# import UMAP coordinates and cluster assignments from published analysis
if (RERUN_CLUSTERING) {
  msi_gct_tumor_t_seurat <- RunUMAP(msi_gct_tumor_t_seurat, dims = 1:50, seed.use = 11)
  msi_gct_tumor_t_seurat <- FindNeighbors(msi_gct_tumor_t_seurat, reduction = "pca", dims = 1:50, k.param = 10)
  msi_gct_tumor_t_seurat <- FindClusters(msi_gct_tumor_t_seurat, resolution = 0.5, algorithm = 3)
} else {
  msi_gct_tumor_t_seurat <- apply_known_embedding(msi_gct_tumor_t_seurat, 
                                                  msi_gct_tumor_t_umap_embeddings_df, 
                                                  msi_gct_tumor_t_cluster_mapping_df)
}

msi_gct_tumor_t_cluster_marker_df <- FindAllMarkers(msi_gct_tumor_t_seurat, only.pos = T)


#### UCOGC Tumor TCR ####

gct_posterior_tumor_tcr_chain_df <- read_tumor_tcr_chain_data("gct_posterior", pt = "H8", sample = "H8-TX", strict = F)
gct_anterior_tumor_tcr_chain_df <- read_tumor_tcr_chain_data("gct_anterior", pt = "H8", sample = "H8-TR", strict = F)
msi_gct_tumor_tcr_chain_df <- rbind(gct_posterior_tumor_tcr_chain_df, gct_anterior_tumor_tcr_chain_df)
msi_gct_tumor_tcr_chain_df <- subset(msi_gct_tumor_tcr_chain_df, barcode %in% Cells(msi_gct_tumor_seurat) & reads > 10e3)
msi_gct_tumor_tcr_cell_df <- aggregate_tcr_chains_by_cell(msi_gct_tumor_tcr_chain_df)
msi_gct_tumor_tcr_cell_df <- annotate_cell_tcr_chains(msi_gct_tumor_tcr_cell_df)
rownames(msi_gct_tumor_tcr_cell_df) <- msi_gct_tumor_tcr_cell_df$Cell

gct_tumor_chain_clonotype_df <- assign_clonotypes(msi_gct_tumor_tcr_cell_df)

msi_gct_tumor_tcr_cell_df$Clonotype <- gct_tumor_chain_clonotype_df[msi_gct_tumor_tcr_cell_df$ChainSet, "FinalClonotype"]
msi_gct_tumor_tcr_cell_df$Patient <- msi_gct_tumor_t_seurat$Patient[msi_gct_tumor_tcr_cell_df$Cell]
msi_gct_tumor_tcr_cell_df$Cluster <- Idents(msi_gct_tumor_t_seurat)[msi_gct_tumor_tcr_cell_df$Cell]
msi_gct_tumor_tcr_cell_df$Sample <- msi_gct_tumor_t_seurat$Sample[msi_gct_tumor_tcr_cell_df$Cell]

gct_tumor_clonotype_df <- aggregate(Cell ~ Clonotype, msi_gct_tumor_tcr_cell_df, FUN = length)
rownames(gct_tumor_clonotype_df) <- gct_tumor_clonotype_df$Clonotype
colnames(gct_tumor_clonotype_df)[2] <- "CloneFreq"

msi_gct_tumor_tcr_cell_df$CloneFrequency <- gct_tumor_clonotype_df[msi_gct_tumor_tcr_cell_df$Clonotype, "CloneFreq"]
summary(msi_gct_tumor_tcr_cell_df$CloneFrequency)

msi_gct_tumor_cycling_clonotypes <- na.omit(unique(subset(msi_gct_tumor_tcr_cell_df, Cluster == 3)$Clonotype))
gct_tumor_clonotype_df$IsCycling <- F
gct_tumor_clonotype_df[msi_gct_tumor_cycling_clonotypes , "IsCycling"] <- T
msi_gct_tumor_tcr_cell_df$IsCyclingClonotype <- F
msi_gct_tumor_tcr_cell_df$IsCyclingClonotype[msi_gct_tumor_tcr_cell_df$Clonotype %in% msi_gct_tumor_cycling_clonotypes] <- T


#### *** Blood *** ####

blood_meta_df <- read.csv("blood_metadata.csv", colClasses = "character")
rownames(blood_meta_df) <- paste0(blood_meta_df$Sample, "_", blood_meta_df$Timepoint)

#### Blood GEX Seurat #####

.initialize_blood_seurat_object <- function(project, gex_counts, hto_counts = NULL) {
  new_seurat <- CreateSeuratObject(counts = gex_counts, project = project, min.cells = 3)
  if (!is.null(hto_counts)) {
    mutual_barcodes <- intersect(colnames(hto_counts), Cells(new_seurat))
    print(paste0(project, ": triming down to ", length(mutual_barcodes), " mutual barcodes, of ", ncol(new_seurat), " total barcodes."))
    new_seurat <- new_seurat[, mutual_barcodes]
    new_seurat$HTO <- CreateAssayObject(counts = hto_counts[, mutual_barcodes])
  }
  new_seurat$Sample <- NA
  new_seurat$Timepoint <- NA
  new_seurat$PanID <- NA
  new_seurat$Patient <- NA
  new_seurat$Treatment <- NA
  new_seurat$HxRT <- NA
  new_seurat$TMBClass <- NA
  new_seurat$MSClass <- NA
  return(new_seurat)
}

individual_blood_seurat_list <- list()

unique_blood_libs <- unique(blood_meta_df$Lib)

for (cur_blood_lib in unique_blood_libs) {
  print(paste0("Processing ", cur_blood_lib, "..."))
  counts_dir <- paste0("raw_data/", tolower(cur_blood_lib), "/sample_filtered_feature_bc_matrix")
  if (!dir.exists(counts_dir)) {
    counts_dir <- paste0("raw_data/", tolower(cur_blood_lib), "/filtered_feature_bc_matrix")
    if (!dir.exists(counts_dir)) {
      print("ERROR: Cannot find read counts!")
      next()
    }
  }
  
  cur_raw_counts <- Read10X(counts_dir)
  print(paste0(cur_blood_lib, ": loaded raw reads from ", ncol(cur_raw_counts), " barcodes."))
  
  meta_sub_df <- subset(blood_meta_df, Lib == cur_blood_lib)
  hash_scheme <- unique(meta_sub_df$HashScheme)
  if (length(hash_scheme) != 1) {
    print(paste0("ERROR! Cannot process more than one type of hashing scheme for one library: ", meta_sub_df))
    next()
  }
  
  if (hash_scheme == "None") {
    cur_raw_seurat <- .initialize_blood_seurat_object(cur_blood_lib, cur_raw_counts)
  } else if (hash_scheme == "Modern") {
    cur_raw_seurat <- .initialize_blood_seurat_object(cur_blood_lib, cur_raw_counts[["Gene Expression"]], cur_raw_counts[["Antibody Capture"]])
  } else if (hash_scheme == "Legacy") {
    cur_hto_counts_raw <- Read10X(paste0("raw_data/", tolower(cur_blood_lib),"_hto_count_output/umi_count/"), gene.column = 1) 
    colnames(cur_hto_counts_raw) <- paste0(colnames(cur_hto_counts_raw), "-1")
    cur_hto_counts_raw <- cur_hto_counts_raw[1:(nrow(cur_hto_counts_raw) - 1), ] # last row is "unmapped" reads
    rownames(cur_hto_counts_raw) <- paste0("hash", 1:nrow(cur_hto_counts_raw))
    cur_raw_seurat <- .initialize_blood_seurat_object(cur_blood_lib, cur_raw_counts, cur_hto_counts_raw)
  } else {
    print(paste0("ERROR! Unrecognized hash scheme: ", hash_scheme))
    next()
  }
  
  needs_demux <- (hash_scheme != "None")
  if (needs_demux) {
    cur_raw_seurat <- NormalizeData(cur_raw_seurat, assay = "HTO", normalization.method = "CLR")
    cur_raw_seurat <- HTODemux(cur_raw_seurat, assay = "HTO", positive.quantile = 0.99)
    print(table(cur_raw_seurat$HTO_classification.global))
    print(table(cur_raw_seurat$HTO_classification))
    
    wanted_hashes <- unique(meta_sub_df$HashID)
    if (length(wanted_hashes) != nrow(meta_sub_df)) {
      print(paste0(cur_blood_lib, ": WARNING! There appears to be a duplicate hash ID assigned!"))
    }
    
    cur_raw_seurat <- subset(cur_raw_seurat, HTO_classification.global == "Singlet" & HTO_maxID %in% wanted_hashes)
  } else {    
    cur_raw_seurat$HTO_maxID <- meta_sub_df$HashID[1] # should be simply "None"
  }
  
  for (i in 1:nrow(meta_sub_df)) {
    print("Annotating...")
    hash_id <- meta_sub_df$HashID[i]
    cur_raw_seurat$Patient[cur_raw_seurat$HTO_maxID == hash_id] <- meta_sub_df$Patient[i]
    cur_raw_seurat$Timepoint[cur_raw_seurat$HTO_maxID == hash_id] <- meta_sub_df$Timepoint[i]
    cur_raw_seurat$Sample[cur_raw_seurat$HTO_maxID == hash_id] <- meta_sub_df$Sample[i]
    cur_raw_seurat$Treatment[cur_raw_seurat$HTO_maxID == hash_id] <- meta_sub_df$Treatment[i]
    cur_raw_seurat$HxRT[cur_raw_seurat$HTO_maxID == hash_id] <- meta_sub_df$HxRT[i]
    cur_raw_seurat$PanID[cur_raw_seurat$HTO_maxID == hash_id] <- meta_sub_df$PanID[i]
    cur_raw_seurat$TMBClass[cur_raw_seurat$HTO_maxID == hash_id] <- meta_sub_df$TMBclass[i]
    cur_raw_seurat$MSClass[cur_raw_seurat$HTO_maxID == hash_id] <- meta_sub_df$MSClass[i]
  }
  
  print("Summary stats...")
  print(table(cur_raw_seurat$Sample))
  
  cell_prefix <- paste0(cur_raw_seurat$Sample, "_", cur_raw_seurat$Timepoint)
  cur_raw_seurat <- RenameCells(cur_raw_seurat, add.cell.id = cell_prefix)
  
  cur_pts <- unique(meta_sub_df$Patient)
  for (cur_pt in cur_pts) {
    if (is.null(individual_blood_seurat_list[[cur_pt]])) {
      individual_blood_seurat_list[[cur_pt]] <- subset(cur_raw_seurat, Patient == cur_pt)
    } else {
      individual_blood_seurat_list[[cur_pt]] <- merge(individual_blood_seurat_list[[cur_pt]], subset(cur_raw_seurat, Patient == cur_pt))
    }
  }
}


trimmed_individual_blood_seurat_list <- lapply(individual_blood_seurat_list, function(s) {
  print(paste0("Before filtering: ", ncol(s), " cells."))
  s$PercentMT <- PercentageFeatureSet(s, "^MT")
  high_rna_cutoff <- mean(s$nCount_RNA) + 3 * sd(s$nCount_RNA)
  s <- subset(s, PercentMT < 20 & nCount_RNA <= high_rna_cutoff & nFeature_RNA >= 500)
  s <- JoinLayers(s, assay = "RNA", layers = "counts")
  print(paste0("After filtering: ", ncol(s), " cells."))
  print("---")
  return(s)
})

msi_blood_seurat <- merge(trimmed_individual_blood_seurat_list[[1]], 
                          trimmed_individual_blood_seurat_list[2:length(trimmed_individual_blood_seurat_list)])
msi_blood_seurat@project.name <- "MSIBlood"

msi_blood_seurat$Group <- gsub("[0-9]+-", "", msi_blood_seurat$Sample)
msi_blood_seurat$TMBTxClass <- "Unknown"
msi_blood_seurat$TMBTxClass[msi_blood_seurat$Group == "LUT"] <- "LowUntx"
msi_blood_seurat$TMBTxClass[msi_blood_seurat$Group == "LT"] <- "LowTx"
msi_blood_seurat$TMBTxClass[msi_blood_seurat$Group == "HUT"] <- "HiUntx"
msi_blood_seurat$TMBTxClass[msi_blood_seurat$Group %in% c("HT", "HTR", "HTX", "HT1", "HT2")] <- "HiTx"

msi_blood_seurat <- NormalizeData(msi_blood_seurat)
msi_blood_seurat <- FindVariableFeatures(msi_blood_seurat)
msi_blood_seurat <- ScaleData(msi_blood_seurat)
msi_blood_seurat <- RunPCA(msi_blood_seurat)

msi_blood_seurat$RNA <- JoinLayers(msi_blood_seurat$RNA)

# To avoid the unpredictability of heuristic embedding/clustering, 
# import UMAP coordinates and cluster assignments from published analysis
if (RERUN_CLUSTERING) {
  msi_blood_seurat <- RunUMAP(msi_blood_seurat, dims = 1:30)
  msi_blood_seurat <- FindNeighbors(msi_blood_seurat, dims = 1:30)
  msi_blood_seurat <- FindClusters(msi_blood_seurat, resolution = 0.4, algorithm = 2)
} else {
  msi_blood_umap_embeddings_df <- read.csv("processed_data/msi_blood_umap_embeddings.csv", row.names = 1)
  msi_blood_cluster_mapping_df <- read.csv("processed_data/msi_blood_cluster_mapping.csv", row.names = 1)
  msi_blood_seurat <- apply_known_embedding(msi_blood_seurat, 
                                            msi_blood_umap_embeddings_df,
                                            msi_blood_cluster_mapping_df)
}

# Original selection of T cells
# msi_blood_tcell_clusters <- setdiff(Idents(msi_blood_seurat), c(6, 8, 16, 17, 24))
# msi_blood_tcells <- Cells(msi_blood_seurat)[Idents(msi_blood_seurat) %in% msi_blood_tcell_clusters]

msi_blood_t_umap_embeddings_df <- read.csv("processed_data/msi_blood_t_umap_embeddings.csv", row.names = 1)
msi_blood_t_cluster_mapping_df <- read.csv("processed_data/msi_blood_t_cluster_mapping.csv", row.names = 1)
msi_blood_tcells <- rownames(msi_blood_t_umap_embeddings_df)

msi_blood_t_seurat <- msi_blood_seurat[, msi_blood_tcells]
msi_blood_t_seurat@project.name <- "MSIbloodT"

# Remove TCR variable genes to prevent clustering by clones
msi_blood_t_seurat <- msi_blood_t_seurat[!grepl("^TR[AB]V", rownames(msi_blood_t_seurat)), ]

# To avoid the unpredictability of heuristic embedding/clustering, 
# import UMAP coordinates and cluster assignments from published analysis
if (RERUN_CLUSTERING) {
  msi_blood_t_seurat <- RunHarmony(msi_blood_t_seurat, group.by.vars = c("Patient"), dims.use = 1:30, theta = 2, lambda = 1, sigma = 0.1)
  msi_blood_t_seurat <- RunUMAP(msi_blood_t_seurat, reduction = "harmony", dims = 1:30, seed.use = 11)
  msi_blood_t_seurat <- FindNeighbors(msi_blood_t_seurat, reduction = "harmony", dims = 1:30, k.param = 20)
  msi_blood_t_seurat <- FindClusters(msi_blood_t_seurat, resolution = 0.4, algorithm = 2, random.seed = 11)
} else {
  msi_blood_t_seurat <- apply_known_embedding(msi_blood_t_seurat, 
                                              msi_blood_t_umap_embeddings_df,
                                              msi_blood_t_cluster_mapping_df)
}

msi_blood_t_cluster_marker_df <- FindAllMarkers(msi_blood_t_seurat, only.pos = T)


#### Blood TCR Data ####

read_blood_tcr_chain_data <- function(library, pt, time, sample, strict = T) {
  pt_seurat <- individual_blood_seurat_list[[pt]]
  valid_barcodes <- Cells(pt_seurat)[pt_seurat$Sample == sample]
  valid_barcodes_trimmed <- unlist(lapply(strsplit(valid_barcodes, "_", fixed = T), `[`, 3))
  
  tcr_chain_df <- read.csv(paste0("raw_data/", library, "/all_contig_annotations.csv"))
  if (strict) {
    tcr_chain_df <- subset(tcr_chain_df, barcode %in% valid_barcodes_trimmed & productive == "true" & high_confidence == "true")
  } else {
    tcr_chain_df <- subset(tcr_chain_df, barcode %in% valid_barcodes_trimmed & productive == "true")
  }
  
  if (nrow(tcr_chain_df) > 0) {
    tcr_chain_df <- tcr_chain_df[,-c(2, 4, 11, 12, 29, 30, 31)]
    tcr_chain_df$barcode <- paste0(sample, "_", time, "_", tcr_chain_df$barcode)
    tcr_chain_df$Patient <- pt
    tcr_chain_df$Timepoint <- time
    tcr_chain_df$Sample <- sample
  }
  
  return(tcr_chain_df)
}

msi_blood_tcr_chain_df <- NULL
for (i in 1:nrow(blood_meta_df)) {
  print(paste0("Reading next TCR library at index ", i, "..."))
  curr_tcr_chain_df <- read_blood_tcr_chain_data(blood_meta_df$Lib[i], 
                                                 pt = blood_meta_df$Patient[i],
                                                 time = blood_meta_df$Timepoint[i], 
                                                 sample = blood_meta_df$Sample[i])
  print(nrow(curr_tcr_chain_df))
  if (is.null(msi_blood_tcr_chain_df)) {
    msi_blood_tcr_chain_df <- curr_tcr_chain_df
  } else {
    msi_blood_tcr_chain_df <- rbind(msi_blood_tcr_chain_df, curr_tcr_chain_df)
  }
}


msi_blood_tcr_cell_df <- aggregate_tcr_chains_by_cell(msi_blood_tcr_chain_df)
msi_blood_tcr_cell_df <- annotate_cell_tcr_chains(msi_blood_tcr_cell_df)
rownames(msi_blood_tcr_cell_df) <- msi_blood_tcr_cell_df$Cell

msi_blood_chain_clonotype_df <- assign_clonotypes(msi_blood_tcr_cell_df)

msi_blood_tcr_cell_df$Clonotype <- msi_blood_chain_clonotype_df[msi_blood_tcr_cell_df$ChainSet, "FinalClonotype"]
msi_blood_tcr_cell_df$Patient <- sapply(strsplit(rownames(msi_blood_tcr_cell_df), "-"), `[`, 1)
msi_blood_tcr_cell_df$Cluster <- Idents(msi_blood_t_seurat)[msi_blood_tcr_cell_df$Cell]
msi_blood_tcr_cell_df$Timepoint <- msi_blood_t_seurat$Timepoint[msi_blood_tcr_cell_df$Cell]
msi_blood_tcr_cell_df$Sample <- msi_blood_t_seurat$Sample[msi_blood_tcr_cell_df$Cell]
msi_blood_tcr_cell_df$Group <- msi_blood_t_seurat$Group[msi_blood_tcr_cell_df$Cell]

msi_blood_clonotype_df <- aggregate(Cell ~ Clonotype, msi_blood_tcr_cell_df, FUN = length)
rownames(msi_blood_clonotype_df) <- msi_blood_clonotype_df$Clonotype
colnames(msi_blood_clonotype_df)[2] <- "CloneFreq"

msi_blood_tcr_cell_df$CloneFrequency <- msi_blood_clonotype_df[msi_blood_tcr_cell_df$Clonotype, "CloneFreq"]
summary(msi_blood_tcr_cell_df$CloneFrequency)


#### *** Blood-Tumor Crossmatching Annotations *** ####

msi_tumor_tcr_chain_df$FoundInBlood <- F
for (i in 1:nrow(msi_tumor_tcr_chain_df)) {
  wanted_type <- msi_tumor_tcr_chain_df$chain[i]
  wanted_cdr3 <- msi_tumor_tcr_chain_df$cdr3[i]
  matches <- length(which(msi_blood_tcr_chain_df$chain == wanted_type & msi_blood_tcr_chain_df$cdr3 == wanted_cdr3))
  msi_tumor_tcr_chain_df$FoundInBlood[i] <- (matches > 0)
}

msi_tumor_tcr_cell_df$ChainsFoundInBlood <- 0
for (i in 1:nrow(msi_tumor_tcr_cell_df)) {
  current_cell <- msi_tumor_tcr_cell_df$Cell[i]
  msi_tumor_tcr_cell_df$ChainsFoundInBlood[i] <- sum(subset(msi_tumor_tcr_chain_df, barcode == current_cell)$FoundInBlood, na.rm = T)
}

msi_blood_tcr_chain_df$FoundInTumor <- F
for (i in 1:nrow(msi_blood_tcr_chain_df)) {
  wanted_type <- msi_blood_tcr_chain_df$chain[i]
  wanted_cdr3 <- msi_blood_tcr_chain_df$cdr3[i]
  match_indices <- which(msi_tumor_tcr_chain_df$chain == wanted_type & msi_tumor_tcr_chain_df$cdr3 == wanted_cdr3)
  if (length(match_indices) > 0) {
    msi_blood_tcr_chain_df$FoundInTumor[i] <- T
  }
}

msi_blood_tcr_cell_df$ChainsFoundInTumor <- 0
for (i in 1:nrow(msi_blood_tcr_cell_df)) {
  current_cell <- msi_blood_tcr_cell_df$Cell[i]
  chain_subdf <- subset(msi_blood_tcr_chain_df, barcode == current_cell)
  if (nrow(chain_subdf) > 0) {
    msi_blood_tcr_cell_df$ChainsFoundInTumor[i] <- sum(chain_subdf$FoundInTumor, na.rm = T)
  }
}

# Just to have a smaller search haystack
msi_blood_tcr_xmatch_cell_df  <- subset(msi_blood_tcr_cell_df, ChainsFoundInTumor > 0)
blood_xclonotype_chain_list <- list()
for (j in 1:nrow(msi_blood_tcr_xmatch_cell_df)) {
  clonotype <- msi_blood_tcr_xmatch_cell_df$Clonotype[j]
  if (!is.na(clonotype)) {
    candidate_chain_set <- sort(na.omit(unique(c(msi_blood_tcr_xmatch_cell_df$Chain1[j], 
                                                 msi_blood_tcr_xmatch_cell_df$Chain2[j], 
                                                 msi_blood_tcr_xmatch_cell_df$Chain3[j], 
                                                 msi_blood_tcr_xmatch_cell_df$Chain4[j]))))
    curr_chain_set <- blood_xclonotype_chain_list[[clonotype]]
    if (is.null(curr_chain_set)) {
      blood_xclonotype_chain_list[[clonotype]] <- candidate_chain_set
    } else {
      if (length(curr_chain_set) < length(candidate_chain_set)) {
        blood_xclonotype_chain_list[[clonotype]] <- candidate_chain_set
      } else {
        # don't touch clonotypes with better defined chain sets
      }
    }
  }
}


msi_xmatch_clonotype_df <- data.frame("TumorClonotype" = na.omit(unique(subset(msi_tumor_tcr_cell_df, ChainsFoundInBlood > 1)$Clonotype)),
                                      "BloodClonotypes" = NA,
                                      "FreqBlood" = 0,
                                      "FreqTumor" = 0,
                                      "TumorCycling" = F,
                                      "TumorReactive" = F,
                                      "DominantTumorCluster" = NA)

for (i in 1:nrow(msi_xmatch_clonotype_df)) {
  curr_clonotype <- msi_xmatch_clonotype_df$TumorClonotype[i]
  curr_clones_df <- subset(msi_tumor_tcr_cell_df, Clonotype == curr_clonotype)
  curr_pts <- unique(na.omit(curr_clones_df$Patient))
  msi_xmatch_clonotype_df$FreqTumor[i] <- msi_tumor_clonotype_df[curr_clonotype, "CloneFreq"]
  
  msi_xmatch_clonotype_df$TumorReactive[i] <- any(curr_clones_df$TRClass == "LikelyTR")
  
  tumor_clusters <- na.omit(curr_clones_df$Cluster)
  if (length(unique(tumor_clusters)) == 1) {
    msi_xmatch_clonotype_df$DominantTumorCluster[i] <- tumor_clusters[1]
  } else if (length(tumor_clusters) > 2) {
    cluster_table <- sort(table(tumor_clusters), decreasing = T)
    if (cluster_table[1] > cluster_table[2]) {
      msi_xmatch_clonotype_df$DominantTumorCluster[i] <- names(cluster_table)[1]
    }
  }
  
  tumor_clonotype_chains <- na.omit(unique(c(curr_clones_df$Chain1, curr_clones_df$Chain2, curr_clones_df$Chain3, curr_clones_df$Chain4)))
  does_match <- sapply(blood_xclonotype_chain_list, function(blood_chains) { length(intersect(blood_chains, tumor_clonotype_chains)) > 1 })
  if (length(which(does_match)) == 0) {
    print("[Skipping strictly unmatched clonotype]")
  } else {
    blood_clonotypes <- names(blood_xclonotype_chain_list)[does_match]
    msi_blood_clonotype_pts <- unique(na.omit(subset(msi_blood_tcr_cell_df, Clonotype %in% blood_clonotypes)$Patient))
    if (length(intersect(msi_blood_clonotype_pts, curr_pts)) == 0) {
      print("Warning: tumor-blood patient identity mismatch!") 
      print(paste0("Blood: ", blood_clonotypes))
      print(paste("Tumor: ", curr_clonotype))
    } else {
      msi_xmatch_clonotype_df$FreqBlood[i] <- sum(msi_blood_clonotype_df[blood_clonotypes, "CloneFreq"])
      msi_xmatch_clonotype_df$BloodClonotypes[i] <- paste0(blood_clonotypes, collapse = ";")
    }
  } 
}

msi_xmatch_clonotype_df <- subset(msi_xmatch_clonotype_df, FreqBlood > 0)

### This includes all tumor clonotypes, not just the cross-matching ones
msi_xmatch_plus_clonotype_df <- data.frame("Clonotype" = msi_tumor_clonotype_df$Clonotype,
                                           "FreqBlood" = 0,
                                           "FreqTumor" = 0,
                                           "DominantTumorCluster" = NA)

rownames(msi_xmatch_plus_clonotype_df) <- msi_xmatch_plus_clonotype_df$Clonotype

for (i in 1:nrow(msi_xmatch_plus_clonotype_df)) {
  curr_clonotype <- msi_xmatch_plus_clonotype_df$Clonotype[i]
  curr_clones_df <- subset(msi_tumor_tcr_cell_df, Clonotype == curr_clonotype)
  curr_pts <- unique(na.omit(curr_clones_df$Patient))
  msi_xmatch_plus_clonotype_df$FreqTumor[i] <- msi_tumor_clonotype_df[curr_clonotype, "CloneFreq"]
  
  tumor_clusters <- na.omit(subset(msi_tumor_tcr_cell_df, Clonotype == curr_clonotype)$Cluster)
  if (length(unique(tumor_clusters)) == 1) {
    msi_xmatch_plus_clonotype_df$DominantTumorCluster[i] <- as.character(tumor_clusters[1])
  } else if (length(unique(tumor_clusters)) > 1) {
    cluster_table <- sort(table(tumor_clusters), decreasing = T)
    if (cluster_table[1] > cluster_table[2]) {
      msi_xmatch_plus_clonotype_df$DominantTumorCluster[i] <- as.character(names(cluster_table)[1])
    }
  }
  
  tumor_clonotype_chains <- na.omit(unique(c(curr_clones_df$Chain1, curr_clones_df$Chain2, curr_clones_df$Chain3, curr_clones_df$Chain4)))
  does_match <- sapply(blood_xclonotype_chain_list, function(blood_chains) { length(intersect(blood_chains, tumor_clonotype_chains)) > 1 })
  if (length(which(does_match)) == 0) {
    #print("[Skipping strictly unmatched clonotype]")
  } else {
    blood_clonotypes <- names(blood_xclonotype_chain_list)[does_match]
    msi_blood_clonotype_pts <- unique(na.omit(subset(msi_blood_tcr_cell_df, Clonotype %in% blood_clonotypes)$Patient))
    if (length(intersect(msi_blood_clonotype_pts, curr_pts)) == 0) {
      #print("Warning: tumor-blood patient identity mismatch!")
    } else {
      msi_xmatch_plus_clonotype_df$FreqBlood[i] <- sum(msi_blood_clonotype_df[blood_clonotypes, "CloneFreq"])
    }
  } 
}

## Annotate blood cells

msi_blood_xmatched_clonotypes <- msi_xmatch_clonotype_df$BloodClonotypes
msi_blood_xmatched_clonotypes <- unlist(lapply(msi_blood_xmatched_clonotypes, strsplit, ";"))
msi_blood_xmatched_clones <- unique(subset(msi_blood_tcr_cell_df, Clonotype %in% msi_blood_xmatched_clonotypes)$Cell)

msi_blood_t_seurat$XMatch <- F
msi_blood_t_seurat$XMatch[Cells(msi_blood_t_seurat) %in% msi_blood_xmatched_clones] <- T

blood_t_xmatch_tr_clonotypes <- na.omit(subset(msi_xmatch_clonotype_df, TumorReactive)$BloodClonotypes)
blood_t_xmatch_tr_clonotypes <- unlist(lapply(blood_t_xmatch_tr_clonotypes, strsplit, ";"))
blood_t_xmatch_tr_clones <- unique(subset(msi_blood_tcr_cell_df, Clonotype %in% blood_t_xmatch_tr_clonotypes)$Cell)

msi_blood_t_seurat$XMatchTR <- F
msi_blood_t_seurat$XMatchTR[Cells(msi_blood_t_seurat) %in% blood_t_xmatch_tr_clones] <- T

msi_blood_t_seurat$XMatchClass <- "Unmatched"
msi_blood_t_seurat$XMatchClass[msi_blood_t_seurat$XMatchTR] <- "MatchedReactive"
msi_blood_t_seurat$XMatchClass[!msi_blood_t_seurat$XMatchTR & msi_blood_t_seurat$XMatch] <- "MatchedUnreactive"


#### *** Differential Gene Expression Analyses *** ####

filter_deg <- function(deg_df) {
  deg_df <- deg_df[!grepl("^TR[ABDG]V", rownames(deg_df)), ]
  deg_df <- deg_df[!grepl("^TR[BG]J", rownames(deg_df)), ]
  deg_df <- deg_df[!grepl("^IG[LKH]V", rownames(deg_df)), ]
  deg_df <- deg_df[!grepl("^RP[LS]", rownames(deg_df)), ]
  deg_df <- deg_df[!grepl("^MT-", rownames(deg_df)), ]
  deg_df <- deg_df[!grepl("^MTRNR", rownames(deg_df)), ]
  deg_df <- deg_df[!grepl("XIST", rownames(deg_df)), ]
  deg_df <- deg_df[!grepl("^AL[0-9]+", rownames(deg_df)), ]
  deg_df <- deg_df[!grepl("^AD[0-9]+", rownames(deg_df)), ]
  deg_df <- deg_df[!grepl("^AC[0-9]+", rownames(deg_df)), ]
  deg_df <- deg_df[!grepl("^FP[0-9]+", rownames(deg_df)), ]
  deg_df <- deg_df[!grepl("^LINC[0-9]+", rownames(deg_df)), ]
  return(deg_df)
}

# Markers of all aPD1 treated T-act vs untreated
tumor_t_act_tx_all_deg_df <- FindMarkers(msi_tumor_t_seurat, 
                                     subset.ident = 7, 
                                     group.by = "TMBTxClass", 
                                     ident.1 = c("HiTx", "LowTx"), 
                                     ident.2 = c("HiUntx", "LowUntx"),
                                     min.pct = 0.075,
                                     logfc.threshold = 0.25,
                                     test.use = "MAST")
tumor_t_act_tx_all_deg_df <- filter_deg(tumor_t_act_tx_all_deg_df)

# Markers of aPD1-treated T-act that distinguish TMB-H from TMB-L
tumor_t_act_tx_hi_v_low_deg_df <- FindMarkers(msi_tumor_t_seurat, 
                                              subset.ident = 7, 
                                              group.by = "TMBTxClass", 
                                              ident.1 = c("HiTx"), 
                                              ident.2 = c("LowTx"),
                                              min.pct = 0.075,
                                              logfc.threshold = 0.25,
                                              test.use = "MAST")
tumor_t_act_tx_hi_v_low_deg_df <- filter_deg(tumor_t_act_tx_hi_v_low_deg_df)

# Markers of TMB-L T-res treated vs untreated
tumor_t_res_tx_deg_df <- FindMarkers(msi_tumor_t_seurat, 
                                     subset.ident = 1, 
                                     group.by = "TMBTxClass", 
                                     ident.1 = c("LowTx"), 
                                     ident.2 = c("LowUntx"),
                                     min.pct = 0.075,
                                     logfc.threshold = 0.25,
                                     test.use = "MAST")
tumor_t_res_tx_deg_df <- filter_deg(tumor_t_res_tx_deg_df)

msi_blood_xmatch_deg_df <- FindMarkers(msi_blood_t_seurat$RNA, 
                                       cells.1 = Cells(msi_blood_t_seurat)[msi_blood_t_seurat$XMatch],
                                       cells.2 = Cells(msi_blood_t_seurat)[!msi_blood_t_seurat$XMatch])
msi_blood_xmatch_deg_df <- filter_deg(msi_blood_xmatch_deg_df)

msi_blood_xmatch_tr_vs_ntr_deg_df <- FindMarkers(msi_blood_t_seurat$RNA, 
                                                 cells.1 = Cells(msi_blood_t_seurat)[msi_blood_t_seurat$XMatchClass == "MatchedReactive"],
                                                 cells.2 = Cells(msi_blood_t_seurat)[msi_blood_t_seurat$XMatchClass == "MatchedUnreactive"])
msi_blood_xmatch_tr_vs_ntr_deg_df <- filter_deg(msi_blood_xmatch_tr_vs_ntr_deg_df)

msi_blood_xmatch_vs_eff_deg_df <- FindMarkers(msi_blood_t_seurat$RNA, 
                                              cells.1 = Cells(msi_blood_t_seurat)[msi_blood_t_seurat$XMatch],
                                              cells.2 = Cells(msi_blood_t_seurat)[!msi_blood_t_seurat$XMatch & msi_blood_t_seurat$RNA$data["CCL5",] > 0 & msi_blood_t_seurat$RNA$data["CD8A",] > 0])
msi_blood_xmatch_vs_eff_deg_df <- filter_deg(msi_blood_xmatch_vs_eff_deg_df)

msi_blood_xmatch_roc_df <- FindMarkers(msi_blood_t_seurat$RNA, 
                                       cells.1 = Cells(msi_blood_t_seurat)[msi_blood_t_seurat$XMatch],
                                       cells.2 = Cells(msi_blood_t_seurat)[!msi_blood_t_seurat$XMatch],
                                       test.use = "roc",
                                       min.pct = 0.5,
                                       logfc.threshold = 0.5,
                                       min.diff.pct = 0.25)

## GZMH cells
if (RERUN_CLUSTERING) {
  gzmh_high_cutoff <- mean(msi_blood_t_seurat$RNA$data["GZMH",])
  msi_blood_gzmh_cells <- Cells(msi_blood_t_seurat)[msi_blood_t_seurat$RNA$data["GZMH",] > gzmh_high_cutoff]
  # H0 contributes 6,096 GZMH-high cell vs 2630 for next highest, so we downsample to avoid skewing results toward one sample
  msi_blood_h0_gzmh_cells <- intersect(msi_blood_gzmh_cells, Cells(msi_blood_t_seurat)[msi_blood_t_seurat$Patient == "H0"])
  msi_blood_gzmh_cells <- setdiff(msi_blood_gzmh_cells, msi_blood_h0_gzmh_cells)
  msi_blood_h0_gzmh_cells_ds <- sample(msi_blood_h0_gzmh_cells, 2500)
  msi_blood_gzmh_cells <- union(msi_blood_h0_gzmh_cells_ds, msi_blood_gzmh_cells)
} else {
  msi_blood_gzmh_cells <- read.csv("processed_data/msi_blood_gzmh_cells.csv")$x
}


blood_hi_gzmh_on_vs_off_deg <- FindMarkers(msi_blood_t_seurat[, msi_blood_gzmh_cells], 
                                           group.by = "TMBTxClass",
                                           ident.1 = "HiTx",
                                           ident.2 = "HiUntx")
blood_hi_gzmh_on_vs_off_deg <- filter_deg(blood_hi_gzmh_on_vs_off_deg)

blood_low_gzmh_on_vs_off_deg <- FindMarkers(msi_blood_t_seurat[, msi_blood_gzmh_cells], 
                                            group.by = "TMBTxClass",
                                            ident.1 = "LowTx",
                                            ident.2 = "LowUntx")
blood_low_gzmh_on_vs_off_deg <- filter_deg(blood_low_gzmh_on_vs_off_deg)


blood_hi_mss_gzmh_on_vs_off_deg <- FindMarkers(msi_blood_t_seurat[, msi_blood_gzmh_cells], 
                                               group.by = "Sample",
                                               ident.1 = c("H2-TR", "H2-TX"),
                                               ident.2 = c("H2-UT", "H0-UT"))
blood_hi_mss_gzmh_on_vs_off_deg <- filter_deg(blood_hi_mss_gzmh_on_vs_off_deg)

blood_hi_msi_gzmh_on_vs_off_deg <- FindMarkers(msi_blood_t_seurat[, msi_blood_gzmh_cells], 
                                               group.by = "Sample",
                                               ident.1 = c("H1-T", "H5-T1", "H5-T2", "H6-T1", "H6-T2"),
                                               ident.2 = c("H1-UT", "H3-UT", "H4-UT"))
blood_hi_msi_gzmh_on_vs_off_deg <- filter_deg(blood_hi_msi_gzmh_on_vs_off_deg)

common_sig_genes <- union(rownames(subset(blood_hi_mss_gzmh_on_vs_off_deg, p_val_adj < 0.05)), 
                          rownames(subset(blood_hi_msi_gzmh_on_vs_off_deg, p_val_adj < 0.05)))

blood_hi_mss_gzmh_on_vs_off_deg <- FindMarkers(msi_blood_t_seurat[, msi_blood_gzmh_cells], 
                                               features = common_sig_genes,
                                               logfc.threshold = 0, 
                                               min.pct = 0,
                                               group.by = "Sample",
                                               ident.1 = c("H2-TR", "H2-TX"),
                                               ident.2 = c("H2-UT", "H0-UT"))

blood_hi_msi_gzmh_on_vs_off_deg <- FindMarkers(msi_blood_t_seurat[, msi_blood_gzmh_cells], 
                                               features = common_sig_genes,
                                               logfc.threshold = 0, 
                                               min.pct = 0,
                                               group.by = "Sample",
                                               ident.1 = c("H1-T", "H5-T1", "H5-T2", "H6-T1", "H6-T2"),
                                               ident.2 = c("H1-UT", "H3-UT", "H4-UT"))

blood_gmzh_on_vs_off_combined_deg_df <- cbind("MSIH" = blood_hi_msi_gzmh_on_vs_off_deg[common_sig_genes,], 
                                              "MSS" = blood_hi_mss_gzmh_on_vs_off_deg[common_sig_genes,])
blood_gmzh_on_vs_off_combined_deg_df$Gene <- rownames(blood_gmzh_on_vs_off_combined_deg_df)


#### Gene Set Enrichment Analyses ####

enrichments_for_degs <- function(deg_df, pathways) {
  deg_ranks <- deg_df$avg_log2FC
  names(deg_ranks) <- rownames(deg_df)
  gsea_hallmark_results <- fgsea(pathways, deg_ranks, eps = 0, nPermSimple = 10000)
  gsea_hallmark_res_df <- data.frame(gsea_hallmark_results[, c(1, 3, 6)])
  gsea_hallmark_res_df$Sig <- gsea_hallmark_res_df$padj < 0.05
  return(gsea_hallmark_res_df)
}

t_act_hgsea_df <- enrichments_for_degs(tumor_t_act_tx_hi_v_low_deg_df, hallmark_pathways)

t_res_hgsea_df <- enrichments_for_degs(tumor_t_res_tx_deg_df, hallmark_pathways)


#### **** Export Seurat and TCR Files **** ####

saveRDS(individual_tumor_seurat_list, file = "processed_data/individual_tumor_seurat_list.Rds")
saveRDS(trimmed_individual_tumor_seurat_list, file = "processed_data/trimmed_individual_tumor_seurat_list.Rds")
saveRDS(msi_tumor_seurat, file = "processed_data/msi_tumor_seurat.Rds")
saveRDS(msi_tumor_t_seurat, file = "processed_data/msi_tumor_t_seurat.Rds")
saveRDS(msi_tumor_nont_seurat, file = "processed_data/msi_tumor_nont_seurat.Rds")
saveRDS(msi_gct_tumor_seurat, file = "processed_data/msi_gct_tumor_seurat.Rds")
saveRDS(msi_gct_tumor_t_seurat, file = "processed_data/msi_gct_tumor_t_seurat.Rds")
saveRDS(individual_blood_seurat_list, file = "processed_data/individual_blood_seurat_list.Rds")
saveRDS(trimmed_individual_blood_seurat_list, file = "processed_data/trimmed_individual_blood_seurat_list.Rds")
saveRDS(msi_blood_seurat, file = "processed_data/msi_blood_seurat.Rds")
saveRDS(msi_blood_t_seurat, file = "processed_data/msi_blood_t_seurat.Rds")

write.csv(msi_tumor_nont_cluster_markers_df, file = "processed_data/msi_tumor_nont_cluster_markers_df.csv")
write.csv(msi_tumor_t_cluster_marker_df, file = "processed_data/msi_tumor_t_cluster_marker_df.csv")
write.csv(msi_gct_tumor_t_cluster_marker_df, "processed_data/msi_gct_tumor_t_cluster_marker_df.csv")
write.csv(msi_blood_t_cluster_marker_df, "processed_data/msi_blood_t_cluster_marker_df.csv")

write.csv(msi_tumor_seurat[["umap"]]@cell.embeddings, "processed_data/msi_tumor_umap_embeddings.csv")
write.csv(data.frame("Cell" = Cells(msi_tumor_seurat), "Cluster" = Idents(msi_tumor_seurat)),
          "processed_data/msi_tumor_cluster_mapping.csv")

write.csv(msi_tumor_t_seurat[["umap"]]@cell.embeddings, "processed_data/msi_tumor_t_umap_embeddings.csv")
write.csv(data.frame("Cell" = Cells(msi_tumor_t_seurat), "Cluster" = Idents(msi_tumor_t_seurat)),
          "processed_data/msi_tumor_t_cluster_mapping.csv")

write.csv(msi_tumor_nont_seurat[["umap"]]@cell.embeddings, "processed_data/msi_tumor_nont_umap_embeddings.csv")
write.csv(data.frame("Cell" = Cells(msi_tumor_nont_seurat), "Cluster" = Idents(msi_tumor_nont_seurat)),
          "processed_data/msi_tumor_nont_cluster_mapping.csv")

write.csv(msi_gct_tumor_t_seurat[["umap"]]@cell.embeddings, "processed_data/msi_gct_tumor_t_umap_embeddings.csv")
write.csv(data.frame("Cell" = Cells(msi_gct_tumor_t_seurat), "Cluster" = Idents(msi_gct_tumor_t_seurat)),
          "processed_data/msi_gct_tumor_t_cluster_mapping.csv")

write.csv(msi_blood_seurat[["umap"]]@cell.embeddings, "processed_data/msi_blood_umap_embeddings.csv")
write.csv(data.frame("Cell" = Cells(msi_blood_seurat), "Cluster" = Idents(msi_blood_seurat)),
          "processed_data/msi_blood_cluster_mapping.csv")

write.csv(msi_blood_t_seurat[["umap"]]@cell.embeddings, "processed_data/msi_blood_t_umap_embeddings.csv")
write.csv(data.frame("Cell" = Cells(msi_blood_t_seurat), "Cluster" = Idents(msi_blood_t_seurat)),
          "processed_data/msi_blood_t_cluster_mapping.csv")

write.csv(msi_gct_tumor_tcr_cell_df, file = "processed_data/msi_gct_tumor_tcr_cell_df.csv")
write.csv(msi_gct_tumor_tcr_chain_df, file = "processed_data/msi_gct_tumor_tcr_chain_df.csv")
write.csv(msi_tumor_tcr_cell_df, file = "processed_data/msi_tumor_tcr_cell_df.csv")
write.csv(msi_tumor_tcr_chain_df, file = "processed_data/msi_tumor_tcr_chain_df.csv")
write.csv(msi_blood_tcr_cell_df, file = "processed_data/msi_blood_tcr_cell_df.csv")
write.csv(msi_blood_tcr_chain_df, file = "processed_data/msi_blood_tcr_chain_df.csv")
write.csv(msi_xmatch_plus_clonotype_df, file = "processed_data/msi_xmatch_plus_clonotype_df.csv")
write.csv(msi_xmatch_clonotype_df, file = "processed_data/msi_xmatch_clonotype_df.csv")

write.csv(blood_gmzh_on_vs_off_combined_deg_df, file = "processed_data/blood_gmzh_on_vs_off_combined_deg_df.csv")
write.csv(blood_hi_gzmh_on_vs_off_deg, file = "processed_data/blood_hi_gzmh_on_vs_off_deg.csv")
write.csv(blood_low_gzmh_on_vs_off_deg, file = "processed_data/blood_low_gzmh_on_vs_off_deg.csv")
write.csv(tumor_t_act_tx_all_deg_df, file = "processed_data/tumor_t_act_tx_all_deg_df.csv")
write.csv(tumor_t_act_tx_hi_v_low_deg_df, file = "processed_data/tumor_t_act_tx_hi_v_low_deg_df.csv")
write.csv(tumor_t_res_tx_deg_df, file = "processed_data/tumor_t_res_tx_deg_df.csv")
write.csv(msi_blood_xmatch_tr_vs_ntr_deg_df, file = "processed_data/msi_blood_xmatch_tr_vs_ntr_deg_df.csv")
write.csv(msi_blood_xmatch_vs_eff_deg_df, file = "processed_data/msi_blood_xmatch_vs_eff_deg_df.csv")
write.csv(msi_blood_xmatch_roc_df, file = "processed_data/msi_blood_xmatch_roc_df.csv")
write.csv(msi_blood_gzmh_cells, file = "processed_data/msi_blood_gzmh_cells.csv")

write.csv(t_act_hgsea_df, "processed_data/t_act_hgsea_df.csv")
write.csv(t_res_hgsea_df, "processed_data/t_res_hgsea_df.csv")

