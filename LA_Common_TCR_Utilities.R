# LA_Common_TCR_Utilities.R
# Copyright (C) 2025 Lestat Ali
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

aggregate_tcr_chains_by_cell <- function(tcr_chain_df) {
  tcr_chain_df$FullChain <- paste0(tcr_chain_df$chain, ":", 
                                   tcr_chain_df$v_gene, "_", 
                                   ifelse(tcr_chain_df$d_gene == "", "X", tcr_chain_df$d_gene), "_",
                                   ifelse(tcr_chain_df$j_gene == "", "X", tcr_chain_df$j_gene), "_",
                                   ifelse(tcr_chain_df$c_gene == "", "X", tcr_chain_df$c_gene), "_",
                                   tcr_chain_df$cdr3)
  
  tcr_chain_agg_df <- aggregate(FullChain ~ barcode, tcr_chain_df, function(chains) {
    if (length(chains) > 4) {
      print(paste0("Warning! More than 4 chains!"))
    }
    
    if (length(which(startsWith(chains, "TRA"))) > 2) {
      print(paste0("Warning! More than 2 alpha chains!"))
    }
    
    if (length(which(startsWith(chains, "TRB"))) > 2) {
      print(paste0("Warning! More than 2 beta chains!"))
    }
    
    return(paste0(chains, collapse = ","))
  })
  
  tcr_cell_df <- data.frame(Cell = tcr_chain_agg_df$barcode)
  tcr_cell_df$Chain1 <- NA
  tcr_cell_df$Chain2 <- NA
  tcr_cell_df$Chain3 <- NA
  tcr_cell_df$Chain4 <- NA
  
  for (i in 1:nrow(tcr_cell_df)) {
    current_chains <- unlist(strsplit(tcr_chain_agg_df$FullChain[i], ","))
    tcr_cell_df[i, paste0("Chain", 1:length(current_chains))] <- current_chains
  }
  
  return(tcr_cell_df)
}

annotate_cell_tcr_chains <- function(tcr_cell_df) {
  all_unique_chains <- unique(na.omit(c(tcr_cell_df$Chain1, tcr_cell_df$Chain2, tcr_cell_df$Chain3, tcr_cell_df$Chain4)))
  unique_a_chains <- all_unique_chains[startsWith(all_unique_chains, "TRA")]
  unique_b_chains <- all_unique_chains[startsWith(all_unique_chains, "TRB")]
  chain_ids_a <- paste0("A", 1:length(unique_a_chains))
  chain_ids_b <- paste0("B", 1:length(unique_b_chains))
  names(chain_ids_a) <- unique_a_chains
  names(chain_ids_b) <- unique_b_chains
  all_chain_ids <- c(chain_ids_a, chain_ids_b)
  
  tcr_cell_df$ChainID1 <- all_chain_ids[tcr_cell_df$Chain1]
  tcr_cell_df$ChainID2 <- all_chain_ids[tcr_cell_df$Chain2]
  if (any(!is.na(tcr_cell_df$Chain3))) {
    tcr_cell_df$ChainID3 <- all_chain_ids[tcr_cell_df$Chain3]
  } else {
    tcr_cell_df$ChainID3 <- NA
  }
  if (any(!is.na(tcr_cell_df$Chain4))) {
    tcr_cell_df$ChainID4 <- all_chain_ids[tcr_cell_df$Chain4]
  } else {
    tcr_cell_df$ChainID4 <- NA
  }
  
  tcr_cell_df$ChainSet <- paste0(tcr_cell_df$ChainID1, "-",
                                 ifelse(is.na(tcr_cell_df$ChainID2), "", tcr_cell_df$ChainID2), "-",
                                 ifelse(is.na(tcr_cell_df$ChainID3), "", tcr_cell_df$ChainID3), "-",
                                 ifelse(is.na(tcr_cell_df$ChainID4), "", tcr_cell_df$ChainID4))
  
  tcr_cell_df$ChainSet <- gsub("\\-+$", "", tcr_cell_df$ChainSet)
  
  tcr_cell_df$ChainSet <- unlist(lapply(tcr_cell_df$ChainSet, order_chain_set))
  
  return(tcr_cell_df)
}

assign_clonotypes <- function(tcr_cell_df) {
  raw_clonotypes_df <- as.data.frame(table(tcr_cell_df$ChainSet))
  colnames(raw_clonotypes_df)[1] <- c("ChainSet")
  raw_clonotypes_df$OriginalClonotype = paste0("clone", 1:nrow(raw_clonotypes_df))
  rownames(raw_clonotypes_df) <- raw_clonotypes_df$ChainSet
  raw_clonotypes_df[, paste0("Chain", 1:4)] <- NA
  transposed_chain_breakdowns <- data.table::tstrsplit(rownames(raw_clonotypes_df), split = "-", fixed = T)
  raw_clonotypes_df[, "Chain1"] <- transposed_chain_breakdowns[[1]]
  raw_clonotypes_df[, "Chain2"] <- transposed_chain_breakdowns[[2]]
  if (length(transposed_chain_breakdowns) > 2) {
    raw_clonotypes_df[, "Chain3"] <- transposed_chain_breakdowns[[3]]
    if (length(transposed_chain_breakdowns) > 3) {
      raw_clonotypes_df[, "Chain4"] <- transposed_chain_breakdowns[[4]]
    }
  }
  raw_clonotypes_df$FinalClonotype <- raw_clonotypes_df$OriginalClonotype
  raw_clonotypes_df$ChainCount <- rowSums(!is.na(raw_clonotypes_df[, paste0("Chain", 1:4)]))
  raw_clonotypes_df$AlphaChainCount <- (grepl("^A", raw_clonotypes_df[, "Chain1"]) 
                                        + grepl("^A", raw_clonotypes_df[, "Chain2"])
                                        + grepl("^A", raw_clonotypes_df[, "Chain3"])
                                        + grepl("^A", raw_clonotypes_df[, "Chain4"]))
  raw_clonotypes_df$BetaChainCount <- (grepl("^B", raw_clonotypes_df[, "Chain1"]) 
                                       + grepl("^B", raw_clonotypes_df[, "Chain2"])
                                       + grepl("^B", raw_clonotypes_df[, "Chain3"])
                                       + grepl("^B", raw_clonotypes_df[, "Chain4"]))
  raw_clonotypes_df <- raw_clonotypes_df[order(raw_clonotypes_df$ChainCount, decreasing = T),]
  
  # should never happen
  if (any(raw_clonotypes_df$AlphaChainCount > 2) | any(raw_clonotypes_df$BetaChainCount > 2)) {
    print("Error! You are giving me chain sets with more than two alpha or two beta chains!")
    stop()
  } 
  
  all_chains <- unname(unlist(raw_clonotypes_df[, paste0("Chain", 1:4)]))
  singleton_chains <- names(table(all_chains))[table(all_chains) == 1]
  raw_clonotypes_df$Chain1Singleton <- raw_clonotypes_df$Chain1 %in% singleton_chains
  raw_clonotypes_df$Chain2Singleton <- raw_clonotypes_df$Chain2 %in% singleton_chains
  raw_clonotypes_df$Chain3Singleton <- raw_clonotypes_df$Chain3 %in% singleton_chains
  raw_clonotypes_df$Chain4Singleton <- raw_clonotypes_df$Chain4 %in% singleton_chains
  raw_clonotypes_df$SingletonChainCount <- rowSums(raw_clonotypes_df[, paste0("Chain", 1:4, "Singleton")])
  
  nonmatchable_clonotypes_df <- subset(raw_clonotypes_df, SingletonChainCount == ChainCount)
  matchable_clonotypes_df <- subset(raw_clonotypes_df, SingletonChainCount != ChainCount)
  
  print(paste0("Found ", nrow(nonmatchable_clonotypes_df), " singleton chain sets."))
  print(paste0("Consolidating clonotypes for remaining ", nrow(matchable_clonotypes_df), " chain sets..."))
  
  quadad_matchable_clonotypes_i <- which(matchable_clonotypes_df$ChainCount == 4)
  triad_matchable_clonotypes_i <- which(matchable_clonotypes_df$ChainCount == 3)
  diad_matchable_clonotypes_i <- which(matchable_clonotypes_df$ChainCount == 2)
  solo_matchable_clonotypes_i <- which(matchable_clonotypes_df$ChainCount == 1)
  
  # if a quad is a superset of any diads, then throw it out, it's likley a doublet
  print(paste0("Processing ", length(quadad_matchable_clonotypes_i), " quad chain sets..."))
  for (i in quadad_matchable_clonotypes_i) {
    quad_chains_i <- na.omit(unlist(matchable_clonotypes_df[i, paste0("Chain", 1:4)]))
    for (j in diad_matchable_clonotypes_i) {
      chains_j <- na.omit(unlist(matchable_clonotypes_df[j, paste0("Chain", 1:4)]))
      if (is_subset(chains_j, quad_chains_i)) {
        matchable_clonotypes_df$FinalClonotype[i] <- NA
      }
    }
  }
  
  # Now go over the trios: for each clonotype, check the quads for a superset and if so relabel
  # this relabeling only occurs if the quad is much more frequent than the trio, implying that
  # the trio is an undersampling of the true quad
  print(paste0("Processing ", length(triad_matchable_clonotypes_i), " trio chain sets..."))
  for (i in triad_matchable_clonotypes_i) {
    triad_chains_i <- na.omit(unlist(matchable_clonotypes_df[i, paste0("Chain", 1:4)]))
    for (j in quadad_matchable_clonotypes_i) {
      chains_j <- na.omit(unlist(matchable_clonotypes_df[j, paste0("Chain", 1:4)]))
      if (is_subset(triad_chains_i, chains_j)) {
        if (matchable_clonotypes_df$Freq[j] > 2 * matchable_clonotypes_df$Freq[i]) {
          matchable_clonotypes_df$FinalClonotype[i] <- matchable_clonotypes_df$OriginalClonotype[j]
        }
      }
    }
  }
  
  # Now do the duos
  # As above, a diad is only likely to be an undersampled triad if the frequency of the triad is much higher
  print(paste0("Processing ", length(diad_matchable_clonotypes_i), " duo chain sets..."))
  for (i in diad_matchable_clonotypes_i) {
    diad_chains_i <- na.omit(unlist(matchable_clonotypes_df[i, paste0("Chain", 1:4)]))
    for (j in triad_matchable_clonotypes_i) {
      chains_j <- na.omit(unlist(matchable_clonotypes_df[j, paste0("Chain", 1:4)]))
      if (is_subset(diad_chains_i, chains_j)) {       
        if (matchable_clonotypes_df$Freq[j] > 2 * matchable_clonotypes_df$Freq[i]) {
          matchable_clonotypes_df$FinalClonotype[i] <- matchable_clonotypes_df$OriginalClonotype[j]
        }
      }
    }
  }
  
  # Now do the singles
  # A single chain only gets grouped into a diad if there is no ambiguity
  print(paste0("Processing ", length(solo_matchable_clonotypes_i), " single chain sets..."))
  for (i in solo_matchable_clonotypes_i) {
    solo_chains_i <- na.omit(unlist(matchable_clonotypes_df[i, paste0("Chain", 1:4)]))
    matching_large_chainsets <- unique(subset(matchable_clonotypes_df, ChainCount > 1 & (Chain1 == solo_chains_i | Chain2 == solo_chains_i | Chain3 == solo_chains_i | Chain4 == solo_chains_i))$ChainSet)
    if (length(matching_large_chainsets) == 1) {
      j <- which(matchable_clonotypes_df$ChainSet == matching_large_chainsets)
      matchable_clonotypes_df$FinalClonotype[i] <- matchable_clonotypes_df$OriginalClonotype[j]
    } else {
      print(paste0("(Ambigious, will leave chain set ", i, " alone)"))
    }
  }
  
  processed_clonotypes_df <- rbind(matchable_clonotypes_df, nonmatchable_clonotypes_df)
  processed_clonotypes_df <- processed_clonotypes_df[, c("FinalClonotype", "ChainCount")]
  
  return(processed_clonotypes_df)
}

is_subset <- function(sub_chains, super_chains) {
  return(all(sub_chains %in% super_chains) & length(sub_chains) < length(super_chains))
}

order_chain_set <- function(chain_set) {
  chains <- unlist(strsplit(chain_set, split = "-", fixed = T))
  sorted_chains <- sort(chains)
  return(paste0(sorted_chains, collapse = "-"))
}

