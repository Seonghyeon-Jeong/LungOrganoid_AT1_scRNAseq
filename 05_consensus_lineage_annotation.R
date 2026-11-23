# ==============================================================================
# 05_consensus_lineage_annotation.R
# Dual-Reference Concordance Matrix and Confidence/Margin Thresholding
# ==============================================================================

suppressPackageStartupMessages({
  library(Seurat)
  library(dplyr)
  library(tibble)
})

data_dir <- "./results/processed_rds"
query_atlas <- readRDS(file.path(data_dir, "Human_Lung_Annotated_Atlas.rds"))

# ------------------------------------------------------------------------------
# Step 1: Define 12 x 6 Dual-Reference Lineage Concordance Matrix (O / △ / X)
# ------------------------------------------------------------------------------
concordance_df <- tibble::tribble(
  ~HLCA_Lineage,           ~`basal cells`, ~`club cells`, ~progenitors, ~`alveolar type 1 (AT1) cells`, ~`ciliated cells`, ~`neuroendocrine cells`,
  "Basal resting",         "O",            "X",           "X",          "X",                            "X",               "X",
  "Suprabasal",            "O",            "△",           "△",          "X",                            "X",               "X",
  "Club",                  "X",            "O",           "△",          "X",                            "X",               "X",
  "Goblet",                "X",            "O",           "△",          "X",                            "X",               "X",
  "Transitional Club-AT2", "X",            "O",           "△",          "△",                            "X",               "X",
  "AT2 proliferating",     "X",            "X",           "X",          "△",                            "X",               "X",
  "AT2",                   "X",            "X",           "△",          "△",                            "X",               "X",
  "AT1",                   "X",            "X",           "△",          "O",                            "X",               "X",
  "Deuterosomal",          "X",            "X",           "X",          "X",                            "O",               "X",
  "Multiciliated",         "X",            "X",           "X",          "X",                            "O",               "X",
  "Neuroendocrine",        "X",            "X",           "X",          "X",                            "X",               "O",
  "Rare",                  "△",            "△",           "△",          "X",                            "X",               "△"
)

concordance_matrix <- as.matrix(concordance_df[, -1])
rownames(concordance_matrix) <- concordance_df$HLCA_Lineage

meta <- query_atlas@meta.data
cell_hlca  <- as.character(meta$pred_hlca)
cell_hloca <- as.character(meta$pred_hloca)

concordance_vec <- mapply(function(hlca, hloca) {
  if (hlca %in% rownames(concordance_matrix) && hloca %in% colnames(concordance_matrix)) {
    return(concordance_matrix[hlca, hloca])
  } else {
    return("X")
  }
}, cell_hlca, cell_hloca, USE.NAMES = FALSE)

query_atlas$concordance_group <- factor(concordance_vec, levels = c("O", "△", "X"))

# ------------------------------------------------------------------------------
# Step 2: Apply Tiered Confidence & Margin Thresholds for Final Annotation
# ------------------------------------------------------------------------------
group       <- as.character(query_atlas$concordance_group)
hlca_pred   <- as.character(meta$pred_hlca)
hlca_score  <- as.numeric(meta$score_hlca)
hlca_margin <- as.numeric(meta$margin_hlca)
hloca_score <- as.numeric(meta$score_hloca)

pred_final  <- rep("Unknown", nrow(meta))
rescue_flag <- rep("None", nrow(meta))

for (i in seq_len(nrow(meta))) {
  grp          <- group[i]
  m_hlca       <- hlca_margin[i]
  s_hlca       <- hlca_score[i]
  s_hloca      <- hloca_score[i]
  target_label <- hlca_pred[i]

  if (grp == "O") {
    if (!is.na(m_hlca) && m_hlca >= 0.10) {
      pred_final[i]  <- target_label
      rescue_flag[i] <- "Pass_O"
    } else if (!is.na(s_hloca) && s_hloca >= 0.75) {
      pred_final[i]  <- target_label
      rescue_flag[i] <- "Rescued_O"
    } else {
      pred_final[i]  <- "Unknown"
      rescue_flag[i] <- "Fail_O"
    }

  } else if (grp == "△") {
    if (!is.na(s_hlca) && s_hlca >= 0.50 && !is.na(m_hlca) && m_hlca >= 0.20) {
      pred_final[i]  <- target_label
      rescue_flag[i] <- "Pass_Tri"
    } else if (!is.na(s_hloca) && s_hloca >= 0.75) {
      pred_final[i]  <- target_label
      rescue_flag[i] <- "Rescued_Tri"
    } else {
      pred_final[i]  <- "Unknown"
      rescue_flag[i] <- "Fail_Tri"
    }

  } else if (grp == "X") {
    if (!is.na(s_hlca) && s_hlca >= 0.64 && !is.na(m_hlca) && m_hlca >= 0.42) {
      pred_final[i]  <- target_label
      rescue_flag[i] <- "Rescued_X"
    } else {
      pred_final[i]  <- "Unknown"
      rescue_flag[i] <- "Fail_X"
    }
  }
}

pred_final[pred_final == "Multiciliated"] <- "Ciliated"

final_levels <- c(
  "Basal resting", "Suprabasal", "Club", "Goblet",
  "Transitional Club-AT2", "AT2 proliferating", "AT2", "AT1",
  "Deuterosomal", "Ciliated", "Neuroendocrine", "Rare", "Unknown"
)

query_atlas$pred_final  <- factor(pred_final, levels = final_levels)
query_atlas$rescue_flag <- factor(rescue_flag)

# ------------------------------------------------------------------------------
# Step 3: Save Final Annotated Atlas
# ------------------------------------------------------------------------------
saveRDS(query_atlas, file = file.path(data_dir, "Human_Lung_Final_Annotated_Atlas.rds"), compress = "gzip")
