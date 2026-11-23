# ==============================================================================
# 07_cytotrace_scoring.R
# Differentiation Potential (Stemness) Inference via CytoTRACE
# ==============================================================================

suppressPackageStartupMessages({
  library(CytoTRACE)
  library(Seurat)
  library(Matrix)
  library(dplyr)
})

data_dir <- "./results/processed_rds"
query_atlas <- readRDS(file.path(data_dir, "Human_Lung_AT1_Subgroups_Atlas.rds"))

# ------------------------------------------------------------------------------
# Step 1: Gene Filtering and CytoTRACE Score Computation
# ------------------------------------------------------------------------------
exclude_types <- c("Unknown")
keep_cells <- colnames(query_atlas)[!(query_atlas$pred_final %in% exclude_types)]

assay_use  <- DefaultAssay(query_atlas)
raw_counts <- GetAssayData(query_atlas, assay = assay_use, layer = "counts")[, keep_cells]

# Retain genes expressed in >= 3 cells and exclude mitochondrial transcripts
n_cells_per_gene <- rowSums(raw_counts > 0)
valid_genes <- names(n_cells_per_gene)[n_cells_per_gene >= 3]
valid_genes <- valid_genes[!grepl("^MT-|^mt-", valid_genes)]

raw_counts_filtered <- raw_counts[valid_genes, ]
rm(raw_counts); gc()

cyto_mat <- as.matrix(raw_counts_filtered)
rm(raw_counts_filtered); gc()

cyto_res <- CytoTRACE(
  cyto_mat,
  ncores        = 1,
  subsamplesize = 1000
)

query_atlas$CytoTRACE <- NA
query_atlas@meta.data[names(cyto_res$CytoTRACE), "CytoTRACE"] <- cyto_res$CytoTRACE

rm(cyto_mat, cyto_res); gc()

# ------------------------------------------------------------------------------
# Step 2: Map Combined 14-Lineage Labels Including AT1 Subgroups
# ------------------------------------------------------------------------------
cell_labels    <- as.character(query_atlas$pred_final)
is_at1         <- cell_labels == "AT1"
at1_sub_labels <- as.character(query_atlas$at1_4groups)

valid_at1_sub <- is_at1 & !is.na(at1_sub_labels) & at1_sub_labels != ""
cell_labels[valid_at1_sub] <- paste0("AT1 (", at1_sub_labels[valid_at1_sub], ")")

query_atlas$cell_type_cyto <- cell_labels

# ------------------------------------------------------------------------------
# Step 3: Verify Metadata Integrity and Save CytoTRACE-Annotated Atlas
# ------------------------------------------------------------------------------
required_cols <- c("CytoTRACE", "cell_type_cyto")
stopifnot(all(required_cols %in% colnames(query_atlas@meta.data)))

saveRDS(query_atlas, file = file.path(data_dir, "Human_Lung_CytoTRACE_Atlas.rds"), compress = "gzip")
