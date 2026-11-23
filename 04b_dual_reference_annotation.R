# ==============================================================================
# 04b_dual_reference_annotation.R
# Dual-Reference Anchored Label Transfer (HLOCA & HLCA)
# ==============================================================================
suppressPackageStartupMessages({
  library(Seurat)
  library(Matrix)
  library(dplyr)
})

options(future.globals.maxSize = 45000 * 1024^2)
options(Seurat.object.assay.version = "v5")
set.seed(42)

data_dir <- "./results/processed_rds"

query_file <- file.path(data_dir, "Human_Lung_Integrated_Atlas.rds")
hloca_rds  <- file.path(data_dir, "HLOCA_sampled.rds")
hlca_rds   <- file.path(data_dir, "HLCA_sampled.rds")

stopifnot(file.exists(query_file))
stopifnot(file.exists(hloca_rds))
stopifnot(file.exists(hlca_rds))

calc_margin <- function(row) {
  s <- sort(row, decreasing = TRUE)
  if (length(s) >= 2) return(s[1] - s[2]) else return(s[1])
}

# ------------------------------------------------------------------------------
# Step 1: Prepare Frozen Query Object
# ------------------------------------------------------------------------------
query_atlas <- readRDS(query_file)
stopifnot("umap" %in% names(query_atlas@reductions))

query_atlas[["RNA"]] <- JoinLayers(query_atlas[["RNA"]])
DefaultAssay(query_atlas) <- "RNA"
query_atlas <- NormalizeData(
  query_atlas,
  normalization.method = "LogNormalize",
  scale.factor         = 10000,
  verbose              = FALSE
)

# ------------------------------------------------------------------------------
# Step 2: HLOCA (8 Lineages) Reference-Anchored Label Transfer
# ------------------------------------------------------------------------------
ref_hloca <- readRDS(hloca_rds)
DefaultAssay(ref_hloca) <- "RNA"
ref_hloca <- NormalizeData(ref_hloca, normalization.method = "LogNormalize", scale.factor = 10000, verbose = FALSE)
ref_hloca <- FindVariableFeatures(ref_hloca, selection.method = "vst", nfeatures = 2000, verbose = FALSE)
ref_hloca <- ScaleData(ref_hloca, verbose = FALSE)
ref_hloca <- RunPCA(ref_hloca, verbose = FALSE)

DefaultAssay(query_atlas) <- "RNA"
shared_hloca <- intersect(VariableFeatures(ref_hloca), rownames(query_atlas[["RNA"]]))
stopifnot(length(shared_hloca) >= 500)

anchors_hloca <- FindTransferAnchors(
  reference       = ref_hloca,
  query           = query_atlas,
  reference.assay = "RNA",
  query.assay     = "RNA",
  reduction       = "pcaproject",
  features        = shared_hloca,
  dims            = 1:30,
  verbose         = FALSE
)

predictions_hloca <- TransferData(
  anchorset = anchors_hloca,
  refdata   = ref_hloca$level_2,
  dims      = 1:30,
  verbose   = FALSE
)

query_atlas$pred_hloca  <- predictions_hloca$predicted.id
query_atlas$score_hloca <- predictions_hloca$prediction.score.max

score_cols_hloca <- setdiff(grep("^prediction\\.score\\.", colnames(predictions_hloca), value = TRUE), "prediction.score.max")
query_atlas$margin_hloca <- apply(as.matrix(predictions_hloca[, score_cols_hloca]), 1, calc_margin)

rm(ref_hloca, anchors_hloca, predictions_hloca, score_cols_hloca)
gc()

# ------------------------------------------------------------------------------
# Step 3: HLCA (12 Lineages) Reference-Anchored Label Transfer
# ------------------------------------------------------------------------------
ref_hlca <- readRDS(hlca_rds)
DefaultAssay(ref_hlca) <- "RNA"
ref_hlca <- NormalizeData(ref_hlca, normalization.method = "LogNormalize", scale.factor = 10000, verbose = FALSE)
ref_hlca <- FindVariableFeatures(ref_hlca, selection.method = "vst", nfeatures = 2000, verbose = FALSE)
ref_hlca <- ScaleData(ref_hlca, verbose = FALSE)
ref_hlca <- RunPCA(ref_hlca, verbose = FALSE)

DefaultAssay(query_atlas) <- "RNA"
shared_hlca <- intersect(VariableFeatures(ref_hlca), rownames(query_atlas[["RNA"]]))
stopifnot(length(shared_hlca) >= 500)

anchors_hlca <- FindTransferAnchors(
  reference       = ref_hlca,
  query           = query_atlas,
  reference.assay = "RNA",
  query.assay     = "RNA",
  reduction       = "pcaproject",
  features        = shared_hlca,
  dims            = 1:30,
  verbose         = FALSE
)

predictions_hlca <- TransferData(
  anchorset = anchors_hlca,
  refdata   = ref_hlca$Final_CellType,
  dims      = 1:30,
  verbose   = FALSE
)

query_atlas$pred_hlca  <- predictions_hlca$predicted.id
query_atlas$score_hlca <- predictions_hlca$prediction.score.max

score_cols_hlca <- setdiff(grep("^prediction\\.score\\.", colnames(predictions_hlca), value = TRUE), "prediction.score.max")
query_atlas$margin_hlca <- apply(as.matrix(predictions_hlca[, score_cols_hlca]), 1, calc_margin)

rm(ref_hlca, anchors_hlca, predictions_hlca, score_cols_hlca)
gc()

# ------------------------------------------------------------------------------
# Step 4: Verify Metadata Integrity and Save Dual-Annotated Atlas
# ------------------------------------------------------------------------------
required_cols <- c("pred_hloca", "score_hloca", "margin_hloca", "pred_hlca", "score_hlca", "margin_hlca")
stopifnot(all(required_cols %in% colnames(query_atlas@meta.data)))

DefaultAssay(query_atlas) <- "integrated"
saveRDS(query_atlas, file = file.path(data_dir, "Human_Lung_Annotated_Atlas.rds"), compress = "gzip")
