# ==============================================================================
# 02_integration_and_clustering.R
# SCTransform (v2) Normalization, CCA Batch Integration, and Clustering
# Dataset: GSE280502 (n = 15,809 cells across 8 samples)
# ==============================================================================

set.seed(42)

library(Seurat)
library(glmGamPoi)
library(ggplot2)
library(cowplot)
library(dplyr)
library(Matrix)

options(future.globals.maxSize = 45000 * 1024^2)
options(Seurat.object.assay.version = "v5")

# Define relative input/output directory matching 01_qc_and_preprocessing.R
data_dir <- "./results/processed_rds"

processed_files <- c(
  "GSM8599411_N2_O1_fully_processed.rds", "GSM8599412_N2_O2_fully_processed.rds",
  "GSM8599413_N2_EX_fully_processed.rds", "GSM8599414_N2_ALIEX_fully_processed.rds",
  "GSM8599415_N3_O1_fully_processed.rds", "GSM8599416_N3_O2_fully_processed.rds",
  "GSM8599417_N3_EX_fully_processed.rds", "GSM8599418_N3_ALIEX_fully_processed.rds"
)

paper_labels <- c("O1_R1", "O2_R1", "EX_R1", "ALIEX_R1", "O1_R2", "O2_R2", "EX_R2", "ALIEX_R2")

# Load human cell-cycle gene sets
s_genes   <- cc.genes.updated.2019$s.genes
g2m_genes <- cc.genes.updated.2019$g2m.genes

# ------------------------------------------------------------------------------
# Step 1: Cell Cycle Scoring and SCTransform (v2) Normalization per Sample
# ------------------------------------------------------------------------------
sct_list <- list()

for (i in seq_along(processed_files)) {
  file_name    <- processed_files[i]
  sample_label <- paper_labels[i]
  full_path    <- file.path(data_dir, file_name)

  if (!file.exists(full_path)) {
    stop(sprintf("Missing input file: %s", full_path))
  }

  obj <- readRDS(full_path)
  obj$orig.ident <- sample_label
  obj$Sample_ID  <- sample_label
  Idents(obj)    <- "orig.ident"

  # Score cell-cycle phases while preserving proliferative biological signals
  DefaultAssay(obj) <- "RNA"
  obj <- CellCycleScoring(
    obj,
    s.features   = s_genes,
    g2m.features = g2m_genes,
    set.ident    = FALSE,
    verbose      = FALSE
  )

  # Regress out mitochondrial transcript percentage only during SCTransform v2
  obj <- SCTransform(
    obj,
    assay           = "RNA",
    new.assay.name  = "SCT",
    vst.flavor      = "v2",
    vars.to.regress = c("percent.mt"),
    verbose         = FALSE
  )

  sct_list[[sample_label]] <- obj
  rm(obj)
  gc()
}

# ------------------------------------------------------------------------------
# Step 2: Canonical Correlation Analysis (CCA) Integration
# ------------------------------------------------------------------------------
features <- SelectIntegrationFeatures(object.list = sct_list, nfeatures = 3000)
sct_list <- PrepSCTIntegration(object.list = sct_list, anchor.features = features, verbose = FALSE)

anchors <- FindIntegrationAnchors(
  object.list          = sct_list,
  normalization.method = "SCT",
  anchor.features      = features,
  reduction            = "cca",
  dims                 = 1:30,
  verbose              = FALSE
)

rm(sct_list)
gc()

integrated_atlas <- IntegrateData(
  anchorset            = anchors,
  normalization.method = "SCT",
  dims                 = 1:30,
  verbose              = FALSE
)

rm(anchors, features)
gc()

# ------------------------------------------------------------------------------
# Step 3: Dimensionality Reduction (PCA, UMAP) and Graph-based Clustering
# ------------------------------------------------------------------------------
DefaultAssay(integrated_atlas) <- "integrated"

integrated_atlas <- RunPCA(integrated_atlas, verbose = FALSE)
integrated_atlas <- RunUMAP(
  integrated_atlas,
  reduction   = "pca",
  dims        = 1:30,
  umap.method = "umap-learn",
  metric      = "correlation",
  verbose     = FALSE
)
integrated_atlas <- FindNeighbors(integrated_atlas, reduction = "pca", dims = 1:30, verbose = FALSE)
integrated_atlas <- FindClusters(integrated_atlas, resolution = 0.5, verbose = FALSE)

# ------------------------------------------------------------------------------
# Step 4: Normalize RNA Assay for Downstream Reference Mapping and Save Atlas
# ------------------------------------------------------------------------------
if ("RNA" %in% names(integrated_atlas@assays)) {
  DefaultAssay(integrated_atlas) <- "RNA"
  integrated_atlas <- NormalizeData(
    integrated_atlas,
    normalization.method = "LogNormalize",
    scale.factor         = 10000,
    verbose              = FALSE
  )
}

DefaultAssay(integrated_atlas) <- "integrated"

final_output_path <- file.path(data_dir, "Human_Lung_Integrated_Atlas.rds")
saveRDS(integrated_atlas, file = final_output_path)
