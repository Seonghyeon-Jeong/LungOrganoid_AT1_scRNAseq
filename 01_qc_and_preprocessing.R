# ==============================================================================
# 01_qc_and_preprocessing.R
# Single-cell RNA-seq Quality Control (SoupX, scDblFinder, and 3-MAD Filtering)
# Dataset: GSE280502
# ==============================================================================

library(Seurat)
library(dplyr)
library(Matrix)
library(SoupX)
library(scDblFinder)
library(SingleCellExperiment)

# Define relative input and output directories
base_dir   <- "./data/GSE280502_RAW"
output_dir <- "./results/processed_rds"

if (!dir.exists(output_dir)) dir.create(output_dir, recursive = TRUE)

samples <- c(
  "GSM8599411_N2_O1", "GSM8599412_N2_O2", "GSM8599413_N2_EX", "GSM8599414_N2_ALIEX",
  "GSM8599415_N3_O1", "GSM8599416_N3_O2", "GSM8599417_N3_EX", "GSM8599418_N3_ALIEX"
)

for (sample_prefix in samples) {
  output_filepath <- file.path(output_dir, paste0(sample_prefix, "_fully_processed.rds"))
  if (file.exists(output_filepath)) next

  barcode_file <- file.path(base_dir, paste0(sample_prefix, "_barcodes.tsv"))
  feature_file <- file.path(base_dir, paste0(sample_prefix, "_features.tsv"))
  matrix_file  <- file.path(base_dir, paste0(sample_prefix, "_matrix.mtx"))

  # 1. Load raw count matrix and filter genes expressed in >= 10 cells
  raw_counts <- ReadMtx(mtx = matrix_file, cells = barcode_file, features = feature_file, feature.column = 2)
  genes_to_keep <- rowSums(raw_counts > 0) >= 10
  raw_counts    <- raw_counts[genes_to_keep, ]

  # 2. Construct temporary Seurat object for SoupX cluster-based estimation
  tmp_seurat <- CreateSeuratObject(counts = raw_counts, project = sample_prefix, min.features = 1000)
  tmp_seurat[["percent.mt"]] <- PercentageFeatureSet(tmp_seurat, pattern = "^MT-")
  tmp_seurat <- subset(tmp_seurat, subset = percent.mt < 50)

  tmp_seurat <- NormalizeData(tmp_seurat, verbose = FALSE)
  tmp_seurat <- FindVariableFeatures(tmp_seurat, verbose = FALSE)
  tmp_seurat <- ScaleData(tmp_seurat, verbose = FALSE)
  tmp_seurat <- RunPCA(tmp_seurat, verbose = FALSE)
  tmp_seurat <- FindNeighbors(tmp_seurat, dims = 1:15, verbose = FALSE)
  tmp_seurat <- FindClusters(tmp_seurat, resolution = 0.5, verbose = FALSE)

  # 3. Estimate and remove ambient RNA using SoupX
  clean_barcodes  <- colnames(tmp_seurat)
  filtered_counts <- raw_counts[, clean_barcodes]

  soup_chan <- SoupChannel(tod = raw_counts, toc = filtered_counts, calcDiscrim = FALSE)
  soup_chan <- setClusters(soup_chan, tmp_seurat$seurat_clusters)
  soup_chan <- tryCatch({
    autoEstCont(soup_chan, tfidfMin = 0.3, doPlot = FALSE, verbose = FALSE)
  }, error = function(e) {
    setContaminationFraction(soup_chan, 0.20)
  })

  clean_counts <- adjustCounts(soup_chan, roundToInt = TRUE, verbose = FALSE)
  rm(raw_counts, filtered_counts, soup_chan, tmp_seurat, clean_barcodes, genes_to_keep)
  gc()

  # 4. Instantiate Seurat object and perform standard preprocessing
  seurat_obj <- CreateSeuratObject(counts = clean_counts, project = sample_prefix, min.cells = 3, min.features = 1000)
  rm(clean_counts); gc()

  parts <- unlist(strsplit(sample_prefix, "_"))
  seurat_obj$donor     <- parts[2]
  seurat_obj$condition <- parts[3]
  seurat_obj[["percent.mt"]] <- PercentageFeatureSet(seurat_obj, pattern = "^MT-")

  seurat_obj <- NormalizeData(seurat_obj, verbose = FALSE)
  seurat_obj <- FindVariableFeatures(seurat_obj, selection.method = "vst", nfeatures = 2000, verbose = FALSE)
  seurat_obj <- ScaleData(seurat_obj, features = VariableFeatures(seurat_obj), verbose = FALSE)
  seurat_obj <- RunPCA(seurat_obj, verbose = FALSE)
  seurat_obj <- RunUMAP(seurat_obj, dims = 1:30, verbose = FALSE)
  seurat_obj <- FindNeighbors(seurat_obj, dims = 1:30, verbose = FALSE)
  seurat_obj <- FindClusters(seurat_obj, resolution = 0.5, verbose = FALSE)

  # 5. Doublet removal via scDblFinder (expected doublet rate = 7.5%)
  sce <- as.SingleCellExperiment(seurat_obj)
  sce <- scDblFinder(sce, dbr = 0.075, clusters = seurat_obj$seurat_clusters)

  singlet_cells <- colnames(sce)[sce$scDblFinder.class == "singlet"]
  seurat_obj <- seurat_obj[, singlet_cells]
  rm(sce, singlet_cells); gc()

  # 6. Sample-specific 3-MAD statistical filtering
  seurat_obj$novelty_score <- log10(seurat_obj$nFeature_RNA) / log10(seurat_obj$nCount_RNA)

  umi_med  <- median(seurat_obj$nCount_RNA);   umi_mad_v  <- mad(seurat_obj$nCount_RNA)
  gene_med <- median(seurat_obj$nFeature_RNA); gene_mad_v <- mad(seurat_obj$nFeature_RNA)
  mt_med   <- median(seurat_obj$percent.mt);   mt_mad_v   <- mad(seurat_obj$percent.mt)
  nov_med  <- median(seurat_obj$novelty_score); nov_mad_v <- mad(seurat_obj$novelty_score)

  seurat_obj <- subset(
    seurat_obj,
    subset = nCount_RNA >= (umi_med - 3 * umi_mad_v) & nCount_RNA <= (umi_med + 3 * umi_mad_v) &
      nFeature_RNA >= (gene_med - 3 * gene_mad_v) & nFeature_RNA <= (gene_med + 3 * gene_mad_v) &
      percent.mt <= (mt_med + 3 * mt_mad_v) &
      novelty_score >= (nov_med - 3 * nov_mad_v)
  )

  saveRDS(seurat_obj, file = output_filepath)
  rm(seurat_obj); gc()
}
