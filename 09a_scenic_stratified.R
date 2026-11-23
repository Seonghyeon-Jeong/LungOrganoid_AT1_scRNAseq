# ==============================================================================
# 09a_scenic_stratified.R
# Cap-1000 Stratified Sampling of Alveolar Lineages (HLCA + Query) for pySCENIC
# ==============================================================================

suppressPackageStartupMessages({
  library(Seurat)
  library(Matrix)
})

set.seed(42)

data_dir <- "./results/processed_rds"
out_dir  <- "./results/scenic"
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

# Stratified random sampling up to max_per_lineage cells per lineage
cap_stratified_sample <- function(seurat_obj, lineage_col, group_col, target_lineages, max_per_lineage = 1000) {
  meta <- seurat_obj@meta.data
  selected_all <- c()

  for (lin in target_lineages) {
    sub_cells <- rownames(meta)[meta[[lineage_col]] == lin]
    if (length(sub_cells) <= max_per_lineage) {
      picked <- sub_cells
    } else if (!is.na(group_col) && group_col %in% colnames(meta)) {
      split_cells <- split(sub_cells, as.character(meta[sub_cells, group_col]))
      quota  <- floor(max_per_lineage / length(split_cells))
      picked <- unlist(lapply(split_cells, function(x) sample(x, min(length(x), quota))), use.names = FALSE)
      if (length(picked) < max_per_lineage) {
        rem    <- setdiff(sub_cells, picked)
        picked <- c(picked, sample(rem, max_per_lineage - length(picked)))
      }
    } else {
      picked <- sample(sub_cells, max_per_lineage)
    }
    selected_all <- c(selected_all, picked)
  }
  return(selected_all)
}

shared_lineages <- c("Transitional Club-AT2", "AT2", "AT1")

# 1. Sample HLCA (in vivo) reference alveolar cells
hlca_obj   <- readRDS(file.path(data_dir, "HLCA_sampled.rds"))
h_meta_col <- if ("Final_CellType" %in% colnames(hlca_obj@meta.data)) "Final_CellType" else "ann_finest_level"
h_grp_col  <- intersect(c("donor_id", "subject_id", "sample", "orig.ident"), colnames(hlca_obj@meta.data))[1]
h_cells    <- cap_stratified_sample(hlca_obj, h_meta_col, h_grp_col, shared_lineages, max_per_lineage = 1000)

hlca_assay  <- DefaultAssay(hlca_obj)
hlca_counts <- GetAssayData(hlca_obj, assay = hlca_assay, layer = "counts")[, h_cells, drop = FALSE]

# 2. Sample Query (in vitro) organoid alveolar cells
query_atlas <- readRDS(file.path(data_dir, "Human_Lung_Mechanotransduction_Atlas.rds"))
q_meta_col  <- if ("Final_CellType" %in% colnames(query_atlas@meta.data)) "Final_CellType" else "pred_final"
q_grp_col   <- intersect(c("Library", "orig.ident", "sample", "batch"), colnames(query_atlas@meta.data))[1]
q_cells     <- cap_stratified_sample(query_atlas, q_meta_col, q_grp_col, shared_lineages, max_per_lineage = 1000)

q_assay      <- DefaultAssay(query_atlas)
query_counts <- GetAssayData(query_atlas, assay = q_assay, layer = "counts")[, q_cells, drop = FALSE]

# 3. Intersect shared genes and apply expression/mitochondrial filters
common_genes  <- intersect(rownames(hlca_counts), rownames(query_counts))
merged_counts <- cbind(hlca_counts[common_genes, ], query_counts[common_genes, ])

keep_genes    <- Matrix::rowSums(merged_counts > 0) >= 3
valid_genes   <- rownames(merged_counts)[keep_genes]
valid_genes   <- valid_genes[!grepl("^MT-|^mt-", valid_genes)]
merged_counts <- merged_counts[valid_genes, ]

# 4. Export sparse count matrix and cell metadata
Matrix::writeMM(merged_counts, file.path(out_dir, "merged_counts.mtx"))
writeLines(rownames(merged_counts), con = file.path(out_dir, "genes.txt"))
writeLines(colnames(merged_counts), con = file.path(out_dir, "barcodes.txt"))

cell_meta <- data.frame(
  CellID  = colnames(merged_counts),
  Source  = c(rep("HLCA_in_vivo", length(h_cells)), rep("Query_in_vitro", length(q_cells))),
  Lineage = c(
    as.character(hlca_obj@meta.data[h_cells, h_meta_col]),
    as.character(query_atlas@meta.data[q_cells, q_meta_col])
  )
)
write.csv(cell_meta, file.path(out_dir, "cell_metadata.csv"), row.names = FALSE)

rm(hlca_obj, query_atlas, hlca_counts, query_counts, merged_counts); gc()
