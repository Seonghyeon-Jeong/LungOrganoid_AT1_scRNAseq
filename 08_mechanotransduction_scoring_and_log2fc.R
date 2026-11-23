# ==============================================================================
# 08_mechanotransduction_scoring_and_log2fc.R
# Curation of Mechanosensing/Adhesion/Junction Gene Signatures, Module Scoring,
# and Log2 Fold-Change Calculation vs. In Vivo HLCA AT1 Baseline
# ==============================================================================

suppressPackageStartupMessages({
  library(Seurat)
  library(msigdbr)
  library(dplyr)
  library(Matrix)
})

data_dir <- "./results/processed_rds"
out_dir  <- "./results"
if (!dir.exists(out_dir)) dir.create(out_dir, recursive = TRUE)

query_atlas <- readRDS(file.path(data_dir, "Human_Lung_CytoTRACE_Atlas.rds"))

# ------------------------------------------------------------------------------
# Step 1: Curate Three Functional Gene Sets from MSigDB (Homo sapiens)
# ------------------------------------------------------------------------------
hs_all <- msigdbr(species = "Homo sapiens")

selected_mechan_terms <- c(
  "GOBP_RESPONSE_TO_MECHANICAL_STIMULUS",
  "REACTOME_CELLULAR_RESPONSES_TO_MECHANICAL_STIMULI",
  "WP_MECHANOREGULATION_AND_PATHOLOGY_OF_YAPTAZ_VIA_HIPPO_AND_NONHIPPO_MECHANISMS"
)

selected_adhesion_terms <- c(
  "GOBP_CELL_ADHESION_MEDIATED_BY_INTEGRIN",
  "GOBP_SUBSTRATE_ADHESION_DEPENDENT_CELL_SPREADING",
  "KEGG_FOCAL_ADHESION"
)

selected_junction_terms <- c(
  "HALLMARK_APICAL_JUNCTION",
  "KEGG_TIGHT_JUNCTION",
  "KEGG_ADHERENS_JUNCTION"
)

all_mechan_unique_genes <- hs_all %>%
  filter(gs_name %in% selected_mechan_terms) %>%
  pull(gene_symbol) %>%
  unique() %>%
  sort()

all_adhesion_unique_genes <- hs_all %>%
  filter(gs_name %in% selected_adhesion_terms) %>%
  pull(gene_symbol) %>%
  unique() %>%
  sort()

all_junction_unique_genes <- hs_all %>%
  filter(gs_name %in% selected_junction_terms) %>%
  pull(gene_symbol) %>%
  unique() %>%
  sort()

rm(hs_all); gc()

# ------------------------------------------------------------------------------
# Step 2: Compute Single-Cell Module Scores via Seurat AddModuleScore
# ------------------------------------------------------------------------------
req_score_cols <- c("Score_Mechanotransduction", "Score_Adhesion", "Score_Junction")
if (!all(req_score_cols %in% colnames(query_atlas@meta.data))) {
  gene_signatures <- list(
    Mechanotransduction    = all_mechan_unique_genes,
    `Cell-Matrix Adhesion` = all_adhesion_unique_genes,
    `Epithelial Junctions` = all_junction_unique_genes
  )
  query_atlas <- AddModuleScore(
    object   = query_atlas,
    features = gene_signatures,
    name     = "Microenv_Score_"
  )
  query_atlas$Score_Mechanotransduction <- query_atlas$Microenv_Score_1
  query_atlas$Score_Adhesion          <- query_atlas$Microenv_Score_2
  query_atlas$Score_Junction          <- query_atlas$Microenv_Score_3
  query_atlas$Microenv_Score_1 <- NULL
  query_atlas$Microenv_Score_2 <- NULL
  query_atlas$Microenv_Score_3 <- NULL
}

# ------------------------------------------------------------------------------
# Step 3: Calculate Log2 Fold Change vs. In Vivo HLCA AT1 Baseline
# ------------------------------------------------------------------------------
hlca_obj  <- readRDS(file.path(data_dir, "HLCA_sampled.rds"))
at1_cells <- which(hlca_obj@meta.data[["Final_CellType"]] == "AT1")

ordered_genes <- c(
  # Block 1: Core Mechanosensing Hubs
  "ACTB", "ACTG1", "AKT1", "CTNNB1", "FYN", "ITGA2", "ITGB1", "ITGB4",
  "MAPK3", "MDK", "PIK3CB", "PRKCA", "PTK2", "SRC", "VCL",
  # Block 2: Stalling Markers
  "TP63", "KRT5", "CLDN4",
  # Block 3: Alveolar Lineage
  "PDPN", "CAV1", "HOPX", "AGER"
)

avail_genes <- intersect(ordered_genes, rownames(hlca_obj))
avail_genes <- intersect(avail_genes, rownames(query_atlas))

# Extract log-normalized expression from HLCA reference AT1 cells
hlca_assay  <- DefaultAssay(hlca_obj)
hlca_layers <- Layers(hlca_obj[[hlca_assay]])

if ("data" %in% hlca_layers && length(GetAssayData(hlca_obj, assay = hlca_assay, layer = "data")) > 0) {
  hlca_sub_mat <- GetAssayData(hlca_obj, assay = hlca_assay, layer = "data")[avail_genes, at1_cells, drop = FALSE]
} else {
  raw_counts   <- GetAssayData(hlca_obj, assay = hlca_assay, layer = "counts")[avail_genes, at1_cells, drop = FALSE]
  col_sums     <- Matrix::colSums(GetAssayData(hlca_obj, assay = hlca_assay, layer = "counts")[, at1_cells, drop = FALSE])
  hlca_sub_mat <- log1p(Matrix::t(Matrix::t(raw_counts) / col_sums) * 10000)
}

hlca_baseline <- Matrix::rowMeans(hlca_sub_mat)
names(hlca_baseline) <- avail_genes

rm(hlca_obj, hlca_sub_mat); gc()

# Extract log-normalized expression across AT1 subgroups (Group 1-4)
at1_groups  <- c("Group 1", "Group 2", "Group 3", "Group 4")
raw_group   <- as.character(query_atlas@meta.data$at1_4groups)
clean_group <- sub(".*(Group [1-4]).*", "\\1", raw_group)

q_assay  <- DefaultAssay(query_atlas)
q_layers <- Layers(query_atlas[[q_assay]])

if ("data" %in% q_layers && length(GetAssayData(query_atlas, assay = q_assay, layer = "data")) > 0) {
  query_sub_mat <- GetAssayData(query_atlas, assay = q_assay, layer = "data")[avail_genes, , drop = FALSE]
} else {
  raw_counts    <- GetAssayData(query_atlas, assay = q_assay, layer = "counts")[avail_genes, , drop = FALSE]
  col_sums      <- Matrix::colSums(GetAssayData(query_atlas, assay = q_assay, layer = "counts"))
  query_sub_mat <- log1p(Matrix::t(Matrix::t(raw_counts) / col_sums) * 10000)
}

in_vitro_means <- sapply(at1_groups, function(grp) {
  cell_idx <- which(clean_group == grp)
  if (length(cell_idx) == 0) return(rep(0, length(avail_genes)))
  Matrix::rowMeans(query_sub_mat[, cell_idx, drop = FALSE])
})
rownames(in_vitro_means) <- avail_genes

# Compute log2((In_vitro + eps) / (HLCA + eps))
eps        <- 0.01
log2fc_mat <- log2((in_vitro_means + eps) / (hlca_baseline[avail_genes] + eps))

# ------------------------------------------------------------------------------
# Step 4: Save Updated Atlas and Log2FC Matrix
# ------------------------------------------------------------------------------
stopifnot(all(req_score_cols %in% colnames(query_atlas@meta.data)))
saveRDS(query_atlas, file = file.path(data_dir, "Human_Lung_Mechanotransduction_Atlas.rds"), compress = "gzip")
write.csv(t(log2fc_mat), file = file.path(out_dir, "AT1_Subgroups_vs_HLCA_Log2FC.csv"), row.names = TRUE)
