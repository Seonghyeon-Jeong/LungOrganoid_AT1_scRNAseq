# ==============================================================================
# 09c_regulon_activity_and_network_analysis.R
# Quantitative Regulon Activity & Target Gene Log2FC vs. HLCA In Vivo AT1 Baseline,
# and Regulatory Network Coherence Classification
# ==============================================================================

suppressPackageStartupMessages({
  library(Seurat)
  library(dplyr)
  library(readr)
  library(Matrix)
})

data_dir   <- "./results/processed_rds"
scenic_dir <- "./results/scenic"

query_atlas <- readRDS(file.path(data_dir, "Human_Lung_Mechanotransduction_Atlas.rds"))

auc_df    <- read.csv(file.path(scenic_dir, "auc_mtx.csv"), row.names = 1, check.names = FALSE)
auc_mat   <- t(as.matrix(auc_df))
cell_meta <- read.csv(file.path(scenic_dir, "cell_metadata.csv"), row.names = 1, check.names = FALSE)

common_cells <- intersect(colnames(auc_mat), rownames(cell_meta))
auc_mat      <- auc_mat[, common_cells, drop = FALSE]
cell_meta    <- cell_meta[common_cells, , drop = FALSE]

# ------------------------------------------------------------------------------
# Step 1: Regulon Activity Log2FC vs. HLCA In Vivo AT1 Baseline
# ------------------------------------------------------------------------------
ordered_regulons <- c(
  "TP63(+)", "TP53(+)", "ETS1(+)", "NF1(+)", "ATF3(+)", "SOX4(+)",
  "TEAD1(+)", "TEAD2(+)", "TEAD3(+)", "TEAD4(+)",
  "NKX2-1(+)", "HOPX(+)"
)
avail_regulons <- intersect(ordered_regulons, rownames(auc_mat))

hlca_at1_barcodes <- rownames(cell_meta)[
  cell_meta$Source == "HLCA_in_vivo" & cell_meta$Lineage == "AT1"
]
hlca_reg_baseline <- rowMeans(auc_mat[avail_regulons, hlca_at1_barcodes, drop = FALSE])

query_barcodes <- rownames(cell_meta)[cell_meta$Source != "HLCA_in_vivo"]
raw_group      <- as.character(query_atlas@meta.data$at1_4groups)
clean_group    <- ifelse(grepl("Group [1-4]", raw_group), sub(".*(Group [1-4]).*", "\\1", raw_group), NA)
names(clean_group) <- colnames(query_atlas)

matched_query_groups <- rep(NA_character_, length(query_barcodes))
names(matched_query_groups) <- query_barcodes

direct_hits <- intersect(query_barcodes, names(clean_group))
if (length(direct_hits) > 0) {
  matched_query_groups[direct_hits] <- clean_group[direct_hits]
} else {
  stripped_barcodes <- sub("^Query_", "", query_barcodes)
  prefix_hits <- stripped_barcodes %in% names(clean_group)
  matched_query_groups[prefix_hits] <- clean_group[stripped_barcodes[prefix_hits]]
}

at1_4groups <- c("Group 1", "Group 2", "Group 3", "Group 4")
in_vitro_reg_means <- sapply(at1_4groups, function(grp) {
  grp_cells <- names(matched_query_groups)[!is.na(matched_query_groups) & matched_query_groups == grp]
  if (length(grp_cells) == 0) return(rep(NA_real_, length(avail_regulons)))
  rowMeans(auc_mat[avail_regulons, grp_cells, drop = FALSE])
})
rownames(in_vitro_reg_means) <- avail_regulons

eps_auc <- 0.005
log2fc_reg_mat <- log2(
  sweep(in_vitro_reg_means + eps_auc, 1, hlca_reg_baseline[avail_regulons] + eps_auc, FUN = "/")
)
regulon_log2fc <- t(log2fc_reg_mat[avail_regulons, , drop = FALSE])

write.csv(regulon_log2fc, file.path(scenic_dir, "GRN_Regulon_Log2FC.csv"), row.names = TRUE)
write.csv(
  cbind(HLCA_AT1_Baseline = hlca_reg_baseline, in_vitro_reg_means),
  file.path(scenic_dir, "GRN_Regulon_Raw_AUC_Means.csv"),
  row.names = TRUE
)

# ------------------------------------------------------------------------------
# Step 2: Downstream Target Gene Log2FC vs. HLCA In Vivo AT1 Baseline
# ------------------------------------------------------------------------------
block_list_targets <- list(
  "Stalling"            = c("ITGA2", "ITGA6", "ITGB4", "ITGB8", "KRT5", "KRT17"),
  "Mechanotransduction" = c("ACTB", "ACTG1", "ACTN4", "ITGB1", "MYH9"),
  "Alveolar Lineage"    = c("AQP4", "AQP5", "CAV1", "CLDN18", "HOPX")
)
target_genes <- unlist(block_list_targets, use.names = FALSE)

counts_ref   <- readMM(file.path(scenic_dir, "merged_counts.mtx"))
genes_ref    <- read_lines(file.path(scenic_dir, "genes.txt"))
barcodes_ref <- read_lines(file.path(scenic_dir, "barcodes.txt"))
meta_ref     <- read_csv(file.path(scenic_dir, "cell_metadata.csv"), show_col_types = FALSE) %>% as.data.frame()

if (nrow(counts_ref) == length(barcodes_ref) && ncol(counts_ref) == length(genes_ref)) {
  counts_ref <- t(counts_ref)
}
rownames(counts_ref) <- genes_ref
colnames(counts_ref) <- barcodes_ref

hlca_barcodes <- meta_ref$CellID[meta_ref$Source == "HLCA_in_vivo" & meta_ref$Lineage == "AT1"]
seu_hlca <- CreateSeuratObject(counts = counts_ref[, hlca_barcodes, drop = FALSE])
seu_hlca <- NormalizeData(seu_hlca, verbose = FALSE)

hlca_norm <- tryCatch(
  GetAssayData(seu_hlca, assay = "RNA", layer = "data")[target_genes, , drop = FALSE],
  error = function(e) GetAssayData(seu_hlca, assay = "RNA", slot = "data")[target_genes, , drop = FALSE]
)
hlca_mean <- log2(rowMeans(expm1(hlca_norm)) + 1)

norm_mat <- tryCatch(
  GetAssayData(query_atlas, assay = "RNA", layer = "data"),
  error = function(e) GetAssayData(query_atlas, assay = "RNA", slot = "data")
)

group_vec <- trimws(as.character(query_atlas$at1_4groups))
target_log2fc <- matrix(
  NA_real_,
  nrow = length(at1_4groups),
  ncol = length(target_genes),
  dimnames = list(at1_4groups, target_genes)
)

for (g_name in at1_4groups) {
  g_cells <- colnames(query_atlas)[!is.na(group_vec) & group_vec == g_name]
  g_mean  <- log2(rowMeans(expm1(norm_mat[target_genes, g_cells, drop = FALSE])) + 1)
  target_log2fc[g_name, ] <- g_mean - hlca_mean
}

write.csv(target_log2fc, file.path(scenic_dir, "GRN_Target_Genes_Log2FC.csv"), row.names = TRUE)

# ------------------------------------------------------------------------------
# Step 3: Classify Network Node States & Edge Coherence (|log2FC| >= 0.25)
# ------------------------------------------------------------------------------
hub_tfs <- c("TP63", "ETS1", "SOX4", "TEAD1", "TEAD3", "NKX2-1")

tf_means <- colMeans(regulon_log2fc[, paste0(hub_tfs, "(+)"), drop = FALSE], na.rm = TRUE)
names(tf_means) <- hub_tfs

tgt_means <- colMeans(target_log2fc, na.rm = TRUE)
node_vals <- c(tf_means, tgt_means)

node_df <- tibble(
  name    = c(hub_tfs, target_genes),
  role    = ifelse(name %in% hub_tfs, "Regulator (TF)", "Target Gene"),
  mean_fc = node_vals[name],
  state   = case_when(
    mean_fc >= 0.25  ~ "Up-regulated",
    mean_fc <= -0.25 ~ "Down-regulated",
    TRUE             ~ "Baseline / Unchanged"
  )
)

edges_raw <- read_csv(file.path(scenic_dir, "fig4b_7TF_all_verified_edges.csv"), show_col_types = FALSE)
colnames(edges_raw) <- tolower(colnames(edges_raw))
tf_col  <- intersect(c("tf", "regulator", "source"), colnames(edges_raw))[1]
tgt_col <- intersect(c("target", "target_gene", "gene"), colnames(edges_raw))[1]
imp_col <- intersect(c("importance", "weight", "score"), colnames(edges_raw))[1]

verified_edges <- edges_raw %>%
  transmute(
    from       = trimws(as.character(.data[[tf_col]])),
    to         = trimws(as.character(.data[[tgt_col]])),
    importance = if (!is.na(imp_col)) as.numeric(.data[[imp_col]]) else 1
  ) %>%
  filter(from %in% hub_tfs, to %in% target_genes, from != to) %>%
  group_by(from, to) %>%
  summarise(importance = max(importance, na.rm = TRUE), .groups = "drop") %>%
  left_join(node_df %>% select(name, from_state = state), by = c("from" = "name")) %>%
  left_join(node_df %>% select(name, to_state = state), by = c("to" = "name")) %>%
  mutate(
    coherent = (from_state == "Up-regulated" & to_state == "Up-regulated") |
               (from_state == "Down-regulated" & to_state == "Down-regulated"),
    edge_cat = case_when(
      from_state == "Up-regulated" & to_state == "Up-regulated"     ~ "Coherent Activation",
      from_state == "Down-regulated" & to_state == "Down-regulated" ~ "Coherent Loss / Silencing",
      TRUE                                                          ~ "Uncoupled / Compensated"
    )
  )

write.csv(node_df, file.path(scenic_dir, "GRN_Network_Nodes.csv"), row.names = FALSE)
write.csv(verified_edges, file.path(scenic_dir, "GRN_Network_Edges.csv"), row.names = FALSE)
