# ==============================================================================
# 06_at1_subtyping_and_cell_cycle.R
# Hierarchical Projection-Based AT1 Subtyping (4 Subgroups) & Cell Cycle Scoring
# ==============================================================================

suppressPackageStartupMessages({
  library(Seurat)
  library(dplyr)
})

data_dir <- "./results/processed_rds"
query_atlas <- readRDS(file.path(data_dir, "Human_Lung_Final_Annotated_Atlas.rds"))

orig_umap_name <- if ("umap" %in% names(query_atlas@reductions)) "umap" else names(query_atlas@reductions)[1]

# ------------------------------------------------------------------------------
# Step 1: Hierarchical Projection-Based Segregation of AT1 Lineage (4 Subgroups)
# ------------------------------------------------------------------------------
umap_coords <- as.data.frame(Embeddings(query_atlas, reduction = orig_umap_name))
colnames(umap_coords) <- c("umap_1", "umap_2")

df_all <- umap_coords
df_all$cell_type <- as.character(query_atlas$pred_final)
df_at1 <- df_all %>% filter(cell_type == "AT1")

# Stage 1: Primary Left-Right Axis Projection (Group 1+2 vs. Group 3+4)
set.seed(42)
km_step1 <- kmeans(df_at1[, c("umap_1", "umap_2")], centers = 2, nstart = 20)
c1 <- km_step1$centers

c_left  <- c1[which.min(c1[, "umap_1"]), ]
c_right <- c1[which.max(c1[, "umap_1"]), ]

dir_step1  <- c_right - c_left
unit_step1 <- dir_step1 / sqrt(sum(dir_step1^2))

df_at1$proj_step1 <- as.matrix(df_at1[, c("umap_1", "umap_2")]) %*% unit_step1

dens1    <- density(df_at1$proj_step1, adjust = 1.2)
dens1_df <- data.frame(x = dens1$x, y = dens1$y)
p_c1     <- sum(c_left * unit_step1)
p_c2     <- sum(c_right * unit_step1)
th1      <- dens1_df %>% filter(x >= min(p_c1, p_c2) & x <= max(p_c1, p_c2))
stat_th1 <- th1$x[which.min(th1$y)]

df_right <- df_at1 %>% filter(proj_step1 >= stat_th1)
df_left  <- df_at1 %>% filter(proj_step1 < stat_th1)

# Stage 2A: Right Compartment Internal Axis Projection (Group 1 vs. Group 2)
set.seed(42)
km_right <- kmeans(df_right[, c("umap_1", "umap_2")], centers = 2, nstart = 20)
c_r <- km_right$centers

c_r_bot <- c_r[which.min(c_r[, "umap_2"]), ]
c_r_top <- c_r[which.max(c_r[, "umap_2"]), ]

dir_r  <- c_r_top - c_r_bot
unit_r <- dir_r / sqrt(sum(dir_r^2))

df_right$proj_step2 <- as.matrix(df_right[, c("umap_1", "umap_2")]) %*% unit_r

dens_r    <- density(df_right$proj_step2, adjust = 1.2)
dens_r_df <- data.frame(x = dens_r$x, y = dens_r$y)
p_rb      <- sum(c_r_bot * unit_r)
p_rt      <- sum(c_r_top * unit_r)
th_r      <- dens_r_df %>% filter(x >= min(p_rb, p_rt) & x <= max(p_rb, p_rt))
stat_th_r <- th_r$x[which.min(th_r$y)]

df_right$group <- ifelse(df_right$proj_step2 < stat_th_r, "Group 1", "Group 2")

# Stage 2B: Left Compartment Internal Axis Projection (Group 3 vs. Group 4)
set.seed(42)
km_left <- kmeans(df_left[, c("umap_1", "umap_2")], centers = 2, nstart = 20)
c_l <- km_left$centers

c_l_bot <- c_l[which.min(c_l[, "umap_2"]), ]
c_l_top <- c_l[which.max(c_l[, "umap_2"]), ]

dir_l  <- c_l_top - c_l_bot
unit_l <- dir_l / sqrt(sum(dir_l^2))

df_left$proj_step2 <- as.matrix(df_left[, c("umap_1", "umap_2")]) %*% unit_l

dens_l    <- density(df_left$proj_step2, adjust = 1.2)
dens_l_df <- data.frame(x = dens_l$x, y = dens_l$y)
p_lb      <- sum(c_l_bot * unit_l)
p_lt      <- sum(c_l_top * unit_l)
th_l      <- dens_l_df %>% filter(x >= min(p_lb, p_lt) & x <= max(p_lb, p_lt))
stat_th_l <- th_l$x[which.min(th_l$y)]

df_left$group <- ifelse(df_left$proj_step2 >= stat_th_l, "Group 3", "Group 4")

df_at1_final <- rbind(
  df_right %>% select(umap_1, umap_2, group),
  df_left %>% select(umap_1, umap_2, group)
)

query_atlas$at1_4groups <- "Other"
query_atlas@meta.data[rownames(df_at1_final), "at1_4groups"] <- as.character(df_at1_final$group)
query_atlas$at1_4groups[is.na(query_atlas$at1_4groups)] <- "Other"

# ------------------------------------------------------------------------------
# Step 2: Cell Cycle Scoring and Phase Assignment
# ------------------------------------------------------------------------------
set.seed(42)
data("cc.genes.updated.2019")
s_genes   <- intersect(cc.genes.updated.2019$s.genes, rownames(query_atlas))
g2m_genes <- intersect(cc.genes.updated.2019$g2m.genes, rownames(query_atlas))

DefaultAssay(query_atlas) <- "RNA"
query_atlas <- CellCycleScoring(
  query_atlas,
  s.features   = s_genes,
  g2m.features = g2m_genes,
  set.ident    = FALSE
)

# ------------------------------------------------------------------------------
# Step 3: Save Updated Atlas with AT1 Subgroups and Cell Cycle Metadata
# ------------------------------------------------------------------------------
stopifnot("at1_4groups" %in% colnames(query_atlas@meta.data))
saveRDS(query_atlas, file = file.path(data_dir, "Human_Lung_AT1_Subgroups_Atlas.rds"), compress = "gzip")
