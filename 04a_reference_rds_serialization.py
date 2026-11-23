# ==============================================================================
# 04a_reference_rds_serialization.py
# Convert Subsampled Reference Atlases (.h5ad) to Gene-Symbol Seurat Objects (.rds)
# ==============================================================================

import anndata as ad
import rpy2.robjects as ro

def convert_h5ad_to_rds(h5ad_path: str, rds_path: str, label_col: str) -> None:
    adata = ad.read_h5ad(h5ad_path)

    raw_symbols = adata.var["feature_name"].astype(str).tolist()
    symbols_clean = [g.replace("_", "-") for g in raw_symbols]

    seen = {}
    unique_genes = []
    for g in symbols_clean:
        if g not in seen:
            seen[g] = 0
            unique_genes.append(g)
        else:
            seen[g] += 1
            unique_genes.append(f"{g}.{seen[g]}")

    cells = list(adata.obs_names)
    X_genes_cells = adata.X.T.tocsc()

    ro.r("library(Matrix); library(Seurat)")
    ro.globalenv["i_vec"]     = ro.IntVector(X_genes_cells.indices + 1)
    ro.globalenv["p_vec"]     = ro.IntVector(X_genes_cells.indptr)
    ro.globalenv["x_vec"]     = ro.FloatVector(X_genes_cells.data)
    ro.globalenv["g_names"]   = ro.StrVector(unique_genes)
    ro.globalenv["c_names"]   = ro.StrVector(cells)
    ro.globalenv["labels"]    = ro.StrVector(adata.obs[label_col].astype(str).tolist())
    ro.globalenv["label_col"] = label_col
    ro.globalenv["save_path"] = rds_path

    ro.r("""
    mat <- sparseMatrix(
      i = i_vec,
      p = p_vec,
      x = x_vec,
      dims = c(length(g_names), length(c_names)),
      dimnames = list(g_names, c_names)
    )
    meta <- data.frame(setNames(list(labels), label_col), row.names = c_names)
    ref_obj <- CreateSeuratObject(counts = mat, meta.data = meta)
    saveRDS(ref_obj, file = save_path, compress = TRUE)
    """)

if __name__ == "__main__":
    convert_h5ad_to_rds(
        h5ad_path="./data/reference/HLOCA_sampled.h5ad",
        rds_path="./results/processed_rds/HLOCA_sampled.rds",
        label_col="level_2",
    )
    convert_h5ad_to_rds(
        h5ad_path="./data/reference/HLCA_sampled.h5ad",
        rds_path="./results/processed_rds/HLCA_sampled.rds",
        label_col="Final_CellType",
    )
