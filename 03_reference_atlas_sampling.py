# ==============================================================================
# 03_reference_atlas_sampling.py
# Stratified Subsampling of Reference Human Lung Atlases (HLOCA & HLCA)
# ==============================================================================

import os
import anndata as ad
import numpy as np
import pandas as pd

# Define relative reference directory
ref_dir = "./data/reference"

# ------------------------------------------------------------------------------
# Part 1: HLOCA Reference Filtering and Stratified Sampling (n = 28,795 cells)
# ------------------------------------------------------------------------------
def sample_hloca():
    raw_h5ad_path  = os.path.join(ref_dir, "HLOCA_reference.h5ad")
    save_h5ad_path = os.path.join(ref_dir, "HLOCA_sampled.h5ad")

    adata = ad.read_h5ad(raw_h5ad_path, backed="r")
    obs   = adata.obs.copy()

    # Filter for non-nasopharyngeal, ASC-derived, non-mesenchymal cells
    mask = (
        (obs["tissue"] != "nasopharynx")
        & (obs["derive"] == "ASC")
        & (obs["level_1"] != "mesenchymal")
    )
    filtered_obs = obs[mask]

    # Stratified random sampling up to 4,800 cells per level_2 lineage
    sampled_indices = (
        filtered_obs.groupby("level_2", observed=True)
        .apply(lambda x: x.sample(n=min(len(x), 4800), random_state=42))
        .index.get_level_values(1)
    )

    adata_sub = adata[sampled_indices].to_memory()
    adata.file.close()

    adata_sub.obs["level_2"] = adata_sub.obs["level_2"].cat.remove_unused_categories()

    adata_sub.write_h5ad(save_h5ad_path, compression="gzip")

# ------------------------------------------------------------------------------
# Part 2: HLCA Core Reference Filtering and Stratified Sampling (n = 54,000 cells)
# ------------------------------------------------------------------------------
def sample_hlca():
    raw_h5ad_path  = os.path.join(ref_dir, "HLCA_reference.h5ad")
    save_h5ad_path = os.path.join(ref_dir, "HLCA_sampled.h5ad")

    adata = ad.read_h5ad(raw_h5ad_path, backed="r")
    obs   = adata.obs.copy()

    # Filter for healthy, non-nasal epithelial cells
    mask = (
        (obs["tissue"] != "nose")
        & (obs["subject_type"] != "alive_disease")
        & (obs["ann_level_1"] == "Epithelial")
        & (~obs["ann_finest_level"].astype(str).str.contains(r"\(nasal\)", case=False, na=False))
    )
    filtered_obs = obs[mask].copy()

    # Assign target annotation (ann_level_4 if available, otherwise ann_level_3)
    ann4    = filtered_obs["ann_level_4"].astype(str).str.strip()
    is_none = filtered_obs["ann_level_4"].isna() | ann4.str.lower().isin(["none", "", "nan"])
    filtered_obs["target_ann"] = np.where(is_none, filtered_obs["ann_level_3"].astype(str), ann4)

    # Consolidate rare/related epithelial subtypes
    rename_dict = {
        "Hillock-like": "Suprabasal",
        "SMG serous":   "Rare",
        "SMG duct":     "Rare",
        "SMG mucous":   "Rare",
        "Ionocyte":     "Rare",
        "Tuft":         "Rare",
    }
    filtered_obs["Final_CellType"] = filtered_obs["target_ann"].replace(rename_dict)

    # Stratified random sampling up to 7,000 cells per Final_CellType
    sampled_indices = (
        filtered_obs.groupby("Final_CellType", observed=True)
        .apply(lambda x: x.sample(n=min(len(x), 7000), random_state=42))
        .index.get_level_values(1)
    )

    adata_sub = adata[sampled_indices].to_memory()
    adata.file.close()

    adata_sub.obs["Final_CellType"] = pd.Categorical(filtered_obs.loc[sampled_indices, "Final_CellType"])
    adata_sub.write_h5ad(save_h5ad_path, compression="gzip")

if __name__ == "__main__":
    sample_hloca()
    sample_hlca()
