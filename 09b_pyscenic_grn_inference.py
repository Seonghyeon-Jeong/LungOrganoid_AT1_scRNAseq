# ==============================================================================
# 09b_pyscenic_grn_inference.py
# Gene Regulatory Network Inference (GRNBoost/LightGBM), cisTarget Motif Pruning,
# and Single-Cell Regulon Activity Scoring (AUCell) via pySCENIC
# ==============================================================================

import os
import subprocess
import numpy as np
import pandas as pd
import scipy.io
import scipy.sparse as sp
import loompy as lp
import lightgbm as lgb

# NumPy 2.x compatibility aliases for pySCENIC/ctxcore
if not hasattr(np, "object"):
    np.object = object
if not hasattr(np, "bool"):
    np.bool = bool
if not hasattr(np, "int"):
    np.int = int
if not hasattr(np, "float"):
    np.float = float
if not hasattr(np, "str"):
    np.str = str

from arboreto.utils import load_tf_names
from ctxcore.rnkdb import FeatherRankingDatabase as RankingDatabase
from pyscenic.utils import modules_from_adjacencies
from pyscenic.transform import module2features_auc1st_impl
from pyscenic.prune import load_motif_annotations, df2regulons
from pyscenic.aucell import create_rankings, enrichment

base_dir = "./results/scenic"
db_dir   = "./data/cistarget_db"
os.makedirs(base_dir, exist_ok=True)
os.makedirs(db_dir, exist_ok=True)

# ------------------------------------------------------------------------------
# Step 1: Download Human (hg38) cisTarget Databases & TF List if Missing
# ------------------------------------------------------------------------------
files_to_download = {
    "allTFs_hg38.txt": "https://resources.aertslab.org/cistarget/tf_lists/allTFs_hg38.txt",
    "motifs-v10nr_clust-nr.hgnc-m0.001-o0.0.tbl": "https://resources.aertslab.org/cistarget/motif2tf/motifs-v10nr_clust-nr.hgnc-m0.001-o0.0.tbl",
    "hg38_10kbp_up_10kbp_down_full_tx_v10_clust.genes_vs_motifs.rankings.feather": "https://resources.aertslab.org/cistarget/databases/homo_sapiens/hg38/refseq_r80/mc_v10_clust/gene_based/hg38_10kbp_up_10kbp_down_full_tx_v10_clust.genes_vs_motifs.rankings.feather",
}

for fname, url in files_to_download.items():
    dest = os.path.join(db_dir, fname)
    if not os.path.exists(dest) or os.path.getsize(dest) == 0:
        subprocess.run(["wget", "-q", "-O", dest, url], check=True)

loom_path       = os.path.join(base_dir, "integrated_at1_counts.loom")
tf_list_path    = os.path.join(db_dir, "allTFs_hg38.txt")
feather_db_path = os.path.join(db_dir, "hg38_10kbp_up_10kbp_down_full_tx_v10_clust.genes_vs_motifs.rankings.feather")
motif_tbl_path  = os.path.join(db_dir, "motifs-v10nr_clust-nr.hgnc-m0.001-o0.0.tbl")

adj_out = os.path.join(base_dir, "adjacencies.tsv")
reg_out = os.path.join(base_dir, "regulons.csv")
auc_out = os.path.join(base_dir, "auc_mtx.csv")

# ------------------------------------------------------------------------------
# Step 2: Build Loom File and Load Expression Matrix
# ------------------------------------------------------------------------------
if not os.path.exists(loom_path):
    mtx      = scipy.io.mmread(os.path.join(base_dir, "merged_counts.mtx")).tocsc()
    genes    = pd.read_csv(os.path.join(base_dir, "genes.txt"), header=None)[0].values
    barcodes = pd.read_csv(os.path.join(base_dir, "barcodes.txt"), header=None)[0].values
    lp.create(loom_path, mtx, {"Gene": np.array(genes, dtype=str)}, {"CellID": np.array(barcodes, dtype=str)})

with lp.connect(loom_path, mode="r", validate=False) as ds:
    ex_alv = pd.DataFrame(
        data=ds[:, :].T,
        index=ds.ca.CellID,
        columns=ds.ra.Gene,
    )

tf_names         = load_tf_names(tf_list_path)
gene_names       = list(ex_alv.columns)
tf_names_in_data = [tf for tf in tf_names if tf in gene_names]

# ------------------------------------------------------------------------------
# Step 3: TF-Target Co-Expression Inference (Pre-Binned LightGBM)
# ------------------------------------------------------------------------------
n_cores     = os.cpu_count() or 8
ex_np       = ex_alv.to_numpy(dtype=np.float32)
tf_indices  = np.array([gene_names.index(tf) for tf in tf_names_in_data])
tf_csc_full = sp.csc_matrix(ex_np[:, tf_indices])
tf_arr      = np.array(tf_names_in_data)
tf_to_col   = {tf: i for i, tf in enumerate(tf_names_in_data)}

lgb_params = {
    "objective": "regression",
    "metric": "l2",
    "learning_rate": 0.08,
    "num_leaves": 7,
    "max_bin": 63,
    "feature_fraction": 0.1,
    "bagging_fraction": 0.8,
    "bagging_freq": 1,
    "force_col_wise": True,
    "num_threads": n_cores,
    "seed": 42,
    "verbose": -1,
}
base_dataset = lgb.Dataset(tf_csc_full, free_raw_data=False, params=lgb_params)
base_dataset.construct()

n_cells_detected = np.sum(ex_np > 0, axis=0)
target_indices = [
    idx for idx, g in enumerate(gene_names)
    if (n_cells_detected[idx] >= 10 or g in tf_to_col)
]

edges_tf, edges_target, edges_imp = [], [], []
for target_idx in target_indices:
    target_gene = gene_names[target_idx]
    y = ex_np[:, target_idx]
    base_dataset.set_label(y)

    if target_gene in tf_to_col:
        run_params = dict(lgb_params)
        run_params["ignore_column"] = str(tf_to_col[target_gene])
    else:
        run_params = lgb_params

    booster = lgb.train(params=run_params, train_set=base_dataset, num_boost_round=100)
    imp = booster.feature_importance(importance_type="gain")
    nz = np.flatnonzero(imp > 0)
    if len(nz) > 0:
        edges_tf.append(tf_arr[nz])
        edges_target.append(np.full(len(nz), target_gene, dtype=object))
        edges_imp.append(imp[nz])

adjacencies = pd.DataFrame({
    "TF": np.concatenate(edges_tf),
    "target": np.concatenate(edges_target),
    "importance": np.concatenate(edges_imp),
}).sort_values(by="importance", ascending=False)
adjacencies.to_csv(adj_out, sep="\t", index=False)

# ------------------------------------------------------------------------------
# Step 4: cisTarget Motif Enrichment Pruning
# ------------------------------------------------------------------------------
def ensure_enrichment_multiindex(df: pd.DataFrame) -> pd.DataFrame:
    df_out = df.copy()
    if not isinstance(df_out.columns, pd.MultiIndex):
        df_out.columns = pd.MultiIndex.from_product([["Enrichment"], df_out.columns])
    return df_out


def extract_targets_from_any(obj):
    if obj is None:
        return []
    for attr in ("gene2weight", "genes2weights"):
        g2w = getattr(obj, attr, None)
        if isinstance(g2w, dict) and len(g2w) > 0:
            return [(g, float(w)) for g, w in g2w.items()]
    genes = getattr(obj, "genes", None)
    if genes is not None and len(genes) > 0:
        return [(g, 1.0) for g in genes]
    if isinstance(obj, dict) and len(obj) > 0:
        return [(g, float(w)) for g, w in obj.items()]
    return []


def extract_complete_motif_df(res_tuple, fallback_mod=None):
    df_feat = res_tuple[0]
    if not isinstance(df_feat, pd.DataFrame) or df_feat.empty:
        return None
    targets = []
    for elem in res_tuple[1:]:
        targets = extract_targets_from_any(elem)
        if len(targets) > 0:
            break
    if len(targets) == 0 and fallback_mod is not None:
        targets = extract_targets_from_any(fallback_mod)
    if len(targets) == 0:
        return None

    df_copy = ensure_enrichment_multiindex(df_feat)
    df_copy[("Enrichment", "TargetGenes")] = [targets] * len(df_copy)
    return df_copy


db = RankingDatabase(fname=feather_db_path, name="hg38_10kb")
df_motif_annotations = load_motif_annotations(
    motif_tbl_path,
    motif_similarity_fdr=0.001,
    orthologous_identity_threshold=0.0,
)
modules = list(modules_from_adjacencies(adjacencies, ex_alv))

valid_dfs = []
for mod in modules:
    res = module2features_auc1st_impl(
        db=db,
        module=mod,
        motif_annotations=df_motif_annotations,
        rank_threshold=5000,
        auc_threshold=0.05,
        nes_threshold=3.0,
        filter_for_annotation=True,
    )
    df_complete = extract_complete_motif_df(res, fallback_mod=mod) if isinstance(res, tuple) else res
    if isinstance(df_complete, pd.DataFrame) and not df_complete.empty:
        valid_dfs.append(df_complete)

df_motifs = pd.concat(valid_dfs, axis=0)
df_motifs = ensure_enrichment_multiindex(df_motifs)
regulons  = df2regulons(df_motifs)
df_motifs.to_csv(reg_out)

# ------------------------------------------------------------------------------
# Step 5: Single-Cell Regulon Activity Scoring (AUCell)
# ------------------------------------------------------------------------------
rnk_mtx   = create_rankings(ex_alv, seed=42)
cell_ids  = rnk_mtx.index.tolist()
reg_names = [r.name for r in regulons]
auc_arr   = np.zeros((len(cell_ids), len(reg_names)), dtype=np.float64)

for j, reg in enumerate(regulons):
    res_reg = enrichment(rnk_mtx, reg, auc_threshold=0.05)
    auc_arr[:, j] = res_reg["AUC"].to_numpy()

auc_mtx = pd.DataFrame(auc_arr, index=cell_ids, columns=reg_names)
auc_mtx.index.name = "Cell"
auc_mtx.to_csv(auc_out)

# ------------------------------------------------------------------------------
# Step 6: Extract Verified cisTarget Edges for 7 Master TFs
# ------------------------------------------------------------------------------
core_7_tfs = {"TP63", "TP53", "ETS1", "SOX4", "TEAD1", "TEAD3", "NKX2-1"}

edge_records = []
for reg in regulons:
    tf_clean = reg.name.replace("(+)", "").replace("(-)", "")
    if tf_clean in core_7_tfs:
        for target_gene, weight in reg.gene2weight.items():
            edge_records.append({
                "TF": tf_clean,
                "Regulon": reg.name,
                "target": target_gene,
                "weight": float(weight),
            })

edges_df = pd.DataFrame(edge_records)
edges_df = (
    edges_df.groupby(["TF", "Regulon", "target"], as_index=False)["weight"]
    .max()
    .sort_values(["TF", "weight"], ascending=[True, False])
)

edges_df.to_csv(os.path.join(base_dir, "fig4b_7TF_all_verified_edges.csv"), index=False)
