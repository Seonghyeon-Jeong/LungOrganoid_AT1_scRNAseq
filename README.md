# LungOrganoid_AT1_scRNAseq

**Code repository accompanying the manuscript:**  
> *"TEAD1/3–NKX2-1 Uncoupling Underlies Alveolar Type 1 Maturation Arrest in Static Lung Organoids"*

## Overview

This repository provides the reproducible R and Python pipelines used to investigate microenvironment- and mechanotransduction-driven lineage states, dual-atlas label harmonization (HLOCA–HLCA), and single-cell gene regulatory networks (GRNs) in adult stem cell-derived human lung organoids (GEO: `GSE280502`).

### Data Availability

- **Raw Sequencing Data:** NCBI Gene Expression Omnibus under accession **GSE280502** (donors: `N2 (R1)`, `N3 (R2)`; conditions: `O1`, `O2`, `EX`, `ALIEX`).
- **External References & Databases:**
  - Human Lung Organoid Cell Atlas (HLOCA) and Human Lung Cell Atlas (HLCA) reference datasets retrieved from CELLxGENE Census (`.h5ad`).
  - Human (`hg38`) `cisTarget` motif rankings (`.feather`), motif annotation table (`.tbl`), and TF list (`allTFs_hg38.txt`).
- **Processed Atlas & pySCENIC Outputs (Zenodo):**
  - Link: [10.5281/zenodo.24767189](https://doi.org/10.5281/zenodo.24767189)
  - `Human_Lung_Mechanotransduction_Atlas.rds` (final annotated Seurat object with AT1 subgroups, cell cycle phases, CytoTRACE scores, and module scores)
  - `auc_mtx.csv` (single-cell AUCell regulon activity matrix)
  - `regulons.csv` (`cisTarget`-pruned regulon table)

### Reproducibility Note
Stochastic steps in upstream preprocessing (`01_qc_and_preprocessing.R`), CytoTRACE scoring (`07_cytotrace_scoring.R`), and module scoring (`08_mechanotransduction_scoring_and_log2fc.R`) were executed without fixed random seeds during the original analysis, and the scripts are preserved exactly as run. Minor run-to-run numerical variations may therefore occur upon re-execution, though all downstream biological conclusions remain invariant. To ensure exact numerical reproducibility of every figure and table in the manuscript, the finalized Seurat object (`Human_Lung_Mechanotransduction_Atlas.rds`) and pySCENIC outputs (`auc_mtx.csv`, `regulons.csv`) are permanently archived on Zenodo (link above).

### Pipeline Overview (`01` – `09c`)

Run scripts sequentially from the repository root directory:

| Order | Script | Language | Purpose | Key Output |
| :--- | :--- | :--- | :--- | :--- |
| `01` | `01_qc_and_preprocessing.R` | R | Ambient RNA correction, doublet removal, and QC filtering | QC-filtered objects |
| `02` | `02_integration_and_clustering.R` | R | `SCTransform` v2 normalization, integration, clustering, and UMAP | `Human_Lung_Integrated_Atlas.rds` |
| `03` | `03_reference_atlas_sampling.py` | Python | Stratified subsampling of HLOCA and HLCA reference atlases | `HLOCA_sampled.h5ad`, `HLCA_sampled.h5ad` |
| `04a` | `04a_reference_rds_serialization.py` | Python | Gene symbol formatting and `.h5ad` to `.rds` serialization via `rpy2` | `HLOCA_sampled.rds`, `HLCA_sampled.rds` |
| `04b` | `04b_dual_reference_annotation.R` | R | Dual-reference anchor transfer (`pred_hloca`, `pred_hlca`, scores, margins) | `Human_Lung_Annotated_Atlas.rds` |
| `05` | `05_consensus_lineage_annotation.R` | R | `12 x 6` lineage concordance matrix and hierarchical confidence/margin gating | `Human_Lung_Final_Annotated_Atlas.rds` |
| `06` | `06_at1_subtyping_and_cell_cycle.R` | R | Hierarchical axis-projection subtyping of AT1 (`Group 1`–`4`) & cell cycle scoring | `Human_Lung_AT1_Subgroups_Atlas.rds` |
| `07` | `07_cytotrace_scoring.R` | R | Differentiation potential (`CytoTRACE`) score inference | `Human_Lung_CytoTRACE_Atlas.rds` |
| `08` | `08_mechanotransduction_scoring_and_log2fc.R` | R | MSigDB signature module scoring & `log2FC` vs. HLCA in vivo AT1 baseline | `Human_Lung_Mechanotransduction_Atlas.rds`, `AT1_Subgroups_vs_HLCA_Log2FC.csv` |
| `09a` | `09a_scenic_stratified.R` | R | Cap-1,000 stratified sampling of alveolar lineages (HLCA + Query) | `merged_counts.mtx`, `genes.txt`, `barcodes.txt`, `cell_metadata.csv` |
| `09b` | `09b_pyscenic_grn_inference.py` | Python | Co-expression inference, `cisTarget` pruning, AUCell scoring, and 7-TF edge export | `adjacencies.tsv`, `regulons.csv`, `auc_mtx.csv`, `fig4b_7TF_all_verified_edges.csv` |
| `09c` | `09c_regulon_activity_and_network_analysis.R` | R | Regulon & target gene `log2FC` vs. HLCA AT1 and network state/edge classification | `GRN_Regulon_Log2FC.csv`, `GRN_Target_Genes_Log2FC.csv`, `GRN_Network_Nodes.csv`, `GRN_Network_Edges.csv` |

### Metadata Dictionary (`Human_Lung_Mechanotransduction_Atlas.rds`)

- **Sample & QC:** `orig.ident` (sample replicate ID, e.g., `O1_R1`), `donor` (`N2`, `N3`), `condition` (`O1`, `O2`, `EX`, `ALIEX`), `nCount_RNA`, `nFeature_RNA`, `percent.mt`, `novelty_score`, `nCount_SCT`, `nFeature_SCT`.
- **Clustering & Cell Cycle:** `seurat_clusters`, `RNA_snn_res.0.5`, `integrated_snn_res.0.5`, `S.Score`, `G2M.Score`, `Phase` (`G1`, `S`, `G2M`).
- **Dual-Reference & Final Lineage:** `pred_hloca`, `score_hloca`, `margin_hloca`, `pred_hlca`, `score_hlca`, `margin_hlca`, `concordance_group` (`O`, `△`, `X`), `pred_final`, `rescue_flag`.
- **AT1 Subgroups, CytoTRACE & Module Scores:** `at1_4groups` (`Group 1`–`4`, `Other`), `CytoTRACE`, `Score_Mechanotransduction`, `Score_Adhesion`, `Score_Junction`.

### Environment & Dependencies

Analyses were executed in Google Colab (R `v4.6` and Python `v3.13` runtimes). While minor dependency versions may vary with upstream Colab updates, compatibility patches for NumPy 2.x were applied where required for `pyscenic` / `ctxcore` workflows. Key tested versions are noted below:

- **R (`v4.6`):** `Seurat` (v5.5.1), `glmGamPoi` (v1.24.0), `Matrix`, `dplyr`, `tibble`, `readr`, `CytoTRACE` (v0.3.3), `msigdbr` (v26.1.1) (plus `SoupX` (v1.6.2), `scDblFinder` (v1.27.6), and `SingleCellExperiment` (v1.34.0) for upstream QC in `01`).
- **Python (`v3.13`):** `pyscenic` (v0.12.1), `numpy` (v2.4.6), `pandas`, `scipy`, `anndata`, `loompy`, `lightgbm`, `arboreto`, `ctxcore`, `umap-learn` (plus `rpy2` for `.rds` serialization in `04a`).

- **Expected Input Paths (when running from raw files):** Place extracted GEO `GSE280502` matrices (`*_barcodes.tsv`, `*_features.tsv`, `*_matrix.mtx`) in `./data/GSE280502_RAW/` and downloaded CELLxGENE reference files (`HLOCA_reference.h5ad`, `HLCA_reference.h5ad`) in `./data/reference/`. Human `cisTarget` databases are automatically downloaded to `./data/cistarget_db/` in `09b`.
