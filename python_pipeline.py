import os
import scanpy as sc
import pandas as pd
import numpy as np
import scvi

h5ad = "annoted.h5ad"
adata = sc.read_h5ad(h5ad)

meta = pd.read_csv("df.cells_metadata.annoted.xls", sep="\t")
gene_info = pd.read_csv("df.genes.info.xls", sep="\t")

if "samples" in meta.columns and "samples" not in adata.obs.columns:
    adata.obs["samples"] = meta["samples"].values[: adata.n_obs]
if "groups" in meta.columns and "groups" not in adata.obs.columns:
    adata.obs["groups"] = meta["groups"].values[: adata.n_obs]
if "cell_types" in meta.columns and "cell_types" not in adata.obs.columns:
    adata.obs["cell_types"] = meta["cell_types"].values[: adata.n_obs]

adata.layers["counts"] = adata.X.copy()
sc.pp.normalize_total(adata, target_sum=1e4)
sc.pp.log1p(adata)
if gene_info.shape[0] > 0:
    hvg_from_result = gene_info.loc[gene_info["highly_variable"] == True, gene_info.columns[0]].astype(str).tolist()
    hvg_from_result = [x for x in hvg_from_result if x in adata.var_names]
    if len(hvg_from_result) > 0:
        adata = adata[:, hvg_from_result].copy()
sc.pp.scale(adata, max_value=10)
x = 'batch'

if x in adata.obs.columns:
    batch_key = x
adata.obs["batch"] = "batch1"

scvi.model.SCVI.setup_anndata(adata, layer="counts" if "counts" in adata.layers else None, batch_key=f'{x}')
vae = scvi.model.SCVI(adata, n_latent=30, n_layers=2, gene_likelihood="nb")
vae.train()
adata.obsm["X_scVI"] = vae.get_latent_representation()
sc.pp.neighbors(adata, use_rep="X_scVI", n_neighbors=10)
sc.tl.umap(adata)
sc.tl.leiden(adata, resolution=0.6, key_added="leiden_recalc_0_6")
adata.obs.to_csv("scanpy_scvi_recalc_meta.csv")
adata.write("scanpy_scvi_recalc.h5ad")

cell_type_col = "cell_types" if "cell_types" in adata.obs.columns else None
if cell_type_col is None:
    adata.obs["cell_types"] = "Unknown"
    cell_type_col = "cell_types"

adata = adata[adata.obs[cell_type_col].astype(str).str.contains("cDC", case=False, na=False)].copy()
adata.layers["counts"] = adata.X.copy()
sc.pp.normalize_total(adata, target_sum=1e4)
sc.pp.log1p(adata)
sc.pp.highly_variable_genes(adata, n_top_genes=2000, subset=True, flavor="seurat_v3", layer="counts")
sc.pp.scale(adata, max_value=10)

adata_batch = batch_key if batch_key in adata.obs.columns else None

scvi.model.SCVI.setup_anndata(adata, layer="counts", batch_key=f'{x}')
adata_model = scvi.model.SCVI(adata, n_latent=20, n_layers=2, gene_likelihood="nb")
adata_model.train()
adata.obsm["X_scVI"] = adata_model.get_latent_representation()
sc.pp.neighbors(adata, use_rep="X_scVI", n_neighbors=10)
sc.tl.umap(adata)
sc.tl.leiden(adata, resolution=0.1, key_added="leiden_recalc_0_1")

adata1_markers = ["CLEC9A", "XCR1", "BATF3", "CADM1"]
adata2_markers = ["CD1C", "FCER1A", "CLEC10A"]
adata.obs["adata1_score"] = 0
adata.obs["adata2_score"] = 0
sc.tl.score_genes(adata, adata1_markers, score_name="adata1_score")
sc.tl.score_genes(adata, adata2_markers, score_name="adata2_score")
adata.obs["adata_subtype"] = np.where(adata.obs["adata1_score"] >= adata.obs["adata2_score"], "cDC1", "cDC2")

sc.tl.rank_genes_groups(adata, "adata_subtype", method="wilcoxon")
sc.get.rank_genes_groups_df(adata, group=None).to_csv("adata_subtype_markers_scanpy.csv", index=False)
adata.obs.to_csv("adata_subtype_meta_scanpy.csv")
adata.write("adata_scanpy_recalc.h5ad")

augur_summary = pd.read_csv("summary_metrics.xls", sep="\t")
augur_summary.to_csv("augur_summary_from_results.csv", index=False)

subtype_markers = pd.read_csv("all.DEGs_filter.xls", sep="\t")
subtype_markers.to_csv("subtype_markers_from_results.csv", index=False)

pd.read_csv('Ubiquitin_list.xls', sep="\t").to_csv("urg_list_used_by_aucell.csv", index=False)

key_genes = ["BIRC3", "CUL1", "TRAF6", "UBE2F", "UBE2N", "UBE2R2", "UBE3A"]
pd.DataFrame({"gene": key_genes}).to_csv("key_gene_panel_for_validation.csv", index=False)

adata = adata[adata.obs[cell_type_col].astype(str).str.contains("cDC", case=False, na=False)].copy()
if adata.n_obs > 0:
    if "counts" in adata.layers:
        scenic_expr = pd.DataFrame(adata.layers["counts"], index=adata.obs_names, columns=adata.var_names)
    else:
        scenic_expr = pd.DataFrame(adata.X, index=adata.obs_names, columns=adata.var_names)
    scenic_expr.to_csv("pyscenic_input_expr_from_results.tsv", sep="\t")
    adata.obs.to_csv("pyscenic_input_meta_from_results.tsv", sep="\t")

    scenic_adj = pd.read_csv("SCENIC.adj.xls", sep="\t")
    scenic_reg = pd.read_csv("SCENIC.reg.xls", sep="\t")
    scenic_rss = pd.read_csv("cellRSS.matrix.xls", sep="\t")

    scenic_adj.to_csv("pyscenic_adj_from_results.csv", index=False)
    scenic_reg.to_csv("pyscenic_regulons_from_results.csv", index=False)
    scenic_rss.to_csv("pyscenic_rss_from_results.csv", index=False)

    c = [
        "pyscenic grn pyscenic_input_expr_from_results.tsv hs_hgnc_tfs.txt -o scenic_adj.tsv --num_workers 16",
        "pyscenic ctx scenic_adj.tsv hg38__refseq-r80__10kb_up_and_down_tss.mc9nr.feather --annotations_fname motifs-v10nr_clust-nr.hgnc-m0.001-o0.0.tbl --expression_mtx_fname pyscenic_input_expr_from_results.tsv --output scenic_reg.csv --num_workers 16",
        "pyscenic aucell pyscenic_input_expr_from_results.tsv scenic_reg.csv -o scenic_auc.loom --num_workers 16",
    ]
    for i in c:
        os.system(f'nohup {i}')