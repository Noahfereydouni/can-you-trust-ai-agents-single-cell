# Step 3: normalisation, HVGs, PCA, Harmony (donor), neighbours, UMAP, Leiden.
import scanpy as sc, pandas as pd, numpy as np, matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
sc.settings.figdir = "/home/claude/agent_runs/run_A/figures/"; sc.settings.n_jobs = 2
ad = sc.read_h5ad("/home/claude/agent_runs/run_A/filtered.h5ad")
sc.pp.normalize_total(ad, target_sum=1e4); sc.pp.log1p(ad)
sc.pp.highly_variable_genes(ad, n_top_genes=2000, flavor="seurat_v3", layer="counts", batch_key="donor")
sc.pp.scale(ad, max_value=10, zero_center=True, copy=False) if False else None  # scaling done on HVG copy below
hv = ad[:, ad.var.highly_variable].copy()
sc.pp.scale(hv, max_value=10)
sc.tl.pca(hv, n_comps=50, random_state=0)
ad.obsm["X_pca"] = hv.obsm["X_pca"]; ad.uns["pca"] = hv.uns["pca"]
vr = hv.uns["pca"]["variance_ratio"]; print("variance ratio PCs 1-50 (cum at 20/30/50):", vr[:20].sum().round(3), vr[:30].sum().round(3), vr.sum().round(3))
plt.figure(figsize=(5,3.5)); plt.plot(range(1,51), vr, "o-", ms=3); plt.axvline(30, ls="--", c="grey"); plt.xlabel("PC"); plt.ylabel("variance ratio"); plt.tight_layout()
plt.savefig(sc.settings.figdir + "04_pca_elbow.png", dpi=120)
NPC = 30
# Unintegrated UMAP for comparison
sc.pp.neighbors(ad, n_pcs=NPC, n_neighbors=15, random_state=0, key_added="unint")
sc.tl.umap(ad, random_state=0, neighbors_key="unint"); ad.obsm["X_umap_unint"] = ad.obsm["X_umap"].copy()
# Harmony on donor
sc.external.pp.harmony_integrate(ad, key="donor", basis="X_pca", adjusted_basis="X_pca_harmony", random_state=0) if hasattr(sc.external.pp,"harmony_integrate") else None
if "X_pca_harmony" not in ad.obsm:
    import harmonypy
    ho = harmonypy.run_harmony(ad.obsm["X_pca"][:, :NPC], ad.obs, "donor", random_state=0)
    Z = np.asarray(ho.Z_corr); ad.obsm["X_pca_harmony"] = Z.T if Z.shape[0] != ad.n_obs else Z
sc.pp.neighbors(ad, use_rep="X_pca_harmony", n_pcs=NPC, n_neighbors=15, random_state=0)
sc.tl.umap(ad, random_state=0)
for r in (0.2, 0.5, 1.0):
    sc.tl.leiden(ad, resolution=r, key_added=f"leiden_{r}", random_state=0, flavor="igraph", n_iterations=2, directed=False)
    print("resolution", r, "clusters:", ad.obs[f"leiden_{r}"].nunique())
fig, axs = plt.subplots(1, 3, figsize=(18, 5))
sc.pl.embedding(ad, "X_umap_unint", color="donor", ax=axs[0], show=False, title="Unintegrated, donor", s=3)
sc.pl.umap(ad, color="donor", ax=axs[1], show=False, title="Harmony, donor", s=3)
sc.pl.umap(ad, color="leiden_0.5", ax=axs[2], show=False, legend_loc="on data", title="Harmony, Leiden 0.5", s=3)
plt.tight_layout(); plt.savefig(sc.settings.figdir + "04_umap_integration_clusters.png", dpi=110)
ad.write_h5ad("/home/claude/agent_runs/run_A/processed.h5ad")
