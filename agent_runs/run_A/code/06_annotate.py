# Step 4b: assign cell-type labels to Leiden 0.5 clusters from the marker table (05), flag doublet-like clusters,
# and check for dopaminergic neurons (TH/SLC6A3/SLC18A2) inside the neuronal compartment.
import scanpy as sc, pandas as pd, numpy as np, matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
FIG = "/home/claude/agent_runs/run_A/figures/"; TAB = "/home/claude/agent_runs/run_A/tables/"
ad = sc.read_h5ad("/home/claude/agent_runs/run_A/processed.h5ad")
lab = {"0":"Oligodendrocytes","1":"Oligodendrocytes","6":"Oligodendrocytes",
 "2":"Neurons","4":"Neurons","14":"Neurons","16":"Neurons",
 "3":"Doublet-like (neuron+oligo)","7":"Doublet-like (oligo+astro)","15":"Doublet-like (oligo+microglia)",
 "5":"Microglia","8":"OPCs","9":"Astrocytes","10":"Endothelial cells","11":"T cells",
 "12":"Pericytes/VLMC","13":"Ependymal cells"}
ad.obs["cell_type"] = ad.obs["leiden_0.5"].astype(str).map(lab).astype("category")
assert ad.obs.cell_type.notna().all()
# neuronal subtypes from expression (for description only)
neu = ad[ad.obs.cell_type == "Neurons"]
def frac(g): return float((neu[:, g].X > 0).mean())
for g in ["TH","SLC6A3","SLC18A2","DDC","GAD2","SLC17A6","SLC17A7"]: print(f"neurons expressing {g}: {frac(g):.3f}")
da = ((ad[:, "TH"].X.toarray().ravel() > 0) & (ad[:, "SLC6A3"].X.toarray().ravel() > 0))
ad.obs["TH_SLC6A3_pos"] = da
print("TH+SLC6A3+ nuclei by cell type:\n", ad.obs.groupby("cell_type").TH_SLC6A3_pos.sum())
print("TH+SLC6A3+ nuclei by donor:\n", ad.obs.groupby("donor").TH_SLC6A3_pos.sum())
ct = pd.crosstab(ad.obs.cell_type, ad.obs.donor); ct["total"] = ct.sum(1); print(ct.to_string())
ct.to_csv(TAB + "06_cell_type_counts_per_donor.csv")
prop = pd.crosstab(ad.obs.donor, ad.obs.cell_type, normalize="index")
prop.round(4).to_csv(TAB + "06_cell_type_proportions_per_donor.csv")
fig, axs = plt.subplots(1, 2, figsize=(15, 5.5))
sc.pl.umap(ad, color="cell_type", ax=axs[0], show=False, s=3, title="Cell types")
sc.pl.umap(ad, color="condition", ax=axs[1], show=False, s=3, title="Condition")
plt.tight_layout(); plt.savefig(FIG + "06_umap_cell_types_condition.png", dpi=110)
mk = {"Oligo":["MOBP","PLP1"],"OPC":["PDGFRA","VCAN"],"Astro":["AQP4","GFAP"],"Micro":["CSF1R","P2RY12"],
      "Neuron":["RBFOX3","SYT1","GAD2","SLC17A6","TH","SLC6A3"],"Endo":["CLDN5","FLT1"],"Peri/VLMC":["PDGFRB","DCN"],
      "T":["CD3E","SKAP1"],"Epend":["CFAP299","FOXJ1"]}
sc.pl.dotplot(ad, mk, groupby="cell_type", standard_scale="var", show=False)
plt.savefig(FIG + "06_marker_dotplot_cell_types.png", dpi=110, bbox_inches="tight")
ad.write_h5ad("/home/claude/agent_runs/run_A/annotated.h5ad")
