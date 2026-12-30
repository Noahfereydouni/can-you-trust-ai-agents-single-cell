# Step 4a: marker expression per Leiden (res 0.5) cluster, to annotate cell types.
import scanpy as sc, pandas as pd, numpy as np, matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
FIG = "/home/claude/agent_runs/run_A/figures/"; TAB = "/home/claude/agent_runs/run_A/tables/"
ad = sc.read_h5ad("/home/claude/agent_runs/run_A/processed.h5ad")
markers = {"Oligodendrocyte": ["MOBP","PLP1","MBP","ST18"], "OPC": ["PDGFRA","VCAN","OLIG1"],
 "Astrocyte": ["AQP4","GFAP","SLC1A2","GJA1"], "Microglia": ["CSF1R","P2RY12","CD74","C3"],
 "Neuron": ["RBFOX3","SNAP25","SYT1"], "DA neuron": ["TH","SLC6A3","SLC18A2","KCNJ6"],
 "GABAergic": ["GAD1","GAD2"], "Glutamatergic": ["SLC17A6","SLC17A7"],
 "Endothelial": ["CLDN5","FLT1","VWF"], "Pericyte": ["PDGFRB","RGS5"], "Fibroblast/VLMC": ["DCN","COL1A2"],
 "T cell": ["CD3E","PTPRC","SKAP1"], "Ependymal": ["FOXJ1","CFAP299"]}
mk = {k: [g for g in v if g in ad.var_names] for k, v in markers.items()}
print("missing markers:", {k: [g for g in v if g not in ad.var_names] for k, v in markers.items() if set(v)-set(mk[k])})
sc.pl.dotplot(ad, mk, groupby="leiden_0.5", standard_scale="var", show=False)
plt.savefig(FIG + "05_marker_dotplot_leiden05.png", dpi=110, bbox_inches="tight")
sc.tl.rank_genes_groups(ad, "leiden_0.5", method="wilcoxon", n_genes=15)
top = pd.DataFrame(ad.uns["rank_genes_groups"]["names"]).head(10)
pd.set_option("display.width", 250); print(top.T.to_string())
top.to_csv(TAB + "05_top10_cluster_markers_leiden05.csv")
# mean marker expression per cluster (log-normalised)
allg = sum(mk.values(), [])
m = pd.DataFrame(ad[:, allg].X.toarray(), columns=allg).groupby(ad.obs["leiden_0.5"].values).mean().round(2)
print(m.to_string())
print(ad.obs.groupby("leiden_0.5").agg(n=("donor","size"), ndonor=("donor","nunique"), median_genes=("n_genes_by_counts","median"), doublet_score=("doublet_score","mean")).round(2))
print(pd.crosstab(ad.obs["leiden_0.5"], ad.obs.donor).to_string())
