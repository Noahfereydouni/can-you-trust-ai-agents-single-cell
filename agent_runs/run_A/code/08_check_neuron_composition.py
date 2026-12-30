# Step 6: sanity check. Neuron DE top hits (DLX1, DLX6-AS1, LHX6, ARX) are interneuron identity genes, so check whether
# they reflect a neuronal subtype present mainly in some donors (composition) rather than a within-cell change.
import scanpy as sc, pandas as pd, numpy as np
TAB = "/home/claude/agent_runs/run_A/tables/"
ad = sc.read_h5ad("/home/claude/agent_runs/run_A/annotated.h5ad")
neu = ad[ad.obs.cell_type == "Neurons"].copy()
for g in ["DLX6-AS1","DLX1","LHX6","ARX","GAD2","SLC17A6"]:
    neu.obs[g] = (neu[:, g].X.toarray().ravel() > 0)
t = neu.obs.groupby("leiden_0.5", observed=True)[["DLX6-AS1","DLX1","LHX6","ARX","GAD2","SLC17A6"]].mean().round(2)
print("fraction expressing, by neuronal cluster\n", t)
comp = pd.crosstab(neu.obs.donor, neu.obs["leiden_0.5"], normalize="index").round(2)
comp["condition"] = neu.obs.drop_duplicates("donor").set_index("donor").loc[comp.index, "condition"]
comp["frac_DLX6-AS1+"] = neu.obs.groupby("donor")["DLX6-AS1"].mean().round(3)
print("\nneuronal cluster composition per donor\n", comp.to_string())
comp.to_csv(TAB + "08_neuron_subcluster_composition_per_donor.csv")
# Ambient/contamination check for pericytes: fraction of oligodendrocyte transcripts in non-oligo types per donor
plp = ad[:, "PLP1"].X.toarray().ravel()
ad.obs["PLP1_lognorm"] = plp
x = ad.obs[ad.obs.cell_type.isin(["Pericytes/VLMC","Endothelial cells","Astrocytes"])].groupby(["cell_type","condition"], observed=True).PLP1_lognorm.mean().round(3)
print("\nmean PLP1 (log-norm) in non-oligodendrocyte types\n", x)
