# Step 2b: filtering. Data already pre-filtered upstream (min 954 genes/nucleus, MT and RP genes absent),
# so the remaining tasks are: (i) remove outlier-high nuclei per donor (likely multiplets), (ii) Scrublet doublets per donor,
# (iii) drop genes seen in <3 nuclei.
import scanpy as sc, pandas as pd, numpy as np
ad = sc.read_h5ad("/home/claude/agent_runs/run_A/raw.h5ad")
sc.pp.calculate_qc_metrics(ad, percent_top=None, inplace=True, log1p=True)
n0 = ad.n_obs
def mad_hi(x, n=5):  # upper outlier on log scale, per donor
    med = np.median(x); mad = np.median(np.abs(x - med)) * 1.4826
    return x > med + n * mad
ad.obs["outlier_hi"] = False
for d, idx in ad.obs.groupby("donor").groups.items():
    o = ad.obs.loc[idx]
    ad.obs.loc[idx, "outlier_hi"] = mad_hi(o.log1p_total_counts.values) | mad_hi(o.log1p_n_genes_by_counts.values)
print("high outliers (5 MAD, per donor):", int(ad.obs.outlier_hi.sum()))
# Scrublet per donor (each donor = one capture), expected doublet rate left at default 0.06
sc.pp.scrublet(ad, batch_key="donor", random_state=0)
print("scrublet predicted doublets:", int(ad.obs.predicted_doublet.sum()))
tab = ad.obs.groupby("donor").agg(n=("donor","size"), outlier=("outlier_hi","sum"), doublet=("predicted_doublet","sum"))
keep = (~ad.obs.outlier_hi) & (~ad.obs.predicted_doublet.astype(bool))
tab["kept"] = keep.groupby(ad.obs.donor).sum()
print(tab); tab.to_csv("/home/claude/agent_runs/run_A/tables/03_qc_filter_per_donor.csv")
ad = ad[keep].copy()
sc.pp.filter_genes(ad, min_cells=3)
print(f"nuclei {n0} -> {ad.n_obs}; genes -> {ad.n_vars}")
ad.layers["counts"] = ad.X.copy()
ad.write_h5ad("/home/claude/agent_runs/run_A/filtered.h5ad")
