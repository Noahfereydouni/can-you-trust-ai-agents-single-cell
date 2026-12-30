# Step 2a: explore QC distributions per donor before choosing thresholds.
import scanpy as sc, pandas as pd, numpy as np, matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
ad = sc.read_h5ad("/home/claude/agent_runs/run_A/raw.h5ad")
ad.var["ribo"] = ad.var_names.str.match(r"^RP[SL][0-9]")
sc.pp.calculate_qc_metrics(ad, qc_vars=["ribo"], percent_top=None, inplace=True, log1p=False)
print("ribo genes:", ad.var.ribo.sum())
d = ad.obs
print(d[["total_counts","n_genes_by_counts","pct_counts_ribo"]].describe(percentiles=[.01,.05,.5,.95,.99]).round(1))
print(d.groupby("donor")[["total_counts","n_genes_by_counts"]].median().round(0))
print("genes detected in <3 cells:", int((ad.var.n_cells_by_counts < 3).sum()))
fig, axs = plt.subplots(1, 3, figsize=(15, 4))
for ax, col in zip(axs, ["total_counts", "n_genes_by_counts", "pct_counts_ribo"]):
    data = [np.log10(d.loc[d.donor==k, col]+1) if col!="pct_counts_ribo" else d.loc[d.donor==k, col] for k in sorted(d.donor.unique())]
    ax.violinplot(data, showmedians=True); ax.set_xticks(range(1, len(data)+1)); ax.set_xticklabels(sorted(d.donor.unique()), rotation=90)
    ax.set_title(col + (" (log10)" if col!="pct_counts_ribo" else " (%)"))
plt.tight_layout(); plt.savefig("/home/claude/agent_runs/run_A/figures/02_qc_violin_per_donor.png", dpi=120)
plt.figure(figsize=(5,4)); plt.scatter(d.total_counts, d.n_genes_by_counts, s=1, alpha=.3); plt.xscale("log"); plt.yscale("log")
plt.xlabel("UMIs per nucleus"); plt.ylabel("genes per nucleus"); plt.tight_layout()
plt.savefig("/home/claude/agent_runs/run_A/figures/02_qc_counts_vs_genes.png", dpi=120)
