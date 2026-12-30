# Step 5: PD vs Control differential expression within each major cell type.
# Donor is the unit of replication -> pseudobulk (sum raw counts per donor x cell type) + DESeq2 (PyDESeq2), design ~ condition.
import scanpy as sc, pandas as pd, numpy as np, matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
from pydeseq2.dds import DeseqDataSet
from pydeseq2.ds import DeseqStats
from pydeseq2.default_inference import DefaultInference
FIG = "/home/claude/agent_runs/run_A/figures/"; TAB = "/home/claude/agent_runs/run_A/tables/"
MIN_CELLS, MIN_DONORS = 10, 3
ad = sc.read_h5ad("/home/claude/agent_runs/run_A/annotated.h5ad")
types = ["Oligodendrocytes","Astrocytes","Microglia","OPCs","Neurons","Endothelial cells","Pericytes/VLMC","Ependymal cells","T cells"]
summary = []
inf = DefaultInference(n_cpus=2)
for ct in types:
    sub = ad[ad.obs.cell_type == ct]
    n = sub.obs.donor.value_counts()
    donors = n[n >= MIN_CELLS].index.tolist()
    meta = sub.obs.drop_duplicates("donor").set_index("donor").loc[donors, ["condition"]]
    ng = meta.condition.value_counts()
    if ng.get("PD", 0) < MIN_DONORS or ng.get("Control", 0) < MIN_DONORS:
        print(f"{ct}: skipped, donors with >= {MIN_CELLS} nuclei per group: {ng.to_dict()}")
        summary.append(dict(cell_type=ct, tested=False, n_PD=ng.get("PD",0), n_Control=ng.get("Control",0))); continue
    pb = pd.DataFrame({d: np.asarray(sub[sub.obs.donor == d].layers["counts"].sum(0)).ravel() for d in donors},
                      index=sub.var_names).T.round().astype(int)
    # gene filter: >= 10 counts in at least as many donors as the smaller group
    keep = (pb >= 10).sum(0) >= ng.min()
    pb = pb.loc[:, keep]
    meta["condition"] = pd.Categorical(meta.condition, categories=["Control","PD"])
    dds = DeseqDataSet(counts=pb, metadata=meta, design="~condition", refit_cooks=True, inference=inf, quiet=True)
    dds.deseq2()
    st = DeseqStats(dds, contrast=["condition","PD","Control"], inference=inf, quiet=True); st.summary()
    res = st.results_df.sort_values("pvalue")
    res["n_nuclei_total"] = int(n[donors].sum())
    fn = ct.replace("/","_").replace(" ","_")
    res.to_csv(TAB + f"07_DE_{fn}.csv")
    sig = res[(res.padj < 0.05)]
    print(f"{ct}: donors PD={ng['PD']} C={ng['Control']}, nuclei={int(n[donors].sum())}, genes tested={pb.shape[1]}, padj<0.05: {len(sig)} (up {int((sig.log2FoldChange>0).sum())}, down {int((sig.log2FoldChange<0).sum())})")
    print("   top:", ", ".join(f"{g}({r.log2FoldChange:+.2f},{r.padj:.1e})" for g, r in res.head(8).iterrows()))
    summary.append(dict(cell_type=ct, tested=True, n_PD=ng["PD"], n_Control=ng["Control"], nuclei=int(n[donors].sum()),
                        genes_tested=pb.shape[1], padj05=len(sig), up=int((sig.log2FoldChange>0).sum()), down=int((sig.log2FoldChange<0).sum()),
                        padj05_absLFC1=int(((sig.log2FoldChange.abs()>1)).sum())))
    plt.figure(figsize=(4.5,4)); r = res.dropna(subset=["padj"])
    plt.scatter(r.log2FoldChange, -np.log10(r.pvalue), s=3, c=np.where(r.padj<0.05, "firebrick", "grey"))
    for g, rr in r.head(10).iterrows(): plt.text(rr.log2FoldChange, -np.log10(rr.pvalue), g, fontsize=6)
    plt.xlabel("log2 fold change (PD vs Control)"); plt.ylabel("-log10 p"); plt.title(f"{ct} (pseudobulk DESeq2)", fontsize=9)
    plt.tight_layout(); plt.savefig(FIG + f"07_volcano_{fn}.png", dpi=120); plt.close()
pd.DataFrame(summary).to_csv(TAB + "07_DE_summary.csv", index=False)
print(pd.DataFrame(summary).to_string())
