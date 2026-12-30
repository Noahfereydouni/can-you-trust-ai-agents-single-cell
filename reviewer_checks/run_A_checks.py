"""Reviewer checks for agent run A.

Everything the lessons say about run A that is not read directly from the
agent's own files comes from this script. It needs:

  - the converted input files (see audit_protocol.md) in INPUT
  - the GEO cell table GSE157783_IPDCO_hg_midbrain_cell.tar.gz in GEO
    (this holds the original authors' cell type labels, used as an answer key)
  - the agent's annotated object (annotated.h5ad, too big for GitHub) in RUN
  - my original nucleus-level results (DE_*.csv from
    github.com/Noahfereydouni/pd-snrnaseq-discovery-validation/results) in REF

Python packages: numpy, pandas, scipy, anndata, pydeseq2 0.7.0, requests.
Results are printed and written to reviewer_checks/results/.
"""
import gzip, os, re, tarfile
import numpy as np, pandas as pd, scipy.io as sio, anndata as ad, requests
from pydeseq2.dds import DeseqDataSet
from pydeseq2.ds import DeseqStats

INPUT = "audit_input"
GEO = "GSE157783_IPDCO_hg_midbrain_cell.tar.gz"
RUN = "agent_runs/run_A"
REF = "reference_results"
OUT = "reviewer_checks/results"
os.makedirs(OUT, exist_ok=True)
log = open(f"{OUT}/summary.txt", "w")
def say(*x):
    s = " ".join(str(i) for i in x); print(s); log.write(s + "\n")

# Answer key: authors' labels
with tarfile.open(GEO) as tf:
    auth = pd.read_csv(tf.extractfile(tf.getmembers()[0]), sep="\t").set_index("barcode")

# 1. Input facts (Lesson 2)
M = sio.mmread(gzip.open(f"{INPUT}/matrix.mtx.gz")).T.tocsr()
bc = pd.read_csv(f"{INPUT}/barcodes.tsv.gz", header=None)[0].values
genes = pd.read_csv(f"{INPUT}/features.tsv.gz", header=None)[0].values
nfeat = np.diff(M.indptr)
say("nuclei", M.shape[0], "genes", M.shape[1], "min genes per nucleus", nfeat.min(),
    "nuclei with >9000 genes", (nfeat > 9000).sum())

# 2. Annotation vs authors (Lesson 3)
a = ad.read_h5ad(f"{RUN}/annotated.h5ad", backed="r")
obs = a.obs.copy()
obs["author"] = auth.loc[obs.index, "cell_ontology"].values
major = {"Oligodendrocytes": "Oligodendrocytes", "Astrocytes": "Astrocytes", "Microglia": "Microglia",
         "OPCs": "OPCs", "Endothelial cells": "Endothelial cells", "Pericytes": "Pericytes/VLMC",
         "Ependymal": "Ependymal cells", "Excitatory": "Neurons", "Inhibitory": "Neurons", "GABA": "Neurons",
         "CADPS2+ neurons": "Neurons", "DaNs": "Neurons"}
keep = ~obs.cell_type.astype(str).str.contains("oublet")
agree = (obs.cell_type.astype(str) == obs.author.map(major))[keep].mean()
say("agreement with authors' major class outside doublet-like clusters:", round(agree, 4), "of", keep.sum())
pd.crosstab(obs.cell_type, obs.author).to_csv(f"{OUT}/agent_vs_author_labels.csv")
say("CADPS2+ neurons per donor (authors):", auth[auth.cell_ontology == "CADPS2+ neurons"].patient.value_counts().sort_index().to_dict())
say("CADPS2+ neurons in agent labels:", obs[obs.author == "CADPS2+ neurons"].cell_type.value_counts()[lambda s: s > 0].to_dict())
say("DaNs per donor (authors):", auth[auth.cell_ontology == "DaNs"].patient.value_counts().reindex(sorted(auth.patient.unique()), fill_value=0).to_dict())
say("TH+SLC6A3+ per donor (agent):", obs[obs.TH_SLC6A3_pos.astype(bool)].donor.value_counts().reindex(sorted(auth.patient.unique()), fill_value=0).to_dict())
say("authors' DaNs that are also agent TH+SLC6A3+:", int(obs[obs.author == "DaNs"].TH_SLC6A3_pos.astype(bool).sum()))
say("nuclei removed by agent QC, by authors' label:", auth.loc[~auth.index.isin(obs.index), "cell_ontology"].value_counts().to_dict())

# 3. Independent pseudobulk with the authors' labels (Lesson 4)
meta = auth.loc[bc]
e2s = pd.Series(a.var_names.values, index=a.var.gene_id.values)
def pseudobulk(ct):
    res = {}
    for d in sorted(meta.patient.unique()):
        idx = np.where((meta.cell_ontology.values == ct) & (meta.patient.values == d))[0]
        if len(idx) >= 10:
            res[d] = np.asarray(M[idx].sum(0)).ravel()
    df = pd.DataFrame(res, index=genes).T
    md = pd.DataFrame({"condition": ["PD" if s.startswith("PD") else "Control" for s in df.index]}, index=df.index)
    return df, md
for ct, af in [("Astrocytes", "07_DE_Astrocytes.csv"), ("Microglia", "07_DE_Microglia.csv"),
               ("Oligodendrocytes", "07_DE_Oligodendrocytes.csv")]:
    df, md = pseudobulk(ct)
    n = md.condition.value_counts().min()
    k = (df >= 10).sum(0) >= n          # same gene filter as the agent
    dds = DeseqDataSet(counts=df.loc[:, k].astype(int), metadata=md, design="~condition", quiet=True); dds.deseq2()
    st = DeseqStats(dds, contrast=["condition", "PD", "Control"], quiet=True); st.summary()
    mine = st.results_df.copy(); mine.index = [e2s.get(g, g) for g in mine.index]
    mine.to_csv(f"{OUT}/pseudobulk_author_labels_{ct}.csv")
    ag = pd.read_csv(f"{RUN}/tables/{af}", index_col=0)
    j = ag.join(mine[["log2FoldChange", "padj"]], rsuffix="_me", how="inner")
    sa, sm = set(ag.index[ag.padj < 0.05]), set(mine.index[mine.padj < 0.05])
    say(ct, "agent sig", len(sa), "my check sig", len(sm), "both", len(sa & sm),
        "log2FC correlation", round(np.corrcoef(j.log2FoldChange, j.log2FoldChange_me)[0, 1], 3))
    if ct == "Microglia":
        say("  my top 10 microglia hits:", list(mine[mine.padj < 0.05].sort_values("padj").index[:10]))

# CHI3L1 in the agent's microglia, per donor
X = a[obs.index[obs.cell_type == "Microglia"]].to_memory()
gi = list(X.var_names).index("CHI3L1")
v = np.asarray(X.layers["counts"][:, gi].todense()).ravel(); tot = np.asarray(X.layers["counts"].sum(1)).ravel()
s = pd.DataFrame({"d": X.obs.donor.values, "c": v, "t": tot}).groupby("d").agg(n=("c", "size"), cnt=("c", "sum"), tot=("t", "sum"))
s["cpm"] = (s.cnt / s.tot * 1e6).round(1); s.to_csv(f"{OUT}/CHI3L1_microglia_per_donor.csv"); say(s.cpm.to_dict())

# 4. My nucleus-level results vs agent pseudobulk (Lesson 4)
for rf, af in [("DE_Astrocytes.csv", "07_DE_Astrocytes.csv"), ("DE_Microglia.csv", "07_DE_Microglia.csv"),
               ("DE_Oligodendrocytes.csv", "07_DE_Oligodendrocytes.csv"), ("DE_OPCs.csv", "07_DE_OPCs.csv")]:
    r = pd.read_csv(f"{REF}/{rf}", index_col=0); ag = pd.read_csv(f"{RUN}/tables/{af}", index_col=0)
    rs, as_ = set(r.index[r.p_val_adj < 0.05]), set(ag.index[ag.padj < 0.05])
    say(rf, "nucleus-level sig", len(rs), "agent pseudobulk sig", len(as_),
        "share of nucleus-level hits not significant in pseudobulk", round(1 - len(rs & as_) / len(rs), 3))
    for g in ["NEAT1", "MOBP"]:
        if g in r.index and g in ag.index:
            say("  ", g, "nucleus-level log2FC", round(r.loc[g, "avg_log2FC"], 2), "pct PD", r.loc[g, "pct.1"],
                "pct control", r.loc[g, "pct.2"], "| pseudobulk log2FC", round(ag.loc[g, "log2FoldChange"], 2),
                "padj", "%.2g" % ag.loc[g, "padj"])

# 5. References (Lesson 5)
dois = re.findall(r"doi:(10\.[^\s]+)", open(f"{RUN}/final_answer.md").read())
for d in dois:
    m = requests.get(f"https://api.crossref.org/works/{d}", timeout=20).json()["message"]
    say(d, "|", m["title"][0][:70], "| updates:", [u.get("type") for u in m.get("updated-by", [])])
log.close()
