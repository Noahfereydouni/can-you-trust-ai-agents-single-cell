# Step 1: load the 10x-style matrix + metadata into AnnData, map Ensembl IDs to gene symbols.
import scanpy as sc, pandas as pd, numpy as np, scipy.io, gzip, requests, json
IN = "/home/claude/audit_input/"
X = scipy.io.mmread(IN + "matrix.mtx.gz").T.tocsr()          # genes x cells -> cells x genes
genes = pd.read_csv(IN + "features.tsv.gz", header=None, sep="\t")[0].values
bcs = pd.read_csv(IN + "barcodes.tsv.gz", header=None, sep="\t")[0].values
meta = pd.read_csv(IN + "metadata.tsv", sep="\t").set_index("barcode")
assert len(bcs) == X.shape[0] and len(genes) == X.shape[1]
assert (meta.index.values == bcs).all(), "metadata order differs from barcodes"
ad = sc.AnnData(X=X.astype(np.float32), obs=meta.loc[bcs].copy())
ad.var_names = genes
print(ad)
print("integer counts:", np.allclose(ad.X.data, np.round(ad.X.data)), "max:", ad.X.max())
# Map Ensembl -> symbol through MyGene.info (batch POST)
ids = list(genes); sym = {}; biotype = {}
for i in range(0, len(ids), 1000):
    r = requests.post("https://mygene.info/v3/query", data={"q": ",".join(ids[i:i+1000]),
        "scopes": "ensembl.gene", "fields": "symbol,type_of_gene", "species": "human"}, timeout=120)
    for h in r.json():
        if "symbol" in h and h["query"] not in sym:
            sym[h["query"]] = h["symbol"]; biotype[h["query"]] = h.get("type_of_gene", "")
ad.var["gene_id"] = genes
ad.var["symbol"] = [sym.get(g, g) for g in genes]
ad.var["type_of_gene"] = [biotype.get(g, "") for g in genes]
print("mapped to symbol:", sum(g in sym for g in genes), "/", len(genes))
ad.var_names = pd.Index(ad.var["symbol"].values).astype(str)
ad.var_names_make_unique()
print("MT- genes:", list(ad.var_names[ad.var_names.str.startswith("MT-")]))
ad.var.index.name = None
mt_ens = [g for g in genes if g in ("ENSG00000198804","ENSG00000198712","ENSG00000198938","ENSG00000198888","ENSG00000198763","ENSG00000228253")]
print("known MT Ensembl IDs present:", mt_ens)
print("RPL/RPS genes:", int(ad.var_names.str.match(r"^RP[SL]\\d").sum()))
print("unmapped IDs (first 10):", [g for g in genes if g not in sym][:10])
ad.write_h5ad("/home/claude/agent_runs/run_A/raw.h5ad")
