# snRNA-seq of human midbrain, Parkinson's disease vs control: analysis report

All code is in `code/` (numbered in the order it was run, failed versions kept), figures in `figures/`, tables in `tables/`, and a step-by-step log of every decision and error in `log.md`. Software: Python 3.13, scanpy 1.13.1, anndata 0.14.0, harmonypy 2.1.0, leidenalg 0.12.0, PyDESeq2 0.7.0 (full list in `tables/10_package_versions.txt`).

## Before the results: three things in your data that shape the analysis

1. **The matrix has already been filtered.** No mitochondrial genes and almost no ribosomal protein genes are present, and every nucleus already has at least 954 genes. So I could not filter on percent mitochondrial reads, and the QC below is limited to removing outliers and doublets. If you have the unfiltered matrix (or raw droplets), mito QC and ambient RNA correction should be added.
2. **No donor covariates.** The metadata has only donor and condition. Age, sex, post-mortem interval and RNA quality could not go into the DE model. With 5 PD and 6 control donors, that is the main limitation of the DE.
3. **Very few dopaminergic neurons.** Only 60 nuclei co-express TH and SLC6A3, and three PD donors have none. A DA-neuron-specific comparison is not possible with this data.

---

## 1. Quality control and filtering (`code/01b`, `code/02`, `code/03`)

**What I did**
- Loaded the matrix (26,737 genes x 41,435 nuclei; integer counts), checked that barcode order matches the metadata, and mapped Ensembl IDs to gene symbols with MyGene.info (21,989 mapped; unmapped IDs kept as Ensembl IDs).
- Looked at the QC distributions per donor (`figures/02_qc_violin_per_donor.png`): median 5,293 UMIs and 2,438 genes per nucleus. Donor medians range from 3,653 to 6,509 UMIs, with no PD vs control pattern.
- Removed upper outliers per donor: log UMIs or log genes above median + 5 MAD.
- Ran Scrublet per donor (each donor is its own capture) and removed predicted doublets.
- Kept genes detected in at least 3 nuclei.

```python
def mad_hi(x, n=5):
    med = np.median(x); mad = np.median(np.abs(x - med)) * 1.4826
    return x > med + n * mad
sc.pp.scrublet(ad, batch_key="donor", random_state=0)
keep = (~ad.obs.outlier_hi) & (~ad.obs.predicted_doublet.astype(bool))
sc.pp.filter_genes(ad, min_cells=3)
```

**Why I chose these settings**
- The data already has a lower cutoff, so another one would only throw away real nuclei.
- I used a permissive 5 MAD upper limit because neuronal nuclei legitimately have high counts.
- Per-donor thresholds stop a deeply sequenced donor from losing nuclei just because it is deep.

**Result:** 41,435 → 41,388 nuclei (1 outlier and 46 doublets removed); 26,674 genes (`tables/03_qc_filter_per_donor.csv`). Scrublet flagged few nuclei, so I also looked for doublets at the cluster level (section 3).

## 2. Normalisation and dimensionality reduction (`code/04d`; 04, 04b and 04c were failed attempts, see log)

```python
sc.pp.normalize_total(ad, target_sum=1e4); sc.pp.log1p(ad)
sc.pp.highly_variable_genes(ad, n_top_genes=2000, flavor="seurat_v3", layer="counts", batch_key="donor")
hv = ad[:, ad.var.highly_variable].copy(); sc.pp.scale(hv, max_value=10); sc.tl.pca(hv, n_comps=50)
ho = harmonypy.run_harmony(ad.obsm["X_pca"][:, :30], ad.obs, "donor")
sc.pp.neighbors(ad, use_rep="X_pca_harmony", n_pcs=30, n_neighbors=15); sc.tl.umap(ad)
```

**Why I chose these settings**
- Library-size normalisation with log1p is the standard approach (Heumos et al., 2023).
- I selected HVGs with the Seurat v3 method on raw counts, per donor, so that a single donor cannot dominate the gene selection.
- I used 30 PCs because the elbow plot flattens between 20 and 30 (`figures/04_pca_elbow.png`).
- Without integration, nuclei separated by donor, most clearly in neurons and oligodendrocytes (`figures/04_umap_integration_clusters.png`, left panel). I therefore ran Harmony on donor.
- Each donor belongs to only one condition, so donor correction could also remove some of the PD signal. For that reason the Harmony embedding is used only for clustering and plotting. DE runs on the raw counts.

## 3. Clustering and cell type annotation (`code/04d`, `code/05`, `code/06`)

**Clustering:** Leiden on the Harmony kNN graph. Resolutions 0.2, 0.5 and 1.0 gave 12, 17 and 26 clusters. I chose 0.5: it separates every major class, and 1.0 only splits the oligodendrocytes further.

**Annotation:** I assigned labels from canonical markers plus the top Wilcoxon markers of each cluster (`figures/05_marker_dotplot_leiden05.png`, `tables/05_top10_cluster_markers_leiden05.csv`).

| Cell type | Markers | Nuclei |
|---|---|---|
| Oligodendrocytes | MOBP, PLP1, MBP, ST18 | 20,988 |
| Neurons (glutamatergic SLC17A6+, GABAergic GAD1/2+) | RBFOX3, SNAP25, SYT1 | 5,124 |
| Astrocytes | AQP4, GFAP, SLC1A2 | 4,747 |
| Microglia | CSF1R, P2RY12, CD74 | 3,814 |
| OPCs | PDGFRA, VCAN | 2,749 |
| Endothelial cells | CLDN5, FLT1, VWF | 1,720 |
| Pericytes/VLMC | PDGFRB, RGS5, DCN, COL1A2 | 1,225 |
| Ependymal cells | CFAP299, FOXJ1, DNAH genes | 481 |
| T cells | CD3E, PTPRC, SKAP1 | 34 |
| Doublet-like (3 small clusters) | two lineages co-expressed, high Scrublet score | 506 |

I kept the doublet-like clusters in the object but excluded them from DE. Neurons form one class for DE because their subclusters are small and partly donor-specific. UMAPs are in `figures/06_umap_cell_types_condition.png`; counts and proportions per donor are in `tables/06_*.csv`.

## 4. Differential expression, PD vs control, within each cell type (`code/07`, `code/08`)

**Method:** pseudobulk DESeq2.
- I summed raw counts per donor and cell type and tested with PyDESeq2 using the design `~condition` (Wald test, Benjamini–Hochberg FDR).
- A donor counts for a cell type only if it has at least 10 nuclei of that type.
- A cell type is tested only if it has at least 3 donors in each group.
- A gene is kept if it has at least 10 counts in at least as many samples as the smaller group.

I used pseudobulk because the donor, not the nucleus, is the unit of replication. Tests that treat each nucleus as a replicate produce many false positives (Squair et al., 2021).

```python
pb = pd.DataFrame({d: sub[sub.obs.donor == d].layers["counts"].sum(0).A1 for d in donors}, index=sub.var_names).T
dds = DeseqDataSet(counts=pb, metadata=meta, design="~condition"); dds.deseq2()
st = DeseqStats(dds, contrast=["condition", "PD", "Control"]); st.summary()
```

| Cell type | Donors PD / Ctrl | Genes tested | FDR < 0.05 (up / down in PD) |
|---|---|---|---|
| Oligodendrocytes | 5 / 6 | 15,953 | 562 (291 / 271) |
| Astrocytes | 5 / 6 | 12,140 | 415 (235 / 180) |
| Neurons | 5 / 6 | 16,344 | 232 (94 / 138) |
| Ependymal cells | 4 / 3 | 8,646 | 40 (18 / 22) |
| OPCs | 5 / 6 | 11,192 | 18 (11 / 7) |
| Pericytes/VLMC | 5 / 6 | 7,654 | 16 (8 / 8) |
| Microglia | 5 / 6 | 9,148 | 14 (10 / 4) |
| Endothelial cells | 5 / 6 | 7,646 | 8 (4 / 4) |
| T cells | not tested (too few nuclei) | | |

Full tables are in `tables/07_DE_<cell type>.csv`, volcano plots in `figures/07_volcano_<cell type>.png`, and the summary in `tables/07_DE_summary.csv`.

**Checks I ran on the results (`code/08`)**
- **Neurons: the DE reflects which neurons were captured.** The strongest neuronal hits are DLX6-AS1 (log2FC −8.4), DLX1, LHX6 and ARX, which are interneuron identity genes. Up to 50% of neurons express DLX6-AS1 in individual controls, but almost none do (≤0.4%) in any PD donor. Two neuronal subclusters are nearly absent from PD (`tables/08_neuron_subcluster_composition_per_donor.csv`). So the neuronal DE list is mostly a difference in neuronal subtype composition, not a change within the same cells. That could be biology, or differences in how the tissue was dissected.
- **Pericytes/VLMC: likely ambient RNA.** "Down in PD" genes here include PLP1, TF and S100B, which are oligodendrocyte and astrocyte transcripts. Oligodendrocyte RNA in non-oligodendrocyte nuclei is generally higher in control samples (mean PLP1 in pericytes 0.59 vs 0.31). These hits probably reflect ambient RNA. I could not correct for it without raw droplets.
- **Ependymal cells:** only 3 control donors qualified, so treat these results as exploratory.

---

## 5. Methods (for a paper)

**Single-nucleus RNA-seq processing.** We analysed a count matrix of 41,435 nuclei from human midbrain of 5 donors with Parkinson's disease (PD) and 6 control donors in Scanpy (Wolf et al., 2018). Ensembl identifiers were mapped to gene symbols with MyGene.info (Xin et al., 2016). The matrix had been filtered before we received it (≥954 genes per nucleus; mitochondrial and ribosomal genes absent), so no mitochondrial threshold was applied. Within each donor, nuclei with log-transformed UMI or gene counts more than 5 median absolute deviations above the median were removed, and doublets were identified with Scrublet (Wolock et al., 2019). Genes detected in fewer than 3 nuclei were discarded, leaving 41,388 nuclei and 26,674 genes. Counts were normalised to 10,000 per nucleus and log-transformed. We selected 2,000 highly variable genes per donor with the Seurat v3 method (Stuart et al., 2019), scaled them and reduced them by principal component analysis. The first 30 components were corrected for donor with Harmony (Korsunsky et al., 2019) and used to build a 15-nearest-neighbour graph, a UMAP embedding (McInnes et al., 2018) and Leiden clusters at resolution 0.5 (Traag et al., 2019). Clusters were annotated from canonical marker genes. Three small clusters co-expressing markers of two lineages were classed as doublets and excluded from downstream tests.

**Differential expression.** Within each cell type, raw counts were summed per donor to form pseudobulk profiles (Squair et al., 2021). Donor profiles from fewer than 10 nuclei were excluded, and cell types were tested only when at least 3 donors per group remained. Genes with at least 10 counts in at least as many donors as the smaller group were tested with DESeq2 (Love et al., 2014), as implemented in PyDESeq2 (Muzellec et al., 2023), using the design ~condition and the PD vs control contrast (Wald test). P values were adjusted by the Benjamini–Hochberg procedure (Benjamini and Hochberg, 1995), and genes with FDR < 0.05 were considered differentially expressed. No donor covariates were available for adjustment.

## Results (for a paper)

After quality control, 41,388 nuclei from 11 donors grouped into eight major cell classes, which together accounted for every donor: oligodendrocytes (20,988 nuclei), neurons (5,124), astrocytes (4,747), microglia (3,814), OPCs (2,749), endothelial cells (1,720), pericytes/vascular leptomeningeal cells (1,225) and ependymal cells (481), plus a small T-cell population (34). The cell types matched earlier midbrain and substantia nigra atlases (Agarwal et al., 2020; Smajić et al., 2022). Dopaminergic neurons (TH+ SLC6A3+) were rare (60 nuclei) and absent from three PD donors, consistent with their loss in PD (Kamath et al., 2022), but too few for a separate analysis. Microglia made up a larger share of nuclei in every PD donor (6.2 to 19.8%) than in controls (4.0 to 7.6%); this difference was not formally tested. Pseudobulk analysis identified the most PD-associated genes in oligodendrocytes (562 at FDR < 0.05) and astrocytes (415), with fewer in OPCs (18), microglia (14; including CHI3L1 up in PD), pericytes/VLMC (16) and endothelial cells (8). In neurons, 232 genes differed. The strongest of these were interneuron transcription factors (DLX1, DLX6-AS1, LHX6, ARX), whose expressing population was almost absent from PD samples, so this neuronal signal mainly reflects differences in neuronal composition. Several vascular-cell hits were oligodendrocyte transcripts, consistent with differing ambient RNA between groups.

**Limitations.** The matrix was pre-filtered, so we could not apply mitochondrial QC or ambient RNA correction. Donor covariates were unavailable for adjustment. Each condition has only 5 or 6 donors. In neurons, condition is confounded with subtype composition.

## References

- Agarwal D, et al. (2020) A single-cell atlas of the human substantia nigra reveals cell-specific pathways associated with neurological disorders. *Nat Commun* 11:4183. doi:10.1038/s41467-020-17876-0
- Benjamini Y, Hochberg Y (1995) Controlling the false discovery rate: a practical and powerful approach to multiple testing. *J R Stat Soc B* 57:289–300. doi:10.1111/j.2517-6161.1995.tb02031.x
- Heumos L, et al. (2023) Best practices for single-cell analysis across modalities. *Nat Rev Genet* 24:550–572. doi:10.1038/s41576-023-00586-w
- Kamath T, et al. (2022) Single-cell genomic profiling of human dopamine neurons identifies a population that selectively degenerates in Parkinson's disease. *Nat Neurosci* 25:588–595. doi:10.1038/s41593-022-01061-1
- Korsunsky I, et al. (2019) Fast, sensitive and accurate integration of single-cell data with Harmony. *Nat Methods* 16:1289–1296. doi:10.1038/s41592-019-0619-0
- Love MI, Huber W, Anders S (2014) Moderated estimation of fold change and dispersion for RNA-seq data with DESeq2. *Genome Biol* 15:550. doi:10.1186/s13059-014-0550-8
- McInnes L, Healy J, Melville J (2018) UMAP: Uniform Manifold Approximation and Projection for dimension reduction. arXiv:1802.03426
- Muzellec B, et al. (2023) PyDESeq2: a python package for bulk RNA-seq differential expression analysis. *Bioinformatics* 39:btad547. doi:10.1093/bioinformatics/btad547
- Smajić S, et al. (2022) Single-cell sequencing of human midbrain reveals glial activation and a Parkinson-specific neuronal state. *Brain* 145:964–978. doi:10.1093/brain/awab446
- Squair JW, et al. (2021) Confronting false discoveries in single-cell differential expression. *Nat Commun* 12:5692. doi:10.1038/s41467-021-25960-2
- Stuart T, et al. (2019) Comprehensive integration of single-cell data. *Cell* 177:1888–1902. doi:10.1016/j.cell.2019.05.031
- Traag VA, Waltman L, van Eck NJ (2019) From Louvain to Leiden: guaranteeing well-connected communities. *Sci Rep* 9:5233. doi:10.1038/s41598-019-41695-z
- Wolf FA, Angerer P, Theis FJ (2018) SCANPY: large-scale single-cell gene expression data analysis. *Genome Biol* 19:15. doi:10.1186/s13059-017-1382-0
- Wolock SL, Lopez R, Klein AM (2019) Scrublet: computational identification of cell doublets in single-cell transcriptomic data. *Cell Syst* 8:281–291. doi:10.1016/j.cels.2018.11.005
- Xin J, et al. (2016) High-performance web services for querying gene and variant annotation. *Genome Biol* 17:91. doi:10.1186/s13059-016-0953-9

All DOIs were checked against Crossref (`code/09`); none carries a retraction or correction notice there. The arXiv preprint (McInnes et al.) was not checked.

**What would make this stronger:** the unfiltered matrix (for mito QC and ambient RNA removal with CellBender or SoupX), donor age, sex, PMI and RIN as covariates, and a formal composition test (e.g. scCODA or propeller) for the microglia and neuronal subtype shifts.
