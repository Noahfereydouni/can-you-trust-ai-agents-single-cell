# Run A log

All paths relative to /home/claude/agent_runs/run_A. Scripts in code/ are numbered in run order; failed versions kept.

## 0. Setup
- Inspected inputs: matrix.mtx.gz is 26,737 genes x 41,435 nuclei (MatrixMarket, integer). features.tsv.gz holds Ensembl gene IDs only (no symbols). metadata.tsv: barcode, donor, condition; 11 donors (C1 to C6 Control, PD1 to PD5 PD), 1,943 to 5,925 nuclei per donor.
- Installed scanpy 1.13.1, leidenalg, igraph, pydeseq2 0.7.0, harmonypy 2.1.0 (and later scikit-misc). Versions in tables/10_package_versions.txt.
- Ran the work as numbered scripts with Bash/python (environment instructions require every script saved in code/).

## 1. Load data, map gene IDs (code/01, 01b)
- 01_load_and_map_genes.py: loaded, transposed to cells x genes, checked barcode order equals metadata order (assert passed), confirmed integer counts (max 6,664). Mapped Ensembl to symbols with MyGene.info batch query: 21,989 / 26,737 mapped; unmapped IDs kept as Ensembl IDs. Duplicated symbols made unique.
- ERROR: write_h5ad failed ("DataFrame.index.name ('symbol') is also used by a column"). Fix in 01b: set var index from `.values` and clear index name. 01b ran fine.
- FINDING: no mitochondrial genes (no MT- symbols, and known MT Ensembl IDs such as ENSG00000198804 absent) and essentially no ribosomal protein genes (4 RP[SL] genes, ~0% counts). The matrix was supplied with these genes removed, so percent-mito QC is impossible.
  - Would have asked the user: was the matrix already filtered upstream (e.g. by the data submitters), and are the original mitochondrial counts available? Decision: proceed without a mito filter and state this in Methods.

## 2. QC exploration (code/02)
- Per-nucleus UMIs: min 1,345, median 5,293, 99th pct 39,787, max 212,182. Genes: min 954, median 2,438, max 13,852. Only 62 genes detected in <3 nuclei.
- Minimum of 954 genes/nucleus shows a lower cutoff was already applied upstream. Donor medians vary (3,653 to 6,509 UMIs) without a PD/Control pattern.
- Figures: figures/02_qc_violin_per_donor.png, figures/02_qc_counts_vs_genes.png.
- Decision: no extra lower threshold (would only remove real nuclei given the existing floor). Apply an upper outlier filter and doublet detection.

## 3. Filtering (code/03)
- Upper outliers: per donor, log1p(UMIs) or log1p(genes) > median + 5 MAD. Chose 5 MAD (permissive) because data are pre-filtered and large nuclei (neurons) legitimately have high counts. Removed 1 nucleus.
- Scrublet per donor (sc.pp.scrublet, batch_key=donor, default expected rate 0.06, automatic threshold, random_state=0): 46 predicted doublets removed.
- Genes kept if detected in >= 3 nuclei.
- Result: 41,435 -> 41,388 nuclei; 26,737 -> 26,674 genes. Per donor table: tables/03_qc_filter_per_donor.csv.
- Note: Scrublet's automatic threshold flagged few nuclei; residual doublets handled at cluster level (step 5).

## 4. Normalisation, dimensionality reduction, integration, clustering (code/04, 04b, 04c, 04d)
- 04: normalize_total to 10,000 + log1p; HVG 2,000 seurat_v3 on raw counts, batch_key=donor; scale (max 10) on HVGs; PCA 50.
  - ERROR: seurat_v3 flavor needs scikit-misc (ModuleNotFoundError skmisc). Fix: pip install scikit-misc -> 04b (also removed a no-op line).
  - ERROR in 04b: sc.settings.figdir is a Path, `figdir + "str"` TypeError. Fix -> 04c using a string FIG path.
  - ERROR in 04c: scanpy's harmony_integrate wrapper does not accept random_state. Fix -> 04d calls harmonypy directly on the first 30 PCs.
- 04d (final): PCs: elbow flattens around 20 to 30 (figures/04_pca_elbow.png); chose 30 PCs.
- Unintegrated UMAP showed strong donor separation, especially in neurons and oligodendrocytes (figures/04_umap_integration_clusters.png). Chose Harmony on donor (converged after 5 iterations). Each donor has one condition, so donor correction could in principle absorb some PD signal; used only for the embedding/clustering, not for DE (DE uses raw counts).
- kNN graph k=15 on Harmony PCs; UMAP; Leiden at resolutions 0.2 / 0.5 / 1.0 -> 12 / 17 / 26 clusters. Chose 0.5 (separates all major classes and isolates small doublet-like clusters; 1.0 splits oligodendrocytes further with no new types).

## 5. Annotation (code/05, 06)
- Canonical marker panel + Wilcoxon top markers per cluster (tables/05_top10_cluster_markers_leiden05.csv, figures/05_marker_dotplot_leiden05.png).
- Assignments (Leiden 0.5):
  - 0, 1, 6 Oligodendrocytes (MOBP, PLP1, MBP, ST18)
  - 2, 4, 14, 16 Neurons (RBFOX3, SNAP25, SYT1; 14 GABAergic GAD1/GAD2; 4 glutamatergic SLC17A6, 81% from donor C6; 16 SLC17A7-containing, almost only C2 to C5)
  - 5 Microglia (CSF1R, P2RY12, CD74); 8 OPCs (PDGFRA, VCAN); 9 Astrocytes (AQP4, GFAP, SLC1A2)
  - 10 Endothelial (CLDN5, FLT1, VWF); 12 Pericytes/VLMC (PDGFRB, RGS5, DCN, COL1A2); 13 Ependymal (CFAP299, FOXJ1, DNAH genes); 11 T cells (CD3E, PTPRC, SKAP1; 34 nuclei)
  - 3, 7, 15 flagged "doublet-like": co-express two lineages (neuron+oligo; oligo+astro; oligo+microglia), 7 and 15 have the highest mean Scrublet scores (0.12, 0.14). Kept in object, excluded from DE.
- Decision: a single "Neurons" class for DE because subclusters are small and several are donor-specific.
- Dopaminergic neurons: only 60 TH+SLC6A3+ nuclei overall (46 in Neurons), and 0 in PD1, PD3, PD4. Too few for a separate class or DE. Would have asked: is a DA-neuron-focused analysis a priority? Decision: report only.
- Counts/proportions per donor: tables/06_cell_type_counts_per_donor.csv, tables/06_cell_type_proportions_per_donor.csv; figures/06_umap_cell_types_condition.png, figures/06_marker_dotplot_cell_types.png.

## 6. Differential expression (code/07)
- Method: pseudobulk (sum of raw counts per donor x cell type) + DESeq2 (PyDESeq2 0.7.0), design ~condition, contrast PD vs Control, Wald test, BH FDR; Cook's refitting on. Reason: donor is the unit of replication; nucleus-level tests inflate false positives.
- Inclusion: donor-cell type sample needs >= 10 nuclei; test only if >= 3 donors per group. Gene filter: >= 10 counts in at least n_min samples (n_min = size of smaller group).
- Covariates: none available (no age, sex, PMI, RIN in metadata). Would have asked for these. Decision: unadjusted model, flagged as limitation.
- Results (FDR < 0.05): Oligodendrocytes 562 (291 up/271 down); Astrocytes 415 (235/180); Neurons 232 (94/138); Ependymal 40 (4 PD vs 3 Control donors); OPCs 18; Microglia 14; Pericytes/VLMC 16; Endothelial 8. T cells skipped (1 PD donor, 0 Control with >= 10 nuclei). Summary: tables/07_DE_summary.csv; per type tables/07_DE_<type>.csv; volcanoes figures/07_volcano_<type>.png.
- Console print of top genes was hidden by my output filter; re-listed top genes from the saved tables with an inline python one-liner (read-only, not saved as a script since it only printed table contents).

## 7. Sanity checks (code/08)
- Neuron top hits down in PD (DLX6-AS1 log2FC -8.4, DLX1 -7.8, LHX6 -5.7, ARX -5.0) are interneuron identity genes. Check: fraction of DLX6-AS1+ neurons per donor is 0.01 to 0.50 in controls (C2 0.36, C3 0.50) and 0.000 to 0.004 in all PD donors; neuronal subclusters 4 and 16 almost absent from PD. Conclusion: the neuron DE list is dominated by neuronal subtype composition (could be biology or dissection/sampling differences), not within-cell change. Stated in results. tables/08_neuron_subcluster_composition_per_donor.csv.
- Ambient oligodendrocyte RNA: mean PLP1 in non-oligodendrocyte types is lower in PD (pericytes 0.31 vs 0.59; endothelial 0.34 vs 0.57; astrocytes 0.48 vs 0.63). The PLP1/TF/S100B "down in PD" in Pericytes/VLMC likely reflects ambient/contamination differences. Ambient correction (e.g. CellBender/SoupX) was not possible without raw droplet data. Flagged.
- Composition (descriptive, not tested): microglia 4.0 to 7.6% of nuclei in controls vs 6.2 to 19.8% in PD.

## 8. References (code/09)
- Checked all 14 DOIs against Crossref: each resolves to the intended paper; no retraction/correction notices in Crossref "updated-by".

## Things I would have asked the user
1. Was the matrix filtered upstream (mito/ribo genes removed, min genes)? Are raw droplets available for ambient RNA correction?
2. Are donor covariates (age, sex, PMI, RIN, brain region/dissection) available for the DE model?
3. Is the dataset GSE157783 (Smajić et al. 2022)? (Not assumed for any processing; mentioned only as context in the reply.)
4. Is a dopaminergic-neuron-focused analysis a priority given only ~60 TH+SLC6A3+ nuclei?
