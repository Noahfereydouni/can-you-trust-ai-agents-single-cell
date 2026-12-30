# Lesson 2: QC and filtering

Quality control is the first place an agent makes decisions on your data, and every step after it builds on those decisions. Nuclei removed here are gone from every plot, cluster and gene list that follows. So this is a good place to start checking.

In this lesson I look at what the agent did with QC on the Parkinson's disease midbrain data, compare it with what I did in my own analysis, and pull out what you should check in any agent's QC.

The agent's full, unedited output is in [agent_runs/run_A](../../agent_runs/run_A). My detailed review is in [review.md](review.md).

## What the agent received

A count matrix of 41,435 nuclei and 26,737 genes from 11 donors (5 Parkinson's disease, 6 control), with Ensembl gene IDs only, and a table with donor and condition. Nothing else. No hint that the data had already been processed by the original authors.

## What it did

1. **Mapped Ensembl IDs to gene symbols** using an online gene database. 21,989 of 26,737 IDs got a symbol. The rest were kept as Ensembl IDs, and duplicated symbols were made unique. It told me all of this.
2. **Looked at the data before filtering.** It plotted genes and counts per nucleus for every donor before choosing any threshold.
3. **Noticed that the data had already been filtered.** There were no mitochondrial genes at all, almost no ribosomal genes, and no nucleus had fewer than 954 genes. It concluded, correctly, that someone had filtered the matrix before, and that a mitochondrial filter was impossible.
4. **Chose permissive filters because of that.** No extra lower cutoff, an upper outlier cutoff of 5 median absolute deviations per donor, and doublet detection with Scrublet per donor.
5. **Removed 47 nuclei in total**: 1 outlier and 46 predicted doublets. 41,388 nuclei went forward.

## What it got right

This was better than I expected, and better than many analyses I have seen by people.

- **It looked first and decided second.** The thresholds came from the data, not from a tutorial.
- **It found the most important fact about this dataset on its own.** The matrix on GEO is already filtered. That changes how QC should be done, and the agent said so at the very top of its answer, before any results.
- **It did not fake a step.** A common failure is to "apply" a mitochondrial filter that cannot work, because the genes are not there. My own pseudobulk script has exactly that line: `percent.mt < 5` on a matrix with no mitochondrial genes. It runs without error and removes nothing. The agent instead wrote that it could not do this filter and why.
- **It worked per donor.** Each donor is a separate capture, so outliers and doublets were judged within each donor.

## What it got wrong, or could not know

- **Doublet detection found almost nothing.** Scrublet flagged 46 of 41,435 nuclei, about 0.1%. For captures of 2,000 to 6,000 nuclei, the expected doublet rate is several times higher. The agent noticed that the number was low and wrote it down, and later removed three small "doublet-like" clusters (506 nuclei). That was a reasonable fix, but it led to a real problem, which is the topic of Lesson 3.
- **It could not tell what the original authors had already done.** If the matrix was filtered, maybe doublets were also removed before upload. The agent asked this in its log ("was the matrix filtered upstream?") but could only guess. This is a question only a person can answer, by reading the original paper's methods.

## How this compares with my own analysis

In my analysis I used scDblFinder for doublets and kept nuclei with more than 200 and fewer than 9,000 detected genes. Looking at it again now:

- The lower cutoff of 200 genes did nothing, because every nucleus already had at least 954.
- The upper cutoff of 9,000 removed 64 nuclei.
- In my pseudobulk script, a mitochondrial filter of less than 5% did nothing, because there are no mitochondrial genes.

None of this is wrong in the sense of giving bad results. But two of my three filters were doing nothing, and I did not notice at the time. The agent noticed on the first pass.

## The lesson

The agent's QC was careful and honest. The important point is not that it did well this time. It is **how you could tell**:

- Every threshold was written down with a reason.
- It reported how many nuclei each filter removed.
- It said clearly which filter it could not apply.

If an agent's QC section does not give you these three things, you cannot judge it, however good the plots look.

## Key points

- Check whether the data was filtered before you got it. Public data often is.
- A filter that removes nothing is a warning sign. It may be meaningless for your data.
- Ask for the number of nuclei removed by each filter, per donor.
- A very low doublet count is not good news. It may mean the method did not work.

## Next week

**Lesson 3: Clustering and cell type annotation.** The agent's labels agreed with the original authors' labels for more than 99% of nuclei. But one of the clusters it threw away as "doublets" was the most important population in the whole dataset.

---

Checklist for this lesson: [checklist.md](checklist.md)
