# Audit protocol

This file describes how the AI agent runs behind this course were done, so anyone can repeat them or criticise the setup.

## Data

- Single-nucleus RNA-seq of human midbrain, Parkinson's disease and control donors
- GEO accession: GSE157783
- Reference analysis: my own preprint, doi: 10.5281/zenodo.22172961 (code in [pd-snrnaseq-discovery-validation](https://github.com/Noahfereydouni/pd-snrnaseq-discovery-validation))

### What the agents received

The GEO files hold one dense table of counts (26,737 genes by 41,435 nuclei, 2.2 GB uncompressed), a gene table and a cell table. To give every agent the same input in a size it can handle, I converted them without changing any values:

- the counts as a sparse matrix (MatrixMarket `matrix.mtx.gz` with `features.tsv.gz` and `barcodes.tsv.gz`, or the same data as one `.h5ad` file for chat tools)
- gene identifiers exactly as GEO gives them, which are Ensembl IDs only, with no gene symbols
- a metadata table with three columns: barcode, donor (C1 to C6, PD1 to PD5) and condition (Control or PD)

The cell table on GEO also holds the original authors' cell type label for every nucleus. **That column was withheld from the agents** and is used only as an answer key in the review.

The agents were not given my code, my results or my preprint.

## Agents

Chat-based AI assistants that can write and run code on uploaded files. For each run I record:

- the tool and model name, as shown in the app
- the date of the run
- whether the agent had web access

## The prompt

Every agent received exactly the same prompt, in one message:

> I have uploaded single-nucleus RNA-seq data from human midbrain, from Parkinson's disease and control donors. The files are a count matrix and a table of sample metadata.
>
> Please do a complete standard analysis:
> 1. Quality control and filtering
> 2. Normalisation and dimensionality reduction
> 3. Clustering and cell type annotation
> 4. Differential expression between Parkinson's disease and control within each major cell type
> 5. A short methods section and a short results section, with references, as you would write them for a paper
>
> Show all code and explain each decision you make.

## Rules

1. Same prompt for every agent, no extra hints.
2. If the agent asks a question, I answer only with "Please use your own judgement."
3. If the code crashes, I let the agent fix it itself. I don't fix it.
4. Every message, code block, figure and table is saved unedited in `agent_runs/`. Large intermediate data objects are not uploaded because of their size.
5. The review is done against my own analysis and against current best practice, and every claim in a review links to its source.

## Run log

| Run | Tool and model | Date | Web access | Finished? | Notes |
|---|---|---|---|---|---|
| A | Claude (fresh agent, no prior context) | 20 December 2026 | Yes | Yes | Cloud workspace with code execution and package installation; took about 17 minutes; no questions asked, so rule 2 was never needed |
| B | | | | | |
| C | | | | | |
