# Review: QC and filtering, run A

Sources: the agent's [log.md](../../agent_runs/run_A/log.md), [final_answer.md](../../agent_runs/run_A/final_answer.md), scripts `01b`, `02` and `03` in [code/](../../agent_runs/run_A/code), and my checks in [reviewer_checks/run_A_checks.py](../../reviewer_checks/run_A_checks.py).

| Step | What the agent did | Verdict | Notes |
|---|---|---|---|
| Gene IDs | Mapped Ensembl to symbols with MyGene.info; 21,989 of 26,737 mapped; unmapped kept as IDs; duplicates made unique | Good | Reported the numbers. Used a web service, so the result depends on the database version on that day |
| Pre-filtering | Found no mitochondrial genes, about no ribosomal genes, minimum 954 genes per nucleus; concluded the matrix was filtered upstream | Very good | Stated at the top of the final answer |
| Lower threshold | None added | Good | Any lower cutoff below 954 would do nothing |
| Upper outliers | Per donor, above median + 5 MAD of log counts or log genes; removed 1 nucleus | Reasonable | Permissive on purpose; reason given |
| Mitochondrial filter | Not applied, with reason | Very good | Avoided a filter that would silently do nothing |
| Doublets | Scrublet per donor, automatic threshold; removed 46 (0.1%) | Weak | Far fewer than expected. The agent noticed and handled it later at the cluster level (Lesson 3) |
| Genes | Kept genes in at least 3 nuclei; 26,674 kept | Fine | |
| Transparency | Every value, reason and error logged | Very good | |

## Checks I ran

- Minimum genes per nucleus in the input: 954. So a lower cutoff of 200 (my analysis) or 500 (my pseudobulk script) removes nothing.
- Nuclei with more than 9,000 genes: 64. This is what my upper cutoff removed.
- Of the 47 nuclei the agent removed, by the original authors' labels: 23 oligodendrocytes, 8 microglia, 5 astrocytes, 3 endothelial, 3 OPCs, 2 pericytes, 2 excitatory and 1 inhibitory neuron. No population was hit unevenly.

## What I would have done differently

- Read the original paper's methods to find out what filtering was already done, before choosing any threshold.
- Compared two doublet methods (for example Scrublet and scDblFinder) instead of accepting one automatic threshold that flagged 0.1%.

## What only a person could have known

Whether doublets were removed before upload. The agent asked this in its log. It could not answer it from the data alone.
