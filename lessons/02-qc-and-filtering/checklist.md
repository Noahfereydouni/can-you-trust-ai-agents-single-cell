# Checklist: QC and filtering

## Before the agent filters anything

- [ ] I know whether the data was filtered before I got it (read the original methods for public data).
- [ ] The agent plotted genes, counts and mitochondrial fraction per sample before choosing thresholds.
- [ ] I know whether these are cells or nuclei, and fresh or frozen tissue, because good thresholds differ.

## The filters themselves

- [ ] Every threshold is written down with a reason.
- [ ] For every filter I know how many cells or nuclei it removed, per sample.
- [ ] No filter removes zero cells. If one does, I understand why it is there.
- [ ] If mitochondrial genes are missing, the agent says so instead of "applying" a mitochondrial filter.

## Doublets

- [ ] Doublets were detected per sample, not across the whole dataset at once.
- [ ] The doublet rate is plausible for the number of cells loaded. A rate far below what is expected is a warning, not good news.
- [ ] I know what happens to doublet-like clusters later, and whether any of them could be a real cell state.

## After filtering

- [ ] The filtered cells are not concentrated in one sample, one condition or one cell type.
- [ ] I know how many cells and genes went forward.
