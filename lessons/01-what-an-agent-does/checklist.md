# Checklist: before you trust any agent analysis

Use this after an AI agent has analysed your data, before you look at the results in detail.

## Can you see what it did?

- [ ] I have the full code the agent ran, not only the summary.
- [ ] I know which input files it used and which version of the data.
- [ ] I can find every parameter it chose (thresholds, number of genes, number of components, resolution, test).
- [ ] I know which software packages and versions it used.

## Did it tell you about its decisions?

- [ ] Every decision in the code is also mentioned in the summary.
- [ ] Where it used a default, it says so.
- [ ] Where it was unsure, it says so.

## Did anything change along the way?

- [ ] If code failed and the agent fixed it, I have checked what it changed.
- [ ] No step was quietly skipped or simplified after an error.
- [ ] The methods text describes what was actually run, not what was planned.

## Can you repeat it?

- [ ] I saved the prompt, the tool and model name, and the date.
- [ ] Running the same prompt again gives the same main results, or I know why it doesn't.

If you can't tick most of these boxes, don't move on to interpreting the biology yet.
