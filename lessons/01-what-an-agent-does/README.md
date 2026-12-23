# Lesson 1: What an AI agent actually does in an analysis

Before we can judge whether an agent did a good job, we need to be clear about what it actually did. That sounds obvious, but it is the part most people skip. They look at the final UMAP and the list of genes, and if it looks reasonable, they move on.

In this lesson I go through what an agent is, how it works through an analysis, and where it makes decisions without telling you.

## A chatbot and an agent are not the same thing

| | Chatbot | Agent |
|---|---|---|
| What it does | Answers in text | Writes code, runs it, reads the result and decides the next step |
| Touches your data? | No | Yes |
| Can it be wrong? | Yes, and you see it in the text | Yes, and the mistake can sit inside code you never read |
| What you get back | An explanation | Files, plots, tables and a confident summary |

When you ask a chatbot how to do quality control, it tells you. When you give an agent your data and ask it to do quality control, it chooses the thresholds, filters your cells and moves on. The cells it removed are gone from every step after that.

## The loop

Most agents work in the same loop:

1. **Plan** what to do next
2. **Write** code for that step
3. **Run** the code
4. **Read** the output or the error
5. **Decide** what comes next, and go back to step 1

This loop is what makes agents useful. It is also what makes them hard to check. Each pass through the loop contains small decisions, and only some of them are written in the summary you read at the end.

## Where the decisions hide in a single-cell analysis

A standard single-cell workflow has dozens of choices. An experienced analyst makes them on purpose and can explain each one. An agent also makes them, but often by copying the defaults from a tutorial it has seen many times.

| Step | Decision | What can go wrong without you noticing |
|---|---|---|
| Loading data | Which matrix, which gene identifiers | Gene symbols and Ensembl IDs mixed up, duplicated genes merged or dropped |
| Quality control | Minimum genes per cell, maximum mitochondrial fraction | Thresholds made for fresh blood cells applied to nuclei from frozen brain tissue |
| Doublets | Whether to detect them at all | Doublets left in and later called a new cell state |
| Normalisation | Which method | Usually fine, but rarely explained |
| Feature selection | Number of variable genes | A default number used without checking |
| Dimensionality reduction | Number of principal components | Picked by habit, not by looking at the data |
| Batch and donor effects | Whether to correct, and how | Donors not taken into account, so donor differences look like disease differences |
| Clustering | Resolution | Too low and cell types merge, too high and noise becomes "subtypes" |
| Annotation | Which marker genes | Markers written from memory, some of them wrong or made up |
| Differential expression | Which test, and on what unit | Every cell treated as an independent sample, so p values look far stronger than they are |
| Writing | Methods and references | A methods section describing steps that were never run, or references that don't exist |

None of these mistakes will crash the code. That is the main point of this lesson. **A wrong analysis and a right analysis can look exactly the same from the outside.**

## Why agent output is so convincing

- The code is clean and well commented.
- The plots look like the ones in published papers.
- The summary is written in confident, fluent scientific language.
- Each step looks reasonable when you read it on its own.

We are used to treating these things as signs of quality, because for a human analyst they usually are. Someone who writes clean code and clear methods has normally thought about the analysis. For an agent, fluent output tells you very little about whether the decisions were right.

## What "trust" means in this course

In the coming lessons I judge the agents' work on four questions:

1. **Is it correct?** Do the results match a careful analysis of the same data?
2. **Is it transparent?** Can I see every decision, or are some hidden in the code?
3. **Is it honest about uncertainty?** Does it say when it is guessing?
4. **Is it reproducible?** If I run the same prompt again, do I get the same answer?

An agent can be useful even if it fails some of these. The goal is not to decide that agents are good or bad. It is to know which parts you can hand over and which parts you must check yourself.

## What I'm doing this week

I have given the first agent the Parkinson's disease midbrain dataset, and I'm running other tools on it with exactly the same prompt. The full setup is in [audit_protocol.md](../../audit_protocol.md). From next week, each lesson takes one stage of that output and reviews it.

## Try it yourself

Take any single-cell dataset you know well, or a small public one, and ask an AI assistant to analyse it. Then go through its output and write down, for every step in the table above:

- What did it decide?
- Did it tell you, or did you have to find it in the code?
- Would you have decided the same?

Most people are surprised by how many decisions they find that were never mentioned in the summary.

## Key points

- An agent doesn't just answer questions. It makes decisions on your data.
- Many of those decisions are not in the summary. They are in the code.
- Wrong analyses don't crash. They look just as convincing as right ones.
- Fluent, clean output is not evidence of a correct analysis.

## Next week

**Lesson 2: QC and filtering.** How many nuclei did each agent keep, which thresholds did it choose, and were they right for nuclei from frozen human brain?

---

Checklist for this lesson: [checklist.md](checklist.md)
