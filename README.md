# Can you trust an AI agent with your single-cell analysis?

A free, practical course for biologists who use AI agents for single-cell RNA-seq analysis, or are thinking about it.

AI agents can now load your data, write the code, run it and hand you plots and a written summary in a few minutes. The results usually look convincing. The question this course tries to answer is simple: are they right, and how would you know?

## How this course works

Instead of talking about AI in general, I tested it on a real analysis I had already done myself.

I gave AI agents the same single-nucleus RNA-seq data from human midbrain (Parkinson's disease and control donors, GEO accession [GSE157783](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE157783)) that I analysed for my own preprint ([doi: 10.5281/zenodo.22172961](https://doi.org/10.5281/zenodo.22172961)). I asked them to do the full analysis, from quality control to differential expression and a written methods section. I saved everything they produced, without editing.

Each week I review one stage of that output against my own analysis and against what an experienced analyst would do. Every lesson shows the agent's real output, my review, and a short checklist you can use on your own projects.

You don't need to code to follow the lessons. If you want to rerun things yourself, the code is included in each lesson folder.

## Lessons

| # | Lesson | Release |
|---|---|---|
| 1 | [What an AI agent actually does in an analysis](lessons/01-what-an-agent-does/README.md) | 23 December 2026 |
| 2 | QC and filtering | 30 December 2026 |
| 3 | Clustering and cell type annotation | 6 January 2027 |
| 4 | Differential expression | 13 January 2027 |
| 5 | Citations and methods text | 20 January 2027 |
| 6 | Reviewing agent output: a full checklist | 27 January 2027 |

New lessons are added every Wednesday.

## What is in this repository

- `lessons/` one folder per lesson, each with the lesson (`README.md`), my detailed review (`review.md`) and a checklist (`checklist.md`)
- `agent_runs/` (added with Lesson 2) everything each agent produced, unedited: its final answer, its own log of decisions and errors, every script it ran (failed versions included), its figures and its tables
- `reviewer_checks/` (added with Lesson 2) the code for every check I ran on the agents' work, so you can repeat my review
- [audit_protocol.md](audit_protocol.md) how the agent runs were done: the data, the prompt and the rules

## Who this is for

- Biologists who run, or plan to run, their own single-cell analysis with help from AI tools
- PIs and reviewers who need to judge analyses that were partly done by AI
- Bioinformaticians who want concrete examples to show colleagues

If you are new to single-cell analysis, my free [single-cell course](https://github.com/Noahfereydouni/single-cell-course) covers the basics first.

## About me

I'm Noah Fereydouni, PhD. I have worked with single-cell and spatial transcriptomics since 2018, first leading projects at Karolinska Institutet and later supporting scientists in industry as an application scientist. I also make short videos on single-cell analysis and AI tools on YouTube at [@DrNoahTests](https://www.youtube.com/@DrNoahTests).

Website: [noahfereydouni.github.io](https://noahfereydouni.github.io)

## Feedback

If you find a mistake, or you have seen an agent fail in a way I haven't covered, please open an issue. I would like this course to get better with every lesson.

## License

Lesson text is shared under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). Code is shared under the MIT License.
