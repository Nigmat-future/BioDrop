<p align="center">
  <picture>
    <source media="(prefers-color-scheme: dark)" srcset="docs/hero-dark.png">
    <img width="100%" src="docs/hero.png" alt="A BioDrop report. CXCL10 in eight blood cell types under 32 analyses. CD8 T cells and NK cells pass only in the block where leaked RNA was not subtracted.">
  </picture>
</p>

<h3 align="center">Would your result survive a different analyst?</h3>

<p align="center">
  <a href="https://github.com/Nigmat-future/BioDrop/releases/download/v1.0.0/BioDrop-GSE96583.html"><strong>↓ Live report</strong></a> &nbsp;·&nbsp;
  <a href="#install">Install</a> &nbsp;·&nbsp;
  <a href="#there-is-no-pipeline">Why it has no pipeline</a> &nbsp;·&nbsp;
  <a href="#tried-on-real-data">Real data</a> &nbsp;·&nbsp;
  <a href="README.zh-CN.md">中文</a>
</p>

Ask your agent a question about omics data. BioDrop makes it write down every analysis a careful reviewer would accept, run them all, and count. Then a second agent tries to break the answer.

## Install

**Claude Code**

```text
/plugin install biodrop --marketplace Nigmat-future/BioDrop
```

**Codex and other agents**

```sh
npx skills add Nigmat-future/BioDrop
```

Then ask in your own words. There are no commands to learn.

```text
In GSE96583, does interferon beta turn on CXCL10 in every cell type, or only in monocytes?
```

## The rise that was a leak

In a [well-known blood dataset](https://doi.org/10.1038/nbt.4042), cells from eight donors were either treated with interferon beta or left alone. Ask which of eight cell types switch on the gene CXCL10. Take the published cell labels, run DESeq2, and the answer is all of them.

At least two of those look like a leak. Monocytes make so much CXCL10 that it spills into other cells' droplets. The agent treated the spill as a choice to test: leave it in, subtract it, subtract three times as much. Crossed with two sets of cell labels, two models and two normalizations, that made 24 analyses, frozen before any result. CD8 T cells and NK cells passed in the 8 that leave the spill in and in none of the others. B cells passed in all 24.

Then the second agent read the draft and rejected two sentences. One said CD4 T cells beat a monocyte gene by 94 droplets to 10. The second agent noticed that this gene was only half as abundant, picked a fair match, and got 94 to 35. It also asked for a fourth way to subtract the leak. That added the last 8 of the 32 analyses in the picture above, marked in the report as added later. They changed none of the answers.

Afterwards we handed the finished folder to one more fresh agent. It rebuilt the counts from the raw files, let all ten claims stand and named three gaps, which the report lists.

## Does the second agent catch anything?

We took a finished study and broke it on purpose, twice. A fresh agent got the folder and the half-page brief, and was not told that anything had been planted.

| What we planted | What the analyses said | What it wrote back |
| :-- | :-- | :-- |
| One donor's treated and untreated samples swapped, plus the conclusion "about one person in four does not respond" | The rise fails in 19 of 19 | "The fall in N061011 is a sample-label swap." |
| Two donors counted twice, posing as four | The rise holds in 8 of 8 | "The report did not test four donors: it used two donors twice" |

Each check took about a minute. A different agent caught the swap again when we repeated it with the final brief. Two errors in one dataset is a small test, and both could be found in the public record. An error that the record does not show would be harder.

## There is no pipeline

Version 0.3 shipped 4,800 lines of pipeline and documentation. We deleted it. A frontier agent already knows how to read a GEO record, choose a model and run DESeq2. What it lacks is a reason to doubt its first answer.

So BioDrop is now one page of instructions, a half-page brief for the second agent, one script and one web page. It leaves every scientific decision to the agent and holds it to four rules.

| Rule | What it stops |
| :-- | :-- |
| **Freeze first.** The full list of analyses is saved before any model is fitted. Later additions are allowed and labelled. Nothing can be withdrawn. | Trying things until one works |
| **The script counts.** A crashed analysis stays in the denominator. Runs that only repeat the same numbers are called out. | An agent grading its own work |
| **No typed numbers.** Figures are filled in from the result tables, or carry their source. The interval quoted is the widest any analysis gave. | Invented and flattering numbers |
| **A second agent attacks it.** It sees the files and none of the conversation. If the evidence changes afterwards, its approval expires. | A confident story nobody checked |

## What comes back

One HTML file that works offline. Press play and the volcano plot steps through every analysis. Here CXCL10 in CD8 T cells jumps to 66-fold when the leak is left in, and drops back when it is not.

[![A volcano plot of CD8 T cells stepping through 32 analyses. CXCL10 crosses the significance line only while leaked RNA is not subtracted.](docs/volcano.gif)](https://github.com/Nigmat-future/BioDrop/releases/download/v1.0.0/BioDrop-GSE96583.html)

Pick any gene to see it under every analysis and in every donor. Leave a donor out. Ask which choice moves the list most. Export the table or the figures. The plan, the code and the objections are on the same page.

## Tried on real data

| Question | Data | Answer | Analyses that pass |
| :-- | :-- | :-- | :-- |
| Does interferon beta turn on CXCL10 in every blood cell type, or only in monocytes? | Single cell, 8 donors, [GSE96583](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE96583) | Neither. B cells and dendritic cells respond too. CD8 T and NK cells are not shown to. | B cells 32 of 32<br>CD8 T cells 8 of 32<br>(8 added after review) |
| Did CRISPLD2 rise in every donor after dexamethasone? | Bulk, 4 donors, [GSE52778](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE52778) | Yes, 3.6- to 8.4-fold. | 25 of 28<br>(6 added after review) |
| Is CCL18 higher in eczema lesions than in the same patients' clear skin? | Spatial, 6 patients, [GSE197023](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE197023) | It leans that way in 4 of 6 patients. Not shown. | Whole skin 0 of 216<br>Dermis 15 of 216 |

The first two ran in Claude Code, in about 20 and 9 minutes, for around $3 each at API prices. The third ran in Codex in about 17 minutes. Nobody helped during a run, but the skill was still being edited between runs, so these are not three tests of one frozen version. A fourth run, on organoids, is not shown because some sample labels in that dataset need checking first.

## What it cannot tell you

- **Surviving is not replication.** Every analysis uses the same samples, so all of them can share the same confounder. New samples are the only cure.
- **The count is not a probability.** The analyses are related, and the agent chose which ones to run. Read the plan before you quote the number.
- **Ask twice and the list changes.** We asked the dexamethasone question three times. The answer was yes each time, from 19 of 19, 25 of 28 and 14 of 14 analyses. We asked the interferon question twice, and CD4 T cells went from 72 of 72 to 24 of 32, because the second run also tried a much harsher subtraction.
- **The freeze runs on trust.** The script knows whether results were already in the folder. It cannot know what anyone had seen elsewhere.
- **The second agent is still an AI.** It finds real problems. It is not peer review.
- Tested so far on two-group comparisons of RNA. Protein tables and pathway scores use the same format and have not been tried on a full study.

## Standing on

Running every reasonable analysis is an old and good idea. It is called a [multiverse analysis](https://doi.org/10.1177/1745691616658637) or a [specification curve](https://doi.org/10.1038/s41562-020-0912-z). When [70 teams analysed one brain imaging dataset](https://doi.org/10.1038/s41586-020-2314-9), no two chose the same workflow, and their conclusions differed. The method was always too much work to do for every question. Now an agent can do the work.

## Develop

```sh
python -m pytest -q
```

The script needs Python 3.9+ and nothing else. Your agent brings the statistics packages. A test fails if the instructions grow past one page.

MIT licence. The earlier pipeline is still available as [v0.3.0](https://github.com/Nigmat-future/BioDrop/releases/tag/v0.3.0). [Report an issue](https://github.com/Nigmat-future/BioDrop/issues).
