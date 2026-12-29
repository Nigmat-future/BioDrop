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
  <a href="#how-the-research-loop-works">Research loop</a> &nbsp;·&nbsp;
  <a href="#finding-independent-cohorts">Independent cohorts</a> &nbsp;·&nbsp;
  <a href="#tried-on-real-data">Real data</a> &nbsp;·&nbsp;
  <a href="README.zh-CN.md">中文</a>
</p>

Ask your agent an omics question. BioDrop compares defensible analyses, finds the choices that change the answer, and tests new leads against the other fits. The agent follows up, then an independent reviewer checks the evidence. Each round stays in one offline report.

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
Find what changes the answer. Show one new lead and try to disprove it.
```

## How the research loop works

The agent retrieves data, chooses models, writes and runs the fitting code, investigates the results and gets an independent review. The local script freezes the plan, runs comparisons, selects a follow-up and records the outcome. It never runs commands found in the study. The existing `freeze` and `build` commands still work for standalone studies.

1. **Explain disagreement.** For each claim, compare fits that differ in exactly one choice. Open the two run IDs to see the same feature in each. Counts are descriptive. The same fit can occur in several comparisons.
2. **Explore beyond the question.** From the default fit, take up to three additional features per layer with BH-adjusted P below 0.05. Exclude named targets and claims. Check each lead in every other analysis, including unit omissions. Flag reversals, attenuation and missing checks. Retention requires all checks to keep the direction and at least half the original effect magnitude on the fitted scale. This exploratory convention says nothing about significance in other fits or independent replication.
3. **Investigate.** The next question comes from an influential unit, a missing test, a matched disagreement, incomplete pairing, a new lead or a need for outside evidence. The agent examines the source, adds a justified test or explains the limit. New runs are labelled. The original and updated counts remain visible.
4. **Review and revise.** A fresh agent can require a correction or another analysis. Changes to fit tables, claims, analysis scripts, follow-up or computed findings invalidate the earlier approval. Stop with objections visible if the budget runs out. No approval is generated locally.

### Replaying a folder

Run the following from [the skill directory](biodrop/skills/analyze). Python 3.9+ and its standard library suffice for the script. The agent supplies its statistical tools.

```sh
python biodrop.py loop STUDY
```

Start with an empty directory or a copy of a study. Follow `next.action` in `loop.json` and repeat the same command after each change. The [agent instructions](biodrop/skills/analyze/SKILL.md) specify the tables. A missing plan, fit or claim queues work without inventing results. At `investigate`, save `followup.json` with `from` copied from `next.source` and a `reason` describing the check and result. Add choices before fitting them. At `review`, a separate agent uses [the review brief](biodrop/skills/analyze/skeptic.md). Handle `revise` before resubmitting. An unchanged rerun consumes no round. The limit is four distinct evidence snapshots. When work stalls, disclose what remains unresolved. Only `complete` represents a current, unopposed review.

### Finding independent cohorts

Ask the agent to validate the leads from a reviewed GEO study in independent cohorts. Set `cohort` to the original GSE accession before freezing the discovery study. The agent searches by design, checks recruitment and pairing, and locks the external comparisons before fitting. All leads remain in the Holm family, including missing measurements. Direct replication, related designs and interactions are reported separately. A fresh agent reviews the external evidence.

From the skill directory run `python biodrop.py replicate SOURCE OUT --query "GEO search terms"`. Multiple queries are allowed. The initial search sends the source GSE accession and design terms to NCBI. Rerun without search terms to use the cached records offline. Follow the [independent cohort workflow](biodrop/skills/analyze/replication/guide.md) and the action in `replication.json`. Open `OUT/validation.html` for the results. The discovery folder stays unchanged. The script blocks shared GSM identifiers and BioProjects. Different public identifiers alone cannot rule out participant overlap.

For example, if a follow-up measurement is lower after training, ask the agent to test two possible explanations.

```text
Could the response peak be lower, or did we sample at a different point in the response?
Find studies that measured the same participants at several times before and after training.
Keep other cohorts separate and show which explanations still fit the observed time points.
```

A single reading can establish a difference at that time. Locating a peak requires measurements around it. When a study only measures people who already train, it can describe their response over time but cannot show whether training shifted the peak.

### Optional learning between studies

Set a stable `cohort` in the plan before the first freeze and pass `--memory DIR` to every loop call. Keep that directory private. Use one identifier for overlapping samples. BioDrop cannot infer overlap. Without this option there is no shared store.

Three policies rank the same initial pool by lowest adjusted P, largest absolute effect or strongest direction-adjusted interval bound. Each proposes up to three per layer. Replay scores the fraction retained under the other fits. A reviewed, on-time study with no failed runs, one omission per unit and at least one lead contributes once. A file named with a hash of the cohort ID contains only a timestamp, version and counts. The hash does not anonymize a guessable ID.

The policy is fixed on entry. Excluding the current cohort, at least three prior cohorts are required. The best rule by mean fraction over earlier cohorts must beat the adjusted-P baseline there and on the most recent cohort separately. Otherwise the baseline stays. A change affects exploratory ordering only. The evidence is too limited to infer general superiority. The studies below describe the earlier release.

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

## Who makes the scientific decisions?

Version 0.3 shipped 4,800 lines of pipeline and documentation. We deleted it. A frontier agent already knows how to read a GEO record, choose a model and run DESeq2. What it lacks is a reason to doubt its first answer.

The core workflow uses a short agent brief, a separate review brief, one script and one web page. The optional GEO module has its own search, validation report and review guide. The agent chooses the statistical models under four constraints.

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

The core script needs Python 3.9+ and the standard library. GEO search uses HTTPS. If the Windows certificate store cannot load, configure SSL_CERT_FILE or install certifi. Your agent brings the statistics packages. A test limits the length of the core instructions.

MIT licence. The earlier pipeline is still available as [v0.3.0](https://github.com/Nigmat-future/BioDrop/releases/tag/v0.3.0). [Report an issue](https://github.com/Nigmat-future/BioDrop/issues).
