<p align="center">
  <img width="100%" src="docs/hero.png" alt="BioDrop · RNA-seq for Claude Code · Bulk, single-cell and spatial" />
</p>

<h3 align="center">Pick a gene. Check every donor.</h3>

<p align="center">
  <a href="https://github.com/Nigmat-future/BioDrop/releases/download/v0.3.0/BioDrop-GSE52778.html"><strong>↓ Demo</strong></a> &nbsp; · &nbsp;
  <a href="#compare-models">Compare models</a> &nbsp; · &nbsp;
  <a href="#quickstart">Install</a> &nbsp; · &nbsp;
  <a href="#the-study">Study</a> &nbsp; · &nbsp;
  <a href="biodrop/README.md">中文</a>
</p>

Ask **Claude Code** to compare two groups. BioDrop builds an interactive RNA-seq report with donor-level plots, model comparisons and a separate AI reviewer for each of three checkpoints.

```text
/plugin install biodrop --marketplace Nigmat-future/BioDrop
```

## Did every donor respond?

We asked whether **CRISPLD2** expression rose in every donor after dexamethasone. Follow the lines in this public airway study.

[![Four views of the GSE52778 report. Select CRISPLD2 on the volcano plot, inspect FKBP5 in four paired donors, compare eight genes on a heatmap and check estimates against the paper.](docs/walkthrough.gif)](https://github.com/Nigmat-future/BioDrop/releases/download/v0.3.0/BioDrop-GSE52778.html)

<p align="center">
  <a href="https://github.com/Nigmat-future/BioDrop/releases/download/v0.3.0/BioDrop-GSE52778.html"><strong>Explore GSE52778 offline ↗</strong></a><br/>
  <sub>One HTML file · Model comparison and Methods in English · Other controls in Chinese · No installation needed</sub>
</p>

## Compare models

**Which genes cross the threshold?** Open the [offline demo](https://github.com/Nigmat-future/BioDrop/releases/download/v0.3.0/BioDrop-GSE52778.html) and select **Compare models**. The first list shows the 1,368 genes that passed BH-adjusted P < 0.05 in only one fit. Select a gene to inspect it, or use **Export TSV** to save every matching row.

[![The two fits share 2,369 significant genes. Another 40 pass only with the ERCC term and 1,328 only without it. The table shows log2 fold changes and adjusted P values side by side.](docs/models.png)](https://github.com/Nigmat-future/BioDrop/releases/download/v0.3.0/BioDrop-GSE52778.html)

Try **Both** and then **Opposite signs only**. None of the 2,369 shared hits switched direction. Change the filter to **All genes** and 2,081 estimates have opposite signs. All 2,081 missed the threshold in both fits. A change in sign alone gives little reason to infer a biological reversal.

## Quickstart

**1. Install** with the command above in Claude Code, then run `/reload-plugins`. Use a recent Claude Code with Python 3.11+ available as `python`. The skill checks [Python dependencies](biodrop/requirements.txt) on first use.

**2. Ask** in your own words. Try the built-in study first.

```text
/biodrop:analyze In GSE52778, did CRISPLD2 rise in every donor after dexamethasone?
```

**3. Challenge the answer.** Open the report. Follow the four paired lines. Leave out a donor to see how the mean log difference changes, or switch models to inspect a separate fit. Only the model switch uses a refit.

## The study

**Same eight samples. Two different gene lists.** A single technical term moved the count from **2,409** to **3,697** significant genes. Yet the estimate for CRISPLD2 barely changed, and expression rose in all four donors.

[![Two volcano plots comparing models with and without the ERCC label. CRISPLD2 was estimated at 6.14-fold and 6.20-fold, respectively.](docs/biodrop.png)](https://github.com/Nigmat-future/BioDrop/releases/download/v0.3.0/BioDrop-GSE52778.html)

Of 316 published hits, 295 matched uniquely. All 295 agreed in direction. The other 21 stay in the denominator. This is a reanalysis of the same study, so it cannot establish independent replication.

<details>
<summary><strong>Why can one label change the answer?</strong></summary>

[Himes et al. (2014)](https://doi.org/10.1371/journal.pone.0099625) studied human airway smooth muscle cells. This replay uses the [Bioconductor airway counts](https://bioconductor.org/packages/airway/) for the 18-hour dexamethasone and control arms of [GSE52778](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE52778). Both arms containing albuterol were excluded.

Only one donor pair changes GEO `ercc_mix` label. With that term in the model, the other three pairs identify the treatment contrast. The donor-only fit uses all four. Physical sequencing batches are unknown.

| PyDESeq2 model | CRISPLD2 fold change (95% Wald interval) | Genes with BH-adjusted P < 0.05 |
| --- | ---: | ---: |
| Donor + ERCC label + condition | 6.14× (4.70–8.04) | 2,409 |
| Donor + condition | 6.20× (5.00–7.67) | 3,697 |

Both fits warned about dispersion estimation. With just two and three residual degrees of freedom, respectively, the results are exploratory.

</details>

## What could stop a report?

| Checkpoint | A question the reviewer asks |
| :--- | :--- |
| **01　Design** | Are these independent donors, or many cells from the same person? |
| **02　Analysis** | Do the figures agree with the tables? Does the finding depend on one donor? |
| **03　Claims** | Does every sentence hold up against the actual estimates and uncertainty? |

Each stage uses a fresh read-only AI reviewer through the Claude Code Agent tool. A missing decision, changed evidence or an unsupported claim blocks the normal release command. A successful release produces an offline HTML report, result tables, editable PDF and SVG figures, 600 dpi TIFFs, Methods and a ZIP with checksums.

AI review helps identify weak reasoning. It cannot replace a statistical reviewer or establish clinical efficacy. The public example used three separate T3 review agents. The Claude Code plugin uses `biodrop:reviewer` and a `SubagentStop` hook.

## Bring your own data

Use de-identified, quality-controlled **human, non-infectious** count data for a two-group comparison. The biological replicate is the donor. [See the input format and a complete request](biodrop/references/inputs.md).

| Input | Question you can ask |
| --- | --- |
| Bulk RNA-seq | Which expression changes hold across paired donors? |
| Annotated single-cell RNA-seq | Within epithelial cells, which genes differ between groups? |
| Annotated spatial transcriptomics | Within a defined region, which genes shift across donors? |
| Organoid studies | Does the observed shift depend on a single donor after pooling nested samples? |

**GSE52778** is the built-in replay. For other GEO series, BioDrop can retrieve study metadata and available human raw count matrices. Sample identities, pairing and technical factors still need verification. Start from counts. Read alignment, cell clustering, spatial neighbourhood tests and causal inference are outside this release.

<details>
<summary><strong>Try a synthetic organoid study without a GEO download</strong></summary>

```text
/biodrop:analyze Show the simulated organoid demo. What changes when I leave out donor D04 for EPCAM?
```

The seeded demo previews the interface without issuing review decisions. To try it from a local checkout with the Python dependencies installed, run `python -B biodrop/scripts/run.py demo` and open the printed path.

</details>

<details>
<summary><strong>Manual installation, tests and privacy</strong></summary>

[Download the plugin ZIP](https://github.com/Nigmat-future/BioDrop/releases/download/v0.3.0/BioDrop-0.3.0.zip) and place the extracted `biodrop` directory under `~/.claude/skills/`, keeping the hidden `.claude-plugin` folder. Choose one installation method to avoid duplicate hooks. Check the manual install with `claude plugin details biodrop@skills-dir`.

To run the offline tests from a checkout, use a Python virtual environment.

```sh
python -m pip install -r biodrop/requirements.txt pytest
python -m pytest -q
```

Run the model comparison tests with Node.js 18+ using `node --test tests/models.test.js`.

The full GEO replay test requires the local study cache. The remaining tests use synthetic data and offline fixtures.

Count fitting and report rendering run locally. Claude Code and its agents process context according to your provider settings. Use data you are authorized to process. Inspect donor codes, normalized expression values, free text and reviewer notes before sharing. A local review receipt is a workflow check, not a digital signature.

</details>

[Input guide](biodrop/references/inputs.md) · [Reading the figures](biodrop/references/visual.md) · [Reviewer instructions](biodrop/agents/reviewer.md) · [Report an issue](https://github.com/Nigmat-future/BioDrop/issues)
