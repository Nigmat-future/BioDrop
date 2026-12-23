# BioDrop

**Ask an RNA-seq question in Claude Code. Trace the answer back to each donor.**

[**Download the interactive report ↗**](https://github.com/Nigmat-future/BioDrop/releases/download/v0.2.0/BioDrop-GSE52778.html) · [Install](#install) · [Bring your own data](#bring-your-own-data) · [中文指南](biodrop/README.md)

[![BioDrop reanalysis of GSE52778. In the same four donor pairs, 2,409 genes passed the adjusted P threshold with the ERCC label in the model and 3,697 without it. CRISPLD2 was estimated at 6.14-fold and 6.20-fold, respectively.](docs/biodrop.png)](https://github.com/Nigmat-future/BioDrop/releases/download/v0.2.0/BioDrop-GSE52778.html)

> **Would you trust the longer gene list?** In this study, changing one technical term moved the count from **2,409** to **3,697**. The estimate for **CRISPLD2** barely changed. All four donors showed higher expression with dexamethasone.

Open the downloaded HTML locally. Switch models, click a gene, then follow the paired lines. The [public example](https://github.com/Nigmat-future/BioDrop/releases/tag/v0.2.0) has Chinese controls, an English Methods section and no server dependency.

## Install

In Claude Code, run

```text
/plugin install biodrop --marketplace Nigmat-future/BioDrop
```

Run `/reload-plugins` or start a new session. Use a recent Claude Code with **Python 3.11+** available as `python`. BioDrop checks [dependencies](biodrop/requirements.txt) on first use and can set up a project virtual environment. The reviewed workflow needs the Agent tool and the bundled hook.

## Try the study

```text
/biodrop:analyze In GSE52778, did CRISPLD2 rise in every donor after dexamethasone? Compare with the paper.
```

| Try this | What to look for |
| --- | --- |
| **Switch the model** | Compare two fitted estimates and their 95% Wald intervals. The dots in the plots represent the same 22,369 tested genes. |
| **Leave one donor out** | Watch the mean log-expression difference change. This diagnostic keeps normalization fixed and does not refit the model. |
| **Check the paper** | Of 316 published hits, 295 had unique matches. All 295 agreed in direction. The other 21 remain visible in the denominator. |
| **Open a claim** | Read the reviewer's reason and limitation. Select a gene to return to the evidence. |

<details>
<summary><strong>Why can one label change the answer?</strong></summary>

[Himes et al. (2014)](https://doi.org/10.1371/journal.pone.0099625) studied human airway smooth muscle cells. This replay uses the [Bioconductor airway counts](https://bioconductor.org/packages/airway/) for the 18-hour dexamethasone and control arms of [GSE52778](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE52778). Both arms containing albuterol were excluded.

Only one donor pair changes GEO `ercc_mix` label. With that term in the model, the other three pairs identify the treatment contrast. The donor-only fit uses all four. Physical sequencing batches are unknown.

| PyDESeq2 model | CRISPLD2 fold change (95% Wald interval) | Genes with BH-adjusted P < 0.05 |
| --- | ---: | ---: |
| Donor + ERCC label + condition | 6.14× (4.70–8.04) | 2,409 |
| Donor + condition | 6.20× (5.00–7.67) | 3,697 |

Both fits warned about dispersion estimation. With just two and three residual degrees of freedom, respectively, the results are exploratory. Agreement with the paper measures overlap within one study. Independent replication would require new data.

</details>

## Three reviews before release

**Study design → Statistical results and figures → Individual claims**

Each stage runs a fresh read-only reviewer. A missing decision, changed evidence or an unsupported claim blocks the normal release command. A successful release produces an offline HTML report, result tables, editable PDF and SVG figures, 600 dpi TIFFs, Methods and a ZIP with checksums.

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

[Download the plugin ZIP](https://github.com/Nigmat-future/BioDrop/releases/download/v0.2.0/BioDrop-0.2.0.zip) and place the extracted `biodrop` directory under `~/.claude/skills/`, keeping the hidden `.claude-plugin` folder. Choose one installation method to avoid duplicate hooks. Check the manual install with `claude plugin details biodrop@skills-dir`.

To run the offline tests from a checkout, use a Python virtual environment.

```sh
python -m pip install -r biodrop/requirements.txt pytest
python -m pytest -q
```

The full GEO replay test requires the local study cache. The remaining tests use synthetic data and offline fixtures.

Count fitting and report rendering run locally. Claude Code and its agents process context according to your provider settings. Use data you are authorized to process. Inspect donor codes, normalized expression values, free text and reviewer notes before sharing. A local review receipt is a workflow check, not a digital signature.

</details>

[Input guide](biodrop/references/inputs.md) · [Reading the figures](biodrop/references/visual.md) · [Reviewer instructions](biodrop/agents/reviewer.md) · [Report an issue](https://github.com/Nigmat-future/BioDrop/issues)
