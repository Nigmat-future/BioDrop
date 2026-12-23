# Input contract

Place request.json alongside the data or use paths relative to that JSON. Example for a curated study:

```json
{
  "question": "在同一批供者中，两个时间点的上皮细胞表达有何不同？",
  "counts": "counts.tsv",
  "metadata": "metadata.tsv",
  "raw_counts_confirmed": true,
  "provenance": "Replace with the actual source of raw counts, prior QC, annotation, exclusions and batch information.",
  "modality": "single",
  "groups": ["early", "late"],
  "design": "paired",
  "context": "organoid",
  "level": "advanced",
  "subset": "Epithelial",
  "features": []
}
```

- Counts CSV/TSV = gene rows, first header gene, remaining headers observation IDs, unnormalized, nonnegative integer counts. Metadata CSV/TSV = one row per ID. For annotated H5AD omit metadata, use obs_names as ID, var_names as genes, obs as metadata, layers["counts"] as raw counts. H5AD is read into memory, sparse matrices stay sparse through aggregation. Check available RAM. Do not read untrusted pickle files or assume .X, TPM, integrated data or rounded values are raw.
- All modes require id, donor, group, batch. Only use a single shared batch label when documented. Use globally unique, de-identified identifiers. groups is [reference, target]. paired = every donor in both groups, independent = disjoint donors. Additional confounders, partial pairing or mixed batches per donor/group require separate modeling. Never discard inconvenient donors or batches to force a fit.
- bulk = one library per donor/group. For compatible technical libraries only, confirm pooling and add pool_confirmed true. single = cells with cell_type. spatial = spots with section, region and finite x, y unique within section. Use a single prespecified subset (exact cell_type or region) when appropriate. Omit subset for an explicitly pooled question. Raw spatial autocorrelation, segmentation, cluster discovery and neighbourhood testing are outside the model. Do not claim them. Keep all genes for normalization.
- context = tissue or organoid. For organoids supply globally unique line and organoid IDs as well as donor. Document sample nesting and balance. Multiple organoids are pooled within donor/group, not counted as extra subjects. Report unequal contributions. Never conclude organ function or maturation from expression alone.
- level = basic or advanced. features = 0–8 exact gene IDs for display only. If empty the six smallest valid adjusted P values are shown as exploratory. Do not label data-driven choices prespecified. Run one prespecified contrast per analysis. Repeated subgroup searches require a joint multiplicity plan outside the built-in procedure.
- The conservative minimums of 3 donors/group, 2 residual degrees of freedom and 20 retained genes are implementation guardrails, not a power analysis. Evaluate adequacy separately.
- Use the original design question in the report, strip private identifiers. The run folder includes absolute paths and local metadata. Share only approved, inspected exports.

## Optional robustness and publication inputs

- `"sensitivity": true` requests one reduced fit that omits the technical term if present. Both fits retain the same starting samples, genes and direction. The paired model retains donor. The independent model has only condition. The output stem is paired-only in either case. Check actual valid tests and missing values separately. Never select the larger hit list as the preferred model.
- `"include_profiles": true` permits embedding all tested genes' normalized donor values in the HTML, up to one million values. Set this only for public or explicitly authorized exports. Otherwise only displayed genes have profiles. All tested genes still have searchable aggregate results.
- To compare a published table supply `"publication":{"kind":"standard","table":"paper.tsv","mapping":"mapping.tsv","groups":["vehicle","treatment"],"doi":"..."}`. Paths are relative to the request. Use the paper's reference and target labels in analysis order. The input must contain one contrast. The standard TSV columns are reference, target, symbol, log2FoldChange (target divided by reference on a log2 scale), padj, significant (yes/no) and status (OK for usable rows). Alternatively use kind cuffdiff with its original tab-delimited gene_exp.diff or .gz, sample_2 over sample_1. A reversed contrast is flipped explicitly. No combining studies or changing hit thresholds.
- Mapping columns are ensembl, symbol, annotation_id and gene. The first and third must agree, and gene is the count matrix row name. Only unique, unambiguous identifiers are compared. The full original hit denominator is preserved in published.tsv, including unmapped hits. For the scatterplot, Cuffdiff numeric limit placeholders are excluded. Check comparison.json for comparison counts, rank statistics across all comparable records and limitations. Coverage and agreement measure same-study overlap only.

## GEO

GSE52778 follows Himes et al., [PLOS ONE (2014)](https://doi.org/10.1371/journal.pone.0099625). The preset uses the versioned Bioconductor airway counts, excludes both albuterol arms and cross-checks identifiers against GEO, SRA and ENA. Do not substitute the current NCBI matrix. The ercc_mix label is a technical proxy. The adjusted treatment contrast is identified by three pairs. The reduced fit uses all four. For other studies read inventory.json, check the scope and build a traceable mapping from the actual metadata. For an NCBI count matrix decompress locally, retain GeneID values as strings, rename the first header gene and verify every GSM column against the sample sheet. Keep the original download intact.
