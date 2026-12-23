"""Narrow, donor-level contrasts in previously curated human RNA count matrices."""

import csv
import hashlib
import json
import platform
import warnings
from importlib.metadata import version
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import sparse


def check(ok, why):
    if not ok:
        raise ValueError(why)


def digest(path):
    with open(path, "rb") as f:
        return hashlib.file_digest(f, "sha256").hexdigest()


def dump(path, value):
    path.write_text(
        json.dumps(value, indent=2, ensure_ascii=False, allow_nan=False),
        encoding="utf-8",
    )


def read(path):
    return json.loads(path.read_text(encoding="utf-8-sig"))


def table(path):
    sep = "\t" if path.suffix.lower() == ".tsv" else ","
    with path.open(encoding="utf-8-sig", newline="") as f:
        labels = next(csv.reader(f, delimiter=sep))
    check(
        len(set(labels)) == len(labels) and all(labels),
        "Blank or duplicate column names",
    )
    df = pd.read_csv(path, sep=sep, dtype=str, keep_default_na=False)
    check(
        len(df.columns) == len(labels) and isinstance(df.index, pd.RangeIndex),
        "Malformed table",
    )
    return df


def source(cfg):
    path = Path(cfg["counts"])
    if path.suffix.lower() == ".h5ad":
        import anndata

        a = anndata.read_h5ad(path)
        check(
            "counts" in a.layers,
            "Expected raw counts in layers['counts']. Never infer counts from X.",
        )
        obs = a.obs.copy()
        obs["id"] = a.obs_names
        return obs.reset_index(drop=True), a.var_names, a.layers["counts"]
    obs = table(Path(cfg["metadata"]))
    genes = table(path)
    check(genes.columns[0] == "gene" and "id" in obs, "Expected gene and id headers")
    check(set(genes.columns[1:]) == set(obs.id), "Matrix and metadata IDs differ")
    return obs, pd.Index(genes.gene), genes[obs.id].to_numpy(dtype=float).T


def prepare(cfg, d):
    mode = cfg["modality"]
    check(mode in ("bulk", "single", "spatial"), "Unknown modality")
    check(cfg["level"] in ("basic", "advanced"), "Unknown level")
    check(cfg["design"] in ("paired", "independent"), "Specify paired or independent")
    check(cfg["context"] in ("organoid", "tissue"), "Expected tissue or organoid")
    check(cfg["raw_counts_confirmed"] is True, "Need provenance for raw counts")
    check(
        cfg["question"].strip() and cfg["provenance"].strip(),
        "Supply question and provenance",
    )
    check(
        isinstance(cfg["groups"], list) and len(cfg["groups"]) == 2,
        "Expected two ordered groups",
    )
    ref, target = cfg["groups"]
    check(
        ref != target and all(isinstance(s, str) and s.strip() for s in (ref, target)),
        "Invalid groups",
    )
    obs, genes, x = source(cfg)
    needed = ["id", "donor", "group", "batch"]
    if mode == "single":
        needed += ["cell_type"]
    if mode == "spatial":
        needed += ["section", "region", "x", "y"]
    if cfg["context"] == "organoid":
        needed += ["line", "organoid"]
    for k in needed:
        check(k in obs and not obs[k].isna().any(), f"Missing metadata: {k}")
        obs[k] = obs[k].astype(str)
        check(
            obs[k].eq(obs[k].str.strip()).all()
            and not obs[k]
            .str.strip()
            .str.lower()
            .isin(["", "nan", "na", "null", "none", "unknown", "?"])
            .any()
            and not obs[k].str.contains(r"[\t\n\r]").any(),
            f"Blank or unknown {k}",
        )
    check(
        obs.id.is_unique
        and genes.is_unique
        and not genes.isna().any()
        and all(str(g).strip() and not set(str(g)) & set("\r\n\t") for g in genes),
        "Invalid or duplicate IDs",
    )
    check(set(obs.group) == {ref, target}, "Provide exactly the declared groups")
    data = x.data if sparse.issparse(x) else np.asarray(x)
    check(
        np.isfinite(data).all()
        and (data >= 0).all()
        and (data < 2**40).all()
        and (np.floor(data) == data).all(),
        "Need finite, nonnegative integer raw counts",
    )
    check((np.asarray(x.sum(axis=1)) > 0).all(), "Zero library, review upstream QC")
    notes = []
    if mode == "spatial":
        obs[["x", "y"]] = obs[["x", "y"]].astype(float)
        check(
            np.isfinite(obs[["x", "y"]]).all().all()
            and not obs.duplicated(["section", "x", "y"]).any(),
            "Invalid or duplicated spatial coordinates in a section",
        )
        check(
            obs.groupby("section").donor.nunique().max() == 1,
            "Section maps to multiple donors",
        )
    if cfg["context"] == "organoid":
        check(
            obs.groupby("line").donor.nunique().max() == 1
            and obs.groupby("organoid").line.nunique().max() == 1,
            "Inconsistent line / organoid nesting",
        )
    strata = {"single": "cell_type", "spatial": "region"}
    keep = np.ones(len(obs), dtype=bool)
    if cfg.get("subset"):
        check(mode in strata, "Subset only for annotated single-cell or spatial data")
        keep = obs[strata[mode]].eq(cfg["subset"]).to_numpy()
    check(keep.any(), "No observations in requested subset")
    ids = ["donor", "group"]
    original = obs.groupby(ids).size()
    selected = obs.loc[keep].copy()
    if (
        cfg["context"] == "organoid"
        and cfg["design"] == "paired"
        and selected.groupby("line").group.nunique().min() < 2
    ):
        notes.append("纳入的细胞系未能逐一跨组配对，组别和细胞系的影响可能混在一起。")
    by = selected.groupby(ids, sort=True)
    check(
        len(by) == len(original),
        "An entire donor/group is absent after subsetting. Review selection.",
    )
    check(
        by.batch.nunique().max() == 1,
        "Multiple batches in a donor/group require a custom model",
    )
    units = by.size().rename("used").to_frame()
    units["available"] = original
    units["batch"] = by.batch.first()
    for key in ("organoid", "line", "section"):
        if key in needed:
            units[key + "_n"] = by[key].nunique()
    units = units.reset_index()
    if mode == "bulk":
        check(
            units.used.max() == 1 or cfg.get("pool_confirmed") is True,
            "Confirm that pooling within donor/group is appropriate before summing bulk libraries",
        )
    assignment = sparse.csr_matrix(
        (
            np.ones(len(selected), dtype=np.int64),
            (by.ngroup().to_numpy(), np.arange(len(selected))),
        ),
        shape=(len(units), len(selected)),
    )
    totals = assignment @ x[keep].astype(np.int64)
    values = totals.toarray() if sparse.issparse(totals) else np.asarray(totals)
    check((values >= 0).all(), "Overflow in aggregated counts")
    units.index = [f"U{i + 1:03}" for i in range(len(units))]
    matrix = pd.DataFrame(values, index=units.index, columns=genes)
    units["library"] = values.sum(axis=1)
    paired = cfg["design"] == "paired"
    check(
        (units.groupby("donor").size() == (2 if paired else 1)).all(),
        "Declared pairing contradicts donor IDs",
    )
    cond = units.group.eq(target).astype(int)
    factors = pd.DataFrame({"intercept": 1, "condition": cond}, index=units.index)
    terms = []
    if paired:
        terms.append("donor")
    if units.batch.nunique() > 1 and not (
        paired and units.groupby("donor").batch.nunique().max() == 1
    ):
        terms.append("batch")
    for key in terms:
        factors = factors.join(
            pd.get_dummies(units[key], prefix=key, drop_first=True, dtype=int)
        )
    size = [int((units.group == g).sum()) for g in (ref, target)]
    if min(size) < 3:
        notes.append("每组不足 3 位独立供者。本版本仅展示样本，不估计组间差异。")
    if np.linalg.matrix_rank(factors.to_numpy(dtype=float)) < factors.shape[1]:
        notes.append("组别与供者或批次混杂，无法区分各自的影响。")
    if len(units) - factors.shape[1] < 2:
        notes.append("剩余自由度不足，无法可靠估计误差。")
    if not ((matrix > 0).all(axis=0) & (matrix.sum(axis=0) >= 10)).any():
        notes.append("没有在各样本中均非零的基因，默认比值归一化不可用。")
    if (matrix.sum(axis=0) >= 10).sum() < 20:
        notes.append("过滤后不足 20 个基因，本版本不对小型靶向面板拟合离散度。")
    dump(d / "request.json", cfg)
    matrix.to_csv(d / "counts.tsv", sep="\t", index_label="unit")
    units.to_csv(d / "units.tsv", sep="\t", index_label="unit")
    summary = dict(
        observations=len(obs),
        retained=len(selected),
        donors=int(units.donor.nunique()),
        n=size,
        units=len(units),
        genes=len(genes),
        batches=int(units.batch.nunique()),
        libraries=[int(units.library.min()), int(units.library.max())],
        formula="~ " + " + ".join(terms + ["condition"]),
        residual_df=int(
            len(units) - np.linalg.matrix_rank(factors.to_numpy(dtype=float))
        ),
        within_pair_changes=int((units.groupby("donor").batch.nunique() > 1).sum())
        if paired
        else None,
        blockers=notes,
        sources={k: digest(cfg[k]) for k in ("counts", "metadata") if k in cfg},
        versions={
            k: version(k)
            for k in ("numpy", "scipy", "pandas", "pydeseq2", "matplotlib")
        },
        python=platform.python_version(),
    )
    if mode == "spatial":
        summary["sections"] = int(selected.section.nunique())
        obs[["section", "x", "y"]].assign(included=keep.astype(int)).to_csv(
            d / "locations.tsv", sep="\t", index=False
        )
    if cfg["context"] == "organoid":
        summary.update(
            lines=int(selected.line.nunique()),
            organoids=int(selected.organoid.nunique()),
        )
    dump(d / "summary.json", summary)
    return summary


def frames(d):
    kw = dict(sep="\t", index_col=0, keep_default_na=False)
    return pd.read_csv(d / "counts.tsv", **kw), pd.read_csv(
        d / "units.tsv", dtype=str, **kw
    )


def analyse(d, out):
    from pydeseq2.dds import DeseqDataSet
    from pydeseq2.ds import DeseqStats

    cfg, plan = read(d / "request.json"), read(d / "summary.json")
    check(not plan["blockers"], "Design blocked. Do not test.")
    matrix, units = frames(d)
    ref, target = cfg["groups"]
    meta = units[["donor", "batch"]].copy()
    for key in meta:
        meta[key] = ["s" + str(i) for i in pd.factorize(meta[key])[0]]
    meta["condition"] = np.where(units.group.eq(target), "target", "reference")
    matrix = matrix.loc[:, matrix.sum(axis=0) >= 10]
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always")
        fit = DeseqDataSet(
            counts=matrix, metadata=meta, design=plan["formula"], n_cpus=1, quiet=True
        )
        fit.deseq2()
        test = DeseqStats(
            fit,
            contrast=["condition", "target", "reference"],
            alpha=0.05,
            independent_filter=False,
            n_cpus=1,
            quiet=True,
        )
        test.summary()
    tab = test.results_df.copy()
    tab["low"] = tab.log2FoldChange - 1.959964 * tab.lfcSE
    tab["high"] = tab.log2FoldChange + 1.959964 * tab.lfcSE
    tab = tab.sort_values("padj", na_position="last", kind="stable")
    tab.to_csv(out / "effects.tsv", sep="\t", index_label="gene")
    valid = tab.replace([np.inf, -np.inf], np.nan).dropna(
        subset=["low", "high", "padj"]
    )
    check(len(valid) > 0, "No valid tests. Inspect model diagnostics.")
    focus = cfg.get("features", [])
    check(
        isinstance(focus, list) and len(focus) <= 8 and len(set(focus)) == len(focus),
        "Expected 0–8 unique features",
    )
    check(
        all(g in valid.index for g in focus),
        "Some requested genes are unavailable or untestable. Review effects.tsv",
    )
    shown = focus or valid.head(6).index.tolist()
    norm = pd.DataFrame(
        fit.layers["normed_counts"], index=units.index, columns=matrix.columns
    )
    norm[shown].to_csv(out / "expression.tsv", sep="\t", index_label="unit")
    diag = units.copy()
    diag["size_factor"] = np.array(fit.obs["size_factors"])
    diag.to_csv(out / "normalization.tsv", sep="\t", index_label="unit")
    metrics = dict(
        tested=len(valid),
        filtered=plan["genes"] - matrix.shape[1],
        unavailable=matrix.shape[1] - len(valid),
        hits=int((valid.padj < 0.05).sum()),
        higher=int(((valid.padj < 0.05) & (valid.log2FoldChange > 0)).sum()),
        lower=int(((valid.padj < 0.05) & (valid.log2FoldChange < 0)).sum()),
        shown=shown,
        selection="requested" if focus else "lowest adjusted P",
        warnings=sorted(
            set(
                str(w.message)
                for w in caught
                if not issubclass(w.category, (FutureWarning, DeprecationWarning))
            )
        ),
    )
    if cfg["level"] == "advanced":
        z = np.log2(norm[shown] + 1)

        def delta(frame):
            labels = units.loc[frame.index, "group"]
            return frame[labels.eq(target)].mean() - frame[labels.eq(ref)].mean()

        full = delta(z)
        loo = pd.DataFrame(
            {
                donor: delta(z.loc[units.donor != donor])
                for donor in units.donor.unique()
            }
        ).T
        loo.to_csv(out / "omit-donor.tsv", sep="\t", index_label="omitted")
        metrics["direction"] = {
            g: dict(
                total=len(loo),
                mean_difference=float(full[g]),
                concordant=int(((loo[g] * full[g]) > 0).sum()),
            )
            for g in shown
        }
    dump(out / "summary.json", metrics)
    return metrics
