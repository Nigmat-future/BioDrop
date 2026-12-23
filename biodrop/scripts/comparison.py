"""Optional checks for curated, de-identified, non-infectious human count studies."""

import csv
import gzip
import warnings
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import false_discovery_control

from analysis import check, digest, dump, frames, read, table


def _sensitivity_requested(cfg):
    requested = cfg.get("sensitivity", False)
    check(isinstance(requested, bool), "sensitivity must be boolean")
    return requested


def prepare_sources(cfg: dict, request_dir: Path) -> dict[str, str]:
    """Resolve local publication files before saving the design and its hashes."""
    _sensitivity_requested(cfg)
    if "publication" not in cfg:
        return {}
    pub = cfg["publication"]
    check(
        isinstance(pub, dict) and pub.get("kind") in ("cuffdiff", "standard"),
        "Expected publication.kind cuffdiff or standard",
    )
    if "groups" in pub:
        labels = pub["groups"]
        check(
            isinstance(labels, list)
            and len(labels) == 2
            and all(isinstance(x, str) and x.strip() for x in labels)
            and labels[0] != labels[1],
            "publication.groups must name the paper's [reference, target] labels",
        )
    paths = {}
    for key in ("table", "mapping"):
        value = pub.get(key)
        check(isinstance(value, str) and value.strip(), f"Missing publication.{key}")
        path = (request_dir / value).resolve(strict=True)
        check(path.is_file(), f"Expected a local file for publication.{key}")
        paths[key] = str(path)
    hashes = {f"publication.{k}": digest(v) for k, v in paths.items()}
    pub.update(paths)
    return hashes


def _sensitivity(counts, units, cfg, formula):
    """Keep the primary filtering, factor coding, direction and Wald test."""
    from pydeseq2.dds import DeseqDataSet
    from pydeseq2.ds import DeseqStats

    ref, target = cfg["groups"]
    meta = pd.DataFrame(index=units.index)
    if cfg["design"] == "paired":
        meta["donor"] = ["s" + str(i) for i in pd.factorize(units.donor)[0]]
    meta["condition"] = np.where(units.group.eq(target), "target", "reference")
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always")
        fit = DeseqDataSet(
            counts=counts, metadata=meta, design=formula, n_cpus=1, quiet=True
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
    df = test.results_df.copy()
    df["low"] = df.log2FoldChange - 1.959964 * df.lfcSE
    df["high"] = df.log2FoldChange + 1.959964 * df.lfcSE
    diagnostics = dict(
        formula=formula,
        contrast=f"{target} vs {ref}",
        donor_pairs=int(units.donor.nunique()) if cfg["design"] == "paired" else 0,
        valid=int(df.padj.notna().sum()),
        hits=int((df.padj < 0.05).sum()),
        warnings=sorted(
            {
                str(w.message)
                for w in caught
                if not issubclass(w.category, (FutureWarning, DeprecationWarning))
            }
        ),
    )
    return df, diagnostics


def _check_fit(df, genes):
    check(df.index.is_unique and set(df.index) == set(genes), "Model gene sets differ")
    ok = df.pvalue.notna()
    check(
        ok.equals(df.padj.notna())
        and df.loc[ok, "pvalue"].between(0, 1).all()
        and df.loc[ok, "padj"].between(0, 1).all()
        and np.allclose(
            false_discovery_control(df.loc[ok, "pvalue"], method="bh"),
            df.loc[ok, "padj"],
            rtol=1e-8,
            atol=1e-280,
        ),
        "BH adjusted P values disagree with the tested family",
    )
    margin = 1.959964 * df.lfcSE
    tol = dict(rtol=1e-8, atol=1e-12, equal_nan=True)
    check(
        (df.loc[ok, "lfcSE"] >= 0).all()
        and np.isfinite(df.loc[ok, ["low", "high"]]).all().all()
        and np.allclose(df.low, df.log2FoldChange - margin, **tol)
        and np.allclose(df.high, df.log2FoldChange + margin, **tol),
        "Wald intervals disagree with effect estimates",
    )


def _differences(out, cfg, counts, units, shown):
    norm = table(out / "normalization.tsv").set_index("unit")
    x = table(out / "expression.tsv").set_index("unit").astype(float)
    factors = norm.size_factor.astype(float)
    check(
        counts.index.equals(units.index)
        and x.index.equals(units.index)
        and norm[["donor", "group"]].equals(units[["donor", "group"]])
        and x.columns.tolist() == shown
        and (factors > 0).all()
        and np.isfinite(factors).all()
        and np.allclose(x, counts[shown].div(factors, axis=0), rtol=1e-9, atol=1e-12),
        "Displayed expression disagrees with donor counts or normalization",
    )
    if cfg["design"] != "paired":
        return None
    ref, target = cfg["groups"]
    z = np.log2(1 + x)
    z.index = pd.MultiIndex.from_frame(units[["donor", "group"]])
    delta = z.xs(target, level="group") - z.xs(ref, level="group")
    check(
        delta.index.is_unique and np.isfinite(delta).all().all(), "Invalid donor pairs"
    )
    if cfg["level"] == "advanced":
        loo = table(out / "omit-donor.tsv").set_index("omitted").astype(float)
        expected = (delta.sum() - delta) / (len(delta) - 1)
        check(
            loo.index.equals(delta.index)
            and loo.columns.equals(delta.columns)
            and np.allclose(loo, expected, atol=1e-12, rtol=1e-9),
            "Leave-one-donor-out means disagree with paired differences",
        )
    return delta


def _paper(pub, groups):
    """Both input schemas report log2(second / first). Never infer sample order."""
    path = Path(pub["table"])
    opener = gzip.open if path.suffix.lower() == ".gz" else open
    with opener(path, "rt", encoding="utf-8-sig", newline="") as f:
        header = next(csv.reader(f, delimiter="\t"), [])
        check(
            header and all(header) and len(set(header)) == len(header),
            "Missing or duplicate publication headers",
        )
        f.seek(0)
        raw = pd.read_csv(f, sep="\t", dtype=str, keep_default_na=False)
    if pub["kind"] == "cuffdiff":
        first, second, symbol, effect, q = (
            "sample_1",
            "sample_2",
            "gene",
            "log2(fold_change)",
            "q_value",
        )
    else:
        first, second, symbol, effect, q = (
            "reference",
            "target",
            "symbol",
            "log2FoldChange",
            "padj",
        )
    required = {first, second, symbol, effect, q, "significant", "status"}
    check(
        required <= set(raw) and isinstance(raw.index, pd.RangeIndex),
        f"Expected publication columns {sorted(required)}",
    )
    pairs = raw[[first, second]].drop_duplicates()
    check(len(pairs) == 1, "Supply exactly one consistent publication contrast")
    observed = pairs.iloc[0].tolist()
    labels = pub.get("groups", groups)
    if (
        "groups" not in pub
        and set(groups) == {"Control", "Dex"}
        and "Untreated" in observed
    ):
        labels = ["Untreated" if x == "Control" else x for x in groups]
    check(
        observed in (labels, labels[::-1]),
        "Unknown publication contrast. Set publication.groups to [reference, target].",
    )
    sign = 1 if observed == labels else -1
    hits = raw.significant.str.strip().str.lower()
    check(hits.isin(["yes", "no"]).all(), "Expected publication significant yes/no")
    paper = pd.DataFrame(
        {
            "symbol": raw[symbol],
            "paper_unique": ~raw[symbol].duplicated(False),
            "paper_log2FC": sign * pd.to_numeric(raw[effect], errors="coerce"),
            "paper_hit": hits,
            "paper_q": pd.to_numeric(raw[q], errors="coerce"),
            "status": raw.status,
        }
    )
    check(paper.paper_q.dropna().between(0, 1).all(), "Invalid publication q values")
    return paper, dict(paper_groups=labels, log2fc_multiplier=sign)


def _mapping(path):
    m = table(Path(path))
    keys = ["symbol", "ensembl", "gene"]
    check(
        set(keys + ["annotation_id"]) <= set(m), "Invalid publication mapping columns"
    )
    valid = m.ensembl.eq(m.annotation_id) & ~m.symbol.str.contains(r"[,;|]")
    for k in keys:
        valid &= ~m[k].str.strip().isin(["", "-", "."]) & ~m[k].duplicated(False)
    return m.loc[valid, keys]


def _attach(rows, models):
    cols = ["log2FoldChange", "padj", "low", "high"]
    for name, df in models.items():
        rows = rows.join(
            df[cols].add_prefix(name + "_"), on="gene", validate="many_to_one"
        )
    for name in models:
        fc, adj = rows[name + "_log2FoldChange"], rows[name + "_padj"]
        ok = (
            rows.paper_unique.eq(True)
            & rows.status.eq("OK")
            & np.isfinite(rows.paper_log2FC)
            & np.isfinite(rows.paper_q)
            & np.isfinite(fc)
            & np.isfinite(adj)
        )
        same = ((fc > 0) & (rows.paper_log2FC > 0)) | (
            (fc < 0) & (rows.paper_log2FC < 0)
        )
        rows[name + "_comparable"] = ok
        rows[name + "_same_direction"] = same.where(ok)
        rows[name + "_hit"] = (adj < 0.05).where(ok)
    return rows


def _compare(out, pub, groups, shown, models, notes):
    paper, metrics = _paper(pub, groups)
    mapping = _mapping(pub["mapping"])
    # All reported hits stay in the denominator, even with no unique annotation.
    rows = paper.merge(mapping, how="left", on="symbol", validate="many_to_one")
    rows.loc[~rows.paper_unique, ["gene", "ensembl"]] = None
    rows = _attach(rows, models)
    hits = rows.paper_hit.eq("yes")
    # Some Cuffdiff versions encode a zero denominator with a finite DBL_MAX.
    # Preserve its rank and sign for compatibility with the original comparison.
    if pub["kind"] == "cuffdiff":
        extreme = rows.paper_log2FC.abs().ge(1.79769e308) & rows.primary_comparable
        if extreme.any():
            notes.append(
                f"{int(extreme.sum())} primary matches have Cuffdiff limit values. "
                "Interpret only their direction and rank."
            )
    for name, df in models.items():
        ok = rows[name + "_comparable"]
        same = rows[name + "_same_direction"].eq(True)
        sig = rows[name + "_hit"].eq(True)
        a, b = rows.loc[ok, "paper_log2FC"], rows.loc[ok, name + "_log2FoldChange"]
        rho = (
            a.corr(b, method="spearman") if min(a.nunique(), b.nunique()) > 1 else None
        )
        if rho is None:
            notes.append(
                f"{name}: insufficient distinct values for Spearman correlation"
            )
        missing = int((hits & ~ok).sum())
        if missing:
            notes.append(f"{name}: {missing} publication hits are not comparable")
        metrics[name] = dict(
            fit=len(df),
            valid=int(df.padj.notna().sum()),
            hits=int((df.padj < 0.05).sum()),
            higher=int(((df.padj < 0.05) & (df.log2FoldChange > 0)).sum()),
            lower=int(((df.padj < 0.05) & (df.log2FoldChange < 0)).sum()),
            paper_significant=int(hits.sum()),
            paper_hits_mapped=int((hits & rows.gene.notna()).sum()),
            comparable=int((hits & ok).sum()),
            matching_direction=int((hits & same).sum()),
            significant=int((hits & sig).sum()),
            both=int((hits & same & sig).sum()),
            all_matched=int(ok.sum()),
            all_concordant=int(same.sum()),
            rho=rho,
        )
    # Keep the actual analysis display order, including genes absent from the paper.
    panel = (
        mapping.set_index("gene")
        .reindex(shown)
        .reset_index()
        .merge(
            paper.loc[paper.paper_unique],
            how="left",
            on="symbol",
            validate="many_to_one",
        )
    )
    panel = _attach(panel, models)
    if not panel.primary_comparable.all():
        notes.append("Some displayed genes have no comparable publication estimate")
    metrics.update(
        original_sha256=digest(pub["table"]),
        mapping_sha256=digest(pub["mapping"]),
        kind=pub["kind"],
        doi=pub.get("doi"),
        warnings=notes,
    )
    rows.loc[hits].to_csv(out / "published.tsv", sep="\t", index=False)
    panel[rows.columns].to_csv(out / "comparison.tsv", sep="\t", index=False)
    dump(out / "comparison.json", metrics)


def supplement(design: Path, out: Path) -> None:
    """Add optional evidence to an already fitted analysis, leaving it intact."""
    cfg = read(design / "request.json")
    requested = _sensitivity_requested(cfg)
    if not requested and "publication" not in cfg:
        return
    plan = read(design / "summary.json")
    check(not plan["blockers"], "Design blocked. Do not test.")
    notes = []
    refit = requested and "batch" in plan["formula"].split()
    if requested and not refit:
        notes.append("Sensitivity skipped because the primary model has no batch term")
        warnings.warn(notes[-1], stacklevel=2)
        if "publication" not in cfg:
            return
    counts, units = frames(design)
    counts = counts.loc[:, counts.sum(axis=0) >= 10]
    shown = read(out / "summary.json")["shown"]
    primary = pd.read_csv(
        out / "effects.tsv",
        sep="\t",
        dtype={"gene": str},
        float_precision="round_trip",
        keep_default_na=False,
        na_values=[""],
    ).set_index("gene")
    _check_fit(primary, counts.columns)
    delta = _differences(out, cfg, counts, units, shown)
    models = {"primary": primary}
    if refit:
        formula = plan["formula"].replace("batch + ", "")
        expected = "~ donor + condition" if cfg["design"] == "paired" else "~ condition"
        check(formula == expected, "Unexpected primary formula for sensitivity")
        df, diagnostics = _sensitivity(counts, units, cfg, formula)
        _check_fit(df, counts.columns)
        models["paired"] = df
        df.to_csv(out / "paired-only.tsv", sep="\t", index_label="gene")
        dump(out / "paired-only.json", diagnostics)
    if "publication" in cfg:
        _compare(out, cfg["publication"], cfg["groups"], shown, models, notes)
    if delta is not None:
        delta.to_csv(out / "donor-differences.tsv", sep="\t", index_label="donor")
