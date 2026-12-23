"""Progressive offline report. Data enter HTML only as escaped text or numeric geometry."""

from html import escape
import json
import re
from pathlib import Path

import numpy as np
import pandas as pd

from analysis import read, check
from comparison import _mapping
from review import STAGES, passed

BASE = Path(__file__).resolve().parent


def e(x):
    return escape(str(x))


def spatial_coverage(root):
    loc = pd.read_csv(
        root / "design/locations.tsv",
        sep="\t",
        dtype={"section": str},
        keep_default_na=False,
    )
    views, options = [], []
    for i, (section, group) in enumerate(loc.groupby("section")):
        xy = group[["x", "y"]].to_numpy(dtype=float)
        xy -= xy.min(axis=0)
        xy = xy / (xy.max() or 1) * 216 + 12
        xy += (228 - xy.max(axis=0)) / 2
        # Bin to display pixels only when more points occupy the same pixel.
        paths = []
        for included in (0, 1):
            pixels = np.unique(
                xy[group.included == included].round().astype(int), axis=0
            )
            dots = "".join(f"M{x},{y}h.1" for x, y in pixels)
            color = "var(--up)" if included else "var(--dim)"
            radius = max(1, min(6, 180 / np.sqrt(len(xy))))
            paths.append(
                f'<path stroke="{color}" opacity="{1 if included else 0.32}" stroke-width="{radius}" stroke-linecap="round" d="{dots}"/>'
            )
        options.append(
            f'<option value="{i}">{e(section)} · 纳入 {group.included.sum():,} / {len(group):,} 个位点</option>'
        )
        views.append(
            f'<svg {"" if i == 0 else "hidden"} viewBox="0 0 240 240" aria-label="切片 {e(section)}">{"".join(paths)}</svg>'
        )
    return f"""<details class="spatial"><summary>查看每张切片的实际取样位置</summary>
    <select aria-label="切片">{"".join(options)}</select>{"".join(views)}
    <p>深色点为本次纳入的位点，浅灰点为其余位点。按原始坐标等比例显示，向下为 y 正方向，重叠像素合并。图示仅核对覆盖范围，不表示基因表达量或邻域效应。</p></details>"""


def methods(cfg, p, m):
    s = f"{p['donors']} donors, {p['units']} donor–condition profiles ({p['n'][0]} reference, {p['n'][1]} target). "
    s += f"Raw counts were summed within donor and condition ({cfg['modality']}, {cfg.get('subset') or 'all observations'}). "
    s += f"For {cfg['groups'][1]} relative to {cfg['groups'][0]}, PyDESeq2 {p['versions']['pydeseq2']} used {p['formula']}, ratio size factors and two-sided Wald tests. "
    s += f"{m['filtered']} genes with fewer than ten total counts were removed. {m['unavailable']} additional genes lacked usable results. "
    s += f"Benjamini–Hochberg adjustment across {m['tested']} valid tests, Cook’s filtering on, independent filtering off. Intervals are pointwise 95% Wald intervals, not simultaneous intervals. "
    if cfg["level"] == "advanced":
        s += "Leave-one-donor-out diagnostics compare differences in group means of log2(normalized counts + 1), retaining the original size factors. This is a descriptive check without refitting or batch adjustment. "
    s += f"Primary model residual degrees of freedom: {p['residual_df']}. "
    return s


def frame(path):
    return pd.read_csv(path, sep="\t", dtype=str, keep_default_na=False)


def site_data(root, cfg, plan, info):
    """Store only aggregate effect estimates and the displayed donor profiles."""
    d = root / "analysis"
    result = dict(
        groups=cfg["groups"],
        paired=cfg["design"] == "paired",
        advanced=cfg["level"] == "advanced",
        modality=cfg["modality"],
        context=cfg["context"],
        plan={
            k: v for k, v in plan.items() if k not in ("sources", "versions", "python")
        },
        batch=cfg.get("batch_label", "批次"),
        subset=cfg.get("subset"),
        accession=cfg.get("accession", ""),
        rows=[],
        panel=[],
        secondary=None,
        paper=None,
        warnings=[],
        units=[],
        selection="",
        profiles={},
        ids={},
        airway=cfg.get("accession") == "GSE52778"
        and cfg["groups"] == ["Control", "Dex"]
        # Only attach the preset interpretation to its vetted tables (CRLF or LF).
        and plan["sources"].get("counts")
        in {
            "b8fa724cc70d35ead4ef912152f562fb5b48d7c228f206c85db41cf4a5a05687",
            "cfb50adf9a3352eaa339dd13a2786e5102fda3189ef6c23e03515ffb257f2120",
        }
        and plan["sources"].get("metadata")
        in {
            "e46a0159c844a212cbcf041208c812389cb6f8799662212f54b811de6e553b95",
            "249d4eae7cdf85042cf0f4e9bc48e7540e6271b17966d08e7d44df7017af5968",
        },
    )
    if info is None:
        return result
    result.update(
        panel=info["shown"],
        selection=info["selection"],
        warnings=list(info["warnings"]),
        tested=info["tested"],
        hits=info["hits"],
        filtered=info["filtered"],
        unavailable=info["unavailable"],
    )
    units = frame(d / "normalization.tsv").set_index("unit")
    result["units"] = (
        units[["donor", "group"]]
        .assign(depth=units.library.astype(float) / units.library.astype(float).max())
        .values.tolist()
    )
    result["profiles"] = (
        frame(d / "expression.tsv")
        .set_index("unit")
        .loc[units.index]
        .astype(float)
        .to_dict("list")
    )
    pub = cfg.get("publication") or {}
    alias = {}
    if pub.get("mapping"):
        m = _mapping(pub["mapping"])
        alias = dict(zip(m.gene, m.symbol))
        result["ids"] = {
            r.gene: r.ensembl for r in m.itertuples() if r.ensembl != r.gene
        }
    cols = ["log2FoldChange", "padj", "low", "high"]

    def model(path):
        t = (
            frame(path)
            .set_index("gene")[["baseMean"] + cols]
            .replace("", np.nan)
            .astype(float)
        )
        return t.replace([np.inf, -np.inf], np.nan)

    main = model(d / "effects.tsv")
    ok = main.notna().all(axis=1)
    check(ok.sum() == info["tested"], "Map and test counts disagree")
    keep = ok.copy()
    if (d / "paired-only.tsv").exists():
        result["secondary"] = read(d / "paired-only.json")
        second = model(d / "paired-only.tsv").reindex(main.index)
        check(
            np.allclose(main.baseMean, second.baseMean, equal_nan=True),
            "Mean counts differ between models",
        )
        active = second.notna().all(axis=1)
        check(
            active.sum() == result["secondary"]["valid"],
            "Second model and map disagree",
        )
        keep |= active
        main = main.join(second[cols].add_prefix("alt_"))
        result["warnings"] = list(
            dict.fromkeys(result["warnings"] + result["secondary"].get("warnings", []))
        )
    else:
        for name in cols:
            main["alt_" + name] = np.nan
        if cfg.get("sensitivity"):
            result["warnings"].append(
                "主模型中没有独立的技术分层项，未执行第二次拟合。"
            )
    main = main.loc[keep].copy()
    main.insert(0, "label", [alias.get(g, g) for g in main.index])
    main["published"] = np.nan
    if (d / "published.tsv").is_file():
        hits = frame(d / "published.tsv")
        metrics = read(d / "comparison.json")
        result["warnings"].extend(
            x for x in metrics["warnings"] if x not in result["warnings"]
        )
        ok = hits["primary_comparable"].str.lower().eq("true")
        if "paired_comparable" in hits:
            ok |= hits["paired_comparable"].str.lower().eq("true")
        valid = hits.loc[ok].set_index("gene")
        check(valid.index.is_unique, "Ambiguous publication mapping")
        effect = valid.paper_log2FC.astype(float)
        limit = effect.abs().ge(1.79769e308)
        main["published"] = effect.mask(limit)
        result["paper"] = dict(
            total=len(hits),
            doi=pub.get("doi", ""),
            limits=int(limit.sum()),
            reversed=metrics["log2fc_multiplier"] == -1,
        )
    if cfg.get("include_profiles", False) and len(main) * len(units) <= 1_000_000:
        counts = pd.read_csv(root / "design/counts.tsv", sep="\t", index_col=0)
        scaled = counts.loc[units.index, main.index].div(
            units.size_factor.astype(float), axis=0
        )
        for g, profile in result["profiles"].items():
            np.testing.assert_allclose(scaled[g].to_numpy(), profile, rtol=1e-6)
        main["profiles"] = scaled.T.round(6).values.tolist()
    rows = main.reset_index().replace([np.inf, -np.inf], np.nan)
    result["rows"] = rows.astype(object).where(rows.notna(), None).values.tolist()
    return result


def narrative(root, cfg, plan, info, data):
    s = methods(cfg, plan, info)
    if cfg.get("accession"):
        s += "\n\nStudy " + str(cfg["accession"]) + ". "
    if "batch" in plan["formula"]:
        s += f"The technical term encodes {cfg.get('batch_label', 'batch')}. "
        if plan.get("within_pair_changes") is not None:
            s += (
                f"{plan['within_pair_changes']} donor pair(s) change technical strata. "
            )
    if data["airway"]:
        s += (
            "Primary human airway smooth muscle cells were compared after parallel 18-hour dexamethasone or vehicle exposure. "
            "The two albuterol arms were excluded. The Bioconductor airway gene counts come from STAR / GRCh37, Ensembl 75 and summarizeOverlaps. "
            "GEO ercc_mix labels '-' and '1' do not establish physical processing batches. Only N052611 switches label. "
            "Three other pairs identify the adjusted treatment effect. No patient outcome was tested. "
        )
    if data["secondary"]:
        s += "A sensitivity model omits the technical term, keeping the same samples and filters. "
        s += str(data["secondary"].get("formula", "")) + ". "
        s += f"Residual degrees of freedom: {plan['units'] - (plan['donors'] + 1 if data['paired'] else 2)}. "
    if data["paper"]:
        s += "The publication scatterplot includes uniquely matched previously significant genes with finite quantitative results, oriented as target relative to reference. The rank correlation in comparison.json uses all comparable rows. This study comparison does not establish independent validation. "
        if data["paper"]["reversed"]:
            s += "Published log2 ratios were negated to match this contrast. "
        s += str(data["paper"]["doi"])
    if plan.get("residual_df", 100) <= 3:
        s += "\nLow residual degrees of freedom limit dispersion estimation. Outlier filtering may be ineffective with few replicates per covariate combination."
    for name, summary in (("Primary", info), ("Sensitivity", data["secondary"])):
        if summary and summary["warnings"]:
            s += "\n" + name + " model warnings: " + " | ".join(summary["warnings"])
    return s


def render(root, final=False, inline=False):
    if final:
        passed(root, "claims")
    cfg = read(root / "design/request.json")
    plan = read(root / "design/summary.json")
    a = root / "analysis"
    info = read(a / "summary.json") if (a / "effects.pdf").is_file() else None
    data = site_data(root, cfg, plan, info)
    reviews = []
    halted = bool(plan["blockers"])
    for phase, name in zip(STAGES, ["研究设计", "模型、图表与文献", "逐条结论"]):
        path = root / (phase + ".review.json")
        label = "待审核" if (root / phase / "summary.json").is_file() else "未开始"
        note = ""
        if path.is_file():
            receipt = read(path)
            label = {"pass": "通过", "revise": "需修订", "stop": "停止"}[
                receipt["verdict"]
            ]
            halted = halted or receipt["verdict"] != "pass"
            note = f"<p>{e(receipt['reason'])}</p><p>{e(receipt['limits'])}</p><small>{e(receipt.get('backend', '独立 AI 审核'))}</small>"
        reviews.append(f"<details><summary>{name} · {label}</summary>{note}</details>")
    claims = []
    if final:
        decisions = read(root / "claims.review.json")["checks"]
        for claim in read(root / "claims/summary.json"):
            badge = "有证据支持" if claim["strength"] == "supported" else "探索性"
            reason = decisions[claim["id"]]["reason"]
            targets = "".join(
                f'<button data-gene="{e(g)}">{e(g)} ↗</button>' for g in claim["genes"]
            )
            sources = (
                "".join(
                    f'<a download href="analysis/{e(f)}">{e(f)} ↓</a>'
                    for f in claim.get("evidence", [])
                )
                if not inline
                else ""
            )
            claims.append(
                f'<article><small>{badge}　/　{e(claim["id"])}</small><h3>{e(claim["text"])}</h3><p>{e(claim["limit"])}</p><div class="targets">{targets}</div><details><summary>审核依据</summary><p>{e(reason)}</p><div class="targets">{sources}</div></details></article>'
            )
    state = "三轮 AI 审核通过" if final else "已暂停" if halted else "未经完整审核"
    if cfg.get("synthetic"):
        state = "模拟数据 · " + state
    body = narrative(root, cfg, plan, info, data) if info else ""
    if body and not inline:
        (root / "Methods.txt").write_text(state + "\n" + body, encoding="utf-8")
    available = {
        "effects.svg": "效应图 SVG",
        "effects.pdf": "效应图 PDF",
        "expression-map.pdf": "全基因图 PDF",
        "expression-map.svg": "全基因图 SVG",
        "effects.tiff": "效应图 TIFF",
        "effects.png": "效应图 PNG",
        "expression-map.tiff": "全基因图 TIFF",
        "effects.tsv": "完整结果表",
        "expression.tsv": "供者表达",
        "omit-donor.tsv": "逐一排除供者",
        "paired-only.tsv": "敏感性模型",
        "published.tsv": "原文逐项核对",
        "comparison.tsv": "指定基因对照",
        "expression-map.png": "全基因图 PNG",
        "donor-differences.tsv": "配对差值",
        "normalization.tsv": "标准化因子",
        "comparison.json": "匹配统计",
    }
    links = []
    if not inline and info:
        links = [
            f'<a download href="analysis/{f}">{label} ↓</a>'
            for f, label in available.items()
            if (a / f).is_file()
        ]
        links += ['<a download href="Methods.txt">Methods ↓</a>']
    mode = {"single": "单细胞转录组", "bulk": "Bulk RNA-seq", "spatial": "空间转录组"}[
        cfg["modality"]
    ]
    if cfg["context"] == "organoid":
        mode = "类器官 / " + mode
    data["final"] = final
    data["synthetic"] = bool(cfg.get("synthetic"))
    values = dict(
        title=e(cfg["question"]),
        mode=e(mode),
        accession=e(cfg.get("accession", "")),
        status=state,
        css=(BASE / "style.css").read_text(encoding="utf-8"),
        js="\n".join(
            (BASE / name).read_text(encoding="utf-8")
            for name in ("models.js", "atlas.js")
        ),
        state="ready" if final else "pending",
        layout="embedded" if inline else "file",
        blockers="".join(f'<p class="notice">{e(x)}</p>' for x in plan["blockers"]),
        spatial=spatial_coverage(root) if cfg["modality"] == "spatial" else "",
        claims="".join(claims) or "<p>通过逐条审核后，这里才会显示研究结论。</p>",
        reviews="".join(reviews),
        methods=e(body),
        links="".join(links),
        data=json.dumps(
            data, ensure_ascii=False, separators=(",", ":"), allow_nan=False
        ).replace("<", r"\u003c"),
    )
    page = (BASE / "report.html").read_text(encoding="utf-8")
    html = re.sub(r"@@(\w+)@@", lambda t: values[t[1]], page)
    path = root / (
        "inline.html" if inline else "report.html" if final else "progress.html"
    )
    path.write_text(html, encoding="utf-8")
    return path
