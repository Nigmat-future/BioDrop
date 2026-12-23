"""Single-panel effect figure. The table and figure share exact rows and direction."""

import os

import matplotlib as mpl

mpl.use("Agg")
import matplotlib.pyplot as plt
from matplotlib import font_manager
import matplotlib.ticker as ticker
import numpy as np
import pandas as pd

from analysis import read, check

INK, GRAY, UP, DOWN = "#172C44", "#566778", "#AE420D", "#1C60AE"


def effects(root, stage=None):
    out = stage if stage is not None else root / "analysis"
    info = read(out / "summary.json")
    table = pd.read_csv(
        out / "effects.tsv",
        sep="\t",
        keep_default_na=False,
        dtype={"gene": str},
    ).set_index("gene")
    return table.loc[info["shown"]].astype(float)


def plot(root, stage=None):
    cfg = read(root / "design/request.json")
    design = read(root / "design/summary.json")
    outdir = stage if stage is not None else root / "analysis"
    tab = effects(root, outdir)
    available = {font.name for font in font_manager.fontManager.ttflist}
    fonts = [
        f
        for f in [
            "Arial",
            "DejaVu Sans",
            "Noto Sans SC",
            "Microsoft YaHei",
            "PingFang SC",
            "Noto Sans CJK SC",
        ]
        if f in available
    ]
    mpl.rcParams.update(
        {
            "font.family": fonts,
            "font.sans-serif": ["Arial", "Helvetica", "DejaVu Sans"],
            "font.size": 8,
            "text.parse_math": False,
            "pdf.fonttype": 42,
            "svg.fonttype": "none",
            "axes.linewidth": 0.6,
            "axes.spines.right": False,
            "axes.spines.left": False,
            "axes.spines.top": False,
            "text.color": INK,
            "xtick.color": INK,
            "svg.hashsalt": "biodrop",
            "axes.edgecolor": "#A5B5B6",
        }
    )
    h = 37 + len(tab) * 7.5
    fig = plt.figure(figsize=(183 / 25.4, h / 25.4))
    ax = fig.add_axes([0.21, 16 / h, 0.48, 1 - 33 / h])
    ax.set_facecolor("white")
    limit = 1.12 * float(tab[["low", "high"]].abs().max().max()) or 1
    ax.set(xlim=(-limit, limit), ylim=(-0.5, len(tab) - 0.5), yticks=[])
    ax.xaxis.set_major_locator(ticker.MaxNLocator(nbins=6, symmetric=True))
    ax.axvline(0, color="#91A6AA", ls=(0, (3, 3)), lw=0.7, zorder=1)
    ax.tick_params(axis="x", length=2.6, width=0.6, labelsize=7, pad=3)
    ax.set_xlabel(
        "Expression change (log2 fold change, target vs reference)",
        labelpad=5,
        fontsize=8,
    )
    title = (
        "SIMULATED    /    " if cfg.get("synthetic") else ""
    ) + f"Target: {cfg['groups'][1]}     Reference: {cfg['groups'][0]}"
    title += f"     {design['donors']} donors ({cfg['design']})"
    labels = [
        fig.text(0.016, 1 - 5 / h, title, va="center", weight="bold", fontsize=8.5)
    ]
    columns = [
        (0.016, "Gene"),
        (0.21, "Estimate and 95% Wald CI"),
        (0.736, "log2 FC"),
        (0.871, "Adjusted P"),
    ]
    for x, name in columns:
        fig.text(
            x, 1 - 12 / h, name, color=GRAY, fontsize=7.5, weight="bold", va="center"
        )
    for i, (gene, r) in enumerate(tab.iterrows()):
        y = len(tab) - i - 1
        v = r.log2FoldChange
        sig = r.padj < 0.05
        c = (UP if v > 0 else DOWN) if sig else GRAY
        ax.plot([r.low, r.high], [y, y], color=c, lw=1.35, solid_capstyle="round")
        ax.plot(
            v,
            y,
            marker=("o" if sig else "D"),
            ms=5 if sig else 4.3,
            mec=c,
            mfc=c if sig else "white",
            mew=0.95,
        )
        ypos = (16 + (y + 0.5) * (h - 33) / len(tab)) / h
        labels.append(
            fig.text(0.016, ypos, gene, weight="bold", fontsize=8, va="center")
        )
        fig.text(
            0.736,
            ypos,
            f"{v:+.2f}" if abs(v) >= 0.005 else f"{v:+.3g}",
            color=c,
            va="center",
        )
        fig.text(
            0.871,
            ypos,
            f"{r.padj:.3g}" if r.padj < 0.9995 else f"{r.padj:.5f}",
            va="center",
        )
    fig.canvas.draw()
    renderer = fig.canvas.get_renderer()
    for i, label in enumerate(labels):
        max_width = fig.bbox.width * (0.96 if i == 0 else 0.18)
        w = label.get_window_extent(renderer).width
        if w > max_width:
            size = label.get_fontsize() * max_width / w
            check(
                size >= 5.5,
                "Figure label too long. Provide short unambiguous display IDs.",
            )
            label.set_fontsize(size)
    fig.canvas.draw()
    save_figure(fig, outdir / "effects")
    expression_map(outdir, title, labels[0].get_fontsize(), tab.index[0])


def expression_map(outdir, title, title_size, focus):
    tab = pd.read_csv(
        outdir / "effects.tsv",
        sep="\t",
        dtype={"gene": str},
        keep_default_na=False,
        na_values={"padj": [""], "log2FoldChange": [""], "baseMean": [""]},
    )
    n_before = len(tab)
    tab = tab.replace([np.inf, -np.inf], np.nan).dropna(
        subset=["baseMean", "log2FoldChange", "padj"]
    )
    info = read(outdir / "summary.json")
    check(
        n_before - len(tab) == info["unavailable"] and len(tab) == info["tested"],
        "MA plot and valid tests disagree",
    )
    pseudocount = 1
    check((tab.baseMean >= 0).all(), "Negative normalized counts")
    x, y = np.log10(tab.baseMean + pseudocount), tab.log2FoldChange
    sig = tab.padj < 0.05
    fig = plt.figure(figsize=(183 / 25.4, 103 / 25.4))
    ax = fig.add_axes([0.098, 0.156, 0.873, 0.65])
    fig.text(0.016, 0.94, title, va="center", weight="bold", fontsize=title_size)
    for use, c, label, marker in [
        (~sig, "#8594A5", "Adjusted P ≥ 0.05", "o"),
        (sig & (y > 0), UP, "Higher", "^"),
        (sig & (y < 0), DOWN, "Lower", "v"),
    ]:
        ax.scatter(
            x[use],
            y[use],
            s=5 if marker != "o" else 2.8,
            color=c,
            marker=marker,
            alpha=0.77 if marker != "o" else 0.35,
            linewidths=0,
            rasterized=len(tab) > 4000,
            label=f"{label}  ({int(use.sum()):,})",
        )
    chosen = tab.gene == focus
    ax.scatter(
        x[chosen], y[chosen], s=46, facecolor="none", edgecolor=INK, lw=0.9, label=focus
    )
    ax.axhline(0, lw=0.55, ls=(0, (4, 3)), color=INK)
    ax.set_xlabel("Mean normalized count (log10 of count + 1)")
    ax.set_ylabel("Expression change (log2 fold change)")
    ax.tick_params(width=0.5, length=3, labelsize=7)
    ax.margins(0.04, 0.085)
    ax.spines["left"].set_visible(True)
    fig.legend(
        ncol=4,
        loc="upper left",
        bbox_to_anchor=(0.078, 0.91),
        frameon=False,
        fontsize=7.5,
        handletextpad=0.35,
        columnspacing=1.8,
        markerscale=1.45,
    )
    fig.canvas.draw()
    save_figure(fig, outdir / "expression-map")


def save_figure(fig, out):
    if os.getenv("BIODROP_ALIGN_AUDIT") == "1":
        from audit_panel_alignment import require_matplotlib_panel_alignment

        require_matplotlib_panel_alignment(
            fig, json_out=str(out) + ".alignment.json", tolerance_pt=1.5, strict=True
        )
    fig.savefig(out.with_suffix(".svg"), dpi=600, metadata={"Date": None})
    fig.savefig(out.with_suffix(".pdf"), dpi=600, metadata={"CreationDate": None})
    fig.savefig(out.with_suffix(".png"), dpi=600)
    fig.savefig(
        out.with_suffix(".tiff"), dpi=600, pil_kwargs={"compression": "tiff_lzw"}
    )
    plt.close(fig)
