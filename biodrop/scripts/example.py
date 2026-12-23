"""Reproducible synthetic example, never a substitute for a study."""

import numpy as np
import pandas as pd
from analysis import dump


def generate(folder):
    folder.mkdir(parents=True, exist_ok=False)
    rng = np.random.default_rng(52)
    names = ["KRT20", "ALPI", "VIL1", "EPCAM", "SOX9", "MKI67"]
    genes = names + [f"SYN{i:03}" for i in range(394)]
    base = rng.gamma(2, 0.36, len(genes))
    base[:6] = [1.05, 0.9, 0.8, 1.2, 0.9, 0.6]
    rows, arrays = [], []
    for donor in range(8):
        background = base * rng.lognormal(0, 0.3, len(genes))
        for time, group in enumerate(["Day 14", "Day 28"]):
            effect = rng.normal(0, 0.32, len(genes))
            effect[:6] += [1.55, 1.12, 0.55, 0, -0.54, -1.24]
            if donor == 6:
                effect[2] = -1.3
            if donor == 3:
                effect[3] = 1.1
            mean = background * np.exp2(time * effect)
            for well in range(2):
                n = int(rng.integers(82, 154))
                epithelial = rng.uniform(size=n) < (0.68 + 0.12 * time)
                expr = rng.gamma(2, mean / 2, size=(n, len(mean)))
                expr[~epithelial, :6] *= 0.2
                arrays.append(rng.poisson(expr))
                for cell in epithelial:
                    rows.append(
                        [
                            f"C{len(rows) + 1:05}",
                            f"D{donor + 1:02}",
                            group,
                            f"B{donor % 2}",
                            f"L{donor + 1}",
                            f"O{donor}_{time}_{well}",
                            "Epithelial" if cell else "Other",
                        ]
                    )
    ids = pd.DataFrame(
        rows, columns=["id", "donor", "group", "batch", "line", "organoid", "cell_type"]
    )
    ids.to_csv(folder / "metadata.tsv", sep="\t", index=False)
    pd.DataFrame(np.vstack(arrays).T, index=genes, columns=ids.id).to_csv(
        folder / "counts.tsv", sep="\t", index_label="gene"
    )
    cfg = dict(
        counts="counts.tsv",
        metadata="metadata.tsv",
        question="从第 14 天到第 28 天，类器官上皮细胞的表达如何变化？",
        modality="single",
        level="advanced",
        groups=["Day 14", "Day 28"],
        subset="Epithelial",
        design="paired",
        context="organoid",
        features=names,
        raw_counts_confirmed=True,
        provenance="Synthetic counts, 8 paired donors, fixed seed 52. Effects inserted for demonstration.",
        synthetic=True,
    )
    dump(folder / "request.json", cfg)
    return folder / "request.json"
