"""Synthetic counts and local publication fixtures. No review files are needed."""

from pathlib import Path

import numpy as np
import pandas as pd
import pytest

import analysis as a
import comparison as c
import run


def paper(folder):
    symbols = ["A", "B", "C", "D", "D", "E", "F", "G", "H", "I", "J", "X,Y"]
    ids = [f"E{i}" for i in range(len(symbols))]
    mapping = pd.DataFrame(
        {
            "symbol": symbols,
            "ensembl": ids,
            "annotation_id": ids,
            "gene": [f"G{i}" for i in range(10)] + ["filtered", "G10"],
        }
    )
    mapping.loc[5, "annotation_id"] = "mismatch"
    mapping.to_csv(folder / "mapping.tsv", sep="\t", index=False)
    raw = pd.DataFrame(
        {
            "gene": ["A", "B", "C", "C", "D", "E", "G", "H", "I", "J", "absent", "X,Y"],
            "sample_1": "Dex",
            "sample_2": "Untreated",
            "status": "OK",
            "log2(fold_change)": [-2, 3, 1, 2, 3, 4, 1, np.inf, 1.79769e308, 3, 4, -1],
            "q_value": 0.01,
            "significant": "yes",
        }
    )
    raw.loc[6, "status"] = "NOTEST"
    raw.loc[[3, 8], ["q_value", "significant"]] = [0.7, "no"]
    raw.to_csv(folder / "original.diff.gz", sep="\t", index=False)
    return dict(kind="cuffdiff", table="original.diff.gz", mapping="mapping.tsv")


def fitted(
    tmp_path, design="paired", publication=True, sensitivity=True, features=None
):
    source = tmp_path / "input"
    source.mkdir()
    md = pd.DataFrame(
        {
            "id": [f"S{i}" for i in range(12)],
            "donor": [f"{i // 2 if design == 'paired' else i:03}" for i in range(12)],
            "group": ["Control", "Dex"] * 6,
            "batch": ["X", "Y", "Y", "X"] * 3,
        }
    )
    md.to_csv(source / "units.tsv", sep="\t", index=False)
    x = np.random.default_rng(111).negative_binomial(18, 0.21, (120, 12))
    x[0, 1::2] *= 8
    x[1, ::2] *= 8
    x[-1] = 0
    counts = pd.DataFrame(
        x, columns=md.id, index=[f"G{i}" for i in range(119)] + ["filtered"]
    )
    counts.to_csv(source / "counts.tsv", sep="\t", index_label="gene")
    cfg = dict(
        counts="counts.tsv",
        metadata="units.tsv",
        modality="bulk",
        context="tissue",
        question="Synthetic contrast?",
        provenance="Seeded synthetic fixture",
        raw_counts_confirmed=True,
        groups=["Control", "Dex"],
        design=design,
        level="advanced" if design == "paired" else "basic",
        sensitivity=sensitivity,
        features=["G1", "G0", "G2", "G5", "G6", "G9"] if features is None else features,
    )
    if publication:
        cfg["publication"] = paper(source)
    a.dump(source / "request.json", cfg)
    root = run.start(source / "request.json")
    out = root / "analysis"
    out.mkdir()
    a.analyse(root / "design", out)
    return root / "design", out


@pytest.fixture(autouse=True)
def local(tmp_path, monkeypatch):
    monkeypatch.chdir(tmp_path)


def test_sources_are_request_relative_and_hashed(tmp_path):
    source = tmp_path / "nested"
    source.mkdir()
    cfg = {"publication": paper(source)}
    hashes = c.prepare_sources(cfg, source)
    for k, name in (("table", "original.diff.gz"), ("mapping", "mapping.tsv")):
        assert Path(cfg["publication"][k]) == source / name
        assert hashes["publication." + k] == a.digest(source / name)
    assert c.prepare_sources({"sensitivity": True}, source) == {}
    assert c.prepare_sources({}, source) == {}


@pytest.mark.parametrize(
    "cfg",
    [
        {"sensitivity": "true"},
        {"sensitivity": 1},
        {"publication": {}},
        {"publication": {"kind": "other"}},
        {"publication": {"kind": "cuffdiff"}},
        {"publication": {"kind": "standard", "groups": ["one", "one"]}},
    ],
)
def test_bad_configuration(cfg, tmp_path):
    with pytest.raises(ValueError):
        c.prepare_sources(cfg, tmp_path)


def test_paired_supplement_preserves_original_hits_and_fit(tmp_path):
    design, out = fitted(tmp_path)
    originals = {f: a.digest(f) for d in (design, out) for f in d.iterdir()}
    c.supplement(design, out)
    assert all(a.digest(f) == sha for f, sha in originals.items())
    assert {f.name for f in out.iterdir() if f not in originals} == {
        "comparison.json",
        "comparison.tsv",
        "published.tsv",
        "paired-only.json",
        "paired-only.tsv",
        "donor-differences.tsv",
    }
    secondary = a.read(out / "paired-only.json")
    assert secondary["formula"] == "~ donor + condition"
    assert secondary["donor_pairs"] == 6 and secondary["valid"] == 119
    metrics = a.read(out / "comparison.json")
    assert metrics["log2fc_multiplier"] == -1
    assert metrics["original_sha256"] == a.digest(tmp_path / "input/original.diff.gz")
    for model in ("primary", "paired"):
        m = metrics[model]
        assert m["paper_significant"] == 10 and m["paper_hits_mapped"] == 5
        assert m["comparable"] == m["matching_direction"] == m["both"] == 2
        assert m["all_matched"] == 3
    assert any("limit values" in w for w in metrics["warnings"])
    assert any("8 publication hits" in w for w in metrics["warnings"])
    hits = a.table(out / "published.tsv").set_index("symbol")
    assert len(hits) == 10
    assert hits.index[hits.primary_comparable == "True"].tolist() == ["A", "B"]
    assert hits.loc[["C", "D", "E", "absent", "X,Y"], "gene"].eq("").all()
    assert hits.loc[["G", "H", "J"], "primary_same_direction"].eq("").all()
    assert hits.at["J", "gene"] == "filtered"
    assert hits.at["C", "paper_unique"] == "False"
    panel = a.table(out / "comparison.tsv").set_index("gene")
    assert panel.index.tolist() == a.read(out / "summary.json")["shown"]
    assert panel.loc[["G1", "G0"], "paper_log2FC"].astype(float).tolist() == [-3, 2]
    assert panel.loc[["G2", "G5", "G6"], "primary_comparable"].eq("False").all()
    assert panel.primary_log2FoldChange.ne("").all()
    delta = a.table(out / "donor-differences.tsv").set_index("donor").astype(float)
    assert delta.index.tolist() == [f"{i:03}" for i in range(6)]
    assert (delta.G0 > 0).all() and (delta.G1 < 0).all()
    run.verify(design.parent)
    (tmp_path / "input/mapping.tsv").write_text("modified")
    with pytest.raises(ValueError, match="publication.mapping"):
        run.verify(design.parent)


def test_independent_sensitivity_has_no_pairs(tmp_path):
    design, out = fitted(tmp_path, design="independent", publication=False)
    c.supplement(design, out)
    info = a.read(out / "paired-only.json")
    assert info["formula"] == "~ condition" and info["donor_pairs"] == 0
    assert not (out / "donor-differences.tsv").exists()
    assert not (out / "published.tsv").exists()
    df = a.table(out / "paired-only.tsv").set_index("gene")
    assert float(df.at["G0", "log2FoldChange"]) > 0


def test_no_optional_inputs_or_no_batch(tmp_path):
    a.dump(tmp_path / "request.json", {})
    c.supplement(tmp_path, tmp_path)
    a.dump(tmp_path / "request.json", {"sensitivity": True})
    a.dump(
        tmp_path / "summary.json", {"formula": "~ donor + condition", "blockers": []}
    )
    with pytest.warns(UserWarning, match="no batch"):
        c.supplement(tmp_path, tmp_path)
    assert not list(tmp_path.glob("paired-only.*"))


def test_publication_only_checks_integrity_and_automatic_panel(tmp_path):
    design, out = fitted(tmp_path, sensitivity=False, features=[])
    for file, col, match in [
        ("effects.tsv", "padj", "BH"),
        ("effects.tsv", "low", "Wald"),
        ("normalization.tsv", "size_factor", "normalization"),
        ("omit-donor.tsv", "G0", "Leave-one-donor"),
    ]:
        path = out / file
        original = path.read_bytes()
        df = a.table(path)
        df.loc[0, col] = "0.875"
        df.to_csv(path, sep="\t", index=False)
        with pytest.raises(ValueError, match=match):
            c.supplement(design, out)
        path.write_bytes(original)
    c.supplement(design, out)
    assert (
        a.table(out / "comparison.tsv").gene.tolist()
        == a.read(out / "summary.json")["shown"]
    )
    assert "paired" not in a.read(out / "comparison.json")
    assert not (out / "paired-only.tsv").exists()


def test_direction_is_explicit_and_consistent(tmp_path):
    pub = paper(tmp_path)
    with pytest.raises(ValueError, match="publication.groups"):
        c._paper(pub, ["Vehicle", "Treated"])
    pub["groups"] = ["Dex", "Untreated"]
    tab, info = c._paper(pub, ["Vehicle", "Treated"])
    assert info["log2fc_multiplier"] == 1 and tab.paper_log2FC.iloc[0] == -2
    raw = pd.read_csv(pub["table"], sep="\t")
    raw.loc[0, "sample_2"] = "unknown"
    raw.to_csv(pub["table"], sep="\t", index=False)
    with pytest.raises(ValueError, match="consistent"):
        c._paper(pub, ["Vehicle", "Treated"])


def test_standard_single_common_gene_without_rank_correlation(tmp_path):
    pub = paper(tmp_path)
    pub.update(kind="standard", table="standard.tsv")
    pd.DataFrame(
        [
            dict(
                symbol="A",
                reference="A0",
                target="A1",
                log2FoldChange=1,
                padj=0.04,
                significant="yes",
                status="OK",
            )
        ]
    ).to_csv(pub["table"], sep="\t", index=False)
    effects = pd.DataFrame(
        dict(log2FoldChange=[-2], padj=[0.001], low=[-3], high=[-1]), index=["G0"]
    )
    c._compare(tmp_path, pub, ["A0", "A1"], ["G0"], {"primary": effects}, [])
    m = a.read(tmp_path / "comparison.json")["primary"]
    assert m["rho"] is None and m["significant"] == 1 and m["both"] == 0
