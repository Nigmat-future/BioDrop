"""Synthetic-only end-to-end checks, using Claude-shaped events, never real approvals."""

import json
from hashlib import sha256
import re
from zipfile import ZipFile
import subprocess
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import pytest
import anndata as ad
from scipy.sparse import csr_matrix

import analysis as a
import review
import run
import delivery
import t3_review
from example import generate
from report import render

SCRIPTS = Path(__file__).resolve().parents[1] / "biodrop" / "scripts"


@pytest.fixture
def data(tmp_path, monkeypatch):
    monkeypatch.chdir(tmp_path)
    rng = np.random.default_rng(128)
    md = pd.DataFrame(
        {
            "id": [f"o{i}" for i in range(12)],
            "donor": [f"d{i}" for i in range(12)],
            "group": ["A"] * 6 + ["B"] * 6,
            "batch": ["X", "Y"] * 6,
        }
    )
    x = rng.negative_binomial(15, 0.18, size=(150, 12))
    x[0, 6:] *= 8
    x[-1, :] = 0
    counts = pd.DataFrame(
        x, index=[f"G{i}" for i in range(len(x))], columns=md.id.tolist()
    )
    cfg = dict(
        counts="x.csv",
        metadata="m.csv",
        question="B vs A?",
        raw_counts_confirmed=True,
        provenance="simulation",
        modality="bulk",
        level="basic",
        groups=["A", "B"],
        design="independent",
        context="tissue",
        features=["G0"],
    )
    return md, counts, cfg


def plan(data):
    md, counts, cfg = data
    counts.to_csv("x.csv", index_label="gene")
    md.to_csv("m.csv", index=False)
    a.dump(Path("request.json"), cfg)
    return run.start(Path("request.json"))


def event(root, stage, verdict="pass", checks=None):
    answer = dict(
        stage=stage,
        run=root.name,
        snapshot=review.snapshot(root, stage),
        verdict=verdict,
        reason="TEST",
        limits="TEST",
        checks=checks or {},
    )
    return dict(
        hook_event_name="SubagentStop",
        agent_type="biodrop:reviewer",
        agent_id="synthetic-" + stage,
        last_assistant_message=json.dumps(answer),
        cwd=str(root.parents[1]),
    )


def test_cli_chain(data):
    root = plan(data)

    def cli(*args, fail=False):
        result = subprocess.run(
            [
                sys.executable,
                "-B",
                str(SCRIPTS / "run.py"),
                args[0],
                root.name,
                *args[1:],
            ],
            capture_output=True,
            encoding="utf8",
            errors="replace",
        )
        assert bool(result.returncode) == fail, result.stderr
        return result.stdout

    cli("compute", fail=True)
    payload = event(root, "design")
    subprocess.run(
        [sys.executable, "-I", str(SCRIPTS / "review.py")],
        input=json.dumps(payload).encode(),
        check=True,
    )
    cli("compute")
    with pytest.raises(ValueError, match="fresh reviewer"):
        review.record({**event(root, "analysis"), "agent_id": payload["agent_id"]})
    tab = pd.read_csv(root / "analysis/effects.tsv", sep="\t", index_col=0)
    assert tab.loc["G0", "log2FoldChange"] > 1 and tab.loc["G0", "padj"] < 0.05
    assert a.read(root / "analysis/summary.json")["filtered"] == 1
    assert "batch" in a.read(root / "design/summary.json")["formula"]
    from statsmodels.stats.multitest import multipletests

    valid = tab.dropna(subset=["pvalue"])
    np.testing.assert_allclose(
        valid.padj, multipletests(valid.pvalue, method="fdr_bh")[1], rtol=1e-6
    )
    (root / "analysis/private-notes.tsv").write_text("PRIVATE")
    review.record(event(root, "analysis"))
    for name in ["../design/request.json", "private-notes.tsv", "comparison.tsv"]:
        with pytest.raises(ValueError, match="Evidence"):
            run.draft(
                root,
                [
                    dict(
                        id="C1",
                        text="G0",
                        genes=["G0"],
                        strength="exploratory",
                        limit="Test",
                        evidence=[name],
                    )
                ],
            )
    a.dump(
        Path("claims.json"),
        [
            dict(
                id="C1",
                text="G0 higher in B <script>alert(1)</script>",
                genes=["G0"],
                strength="supported",
                limit="synthetic",
            )
        ],
    )
    cli("draft", "claims.json")
    cli("release", fail=True)
    assert not (root / "report.html").exists()
    assert not list(root.glob("*.zip"))
    with pytest.raises(ValueError):
        review.record(event(root, "claims"))
    with pytest.raises(ValueError):
        review.record(
            event(
                root,
                "claims",
                checks={"C1": dict(judgment="unsupported", reason="TEST")},
            )
        )
    review.record(
        event(root, "claims", checks={"C1": dict(judgment="supported", reason="TEST")})
    )
    cli("release")
    report = (root / "report.html").read_text(encoding="utf-8")
    assert "G0 higher" in report and "<script>alert" not in report and "三轮" in report
    with ZipFile(root / f"BioDrop-{root.name}.zip") as z:
        checks = z.read("SHA256SUMS").decode().splitlines()
        assert len(checks) == len(z.namelist()) - 1
        for line in checks:
            expected, name = line.split("  ")
            assert sha256(z.read(name)).hexdigest() == expected
        assert not any(
            p.endswith(
                ("private-notes.tsv", "counts.tsv", "request.json", "metadata.tsv")
            )
            for p in z.namelist()
        )
        assert set(re.findall(r'href="([^"]+)"', report)) <= set(z.namelist())
        assert len(json.loads(z.read("reviews.json"))) == 3
        for name in z.namelist():
            if name.endswith((".json", ".html", ".txt")):
                assert b"agent_id" not in z.read(name)
                assert str(root.parent.parent).encode() not in z.read(name)
        assert z.read("report.html") == (root / "report.html").read_bytes()
    doc = json.loads(
        report.split('id="dataset" type="application/json">')[1].split("</script>")[0]
    )
    assert not doc["secondary"] and not doc["paper"]
    assert all(len(r) == 12 for r in doc["rows"]) and list(doc["profiles"]) == ["G0"]
    (root / "analysis/effects.tsv").write_text("changed")
    cli("release", fail=True)


def test_no_unreviewed_export(data):
    root = plan(data)
    with pytest.raises(ValueError, match="pending"):
        delivery.bundle(root)
    review.record(event(root, "design", "revise"))
    with pytest.raises(ValueError, match="did not pass"):
        delivery.bundle(root)
    assert not list(root.glob("*.zip"))


def test_t3_incomplete_or_mismatched(data):
    root = plan(data)
    task = dict(
        status="completed",
        workState="result_available",
        hasPendingChildRuns=False,
        hasPendingQuestion=False,
        taskId="node:delegated-task:synthetic",
        childThreadId="thread:delegated-task:synthetic",
        childRunId="R",
        latestTerminalRunId="R",
        latestTerminalStatus="completed",
        providerInstanceId="test",
        executedModel="test",
        latestTerminalSummary=None,
        summary=event(root, "design", "stop")["last_assistant_message"],
    )
    for change in (
        {"status": "failed"},
        {"hasPendingQuestion": True},
        {"latestTerminalRunId": "S"},
        {"latestTerminalSummary": "different"},
        {"executedModel": None},
        {"hasPendingChildRuns": True},
    ):
        with pytest.raises(ValueError):
            t3_review.completed({**task, **change})
    assert not (root / "design.review.json").exists()
    t3_review.completed(task)
    with pytest.raises(ValueError, match="did not pass"):
        review.passed(root, "design")


def test_private_profiles_require_boolean(data):
    data[2]["include_profiles"] = "false"
    with pytest.raises(ValueError, match="boolean"):
        plan(data)


def test_alt_report(data):
    data[2].update(sensitivity=True, include_profiles=True)
    root = plan(data)
    run.compute(root)
    html = render(root, inline=True).read_text(encoding="utf-8")
    doc = json.loads(
        html.split('id="dataset" type="application/json">')[1].split("</script>")[0]
    )
    assert len(doc["rows"]) == 149
    assert doc["secondary"]["formula"] == "~ condition"
    assert all(len(r[12]) == 12 for r in doc["rows"])
    assert (
        sum(r[8] is not None and r[8] < 0.05 for r in doc["rows"])
        == doc["secondary"]["hits"]
    )
    assert "href=" not in html


def test_spatial(data):
    md, counts, cfg = data
    cfg.update(modality="spatial", subset="inner", level="advanced")
    md["section"] = md.donor
    md["region"] = "inner"
    md["x"], md["y"] = 5, 8
    outside = md.assign(region="outer", x=6, id="z" + md.id)
    combined = pd.concat([md, outside])
    matrix = pd.concat([counts, counts.set_axis(outside.id, axis=1)], axis=1)
    root = plan((combined, matrix, cfg))
    assert a.read(root / "design/summary.json")["retained"] == 12
    total, units = a.frames(root / "design")
    assert total.G0.sum() == counts.loc["G0"].sum()
    assert (units.used == "1").all() and (units.available == "2").all()
    review.record(event(root, "design"))
    review.passed(root, "design")
    run.compute(root)
    assert (root / "analysis/omit-donor.tsv").exists()
    assert render(root).is_file()
    outside["x"] = 5
    with pytest.raises(ValueError, match="coordinates"):
        plan((pd.concat([md, outside]), matrix, cfg))


def test_single_sparse(data):
    md, counts, cfg = data
    md["cell_type"] = "type1"
    md["organoid"] = "org-" + md.id
    md["line"] = "l-" + md.donor
    obs = pd.concat([md, md.assign(id="b" + md.id)], ignore_index=True).set_index("id")
    mat = csr_matrix(np.vstack([counts.T, counts.T]))
    h = ad.AnnData(X=mat, obs=obs, var=pd.DataFrame(index=counts.index))
    cfg.update(counts="x.h5ad", context="organoid", modality="single", subset="type1")
    del cfg["metadata"]
    h.write_h5ad("x.h5ad")
    a.dump(Path("request.json"), cfg)
    with pytest.raises(ValueError, match="layers"):
        run.start(Path("request.json"))
    h.layers["counts"] = mat
    h.write_h5ad("x.h5ad")
    root = run.start(Path("request.json"))
    total, units = a.frames(root / "design")
    assert len(total) == 12 and (units.used == "2").all()
    assert total.G0.sum() == 2 * counts.loc["G0"].sum()


@pytest.mark.parametrize(
    "fault",
    [
        "pairing",
        "id",
        "duplicates",
        "negative",
        "fraction",
        "empty",
        "missing",
        "pool",
        "batch_missing",
    ],
)
def test_reject_bad_input(data, fault):
    md, c, cfg = data
    if fault == "pairing":
        cfg["design"] = "paired"
    if fault == "id":
        md.loc[0, "id"] = "x"
    if fault == "duplicates":
        c.columns = ["o0"] * 12
    if fault == "negative":
        c.iloc[0, 0] = -1
    if fault == "fraction":
        c[c.columns[0]] = c.iloc[:, 0].astype(float) + 0.01
    if fault == "empty":
        c.iloc[:, 0] = 0
    if fault == "missing":
        md.loc[0, "donor"] = ""
    if fault == "pool":
        md.loc[0, "donor"] = "d2"
    if fault == "batch_missing":
        md.loc[1, "batch"] = "unknown"
    with pytest.raises(ValueError):
        plan(data)


def test_blocked(data):
    md, c, cfg = data
    md["batch"] = md.group
    root = plan(data)
    with pytest.raises(ValueError, match="blocked"):
        review.record(event(root, "design"))
    review.record(event(root, "design", "stop"))
    with pytest.raises(ValueError, match="did not pass"):
        review.passed(root, "design")
    assert "已暂停" in render(root).read_text(encoding="utf8")


def test_pseudoreplicates(data):
    md, c, cfg = data
    md["donor"] = md.group
    md["batch"] = "batch1"
    md["cell_type"] = "c"
    cfg.update(modality="single")
    root = plan(data)
    assert a.read(root / "design/summary.json")["donors"] == 2
    with pytest.raises(ValueError, match="blocked"):
        review.record(event(root, "design"))


def test_integrity(data):
    root = plan(data)
    msg = event(root, "design")
    review.record({**msg, "agent_type": "other"})
    with pytest.raises(ValueError, match="pending"):
        review.passed(root, "design")
    (root / "design/units.tsv").write_text("altered")
    with pytest.raises(ValueError, match="changed"):
        review.record(msg)
    Path("x.csv").write_text("changed")
    with pytest.raises(ValueError, match="changed"):
        run.verify(root)


def test_demo(tmp_path, monkeypatch):
    monkeypatch.chdir(tmp_path)
    root = run.start(generate(tmp_path / "demo"))
    run.compute(root)
    m = a.read(root / "analysis/summary.json")
    assert m["tested"] + m["filtered"] + m["unavailable"] == 400
    assert m["direction"]["EPCAM"]["concordant"] == 7
    assert m["direction"]["KRT20"]["concordant"] == 8
    assert (
        pd.read_csv(root / "analysis/omit-donor.tsv", sep="\t", index_col=0).at[
            "D04", "EPCAM"
        ]
        < 0
    )
    run.status(root)
    with pytest.raises(ValueError, match="pending"):
        render(root, final=True)
    report = render(root).read_text(encoding="utf-8")
    assert "模拟数据" in report and "D04" in report and "未经完整审核" in report
    with pytest.raises(ValueError, match="exploratory"):
        run.draft(
            root,
            [
                dict(
                    id="C1",
                    text="Bad claim",
                    strength="supported",
                    limit="X",
                    genes=["EPCAM"],
                )
            ],
        )
