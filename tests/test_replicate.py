"""Offline checks for the independent cohort workflow."""

import json
import re
import subprocess
import sys

import pytest

from test_biodrop import SKILL, b, write
from replication import geo as rep


def record(study, sample, project):
    return dict(
        accession=study,
        samples={sample: "independent unit"},
        bioproject=project,
        n_samples=8,
        title="Study",
        gpl="1",
        queries=[1],
    )


def test_search_unions_design_queries_and_checks_accessions(monkeypatch):
    def fake(endpoint, **args):
        if endpoint == "esearch":
            ids = ["1"] if "ACCN" in args["term"] else ["1", "2"]
            return {"esearchresult": {"idlist": ids, "count": len(ids)}}
        assert args["id"] == "1,2"
        return {
            "result": {
                i: {"accession": "GSE" + i, "n_samples": 1, "samples": [{"accession": "GSM1", "title": "reused"}]}
                for i in "12"
            }
        }

    monkeypatch.setattr(rep, "fetch", fake)
    data = rep.search(["exercise", "leg"], "GSE1")
    assert data["GSE1"]["queries"] == [0, 1, 2]
    assert dict(rep.screen(data, "GSE1")) == {"GSE1": "discovery", "GSE2": "shared GSM"}


def test_holm_preserves_order_ties_and_missing_denominator():
    assert rep.holm([0.03, 1.0, 0.01, 0.03, 0.04]) == pytest.approx([0.12, 1, 0.05, 0.12, 0.12])


@pytest.fixture
def example(tmp_path, monkeypatch):
    src, out = tmp_path / "initial", tmp_path / "validation"
    src.mkdir()
    state = {
        "next": {"action": "complete"},
        "rounds": [{"review": "current"}],
        "evidence": "id",
        "analysis": {
            "leads": [
                dict(feature=f, layer="", effect=x, outcome="retained")
                for f, x in [("G1", 2), ("G2", -1), ("G3", -1)]
            ]
        },
    }
    plan = dict(cohort="GSE1", question="test", contrast=["NE", "Ex"])
    review = dict(evidence="id")
    for name, item in [("plan", plan), ("skeptic", review), ("loop", state)]:
        write(src / (name + ".json"), item)
    page = dict(review="current", loop=state, plan=plan, skeptic=review)
    (src / "report.html").write_text('<script id="meta">' + json.dumps(page) + "</script>")
    rec = {k: record(k, k, project) for k, project in [("GSE1", "A"), ("GSE2", "B"), ("GSE3", "A"), ("GSE4", "B")]}
    for k, r in rec.items():
        r["samples"] = {k + str(i): "unit" for i in range(8)}
    monkeypatch.setattr(rep, "search", lambda *args: rec)
    endpoint = dict(
        id="a",
        cohort="GSE2",
        n=4,
        kind="related",
        expect="same",
        comparison="post vs pre",
        limits="earlier time",
        independence="other recruitment",
    )
    plan = dict(selection="design", analysis="paired t", endpoints=[endpoint])
    return src, out, plan


def table(out):
    (out / "external.tsv").write_text(
        "endpoint\tfeature\tn\teffect\tlow\thigh\tp\tmissing\n"
        "a\tG1\t4\t1\t0.2\t1.8\t0.01\t\n"
        "a\tG2\t4\t1\t0.2\t1.8\t0.02\t\n"
        "a\tG3\t\t\t\t\t\tno probe\n"
    )


def test_external_loop_freeze_missing_opposite_review_and_staleness(example, monkeypatch):
    src, out, plan = example
    with pytest.raises(SystemExit, match="not lead"):
        rep.run(src, out, ["muscle g1"])
    assert rep.run(src, out, ["muscle"])["action"] == "screen"
    monkeypatch.setattr(rep, "search", lambda *_: pytest.fail("replay used network"))
    write(out / "replication-plan.json", plan)
    assert rep.run(src, out, None)["action"] == "fit"
    table(out)
    state = rep.run(src, out, None)
    assert state["action"] == "review"
    assert [t["outcome"] for t in state["tests"]] == ["supported", "opposite", "missing"]
    assert [t["holm"] for t in state["tests"]] == [0.03, 0.04, None]
    for objections, action in [(["check timing"], "revise"), ([], "complete")]:
        write(out / "external-review.json", dict(evidence=state["evidence"], note="review", objections=objections))
        assert rep.run(src, out, None)["action"] == action
    (out / "INTERPRETATION.md").write_text("</script><script>bad()</script>")
    assert rep.run(src, out, None)["action"] == "review"
    text = (out / "validation.html").read_text(encoding="utf-8")
    assert "<script>bad()" not in text
    assert json.loads(re.search(r'application/json">(.*?)</script>', text, re.S)[1])["state"]["review"] == {}
    plan["endpoints"][0]["n"] = 5
    write(out / "replication-plan.json", plan)
    with pytest.raises(SystemExit, match="restore the frozen"):
        rep.run(src, out, None)


def test_cannot_reuse_project_or_fit_before_lock(example):
    src, out, plan = example
    rep.run(src, out, ["muscle"])
    file = out / "replication-plan.json"
    end = plan["endpoints"][0]
    write(file, {**plan, "endpoints": [dict(end, cohort="GSE3")]})
    with pytest.raises(SystemExit, match="not an eligible"):
        rep.run(src, out, None)
    write(file, {**plan, "endpoints": [end, dict(end, id="b", cohort="GSE4")]})
    with pytest.raises(SystemExit, match="overlap"):
        rep.run(src, out, None)
    write(file, plan)
    table(out)
    with pytest.raises(SystemExit, match="freeze before fitting"):
        rep.run(src, out, None)


def test_review_clarification_reopens_review_without_replacing_frozen_tests(example):
    src, out, plan = example
    rep.run(src, out, ["exercise"])
    write(out / "replication-plan.json", plan)
    rep.run(src, out, None)
    table(out)
    first = rep.run(src, out, None)
    write(out / "external-review.json", dict(evidence=first["evidence"], note="timing", objections=["time"]))
    assert rep.run(src, out, None)["action"] == "revise"
    write(out / "endpoint-notes.json", {"a": "Within 30 minutes."})
    second = rep.run(src, out, None)
    assert second["action"] == "review" and second["evidence"] != first["evidence"]
    assert first["tests"] == second["tests"] and first["endpoints"] == second["endpoints"]
    assert "Within 30 minutes." in (out / "validation.html").read_text(encoding="utf-8")
    write(out / "endpoint-notes.json", {"unplanned": "Unknown endpoint"})
    with pytest.raises(SystemExit, match="invalid endpoint"):
        rep.run(src, out, None)


def test_offline_cli_keeps_discovery_read_only_and_does_not_count_interactions_as_replications(example):
    src, out, plan = example
    original = {p.name: p.read_bytes() for p in src.iterdir()}
    rep.run(src, out, ["muscle"])
    plan["endpoints"][0].update(kind="interaction", expect="down")
    write(out / "replication-plan.json", plan)
    cli = [sys.executable, str(SKILL / "biodrop.py"), "replicate", str(src), str(out)]
    subprocess.run(cli, check=True)
    table(out)
    subprocess.run(cli, check=True)
    state = b.load(out / "replication.json")
    assert [t["outcome"] for t in state["tests"]] == ["opposite", "opposite", "missing"]
    assert all(t["kind"] == "interaction" for t in state["tests"])
    assert (out / "validation.html").exists()
    assert len(list(b.rows(out / "results.tsv"))) == 3
    assert {p.name: p.read_bytes() for p in src.iterdir()} == original


def test_cannot_omit_failed_test_or_miscount_people(example):
    src, out, plan = example
    rep.run(src, out, ["muscle"])
    write(out / "replication-plan.json", plan)
    rep.run(src, out, None)
    table(out)
    f = out / "external.tsv"
    rows = f.read_text()
    f.write_text(rows.split("a\tG3")[0])
    with pytest.raises(SystemExit, match="keep all"):
        rep.run(src, out, None)
    f.write_text(rows.replace("G1\t4", "G1\t5"))
    with pytest.raises(SystemExit, match="sample count"):
        rep.run(src, out, None)
    write(src / "loop.json", {**b.load(src / "loop.json"), "next": {"action": "review"}})
    with pytest.raises(SystemExit, match="finish independent review"):
        rep.run(src, out, None)
