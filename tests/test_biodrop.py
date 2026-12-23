"""What must hold for the count to mean anything. Toy numbers only, never evidence about biology."""

import base64
import csv
import json
import re
import shutil
import subprocess
import sys
import zlib
from pathlib import Path

import pytest

SKILL = Path(__file__).resolve().parents[1] / "biodrop/skills/analyze"
sys.path.insert(0, str(SKILL))
import biodrop as b  # noqa: E402

GENES = [f"G{i}" for i in range(40)]


def write(path, value):
    path.write_text(json.dumps(value), encoding="utf-8")


def fits(study, change=lambda run, gene, row: row):
    """G0 to G19 respond, the rest do not. `change` edits one row, or drops it by returning None."""
    for run in b.load(study / "runs.json")["runs"]:
        with (study / "fits" / f"{run['id']}.tsv").open("w", newline="") as handle:
            out = csv.writer(handle, delimiter="\t")
            out.writerow(["feature", "effect", "low", "high", "p"])
            for i, gene in enumerate(GENES):
                sign = 1 if i % 2 == 0 else -1
                row = [sign * 2.0, sign * 2 - 0.5, sign * 2 + 0.5, 1e-6] if i < 20 else [sign * 0.1, -0.4, 0.4, 0.8]
                row = change(run, gene, row)
                if row:
                    out.writerow([gene, *row])


@pytest.fixture
def study(tmp_path):
    plan = dict(
        question="Does G0 rise? <script>alert(1)</script>", contrast=["A", "B"], unit={"name": "donor", "n": 3}, targets=["G0"],
        choices={"Model": {"options": ["Donor", "Donor + batch"], "why": "x"}, "Test": {"options": ["T1", "T2", "T3"], "why": "y"}},
        skip=[{"when": {"Model": "Donor + batch", "Test": "T3"}, "why": "singular"}], omit=["d1", "d2", "d3"],
        facts={"18 h": "methods section"},
    )  # fmt: skip
    write(tmp_path / "plan.json", plan)
    write(tmp_path / "claims.json", [claim()])
    b.freeze(tmp_path)
    fits(tmp_path)
    return tmp_path


def claim(gene="G0", expect="up", say="G0 rises {effect}-fold after 18 h.", limit="Same {n} donors.", **more):
    return dict(feature=gene, expect=expect, say=say, limit=limit, **more)


def report(study):
    b.build(study)
    page = (study / "report.html").read_text(encoding="utf-8")
    return page, json.loads(re.search(r'id="meta">(.*?)</script>', page, re.S)[1])


def verdict(study, *claims):
    write(study / "claims.json", claims)
    return report(study)[1]["claims"][0]


def edit(study, **change):
    write(study / "plan.json", {**b.load(study / "plan.json"), **change})


def test_every_combination_is_enumerated_before_results(study):
    runs = b.load(study / "runs.json")
    assert [bool(r["omit"]) for r in runs["runs"]] == [False] * 5 + [True] * 3
    assert runs["runs"][0]["choices"] == {"Model": "Donor", "Test": "T1"} and not runs["after_results"]


def test_a_frozen_analysis_cannot_be_withdrawn(study):
    edit(study, choices={"Model": {"options": ["Donor"], "why": "x"}, "Test": {"options": ["T1", "T2", "T3"], "why": "y"}}, skip=[])
    with pytest.raises(SystemExit, match="cannot be withdrawn"):
        b.freeze(study)
    with pytest.raises(SystemExit, match="disagree"):
        b.build(study)


def test_a_later_analysis_is_marked_and_must_be_run(study):
    choices = b.load(study / "plan.json")["choices"]
    edit(study, choices={**choices, "Filter": {"options": ["low", "high"], "why": "z"}})
    b.freeze(study)
    runs = b.load(study / "runs.json")["runs"]
    assert [r["id"] for r in runs[:8]] == [f"a{i:02}" for i in range(1, 9)] and len(runs) == 13
    assert all(r["added"] and r["choices"]["Filter"] == "high" for r in runs[8:])
    with pytest.raises(SystemExit, match="no fits for a09"):
        b.build(study)


def test_a_crashed_analysis_stays_in_the_denominator(study):
    (study / "fits/a03.tsv").unlink()
    edit(study, failed={"a03": "did not converge"})
    result = verdict(study, claim())
    assert (result["held"], result["tested"], result["total"], result["verdict"]) == (4, 4, 5, "tested")


def test_plan_written_after_results_says_so(study):
    (study / "runs.json").unlink()
    b.freeze(study)
    assert report(study)[1]["late"] is True


def test_verdicts_are_counted_and_name_the_choice(study):
    assert verdict(study, claim())["verdict"] == "holds"
    fits(study, lambda run, g, row: [0.1, -1, 1, 0.9] if g == "G0" and run["choices"]["Model"] == "Donor + batch" else row)
    result = verdict(study, claim())
    assert result["verdict"] == "depends" and result["swing"] == ["Model", "Donor + batch", 0, 2] and result["held"] == 3
    assert verdict(study, claim(expect="down"))["verdict"] == "fails"


def test_identical_results_are_not_counted_as_extra_support(study):
    assert verdict(study, claim())["kinds"] == 1
    fits(study, lambda run, g, row: [row[0] + 0.01 * int(run["id"][1:]), *row[1:]] if g == "G0" else row)
    assert "kinds" not in verdict(study, claim())


def test_one_donor_can_overturn_a_claim(study):
    fits(study, lambda run, g, row: [-0.2, -1, 1, 0.9] if g == "G0" and run["omit"] == "d2" else row)
    result = verdict(study, claim())
    assert result["verdict"] == "unit" and result["turned"] == ["d2"] and result["held"] == 5


def test_no_change_needs_a_margin_and_a_narrow_interval(study):
    with pytest.raises(SystemExit, match="margin"):
        verdict(study, claim("G30", "flat", "G30 is flat."))
    assert verdict(study, claim("G30", "flat", "G30 is flat.", margin=0.5))["verdict"] == "holds"
    assert verdict(study, claim("G30", "flat", "G30 is flat.", margin=0.3))["verdict"] == "fails"


@pytest.mark.parametrize("say", ["G0 rises 4-fold.", "G0 rises {effect}-fold in 9 donors.", "G0 rises {effect}-fold, P = 0.001."])
def test_a_typed_number_stops_the_build(study, say):
    with pytest.raises(SystemExit, match="typed by hand"):
        verdict(study, claim(say=say))


def test_names_with_digits_are_not_typed_numbers(study):
    assert verdict(study, claim(say="G0 rises {effect}-fold in CD14+ and FCGR3A cells, not in CXCL10-high donor N061011."))


def test_rewriting_the_plan_after_the_freeze_is_reported(study):
    assert report(study)[1]["edited"] == []
    edit(study, data="other samples", failed={}, facts={"18 h": "methods", "2 mM": "methods"})
    assert report(study)[1]["edited"] == ["data"]


def test_donor_changes_are_computed_not_typed(study):
    edit(study, value="log2(count + 1)")
    lines = ["feature\tunit\tgroup\tvalue"] + [f"G0\td{i}\t{g}\t{v}" for i, change in ((1, 1), (2, 3), (3, -1)) for g, v in (("A", 5), ("B", 5 + change))]
    (study / "units.tsv").write_text("\n".join(lines))
    say = verdict(study, claim(say="G0 rises in {units} of {n} donors, {unit_min} to {unit_max}-fold."))["say"]
    assert [part["v"] for part in say if isinstance(part, dict)] == ["2", "3", "0.50", "8.00"]


def test_the_interval_quoted_is_the_widest_one(study):
    fits(study, lambda run, g, row: [2.0, 1.0, 4.0, 1e-3] if g == "G0" and run["id"] == "a03" else row)
    say = verdict(study, claim(say="G0 rises {effect}-fold ({low} to {high})."))["say"]
    assert [part["v"] for part in say if isinstance(part, dict)] == ["4.00", "2.00", "16.0"]


def test_a_reversed_contrast_stops_the_build(study):
    fits(study, lambda run, g, row: [-row[0], -row[2], -row[1], row[3]] if run["id"] == "a04" else row)
    with pytest.raises(SystemExit, match="a04 points the other way"):
        b.build(study)


def test_cells_cannot_pose_as_donors(study):
    lines = ["feature\tunit\tgroup\tvalue"] + [f"G0\tcell{i}\t{'AB'[i % 2]}\t1" for i in range(40)]
    (study / "units.tsv").write_text("\n".join(lines))
    with pytest.raises(SystemExit, match="not replicates"):
        b.build(study)


def test_adjustment_is_benjamini_hochberg_within_layer(tmp_path):
    p = [0.01, 0.04, 0.03, 0.2, 0.5]
    body = "".join(f"{layer}\tg{i}\t1\t0\t2\t{x}\n" for layer in "xy" for i, x in enumerate(p))
    (tmp_path / "a.tsv").write_text("layer\tfeature\teffect\tlow\thigh\tp\n" + body + "x\tskip\tNA\tNA\tNA\tNA\n")
    table = b.Table({}, *b.fit(tmp_path / "a.tsv"))
    assert len(table.index) == 10 and ("x", "skip") not in table
    for layer in "xy":
        assert [round(table[layer, f"g{i}"][3], 6) for i in range(5)] == [0.05, 0.066667, 0.066667, 0.25, 0.5]


def test_page_votes_match_the_exact_tables(study):
    """Values are rounded to 16 bits for the page. A call must never change side."""
    near = {"G0": 0.05 * 20 / 40 * (1 - 1e-9), "G1": 0.05 * 20 / 40, "G2": 0.05 * 20 / 40 * (1 + 1e-9)}
    fits(study, lambda run, g, row: [*row[:3], near.get(g, row[3] if row[3] > 0.1 else 0.05 * 20 / 40)])
    page, meta = report(study)
    raw = zlib.decompress(base64.b64decode(re.search(r'id="data">(.*?)</script>', page)[1]))
    names = json.loads(zlib.decompress(base64.b64decode(meta["names"])))
    size, blocks = 4 * len(names), []
    assert len(raw) == 2 * size * len(meta["ids"])
    for r, run in enumerate(meta["ids"]):
        half = raw[2 * size * r :][: 2 * size]
        parent = blocks[meta["parents"][r]] if r else [0] * size
        blocks.append([(half[i] | half[size + i] << 8) ^ parent[i] for i in range(size)])
        exact = b.Table({}, *b.fit(study / "fits" / f"{run}.tsv"))
        for f, name in enumerate(names):
            effect, below, skew, code = (blocks[r][k * len(names) + f] for k in range(4))
            sign = 0 if not effect else 1 if effect < 32768 else -1
            assert (0 if code <= meta["cut"] else sign) == b.call(exact[tuple(name)])
            low, high = ((x + 32768) % 65536 - 32768 for x in (effect - below, effect + below + skew))
            assert abs(low / meta["scale"] - exact[tuple(name)][1]) < 1e-3 > abs(high / meta["scale"] - exact[tuple(name)][2])


def test_the_second_opinion_expires_when_evidence_changes(study):
    seal = report(study)[1]["evidence"]
    write(study / "skeptic.json", {"evidence": seal, "claims": [{"stands": True, "reason": "ok"}]})
    assert report(study)[1]["review"] == "current"
    fits(study, lambda run, g, row: [row[0] * 1.01, *row[1:]] if g == "G9" else row)
    meta = report(study)[1]
    assert meta["review"] == "stale" and meta["skeptic"] == {}


def test_an_objection_reaches_the_reader(study):
    seal = report(study)[1]["evidence"]
    for claims in ({"G0": {"stands": True, "reason": "x"}}, [], [{"stands": "no", "reason": "x"}], [{"stands": False}]):
        write(study / "skeptic.json", {"evidence": seal, "claims": claims})
        with pytest.raises(SystemExit, match="skeptic.json"):
            b.build(study)
    write(study / "skeptic.json", {"evidence": seal, "claims": [{"stands": False, "reason": "labels are swapped"}]})
    meta = report(study)[1]
    assert meta["review"] == "objected" and meta["skeptic"]["claims"][0]["reason"] == "labels are swapped"


@pytest.mark.parametrize("value,shown", [(1712.3, "1,712"), (536.2, "536"), (61.23, "61.2"), (6.184, "6.18"), (0.52, "0.52"), (0.0312, "0.031")])
def test_large_folds_are_readable(value, shown):
    assert b.short(value) == shown


def test_a_sandbox_without_worker_processes_gives_the_same_report(study, monkeypatch):
    one = report(study)[1]["evidence"]
    monkeypatch.setattr(b, "LARGE", 0)
    monkeypatch.setattr(b, "ProcessPoolExecutor", lambda: (_ for _ in ()).throw(PermissionError("sandbox")))
    assert report(study)[1]["evidence"] == one


def test_text_from_data_cannot_run(study):
    page, _ = report(study)
    assert "<script>alert" not in page and "\\u003cscript>alert" in page


@pytest.mark.skipif(not shutil.which("node"), reason="needs Node.js")
def test_page_script_parses_and_speaks_both_languages(tmp_path):
    script = re.findall(r"<script>(.*?)</script>", (SKILL / "page.html").read_text(encoding="utf-8"), re.S)[-1]
    words = script[script.index("const WORDS") : script.index("const M =")]
    code = words + "const k = (o) => Object.keys(o).sort().join(); if (k(WORDS.en) !== k(WORDS.zh)) throw 1;"
    code += "for (const x in WORDS.en) if (typeof WORDS.en[x] === 'string') { const h = (s) => (s.match(/\\{\\w+\\}/g) || []).sort().join();"
    code += "if (h(WORDS.en[x]) !== h(WORDS.zh[x])) throw x; } if (/[\\u4e00-\\u9fff]/.test(JSON.stringify(WORDS.en))) throw 2;"
    (tmp_path / "words.js").write_text(code, encoding="utf-8")
    (tmp_path / "page.js").write_text(script, encoding="utf-8")
    subprocess.run(["node", tmp_path / "words.js"], check=True)
    subprocess.run(["node", "--check", tmp_path / "page.js"], check=True)


def test_the_skill_stays_small():
    assert len((SKILL / "SKILL.md").read_text(encoding="utf-8").split()) < 650
    assert {p.name for p in SKILL.iterdir() if p.is_file()} == {"SKILL.md", "skeptic.md", "biodrop.py", "page.html"}
