"""Whole research turns with synthetic fits. No network or real reviewer needed."""

import json
import re
import subprocess
import sys

import pytest

import test_biodrop
from test_biodrop import SKILL, b, claim, edit, fits, write

study = test_biodrop.study


def follow(folder, state):
    write(folder / "followup.json", {"from": state["rounds"][0]["snapshot"], "reason": "No further paired data."})


def review(folder, state, *, accept=True, missing=None):
    write(folder / "skeptic.json", {
        "evidence": state["evidence"], "claims": [{"stands": accept, "reason": "Synthetic review."}],
        "missing": missing or [],
    })


def test_resume_from_empty_to_reviewed_without_fabricating_work(tmp_path):
    folder = tmp_path / "new"
    assert b.loop(folder)["next"]["action"] == "plan"
    write(folder / "plan.json", dict(
        question="Does G0 rise?", unit={"name": "donor", "n": 3}, contrast=["A", "B"], targets=["G0"],
        choices={"Model": {"options": ["base", "adjusted"], "why": "batch"}},
    ))
    assert b.loop(folder)["next"] == {"action": "fit", "runs": ["a01", "a02"]}
    fits(folder)
    assert b.loop(folder)["next"] == {"action": "claim", "targets": ["G0"]}
    write(folder / "claims.json", [claim(say="G0 rises.")])
    first = b.loop(folder)
    assert first["next"]["action"] == "investigate"
    assert first["next"]["focus"]["kind"] == "lead"
    assert b.loop(folder) == first
    follow(folder, first)
    second = b.loop(folder)
    assert second["next"]["action"] == "review" and second["evidence"] != first["evidence"]
    review(folder, second)
    complete = b.loop(folder)
    assert complete["next"]["action"] == "complete"
    assert len(complete["rounds"]) == 1
    assert b.loop(folder) == complete
    page = (folder / "report.html").read_text(encoding="utf-8")
    assert json.loads(re.search(r'id="meta">(.*?)</script>', page, re.S)[1])["loop"] == complete


def test_cited_estimates_and_intervals_survive_plot_compression(study):
    def modify(run, gene, row):
        if gene == "G0":
            return [2.732381231, 2.212390163, 3.252372299, 1e-6]
        if gene == "G1":
            return None if run["omit"] == "d2" else [-1.123456, "NA", "NA", 1e-8]
        return row

    fits(study, modify)
    result = b.loop(study)
    page = (study / "report.html").read_text(encoding="utf-8")
    meta = json.loads(re.search(r'id="meta">(.*?)</script>', page, re.S)[1])
    lead = result["analysis"]["leads"][0]
    assert lead["feature"] == "G1"
    featured = [*result["analysis"]["claims"], *result["analysis"]["leads"]]
    assert set(meta["exact"]) == {str(item["at"]) for item in featured}
    for i, run in enumerate(meta["ids"]):
        table = b.Table({}, *b.fit(study / "fits" / f"{run}.tsv"))
        for item in featured:
            assert meta["exact"][str(item["at"])][i] == table.get((item["layer"], item["feature"]))


def test_matched_counterexample_then_refit_and_review(study):
    fits(study, lambda run, gene, row: [0.1, -1, 1, 0.9] if gene == "G0" and run["choices"]["Model"] == "Donor + batch" else row)
    first = b.loop(study)
    focus = first["next"]["focus"]
    assert (focus["kind"], focus["axis"], focus["changed"], focus["compared"]) == ("contrast", "Model", 2, 2)
    assert focus["example"] == ["a01", "a04"]
    follow(study, first)
    review(study, b.loop(study), missing=["Account for filtering."])
    assert b.loop(study)["next"]["action"] == "revise"
    options = b.load(study / "plan.json")["choices"]
    edit(study, choices={**options, "Filter": {"options": ["original", "strict"], "why": "low counts"}})
    pending = b.loop(study)
    assert pending["next"]["runs"] == ["a09", "a10", "a11", "a12", "a13"]
    assert "analysis" not in pending and "evidence" not in pending
    fits(study, lambda run, gene, row: [0.1, -1, 1, 0.9] if gene == "G0" and run["choices"]["Model"] == "Donor + batch" else row)
    current = b.loop(study)
    assert current["next"]["action"] == "review"
    before, after = current["rounds"]
    assert before["total"] == 5 and before["missing"] == ["Account for filtering."]
    assert after["total"] == 10 and after["review"] == "stale"
    review(study, current)
    assert b.loop(study)["next"]["action"] == "complete"


def test_objection_is_not_approval_and_code_is_evidence(study):
    follow(study, b.loop(study))
    current = b.loop(study)
    review(study, current, accept=False)
    assert b.loop(study)["next"]["objections"] == ["Synthetic review."]
    (study / "code").mkdir()
    (study / "code/model.R").write_text("# correction")
    updated = b.loop(study)
    assert updated["next"]["action"] == "review"
    assert updated["rounds"][0]["review"] == "objected"
    assert updated["rounds"][1]["review"] == "stale"


def test_pairs_use_actual_denominator_and_repeated_measures(study):
    rows = ["feature\tunit\tgroup\tvalue", "G0\td1\tA\t2", "G0\td1\tB\t5", "G0\td1\tB\t3",
            "G0\td2\tA\t4", "G0\td2\tB\t3", "G0\td3\tA\t3", "G0\td3\tB\tNA", "G1\td3\tB\t7"]
    (study / "units.tsv").write_text("\n".join(rows))
    write(study / "claims.json", [claim(say="Same direction in {units} of {n}.")])
    with pytest.raises(SystemExit, match="complete pairs"):
        b.loop(study)
    write(study / "claims.json", [claim(say="Same direction in {units} of {pairs} pairs.")])
    result = b.loop(study)
    assert result["next"]["focus"]["kind"] == "pairs"
    summary = result["analysis"]["claims"][0]
    assert [summary[k] for k in ("pairs", "up", "down", "median")] == [2, 1, 1, 0.5]


def test_failure_and_omission_have_different_meanings(study):
    (study / "fits/a03.tsv").unlink()
    edit(study, failed={"a03": "Did not converge"})
    result = b.loop(study)
    assert result["next"]["focus"]["kind"] == "coverage"
    assert result["rounds"][0]["total"] == 5
    assert all(x["outcome"] == "incomplete" for x in result["analysis"]["leads"])
    fits(study, lambda run, gene, row: [-1, -2, 0, 0.4] if run["omit"] == "d3" and gene == "G0" else row)
    assert b.loop(study)["next"]["focus"]["kind"] == "unit"


def test_exploration_keeps_losers_and_excludes_all_named_targets(study):
    def modify(run, gene, row):
        if run["omit"] == "d2":
            return {"G10": [-0.7, -1, 0, 0.2], "G11": [-0.2, -1, 1, 0.5], "G12": None}.get(gene, row)
        return row
    fits(study, modify)
    result = b.loop(study)
    leads = result["analysis"]["leads"]
    assert [(x["feature"], x["outcome"]) for x in leads] == [
        ("G1", "retained"), ("G10", "reversed"), ("G11", "weaker")]
    assert leads[1]["witness"] == "a07"
    assert result["rounds"][0]["held"] == 5


@pytest.mark.parametrize("change", [{"contrast": ["B", "A"]}, {"targets": []}, {"question": "Another question"}])
def test_loop_protects_primary_question(study, change):
    edit(study, **change)
    with pytest.raises(SystemExit, match="frozen"):
        b.loop(study)


def test_cannot_promote_a_lead_by_switching_the_primary_claim(study):
    first = b.loop(study)
    write(study / "claims.json", [claim(first["analysis"]["leads"][0]["feature"], say="Selected after inspection.")])
    with pytest.raises(SystemExit, match="primary claim"):
        b.loop(study)


def test_support_change_is_not_necessarily_a_direction_change(study):
    def modify(run, gene, row):
        if gene == "G0" and run["choices"]["Model"] == "Donor + batch":
            sign = -1 if run["choices"]["Test"] == "T1" else 1
            return [sign * 0.1, -1, 1, 0.8]
        return row

    fits(study, modify)
    focus = b.loop(study)["analysis"]["focus"]
    assert focus["changed"] == 2 and focus["crossed"] == 1


def test_flat_hypothesis_can_be_reviewed_but_margin_is_fixed(study):
    write(study / "claims.json", [claim("G30", "flat", "No meaningful effect.", margin=0.6)])
    first = b.loop(study)
    assert first["rounds"][0]["verdict"] == "holds" and first == b.loop(study)
    write(study / "claims.json", [claim("G30", "flat", "No meaningful effect.", margin=0.8)])
    with pytest.raises(SystemExit, match="margin"):
        b.loop(study)


def test_followup_bound_to_evidence_and_escaped(study):
    first = b.loop(study)
    write(study / "followup.json", {"from": "unrelated", "reason": "try again"})
    with pytest.raises(SystemExit, match="first snapshot"):
        b.loop(study)
    write(study / "followup.json", {"from": first["next"]["source"], "reason": "</script><script>bad()</script>"})
    b.loop(study)
    assert "<script>bad()" not in (study / "report.html").read_text(encoding="utf-8")


def test_stop_does_not_count_repeated_calls_or_suppress_dissent(study):
    follow(study, b.loop(study))
    for i in range(b.MAX_ROUNDS):
        if i:
            write(study / "claims.json", [claim(limit="Caution" + "!" * i)])
        current = b.loop(study)
        review(study, current, accept=False)
        result = b.loop(study)
        assert b.loop(study) == result
    assert result["next"]["action"] == "stop" and result["next"]["unresolved"]["objections"]
    assert len(result["rounds"]) == b.MAX_ROUNDS


def test_cohort_replay_is_optional_private_and_requires_a_fresh_win(tmp_path):
    memory = tmp_path / "ranks"
    for n in range(4):
        folder = tmp_path / f"study{n}"
        folder.mkdir()
        write(folder / "plan.json", dict(
            question="Does G0 rise?", cohort=f"secret name {n}", unit={"name": "donor", "n": 3},
            contrast=["A", "B"], omit=["d1", "d2", "d3"], targets=["G0"],
            choices={"Model": {"options": ["base", "adjusted"], "why": "batch"}},
        ))
        write(folder / "claims.json", [claim(say="G0 rises.")])
        initial = b.loop(folder, memory)
        assert initial["policy"]["rule"] == ("q" if n < 3 else "effect")

        def modify(run, gene, row):
            if gene in ("G5", "G6", "G7"):
                return [4, 3, 5, 1e-4]
            if run["omit"] == "d2" and gene in ("G1", "G10", "G11"):
                return [0.1, 0, 1, 0.3]
            return row

        fits(folder, modify)
        first = b.loop(folder, memory)
        assert first["analysis"]["kept"] == {"q": 0, "effect": 3, "bound": 3}
        assert first["rounds"][0]["held"] == 2
        if n == 3:
            assert [item["feature"] for item in first["analysis"]["leads"]] == ["G5", "G6", "G7"]
        follow(folder, first)
        waiting = b.loop(folder, memory)
        assert len(list(memory.glob("*.json"))) == n
        review(folder, waiting)
        done = b.loop(folder, memory)
        assert done == b.loop(folder, memory)
        assert len(list(memory.glob("*.json"))) == n + 1
    assert b.choose_policy(memory, {"cohort": "SECRET NAME 0"})["history"] == 3
    for file in memory.glob("*.json"):
        assert set(b.load(file)) == {"time", "version", "tested", "kept"}
    b.save(memory / "biodrop-challenge.json", dict(version=1, time="9999", tested=3, kept={"q": 3, "effect": 1, "bound": 2}))
    assert b.choose_policy(memory, {"cohort": "future"})["rule"] == "q"


def test_cli_loop_creates_a_worklist_without_running_study_scripts(tmp_path):
    (tmp_path / "code").mkdir()
    marker = tmp_path / "executed.txt"
    (tmp_path / "code" / "fit.py").write_text(f"open({str(marker)!r}, 'w').close()")
    subprocess.run([sys.executable, str(SKILL / "biodrop.py"), "loop", str(tmp_path)], check=True)
    assert b.load(tmp_path / "loop.json")["next"]["action"] == "plan"
    assert not marker.exists()
