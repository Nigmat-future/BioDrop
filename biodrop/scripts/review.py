"""Record Claude Code SubagentStop decisions, tied to the exact artifacts reviewed."""

import hashlib
import json
import re
import sys
from pathlib import Path

STAGES = ("design", "analysis", "claims")


def require(test, message):
    if not test:
        raise ValueError(message)


def folder(cwd, run):
    require(re.fullmatch("[a-f0-9]{12}", run), "Invalid run identifier")
    root = Path(cwd).resolve() / "biodrop-runs" / run
    require(
        root.resolve() == root and root.is_dir(), "Missing or redirected run directory"
    )
    return root


def read_json(path):
    return json.loads(path.read_text(encoding="utf-8"))


def snapshot(root, stage):
    h = hashlib.sha256()
    for item in STAGES[: STAGES.index(stage) + 1]:
        d = root / item
        require(
            d.resolve() == d and (d / "summary.json").is_file(),
            "Incomplete stage: " + item,
        )
        paths = sorted(d.iterdir())
        if item != stage:
            paths.append(root / (item + ".review.json"))
        for p in paths:
            require(p.resolve() == p and p.is_file(), "Invalid evidence path")
            h.update(p.relative_to(root).as_posix().encode() + b"\0")
            with p.open("rb") as f:
                h.update(hashlib.file_digest(f, "sha256").digest())
    return h.hexdigest()


def validate(root, stage, result):
    require(
        result["stage"] == stage and result["run"] == root.name, "Wrong stage or run"
    )
    require(
        result["snapshot"] == snapshot(root, stage), "Evidence changed, restart review"
    )
    require(result["verdict"] in ("pass", "revise", "stop"), "Unknown verdict")
    for field in ("reason", "limits"):
        require(
            isinstance(result[field], str) and result[field].strip(), f"Missing {field}"
        )
    if result["verdict"] != "pass":
        return
    require(
        not read_json(root / "design" / "summary.json")["blockers"],
        "Cannot approve a blocked design",
    )
    if stage == "claims":
        claims = read_json(root / "claims" / "summary.json")
        checks = result["checks"]
        require(
            set(checks) == {c["id"] for c in claims}, "Review each claim exactly once"
        )
        for c in claims:
            check = checks[c["id"]]
            require(
                check["judgment"] == c["strength"] and check["reason"].strip(),
                "Revise unsupported wording",
            )


def passed(root, stage):
    agents = set()
    for item in STAGES[: STAGES.index(stage) + 1]:
        p = root / (item + ".review.json")
        require(p.is_file() and p.resolve() == p, "Independent review pending: " + item)
        result = read_json(p)
        validate(root, item, result)
        require(
            result.get("agent_id") not in agents, "A fresh review context is required"
        )
        agents.add(result.get("agent_id"))
        require(
            result["verdict"] == "pass" and result["agent_id"],
            "Review did not pass: " + item,
        )


def accept(root, result, agent_id, backend, source=None):
    stage = result["stage"]
    require(stage in STAGES and agent_id, "Missing stage or agent")
    if stage != "design":
        passed(root, STAGES[STAGES.index(stage) - 1])
        for prior in STAGES[: STAGES.index(stage)]:
            require(
                read_json(root / (prior + ".review.json"))["agent_id"] != agent_id,
                "Use a fresh reviewer",
            )
    validate(root, stage, result)
    result.update(agent_id=agent_id, backend=backend, source=source)
    with (root / (stage + ".review.json")).open("x", encoding="utf-8") as f:
        json.dump(result, f, ensure_ascii=False, indent=2)


def record(event):
    if (
        event.get("hook_event_name") != "SubagentStop"
        or event.get("agent_type") != "biodrop:reviewer"
    ):
        return
    result = json.loads(event["last_assistant_message"])
    root = folder(event["cwd"], result["run"])
    accept(root, result, event.get("agent_id"), "Claude Code · biodrop:reviewer")


if __name__ == "__main__":
    event = json.load(sys.stdin.buffer)
    try:
        record(event)
    except (KeyError, TypeError, ValueError, OSError, AttributeError) as exc:
        if event.get("stop_hook_active") or isinstance(exc, FileExistsError):
            print(
                "BioDrop could not record a new review. Check status.", file=sys.stderr
            )
            sys.exit(1)
        print(
            json.dumps(
                {
                    "decision": "block",
                    "reason": f"BioDrop review rejected: {exc}. Check the run and return only the required JSON.",
                }
            )
        )
