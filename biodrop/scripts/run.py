"""CLI used by the Claude Code skill. Keep the run in the project working directory."""

import argparse
import json
import secrets
import sys
import tempfile
from pathlib import Path

from analysis import analyse, check, digest, dump, prepare, read
from example import generate
from review import STAGES, folder, passed, snapshot, validate


def verify(root):
    cfg = read(root / "design/request.json")
    for key, expected in read(root / "design/summary.json")["sources"].items():
        path = cfg
        for part in key.split("."):
            path = path[part]
        check(digest(path) == expected, f"{key} changed. Begin a new run.")


def status(root):
    from report import render

    verify(root)
    for stage in STAGES:
        if not (root / stage / "summary.json").exists():
            render(root)
            print(
                "Next action:",
                {"analysis": "compute", "claims": "draft"}[stage],
                root.name,
            )
            return
        receipt = root / (stage + ".review.json")
        if not receipt.exists():
            render(root)
            print(
                json.dumps(
                    dict(run=root.name, stage=stage, snapshot=snapshot(root, stage)),
                    ensure_ascii=False,
                )
            )
            return
        result = read(receipt)
        validate(root, stage, result)
        if result["verdict"] != "pass":
            render(root)
            print("HOLD:", result["reason"], result["limits"])
            return
        passed(root, stage)
    print("Ready for release:", root.name)


def start(request):
    from comparison import prepare_sources

    request = request.resolve()
    cfg = read(request)
    check(
        type(cfg.get("include_profiles", False)) is bool,
        "include_profiles must be a boolean",
    )
    extra = prepare_sources(cfg, request.parent)
    for key in ("counts", "metadata"):
        if key in cfg:
            cfg[key] = str((request.parent / cfg[key]).resolve(strict=True))
    run = secrets.token_hex(6)
    root = Path.cwd() / "biodrop-runs" / run
    root.mkdir(parents=True)
    folder(Path.cwd(), run)
    print("Run:", run)
    stage = root / "design"
    stage.mkdir()
    plan = prepare(cfg, stage)
    plan["sources"].update(extra)
    dump(stage / "summary.json", plan)
    return root


def compute(root):
    from figures import plot
    from comparison import supplement

    out = root / "analysis"
    check(not out.exists(), "Analysis already exists. Run status to inspect it.")
    # Failed acquisition, fitting or plotting must never create reviewable partial results.
    with tempfile.TemporaryDirectory(dir=root) as work:
        stage = Path(work) / "analysis"
        stage.mkdir()
        analyse(root / "design", stage)
        supplement(root / "design", stage)
        plot(root, stage)
        verify(root)
        stage.rename(out)


def draft(root, claims):
    import pandas as pd
    from delivery import FILES

    check(isinstance(claims, list) and 0 < len(claims) <= 12, "Expected 1–12 claims")
    info = read(root / "analysis/summary.json")
    df = pd.read_csv(
        root / "analysis/effects.tsv",
        sep="\t",
        dtype={"gene": str},
        keep_default_na=False,
    ).set_index("gene")
    for i, c in enumerate(claims):
        check(
            c["id"] == f"C{i + 1}" and c["text"].strip() and c["limit"].strip(),
            "Each claim needs an ID, text and limit",
        )
        check(c["strength"] in ("supported", "exploratory"), "Unknown strength")
        check(
            set(c) <= {"id", "text", "strength", "genes", "limit", "evidence"},
            "Unexpected claim field",
        )
        check(
            isinstance(c.get("evidence", []), list),
            "Provide a list of analysis filenames",
        )
        for evidence in c.get("evidence", []):
            check(
                isinstance(evidence, str)
                and evidence in FILES
                and (root / "analysis" / evidence).is_file(),
                "Evidence must be a file in analysis/",
            )
        check(
            isinstance(c["genes"], list)
            and c["genes"]
            and set(c["genes"]) <= set(info["shown"]),
            "Cite displayed genes",
        )
        if c["strength"] == "supported":
            check(
                not read(root / "design/request.json").get("publication"),
                "Use exploratory for publication comparisons",
            )
            check(
                info["selection"] == "requested"
                and all(float(df.loc[g, "padj"]) < 0.05 for g in c["genes"]),
                "Data-selected or non-significant results require exploratory wording",
            )
    (root / "claims").mkdir()
    dump(root / "claims/summary.json", claims)


def main():
    from report import render

    p = argparse.ArgumentParser()
    sub = p.add_subparsers(dest="action", required=True)
    sub.add_parser("plan").add_argument("request", type=Path)
    geo = sub.add_parser(
        "geo", help="Retrieve a public GEO series and start design review when mapped"
    )
    geo.add_argument("accession")
    geo.add_argument("--question")
    geo.add_argument("--cache", type=Path)
    geo.add_argument("--raw", action="store_true")
    sub.add_parser("demo")
    sub.add_parser("example").add_argument("directory", type=Path)
    for action in ("status", "compute", "draft", "release"):
        command = sub.add_parser(action)
        command.add_argument("run")
        if action == "draft":
            command.add_argument("file", type=Path)
    args = p.parse_args()
    if args.action == "example":
        print(generate(args.directory))
        return
    if args.action == "demo":
        # The standalone preview accepts NO external input and issues NO approvals.
        d = Path.cwd() / "biodrop-demo" / secrets.token_hex(6)
        root = start(generate(d))
        compute(root)
        print(render(root))
        return
    if args.action == "geo":
        from geo import fetch

        location = Path.cwd() / "biodrop-geo" / secrets.token_hex(6)
        request = fetch(
            args.accession, location, args.question, cache=args.cache, raw=args.raw
        )
        print("GEO:", request)
        if request.name != "request.json":
            print("Inspect the inventory and resolve sample design before planning.")
            return
        # Public study only. Local projects never embed all donor profiles by default.
        mapped = read(request)
        mapped["include_profiles"] = True
        dump(request, mapped)
        root = start(request)
    elif args.action == "plan":
        root = start(args.request)
    else:
        root = folder(Path.cwd(), args.run)
        verify(root)
        if args.action == "compute":
            passed(root, "design")
            compute(root)
        elif args.action == "draft":
            passed(root, "analysis")
            draft(root, read(args.file))
        elif args.action == "release":
            from delivery import bundle

            archive = bundle(root)
            print(root / "report.html")
            print(archive)
            return
    status(root)
    print(root / "progress.html")


if __name__ == "__main__":
    try:
        main()
    except (KeyError, ValueError, OSError, TypeError) as exc:
        sys.exit(f"BioDrop stopped: {exc}")
