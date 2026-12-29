"""Find GEO cohorts for the exploratory leads of a completed BioDrop study.

    python biodrop.py replicate SOURCE OUT --query 'human muscle exercise' [--query ...]
    python biodrop.py replicate SOURCE OUT

Search metadata only. The host checks independence and comparability before fitting.
"""

import csv
import hashlib
import json
import os
import re
import ssl
import time
from datetime import datetime, timezone
from pathlib import Path
from urllib.error import HTTPError, URLError
from urllib.parse import urlencode
from urllib.request import urlopen

from biodrop import load, need, number, rows, save


def discovery(source):
    state = load(source / "loop.json")
    plan = load(source / "plan.json")
    review = load(source / "skeptic.json")
    need(
        state["next"]["action"] == "complete"
        and state["rounds"][-1]["review"] == "current"
        and review["evidence"] == state["evidence"],
        "finish independent review of the discovery study first",
    )
    page = (source / "report.html").read_text(encoding="utf-8")
    block = re.search(r'id="meta">(.*?)</script>', page, re.S)
    need(block, "missing discovery report metadata")
    meta = json.loads(block[1])
    need(
        meta.get("loop") == state
        and meta.get("plan") == plan
        and meta.get("skeptic") == review
        and meta.get("review") == "current",
        "restore the reviewed source report and inputs",
    )
    cohort = plan.get("cohort", "").strip().upper()
    need(re.fullmatch(r"GSE\d+", cohort), "GEO search needs the original GSE accession in plan.cohort")
    leads = [
        dict(
            feature=x["feature"],
            layer=x["layer"],
            expect="up" if x["effect"] > 0 else "down",
            discovery_effect=x["effect"],
            outcome=x["outcome"],
        )
        for x in state["analysis"]["leads"]
    ]
    need(leads, "this study has no exploratory leads")
    return dict(
        cohort=cohort,
        evidence=state["evidence"],
        question=plan["question"],
        contrast=plan["contrast"],
        scale=plan.get("scale"),
        leads=leads,
    )


def tls_context():
    try:
        return ssl.create_default_context(cafile=os.environ.get("SSL_CERT_FILE"))
    except ssl.SSLError:
        # A malformed Windows certificate store can prevent the default context from loading.
        if os.name != "nt" or os.environ.get("SSL_CERT_FILE"):
            raise
        import certifi

        return ssl.create_default_context(cafile=certifi.where())


def fetch(endpoint, **params):
    args = urlencode(dict(db="gds", retmode="json", tool="BioDrop", **params))
    url = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/" + endpoint + ".fcgi?" + args
    context = tls_context()
    for retry in range(4):
        time.sleep(0.4 * 2**retry)
        try:
            with urlopen(url, timeout=45, context=context) as stream:
                data = json.load(stream)
            if data.get("error"):
                raise ValueError(data["error"])
            return data
        except (HTTPError, URLError, TimeoutError, ValueError):
            if retry == 3:
                raise


def search(queries, cohort):
    matches = {}
    for n, query in enumerate([cohort + "[ACCN]", *queries]):
        term = "(" + query + ") AND gse[ETYP]"
        result = fetch("esearch", term=term, retmax=1000)["esearchresult"]
        need(len(result["idlist"]) == int(result["count"]), "narrow the GEO query to at most 1000 series")
        for uid in result["idlist"]:
            matches.setdefault(uid, []).append(n)
    records = {}
    ids = list(matches)
    for i in range(0, len(ids), 30):
        batch = ids[i : i + 30]
        summaries = fetch("esummary", id=",".join(batch))["result"]
        for uid in batch:
            r = summaries[uid]
            acc = r["accession"]
            need(re.fullmatch(r"GSE\d+", acc), "unexpected GEO accession")
            record = {
                k: r.get(k)
                for k in (
                    "title",
                    "summary",
                    "gpl",
                    "taxon",
                    "gdstype",
                    "n_samples",
                    "pubmedids",
                    "bioproject",
                    "pdat",
                )
            }
            record["queries"] = matches[uid]
            record["samples"] = {s["accession"]: s["title"] for s in r.get("samples", [])}
            records[acc] = record
    need(cohort in records, "could not verify discovery accession in GEO")
    original = records[cohort]
    need(
        original["samples"] and len(original["samples"]) == int(original["n_samples"]),
        "incomplete discovery sample metadata, cannot check overlap",
    )
    return records


def screen(records, cohort):
    source = records[cohort]
    for acc, r in records.items():
        shared = set(source["samples"]).intersection(r["samples"])
        if acc == cohort:
            reason = "discovery"
        elif shared:
            reason = "shared GSM"
        elif source["bioproject"] and source["bioproject"] == r["bioproject"]:
            reason = "same BioProject"
        elif not r["samples"] or len(r["samples"]) != int(r["n_samples"]):
            reason = "incomplete sample metadata"
        else:
            reason = "check design and participants"
        yield acc, reason


def freeze(out, data, screened):
    """Require an explicit design review. Neither an accession nor a high rank proves independence."""
    path = out / "replication-lock.json"
    plan = load(out / "replication-plan.json")
    need(
        plan.get("analysis") and plan.get("selection") and plan.get("endpoints"), "specify selection and analysis"
    )
    records = data["records"]
    ids, selected = set(), {}
    for end in plan["endpoints"]:
        acc, key = end["cohort"], end["id"]
        need(key and key not in ids, "duplicate or missing endpoint")
        ids.add(key)
        need(screened.get(acc) == "check design and participants", f"{acc} is not an eligible candidate")
        need(
            end.get("independence") and end.get("limits") and end.get("comparison"),
            f"explain independence, comparison and limitations for {key}",
        )
        need(
            end["kind"] in ("direct", "related", "interaction")
            and (end["expect"] == "same" if end["kind"] != "interaction" else end["expect"] in ("down", "up")),
            "keep discovery directions and separately specify any interaction",
        )
        need(type(end["n"]) is int and 3 <= end["n"] <= int(records[acc]["n_samples"]), "check independent units")
        r = records[acc]
        for other, x in selected.items():
            if other != acc:
                need(
                    not set(r["samples"]).intersection(x["samples"])
                    and not (r["bioproject"] and r["bioproject"] == x["bioproject"]),
                    f"possible overlap between {other} and {acc}",
                )
        selected[acc] = r
    protocol = dict(
        source=data["source"], plan=plan, search=hashlib.sha256((out / "candidates.json").read_bytes()).hexdigest()
    )
    if path.exists():
        before = load(path)
        need(before["protocol"] == protocol, "restore the frozen search and endpoints or use a fresh directory")
    else:
        need(not (out / "external.tsv").exists(), "freeze before fitting external data")
        save(path, dict(frozen=datetime.now(timezone.utc).isoformat(), protocol=protocol))
    return plan


def holm(ps):
    """Strong family-wise error control, including dependent comparisons."""
    adjusted = [1.0] * len(ps)
    last = 0
    for rank, i in enumerate(sorted(range(len(ps)), key=ps.__getitem__)):
        last = min(1, max(last, (len(ps) - rank) * ps[i]))
        adjusted[i] = last
    return adjusted


def evaluate(out, data, plan):
    expected = {
        (end["id"], lead["layer"], lead["feature"]): (end, lead)
        for end in plan["endpoints"]
        for lead in data["source"]["leads"]
    }
    values = {}
    for row in rows(out / "external.tsv"):
        key = (row["endpoint"], row.get("layer", ""), row["feature"])
        need(key in expected and key not in values, f"unexpected or duplicate test {key}")
        values[key] = row
    need(values.keys() == expected.keys(), "keep all planned tests, including missing results")
    results = []
    for key, (end, lead) in expected.items():
        row = values[key]
        want = lead["expect"] if end["expect"] == "same" else end["expect"]
        item = dict(
            endpoint=key[0], cohort=end["cohort"], kind=end["kind"], layer=key[1], feature=key[2], expect=want
        )
        effect, low, high, p = (number(row.get(k)) for k in ("effect", "low", "high", "p"))
        if row.get("missing", "").strip():
            need(effect is p is low is high is None, f"do not hide measurements as missing for {key}")
            item.update(missing=row["missing"], p=None)
        else:
            need(
                number(row.get("n")) == end["n"]
                and None not in (effect, low, high, p)
                and low <= effect <= high
                and 0 <= p <= 1,
                f"check effect, interval, sample count and p for {key}",
            )
            item.update(n=end["n"], effect=effect, low=low, high=high, p=p)
        results.append(item)
    for item, adj in zip(results, holm([x["p"] if x["p"] is not None else 1 for x in results])):
        if item["p"] is None:
            item.update(holm=None, outcome="missing")
        else:
            signed = item["effect"] * (1 if item["expect"] == "up" else -1)
            item.update(
                holm=adj,
                outcome="inconclusive"
                if adj >= 0.05 or signed == 0
                else "opposite"
                if signed < 0
                else "supported",
            )
    files = [out / "replication-lock.json", out / "external.tsv"]
    files.extend(
        out / name
        for name in ("sources.json", "INTERPRETATION.md", "endpoint-notes.json")
        if (out / name).is_file()
    )
    files.extend(sorted(p for p in (out / "code").rglob("*") if p.suffix.lower() in (".py", ".r", ".sh", ".jl")))
    seal = hashlib.sha256()
    for f in files:
        seal.update(f.relative_to(out).as_posix().encode() + hashlib.sha256(f.read_bytes()).digest())
    seal.update(json.dumps(results, sort_keys=True).encode())
    key = seal.hexdigest()[:16]
    review = load(out / "external-review.json", {})
    action = "review"
    if review and review.get("evidence") == key:
        need(
            isinstance(review.get("note"), str)
            and review["note"].strip()
            and isinstance(review.get("objections"), list)
            and all(isinstance(x, str) and x.strip() for x in review["objections"]),
            "invalid external review",
        )
        action = "revise" if review["objections"] else "complete"
    annotations = load(out / "endpoint-notes.json", {})
    need(
        isinstance(annotations, dict)
        and set(annotations) <= {e["id"] for e in plan["endpoints"]}
        and all(isinstance(s, str) and s.strip() for s in annotations.values()),
        "invalid endpoint notes",
    )
    return dict(
        action=action,
        evidence=key,
        tests=results,
        annotations=annotations,
        review=review if action != "review" else {},
    )


def advance(out, data, screened):
    state = dict(source=data["source"], action="screen")
    if (out / "replication-lock.json").exists() or (out / "replication-plan.json").exists():
        plan = freeze(out, data, screened)
        state.update(action="fit", endpoints=plan["endpoints"])
        if (out / "external.tsv").exists():
            state.update(evaluate(out, data, plan))
    save(out / "replication.json", state)
    report = out / "validation.html"
    if "tests" in state:
        fields = [
            "cohort",
            "endpoint",
            "kind",
            "layer",
            "feature",
            "expect",
            "n",
            "effect",
            "low",
            "high",
            "p",
            "holm",
            "outcome",
            "missing",
        ]
        with (out / "results.tsv").open("w", encoding="utf-8", newline="") as f:
            writer = csv.DictWriter(f, fieldnames=fields, delimiter="\t")
            writer.writeheader()
            for test in state["tests"]:
                writer.writerow(
                    {
                        k: "'" + v if isinstance(v, str) and v.startswith(("=", "+", "-", "@")) else v
                        for k, v in test.items()
                    }
                )
        template = Path(__file__).with_name("validation.html").read_text(encoding="utf-8")
        notes = out / "INTERPRETATION.md"
        summary = dict(
            state=state,
            plan=plan,
            total=len(screened) - 1,
            notes=notes.read_text(encoding="utf-8") if notes.is_file() else "",
        )
        payload = json.dumps(summary, ensure_ascii=False, allow_nan=False).replace("<", "\\u003c")
        report.write_text(template.replace("@@DATA@@", payload, 1), encoding="utf-8")
    elif report.exists():
        need(False, "previous validation report exists but input is incomplete")
    print("Next:", state["action"], state.get("evidence", ""))
    return state


def run(source, out, queries):
    need(source.resolve() != out.resolve(), "keep external evidence in a separate folder")
    original = discovery(source)
    path = out / "candidates.json"
    if path.exists():
        data = load(path)
        need(
            data["source"] == original and (not queries or data["queries"] == queries),
            "use a new folder for a changed source or search",
        )
    else:
        need(
            queries and all(q.strip().lower() not in ("", "undefined", "null") for q in queries),
            "specify at least one design-only --query",
        )
        for lead in original["leads"]:
            pattern = r"(?<!\w)" + re.escape(lead["feature"]) + r"(?!\w)"
            need(not any(re.search(pattern, q, re.I) for q in queries), "search by design, not lead genes")
        records = search(queries, original["cohort"])
        data = dict(
            source=original, queries=queries, records=records, retrieved=datetime.now(timezone.utc).isoformat()
        )
        out.mkdir(parents=True, exist_ok=True)
        save(path, data)
    records = data["records"]
    screened = dict(screen(records, original["cohort"]))
    with (out / "screen.tsv").open("w", encoding="utf-8", newline="") as f:
        writer = csv.writer(f, delimiter="\t")
        writer.writerow(["GSE", "screen", "queries", "samples", "platform", "shared_pubmed", "title"])
        papers = set(records[original["cohort"]].get("pubmedids") or [])
        for acc, status in screened.items():
            r = records[acc]
            title = (r.get("title") or "").strip()
            if title.startswith(("=", "+", "-", "@")):
                title = "'" + title
            shared = sorted(papers.intersection(r.get("pubmedids") or []))
            writer.writerow(
                [
                    acc,
                    status,
                    ",".join(map(str, r["queries"])),
                    r["n_samples"],
                    r["gpl"],
                    ",".join(map(str, shared)),
                    title,
                ]
            )
    print(len(records), "GEO series including source.", len(original["leads"]), "frozen leads.")
    return advance(out, data, screened)
