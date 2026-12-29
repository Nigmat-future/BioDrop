"""BioDrop. Freeze the analyses before seeing results, then count which findings survive them all.

    python biodrop.py freeze STUDY    plan.json -> runs.json
    python biodrop.py build  STUDY    fits, claims -> report.html, verdicts.tsv
    python biodrop.py loop   STUDY [--memory DIR]    advance the study and write loop.json
    python biodrop.py replicate STUDY OUT [--query TERMS]    independently test exploratory leads in GEO

The host agent fits models. BioDrop runs the comparisons and chooses the next question.
"""

import argparse
import base64
import csv
import hashlib
import json
import math
import re
import sys
import tempfile
import zlib
from array import array
from concurrent.futures import BrokenExecutor, ProcessPoolExecutor
from datetime import datetime, timezone
from itertools import combinations, product, repeat
from operator import itemgetter, ne
from pathlib import Path
from statistics import median

ALPHA = 0.05
LARGE = 5e7  # bytes of fits from which several processes save time
HERE = Path(__file__).resolve().parent


def need(ok, why):
    if not ok:
        raise SystemExit("BioDrop stopped: " + why)


def load(path, default=None):
    if not path.is_file():
        need(default is not None, f"{path.name} is missing")
        return default
    try:
        return json.loads(path.read_text(encoding="utf-8-sig"))
    except json.JSONDecodeError as error:
        need(False, f"{path.name} is not valid JSON ({error})")


def save(path, value):
    text = json.dumps(value, ensure_ascii=False, indent=1, allow_nan=False)
    with tempfile.NamedTemporaryFile(dir=path.parent, delete=False) as temp:
        name = Path(temp.name)
        temp.write(text.encode("utf-8"))
    try:
        name.replace(path)
    finally:
        name.unlink(missing_ok=True)


def rows(path):
    with path.open(encoding="utf-8-sig", newline="") as handle:
        yield from csv.DictReader(handle, delimiter="\t")


# ---------------------------------------------------------------- freeze


def grid(plan):
    """Every combination of the declared choices, then the default refitted without each unit."""
    axes = plan["choices"]
    names = list(axes)
    for name, axis in axes.items():
        need(len(set(axis["options"])) == len(axis["options"]) > 0, f"check the options of '{name}'")
        need(str(axis.get("why", "")).strip(), f"say why '{name}' is a real choice")
    skips = plan.get("skip", [])
    for skip in skips:
        need(skip.get("when") and skip.get("why"), "every skip needs 'when' and 'why'")
        for name, option in skip["when"].items():
            need(option in axes.get(name, {}).get("options", []), f"skip names an unknown option: {name} = {option}")
    runs = []
    for combo in product(*(axes[name]["options"] for name in names)):
        pick = dict(zip(names, combo))
        if not any(all(pick[k] == v for k, v in skip["when"].items()) for skip in skips):
            runs.append({"choices": pick, "omit": None})
    need(1 < len(runs) <= 256, f"{len(runs)} analyses. Declare between 2 and 256")
    default = {name: axes[name]["options"][0] for name in names}
    need(runs[0]["choices"] == default, "the first option of every choice is the default analysis, so it cannot be skipped")
    omit = plan.get("omit", [])
    need(all(omit) and len(set(omit)) == len(omit), "each omitted unit needs a unique non-empty ID")
    return runs + [{"choices": default, "omit": unit} for unit in omit]


def key(run, first):
    """Identify a run even after a later choice was added, whose first option describes the old runs."""
    return json.dumps([{**first, **run["choices"]}, run["omit"]], sort_keys=True)


def freeze(study):
    plan = load(study / "plan.json")
    for field in ("question", "contrast", "unit", "choices"):
        need(plan.get(field), f"plan.json needs '{field}'")
    need(len(plan["contrast"]) == 2, "contrast is [reference, target]")
    need(plan.get("lang", "en") in ("en", "zh"), "lang is en or zh")
    need(plan["unit"].get("name") and plan["unit"].get("n"), "unit needs the independent replicate and how many there are")
    runs, first = grid(plan), {name: axis["options"][0] for name, axis in plan["choices"].items()}
    now = datetime.now(timezone.utc).strftime("%Y-%m-%d %H:%M UTC")
    old = load(study / "runs.json", {})
    if old:
        known = {key(run, first): run for run in old["runs"]}
        gone = set(known) - {key(run, first) for run in runs}
        need(not gone, "a frozen analysis cannot be withdrawn. Restore it, and list it under 'failed' if it cannot run")
        count, fresh = len(old["runs"]), []
        for run in runs:
            if key(run, first) not in known:
                count += 1
                fresh.append({"id": f"a{count:02}", **run, "added": now})
        merged = [{**run, "choices": {**first, **run["choices"]}} for run in old["runs"]] + fresh
        if merged == old["runs"]:
            return
        save(study / "runs.json", {**old, "runs": merged})
        print(f"{len(fresh)} analyses added to {len(old['runs'])} already frozen. The report will say they came later.")
        return
    late = any((study / "fits").glob("*.tsv"))
    runs = [{"id": f"a{i:02}", **run, "added": None} for i, run in enumerate(runs, 1)]
    save(study / "runs.json", {"frozen": now, "after_results": late, "plan": plan, "runs": runs})
    (study / "fits").mkdir(exist_ok=True)
    print(f"{len(runs)} analyses frozen in runs.json. Write one fits/<id>.tsv for each.")


# ---------------------------------------------------------------- build


def number(text):
    try:
        value = float(text)
    except (TypeError, ValueError):
        return None
    return value if math.isfinite(value) else None


def fit(path):
    """Names, then effect, low, high and q for each. Q is recomputed so that every analysis obeys one rule."""
    names, values, families = {}, array("d"), {}
    with path.open(encoding="utf-8-sig", newline="") as handle:
        lines = csv.reader(handle, delimiter="\t")
        head = next(lines, [])
        need({"feature", "effect", "p"} <= set(head), f"{path.name} needs the columns feature, effect, low, high, p")
        wanted = ("layer", "feature", "effect", "low", "high", "p")
        pick = itemgetter(*(head.index(k) if k in head else len(head) for k in wanted))
        for i, row in enumerate(lines, 2):
            if not row:
                continue
            layer, feature, *numbers = pick(row + [""] * (len(head) + 1 - len(row)))
            need(feature and (layer, feature) not in names, f"{path.name} line {i}: blank or repeated feature '{feature}'")
            effect, low, high, p = map(number, numbers)
            if effect is None or p is None:
                continue
            need(0 <= p <= 1, f"{path.name} line {i}: p = {p}")
            if low is None or high is None:
                low = high = math.nan
            else:
                need(low <= effect <= high, f"{path.name} line {i}: the interval misses its own estimate")
            families.setdefault(layer, []).append(len(names))
            names[layer, feature] = None
            values.extend((effect, low, high, p))
    need(names, f"{path.name} has no usable rows")
    for members in families.values():  # Benjamini-Hochberg within each layer
        members.sort(key=lambda i: values[4 * i + 3], reverse=True)
        smallest = 1.0
        for rank, i in zip(range(len(members), 0, -1), members):
            values[4 * i + 3] = smallest = min(smallest, values[4 * i + 3] * len(members) / rank)
    return "\x1e".join("\x1f".join(name) for name in names), values


class Table:
    """One analysis, looked up by name but stored flat, because a cell atlas has millions of rows."""

    def __init__(self, index, names, values):
        spots = [index.setdefault(tuple(name.split("\x1f")), len(index)) for name in names.split("\x1e")]
        self.index, self.values = index, array("d", [math.nan]) * (4 * len(index))
        for i, spot in enumerate(spots):
            self.values[4 * spot : 4 * spot + 4] = values[4 * i : 4 * i + 4]

    def get(self, name, default=None):
        i = self.index.get(name, len(self.index))
        row = [None if x != x else x for x in self.values[4 * i : 4 * i + 4]]
        return row if row and row[0] is not None else default

    def __contains__(self, name):
        return self.get(name) is not None

    __getitem__ = get


def call(value):
    """+1 or -1 when an analysis reports a change, 0 when it does not, None when it could not test."""
    if value is None:
        return None
    return 0 if value[3] >= ALPHA else (value[0] > 0) - (value[0] < 0)


def supports(value, claim):
    if claim["expect"] == "flat":
        margin = claim["margin"]
        return value[1] is not None and -margin < value[1] and value[2] < margin
    return call(value) == (1 if claim["expect"] == "up" else -1)


def judge(name, claim, plan, runs, fits):
    """Count one claim over the frozen analyses. The agent never supplies this verdict."""
    want = claim["expect"]
    need(want in ("up", "down", "flat"), f"{name[1]}: expect is up, down or flat")
    margin = claim.get("margin")
    need(want != "flat" or (type(margin) in (int, float) and math.isfinite(margin) and margin > 0),
         f"{name[1]}: 'flat' needs a positive margin, because a large p value is not evidence of no change")

    held, tested, split, kinds = 0, 0, {}, set()
    for run in runs:
        if run["omit"] or run["id"] not in fits or name not in fits[run["id"]]:
            continue
        ok = supports(fits[run["id"]][name], claim)
        tested, held = tested + 1, held + ok
        kinds.add(tuple(fits[run["id"]][name]))
        for axis, option in run["choices"].items():
            cell = split.setdefault(axis, {}).setdefault(option, [0, 0])
            cell[0] += ok
            cell[1] += 1
    total = sum(not run["omit"] for run in runs)
    result = dict(held=held, tested=tested, total=total)
    if len(kinds) < tested:  # A choice that changes nothing must not pass for extra support.
        result["kinds"] = len(kinds)
    result["verdict"] = (
        "fails" if not held else "holds" if held == total else "tested" if held == tested >= total / 2 else "depends"
    )
    if result["verdict"] == "depends":  # Name the choice that best separates success from failure.
        gap = {
            axis: max(a / b for a, b in cells.values()) - min(a / b for a, b in cells.values())
            for axis, cells in split.items()
        }
        axis = max(gap, key=gap.get)
        option = min(split[axis], key=lambda o: split[axis][o][0] / split[axis][o][1])
        result["swing"] = [axis, option, *split[axis][option]]
    main = fits[runs[0]["id"]].get(name)
    need(main, f"{name[1]} was not tested in the default analysis")
    turned = [
        run["omit"]
        for run in runs
        if run["omit"] and (value := fits.get(run["id"], {}).get(name)) and value[0] * main[0] <= 0
    ]
    if turned and want != "flat":
        result.update(turned=turned, verdict="fails" if not held else "unit")
    return result


def short(x):
    """Three figures at most, and never 1.71e+03."""
    size = abs(x)
    return f"{x:,.0f}" if size >= 100 else f"{x:.1f}" if size >= 10 else f"{x:.2f}" if size >= 0.1 else f"{x:.2g}"


def paired(points):
    """Target minus reference inside each unit that was measured on both sides."""
    sides = {}
    for unit, side, value in points:
        sides.setdefault(unit, ([], []))[side].append(value)
    return [sum(b) / len(b) - sum(a) / len(a) for a, b in sides.values() if a and b]


def sentence(claim, name, plan, runs, fits, tally, points):
    """Fill the numbers from the tables. A digit that is neither computed nor sourced stops the build."""
    main = fits[runs[0]["id"]][name]
    found = [fits[r["id"]][name] for r in runs if not r["omit"] and name in fits.get(r["id"], {})]
    values, spans = [v[0] for v in found], [v[1:3] for v in found if v[1] is not None]
    fold = "log2" in plan.get("scale", "log2 fold change").lower()
    show = (lambda x: short(2**x)) if fold else short
    known = dict(
        effect=show(main[0]), min=show(min(values)), max=show(max(values)), q=f"{main[3]:.1e}",
        n=str(plan["unit"]["n"]), **{k: f"{v:,}" for k, v in tally.items()},
    )  # fmt: skip
    if spans:  # The widest interval any analysis gives, so nobody can quote the flattering one.
        known.update(low=show(min(low for low, _ in spans)), high=show(max(high for _, high in spans)))
    if each := paired(points):
        same = sum(x * main[0] > 0 for x in each)
        each = [short(2**x if "log2" in plan.get("value", "").lower() else x) for x in sorted(each)]
        known.update(units=str(same), pairs=str(len(each)), unit_min=each[0], unit_max=each[-1])
    text = claim["say"]
    if "{units}" in text and "{n}" in text and "{pairs}" not in text:
        need(known.get("pairs") == known["n"], f"{name[1]}: use {{units}} of {{pairs}} complete pairs. {{n}} counts all units")
    for field in ("say", "limit"):
        bare = claim.get(field, "")
        need(bare.strip(), f"{name[1]}: every claim needs '{field}'")
        names = [name[1], name[0], *plan["contrast"], *plan.get("facts", {}), *plan.get("omit", [])]
        names += [option for axis in plan["choices"].values() for option in axis["options"]]
        for word in sorted(filter(None, names), key=len, reverse=True):
            bare = bare.replace(word, "")
        loose = re.search(r"(?<![A-Za-z\d])\d[\d.,]*", re.sub(r"\{\w+\}", "", bare))
        need(
            not loose,
            f"'{loose and loose[0]}' in the {field} for {name[1]} was typed by hand. Use one of "
            f"{{{'}, {'.join(known)}}}, or add the phrase and its source to 'facts' in plan.json",
        )
    unknown = set(re.findall(r"\{(\w+)\}", text + claim["limit"])) - set(known)
    need(not unknown, f"unknown placeholder {{{', '.join(unknown)}}}. Available: {', '.join(known)}")
    fill = lambda s: re.split(r"(\{\w+\})", s)  # noqa: E731
    return [
        [{"v": known[part[1:-1]], "k": part[1:-1]} if re.fullmatch(r"\{\w+\}", part) else part for part in fill(s)]
        for s in (text, claim["limit"])
    ]


def pack(raw):
    return base64.b64encode(zlib.compress(raw)).decode()


def squeeze(values, order, scale, cut):
    """16-bit columns of effect, interval and -log10 q. Rounding never moves a call across the line."""
    clip = lambda x: -32768 if x != x else max(-32000, min(32000, round(x * scale)))  # noqa: E731
    columns = [array("H") for _ in range(4)]
    for i in order:
        effect, low, high, q = values[4 * i : 4 * i + 4]
        if effect != effect:
            four = (-32768, 0, 0, 0)
        else:
            strength = min(32000, round(-math.log10(max(q, 1e-160)) * 200))
            middle = clip(effect) or (effect > 0) - (effect < 0)
            below = middle - clip(low)
            # Most intervals are symmetric, so the fourth number is usually zero.
            four = (middle, below, clip(high) - middle - below, max(cut + 1, strength) if q < ALPHA else min(cut, strength))
        for column, x in zip(columns, four):
            column.append(x & 0xFFFF)
    block = columns[0] + columns[1] + columns[2] + columns[3]
    if sys.byteorder == "big":
        block.byteswap()
    return block.tobytes()


def chain(blocks):
    """Store each analysis as its difference from the most similar earlier one."""
    parents, out, thin = [], [], [block[:: max(1, len(block) // 4000) | 1] for block in blocks]
    for r, block in enumerate(blocks):
        parent = min(range(r), key=lambda s: sum(map(ne, thin[r], thin[s])), default=-1)
        if r:
            block = (int.from_bytes(block, "little") ^ int.from_bytes(blocks[parent], "little")).to_bytes(len(block), "little")
        parents.append(parent)
        out += block[0::2], block[1::2]
    return parents, pack(b"".join(out))


# -------------------------------------------------------- research loop

# Only the order of exploratory leads can change. Neither thresholds nor which
# confirmatory analyses count are learned. A case is a whole cohort, never a gene.
RULES = ("q", "effect", "bound")
LOOP_VERSION = 1
MAX_ROUNDS = 4


def cohort_key(plan):
    cohort = plan.get("cohort")
    need(isinstance(cohort, str) and cohort.strip(), "set plan.cohort to a stable dataset ID to use --memory")
    return hashlib.sha256(cohort.strip().casefold().encode()).hexdigest()


def choose_policy(memory, plan):
    """Select on older cohorts, challenge once on the newest, exclude this study."""
    policy = dict(rule="q", history=0)
    if memory is None:
        return policy
    own = cohort_key(plan)
    cases = []
    for file in memory.glob("biodrop-*.json"):
        if file.name == f"biodrop-{own}.json":
            continue
        record = load(file)
        need(isinstance(record, dict) and record.get("version") == LOOP_VERSION, f"invalid replay file {file.name}")
        n, wins = record.get("tested"), record.get("kept")
        need(type(n) is int and n > 0 and isinstance(wins, dict) and set(wins) == set(RULES)
             and all(type(v) is int and 0 <= v <= n for v in wins.values())
             and isinstance(record.get("time"), str), f"invalid ranking counts in {file.name}")
        cases.append((record["time"], file.name, {k: wins[k] / n for k in RULES}))
    cases.sort()
    policy["history"] = len(cases)
    if len(cases) >= 3:
        train = {k: sum(row[k] for _, _, row in cases[:-1]) / (len(cases) - 1) for k in RULES}
        last = cases[-1][2]
        best = max(RULES, key=train.get)
        policy.update(candidate=best, development=train, challenge=last)
        if train[best] > train["q"] and last[best] > last["q"]:
            policy["rule"] = best
    return policy


def screen(names, main, excluded, runs, fits, policy):
    """Nominate from the default fit alone, then challenge on every other fit."""
    pools = {}
    for i, name in enumerate(names):
        if name[1] in excluded:
            continue
        row = main.get(name)
        if not call(row):
            continue
        effect, low, high, q = row
        bound = -math.inf if low is None else low if effect > 0 else -high
        scores = {"q": -q, "effect": abs(effect), "bound": bound}
        pools.setdefault(name[0], []).append((i, scores))

    def challenge(i):
        name = names[i]
        effect = main[name][0]
        tested, weakest, witness = 0, 1.0, None
        for run in runs[1:]:
            value = fits.get(run["id"], {}).get(name)
            if value is not None:
                tested += 1
                ratio = value[0] / effect
                if ratio < weakest:
                    weakest, witness = ratio, run["id"]
        outcome = ("reversed" if weakest <= 0 else "weaker" if weakest < 0.5 else
                   "incomplete" if tested < len(runs) - 1 else "retained")
        return dict(at=i, feature=name[1], layer=name[0], effect=effect, q=main[name][3],
                    tested=tested, total=len(runs) - 1, witness=witness, outcome=outcome)

    leads, scores = [], dict.fromkeys(RULES, 0)
    for pool in pools.values():
        checked = {}
        for rule in RULES:
            best = sorted(pool, key=lambda p: (-p[1][rule], -p[1]["q"], names[p[0]]))[:3]
            for i, _ in best:
                if i not in checked:
                    checked[i] = challenge(i)
                scores[rule] += checked[i]["outcome"] == "retained"
                if rule == policy["rule"]:
                    leads.append(checked[i])
    return leads, scores


def investigate(names, claims, runs, fits, units, plan, policy):
    """Explain a split with matched fits. A marginal association can reflect another choice."""
    full = [r for r in runs if not r["omit"]]
    explanations = []
    for claim in claims:
        i = claim["at"]
        name = names[i]
        answers, effects = {}, {}
        for run in full:
            row = fits.get(run["id"], {}).get(name)
            if row:
                answers[run["id"]] = supports(row, claim)
                effects[run["id"]] = row[0]
        changes = []
        for axis in plan["choices"]:
            groups = {}
            for run in full:
                if run["id"] in answers:
                    other = tuple(v for k, v in sorted(run["choices"].items()) if k != axis)
                    groups.setdefault(other, []).append(run["id"])
            total, changed, crossed, example = 0, 0, 0, None
            for group in groups.values():
                for left, right in combinations(group, 2):
                    total += 1
                    if answers[left] != answers[right]:
                        changed += 1
                        crossed += effects[left] * effects[right] <= 0
                        if example is None:
                            example = [left, right] if answers[left] else [right, left]
            if changed:
                changes.append(dict(axis=axis, changed=changed, compared=total, crossed=crossed, example=example))
        changes.sort(key=lambda x: -x["changed"] / x["compared"])
        pairs = paired(units.get(i, []))
        info = dict(at=i, feature=name[1], layer=name[0], contrasts=changes, turned=claim.get("turned", []))
        if pairs:
            info.update(pairs=len(pairs), up=sum(d > 0 for d in pairs), down=sum(d < 0 for d in pairs),
                        median=median(pairs))
        explanations.append(info)

    excluded = set(plan.get("targets", [])) | {item["feature"] for item in explanations}
    leads, scores = screen(names, fits[runs[0]["id"]], excluded, runs, fits, policy)
    # The evidence determines which question the host should pursue first.
    focus = {"kind": "replicate", "at": claims[0]["at"]}
    for item, claim in zip(explanations, claims):
        if item["turned"]:
            focus = dict(kind="unit", at=item["at"], omitted=item["turned"])
        elif claim["tested"] != claim["total"]:
            focus = dict(kind="coverage", at=item["at"], missing=claim["total"] - claim["tested"])
        elif item["contrasts"]:
            focus = dict(kind="contrast", at=item["at"], **item["contrasts"][0])
        elif 0 < item.get("pairs", 0) < plan["unit"]["n"]:
            focus = dict(kind="pairs", at=item["at"], pairs=item["pairs"])
        else:
            continue
        break
    else:
        if leads:
            lead = leads[0]
            focus = dict(kind="lead", at=lead["at"], outcome=lead["outcome"], witness=lead["witness"])
    focus["layer"], focus["feature"] = names[focus["at"]]
    return dict(claims=explanations, leads=leads, kept=scores, focus=focus)


def advance(study, state, action, **details):
    if action in ("plan", "fit", "claim"):
        state.pop("analysis", None)
        state.pop("evidence", None)
    state["next"] = {"action": action, **details}
    save(study / "loop.json", state)
    print("Next:", json.dumps(state["next"], ensure_ascii=False))
    return state


def loop(study, memory=None):
    """Resume a folder without executing commands from study files or model replies."""
    study.mkdir(exist_ok=True, parents=True)
    state = load(study / "loop.json", {"version": LOOP_VERSION, "rounds": []})
    need(isinstance(state, dict) and state.get("version") == LOOP_VERSION, "unsupported loop.json version")
    if not (study / "plan.json").exists():
        return advance(study, state, "plan", needs=["question", "unit", "contrast", "choices", "targets"])
    plan = load(study / "plan.json")
    if memory is not None:
        cohort_key(plan)
    old = load(study / "runs.json", {})
    if old:
        for field in ("question", "contrast", "unit", "targets", "scale", "cohort"):
            need(old["plan"].get(field) == plan.get(field), f"restore frozen {field} or start a separate study")
        for axis, option in old["runs"][0]["choices"].items():
            opts = plan["choices"].get(axis, {}).get("options")
            need(opts and opts[0] == option, f"restore the frozen default for {axis}")
    if "policy" not in state:
        state["policy"] = choose_policy(memory, plan)
    need(state["policy"].get("rule") in RULES, "unknown ranking rule in loop.json")
    if len(state["rounds"]) >= MAX_ROUNDS:
        need(old and len(grid(plan)) == len(old["runs"]), "round budget exhausted. Do not extend the plan")
    freeze(study)
    runs = load(study / "runs.json")["runs"]
    failed = failed_runs(plan, runs)
    missing = [r["id"] for r in runs if not (study / "fits" / (r["id"] + ".tsv")).is_file() and r["id"] not in failed]
    if missing:
        return advance(study, state, "fit", runs=missing)
    if not (study / "claims.json").exists():
        return advance(study, state, "claim", targets=plan.get("targets", []))
    return build(study, state, memory)


def finish_round(study, state, meta, analysis, followup, memory):
    """Review and follow-up edit the current round. Only new evidence spends another round."""
    history = state["rounds"]
    snapshot = meta["snapshot"]
    primary = meta["claims"][0]
    if not history or history[-1]["snapshot"] != snapshot:
        history.append(dict(snapshot=snapshot, feature=analysis["claims"][0]["feature"],
                            layer=analysis["claims"][0]["layer"], expect=primary["expect"], margin=primary["margin"],
                            held=primary["held"], tested=primary["tested"], total=primary["total"],
                            verdict=primary["verdict"], runs=len(meta["runs"]), focus=analysis["focus"]))
    review, skeptic = meta["review"], meta["skeptic"]
    objections = [c["reason"] for c in skeptic.get("claims", []) if not c["stands"]]
    gaps = skeptic.get("missing", [])
    history[-1].update(review=review, objections=objections, missing=gaps)
    state.update(analysis=analysis, evidence=meta["evidence"], followup=followup)
    if not followup:
        action = dict(action="investigate", focus=analysis["focus"], source=history[0]["snapshot"])
    elif review in ("none", "stale"):
        action = dict(action="review", evidence=meta["evidence"])
    elif objections or gaps:
        action = dict(action="revise", objections=objections, missing=gaps)
    else:
        action = dict(action="complete")
    if action["action"] in ("revise", "investigate") and len(history) >= MAX_ROUNDS:
        action = dict(action="stop", reason="round_limit", unresolved=action)
    state["next"] = action
    meta["loop"] = state
    # Replaying never gives a dataset a second vote. Training needs a reviewed
    # study, a complete omission panel and a plan frozen before results.
    plan = meta["plan"]
    if (memory and action["action"] == "complete" and not meta["late"] and not plan.get("failed")
            and len(plan.get("omit", [])) == plan["unit"]["n"] and analysis["leads"]):
        memory.mkdir(parents=True, exist_ok=True)
        path = memory / f"biodrop-{cohort_key(plan)}.json"
        if not path.exists():
            save(path, dict(version=LOOP_VERSION, time=datetime.now(timezone.utc).isoformat(),
                            tested=len(analysis["leads"]), kept=analysis["kept"]))


def research(study, state, meta, names, fits):
    analysis = investigate(names, meta["claims"], meta["runs"], fits, meta["units"], meta["plan"], state["policy"])

    def digest(value):
        return hashlib.sha256(json.dumps(value, sort_keys=True, allow_nan=False).encode()).hexdigest()[:12]

    snapshot = digest([LOOP_VERSION, meta["evidence"], state["policy"], analysis])
    meta["snapshot"] = snapshot
    history = state["rounds"]
    if history:
        primary = analysis["claims"][0]
        need((primary["layer"], primary["feature"], meta["claims"][0]["expect"], meta["claims"][0]["margin"]) ==
             (history[0]["layer"], history[0]["feature"], history[0]["expect"], history[0].get("margin")),
             "keep the original primary claim, direction and margin. Report a negative result if unsupported")
    if history and history[-1]["snapshot"] != snapshot:
        need(len(history) < MAX_ROUNDS, "round budget exhausted. Report the unresolved questions")
    followup = load(study / "followup.json", {})
    if (study / "followup.json").is_file():
        need(isinstance(followup, dict) and history and followup.get("from") == history[0]["snapshot"],
             "followup.json must refer to the first snapshot")
        need(isinstance(followup.get("reason"), str) and followup["reason"].strip(),
             "followup.json needs a reason for adding a test or declining it")
        followup = {"from": followup["from"], "reason": followup["reason"]}
    meta["evidence"] = digest([snapshot, followup])
    return analysis, followup


def evidence(study, runs):
    """One fingerprint of everything a reviewer must have seen."""
    seal = hashlib.sha256()
    for path in [study / n for n in ("plan.json", "runs.json", "claims.json", "units.tsv")] + sorted(
        study / "fits" / f"{run['id']}.tsv" for run in runs
    ):
        if path.is_file():
            seal.update(path.name.encode() + hashlib.sha256(path.read_bytes()).digest())
    return seal.hexdigest()[:12]


def failed_runs(plan, runs):
    failed = plan.get("failed", {})
    need(isinstance(failed, dict) and set(failed) <= {r["id"] for r in runs}
         and all(isinstance(reason, str) and reason.strip() for reason in failed.values()),
         "failed must map frozen run IDs to reasons")
    need(runs[0]["id"] not in failed, "the default analysis has to run")
    return failed


def build(study, state=None, memory=None):
    if state is None and (study / "loop.json").is_file():
        return loop(study, memory)
    plan, frozen = load(study / "plan.json"), load(study / "runs.json")
    runs, first = frozen["runs"], {name: axis["options"][0] for name, axis in plan["choices"].items()}
    same = {key(run, first) for run in grid(plan)} == {key(run, first) for run in runs}
    need(same, "plan.json and runs.json disagree. Run freeze again")
    failed = failed_runs(plan, runs)
    missing = [r["id"] for r in runs if not (study / "fits" / f"{r['id']}.tsv").is_file() and r["id"] not in failed]
    need(not missing, f"no fits for {', '.join(missing)}. Run them, or give the reason under 'failed' in plan.json")
    files = [study / "fits" / f"{run['id']}.tsv" for run in runs if run["id"] not in failed]
    # A Windows worker cannot re-import a notebook or a stdin session.
    entrypoint = Path(getattr(sys.modules["__main__"], "__file__", "") or "")
    if entrypoint.is_file() and sum(file.stat().st_size for file in files) > LARGE:
        try:
            with ProcessPoolExecutor() as pool:
                return write(study, plan, frozen, files, pool.map, state, memory)
        except (OSError, BrokenExecutor):
            pass  # Some sandboxes refuse worker processes. One process gives the same report, later.
    return write(study, plan, frozen, files, map, state, memory)


def write(study, plan, frozen, files, spread, state=None, memory=None):
    runs, index = frozen["runs"], {}
    fits = {file.stem: Table(index, *found) for file, found in zip(files, spread(fit, files))}
    for table in fits.values():
        table.values.extend(repeat(math.nan, 4 * len(index) - len(table.values)))
    need(runs[0]["id"] in fits, "the default analysis has to run")
    main = fits[runs[0]["id"]]
    found, usual = list(index), [2 if q != q else q for q in main.values[3::4]]
    order = sorted(range(len(found)), key=lambda i: (found[i][0], usual[i], found[i]))
    names = [found[i] for i in order]

    # A swapped contrast is the easiest way to be confidently wrong.
    top = [found[i] for i in sorted(range(len(found)), key=usual.__getitem__)[:200] if usual[i] < 2]
    for run in runs[1:]:
        shared = [name for name in top if name in fits.get(run["id"], {})]
        agree = sum(fits[run["id"]][name][0] * main[name][0] > 0 for name in shared)
        need(len(shared) < 10 or agree > 0.4 * len(shared), f"{run['id']} points the other way. Check [reference, target]")

    full = [run for run in runs if not run["omit"]]
    done = [run for run in full if run["id"] in fits]
    calls = {}  # +1 up, -1 down, 0 no call, 2 not tested
    for run in done:
        values = fits[run["id"]].values
        calls[run["id"]] = [2 if e != e else 0 if q >= ALPHA else (e > 0) - (e < 0) for e, q in zip(values[0::4], values[3::4])]
    votes = [(v.count(1), v.count(-1), len(v) - v.count(2)) for v in zip(*calls.values())]
    held = [max(up, down) for up, down, _ in votes]
    tally = {"any": sum(h > 0 for h in held), "all": held.count(len(full)), "runs": len(full)}

    # How many calls change when one choice changes and nothing else does.
    sway = {}
    hits = {i: {n for n, c in enumerate(row) if c & 1} for i, row in calls.items()}
    for axis in plan["choices"]:
        moved = []
        for i, a in enumerate(done):
            for b in done[i + 1 :]:
                if [k for k in a["choices"] if a["choices"][k] != b["choices"][k]] == [axis]:
                    one, two = a["id"], b["id"]
                    moved.append(sum(calls[one][n] != 2 != calls[two][n] for n in hits[one] ^ hits[two]))
        sway[axis] = round(sum(moved) / len(moved)) if moved else None

    units, wanted = {}, {n: i for i, n in enumerate(names)}
    if (study / "units.tsv").is_file():
        people = set()
        for row in rows(study / "units.tsv"):
            name, value = (row.get("layer") or "", row["feature"]), number(row["value"])
            need(row["group"] in plan["contrast"], f"units.tsv has an unknown group '{row['group']}'")
            people.add(row["unit"])
            if name in wanted and value is not None:
                units.setdefault(wanted[name], []).append([row["unit"], plan["contrast"].index(row["group"]), value])
        need(len(people) == plan["unit"]["n"], f"units.tsv has {len(people)} units but the plan counts {plan['unit']['n']} "
             f"{plan['unit']['name']}s. Cells, wells and lanes are not replicates")  # fmt: skip

    asked, claims = frozen["plan"].get("targets", []), []
    for claim in load(study / "claims.json"):
        name = (claim.get("layer", ""), claim["feature"])
        need(any(name in f for f in fits.values()), f"{name[1]} is not in any fit")
        say, limit = sentence(claim, name, plan, runs, fits, tally, units.get(wanted[name], [])) if name in main else need(False, f"{name[1]} was not tested by default")
        claims.append(dict(at=wanted[name], say=say, limit=limit, expect=claim["expect"], margin=claim.get("margin"),
                           asked=name[1] in asked, **judge(name, claim, plan, runs, fits)))  # fmt: skip
    need(claims, "claims.json is empty. State what you would tell the person who asked")

    ids = [run["id"] for run in runs]
    reach = max(abs(x) for table in fits.values() for x in table.values[0::4] if x == x) or 1
    scale, cut = 32000 / (4 * reach), round(-math.log10(ALPHA) * 200)
    blank = array("d", [math.nan]) * (4 * len(names))
    flat = [fits[i].values if i in fits else blank for i in ids]
    parents, data = chain(list(spread(squeeze, flat, repeat(order), repeat(scale), repeat(cut))))

    edited = [k for k in {**frozen["plan"], **plan} if k not in ("facts", "failed") and plan.get(k) != frozen["plan"].get(k)]
    code = {p.relative_to(study).as_posix(): p.read_text(encoding="utf-8", errors="replace")
            for p in sorted((study / "code").rglob("*")) if p.suffix.lower() in (".py", ".r", ".sh", ".jl")}  # fmt: skip
    print_ = evidence(study, runs)
    if code:
        print_ = hashlib.sha256((print_ + json.dumps(code, sort_keys=True)).encode()).hexdigest()[:12]
    meta = dict(
        plan=plan, runs=runs, ids=ids, frozen=frozen["frozen"], late=frozen["after_results"], edited=edited,
        scale=scale, cut=cut, parents=parents, claims=claims, tally=tally, sway=sway, units=units, evidence=print_,
        code=code, made=datetime.now().strftime("%Y-%m-%d"),
    )
    if state is not None:
        analysis, followup = research(study, state, meta, names, fits)
        print_ = meta["evidence"]
    skeptic = load(study / "skeptic.json", {})
    review = "none" if not skeptic else "current" if skeptic.get("evidence") == print_ else "stale"
    if review == "current":
        said = skeptic.get("claims")
        need(isinstance(said, list) and len(said) == len(claims), "skeptic.json needs a list with one entry per claim, in order")
        need(all(isinstance(x, dict) and isinstance(x.get("stands"), bool) and x.get("reason") for x in said),
             "every entry in skeptic.json needs 'stands' (true or false) and 'reason'")  # fmt: skip
        review = "current" if all(x["stands"] for x in said) else "objected"
        gaps = skeptic.get("missing", [])
        need(isinstance(gaps, list) and all(isinstance(x, str) and x.strip() for x in gaps),
             "skeptic.json missing must be a list of required analyses")
        if state is not None and gaps:
            review = "objected"
    meta.update(review=review, skeptic=skeptic if review in ("current", "objected") else {})
    featured = {c["at"] for c in claims}
    if state is not None:
        finish_round(study, state, meta, analysis, followup, memory)
        featured.update(item["at"] for item in analysis["leads"])
    # Rounding a 16-bit plot coordinate can change the last digit of a quoted interval.
    meta["exact"] = {i: [fits[r].get(names[i]) if r in fits else None for r in ids] for i in sorted(featured)}
    # A repeated layer name costs nothing once compressed.
    meta["names"] = pack(json.dumps(names, ensure_ascii=False).encode())
    page = (HERE / "page.html").read_text(encoding="utf-8")
    safe = json.dumps(meta, ensure_ascii=False, separators=(",", ":")).replace("<", "\\u003c")
    title = plan["question"].replace("&", "&amp;").replace("<", "&lt;")
    for mark, text in (("@@title@@", title), ("@@lang@@", plan.get("lang", "en")), ("@@data@@", data), ("@@meta@@", safe)):
        page = page.replace(mark, text, 1)
    (study / "report.html").write_text(page, encoding="utf-8")

    with (study / "verdicts.tsv").open("w", encoding="utf-8", newline="") as handle:
        out = csv.writer(handle, delimiter="\t")
        out.writerow(["layer", "feature", "up", "down", "tested", "analyses", "default_effect", "default_q"])
        for i, name in zip(order, names):
            usual = main.get(name, [""] * 4)
            out.writerow([*name, *votes[i], len(full), usual[0], usual[3]])

    things = "feature-layer pairs" if any(name[0] for name in names) else "features"
    print(f"{tally['any']:,} {things} pass in at least one of {len(full)} analyses, {tally['all']:,} in all of them.")
    for c in claims:
        swing = "  weakest under {} = {} ({}/{})".format(*c["swing"]) if "swing" in c else ""
        print(f"  {' / '.join(filter(None, names[c['at']]))} {c['expect']}: {c['verdict']}, {c['held']}/{c['total']}{swing}")
    print(f"Skeptic: {review}. Evidence {print_}\n{study / 'report.html'}")
    if state is not None:
        return advance(study, state, **state["next"])


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    commands = parser.add_subparsers(dest="command", required=True)
    for command in ("freeze", "build", "loop", "replicate"):
        sub = commands.add_parser(command)
        sub.add_argument("study", type=Path)
        if command == "loop":
            sub.add_argument("--memory", type=Path, help="optional directory of reviewed cohort ranking scores")
        elif command == "replicate":
            sub.add_argument("out", type=Path, help="separate external validation folder")
            sub.add_argument("--query", action="append", help="GEO DataSets design terms for a new search")
    args = parser.parse_args()
    sys.stdout.reconfigure(encoding="utf-8")
    if args.command == "loop":
        loop(args.study.resolve(), args.memory)
    elif args.command == "replicate":
        from replication.geo import run

        run(args.study.resolve(), args.out.resolve(), args.query)
    else:
        {"freeze": freeze, "build": build}[args.command](args.study.resolve())
