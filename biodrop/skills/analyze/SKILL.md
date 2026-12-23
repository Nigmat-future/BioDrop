---
name: analyze
description: Answer a biological question from omics data, show whether the answer survives every defensible way of analysing it, and have a second agent try to break it. Use this for any group comparison in bulk, single-cell, spatial or protein data, for GEO accessions, count matrices, marker or pathway questions, and whenever someone asks if a result is real, robust or ready for reviewers. 适用于生信分析、差异表达、单细胞、空间转录组、类器官，以及“这个结果靠谱吗”。
---

# BioDrop

You already know how to analyse this, so there is no pipeline here. One analysis cannot show whether its answer came from the data or the analyst. Run every choice a careful reviewer would accept and let the script count.

Work in a new folder. `biodrop.py` sits beside this file and needs only Python 3.9+. Its errors say what to fix, so you need not read it.

## 1. Look

Before you look at any effect, learn from the source record or paper how the samples were made, what the independent unit is, and what else differs between the groups. If nothing tells you the unit, ask. If the contrast is also the batch, say so in the first limit, or stop if batch alone could give the answer. With fewer than three units on a side, say so and stop.

## 2. Freeze

Write `plan.json` before fitting anything, then run `python biodrop.py freeze FOLDER`.

```json
{"question": "...", "lang": "en or zh", "contrast": ["reference", "target"],
 "unit": {"name": "donor", "n": 4}, "scale": "log2 fold change", "value": "log2(normalized count + 1)",
 "targets": ["features the question names", "a positive control"], "data": "source, samples kept and excluded, why",
 "choices": {"Model": {"options": ["Donor", "Donor + batch"], "why": "..."}},
 "skip": [{"when": {"Model": "...", "Test": "..."}, "why": "..."}],
 "omit": ["each unit, when there are about twelve or fewer"],
 "left_out": ["what you rejected and why"], "facts": {"18 h": "where that number comes from"}}
```

The first option of each choice is the default. Offer an option only if you would defend it to a reviewer. Two packages running the same method are one option.

## 3. Fit

For each run in `runs.json` write `fits/<id>.tsv` with `feature`, `effect`, `low`, `high` and the unadjusted `p`, target relative to reference. Fit every measured feature, not only the targets. Add a `layer` column for cell types, regions or pathways. Sum cells, spots and wells to the unit first. Keep scripts in `code/`. Save `units.tsv` with `feature`, `unit`, `group`, `value` for anything you mention. A run that cannot finish goes in the plan as `"failed": {"a07": "reason"}` and still counts.

## 4. Claim

Write `claims.json`, the direct answer first and one claim per layer the question names, then run `python biodrop.py build FOLDER`.

```json
[{"feature": "CRISPLD2", "layer": "", "expect": "up", "say": "Yes. CRISPLD2 rises {effect}-fold.", "limit": "..."}]
```

`expect` is `up`, `down`, or `flat` with a `margin`, since a large P value is not evidence of no change. Numbers come from placeholders, shown as fold when the scale is log2:

- `{effect}` and `{q}` in the default analysis, `{min}` to `{max}` across all of them
- `{low}` to `{high}`, the widest interval any analysis gives
- `{units}` of `{n}` units moved the same way, by `{unit_min}` to `{unit_max}`

Any other number needs its source in `facts`.

## 5. Challenge

Start a fresh agent and give it only `skeptic.md` and the folder path. The user asked for this second agent by using BioDrop. If it rejects a sentence or names an analysis you would have to accept, fix that, freeze, fit, build, and start another fresh agent. Build once more so the report carries its verdict.

## 6. Answer

Look at the report. It is the deliverable, so make no second page. Reply with the answer, its verdict, what it depends on, and the link. Never sound surer than the report. Agreement on the same samples is not replication, so name an independent dataset that could test the claim.
