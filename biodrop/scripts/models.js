"use strict";

// site_data joins the fits by gene ID. Each fit stores log2FC, padj, low and high.
function validFit(row, offset) {
  for (let i = offset; i < offset + 4; i++) {
    if (!Number.isFinite(row[i])) return false;
  }
  return true;
}

function compareFits(rows) {
  const counts = { both: 0, a: 0, b: 0, neither: 0, missing: 0 };
  let sharedOpposite = 0;
  const genes = rows.map((row) => {
    const a = validFit(row, 3), b = validFit(row, 7);
    const category = !a || !b ? "missing"
      : row[4] < 0.05 ? (row[8] < 0.05 ? "both" : "a")
      : row[8] < 0.05 ? "b" : "neither";
    const opposite = a && b && ((row[3] < 0 && row[7] > 0) || (row[3] > 0 && row[7] < 0));
    counts[category]++;
    if (category === "both" && opposite) sharedOpposite++;
    return { row, category, opposite, best: Math.min(a ? row[4] : Infinity, b ? row[8] : Infinity) };
  });
  genes.sort((x, y) => x.best - y.best);
  return { genes, counts, sharedOpposite };
}

// Keep downloaded identifiers in a single text cell, including spreadsheet formula prefixes.
function modelText(value) {
  const text = String(value).replace(/[\t\r\n]/g, " ");
  return /^\s*[=+\-@]/.test(text) ? "'" + text : text;
}

function setupModels() {
  const { genes, counts, sharedOpposite } = compareFits(rows);
  const changed = counts.a + counts.b, paired = genes.length - counts.missing;
  const names = D.airway ? ["With ERCC", "Without ERCC"] : ["Primary", "Sensitivity"];
  const labels = { a: "A only", b: "B only", both: "Both", neither: "Neither", missing: "Unavailable" };
  const filter = $("modelFilter"), search = $("modelSearch"), reverse = $("opposite");
  const pageSize = 20;
  let matches, start;
  $set("modelContext", [D.accession, target + " vs " + ref, "Exploratory comparison"].filter(Boolean).join("   /   "));
  $set("modelSummary", paired
    ? N(changed) + " of " + N(paired) + " comparable genes pass in just one model. " +
      N(counts.both) + " pass in both, with " + N(sharedOpposite) + " showing opposite signs."
    : "No genes have valid estimates in both models.");
  const totals = [counts.both + counts.a, counts.both + counts.b];
  const scale = Math.max(1, ...totals);
  for (const [i, key] of ["a", "b"].entries()) {
    const title = key.toUpperCase() + " · " + names[i];
    const head = $(i ? "secondaryHead" : "primaryHead");
    head.textContent = title;
    elem("small", head, "log₂ FC / adj. P");
    const bar = elem("div", $("modelBars"), undefined, "modelBar");
    elem("strong", bar, title);
    const track = elem("div", bar, undefined, "modelTrack");
    for (const cat of ["both", key]) {
      const segment = elem("i", track, undefined, cat);
      segment.style.width = (100 * counts[cat]) / scale + "%";
    }
    elem("b", bar, N(totals[i]));
    const only = elem("button", bar, N(counts[key]) + " unique", key);
    only.setAttribute("aria-label", "Show " + N(counts[key]) + " genes significant in " + labels[key]);
    only.onclick = () => selectCategory(key);
  }
  $set("modelLimits", "BH-adjusted P < 0.05 in each fit. Teal marks shared hits. " +
    (counts.missing ? N(counts.missing) + " genes lack one valid fit and are excluded from the bars. " : "") +
    (D.airway ? "Only one of four donor pairs changes ERCC label. Both fits have low residual degrees of freedom."
      : "A " + P.formula + " · B " + D.secondary.formula + ". More hits do not establish a better model."));
  filter.add(new Option("Changed significance · " + N(changed), "changed"));
  for (const key of ["a", "b", "both", "neither", "missing"]) {
    if (key !== "missing" || counts.missing)
      filter.add(new Option(labels[key] + " · " + N(counts[key]), key));
  }
  filter.add(new Option("All genes · " + N(genes.length), "all"));
  if (!changed) filter.value = "all";

  function selectCategory(key) {
    filter.value = key;
    reverse.checked = false;
    search.value = "";
    update();
  }

  function update() {
    const term = search.value.trim().toLowerCase(), group = filter.value;
    matches = genes.filter(({ row, category, opposite }) => {
      if (reverse.checked && !opposite) return false;
      if (group === "changed" ? category !== "a" && category !== "b"
        : group !== "all" && group !== category) return false;
      return !term || [row[0], row[1], idOf(row)].some((s) => s.toLowerCase().includes(term));
    });
    start = 0;
    draw();
  }

  function estimate(tr, row, offset) {
    const cell = elem("td", tr);
    if (!validFit(row, offset)) {
      cell.textContent = "—";
      return;
    }
    const fc = row[offset], p = row[offset + 1];
    elem("span", cell, signed(fc));
    // Rounding near the cutoff must not make a passing value look like 0.05.
    const qText = p === 0 ? "≈ 0" : p < 0.05 && Number(qval(p)) >= 0.05 ? "<0.05" : qval(p);
    elem("small", cell, qText, p < 0.05 ? "passes" : "");
    cell.title = "log₂ FC " + fc + " · adjusted P " + p;
  }

  function draw() {
    const end = Math.min(matches.length, start + pageSize);
    $set("modelCount", (end ? N(start + 1) + "–" + N(end) + " of " : "") + N(matches.length) + " genes");
    $("modelPrev").disabled = start === 0;
    $("modelNext").disabled = end === matches.length;
    $("modelDownload").disabled = !end;
    $("modelEmpty").hidden = !!end;
    const body = $("modelRows");
    body.replaceChildren();
    for (const { row, category, opposite } of matches.slice(start, end)) {
      const tr = elem("tr", body), name = elem("th", tr);
      name.scope = "row";
      const button = elem("button", name, row[1] + " ↗");
      if (idOf(row) !== row[1]) elem("small", name, idOf(row));
      button.onclick = () => {
        chosen = row;
        alt = category === "b" || !validFit(row, 3);
        $("model").value = alt ? "1" : "0";
        $("omit").value = "";
        chooseView("cloud");
        $("gene").scrollIntoView({ block: "nearest" });
      };
      estimate(tr, row, 3);
      estimate(tr, row, 7);
      const result = elem("td", tr, labels[category], category);
      if (opposite) elem("small", result, "Opposite signs");
    }
  }
  filter.onchange = reverse.onchange = search.oninput = update;
  $("modelPrev").onclick = () => { start -= pageSize; draw(); };
  $("modelNext").onclick = () => { start += pageSize; draw(); };
  $("modelReset").onclick = () => selectCategory("all");
  $("modelDownload").onclick = () => {
    const lines = ["gene\tlabel\tid\tprimary_log2FC\tprimary_padj\tsensitivity_log2FC\tsensitivity_padj\tsignificant_in\topposite_signs"];
    for (const { row, category, opposite } of matches) {
      const pair = (i) => validFit(row, i) ? [row[i], row[i + 1]] : ["", ""];
      lines.push([...[row[0], row[1], idOf(row)].map(modelText), ...pair(3), ...pair(7),
        ({ a: "primary_only", b: "sensitivity_only" })[category] || category,
        category === "missing" ? "" : opposite].join("\t"));
    }
    const link = document.createElement("a");
    link.download = "BioDrop-model-comparison.tsv";
    link.href = URL.createObjectURL(new Blob([lines.join("\n") + "\n"], { type: "text/tab-separated-values;charset=utf-8" }));
    link.click();
    setTimeout(() => URL.revokeObjectURL(link.href), 1000);
  };
  update();
}
