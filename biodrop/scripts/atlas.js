"use strict";
const D = JSON.parse(document.getElementById("dataset").textContent),
  P = D.plan;
const $ = (id) => document.getElementById(id),
  all = (q) => [...document.querySelectorAll(q)];
const color = (k) =>
  getComputedStyle(document.body)
    .getPropertyValue("--" + k)
    .trim();
const N = (x) => Number(x).toLocaleString("en-US");
const num = (x) => (Math.abs(x) < 0.005 && x !== 0 ? x.toPrecision(2) : x.toFixed(2));
const signed = (x) => (x > 0 ? "+" : "") + num(x);
const qval = (x) =>
  x === 0 ? "低于浮点精度" : x < 0.001 ? x.toExponential(2) : Number(x.toPrecision(4)).toString();
const fold = (x) => (Math.abs(x) > 9 ? Math.pow(2, x).toPrecision(3) : num(Math.pow(2, x)));
const $set = (id, value) => {
  $(id).textContent = value;
};
const finite = Number.isFinite;
function elem(tag, parent, txt, cls) {
  const el = document.createElement(tag);
  parent.appendChild(el);
  if (txt !== undefined) el.textContent = txt;
  if (cls) el.className = cls;
  return el;
}

let points = [],
  visible = [];
function extreme(arr, f, initial) {
  return arr.reduce((m, x) => Math.max(m, f(x)), initial);
}
function ticks(a, b, n) {
  if (!finite(b - a) || b <= a) return [];
  const raw = (b - a) / n,
    scale = 10 ** Math.floor(Math.log10(raw));
  const stride = [1, 2, 2.5, 5, 10].find((k) => k * scale >= raw) * scale,
    values = [];
  for (
    let j = Math.ceil(a / stride);
    finite(j) && j <= Math.floor(b / stride) && values.length <= n + 2;
    j++
  )
    values.push(Number((j * stride).toPrecision(6)));
  return values;
}
function graph() {
  const c = document.querySelector("#map canvas"),
    overlay = $("overlay"),
    w = c.clientWidth,
    h = c.clientHeight;
  if (!w || !h) return;
  const dpr = Math.min(3, window.devicePixelRatio || 1);
  c.width = w * dpr;
  c.height = h * dpr;
  const ctx = c.getContext("2d");
  ctx.scale(dpr, dpr);
  overlay.replaceChildren();
  overlay.setAttribute("viewBox", "0 0 " + w + " " + h);
  const paper = view === "paper",
    vol = !paper && shape === "volcano";
  const left = vol ? 51 : 38,
    right = w - 16,
    top = 34,
    base = h - 43;
  const xp = (r) => (paper ? r[11] : vol ? effect(r) : Math.log10(1 + r[2]));
  const yp = (r) => (vol ? Math.sqrt(Math.max(0, -Math.log10(Math.max(q(r), 1e-300)))) : effect(r));
  let xmin = -extreme(visible, (r) => -xp(r), 0),
    xmax = extreme(visible, xp, 0.25),
    ymin = -extreme(visible, (r) => -yp(r), 0),
    ymax = extreme(visible, yp, 0.25);
  if (paper) {
    xmin = ymin = Math.min(xmin, ymin);
    xmax = ymax = Math.max(xmax, ymax);
  }
  let dx = (xmax - xmin) * 0.055,
    dy = (ymax - ymin) * 0.06;
  xmin -= dx;
  xmax += dx;
  ymax += dy;
  if (!vol) ymin -= dy;
  const X = (v) => left + ((right - left) * (v - xmin)) / (xmax - xmin),
    Y = (v) => base - ((base - top) * (v - ymin)) / (ymax - ymin);
  label(
    overlay,
    left,
    15,
    paper ? "本次估计 · log₂ FC" : vol ? "校正 P 值" : "表达变化 · log₂ FC",
    "start",
  );
  label(
    overlay,
    (left + right) / 2,
    h - 4,
    paper ? "原文估计 · log₂ FC" : vol ? "表达变化 · log₂ FC" : "平均标准化计数 · log₁₀(x + 1)",
  );
  for (const x of ticks(xmin, xmax, w > 460 ? 8 : 5)) {
    const k = X(x);
    line(
      overlay,
      k,
      top,
      k,
      base,
      x === 0 ? "var(--quiet)" : "var(--rule)",
      x === 0 ? 0.9 : 0.5,
      "2 4",
    );
    label(overlay, k, base + 16, x);
  }
  const yt = vol
    ? [
        0,
        ...[0.25, 0.5, 1, 3, 6, 12, 24, 48, 80, 120, 180, 240, 300]
          .filter((v) => Math.sqrt(v) <= ymax)
          .map(Math.sqrt),
      ]
    : ticks(ymin, ymax, 7);
  let lastY = base + 40;
  for (const y of yt) {
    const k = Y(y);
    if (lastY - k < 23) continue;
    lastY = k;
    line(overlay, left, k, right, k, y === 0 ? "var(--quiet)" : "var(--rule)", 0.65, "2 4");
    label(
      overlay,
      left - 7,
      k + 4,
      vol ? (y < 1 ? Number((10 ** (-y * y)).toPrecision(2)) : "1e−" + Math.round(y * y)) : y,
      "end",
    );
  }
  if (paper) line(overlay, X(xmin), base, X(xmax), top, "var(--dim)", 1.15, "5 4");
  if (vol && Math.sqrt(-Math.log10(0.05)) <= ymax) {
    const k = Y(Math.sqrt(-Math.log10(0.05)));
    line(overlay, left, k, right, k, "var(--dim)", 0.9, "4 4");
    label(overlay, right, k - 6, "P adj. 0.05", "end", "hot");
  }
  const palette = { up: color("up"), down: color("down"), dim: color("quiet") };
  points = visible.map((r) => ({ x: X(xp(r)), y: Y(yp(r)), r }));
  for (const phase of ["dim", "down", "up"]) {
    ctx.fillStyle = palette[phase];
    ctx.strokeStyle = palette[phase];
    ctx.globalAlpha = paper ? 0.74 : phase === "dim" ? (points.length > 1000 ? 0.25 : 0.5) : 0.72;
    const radius = paper ? 3 : points.length < 1200 ? 2.65 : phase === "dim" ? 1.25 : 1.95;
    points.forEach(({ x, y, r }) => {
      if (tone(r) !== phase) return;
      ctx.beginPath();
      if (phase === "dim" && paper) {
        ctx.moveTo(x, y - 4);
        ctx.lineTo(x + 4, y);
        ctx.lineTo(x, y + 4);
        ctx.lineTo(x - 4, y);
        ctx.closePath();
        ctx.lineWidth = 1.6;
        ctx.stroke();
      } else {
        ctx.arc(x, y, radius, 0, Math.PI * 2);
        ctx.fill();
      }
    });
  }
  // Place the selected label first, then a few informative anchors, avoiding collisions.
  const anchors = ["up", "down"].map((key) =>
    points
      .filter((p) => tone(p.r) === key && p.r !== chosen && p.r[1].length < 13)
      .sort((a, b) => q(a.r) - q(b.r))
      .slice(0, 10),
  );
  const ordered = [
    points.find((p) => p.r === chosen),
    ...Array.from({ length: 10 }, (_, i) => anchors.map((a) => a[i])).flat(),
  ].filter(Boolean);
  const occupied = [];
  for (const pt of ordered) {
    const { x, y, r } = pt,
      active = r === chosen;
    if (occupied.length >= (paper ? 3 : w > 530 ? 5 : 3)) break;
    if (!active && Math.abs(effect(r)) < 0.3) continue;
    const name = r[1].length > 18 ? r[1].slice(0, 17) + "…" : r[1],
      width = name.length * 8 + 9;
    if (!active && occupied.some((b) => Math.hypot(b.x - x, b.y - y) < 32)) continue;
    let place;
    const side = effect(r) < 0 ? -1 : 1;
    for (const [sx, sy] of paper
      ? [
          [side, 1],
          [-side, -1],
          [side, -1],
          [-side, 1],
        ]
      : [
          [side, -1],
          [side, 1],
          [-side, -1],
          [-side, 1],
        ]) {
      const tx = x + sx * (paper ? 25 : 19),
        ty = y + sy * (paper ? 26 : 18),
        lo = sx === 1 ? tx : tx - width,
        hi = lo + width;
      if (
        lo < left ||
        hi > w - 3 ||
        ty < 26 ||
        ty > base - 5 ||
        occupied.some(
          (b) =>
            (lo < b.hi + 5 && hi > b.lo - 5 && Math.abs(ty - b.ty) < 21) ||
            (lo < b.x + 9 && hi > b.x - 9 && Math.abs(ty - b.y) < 18),
        )
      )
        continue;
      if (!active && points.some((p) => p.x > lo && p.x < hi && Math.abs(ty - p.y) < 9)) continue;
      place = { tx, ty, lo, hi, sx, x, y };
      break;
    }
    if (active) {
      dot(overlay, x, y, 8, "var(--page)").setAttribute("stroke", "var(--ink)");
      dot(overlay, x, y, 4, paint(r));
    }
    if (place) {
      const { tx, ty, sx } = place;
      line(overlay, x + sx * 5, y, tx, ty, active ? "var(--ink)" : "var(--quiet)", 0.9);
      label(overlay, tx + sx * 2, ty + 4, name, sx === 1 ? "start" : "end", "hot");
      occupied.push(place);
    }
  }
}
function nearest(event) {
  const box = event.currentTarget.getBoundingClientRect(),
    x = event.clientX - box.left,
    y = event.clientY - box.top;
  let best = null,
    d = event.pointerType === "touch" ? 400 : 105;
  for (const point of points) {
    const dist = (point.x - x) ** 2 + (point.y - y) ** 2;
    if (dist < d) {
      best = point;
      d = dist;
    }
  }
  return best;
}
const canvas = document.querySelector("canvas");
canvas.addEventListener("pointermove", (event) => {
  const p = nearest(event),
    tip = $("tooltip");
  tip.hidden = !p;
  if (!p) return;
  tip.textContent = p.r[1] + "   " + fold(effect(p.r)) + "×\n校正 P  " + qval(q(p.r));
  tip.style.left = Math.max(0, Math.min(canvas.clientWidth - tip.offsetWidth, p.x + 10)) + "px";
  tip.style.top = Math.max(0, p.y - tip.offsetHeight - 11) + "px";
});
canvas.onpointerleave = () => ($("tooltip").hidden = true);
canvas.onclick = (event) => {
  const p = nearest(event);
  if (p) {
    $("tooltip").hidden = true;
    showGene(p.r);
  }
};
function refresh() {
  const review = view === "review",
    models = view === "models",
    paper = view === "paper",
    forest = view === "panel";
  $("explore").hidden = review || models;
  $("models").hidden = !models;
  $("review").hidden = !review;
  $("modelBox").hidden = !D.secondary || review || models;
  all("nav button").forEach((b) => {
    b.hidden =
      (!rows.length && b.dataset.view !== "review") ||
      (b.dataset.view === "paper" && !D.paper) ||
      (b.dataset.view === "models" && !D.secondary);
    pressed(b, view === b.dataset.view);
  });
  if (review) return;
  if (models) {
    if (!$("modelFilter").options.length) setupModels();
    $set("foot", "A  " + P.formula + "   ·   B  " + D.secondary.formula);
    return;
  }
  $("modes").hidden = paper || forest;
  $("subtitle").hidden = !paper && !forest;
  $("forest").hidden = !forest;
  $("map").hidden = forest;
  all("[data-shape]").forEach((b) => pressed(b, b.dataset.shape === shape));
  visible = (forest ? panel : rows).filter((r) => usable(r) && (!paper || finite(r[11])));
  if (!visible.includes(chosen)) chosen = visible[0];
  const count = visible.length;
  $("legend").replaceChildren();
  $("shortcuts").replaceChildren();
  $("lookup").placeholder = forest ? "搜索指定基因" : "搜索基因名或 ID";
  const marker = (key, txt, value) => {
    const item = elem("span", $("legend")),
      symbol = elem("i", item);
    symbol.style.background = "var(--" + key + ")";
    item.append(txt + " ");
    elem("b", item, N(value));
  };
  const sig = visible.filter((r) => q(r) < 0.05);
  marker("up", "↑ 升高", sig.filter((r) => effect(r) > 0).length);
  marker("down", "↓ 降低", sig.filter((r) => effect(r) < 0).length);
  marker("quiet", "未达阈值", count - sig.length);
  if (paper) {
    $set("subtitle", "可绘制 " + count + " / " + D.paper.total + " 个原文差异基因");
    $set(
      "guide",
      "仅比较可唯一匹配且有有效估计的原文显著基因。虚线表示变化幅度相同，空心菱形表示本次未达阈值。" +
        (D.paper.limits ? "原文有极限占位值，未绘入散点图。" : ""),
    );
    $set(
      "caveat",
      "匹配基因中，" +
        visible.filter((r) => r[11] * effect(r) > 0).length +
        " 个变化方向与原文一致，" +
        sig.length +
        " 个仍达到校正 P < 0.05。仅表示这批数据的重合情况，不能视作独立验证或准确率。",
    );
  } else if (forest) {
    $set(
      "subtitle",
      D.selection === "requested" ? "指定基因 · 95% Wald 区间" : "按主模型校正 P 值选取 · 探索性",
    );
    $set(
      "guide",
      "横线为 95% Wald 区间，菱形表示未达阈值。热图中，蓝色表示该行相对较低，橙色表示较高。",
    );
    $set(
      "caveat",
      D.paired
        ? "同一位供者用一条线连接。" +
            (D.advanced ? "移除操作只重新计算对数均值差，保留全体样本的标准化结果。" : "")
        : "两组供者相互独立，图中的点不跨组配对。",
    );
  } else {
    $set(
      "guide",
      shape === "volcano"
        ? "每个点是一个基因。向右表示表达升高，越往上统计证据越强。纵轴按 √(−log₁₀ P) 排布。" +
            (visible.some((r) => q(r) < 1e-300) ? "低于 10⁻³⁰⁰ 的值在图上合并到上限。" : "")
        : "横轴为平均表达水平，纵轴为相对变化。选择任意点，查看估计值和不确定性。",
    );
    $set(
      "caveat",
      "在 " +
        N(count) +
        " 个可检验基因中，" +
        N(sig.length) +
        " 个达到校正 P < 0.05。" +
        (D.secondary ? "切换模型可检查结果对技术分层的敏感程度。" : "") +
        "未达阈值不能证明两组等效。",
    );
  }
  const options = panel.filter((r) => visible.includes(r));
  for (const r of options) {
    const b = elem("button", $("shortcuts"), r[1]);
    pressed(b, r === chosen);
    b.onclick = () => showGene(r);
  }
  $("individual").hidden = !chosen;
  document.querySelector("aside").hidden = !chosen;
  $set(
    "foot",
    (alt ? D.secondary.formula : P.formula) + "　·　" + (D.synthetic ? "模拟演示" : "本地报告"),
  );
  all("#sensitivity button").forEach((b, i) => pressed(b, i === Number(alt)));
  if (!chosen) {
    $("map").hidden = true;
    $("forest").replaceChildren();
    $set("caveat", "本视图没有可比较的记录。");
    return;
  }
  if (forest) compareGenes();
  else graph();
  detail();
}
function chooseView(name) {
  view = name;
  $("tooltip").hidden = true;
  $("matches").hidden = true;
  $("lookup").value = "";
  refresh();
  cue(view === "review" || view === "models" ? $(view) : $("explore"));
}
$("seal").onclick = () => {
  chooseView("review");
  document.querySelector(".reviews details").open = true;
  $("review").scrollIntoView({ block: "start" });
};
all("nav button").forEach((btn) => (btn.onclick = () => chooseView(btn.dataset.view)));
all("[data-shape]").forEach(
  (btn) =>
    (btn.onclick = () => {
      shape = btn.dataset.shape;
      refresh();
      cue($("map"));
    }),
);
$("model").onchange = () => {
  alt = $("model").value === "1";
  $("matches").hidden = true;
  $("lookup").value = "";
  refresh();
  cue($("explore"));
};
$("omit").onchange = () => trace(chosen);
const input = $("lookup"),
  list = $("matches");
input.oninput = () => {
  const term = input.value.trim().toLowerCase();
  list.replaceChildren();
  list.hidden = !term;
  if (!term) return;
  const matches = visible.filter(
    (r) =>
      r[0].toLowerCase().includes(term) ||
      r[1].toLowerCase().includes(term) ||
      idOf(r).toLowerCase().includes(term),
  );
  matches.sort((a, b) => Number(b[1].toLowerCase() === term) - Number(a[1].toLowerCase() === term));
  for (const r of matches.slice(0, 10)) {
    const btn = elem("button", list, r[1] + (idOf(r) === r[1] ? "" : " · " + idOf(r)));
    btn.onclick = () => showGene(r);
  }
  if (!matches.length) elem("p", list, "当前视图没有匹配记录。", "minor");
};
input.onkeydown = (e) => {
  if (e.key === "Enter") list.querySelector("button")?.click();
  if (e.key === "ArrowDown") {
    e.preventDefault();
    list.querySelector("button")?.focus();
  }
};
document.addEventListener("keydown", (e) => {
  if (e.key === "Escape") list.hidden = true;
});
document.addEventListener("click", (e) => {
  if (!e.target.closest(".lookup")) list.hidden = true;
});
let pending;
window.addEventListener("resize", () => {
  cancelAnimationFrame(pending);
  pending = requestAnimationFrame(refresh);
});
function svg(parent, tag, attrs, txt) {
  const el = document.createElementNS("http://www.w3.org/2000/svg", tag);
  Object.entries(attrs).forEach(([k, v]) => el.setAttribute(k, v));
  if (txt !== undefined) el.textContent = txt;
  parent.appendChild(el);
  return el;
}
function line(el, x1, y1, x2, y2, stroke = "var(--rule)", width = 1, dash = "") {
  return svg(el, "line", { x1, y1, x2, y2, stroke, "stroke-width": width, "stroke-dasharray": dash });
}
function dot(el, cx, cy, r, fill) {
  return svg(el, "circle", { cx, cy, r, fill });
}
function label(el, x, y, txt, anchor = "middle", style = "") {
  return svg(el, "text", { x, y, "text-anchor": anchor, class: style }, txt);
}
function pressed(btn, on) {
  btn.setAttribute("aria-pressed", String(on));
}
function cue(el) {
  el.classList.remove("arrive");
  void el.offsetWidth;
  el.classList.add("arrive");
}
for (let i = 0; i < 21; i++) {
  const t = (i * 2 * Math.PI) / 21,
    a = 7 + 2 * Math.cos(t * 3);
  const c = i < 6 ? "var(--up)" : "var(--ink)";
  line($("mark"), a * Math.cos(t), a * Math.sin(t), 18 * Math.cos(t), 18 * Math.sin(t), c, 1.6);
  dot($("mark"), 19 * Math.cos(t), 19 * Math.sin(t), 1.3, c);
}
const [ref, target] = D.groups;
$set("contrast", target + " 相对 " + ref + "　/　" + (D.paired ? "配对设计" : "独立分组"));
const rows = D.rows,
  index = new Map(rows.map((r) => [r[0], r]));
const idOf = (r) => (Object.hasOwn(D.ids, r[0]) ? D.ids[r[0]] : r[0]);
const panel = D.panel.map((g) => index.get(g)).filter(Boolean);
let chosen = panel[0],
  view = rows.length ? "cloud" : "review",
  shape = "volcano",
  alt = false;
const effect = (r) => r[alt ? 7 : 3],
  q = (r) => r[alt ? 8 : 4],
  low = (r) => r[alt ? 9 : 5],
  high = (r) => r[alt ? 10 : 6];
const usable = (r) => r && validFit(r, alt ? 7 : 3);
const tone = (r) => (q(r) >= 0.05 ? "dim" : effect(r) > 0 ? "up" : "down");
const paint = (r) => "var(--" + tone(r) + ")";
function icon(el, i) {
  const art = svg(el, "svg", { viewBox: "0 0 68 45", "aria-hidden": "true" });
  const cool = "var(--down)",
    warm = "var(--up)",
    mid = "var(--quiet)";
  if (i === 0) {
    for (let j = 0; j < 54; j++) {
      const a = j * 2.4,
        rad = 2.65 * Math.sqrt(j);
      const t = dot(
        art,
        34 + rad * 1.29 * Math.cos(a),
        22 + rad * Math.sin(a),
        1.8,
        j % 7 === 0 ? warm : cool,
      );
      t.setAttribute("opacity", 0.3 + (0.68 * (j % 5)) / 4);
    }
  } else if (i === 1) {
    const count = Math.min(P.units, 12);
    for (let j = 0; j < count; j++) {
      const x = 34 + (j - (count - 1) / 2) * Math.min(10, 53 / count);
      const u = D.units[j],
        last = u && u[1] === target;
      const height = 12 + 14 * (u ? u[2] : 0.6);
      line(art, x, 37, x, 37 - height, last ? warm : cool, Math.min(6, 34 / count));
    }
  } else if (i === 2) {
    const n = Math.min(P.donors, 8);
    for (let j = 0; j < n; j++) {
      const x = 34 + (j - (n - 1) / 2) * Math.min(13, 58 / n);
      if (D.paired) line(art, x, 11, x, 34, mid, 1.1);
      if (D.paired || j < n / 2) dot(art, x, 11, 3.3, cool);
      if (D.paired || j >= n / 2) dot(art, x, 34, 3.3, warm);
    }
  } else {
    line(art, 33, 3, 33, 42, mid, 1, "2 2");
    const scale = Math.max(0.1, ...panel.flatMap((r) => [Math.abs(r[5]), Math.abs(r[6])]));
    panel.forEach((r, j) => {
      const y = 5 + (35 * (j + 0.5)) / panel.length,
        c = r[4] >= 0.05 ? mid : r[3] > 0 ? warm : cool;
      line(art, 33 + (r[5] * 28) / scale, y, 33 + (r[6] * 28) / scale, y, c, 1.3);
      dot(art, 33 + (r[3] * 28) / scale, y, 1.9, c);
    });
  }
}
function flow() {
  const obs = { single: "细胞", bulk: "文库", spatial: "位点" }[D.modality];
  const stage = [
    [
      "样本来源",
      P.organoids
        ? N(P.organoids) + " 个类器官"
        : P.sections
          ? N(P.sections) + " 张切片"
          : N(P.genes) + " 个基因",
      "读入 " +
        N(P.observations) +
        " 个" +
        obs +
        "的整数计数，涉及 " +
        N(P.genes) +
        " 个基因。" +
        (D.accession ? "数据来源为 " + D.accession + "。" : ""),
    ],
    [
      "纳入比较",
      N(P.retained) + " 个" + obs,
      (D.airway ? "原研究有 16 份文库，排除含沙丁胺醇的两组。" : "") +
        (D.subset
          ? "选择 " + D.subset + "，其余 " + N(P.observations - P.retained) + " 个" + obs + "未纳入。"
          : "") +
        "本次每份汇总计数的总量为 " +
        N(P.libraries[0]) +
        " 至 " +
        N(P.libraries[1]) +
        "。",
    ],
    [
      D.paired ? "配对供者" : "独立供者",
      N(P.donors) + " 位供者",
      D.paired
        ? "同一位供者在两组各贡献一份汇总计数，共 " + N(P.units) + " 份。每位供者只计一次。"
        : "两组分别有 " + P.n.join(" 和 ") + " 位独立供者。",
    ],
    [
      "差异检验",
      rows.length ? N(D.tested) + " 个基因" : "未检验",
      rows.length
        ? "过滤总计数低于 10 的 " +
          N(D.filtered) +
          " 个基因。其余基因经双侧 Wald 检验和 BH 校正，主模型有效结果 " +
          N(D.tested) +
          " 项，缺失 " +
          N(D.unavailable) +
          " 项。"
        : "研究设计审核通过后才能运行。",
    ],
  ];
  stage.forEach(([name, value, tip], i) => {
    const btn = elem("button", $("flow"));
    icon(btn, i);
    const wrap = elem("span", btn, "0" + (i + 1) + "　" + name);
    elem("strong", wrap, value);
    btn.setAttribute("aria-expanded", "false");
    btn.onclick = () => {
      const close = btn.getAttribute("aria-expanded") === "true";
      all("#flow button").forEach((x) => x.setAttribute("aria-expanded", String(x === btn && !close)));
      $("explain").hidden = close;
      $set("explain", tip + "（流程图标为示意）");
    };
  });
}
flow();
const locationChooser = document.querySelector(".spatial select");
if (locationChooser)
  locationChooser.onchange = () =>
    all(".spatial svg").forEach((v, i) =>
      v.toggleAttribute("hidden", i !== locationChooser.selectedIndex),
    );
$("files").hidden = !document.querySelector("#files a");
$("methods").hidden = !rows.length;
$("modelBox").hidden = !D.secondary;
$("model").add(new Option("校正 " + D.batch, "0"));
$("model").add(new Option(D.paired ? "仅校正供者" : "仅比较组别", "1"));
if (D.warnings.length) {
  const w = elem("details", $("warnings"));
  elem("summary", w, "分析提醒 · 查看 " + D.warnings.length + " 项记录");
  D.warnings.forEach((message) => elem("p", w, message));
}
if (D.secondary) {
  $("robust").hidden = false;
  $set(
    "limits",
    D.airway
      ? "仅 1 对供者的 ERCC 标记不同，主模型的处理效应由其余 3 对识别。只校正供者时，4 对都参与估计。实际测序批次未知。"
      : "两次拟合使用同一批样本，第二次省略技术分层项。显著基因更多不能说明模型更好。",
  );
  const box = $("sensitivity"),
    max = Math.max(D.hits, D.secondary.hits, 1);
  elem("small", box, "达到校正 P < 0.05 的基因数　·　点击切换");
  [D.hits, D.secondary.hits].forEach((n, i) => {
    const b = elem("button", box);
    elem("span", b, $("model").options[i].text);
    const bar = elem("i", b);
    elem("i", bar).style.width = (n / max) * 100 + "%";
    elem("b", b, N(n));
    b.onclick = () => {
      $("model").selectedIndex = i;
      $("model").onchange();
    };
  });
}
all("[data-gene]").forEach(
  (b) =>
    (b.onclick = () => {
      alt = false;
      $("model").value = "0";
      $("omit").value = "";
      chosen = index.get(b.dataset.gene);
      chooseView("panel");
      document.querySelector("nav").scrollIntoView({ block: "start" });
    }),
);
refresh();

function showGene(row) {
  if (!row) return;
  chosen = row;
  $("matches").hidden = true;
  $("lookup").value = "";
  $("omit").value = "";
  refresh();
  cue($("gene"));
}
function trace(r) {
  const counts = Object.hasOwn(D.profiles, r[0]) ? D.profiles[r[0]] : r[12];
  $("individual").hidden = !counts;
  if (!counts) return;
  const el = $("donors"),
    w = el.clientWidth,
    h = el.clientHeight;
  if (!w) return;
  el.replaceChildren();
  el.setAttribute("viewBox", "0 0 " + w + " " + h);
  const pairs = new Map(),
    z = counts.map((v) => Math.log2(v + 1));
  D.units.forEach(([id, g], j) => {
    if (!pairs.has(id)) pairs.set(id, []);
    pairs.get(id)[g === target ? 1 : 0] = z[j];
  });
  const ids = [...pairs.keys()],
    sel = $("omit");
  if (!sel.options.length) {
    sel.add(new Option("保留全部供者", ""));
    for (const name of ids) sel.add(new Option(name, name));
  }
  const omit = sel.value;
  $("omitBox").hidden = !D.advanced;
  const bounds = [Math.min(...z), Math.max(...z)],
    gap = Math.max(0.15, (bounds[1] - bounds[0]) * 0.16);
  const L = bounds[0] - gap,
    H = bounds[1] + gap,
    X = (i) => w * (i ? 0.807 : 0.325),
    Y = (v) => h - 29 - ((v - L) / (H - L)) * (h - 39);
  for (let j = 0; j < 4; j++) {
    const value = L + ((H - L) * j) / 3;
    line(el, 35, Y(value), w - 6, Y(value));
    label(el, 29, Y(value) + 4, value.toFixed(1), "end");
  }
  D.groups.forEach((g, j) => {
    label(el, X(j), h - 7, g.length > 13 ? g.slice(0, 11) + "…" : g);
  });
  const base = [[], []],
    active = [[], []],
    marks = new Map();
  const table = document.querySelector("#donorValues table");
  table.replaceChildren();
  const head = elem("tr", table);
  for (const name of ["供者", ...D.groups]) elem("th", head, name);
  const highlight = (id) => {
    for (const [key, mark] of marks) mark.style.opacity = !id || key === id ? "1" : ".16";
  };
  for (const [j, [id, values]] of [...pairs].entries()) {
    const hidden = omit === id;
    const mark = svg(el, "g", {});
    marks.set(id, mark);
    const tr = elem("tr", table);
    tr.onpointerenter = () => highlight(id);
    tr.onpointerleave = () => highlight(null);
    if (hidden) tr.className = "excluded";
    const name = elem("th", tr);
    if (D.advanced) {
      const b = elem("button", name, id);
      b.title = hidden ? "恢复这位供者" : "仅在描述统计中暂时移除这位供者";
      b.onclick = () => {
        sel.value = hidden ? "" : id;
        trace(r);
        document.querySelectorAll("#donorValues button")[j].focus({ preventScroll: true });
      };
      pressed(b, hidden);
    } else name.textContent = id;
    for (let k = 0; k < 2; k++) elem("td", tr, finite(values[k]) ? num(2 ** values[k] - 1) : "—");
    if (D.paired) {
      const p = line(
        mark,
        X(0),
        Y(values[0]),
        X(1),
        Y(values[1]),
        values[1] > values[0] ? "var(--up)" : values[1] < values[0] ? "var(--down)" : "var(--quiet)",
        1.65,
      );
      svg(p, "title", {}, id + " · Δlog₂ " + signed(values[1] - values[0]));
      p.setAttribute("opacity", hidden ? 0.09 : Math.max(0.11, Math.min(0.72, 10 / ids.length)));
    }
    values.forEach((v, k) => {
      base[k].push(v);
      if (!hidden) active[k].push(v);
      const x = X(k) + (D.paired ? 0 : (((j * 0.6180339) % 1) - 0.5) * w * 0.24);
      const point = dot(mark, x, Y(v), ids.length < 30 ? 4 : 2.5, k ? "var(--up)" : "var(--down)");
      point.setAttribute("stroke", "var(--page)");
      point.setAttribute("opacity", hidden ? 0.11 : 0.9);
      svg(point, "title", {}, id + " · " + D.groups[k] + " · " + v.toFixed(3));
    });
  }
  const mean = (v) => v.reduce((s, x) => s + x, 0) / v.length;
  const delta = (arr) => mean(arr[1]) - mean(arr[0]);
  const original = delta(base),
    now = delta(active);
  $set("profileTitle", D.paired ? "供者配对" : "供者分布");
  el.setAttribute(
    "aria-label",
    D.paired ? "每条线连接同一位供者两种条件的对数标准化表达。" : "每个点是一位供者的对数标准化表达。",
  );
  const up = [...pairs].filter(([id, v]) => id !== omit && v[1] > v[0]).length;
  const brief = D.paired
    ? up + " / " + active[0].length + " 位供者表达升高。"
    : "两组分别有 " + active[0].length + " 和 " + active[1].length + " 位供者。";
  $set(
    "influence",
    omit
      ? "对数均值差 " +
          signed(original) +
          " → " +
          signed(now) +
          (original * now < 0 ? "，方向反转。" : "。") +
          "仅改变描述统计，模型没有重拟合。"
      : brief + (D.advanced ? "试着移除一位，观察均值差。" : ""),
  );
}
function detail() {
  const r = chosen;
  if (!r) return;
  $set(
    "detailLabel",
    (!panel.includes(r) ? "自由探索" : view === "paper" ? "原文复核" : "所选基因") +
      "  /  " +
      (alt ? "敏感性模型" : "主模型"),
  );
  const df = alt ? P.units - (D.paired ? P.donors + 1 : 2) : P.residual_df;
  $set("scope", df <= 3 ? "当前模型残差自由度为 " + df + "，离散度估计可能不稳定。" : "");
  $set("gene", r[1]);
  $("gene").style.fontSize = r[1].length > 10 ? "1.13rem" : "";
  $set("identifier", idOf(r) === r[1] ? "" : idOf(r));
  $set("sign", q(r) >= 0.05 ? "未达阈值" : effect(r) > 0 ? "↑ 升高" : "↓ 降低");
  $("sign").style.color = paint(r);
  $("ratio").style.color = paint(r);
  $set("ratio", fold(effect(r)) + "×");
  elem("small", $("ratio"), target + " / " + ref);
  $set("interval", "95% 区间　" + fold(low(r)) + " – " + fold(high(r)) + " 倍");
  $set("padj", "校正 P　" + qval(q(r)));
  const other = r[alt ? 3 : 7];
  $set(
    "parallel",
    [
      finite(r[11]) ? "原文 " + fold(r[11]) + "×" : "",
      finite(other) ? (alt ? "主模型 " : "敏感性模型 ") + fold(other) + "×" : "",
    ]
      .filter(Boolean)
      .join("　"),
  );
  trace(r);
}
function compareGenes() {
  const dest = $("forest");
  dest.replaceChildren();
  const show = panel.filter(usable);
  if (!show.length) {
    dest.textContent = "该模型没有可展示的指定基因。";
    return;
  }
  const m = Math.max(0.01, ...show.flatMap((r) => [Math.abs(low(r)), Math.abs(high(r))])) * 1.08;
  const top = elem("div", dest, undefined, "forestrow");
  elem("b", top, "基因");
  const axis = elem("span", top, undefined, "forestaxis");
  for (const text of ["−" + num(m), "0", "+" + num(m)]) elem("span", axis, text);
  elem("span", top, "log₂ FC");
  elem("span", top, "校正 P");
  for (const r of show) {
    const btn = elem("button", dest, undefined, "forestrow");
    pressed(btn, r === chosen);
    elem("b", btn, r[1]);
    btn.onclick = () => showGene(r);
    const span = elem("span", btn, undefined, "range");
    span.style.color = paint(r);
    const bar = elem("i", span),
      point = elem("em", span);
    bar.style.left = 50 + (50 * low(r)) / m + "%";
    bar.style.width = (50 * (high(r) - low(r))) / m + "%";
    point.style.left = 50 + (50 * effect(r)) / m + "%";
    if (q(r) >= 0.05) point.className = "ns";
    elem("span", btn, signed(effect(r))).style.color = paint(r);
    elem("span", btn, qval(q(r)));
  }
  const heat = elem("div", dest);
  heat.id = "bands";
  elem("small", heat, "供者表达热图　·　每行按该基因自身范围着色");
  const w = dest.clientWidth,
    start = w * 0.23,
    n = D.units.length,
    dx = (w - start - 4) / n;
  const el = svg(heat, "svg", { viewBox: "0 0 " + w + " " + (show.length * 17 + 40) });
  const order = D.units
    .map((_, i) => i)
    .sort((i, j) => D.groups.indexOf(D.units[i][1]) - D.groups.indexOf(D.units[j][1]));
  show.forEach((r, i) => {
    const z = D.profiles[r[0]].map((v) => Math.log2(v + 1)),
      min = Math.min(...z),
      max = Math.max(...z);
    label(el, 1, 17 * i + 20, r[1].slice(0, 12), "start");
    order.forEach((k, j) => {
      const t = max === min ? 0.5 : (z[k] - min) / (max - min);
      const rect = svg(el, "rect", {
        x: start + j * dx,
        y: 8 + i * 17,
        width: Math.max(0.15, dx - 1),
        height: 15,
        fill: t > 0.5 ? "var(--up)" : "var(--down)",
        opacity: 0.12 + 0.84 * Math.abs(2 * t - 1),
      });
      svg(
        rect,
        "title",
        {},
        r[1] + " · " + D.units[k][0] + " · " + D.units[k][1] + " · " + z[k].toFixed(3),
      );
      rect.style.cursor = "pointer";
      rect.onclick = () => showGene(r);
    });
  });
  let offset = 0;
  for (const g of D.groups) {
    const w1 = D.units.filter((u) => u[1] === g).length * dx;
    if (w1 > 45) label(el, start + offset + w1 / 2, show.length * 17 + 25, g.slice(0, 12));
    line(el, start + offset, 5, start + offset + w1 - 1, 5, g === ref ? "var(--down)" : "var(--up)", 2);
    offset += w1;
  }
}
