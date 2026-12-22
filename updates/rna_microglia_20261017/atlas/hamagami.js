"use strict";
const $ = (id) => document.getElementById(id);
const esc = (x) =>
  String(x)
    .replaceAll("&", "&amp;")
    .replaceAll("<", "&lt;")
    .replaceAll(">", "&gt;")
    .replaceAll('"', "&quot;");
const num = (x) => Math.round(x).toLocaleString("en-US"),
  fixed = (x, l = 4) => Number(x).toFixed(l),
  sig = (x) =>
    x == null
      ? "—"
      : x === 0
        ? "0"
        : x < 0.00005
          ? x.toExponential(2)
          : fixed(x);
const profiles = [
  "WT 3 mo",
  "WT 21 mo",
  "5xFAD",
  "5xFAD · tdNeg",
  "5xFAD · tdPos",
];
const ink = "#153348",
  sub = "#4a6478",
  teal = "#00756b",
  line = "#ccd8df";
const assays = ["ATAC", "H3K27ac", "H3K4me1"],
  names = [
    "WT 3 mo",
    "WT 21 mo",
    "5xFAD 3 mo",
    "WT 6 mo",
    "tdNeg",
    "tdPos",
    "WT 6 mo",
    "tdNeg",
    "tdPos",
  ];
const colors = [
  "#346ca5",
  "#008c7d",
  "#dd6431",
  "#76409d",
  "#c781b0",
  "#a32170",
  "#307d67",
  "#81b784",
  "#137045",
];
const makeStyle = () => ({
  tracks: [0, 1].map(() => colors.map((c) => ({ color: c, h: 34, max: null }))),
  labels: [
    { name: "Enhancer", color: teal, h: 10 },
    { name: "TE body", color: "#b13d77", h: 9 },
    { name: "Promoter", color: ink, h: 10 },
  ],
});
let style = makeStyle(),
  data,
  T,
  E,
  groups,
  filtered = [],
  current,
  cut = 0.025,
  sort = "pair",
  desc = false,
  busy = false;
const short = (x) =>
  x >= 1e5 || x < 0.001 ? x.toExponential(1) : String(+x.toPrecision(5));
function scales(r) {
  const u = data.tracks[r.ID],
    v = data.tracks[r.pair];
  const auto = assays.map((_, a) =>
    Math.max(
      1,
      Math.ceil(
        Math.max(
          ...u.y.slice(a * 3, a * 3 + 3).flat(),
          ...v.y.slice(a * 3, a * 3 + 3).flat(),
        ) * 1.04,
      ),
    ),
  );
  return style.tracks.map((t) =>
    t.map((track, i) => track.max ?? auto[Math.floor(i / 3)]),
  );
}
function editor() {
  const both = $("scope").value === "both",
    slot = both ? 0 : +$("scope").value,
    live = current ? scales(current) : null;
  $("options").innerHTML = assays
    .map(
      (a, j) =>
        '<div><div class="track head"><b>' +
        a +
        "</b><span>Color</span><span>Height</span><span>Y max</span></div>" +
        [0, 1, 2]
          .map((k) => {
            const i = j * 3 + k,
              x = style.tracks[slot][i],
              other = style.tracks[1][i],
              label = a + " " + names[i];
            const mixed = (key) => both && x[key] !== other[key];
            return (
              '<div class="track"><span>' +
              names[i] +
              "</span>" +
              field(i, "color", label, x.color, mixed("color")) +
              field(i, "h", label, x.h, mixed("h")) +
              field(
                i,
                "max",
                label,
                x.max,
                mixed("max"),
                live ? short(live[slot][i]) : "Auto",
              ) +
              "</div>"
            );
          })
          .join("") +
        "</div>",
    )
    .join("");
  $("anno").innerHTML = style.labels
    .map(
      (x, i) =>
        '<div class="track"><span>' +
        x.name +
        "</span>" +
        field(i, "color", x.name, x.color, false, "", true) +
        field(i, "h", x.name, x.h, false, "", true) +
        "</div>",
    )
    .join("");
}
function field(i, k, label, x, mixed = false, ph = "", annotation = false) {
  let attrs =
    k === "color"
      ? 'type="color"'
      : k === "h"
        ? 'type="number" step="1" min="' +
          (annotation ? 3 : 12) +
          '" max="' +
          (annotation ? 20 : 150) +
          '"'
        : 'type="number" step="any" min="0.00000001"';
  let name = label + " " + { h: "height", color: "color", max: "Y maximum" }[k];
  return (
    '<input id="' +
    (annotation ? "a" : "t") +
    i +
    k +
    '" ' +
    attrs +
    ' data-key="' +
    k +
    '" data-i="' +
    i +
    '" aria-label="' +
    name +
    '" value="' +
    (mixed && k !== "color" ? "" : (x ?? "")) +
    '" placeholder="' +
    (mixed ? "Mixed" : ph) +
    '" title="' +
    name +
    (mixed ? " · different values across windows" : "") +
    '"' +
    (mixed && k === "color" ? ' style="outline:2px dashed #7e9aaa"' : "") +
    ">"
  );
}
function settings(event) {
  const target = event.target,
    k = target.dataset.key,
    i = +target.dataset.i;
  if (!k) return;
  const x =
    k === "color"
      ? target.value
      : target.value === ""
        ? null
        : target.valueAsNumber;
  if (!target.validity.valid || (k === "h" && x == null)) return;
  if (target.id[0] === "a") style.labels[i][k] = x;
  else
    for (const j of [0, 1])
      if ($("scope").value === "both" || +$("scope").value === j)
        style.tracks[j][i][k] = x;
  target.style.outline = "";
  if (k === "max" && x == null && current)
    target.placeholder = short(scales(current)[0][i]);
  drawPlot();
}
// All vector primitives share the same coordinates in the browser, SVG and PDF.
function plot(r, doc = null) {
  const [u, v] = [data.tracks[r.ID], data.tracks[r.pair]],
    windows = [u, v],
    e = E[r.ID],
    left = [223, 756],
    w = 474,
    yMax = scales(r);
  const rows = [],
    heads = [];
  let y = 175;
  for (let a = 0; a < 3; a++) {
    heads.push(y + 15);
    y += 21;
    for (let i = 3 * a; i < 3 * a + 3; i++) {
      y += Math.max(style.tracks[0][i].h, style.tracks[1][i].h) + 7;
      rows.push(y);
    }
    y += 7;
  }
  const stop = rows[8],
    base = stop + 67,
    H = base + 297;
  if (doc === true) return H;
  const axis = style.labels,
    rep = axis[1].color;
  let svg =
    '<svg xmlns="http://www.w3.org/2000/svg" width="1280" height="' +
    H +
    '" viewBox="0 0 1280 ' +
    H +
    '" font-family="Arial, Helvetica, sans-serif" role="img" aria-label="' +
    esc(r.pair + " " + r.repeat + " to " + r.gene) +
    '">';
  function text(x, y, s, size = 15, col = ink, weight = 400, anchor = "start") {
    if (doc) {
      doc.setFont("helvetica", weight >= 600 ? "bold" : "normal");
      doc.setFontSize(size);
      doc.setTextColor(col);
      doc.text(String(s).replaceAll("→", "to").replaceAll("≥", ">="), x, y, {
        align:
          anchor === "end" ? "right" : anchor === "middle" ? "center" : "left",
      });
      return;
    }
    svg +=
      '<text x="' +
      x +
      '" y="' +
      y +
      '" font-size="' +
      size +
      '" fill="' +
      col +
      '" font-weight="' +
      weight +
      '" text-anchor="' +
      anchor +
      '">' +
      esc(s) +
      "</text>";
  }
  function rect(x, y, width, height, fill) {
    if (doc) {
      doc.setFillColor(fill);
      doc.rect(x, y, width, height, "F");
      return;
    }
    svg +=
      '<rect x="' +
      x +
      '" y="' +
      y +
      '" width="' +
      width +
      '" height="' +
      height +
      '" fill="' +
      fill +
      '"/>';
  }
  function bar(x, y, X, Y, col = line, dash = "") {
    if (doc) {
      doc.setDrawColor(col);
      doc.setLineWidth(1);
      doc.setLineDashPattern(dash ? dash.split(" ").map(Number) : [], 0);
      doc.line(x, y, X, Y);
      return;
    }
    svg +=
      '<line x1="' +
      x +
      '" y1="' +
      y +
      '" x2="' +
      X +
      '" y2="' +
      Y +
      '" stroke="' +
      col +
      '" stroke-width="1"' +
      (dash ? ' stroke-dasharray="' + dash + '"' : "") +
      "/>";
  }
  rect(0, 0, 1280, H, "#ffffff");
  text(
    35,
    31,
    "MOUSE MICROGLIA   /   HAMAGAMI ENHANCERS   /   mm10",
    14,
    teal,
    700,
  );
  text(1230, 31, "PAIR " + r.page + " / 152", 14, sub, 700, "end");
  text(35, 70, r.pair + "   " + r.repeat + "  →  " + r.gene, 29, ink, 700);
  text(
    1230,
    68,
    e.peak +
      "   ·   " +
      fixed(r.distance_bp / 1000, 1) +
      " kb to TSS   ·   " +
      r.evidence +
      (e.DAM_S3 ? "   ·   DAM-enriched (S3)" : ""),
    16,
    sub,
    600,
    "end",
  );
  bar(35, 86, 1230, 86);
  text(35, 113, "REGIONS", 13, teal, 700);
  text(
    left[0],
    113,
    "Full enhancer   /   " + e.chrom + "  " + num(e.start) + "–" + num(e.end),
    16,
    ink,
    700,
  );
  text(
    left[1],
    113,
    r.gene +
      "   /   " +
      e.chrom +
      "  " +
      num(r.promoter_start) +
      "–" +
      num(r.promoter_end) +
      "  (" +
      r.strand +
      ")",
    16,
    ink,
    700,
  );
  text(35, 140, "Hamagami interval", 14, axis[0].color, 600);
  text(35, 163, "Selected repeat", 14, rep, 600);
  const pos = (j, a) =>
    left[j] + w * Math.min(1, Math.max(0, (a - windows[j].start) / 10000));
  for (let j = 0; j < 2; j++) {
    const l = pos(j, j ? r.promoter_start : e.start),
      h = pos(j, j ? r.promoter_end : e.end),
      x = left[j],
      attr = axis[j === 0 ? 0 : 2];
    rect(l, 174, h - l, stop - 174, j ? "#f0f3f6" : "#eef7f5");
    bar(x, 135, x + w, 135);
    rect(l, 135 - attr.h / 2, h - l, attr.h, attr.color);
    if (!j) {
      const a = pos(0, e.te_start),
        b = pos(0, e.te_end);
      rect(a, 158 - axis[1].h / 2, b - a, axis[1].h, rep);
      bar(a, 158, a, stop, rep, "2 5");
      bar(b, 158, b, stop, rep, "2 5");
      text(x, 163, num(e.overlap_bp) + " bp overlap", 13, rep, 600);
    } else {
      text(x, 163, "TSS  " + num(r.TSS), 13, sub, 600);
      bar(x + w / 2, 125, x + w / 2, stop, attr.color, "3 4");
    }
    for (const z of [0, 0.5, 1])
      text(
        x + w * z,
        stop + 22,
        num(windows[j].start + 10000 * z),
        13,
        sub,
        400,
        z === 0 ? "start" : z === 1 ? "end" : "middle",
      );
  }
  for (let a = 0; a < 3; a++) {
    text(35, heads[a], assays[a], 17, ink, 700);
    for (let i = a * 3; i < a * 3 + 3; i++) {
      const y = rows[i],
        t = style.tracks[0][i],
        p = style.tracks[1][i];
      text(35, y - 5, names[i], 14, t.color === p.color ? t.color : ink, 700);
      if (yMax[0][i] === yMax[1][i])
        text(209, y - 5, "0–" + short(yMax[0][i]), 12, sub, 400, "end");
      else {
        text(209, y - 5, "0–" + short(yMax[0][i]), 11, sub, 400, "end");
        text(left[1] - 5, y - 5, "0–" + short(yMax[1][i]), 11, sub, 400, "end");
      }
      for (let j = 0; j < 2; j++) {
        const vals = windows[j].y[i],
          x = left[j],
          st = style.tracks[j][i],
          max = yMax[j][i],
          step = w / vals.length;
        const points = [[x, y]],
          clipped = [];
        vals.forEach((f, k) => {
          const Y = +(y - st.h * Math.min(f / max, 1)).toFixed(2);
          points.push(
            [+(x + step * k).toFixed(2), Y],
            [+(x + step * (k + 1)).toFixed(2), Y],
          );
          if (f > max) clipped.push(x + step * k);
        });
        points.push([x + w, y]);
        if (doc) {
          doc.setFillColor(st.color);
          doc.lines(
            points
              .slice(1)
              .map(([X, Y], k) => [X - points[k][0], Y - points[k][1]]),
            x,
            y,
            [1, 1],
            "F",
            true,
          );
        } else
          svg +=
            '<path data-track="' +
            j +
            "-" +
            i +
            '" data-height="' +
            st.h +
            '" data-max="' +
            max +
            '" d="M' +
            points.map((pt) => pt.join(" ")).join("L") +
            'Z" fill="' +
            st.color +
            '"><title>' +
            esc(
              (j ? "Promoter" : "Enhancer") +
                " · " +
                assays[a] +
                " · " +
                names[i] +
                " · 0–" +
                max,
            ) +
            "</title></path>";
        for (const xx of clipped) rect(xx, y - st.h - 2, step, 2, ink);
        bar(x, y, x + w, y);
      }
    }
  }
  text(35, stop + 22, "Genomic position (bp)", 13, sub, 600);
  text(
    35,
    stop + 48,
    "100 bp bins   /   ATAC relative to genome mean, four mice per group   /   CUT&Tag in RPGC, one run per track   /   Black ticks mark clipped peaks",
    14,
    sub,
  );
  bar(35, base, 1230, base);
  const headers = [
      "Profile",
      "H3K27ac source",
      "ABC score",
      "Rank",
      "TSS share",
      "Contact",
      "Resolution and signal flags",
    ],
    xs = [43, 218, 402, 550, 639, 770, 910];
  headers.forEach((s, j) => text(xs[j], base + 24, s, 14, teal, 700));
  groups.forEach((k, i) => {
    const y = base + 51 + 26 * i,
      b = r["ABC_" + k],
      rank = r["rank_" + k],
      flags = [];
    if (i % 2 === 0) rect(35, y - 19, 1195, 26, "#f1f5f7");
    if (r.same_bin) flags.push("same bin");
    if (r["active_same_bin_" + k]) flags.push("shared bin");
    if (r["raw_contacts_" + k] === 0) flags.push("fit only");
    if (r["flags_" + k].includes("zero H3")) flags.push("zero K27ac");
    if (r["flags_" + k].includes("zero ATAC")) flags.push("zero ATAC");
    let good = b != null && b >= cut;
    if (good) rect(xs[2] - 10, y - 13, 4, 15, teal);
    [
      names[Math.min(i, 2)] + (i > 2 ? " *" : ""),
      i < 3 ? "WT 6 mo" : names[i + 1],
      sig(b),
      rank ? rank + " / " + r.eligible : "—",
      sig(r["promoter_share_" + k]),
      i === 1 ? "18 mo" : i === 0 ? "8 wk" : "8 wk proxy",
      flags.join(" · ") || "—",
    ].forEach((s, j) =>
      text(
        xs[j],
        y,
        s,
        j === 6 ? 12 : 15,
        j === 2 ? (good ? teal : sub) : ink,
        j === 2 && good ? 700 : 400,
      ),
    );
  });
  bar(35, base + 176, 1230, base + 176);
  text(
    35,
    base + 200,
    "Teal bar = ABC ≥ " +
      cut +
      "     /     Activity uses ATAC RPM and H3K27ac. H3K4me1 provides context. * Sensitivity profiles change only H3K27ac.",
    14,
    ink,
    600,
  );
  text(
    35,
    base + 224,
    "TSS share is the contribution of the candidate containing the promoter start. Rank compares eligible elements within 5 Mb of that TSS.",
    14,
    sub,
  );
  text(
    35,
    base + 247,
    "Mouse snm3C uses 25 kb bins plus a distance prior. Shared bins contain other active elements. Same-bin contacts cannot resolve the link.",
    14,
    sub,
  );
  text(
    35,
    base + 270,
    "The 8-week WT map is a proxy for 5xFAD. A high score alone cannot establish that the repeat drives regulation.",
    14,
    sub,
  );
  return svg + "</svg>";
}
const headers = {
  pair: "Pair",
  repeat: "Repeat",
  gene: "Promoter",
  evidence: "Evidence",
  distance_bp: "Distance (bp)",
  ABC_WT3: "WT3",
  ABC_WT21: "WT21",
  ABC_FAD: "5xFAD",
  ABC_FAD_neg: "tdNeg *",
  ABC_FAD_pos: "tdPos *",
  same_bin: "Same bin",
};
function pass(r) {
  const mode = $("test").value,
    match = (k) => r["ABC_" + k] != null && r["ABC_" + k] >= cut;
  return mode === "any"
    ? groups.slice(0, 3).some(match)
    : mode === "all"
      ? groups.slice(0, 3).every(match)
      : mode === "five"
        ? groups.every(match)
        : match(mode);
}
function options(sel, items, fn) {
  sel.replaceChildren(...items.map(([v, label]) => new Option(label, v)));
  sel.disabled = !items.length;
  if (fn) sel.onchange = fn;
}
function drawPlot() {
  $("figure").innerHTML = current
    ? plot(current)
    : '<div class="empty">No pairs match these filters. Try a lower cutoff or clear the filters.</div>';
}
function selectPair(r, scroll = false) {
  current = r;
  const j = filtered.indexOf(r);
  $("counter").textContent = j + 1 + " / " + filtered.length;
  for (let id of ["next", "prev", "svg", "pdf", "save", "setsvg", "setpdf"])
    $(id).disabled =
      id === "prev" || id === "next" ? filtered.length < 2 : !r || busy;
  if (r) $("enh").value = r.ID;
  options(
    $("prom"),
    filtered
      .filter((z) => z.ID === r?.ID)
      .map((z) => [z.pair, z.pair + " · " + z.gene]),
    () => selectPair(filtered.find((t) => t.pair === $("prom").value)),
  );
  if (r) $("prom").value = r.pair;
  $("current").textContent = r
    ? [r.pair, r.repeat + " → " + r.gene].join("   ·   ")
    : "No pairs";
  $("detail").textContent = r
    ? "TE body  " +
      r.chrom +
      "  " +
      num(r.te_start) +
      "–" +
      num(r.te_end) +
      "   ·   " +
      fixed(E[r.ID].pct_enhancer, 1) +
      "% of enhancer overlaps this TE   ·   " +
      (r.other_TSSs_same_pixel
        ? r.other_TSSs_same_pixel +
          " other nominated TSS(s) share this contact bin"
        : "No other nominated TSS shares this contact bin")
    : "";
  document
    .querySelectorAll("#listing tr[data-pair]")
    .forEach((tr) =>
      tr.classList.toggle("selected", tr.dataset.pair === r?.pair),
    );
  if (r && location.hash !== "#" + r.pair)
    history.replaceState(null, "", "#" + r.pair);
  drawPlot();
  editor();
  if (scroll) $("top").scrollIntoView();
}
function update(preferred = current) {
  const q = $("query").value.toLowerCase().trim(),
    f = $("filter").value;
  if ($("cut").value !== "" && $("cut").validity.valid) cut = +$("cut").value;
  const matches = T.filter(
    (r) =>
      !q ||
      [r.pair, r.repeat, r.gene, r.peak, r.chrom, r.evidence]
        .join(" ")
        .toLowerCase()
        .includes(q),
  );
  filtered = matches.filter(
    (r) =>
      f === "any" ||
      (f === "pass" && pass(r)) ||
      (f === "below" && !pass(r)) ||
      (f === "dist" && pass(r) && !r.same_bin) ||
      (f === "dam" && r.DAM_S3),
  );
  filtered.sort((a, b) => {
    const x = a[sort],
      y = b[sort];
    return (
      (typeof x === "string" ? x.localeCompare(y) : x - y) * (desc ? -1 : 1)
    );
  });
  const shown = filtered.filter(pass);
  $("count").textContent =
    shown.length +
    " of " +
    filtered.length +
    " pass · " +
    new Set(shown.map((r) => r.ID)).size +
    " enhancers ↓";
  $("totals").innerHTML = groups
    .map(
      (k, i) =>
        "<span>" +
        profiles[i] +
        " <b>" +
        filtered.filter((r) => r["ABC_" + k] != null && r["ABC_" + k] >= cut)
          .length +
        "</b></span>",
    )
    .join("");
  $("selected").textContent =
    filtered.length + " displayed · ABC cutoff " + cut;
  $("listing").querySelector("thead").innerHTML =
    "<tr>" +
    Object.entries(headers)
      .map(
        ([k, label]) =>
          '<th><button data-sort="' +
          k +
          '">' +
          label +
          (sort === k ? (desc ? " ↓" : " ↑") : "") +
          "</button></th>",
      )
      .join("") +
    "</tr>";
  $("listing").querySelector("tbody").innerHTML = filtered
    .map(
      (r) =>
        '<tr tabindex="0" data-pair="' +
        r.pair +
        '">' +
        Object.keys(headers)
          .map((k) => {
            const abc = k.startsWith("ABC_"),
              x = r[k];
            return (
              "<td" +
              (abc && x != null && x >= cut ? ' class="hit"' : "") +
              (abc ? ' title="' + x + '"' : "") +
              ">" +
              esc(
                abc
                  ? sig(x)
                  : k === "distance_bp"
                    ? num(x)
                    : k === "same_bin"
                      ? x
                        ? "Yes"
                        : "No"
                      : x,
              ) +
              "</td>"
            );
          })
          .join("") +
        "</tr>",
    )
    .join("");
  const ids = [...new Set(filtered.map((r) => r.ID))];
  options(
    $("enh"),
    ids.map((id) => [id, id + " · " + E[id].repeat]),
    () => selectPair(filtered.find((r) => r.ID === $("enh").value)),
  );
  selectPair(filtered.includes(preferred) ? preferred : filtered[0]);
}
function reset(pair) {
  $("query").value = "";
  $("test").value = "any";
  $("filter").value = "any";
  $("cut").value = 0.025;
  sort = "pair";
  desc = false;
  update(pair || T[0]);
}
function human(id) {
  const a = data.human.filter((r) => r.pair === id);
  document
    .querySelectorAll("#humanlinks button")
    .forEach((b) =>
      b.setAttribute("aria-pressed", String(b.dataset.pair === id)),
    );
  $("humanvalues").innerHTML =
    "<h3>" +
    esc(id + " · " + a[0].gene) +
    ' · Regional ABC estimates</h3><div class="scroll"><table><thead><tr><th>Activity</th><th>Human pool</th><th>Human contact ABC</th><th>Matched mouse ABC</th><th>Raw human count</th><th>Candidates</th></tr></thead><tbody>' +
    a
      .map(
        (r) =>
          "<tr>" +
          [
            profiles[groups.indexOf(r.mouse_profile)],
            r.human_pool === "ad" ? "AD" : r.human_pool,
            fixed(r.human_bin_conditional_ABC, 5),
            fixed(r.mouse_matched_conditional_ABC, 5),
            r.raw_contact,
            r.mapped_candidates + " / " + r.original_candidates,
          ]
            .map((t) => "<td>" + esc(t) + "</td>")
            .join("") +
          "</tr>",
      )
      .join("") +
    '</tbody></table></div><p><button id="goPair">View mouse coverage for ' +
    esc(id) +
    " ↑</button></p>";
  $("goPair").onclick = () => go(id);
}
function go(id) {
  const t = T.find((r) => r.pair === id);
  if (!t) return;
  if (!filtered.includes(t)) reset(t);
  selectPair(t, true);
}
function download(body, name, type) {
  const a = document.createElement("a");
  a.href = URL.createObjectURL(new Blob([body], { type }));
  a.download = name;
  document.body.appendChild(a);
  a.click();
  a.remove();
  setTimeout(() => URL.revokeObjectURL(a.href), 30000);
}
function table() {
  const fields = Object.keys(T[0]),
    cols = ["cutoff", "comparison", "passes_cutoff", ...fields];
  const result = filtered.map((r) =>
    [cut, $("test").value, pass(r), ...fields.map((k) => r[k] ?? "NA")].join(
      "\t",
    ),
  );
  download(
    [cols.join("\t"), ...result].join("\n") + "\n",
    "Hamagami_" + filtered.length + "_pairs_" + cut + ".tsv",
    "text/tab-separated-values",
  );
}
// Stored ZIP with UTF-8 filenames and CRC-32. No remote conversion service.
function zip(files) {
  const enc = new TextEncoder(),
    chunks = [],
    dirs = [],
    crcTable = new Uint32Array(256);
  for (let i = 0; i < 256; i++) {
    let c = i;
    for (let j = 0; j < 8; j++) c = (c >>> 1) ^ (c & 1 ? 0xedb88320 : 0);
    crcTable[i] = c;
  }
  function crc(bytes) {
    let v = 0xffffffff;
    for (let b of bytes) v = crcTable[(v ^ b) & 255] ^ (v >>> 8);
    return (v ^ 0xffffffff) >>> 0;
  }
  const u16 = (v) => [v & 255, (v >>> 8) & 255],
    u32 = (v) => [...u16(v), ...u16(v >>> 16)];
  let offset = 0,
    bytes = 0;
  for (const [name, str] of files) {
    const n = enc.encode(name),
      f = enc.encode(str);
    const fields = [
      ...u16(20),
      ...u16(2048),
      0,
      0,
      0,
      0,
      33,
      0,
      ...u32(crc(f)),
      ...u32(f.length),
      ...u32(f.length),
      ...u16(n.length),
      0,
      0,
    ];
    const local = new Uint8Array([80, 75, 3, 4, ...fields, ...n]);
    const dir = new Uint8Array([
      80,
      75,
      1,
      2,
      20,
      0,
      ...fields,
      0,
      0,
      0,
      0,
      0,
      0,
      0,
      0,
      0,
      0,
      ...u32(offset),
      ...n,
    ]);
    dirs.push(dir);
    chunks.push(local, f);
    offset += local.length + f.length;
    bytes += dir.length;
  }
  return new Blob(
    [
      ...chunks,
      ...dirs,
      new Uint8Array([
        80,
        75,
        5,
        6,
        0,
        0,
        0,
        0,
        ...u16(files.length),
        ...u16(files.length),
        ...u32(bytes),
        ...u32(offset),
        0,
        0,
      ]),
    ],
    { type: "application/zip" },
  );
}
const filename = (r) => r.pair + "_" + r.gene.replace(/[^\w.-]/g, "_");
async function output(kind, all = false) {
  const rows = all ? filtered.slice() : [current];
  if (!rows.length || busy || !current) return;
  const label = all
    ? "Hamagami_" + rows.length + "_pairs_" + cut
    : filename(current);
  const status = $("exportStatus");
  const H = plot(rows[0], true),
    orient = H > 1280 ? "portrait" : "landscape";
  const controls = [
    ...document.querySelectorAll("#app input,#app select,#app button"),
  ].filter((el) => !el.disabled);
  busy = true;
  controls.forEach((b) => (b.disabled = true));
  try {
    if (kind === "svg" && !all) {
      download(plot(rows[0]), label + ".svg", "image/svg+xml");
      return;
    }
    if (kind === "pdf" && !window.jspdf)
      throw Error(
        "The PDF library did not load. Reload the page and try again.",
      );
    const doc =
      kind === "pdf"
        ? new window.jspdf.jsPDF({
            unit: "pt",
            orientation: orient,
            format: [1280, H],
            compress: true,
            putOnlyUsedFonts: true,
            floatPrecision: 4,
          })
        : null;
    const files = [];
    for (const [i, r] of rows.entries()) {
      if (doc) {
        if (i) doc.addPage([1280, H], orient);
        plot(r, doc);
      } else files.push([filename(r) + ".svg", plot(r)]);
      if (all && i % 8 === 0) {
        status.textContent =
          "Preparing " + (i + 1) + " of " + rows.length + " plots…";
        await new Promise((ok) => setTimeout(ok, 1));
      }
    }
    if (doc) {
      doc.setProperties({
        title: "Hamagami enhancer and promoter coverage · " + label,
      });
      download(doc.output("blob"), label + ".pdf", "application/pdf");
    } else download(zip(files), label + ".zip", "application/zip");
    status.textContent = all ? rows.length + " plots prepared." : "";
  } catch (e) {
    status.textContent = e.message;
    alert("Export failed. " + e.message);
    console.error(e);
  } finally {
    busy = false;
    controls.forEach((b) => (b.disabled = false));
  }
}
function collapse(v) {
  $("editor").hidden = v;
  document.querySelector(".layout").classList.toggle("wide", v);
  $("styleToggle").textContent = v ? "Track settings" : "Hide settings";
  $("styleToggle").setAttribute("aria-expanded", String(!v));
}
async function start() {
  const res = await fetch("hamagami.json");
  if (!res.ok) throw Error("Data unavailable");
  data = await res.json();
  ({ T, E, conds: groups } = data);
  if (
    T.length !== 152 ||
    Object.keys(E).length !== 38 ||
    Object.keys(data.tracks).length !== 190
  )
    throw Error("Missing tracks");
  const initial = location.hash.slice(1);
  if ("scrollRestoration" in history) history.scrollRestoration = "manual";
  $("prev").onclick = () =>
    selectPair(
      filtered[
        (filtered.indexOf(current) + filtered.length - 1) % filtered.length
      ],
    );
  $("next").onclick = () =>
    selectPair(filtered[(filtered.indexOf(current) + 1) % filtered.length]);
  $("query").onkeydown = (e) => {
    if (e.key === "Enter" && current) selectPair(current);
  };
  for (const id of ["query", "test", "filter", "cut"])
    $(id).oninput = () => update();
  $("cut").onchange = () => {
    if (!$("cut").value || !$("cut").validity.valid) $("cut").value = cut;
    update();
  };
  $("reset").onclick = () => reset();
  $("defaults").onclick = () => {
    style = makeStyle();
    editor();
    drawPlot();
  };
  $("scope").onchange = editor;
  for (let el of [$("options"), $("anno")]) {
    el.oninput = settings;
    el.addEventListener("change", (evt) => {
      const f = evt.target;
      if (!f.validity.valid || (f.dataset.key === "h" && !f.value)) editor();
    });
  }
  $("fit").onclick = () => {
    const v = $("figure").classList.toggle("fit");
    $("fit").setAttribute("aria-pressed", String(v));
    $("fit").textContent = v ? "Actual size" : "Fit width";
  };
  $("styleToggle").onclick = () => collapse(!$("editor").hidden);
  collapse(window.innerWidth <= 1150);
  $("save").onclick = table;
  for (const [id, kind, all] of [
    ["svg", "svg", false],
    ["pdf", "pdf", false],
    ["setsvg", "svg", true],
    ["setpdf", "pdf", true],
  ])
    $(id).onclick = () => output(kind, all);
  $("listing").querySelector("thead").onclick = (e) => {
    const key = e.target.dataset.sort;
    if (key) {
      desc = sort === key ? !desc : false;
      sort = key;
      update();
    }
  };
  const pick = (e) => {
    let el = e.target.closest("tr[data-pair]");
    if (el && !busy) go(el.dataset.pair);
  };
  $("listing").querySelector("tbody").onclick = pick;
  $("listing").querySelector("tbody").onkeydown = (e) => {
    if (e.key === "Enter") pick(e);
  };
  const ids = [...new Set(data.human.map((r) => r.pair))];
  for (const id of ids) {
    const b = document.createElement("button");
    b.textContent = id + " · " + data.human.find((r) => r.pair === id).gene;
    b.dataset.pair = id;
    b.onclick = () => human(id);
    $("humanlinks").append(b);
  }
  human(ids.includes(initial) ? initial : ids[0]);
  $("app").hidden = false;
  $("loading").hidden = true;
  reset(
    T.find((r) => r.pair === initial) || T.find((r) => r.pair === "D04.01"),
  );
  if (["screen", "human", "files"].includes(initial)) {
    $(initial).scrollIntoView();
    history.replaceState(null, "", "#" + initial);
  }
  if (!["screen", "human", "files"].includes(initial)) window.scrollTo(0, 0);
  window.onhashchange = () => {
    const id = location.hash.slice(1);
    if (T.some((r) => r.pair === id)) go(id);
  };
}
start().catch((e) => {
  console.error(e);
  $("loading").hidden = false;
  $("loading").textContent =
    "Coverage could not load. Refresh the page or use the complete downloads below.";
});
