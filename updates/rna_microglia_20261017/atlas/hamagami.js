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
  gap:7, beforeCompact:null,
  tracks: [0, 1].map(() => colors.map((c) => ({ color: c, h: 34, max: null, show:true }))),
  labels: [
    { name: "Enhancer", color: teal, h: 10, show:true },
    { name: "TE body", color: "#b13d77", h: 9, show:true },
    { name: "Promoter", color: ink, h: 10, show:true },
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
function scopeIndices(){
  return $("scope").value==="both" ? [0,1] : [+$("scope").value];
}
function toggle(id,label,checked,partial=false){
  return '<label class="inline"><input type="checkbox" id="'+id+'" '+(checked?'checked ':'')+(partial?'data-mixed="true" ':'')+'>'+label+'</label>';
}
function editor(){
  const indices=scopeIndices(),slot=indices[0],live=current?scales(current):null;
  const heights=new Set(indices.flatMap(j=>style.tracks[j].map(v=>v.h)));
  $('heightRead').textContent=heights.size===1?[...heights][0]+' px':'Mixed';
  $('allHeight').value=style.tracks[slot][0].h;
  $('gap').value=style.gap;
  $('gapRead').textContent=style.gap+' px';
  $('compact').setAttribute('aria-pressed',String(!!style.beforeCompact));
  $('options').innerHTML=assays.map((assay,a)=>{
    const rows=[3*a,3*a+1,3*a+2];
    const visible=indices.flatMap(j=>rows.map(i=>style.tracks[j][i].show));
    return '<div><div class="track head">'+toggle('mark'+a,assay,visible.every(Boolean),new Set(visible).size>1)+
      '<span>Color</span><span>Height</span><span>Y max</span></div>'+
      rows.map(i=>{
        const st=style.tracks[slot][i],mixed=k=>indices.length===2&&st[k]!==style.tracks[1][i][k];
        const label=assay+' '+names[i];
        return '<div class="track'+(st.show||mixed('show')?'':' muted')+'">'+
          toggle('show'+i,names[i],st.show,mixed('show'))+
          field(i,'color',label,st.color,mixed('color'))+field(i,'h',label,st.h,mixed('h'))+
          field(i,'max',label,st.max,mixed('max'),live?short(live[slot][i]):'Auto')+'</div>';
      }).join('')+'</div>';
  }).join('');
  $('options').querySelectorAll('[data-mixed]').forEach(x=>x.indeterminate=true);
  $('anno').innerHTML=style.labels.map((st,i)=>'<div class="track">'+toggle('region'+i,st.name,st.show)+
    field(i,'color',st.name,st.color,false,'',true)+field(i,'h',st.name,st.h,false,'',true)+'</div>').join('');
  for(let i=0;i<9;i++)$('show'+i).setAttribute('aria-label',assays[Math.floor(i/3)]+' '+names[i]+' visibility');
}
function redrawSettings(key){
  editor();drawPlot();
  if(key)$(key)?.focus({preventScroll:true});
}
function visibility(e){
  const box=e.target;
  if(box.type!=='checkbox')return;
  const m=box.id.match(/^(show|mark|region)(\d+)$/);if(!m)return;
  const i=+m[2];
  if(m[1]==='region')style.labels[i].show=box.checked;
  else for(const j of scopeIndices()){
    for(const k of (m[1]==='show'?[i]:[3*i,3*i+1,3*i+2]))style.tracks[j][k].show=box.checked;
  }
  redrawSettings(box.id);
}
function sizeControl(){
  $('allHeight').oninput=()=>{
    style.beforeCompact=null;
    for(const j of scopeIndices())for(const t of style.tracks[j])t.h=+$('allHeight').value;
    redrawSettings();
  };
  $('gap').oninput=()=>{style.beforeCompact=null;style.gap=+$('gap').value;redrawSettings()};
  $('compact').onclick=()=>{
    const saved=style.beforeCompact;
    if(saved){
      style.gap=saved.gap;style.tracks.forEach((v,j)=>v.forEach((t,i)=>t.h=saved.h[j][i]));
      style.beforeCompact=null;
    }else{
      style.beforeCompact={gap:style.gap,h:style.tracks.map(v=>v.map(t=>t.h))};
      style.gap=Math.min(2,style.gap);
      for(const row of style.tracks)for(const t of row)t.h=Math.max(4,Math.round(t.h*.52));
    }
    redrawSettings();
  };
  $('showTracks').onclick=()=>{
    for(const j of scopeIndices())for(const t of style.tracks[j])t.show=true;
    style.labels.forEach(t=>t.show=true);redrawSettings();
  };
  for (const id of ['profile','source','score'])$(id).onchange=scoreTable;
  for (const id of ['yaxis','coords'])$(id).onchange=drawPlot;
  for(const id of ['options','anno'])$(id).addEventListener('change',visibility);
}

function field(i, k, label, x, mixed = false, ph = "", annotation = false) {
  let attrs =
    k === "color"
      ? 'type="color"'
      : k === "h"
        ? 'type="number" step="1" min="' +
          (annotation ? 2 : 4) +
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
  if(k==="h" && target.id[0]==="t"){
    style.beforeCompact=null;
    $("compact").setAttribute("aria-pressed","false");
    $("heightRead").textContent="Custom";
  }
  target.style.outline = "";
  if (k === "max" && x == null && current)
    target.placeholder = short(scales(current)[scopeIndices()[0]][i]);
  drawPlot();
}
// All vector primitives share the same coordinates in the browser, SVG and PDF.
// The exported art contains only the visible features, their labels and optional axes.
function plot(r, doc=null){
  const windows=[data.tracks[r.ID],data.tracks[r.pair]], e=E[r.ID], axis=style.labels;
  const showY=$('yaxis').checked, coords=$('coords').checked;
  const margin=showY?222:167, between=showY?90:48, w=(1280-margin-between-32)/2;
  const left=[margin,margin+w+between], yMax=scales(r);
  const hits=style.tracks[0].map((t,i)=>t.show||style.tracks[1][i].show);
  const rows=[],heads=[],labels=[];
  const compact=style.gap<=3;
  const showInterval=axis[0].show||axis[2].show,showRepeat=axis[1].show;
  let y=39,regionY=0,repeatY=0;
  if(showInterval){regionY=y+9;y+=25}
  if(showRepeat){repeatY=y+9;y+=25}
  const top=y;
  for(let a=0;a<3;a++){
    if(!hits.slice(3*a,3*a+3).some(Boolean)) continue;
    heads[a]=y+16;y+=compact?20:24;
    for(let i=3*a;i<3*a+3;i++){
      if(!hits[i])continue;
      const h=Math.max(...style.tracks.map(t=>t[i].show?t[i].h:0));
      const height=Math.max(15,h+style.gap);
      y+=height;
      rows[i]=y;labels[i]=y-height/2+5;
    }
    y+=compact?3:8;
  }
  const stop=hits.some(Boolean)?y-(compact?3:8):y;
  const H=stop+(coords?41:17);
  if(doc===true)return H;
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

  rect(0,0,1280,H,"#ffffff");
  text(27,25,r.pair,16,sub,700);
  text(left[0],25,r.repeat+" enhancer",19,ink,700);
  text(left[1],25,r.gene+" promoter",19,ink,700);
  if(showInterval)text(27,regionY+5,axis[0].show&&axis[2].show?"Intervals":axis[0].show?"Enhancer":"Promoter",14,sub,600);
  if(showRepeat)text(27,repeatY+5,"TE body",14,axis[1].color,600);
  function pos(j,bp){return left[j]+w*Math.min(1,Math.max(0,(bp-windows[j].start)/10000))}
  for(let j=0;j<2;j++){
    const x=left[j],attr=axis[j===0?0:2];
    const l=pos(j,j?r.promoter_start:e.start),h=pos(j,j?r.promoter_end:e.end);
    if(attr.show){
      if(stop>top)rect(l,top,h-l,stop-top,j?"#f0f3f6":"#eef7f5");
      bar(x,regionY,x+w,regionY);
      rect(l,regionY-attr.h/2,h-l,attr.h,attr.color);
      if(j&&hits.some(Boolean))bar(x+w/2,regionY,x+w/2,stop,attr.color,"3 4");
    }
    if(!j&&showRepeat){
      const a=pos(0,e.te_start),b=pos(0,e.te_end);
      rect(a,repeatY-axis[1].h/2,b-a,axis[1].h,axis[1].color);
      if(hits.some(Boolean)){
        bar(a,repeatY,a,stop,axis[1].color,"2 5");
        bar(b,repeatY,b,stop,axis[1].color,"2 5");
      }
    }
    if(coords)for(const z of [0,.5,1]){
      text(x+w*z,stop+23,num(windows[j].start+10000*z),13,sub,400,z===0?"start":z===1?"end":"middle");
    }
  }
  if(coords)text(27,stop+23,r.chrom+" (bp)",13,sub,600);
  for(let a=0;a<3;a++){
    if(!heads[a])continue;
    text(27,heads[a],assays[a],17,ink,700);
    for(let i=a*3;i<3*a+3;i++){
      if(!hits[i])continue;
      const y=rows[i],t=style.tracks[0][i],p=style.tracks[1][i];
      const color=!t.show?p.color:(!p.show||t.color===p.color?t.color:ink);
      text(27,labels[i],names[i],14,color,700);
      for(let j=0;j<2;j++){
        if(!style.tracks[j][i].show)continue;
        if(showY)text(left[j]-9,labels[i],"0–"+short(yMax[j][i]),12,sub,400,"end");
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
            '"/>';
        for (const xx of clipped) rect(xx, y - st.h, step, Math.min(2,st.h/3), ink);
        bar(x, y, x + w, y);
      }
    }
  }
  return svg+"</svg>";
}

function applyModel(id){
  const model=$("model").value;
  T=data.T.map(r=>{
    const values=data.scores[model][r.pair];
    const out={...r,model,available:!!values};
    groups.forEach((g,i)=>out["ABC_"+g]=values?values[i]:null);
    if(model==="mouse")delete out.mapping_status;
    return out;
  });
  const mouse=model==="mouse";
  $("modelNote").innerHTML=mouse?
    "<b>Original mouse model · 152 pairs</b><br>WT 3 mo and 5xFAD use 8-week mouse contacts. WT 21 mo uses 18-month contacts.":
    "<b>3 of 152 pairs map at both ends</b> · E10 only<br>Mouse WT 3 mo, WT 21 mo and 5xFAD use human control, aged and AD cortex, respectively.";
  $("scored").textContent=mouse?"View all pairs":"View 3 scored pairs";
  const selected=T.find(r=>r.pair===id);
  if($("filter").value==="missing"&&mouse)$("filter").value="any";
  update(selected);
}
function scoreTable(){
  const r=current,mouse=$("model").value==="mouse";
  const cols=[['profile','Profile'],['source','H3K27ac source'],['score','ABC score']].filter(([key])=>$(key).checked);
  const note=$('mappingNote');
  note.textContent="";
  if(r&&!mouse){
    if(!r.available)note.textContent=r.pair+" has no qualifying human Hi-C score. "+r.mapping_status+". A dash means unavailable.";
    else if(r.pair==="E10.05")note.textContent="The Zfp648 promoter candidate has zero H3K27ac signal in this reference. Interpret its conditional score with caution.";
    else note.textContent="Glul and Mir8114 share a human contact pixel. Their scores cannot distinguish these two promoters.";
  }
  const rows=groups.map((g,i)=>{
    const b=r?.["ABC_"+g];
    const cells={profile:names[Math.min(i,2)],source:i<3?"WT 6 mo":names[i+1],score:sig(b)};
    return "<tr>"+cols.map(([key])=>'<td data-col="'+key+'"'+(key==="score"&&b!=null?' title="'+b+'"'+(b>=cut?' class="hit"':''):'')+'>'+esc(cells[key])+'</td>').join('')+"</tr>";
  });
  $("scoreTable").innerHTML=!r||!cols.length?"":'<table aria-label="Profile scores"><thead><tr>'+cols.map(([key,h])=>'<th data-col="'+key+'">'+h+'</th>').join('')+'</tr></thead><tbody>'+rows.join('')+'</tbody></table>';
}
function initModels(){
  $("model").onchange=()=>applyModel(current?.pair);
  $("scored").onclick=()=>{
    $("query").value="";$("filter").value=$("model").value==="mouse"?"any":"available";
    update(T.find(r=>r.available));
  };
  Object.keys(data.scores.human25).forEach(id=>{
    const b=document.createElement("button");
    b.textContent=id+" · "+T.find(t=>t.pair===id).gene;
    b.onclick=()=>{
      if($("model").value==="mouse"){$("model").value="human25";applyModel(id);}
      go(id);
    };
    $("humanlinks").append(b);
  });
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
  available: "Scored",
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
  scoreTable();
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
  $("detail").textContent = r ? r.chrom+"  ·  Enhancer "+num(r.enhancer_start)+"–"+num(r.enhancer_end)+
   "  ·  TE "+num(r.te_start)+"–"+num(r.te_end)+"  ·  Promoter "+num(r.promoter_start)+"–"+num(r.promoter_end)+"  ·  TSS "+num(r.TSS)+" ("+r.strand+")" : "";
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
      (f === "below" && r.available && !pass(r)) ||
      (f === "available" && r.available) ||
      (f === "missing" && !r.available) ||
      (f === "dam" && r.DAM_S3),
  );
  filtered.sort((a, b) => {
    const x = a[sort],
      y = b[sort];
    if(x==null || y==null) return Number(x==null)-Number(y==null);
    return (
      (typeof x === "string" ? x.localeCompare(y) : x - y) * (desc ? -1 : 1)
    );
  });
  const shown = filtered.filter(pass);
  const n=filtered.filter(r=>r.available).length;
  $("count").textContent = shown.length+" of "+n+" scored pass · "+(filtered.length-n)+" unavailable ↓";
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
              (abc && x!=null ? ' title="' + x + '"' : "") +
              ">" +
              esc(
                abc
                  ? sig(x)
                  : k === "distance_bp"
                    ? num(x)
                    : k === "available"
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
    [cut, $("test").value, r.available?pass(r):"NA", ...fields.map((k) => r[k] ?? "NA")].join(
      "\t",
    ),
  );
  download(
    [cols.join("\t"), ...result].join("\n") + "\n",
    "Hamagami_"+$("model").value+"_" + filtered.length + "_pairs_" + cut + ".tsv",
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
  const res = await fetch("hamagami.json?v=human1222");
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
    $("scope").value="both";
    $("coords").checked=$("yaxis").checked=false;
    for(const id of ["profile","source","score"])$(id).checked=true;
    editor();
    drawPlot();
  };
  sizeControl();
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
  applyModel(initial);
  initModels();
  $("app").hidden = false;
  $("loading").hidden = true;
  reset(
    T.find((r) => r.pair === initial) || T.find((r) => r.pair === "E10.01"),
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
    "Coverage could not load. Refresh the page or use the downloads below.";
});
