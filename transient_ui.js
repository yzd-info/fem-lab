/* =====================================================================
   transient_ui.js — Time Dependent sayfasının EKRAN katmanı: tek durum nesnesi, aşamalar, SVG grafikleri, oynatma.
   Hesap yapmaz: bütün sayılar transient_data.js'ten (o da çözücüden) gelir. Her kontrol yalnız `state`'i değiştirir ve
   render() çağırır (statik sayfadaki kuralın aynısı).
   BÖLÜM HARİTASI: 1. durum ve yardımcılar · 2. SVG grafiği · 3. aşamalar (3b. hata ve yakınsama; öğretim katmanı: ayrışım,
   mertebe inceleyici, ağ × Δt keşfi, notlar · 3c. ısı dengesi · 3d. keşif · 3e. çözüm kâğıdı) · 4. çizim döngüsü ·
   5. problem kurulumu (katman düzenleyici, canlı denetim, çubuk çizimi) · 6. oynatma ve olaylar
   ===================================================================== */
(function () {
'use strict';

/* ---------- 1. DURUM VE YARDIMCILAR ---------- */
const $ = (id) => document.getElementById(id);
const TICK_MS = 80;                       // 1× hızda iki kare arası; hız yalnız bunu değiştirir, kareleri değil
const state = {
  data: null, version: 0, stale: false, stage: 0, k: 0, playing: false, speed: 1, node: 1, element: 1,
  showMesh: true, showNodes: true, showParts: false, theme: 'auto',
  exactText: '', report: null, reportBusy: false, norm: 'l2',
  curves: { total: true, time: true, space: true }, referenceOpen: false,
  grid: null, gridBusy: false, gridCell: null, pair: { space: null, time: null }, orderOpen: false,
  form: null,                      // ekrandaki koşunun form metni (kâğıt bu koşuyu yazar, sonradan değiştirilen kutuları değil)
  camera: 'space', picked: null,   // 3B görünüm ve yüzeyde son tıklanan nokta
  compare: 'degree', comparison: null, compareBusy: false,
  sheet: null, sheetBusy: false, sheetError: '', sheetStep: 0,
  /* Malzeme katmanları formun durumudur; kutular bu diziden çizilir. thickness son katmanda kullanılmaz. */
  layers: [{ thickness: '', k: '', rho: '', cp: '', source: '' }], preview: null
};
try { const t = localStorage.getItem('fem-theme'); if (t === 'light' || t === 'dark') state.theme = t; } catch (e) { /* depolama kapalı olabilir */ }

let lib = null;                           // { data: transientData(...) }
let timer = null, view3d = null, view3dLoading = false, view3dError = '', formulaKey = '', surfaceCache = null;

/* Neden CORE metinden okunuyor: şekil fonksiyonları, kuadratür, LU ve güvenli ayrıştırıcı statik sayfada tek yerde
   tanımlı; kopyalanmaz. Yalnız kendi sunucumuzdan gelen /index.html'in işaretli bloğu çalıştırılır (kullanıcı girdisi
   buraya hiç karışmaz; kullanıcı ifadeleri o bloktaki beyaz listeli ayrıştırıcıdan geçer). */
async function loadLibraries() {
  const response = await fetch('/index.html');
  if (!response.ok) throw new Error('index.html could not be loaded');
  const block = (await response.text()).split('/*CORE-START*/')[1].split('/*CORE-END*/')[0];
  const core = new Function(block + '; return { shapeFunctions, shapeDerivatives, gaussLegendre, solveLinear, luSolve, parseExpression, CONSTANTS };')();
  const solver = window.transientHeat(core);
  return { data: window.transientData(core, solver, window.femExtension(core)), error: window.transientError(core, solver) };
}

const fmt = (v) => {
  if (!Number.isFinite(v)) return String(v);
  if (v === 0) return '0';
  const a = Math.abs(v);
  return a >= 1e5 || a < 1e-3 ? v.toExponential(3) : String(Number(v.toPrecision(5)));
};
const esc = (s) => String(s).replace(/[&<>"]/g, (c) => ({ '&': '&amp;', '<': '&lt;', '>': '&gt;', '"': '&quot;' }[c]));
const texNumber = (v) => fmt(v).replace(/e([+-]?)(\d+)/, (m, sign, power) => `\\times 10^{${sign === '-' ? '-' : ''}${power}}`);

/* ---------- 2. SVG GRAFİĞİ ----------
   Tek çizici: eğriler verilen noktalardan DOĞRU parçalarıyla birleştirilir (yumuşatma yok); noktalar zaten FEM'in kendi
   tabanından örneklenmiştir. */
function ticks(lo, hi, count = 5) {
  const span = hi - lo || 1, raw = span / count, mag = Math.pow(10, Math.floor(Math.log10(raw)));
  const step = [1, 2, 2.5, 5, 10].map((m) => m * mag).find((s) => s >= raw), out = [];
  for (let v = Math.ceil(lo / step - 1e-9) * step; v <= hi + step * 1e-9; v += step) out.push(Math.abs(v) < step * 1e-9 ? 0 : v);
  return out;
}
function pad(range) {
  const span = range.hi - range.lo || Math.max(1, Math.abs(range.hi));
  return [range.lo - 0.08 * span, range.hi + 0.08 * span];
}
function chart(host, cfg) {
  host.hidden = !cfg;
  if (!cfg) { host.innerHTML = ''; return; }
  const W = Math.max(300, host.clientWidth || 600), H = cfg.height || 300, m = { l: 64, r: 16, t: 24, b: 38 };
  const [x0, x1] = cfg.x, [y0, y1] = cfg.y;
  const X = (v) => m.l + (v - x0) / (x1 - x0) * (W - m.l - m.r), Y = (v) => H - m.b - (v - y0) / (y1 - y0) * (H - m.t - m.b);
  let s = `<svg viewBox="0 0 ${W} ${H}" height="${H}" role="img" aria-label="${esc(cfg.title || cfg.yLabel || 'chart')}">`;
  if (!cfg.noAxes) {
    const yTicks = cfg.yTicks || ticks(y0, y1).map((v) => ({ v, label: fmt(v) }));
    const xTicks = cfg.xTicks || ticks(x0, x1, W < 500 ? 4 : 7).map((v) => ({ v, label: fmt(v) }));
    for (const q of yTicks) s += `<line class="grid" x1="${m.l}" x2="${W - m.r}" y1="${Y(q.v)}" y2="${Y(q.v)}"/><text x="${m.l - 7}" y="${Y(q.v) + 4}" text-anchor="end">${q.label}</text>`;
    for (const q of xTicks) s += `<text x="${X(q.v)}" y="${H - m.b + 16}" text-anchor="middle">${q.label}</text>`;
    s += `<line class="axis" x1="${m.l}" x2="${W - m.r}" y1="${H - m.b}" y2="${H - m.b}"/><line class="axis" x1="${m.l}" x2="${m.l}" y1="${m.t}" y2="${H - m.b}"/>`;
    s += `<text class="title" x="${W - m.r}" y="${H - 6}" text-anchor="end">${esc(cfg.xLabel || '')}</text><text class="title" x="6" y="13">${esc(cfg.yLabel || '')}</text>`;
  }
  for (const v of cfg.vlines || []) s += `<line class="mesh" x1="${X(v)}" x2="${X(v)}" y1="${m.t}" y2="${H - m.b}"/>`;
  for (const line of cfg.lines || []) {
    const d = line.pts.map((q, i) => `${i ? 'L' : 'M'}${X(q[0]).toFixed(2)},${Y(q[1]).toFixed(2)}`).join('');
    s += `<path d="${d}" fill="none" style="stroke:${line.color}" stroke-width="${line.width || 1.6}" ${line.dash ? `stroke-dasharray="${line.dash}"` : ''} ${line.opacity ? `opacity="${line.opacity}"` : ''}/>`;
  }
  for (const dot of cfg.dots || []) {
    s += `<circle cx="${X(dot.x)}" cy="${Y(dot.y)}" r="${dot.r || 3.6}" style="fill:${dot.hollow ? 'var(--surface)' : dot.color};stroke:${dot.color}" stroke-width="1.6" ${dot.node ? `class="hit" data-node="${dot.node}"` : dot.cell ? `class="hit" data-cell="${dot.cell}"` : ''}>${dot.title ? `<title>${esc(dot.title)}</title>` : ''}</circle>`;
  }
  for (const r of cfg.rects || []) s += `<rect x="${X(r.x0)}" y="${Y(r.y1)}" width="${X(r.x1) - X(r.x0)}" height="${Y(r.y0) - Y(r.y1)}" style="fill:${r.color}" opacity="${r.opacity}" ${r.element ? `class="hit" data-element="${r.element}"` : ''}/>`;
  for (const t of cfg.texts || []) s += `<text x="${X(t.x)}" y="${Y(t.y) + (t.dy || 0)}" text-anchor="${t.anchor || 'middle'}" ${t.strong ? 'class="strong"' : ''}>${esc(t.text)}</text>`;
  host.innerHTML = s + '</svg>';
  host.onmousemove = cfg.probe ? (e) => {
    const box = host.querySelector('svg').getBoundingClientRect();
    const x = x0 + ((e.clientX - box.left) * W / box.width - m.l) / (W - m.l - m.r) * (x1 - x0);
    $('probe').textContent = x >= x0 && x <= x1 ? cfg.probe(x) : '';
  } : null;
}
const legend = (items) => { $('legend').innerHTML = items.map((i) => `<span><i style="border-color:${i.color};border-top-style:${i.style || 'solid'}"></i>${esc(i.text)}</span>`).join(''); };

/* ---------- Ortak çizim parçaları ---------- */
const curveLines = (segments, color, width = 2.4, extra = {}) => segments.map((s) => ({ pts: s.x.map((x, i) => [x, s.T[i]]), color, width, ...extra }));
const meshLines = (d) => (state.showMesh ? Array.from({ length: d.mesh.n + 1 }, (_, e) => e * d.mesh.h) : []);
const nodeDots = (d, k, color = 'var(--c-fem)') => (!state.showNodes ? [] : lib.data.nodalPoints(d, k).map((q) => ({
  x: q.x, y: q.T, color, node: q.j, hollow: (q.j - 1) % d.mesh.p !== 0, r: q.j === state.node ? 6 : 3.6, title: `node ${q.j}: x = ${fmt(q.x)}, T = ${fmt(q.T)}`
})));
function evolutionChart(host, d, parts, height = 330) {
  const lines = [...curveLines(lib.data.curve(d, 0), 'var(--c-mesh)', 1.4, { dash: '5 4' })];
  if (parts) for (const seg of lib.data.buildUp(d, state.k, 25)) for (const part of seg.parts)
    lines.push({ pts: seg.x.map((x, i) => [x, part.values[i]]), color: 'var(--c-basis)', width: part.I === state.node ? 2.2 : 1, opacity: part.I === state.node ? 1 : 0.55 });
  lines.push(...curveLines(lib.data.curve(d, state.k), 'var(--c-fem)'));
  if (parts && !d.partsRange) d.partsRange = lib.data.partsRange(d);
  chart(host, {
    height, x: [0, d.pb.L], y: pad(parts ? d.partsRange : d.range), xLabel: 'x', yLabel: 'T_h(x, t)', vlines: meshLines(d), lines, dots: nodeDots(d, state.k),
    probe: (x) => `x = ${fmt(x)}   T_h(x, t) = ${fmt(lib.data.valueAt(d, state.k, x))}   (finite element interpolation)`
  });
}
function historyChart(host, d, height = 210) {
  const history = lib.data.nodeHistory(d, state.node);
  const values = history.map((q) => q.T);
  chart(host, {
    height, x: [0, d.times[d.steps]], y: pad({ lo: Math.min(...values), hi: Math.max(...values) }), xLabel: 't', yLabel: `T at node ${state.node} (x = ${fmt(d.mesh.x[state.node - 1])})`,
    lines: [{ pts: history.map((q) => [q.t, q.T]), color: 'var(--c-ref)', width: 1.8 }],
    dots: [{ x: history[state.k].t, y: history[state.k].T, color: 'var(--c-fem)', r: 5, title: `t = ${fmt(history[state.k].t)}` }]
  });
}
/* Matris tablosu: büyük sistemlerde seçili elemanı içeren pencere; elemanın bloğu vurgulanır. */
function matrixTable(title, M, rows, cols, block = []) {
  let s = `<div class="matrix"><table><caption>${esc(title)}</caption><tr><th></th>${cols.map((j) => `<th>${j + 1}</th>`).join('')}</tr>`;
  for (const i of rows) s += `<tr><th>${i + 1}</th>${cols.map((j) => `<td class="${block.includes(i) && block.includes(j) ? 'block' : M[i][j] === 0 ? 'zero' : ''}">${fmt(M[i][j])}</td>`).join('')}</tr>`;
  return s + '</table></div>';
}
function vectorTable(title, vectors, headers, rows) {
  return `<div class="matrix"><table><caption>${esc(title)}</caption><tr><th></th>${headers.map((h) => `<th>${esc(h)}</th>`).join('')}</tr>${rows.map((i) => `<tr><th>${i + 1}</th>${vectors.map((v) => `<td>${fmt(v[i])}</td>`).join('')}</tr>`).join('')}</table></div>`;
}
const windowNote = (d, rows) => (rows.length < d.mesh.count ? `<p class="hint">Showing rows and columns ${rows[0] + 1}–${rows.at(-1) + 1} of ${d.mesh.count}; move the element slider to pan.</p>` : '');
const bcText = (d, side) => {
  const bc = d.pb[side], tex = d.spec.tex[side], x = side === 'left' ? '0' : 'L', k = d.spec.model === 'material' ? 'k' : '\\alpha';
  if (bc.type === 'dirichlet') return `T(${x}, t) = ${tex}`;
  if (bc.type === 'insulated') return `\\dfrac{\\partial T}{\\partial x}(${x}, t) = 0 \\quad (\\text{insulated})`;
  if (bc.type === 'flux') return `k\\dfrac{\\partial T}{\\partial n} = q(t) = ${tex} \\quad (x = ${x};\\ q > 0 \\text{ heats the rod})`;
  return `-k\\dfrac{\\partial T}{\\partial n} = h\\,(T - T_\\infty),\\quad h = ${texNumber(bc.h)},\\; T_\\infty = ${tex}\\quad (x = ${x})`;
};
const bcShort = (d, side) => ({ dirichlet: 'T prescribed', convection: 'convection', insulated: 'insulated', flux: 'heat flux' }[d.pb[side].type]);
const alphaTex = (d) => (d.pb.alpha.every((a) => a === d.pb.alpha[0]) ? `\\alpha = ${texNumber(d.pb.alpha[0])}`
  : `\\alpha^{(e)} = (${d.pb.alpha.length > 8 ? [...d.pb.alpha.slice(0, 4).map(texNumber), '\\dots', texNumber(d.pb.alpha.at(-1))].join(',\\ ') : d.pb.alpha.map(texNumber).join(',\\ ')})`);
const isMaterial = (d) => d.spec.model === 'material';
const materialTex = (d) => d.spec.tex.layers.map((layer) =>
  `${d.spec.tex.layers.length > 1 ? `${texNumber(layer.from)} < x < ${texNumber(layer.to)}:\\quad ` : ''}k = ${layer.k},\\quad \\rho = ${layer.rho},\\quad c_p = ${layer.cp}`);
const sourceTex = (d) => {
  if (!d.pb.source) return [];
  const parts = d.spec.tex.sourceParts;
  if (parts.length === 1) return [`Q(x, t) = ${parts[0]}`];
  return d.spec.tex.layers.map((layer, i) => `${texNumber(layer.from)} < x < ${texNumber(layer.to)}:\\quad Q = ${parts[i]}`);
};
const equationTex = (d) => {
  const Q = d.pb.source ? (isMaterial(d) ? ' + Q(x,t)' : ' + \\dfrac{Q(x,t)}{\\rho c_p}') : '';
  return isMaterial(d) ? `\\rho c_p\\,\\frac{\\partial T}{\\partial t} = \\frac{\\partial}{\\partial x}\\Big(k\\,\\frac{\\partial T}{\\partial x}\\Big)${Q}`
    : `\\frac{\\partial T}{\\partial t} = \\frac{\\partial}{\\partial x}\\Big(\\alpha\\,\\frac{\\partial T}{\\partial x}\\Big)${Q}`;
};
/* Enerji ve güç adları biçime göre: α biçiminde büyüklükler ρc_p'ye bölünmüştür; fiziksel birim iddia edilmez. */
const energyNames = (d) => (isMaterial(d)
  ? { E: '∫ρc_p T_h dx', energy: 'stored energy ∫ρc_p T_h dx (per unit cross-section)', power: 'heat rate (per unit cross-section)', flux: 'heat flux −k ∂T_h/∂x (positive in +x)' }
  : { E: '∫T_h dx', energy: '∫T_h dx (stored energy ÷ ρc_p)', power: 'heat rate ÷ ρc_p', flux: '−α ∂T_h/∂x (heat flux ÷ ρc_p, positive in +x)' });

/* ---------- 3. AŞAMALAR ----------
   Her aşama: başlık, kısa metin, formüller (yalnız aşama/veri değişince dizilir), gösterdiği araçlar ve draw().
   time: oynatma çubuğunun görünüp görünmeyeceği (zamandan bağımsız aşamalarda gizlenir). */
const STAGES = [
  { id: 'problem', name: 'Problem', title: 'The initial–boundary value problem', time: false, tools: [],
    text: (d) => `The storage term is the rate at which heat is stored; the diffusion term moves heat from warmer to colder regions${d.pb.source ? '; the source Q adds (Q > 0) or removes heat inside the rod' : ' (there is no heat source in this problem)'}. One initial condition and one condition at each end close the problem. Sign convention: n is the outward normal and q = k ∂T/∂n is the heat flux into the rod.`,
    formulas: (d) => [`${equationTex(d)},\\qquad 0 < x < L = ${texNumber(d.pb.L)},\\quad 0 < t \\le ${texNumber(d.times[d.steps])}`,
      ...(isMaterial(d) ? materialTex(d) : [alphaTex(d)]), ...sourceTex(d), `T(x, 0) = ${d.spec.tex.T0}`, bcText(d, 'left'), bcText(d, 'right'),
      ...(d.spec.usesRhoCp ? [`\\rho c_p = ${texNumber(d.pb.rhoCp)}\\quad (\\text{physical } h,\\ q,\\ Q \\text{ are divided by it})`] : [])],
    draw() {} },

  { id: 'domain', name: 'Domain', title: 'Domain, boundary and initial conditions', time: false, tools: ['mesh', 'nodes'],
    text: 'The solid curve is the initial function you entered. The finite element initial state takes its values at the nodes only (T_j⁰ = T₀(x_j)) and interpolates between them, so the two curves can differ inside elements.',
    formulas: () => [],
    draw(d) {
      const input = lib.data.inputInitial(d), values = [...input.map((q) => q.T), d.range.lo, d.range.hi];
      chart($('chart-a'), { height: 90, noAxes: true, x: [-0.22 * d.pb.L, 1.22 * d.pb.L], y: [0, 1], title: 'one-dimensional domain',
        rects: [{ x0: 0, x1: d.pb.L, y0: 0.42, y1: 0.66, color: 'var(--c-mesh)', opacity: 0.35 }],
        texts: [{ x: 0, y: 0.18, text: `x = 0 · ${bcShort(d, 'left')}`, strong: true }, { x: d.pb.L, y: 0.18, text: `x = ${fmt(d.pb.L)} · ${bcShort(d, 'right')}`, strong: true }, { x: d.pb.L / 2, y: 0.84, text: 'rod, 0 ≤ x ≤ L' }] });
      chart($('chart-b'), { height: 290, x: [0, d.pb.L], y: pad({ lo: Math.min(...values), hi: Math.max(...values) }), xLabel: 'x', yLabel: 'initial temperature', vlines: meshLines(d),
        lines: [{ pts: input.map((q) => [q.x, q.T]), color: 'var(--c-input)', width: 2 }, ...curveLines(lib.data.curve(d, 0), 'var(--c-fem)', 2, { dash: '6 4' })], dots: nodeDots(d, 0) });
      legend([{ color: 'var(--c-input)', text: 'input T₀(x)' }, { color: 'var(--c-fem)', style: 'dashed', text: 'finite element T_h(x, 0)' }]);
    } },

  { id: 'mesh', name: 'Mesh', title: 'Mesh, nodes and connectivity', time: false, tools: ['element'],
    text: 'The domain is divided into equal elements. An element of degree p has p + 1 equally spaced nodes; neighbouring elements share their end node, which makes the approximation continuous. Click an element or move the slider.',
    formulas: (d) => [`n = ${d.mesh.n},\\quad p = ${d.mesh.p},\\quad h = ${texNumber(d.mesh.h)},\\quad N = np + 1 = ${d.mesh.count} \\text{ nodes},\\qquad \\text{local } i \\to \\text{global } (e-1)p + i`],
    draw(d) {
      const { mesh } = d, labelEvery = mesh.count <= 25 ? 1 : mesh.p * Math.max(1, Math.ceil(mesh.n / 12));
      const rects = Array.from({ length: mesh.n }, (_, e) => ({ x0: e * mesh.h, x1: (e + 1) * mesh.h, y0: 0.38, y1: 0.62, color: e + 1 === state.element ? 'var(--c-basis)' : 'var(--c-mesh)', opacity: e + 1 === state.element ? 0.45 : e % 2 ? 0.14 : 0.26, element: e + 1 }));
      const texts = mesh.x.flatMap((x, j) => (j % labelEvery === 0 || j === mesh.count - 1 ? [{ x, y: 0.2, text: String(j + 1) }] : []));
      for (let e = 0; e < mesh.n; e++) if (mesh.n <= 16 || e + 1 === state.element) texts.push({ x: (e + 0.5) * mesh.h, y: 0.8, text: `e${e + 1}`, strong: e + 1 === state.element });
      chart($('chart-a'), { height: 170, noAxes: true, x: [-0.03 * d.pb.L, 1.03 * d.pb.L], y: [0, 1], title: 'finite element mesh', rects, texts,
        dots: mesh.x.map((x, j) => ({ x, y: 0.5, color: 'var(--ink)', hollow: j % mesh.p !== 0, r: mesh.count > 65 ? 2 : 4, title: `node ${j + 1}, x = ${fmt(x)}` })) });
      const nodes = mesh.connectivity[state.element - 1];
      const own = d.result.elements[state.element - 1];
      const material = isMaterial(d) ? `${d.pb.layers.length > 1 ? `layer ${own.layer + 1}, ` : ''}${own.constant ? '' : 'at the element midpoint '}k = ${fmt(own.k)}, ρc_p = ${fmt(own.c)}` : `α = ${fmt(d.pb.alpha[state.element - 1])}`;
      $('details').innerHTML = `<div class="table-wrap"><table class="plain"><caption class="hint">Element ${state.element}: [${fmt((state.element - 1) * mesh.h)}, ${fmt(state.element * mesh.h)}], ${material}</caption><tr><th>local node i</th>${nodes.map((_, i) => `<th>${i + 1}</th>`).join('')}</tr><tr><td>global node j</td>${nodes.map((I) => `<td>${I + 1}</td>`).join('')}</tr><tr><td>x_j</td>${nodes.map((I) => `<td>${fmt(mesh.x[I])}</td>`).join('')}</tr></table></div>`;
    } },

  { id: 'basis', name: 'Basis', title: 'Global basis functions', time: false, tools: ['node', 'mesh', 'nodes'],
    text: 'N_j is 1 at node j and 0 at every other node. It is non-zero only on the elements that contain node j, which is why the matrices are sparse. The same functions are used as weighting functions (Galerkin).',
    formulas: () => ['N_j(x_i) = \\delta_{ij},\\qquad \\sum_{j} N_j(x) = 1,\\qquad W_i = N_i \\quad (\\text{3.95})'],
    draw(d) {
      const lines = [];
      for (let j = 1; j <= d.mesh.count; j++) {
        if (d.mesh.count > 40 && Math.abs(j - state.node) > 2 * d.mesh.p) continue;
        const shape = lib.data.globalShape(d, j, 31);
        for (const seg of shape.segs.filter((s) => s.local !== null)) lines.push({ pts: seg.x.map((x, i) => [x, seg.N[i]]), color: j === state.node ? 'var(--c-basis)' : 'var(--c-basis-soft)', width: j === state.node ? 3 : 1.3 });
      }
      lines.sort((a, b) => a.width - b.width);
      chart($('chart-a'), { height: 280, x: [0, d.pb.L], y: [-0.45, 1.2], xLabel: 'x', yLabel: `N_j(x), highlighted j = ${state.node}`, vlines: meshLines(d), lines,
        dots: !state.showNodes ? [] : d.mesh.x.map((x, j) => ({ x, y: j + 1 === state.node ? 1 : 0, color: 'var(--c-basis)', node: j + 1, hollow: j % d.mesh.p !== 0, title: `node ${j + 1}` })) });
      legend([{ color: 'var(--c-basis)', text: 'selected N_j' }, { color: 'var(--c-basis-soft)', text: 'other basis functions' }]);
    } },

  { id: 'approx', name: 'Approximation', title: 'Spatial approximation', time: true, tools: ['node', 'mesh', 'nodes'],
    text: 'Space and time are separated: the basis functions depend on x only and the nodal temperatures T_j depend on t only. At the selected time level the red curve is the sum of the green contributions N_j T_j.',
    formulas: () => ['T(x,t) \\approx T_h(x,t) = \\sum_{j=1}^{N} N_j(x)\\,T_j(t)\\quad(\\text{3.96}),\\qquad \\frac{\\partial T_h}{\\partial t} = \\sum_j N_j\\,\\dot T_j\\quad(\\text{3.98})'],
    draw(d) {
      evolutionChart($('chart-a'), d, true);
      legend([{ color: 'var(--c-fem)', text: 'T_h at the selected level' }, { color: 'var(--c-basis)', text: 'N_j T_j (thick: selected node)' }, { color: 'var(--c-mesh)', style: 'dashed', text: 'T_h at t = 0' }]);
    } },

  { id: 'space', name: 'Space system', title: 'Spatially discretized system', time: true, tools: ['element'],
    text: 'Weighting the equation with each N_i and integrating the diffusion term by parts once turns the partial differential equation into N ordinary differential equations in time. The boundary term of that integration is where the flux and convection conditions enter. M measures storage, K diffusion; convection adds H on the boundary diagonal; the source, convection and prescribed flux form the load F. If the coefficients vary, the integrals are evaluated with Gauss quadrature.',
    formulas: (d) => {
      const c = isMaterial(d) ? '\\rho c_p\\, ' : '', k = isMaterial(d) ? 'k' : '\\alpha', over = isMaterial(d) ? '' : '/\\rho c_p';
      return [`\\int_0^L ${c}v\\,\\frac{\\partial T}{\\partial t}\\,dx + \\int_0^L ${k}\\, v'\\,\\frac{\\partial T}{\\partial x}\\,dx = ${d.pb.source ? `\\int_0^L v\\,Q${over}\\,dx + ` : ''}\\Big[v\\,${k}\\,\\frac{\\partial T}{\\partial n}\\Big]_{x=0} + \\Big[v\\,${k}\\,\\frac{\\partial T}{\\partial n}\\Big]_{x=L}`,
        'M\\,\\dot T + (K + H)\\,T = F(t)\\qquad (\\text{3.101, 3.113})',
        `M_{ij} = \\int_0^L ${c}N_i N_j\\,dx,\\qquad K_{ij} = \\int_0^L ${k}\\, N_i' N_j'\\,dx,\\qquad H_{bb} = h${over}\\ (\\text{convective end } b)`,
        `F_i = ${d.pb.source ? `\\int_0^L N_i\\,Q${over}\\,dx + ` : ''}\\delta_{ib}\\,\\big(h\\,T_\\infty \\text{ or } q\\big)${over}`];
    },
    draw(d) {
      const r = d.result, element = r.elements[state.element - 1], local = element.nodes.map((_, i) => i), rows = lib.data.matrixWindow(d.mesh.count, state.element, d.mesh.p);
      const F = lib.data.stepSystemAt(d, Math.min(state.k, d.steps - 1))[state.k === d.steps ? 'F1' : 'F0'];
      const hasH = r.H.some((row) => row.some((v) => v !== 0));
      const quadrature = r.quadrature.source || r.quadrature.matrix ? `<p class="hint">Quadrature check (more integration points): relative change of the element matrices ${r.quadrature.matrix.toExponential(1)}, of the source load ${r.quadrature.source.toExponential(1)}.</p>` : '';
      $('details').innerHTML = `<p class="hint">Element ${state.element} matrices (rows and columns are local nodes):</p><div class="matrices">${matrixTable(`M^(${state.element})`, element.M, local, local, local)}${matrixTable(`K^(${state.element})`, element.K, local, local, local)}</div>
        <p class="hint" style="margin-top:12px">Assembled system; the highlighted block receives the contribution of element ${state.element}:</p><div class="matrices">${matrixTable('M', r.M, rows, rows, element.nodes)}${matrixTable('K', r.K, rows, rows, element.nodes)}${hasH ? matrixTable('H (boundary convection)', r.H, rows, rows) : ''}${vectorTable(`F(t = ${fmt(d.times[state.k])})`, [F], ['F'], rows)}</div>${windowNote(d, rows)}${quadrature}`;
    } },

  { id: 'time', name: 'Time scheme', title: 'Time discretization: the θ-method', time: true, tools: ['element'],
    text: 'The time derivative is replaced by a difference over one step and T by a weighted average of both levels. Known quantities at tⁿ form the right-hand side; one linear system gives Tⁿ⁺¹. The table is the system of the step that starts at the selected level.',
    formulas: (d) => ['\\dot T \\approx \\frac{T^{n+1} - T^n}{\\Delta t}\\;(\\text{3.102}),\\qquad T \\approx \\theta T^{n+1} + (1-\\theta)T^n\\;(\\text{3.103})',
      '\\big[M + \\theta\\Delta t\\,(K+H)\\big]T^{n+1} = \\big[M - (1-\\theta)\\Delta t\\,(K+H)\\big]T^{n} + \\Delta t\\,\\big[\\theta F^{n+1} + (1-\\theta)F^{n}\\big]\\;(\\text{3.104, 3.114})',
      `\\theta = ${texNumber(d.pb.theta)},\\qquad \\Delta t = ${texNumber(d.pb.dt)},\\qquad ${d.steps} \\text{ steps}` + (d.pb.theta === 0 ? '\\qquad (\\text{the consistent } M \\text{ is still solved at every step})' : '')],
    draw(d) {
      const n = Math.min(state.k, d.steps - 1), sys = lib.data.stepSystemAt(d, n), rows = lib.data.matrixWindow(d.mesh.count, state.element, d.mesh.p);
      const fixed = d.result.dirichlet.map((q) => q.node + 1);
      $('details').innerHTML = `<p class="hint" style="margin-top:10px">Step n = ${n}: t = ${fmt(sys.t0)} → ${fmt(sys.t1)}. ${fixed.length ? `Rows of prescribed nodes (${fixed.join(', ')}) are replaced by T = T_b(tⁿ⁺¹), as in (3.108).` : 'No prescribed nodes.'}</p>
        <div class="matrices">${matrixTable('A (left-hand side)', sys.A, rows, rows)}${vectorTable('b and solution', [sys.b, d.frames[n], sys.next], ['b', 'Tⁿ', 'Tⁿ⁺¹'], rows)}</div>${windowNote(d, rows)}
        <p class="hint">Relative residual max|A Tⁿ⁺¹ − b| of the displayed system with the solver's Tⁿ⁺¹: ${sys.residual.toExponential(1)}.</p>`;
    } },

  { id: 'evolve', name: 'Evolution', title: 'Computed time evolution', time: true, tools: ['node', 'mesh', 'nodes', 'parts'],
    text: 'Every frame is a time level computed by the solver; no frames are interpolated in time. Dots are nodal values (filled: element end nodes; open: interior nodes); the curve between them is the finite element interpolation. Click a node to follow its history.',
    formulas: () => [],
    draw(d) {
      evolutionChart($('chart-a'), d, state.showParts);
      historyChart($('chart-b'), d);
      legend([{ color: 'var(--c-fem)', text: 'T_h at the selected level' }, { color: 'var(--c-mesh)', style: 'dashed', text: 'T_h at t = 0' }, { color: 'var(--c-ref)', text: 'history of the selected node' }]);
    } },

  { id: 'surface', name: 'Space–time', title: 'Space–time surface', time: true, tools: ['node', 'mesh', 'nodes', 'camera'],
    text: 'Height and colour are temperature over position x and time t. Thin lines along x are computed time levels; the red line is the selected level with its nodes; the dark line along t follows the selected node. The facets between levels are a linear fill for display only. Drag to rotate, scroll to zoom, click the surface to select that time level and read the computed value there.',
    formulas: () => [],
    draw(d) { drawSurface(d); } },

  { id: 'analysis', name: 'Analysis', title: 'Behaviour and diagnostics', time: true, tools: ['node'],
    text: 'The quantities below describe the computed solution and the stability of the time scheme for this mesh. Accuracy is measured separately in the Error stage.',
    formulas: () => [],
    draw(d) {
      const extrema = lib.data.nodalExtrema(d), all = extrema.flatMap((q) => [q.min, q.max]);
      chart($('chart-a'), { height: 220, x: [0, d.times[d.steps]], y: pad({ lo: Math.min(...all), hi: Math.max(...all) }), xLabel: 't', yLabel: 'largest and smallest nodal value',
        lines: [{ pts: extrema.map((q) => [q.t, q.max]), color: 'var(--c-fem)' }, { pts: extrema.map((q) => [q.t, q.min]), color: 'var(--c-ref)' }],
        dots: ['max', 'min'].map((key) => ({ x: d.times[state.k], y: extrema[state.k][key], color: 'var(--ink)', title: `${key} = ${fmt(extrema[state.k][key])}` })) });
      historyChart($('chart-b'), d);
      legend([{ color: 'var(--c-fem)', text: 'max T_j' }, { color: 'var(--c-ref)', text: 'min T_j' }]);
      const s = d.result.stability, limited = d.pb.theta < 0.5;
      const verdict = !limited ? 'stable for every Δt (θ ≥ 1/2)' : d.pb.dt <= s.dtCritical ? 'within the stability limit' : 'ABOVE the stability limit';
      $('details').innerHTML = `<div class="table-wrap"><table class="plain">
        <tr><td>largest eigenvalue λ_max of (K+H)v = λMv</td><td>${s.lambdaMax === null ? '—' : fmt(s.lambdaMax)}</td></tr>
        <tr><td>critical time step Δt_cr = 2/((1−2θ)λ_max)</td><td>${limited ? fmt(s.dtCritical) : 'none'}</td></tr>
        <tr><td>Δt used</td><td>${fmt(d.pb.dt)}</td></tr><tr><td>linear stability</td><td>${verdict}</td></tr></table></div>
        <p class="hint">Stability is not accuracy: it does not exclude oscillations (for example θ = 1/2 with a large Δt, or a very small Δt with the consistent mass matrix), and it says nothing about the discretization error.</p>
        ${(() => { const o = lib.data.stiffOscillation(d), list = [...d.result.warnings, ...(o && d.pb.dt <= d.result.stability.dtCritical ? [`${oscillationNote(o)} Stable, but values and fluxes can oscillate in time.`] : [])];
          return list.length ? `<ul class="warnings">${list.map((w) => `<li>${esc(w)}</li>`).join('')}</ul>` : ''; })()}`;
    } },

  { id: 'heat', name: 'Heat balance', title: 'Heat flux and energy balance', time: true, tools: ['mesh'],
    text: 'Where does the heat come from and where does it go? The stored energy changes only by the source and by the heat entering through the two ends. At a prescribed-temperature end the entering flux is recovered from the equation of that node (consistent flux); it is usually much more accurate than the derivative k ∂T_h/∂n.',
    formulas: (d) => [`E^{n+1} - E^{n} = \\Delta t\\,\\big(S + q_0 + q_L\\big)_\\theta,\\qquad E = ${isMaterial(d) ? '\\int_0^L \\rho c_p T_h\\,dx' : '\\int_0^L T_h\\,dx'},\\qquad (\\cdot)_\\theta = \\theta(\\cdot)^{n+1} + (1-\\theta)(\\cdot)^{n}`],
    draw(d) { drawHeat(d); } },

  { id: 'explore', name: 'Explore', title: 'Compare: one setting at a time', time: false, tools: ['compare'],
    text: 'Each comparison runs the same problem again with one setting changed and overlays the temperatures at the final time. A difference between two runs is not an error measurement; accuracy is measured in the Error stage.',
    formulas: () => [],
    draw(d) { drawExplore(d); } },

  { id: 'error', name: 'Error', title: 'Error and convergence', time: false, tools: ['norm'],
    text: 'How accurate is the computed solution at the final time, and how fast does the error decrease when the mesh or the time step is refined? Errors are integrated over the elements, not only compared at the nodes.',
    formulas: () => ['\\|e\\|_{L^2} = \\Big(\\int_0^L e^2\\,dx\\Big)^{1/2},\\qquad |e|_{H^1} = \\Big(\\int_0^L \\big(\\partial_x e\\big)^2 dx\\Big)^{1/2},\\qquad \\text{observed order } r = \\frac{\\log(e_1/e_2)}{\\log(s_1/s_2)},\\; s = h \\text{ or } \\Delta t'],
    draw(d) { drawError(d); } },

  { id: 'sheet', name: 'Solution sheet', title: 'Written solution sheet', time: false, tools: [],
    text: 'The full derivation for this run, from the physical problem to the numbers: weak form, boundary terms, basis functions, element matrices, assembly, θ-scheme, the linear system of the step you choose, results, heat balance and checks. It is computed on the server by a second implementation (Python, SymPy) and compared with the browser solution.',
    formulas: () => [],
    draw(d) { drawSheet(d); } }
];

/* 3B: Three.js ve transient3d.js yalnız bu aşama ilk açıldığında yüklenir; yüklenemezse (ağ ya da WebGL yok) neden yazılır,
   diğer bütün aşamalar çalışmaya devam eder. */
function drawSurface(d) {
  $('surface').hidden = !!view3dError;
  if (view3dError) { $('details').innerHTML = `<p class="hint">3D view unavailable (${esc(view3dError)}). The Evolution stage shows the same computed levels in 2D.</p>`; return; }
  if (!view3d) {
    if (view3dLoading) return;
    view3dLoading = true;
    $('details').innerHTML = '<p class="hint">Loading the 3D view…</p>';
    import('./transient3d.js').then(({ createSurface3D }) => { view3d = createSurface3D($('surface'), { onPick: pickSurface }); })
      .catch((e) => { view3dError = e.message; })
      .finally(() => { view3dLoading = false; render(); });
    return;
  }
  if (!surfaceCache || surfaceCache.version !== state.version) {
    const surf = lib.data.surface(d);
    surfaceCache = { version: state.version, surf, geometry: lib.data.surfaceGeometry(d, surf) };
  }
  view3d.update({ key: `${state.version}|${state.theme}|${matchMedia('(prefers-color-scheme: dark)').matches}|${state.showMesh}`, surf: surfaceCache.surf, geometry: surfaceCache.geometry,
    curve: lib.data.curve(d, state.k, 2 * d.mesh.p + 1), nodes: state.showNodes ? lib.data.nodalPoints(d, state.k) : [], time: d.times[state.k], showMesh: state.showMesh,
    nodeColumn: 2 * (state.node - 1), camera: state.camera,
    labels: { x: [0, d.pb.L].map(fmt), t: [0, d.times[d.steps]].map(fmt), T: [d.range.lo, d.range.hi].map(fmt) } });
  const { surf } = surfaceCache;
  const picked = state.picked && state.picked.version === state.version
    ? `<p class="read">Selected point: x = ${fmt(state.picked.x)}, t = ${fmt(d.times[state.k])} (level ${state.k}), T_h = ${fmt(lib.data.valueAt(d, state.k, state.picked.x))} — finite element value at a computed time level.</p>` : '';
  $('legend').innerHTML = `<span>T = ${fmt(d.range.lo)}<i class="colorbar"></i>${fmt(d.range.hi)}</span><span><i style="border-color:var(--c-fem)"></i>selected time level</span><span><i style="border-color:var(--ink)"></i>history of node ${state.node}</span>`;
  $('details').innerHTML = picked + `<p class="hint">${surf.subsampled ? `Surface rows: ${surf.levels.length} of the ${d.steps + 1} computed time levels (first and last included).` : `Surface rows: all ${surf.levels.length} computed time levels.`} The red section always shows exactly the level selected below.</p>`;
}

/* Yüzeyde tıklama: x doğrudan, t ise EN YAKIN HESAPLANMIŞ zaman düzeyi (ara zamanda değer üretilmez). */
function pickSurface(x, t) {
  const d = state.data;
  stop();
  state.k = d.times.reduce((best, time, k) => (Math.abs(time - t) < Math.abs(d.times[best] - t) ? k : best), 0);
  state.picked = { x: Math.max(0, Math.min(d.pb.L, x)), version: state.version };
  render();
}

/* ---------- 3c. ISI DENGESİ VE AKI ---------- */
const oscillationNote = (o) => `Δt·λ_max = ${fmt(o.stiffness)}: the stiffest discrete mode is multiplied by ${fmt(o.factor)} in each step, so it changes sign from level to level.`;
function drawHeat(d) {
  const heat = lib.data.heatSeries(d), names = energyNames(d), totals = heat.totals, tEnd = d.times[d.steps];
  const energies = heat.energy.map((q) => q.E), powers = heat.power.flatMap((q) => [q.source, q.left, q.right, 0]);
  chart($('chart-a'), { height: 220, x: [0, tEnd], y: pad({ lo: Math.min(...energies), hi: Math.max(...energies) }), xLabel: 't', yLabel: names.E,
    lines: [{ pts: heat.energy.map((q) => [q.t, q.E]), color: 'var(--c-fem)' }],
    dots: [{ x: d.times[state.k], y: heat.energy[state.k].E, color: 'var(--c-fem)', r: 5, title: `${names.E} = ${fmt(heat.energy[state.k].E)}` }] });
  const series = [['source', 'var(--c-input)', 'source ∫Q dx', '2 3'], ['left', 'var(--c-ref)', 'entering at x = 0', ''], ['right', 'var(--c-err)', 'entering at x = L', '7 4']];
  chart($('chart-b'), { height: 220, x: [0, tEnd], y: pad({ lo: Math.min(...powers), hi: Math.max(...powers) }), xLabel: 't', yLabel: names.power,
    lines: [{ pts: [[0, 0], [tEnd, 0]], color: 'var(--c-mesh)', width: 1, dash: '3 3' },
      ...series.map(([key, color, , dash]) => ({ pts: heat.power.map((q) => [q.t, q[key]]), color, dash }))] });
  const profile = lib.data.fluxProfile(d, state.k), values = profile.flatMap((seg) => seg.q);
  /* Akı gerçekte sıfırsa (ör. t = 0'da sabit T₀) yuvarlama gürültüsü eksene yayılıp sinyal gibi görünmesin: eksen, koşunun
     en büyük ısı gücünün küçük bir payından dar olmaz. */
  const quiet = 1e-6 * (Math.max(0, ...powers.map(Math.abs)) || 1), low = Math.min(0, ...values), high = Math.max(0, ...values);
  chart($('chart-c'), { height: 220, x: [0, d.pb.L], y: pad(high - low < quiet ? { lo: -quiet / 2, hi: quiet / 2 } : { lo: low, hi: high }), xLabel: 'x', yLabel: names.flux, vlines: meshLines(d),
    lines: profile.map((seg) => ({ pts: seg.x.map((x, i) => [x, seg.q[i]]), color: 'var(--c-basis)', width: 2.2 })) });
  legend([...series.map(([, color, text]) => ({ color, text })), { color: 'var(--c-basis)', text: `flux profile at t = ${fmt(d.times[state.k])} (jumps at element ends belong to the finite element solution)` }]);

  const row = (label, value) => `<tr><td>${esc(label)}</td><td>${fmt(value)}</td></tr>`;
  const ends = lib.data.endFluxes(d, state.k);
  const endTable = ends ? `<div class="table-wrap"><table class="plain"><caption class="hint">Heat entering at the ends during the step that ends at level ${state.k} (θ-weighted)</caption><tr><th>end</th><th>condition</th><th>used in the balance</th><th>derivative k ∂T_h/∂n</th></tr>${['left', 'right'].map((side) =>
    `<tr><td>${side === 'left' ? 'x = 0' : 'x = L'}</td><td>${bcShort(d, side)}</td><td>${fmt(ends[side].consistent)}</td><td>${fmt(ends[side].direct)}</td></tr>`).join('')}</table></div>
    <p class="hint">At a prescribed-temperature end the balance uses the consistent flux from the node equation; at other ends it uses the boundary condition (at a convective end with very large h, the same condition evaluated through the node equation, which loses fewer digits). The two columns approach each other as the mesh is refined.</p>`
    : '<p class="hint">Move to a later time level to see the end fluxes of a step.</p>';
  const steady = lib.data.steady(d);
  let steadyText;
  if (steady.kind === 'unique') {
    const gap = Math.max(...steady.T.map((v, i) => Math.abs(v - d.frames[d.steps][i])));
    steadyText = `If the source and boundary data stayed as they are at t = ${fmt(tEnd)}, there would be exactly one steady state. Largest nodal difference between the computed T at t = ${fmt(tEnd)} and that steady state: ${fmt(gap)}.`;
  } else if (steady.kind === 'none') steadyText = `Neither end fixes the temperature level. With the data frozen at t = ${fmt(tEnd)} the net heat input is ${fmt(steady.net)} ≠ 0, so the steady problem has no solution: the stored energy keeps changing. The time dependent problem itself is still uniquely solvable.`;
  else if (steady.kind === 'family') {
    const gap = Math.max(...steady.T.map((v, i) => Math.abs(v - d.frames[d.steps][i])));
    steadyText = `Neither end fixes the temperature level and the net heat input at t = ${fmt(tEnd)} is zero, so the steady problem has solutions that differ by a constant; the initial energy and the heat supplied so far select the constant. No extra condition is imposed on the time dependent solution. Largest nodal difference from the steady state with the same stored energy: ${fmt(gap)}.`;
  } else steadyText = 'The steady problem could not be solved reliably for these values.';
  const oscillation = lib.data.stiffOscillation(d);
  const oscillationText = oscillation ? `<ul class="warnings"><li>${oscillationNote(oscillation)} The flux profile of a single time level can therefore look wrong although the θ-weighted step values in the tables are smooth. To check, compare θ = 1 or a smaller Δt.</li></ul>` : '';
  $('details').innerHTML = oscillationText + `<div class="table-wrap"><table class="plain"><caption class="hint">Totals from t = 0 to t = ${fmt(tEnd)}</caption>
    ${row('change of stored energy E(t_end) − E(0)', totals.change)}${row('supplied by the source', totals.source)}${row('entered at x = 0', totals.left)}${row('entered at x = L', totals.right)}${row('balance residual (change − supplied)', totals.residual)}${row('largest relative residual of one step', totals.relative)}</table></div>
    <p class="hint">The residual is an algebraic consistency check of the computed numbers (rounding level is expected). It says nothing about the discretization error.</p>
    ${endTable}<h4>Steady state for the final data</h4><p class="read">${steadyText}</p>`;
}

/* ---------- 3d. KEŞİF ---------- */
const VARIANT_STYLE = [['var(--c-ref)', ''], ['var(--c-fem)', '8 4'], ['var(--c-basis)', '2 3'], ['var(--c-err)', '10 3 2 3']];
function drawExplore(d) {
  const list = lib.data.comparisons(d);
  if (!list.some((c) => c.id === state.compare)) state.compare = list[0].id;
  $('compare').innerHTML = list.map((c) => `<option value="${c.id}" ${c.id === state.compare ? 'selected' : ''}>${esc(c.name)}</option>`).join('');
  $('run-compare').disabled = state.compareBusy || state.stale;
  $('run-compare').textContent = state.compareBusy ? 'Computing…' : 'Run comparison';
  const result = state.comparison;
  if (!result || result.version !== state.version || result.id !== state.compare) {
    $('details').innerHTML = `<p class="read">${esc(list.find((c) => c.id === state.compare).note)} Press “Run comparison” to compute it.</p>`;
    return;
  }
  const good = result.variants.filter((v) => v.ok && Number.isFinite(v.difference));
  const shown = good.filter((v) => !v.unstable);
  const all = shown.flatMap((v) => [v.min, v.max]);
  const style = (v) => VARIANT_STYLE[result.variants.indexOf(v) % VARIANT_STYLE.length];
  chart($('chart-a'), { height: 320, x: [0, d.pb.L], y: pad({ lo: Math.min(...all), hi: Math.max(...all) }), xLabel: 'x', yLabel: `T_h(x, t = ${fmt(d.times[d.steps])})`, vlines: meshLines(d),
    lines: shown.map((v) => ({ pts: v.points, color: style(v)[0], dash: style(v)[1], width: v.base ? 3 : 1.8 })) });
  $('legend').innerHTML = shown.map((v) => `<span><i style="border-color:${style(v)[0]};border-top-style:${style(v)[1] ? 'dashed' : 'solid'}"></i>${esc(v.label)}${v.base ? ' (your run)' : ''}</span>`).join('');
  $('details').innerHTML = `<p class="read">${esc(result.note)}</p><div class="table-wrap"><table class="plain"><tr><th>setting</th><th>min T</th><th>max T</th><th>max |difference| from your run</th><th>${esc(energyNames(d).E)} at t end</th><th>heat in at x = 0</th><th>heat in at x = L</th><th>source</th></tr>${result.variants.map((v) => {
    if (!v.ok) return `<tr><td>${esc(v.label)}</td><td colspan="7">not computed: ${esc(v.reason)}</td></tr>`;
    if (v.unstable) return `<tr><td>${esc(v.label)}</td><td colspan="7">unstable: Δt is above the limit Δt_cr = ${fmt(v.dtCritical)}; the values (largest |T| = ${fmt(Math.max(Math.abs(v.min), Math.abs(v.max)))}) are not drawn</td></tr>`;
    return `<tr><td>${esc(v.label)}${v.base ? ' (your run)' : ''}</td><td>${fmt(v.min)}</td><td>${fmt(v.max)}</td><td>${v.base ? '—' : fmt(v.difference)}</td><td>${fmt(v.energy)}</td><td>${fmt(v.totals.left)}</td><td>${fmt(v.totals.right)}</td><td>${fmt(v.totals.source)}</td></tr>`;
  }).join('')}</table></div><p class="hint">Curves are the finite element interpolation at the final time.</p>`;
}
function runCompare() {
  const d = state.data, version = state.version, id = state.compare;
  state.compareBusy = true;
  render();
  setTimeout(() => {
    try { const result = lib.data.explore(d, id); if (state.version === version) state.comparison = { ...result, version }; }
    catch (e) { $('error').textContent = e.message; }
    state.compareBusy = false;
    render();
  }, 30);
}

/* ---------- 3e. ÇÖZÜM KÂĞIDI ----------
   Statik sayfadaki yol ile aynıdır: sunucu (fem_sheet.py → transient_sheet.py) metni üretir, MathJax dizer; .tex aynı
   metinden, PDF sunucuda aynı GİRDİDEN yeniden üretilen .tex'ten derlenir (istemci LaTeX göndermez). */
const SERVER_HINT = 'The solution sheet needs the server: run "python3 server.py" in the project folder and open http://localhost:8000/transient.html.';
/* Hata analizi yapılmışsa sayıları kâğıda gider; yapılmamışsa kâğıt yakınsama bölümünün neden boş olduğunu yazar. */
const analysisReady = () => !!state.report && !state.report.failure;
const sheetPayload = () => ({ module: 'transient', form: state.form, exact: state.exactText, step: state.sheetStep, ...lib.data.sheetExtras(state.data, state.report) });
async function postJSON(path, payload) {
  try { return await fetch(path, { method: 'POST', headers: { 'Content-Type': 'application/json' }, body: JSON.stringify(payload) }); }
  catch { throw new Error(SERVER_HINT); }
}
function download(blob, filename) {
  const url = URL.createObjectURL(blob);
  Object.assign(document.createElement('a'), { href: url, download: filename }).click();
  URL.revokeObjectURL(url);
}
function renderMathText(container, text) {
  container.replaceChildren();
  for (const block of text.trim().split(/\n\s*\n/)) {
    const heading = block.match(/^#+\s+(.*)/), element = document.createElement(heading ? 'h4' : 'p');
    element.textContent = heading ? heading[1] : block;
    container.append(element);
  }
  const ready = window.MathJax?.startup?.promise;                        // MathJax yüklenemediyse ham LaTeX görünür kalır
  return ready ? ready.then(() => window.MathJax.typesetPromise([container])).catch(() => {}) : Promise.resolve();
}
function sheetCheckHtml(d, sheet) {
  const check = lib.data.sheetCheck(d, sheet);
  return `Cross-check (browser ↔ Python solution):<ul class="check-list">${check.map((item) => `<li class="${item.ok === false ? 'bad' : ''}">${item.ok === false ? '✗' : item.ok ? '✓' : '·'} ${esc(item.text)}</li>`).join('')}</ul>`;
}
function drawSheet(d) {
  const current = state.sheet && state.sheet.version === state.version && state.sheet.step === state.sheetStep
    && state.sheet.analysed === analysisReady();
  $('sheet-step').max = d.steps - 1;
  if (document.activeElement !== $('sheet-step')) $('sheet-step').value = state.sheetStep;
  $('sheet-generate').disabled = state.sheetBusy || state.stale;
  $('sheet-generate').textContent = state.sheetBusy ? 'Computing…' : 'Generate solution sheet';
  $('sheet-tex').disabled = !current;
  $('sheet-pdf').disabled = !current || state.sheetBusy;
  const old = state.sheet && state.sheet.version === state.version && !current;
  $('sheet-status').textContent = state.sheetBusy ? 'Computing on the server (exact element integrals and an independent time march; long runs take longer)…'
    : state.sheetError || (state.stale ? 'The inputs changed after this run: run the simulation again first.' : old ? (state.sheet.step !== state.sheetStep ? 'The sheet below was made for another step; generate it again.' : 'The error analysis was run after this sheet was made; generate it again to include it.')
      : analysisReady() ? '' : 'To include error estimates and convergence tables, run the Error analysis before generating the sheet.');
  const visible = !!state.sheet && state.sheet.version === state.version;
  $('derivation').hidden = !visible;
  $('sheet-check').hidden = !visible;
}
async function generateSheet() {
  const version = state.version, step = state.sheetStep, d = state.data;
  /* İstek, kâğıt ve PDF AYNI nesneden gider: kâğıt üretilirken biten bir analiz PDF'i ekrandaki metinden ayıramaz. */
  const payload = sheetPayload(), analysed = analysisReady();
  state.sheetBusy = true; state.sheetError = '';
  render();
  try {
    const response = await postJSON('api/sheet', payload);
    const result = await response.json().catch(() => ({ error: SERVER_HINT }));
    if (!response.ok) throw new Error(result.error || 'The solution sheet could not be generated.');
    if (state.version === version) {
      state.sheet = { ...result, version, step, payload, analysed };
      $('sheet-check').innerHTML = sheetCheckHtml(d, result);
      await renderMathText($('derivation'), result.text);
    }
  } catch (e) { state.sheetError = e.message; }
  state.sheetBusy = false;
  render();
}
async function downloadPdf() {
  state.sheetBusy = true; state.sheetError = '';
  render();
  try {
    const response = await postJSON('api/pdf', state.sheet.payload);
    if (!response.ok) throw new Error((await response.json().catch(() => ({}))).error || 'The PDF could not be generated.');
    download(await response.blob(), 'fem-lab-transient-solution.pdf');
  } catch (e) {
    /* pdflatex yoksa statik sayfadaki gibi tarayıcının yazdır → "PDF olarak kaydet" yolu açılır. */
    state.sheetError = `${e.message} Use the browser’s print dialog and choose “Save as PDF”.`;
    window.print();
  }
  state.sheetBusy = false;
  render();
}

/* ---------- 3b. HATA VE YAKINSAMA (Faz 4) ----------
   Bütün sayılar transient_error.js'ten gelir. Burada yalnız adlandırma ve gösterim vardır; "gerçek hata" sözü yalnız tür
   'exact' iken kullanılır. Güvenilir olmayan değerler sayı gibi sunulmaz: işaretlenir ve grafiğe konmaz. */
const NORM_NAMES = { l2: 'L² norm', h1: 'H¹ seminorm', max: 'maximum (sampled)' };
const sci = (v) => (v === 0 ? '0' : v.toExponential(2));
const FLAG = { rounding: '<sup title="at rounding level">r</sup>', reference: '<sup title="estimated reference uncertainty exceeds 2 % of this value">†</sup>', ok: '' };
const cell = (part, key) => (part ? `${part.status[key] === 'rounding' ? `≲ ${sci(part.errors[key])}` : sci(part.errors[key])}${FLAG[part.status[key]]}` : '—');
const rateText = (r) => (r === null || r === undefined ? '—' : r.toFixed(2));
/* Logaritmik eksen: değerler log10 olarak çizilir, etiketler 10^k ya da gerçek değerlerdir. Pozitif olmayan nokta çizilmez. */
const decades = (lo, hi) => {
  const out = [], step = Math.max(1, Math.ceil((hi - lo) / 6)), mantissas = hi - lo < 2.5 ? [1, 2, 5] : [1];
  for (let k = Math.floor(lo); k <= Math.floor(hi); k += step) for (const m of mantissas) {
    const v = k + Math.log10(m);
    if (v >= lo && v <= hi) out.push({ v, label: `${m}e${k}` });
  }
  return out;
};
function logRange(values) {
  let lo = Math.min(...values), hi = Math.max(...values);
  if (hi - lo < 1) { const c = (hi + lo) / 2; lo = c - 0.6; hi = c + 0.6; }
  return [lo - 0.15, hi + 0.15];
}
function convergenceChart(host, study, key, xName, title) {
  const good = study.available ? study.points.filter((q) => q.status?.[key] === 'ok') : [];
  if (good.length < 2) { chart(host, null); return; }
  const pts = good.map((q) => [Math.log10(q.size), Math.log10(q.errors[key])]);
  const order = study.theory[key], [ax, ay] = pts[pts.length - 1], first = pts[0][0];
  const guide = [[ax, ay], [first, ay + order * (first - ax)]];
  const xs = pts.map((q) => q[0]), ys = [...pts.map((q) => q[1]), guide[1][1]];
  const span = Math.max(...xs) - Math.min(...xs);
  chart(host, {
    height: 250, x: [Math.min(...xs) - 0.08 * span, Math.max(...xs) + 0.08 * span], y: logRange(ys), yLabel: `${title}: ${NORM_NAMES[key]} (log)`, xLabel: `${xName} (log)`,
    xTicks: good.map((q, i) => ({ v: pts[i][0], label: fmt(q.size) })), yTicks: decades(...logRange(ys)),
    lines: [...(study.applicability.applicable ? [{ pts: guide, color: 'var(--c-mesh)', width: 1.4, dash: '6 4' }] : []), { pts, color: 'var(--c-fem)', width: 2.2 }],
    dots: good.map((q, i) => ({ x: pts[i][0], y: pts[i][1], color: 'var(--c-fem)', title: `${xName} = ${fmt(q.size)}: ${sci(q.errors[key])}` }))
  });
}
function historyErrorChart(host, run, key) {
  const pts = (run.history || []).filter((q) => q[key] > run.floor[key]).map((q) => [q.t, Math.log10(q[key])]);
  if (pts.length < 2) { chart(host, null); return; }
  const range = logRange(pts.map((q) => q[1]));
  chart(host, { height: 220, x: [0, run.t], y: range, yTicks: decades(...range), xLabel: 't',
    yLabel: `${run.kind === 'exact' ? 'error against the exact solution' : 'estimated error (against refined reference)'}, ${NORM_NAMES[key]} (log)`,
    lines: [{ pts, color: 'var(--c-fem)', width: 2 }] });
}
/* Gözlenen hızın düz yazısı: kuramsal hız yalnız koşullar denetlenebildiği ölçüde karşılaştırılır; "uyuyor" diye hüküm
   verilmez, sayı ve koşullar yan yana yazılır. */
function reading(study, key, what) {
  const n = study.norms[key], theory = study.theory[key];
  if (!study.applicability.applicable) return `${what}: ${n.observed === null ? 'no rate can be computed' : `last observed rate ${n.observed.toFixed(2)}`}. No theoretical order is claimed here: ${study.applicability.notes.join(' ')} The solution is then not smooth at t = 0.`;
  if (n.observed === null) return `${what}: no observed rate. Too few values are above rounding level and pass the reference acceptance criterion.`;
  return `${what}: last observed rate ${n.observed.toFixed(2)}; theory for a smooth solution gives ${theory}. ${n.settled ? 'The last two rates agree to within 0.1.' : 'The rates have not settled (or fewer than two are available), so the study may not yet be in the asymptotic range.'}`;
}
function convergenceTable(study, key, sizeName, countName, countOf) {
  const rates = study.norms[key].rates, extra = study.points.some((q) => q.total);
  return `<div class="table-wrap"><table class="plain"><tr><th>${countName}</th><th>${sizeName}</th><th>${key === 'h1' ? 'H¹ error' : key === 'l2' ? 'L² error' : 'max error'}</th><th>observed rate</th>${study.points[0].stiffness !== undefined ? '<th>Δt·λ_max</th>' : ''}${extra ? '<th>total error vs exact</th>' : ''}</tr>${study.points.map((q, i) =>
    `<tr><td>${countOf(q)}</td><td>${fmt(q.size)}</td><td>${q.unstable ? 'unstable Δt' : cell(q, key)}</td><td>${i ? rateText(rates[i - 1]) : ''}</td>${q.stiffness !== undefined ? `<td>${fmt(q.stiffness)}</td>` : ''}${extra ? `<td>${q.total ? sci(q.total[key]) : '—'}</td>` : ''}</tr>`).join('')}</table></div>`;
}
/* ---------- A. Hatanın nereden geldiği (Faz 5) ---------- */
const PART_STYLE = { total: { color: 'var(--c-fem)', text: 'total error e', width: 2.6 }, time: { color: 'var(--c-ref)', text: 'time part e_t', width: 1.8, dash: '7 4' }, space: { color: 'var(--c-basis)', text: 'space part e_s', width: 1.8, dash: '2 3' } };
const splitNorm = (key) => (key === 'h1' ? 'h1' : 'l2');
function splitHtml(run, key) {
  const norm = splitNorm(key), status = lib.error.splitStatus(run, norm);
  let s = `<h4>Where does the error come from?</h4>
    <p class="read">At every point, <strong>e = e<sub>t</sub> + e<sub>s</sub></strong> exactly: e<sub>t</sub> = computed solution − time-refined solution on the same mesh, e<sub>s</sub> = time-refined solution − ${run.kind === 'exact' ? 'your exact solution' : 'the refined numerical reference'}. Reading e<sub>t</sub> as "time error" and e<sub>s</sub> as "space error" assumes that the time-refined solution is close to the solution that is exact in time. This split is a choice: separating at fixed Δt first would give different parts.${run.kind === 'exact' ? '' : ' All three curves are estimates, because the target is a numerical reference.'}</p>`;
  if (!status.show) return s + `<p class="read">${esc(status.reason)}</p>`;
  const q = lib.error.decompose(run.fields, run.t)[norm], name = norm === 'h1' ? 'H¹ seminorm' : 'L² norm';
  s += `<p class="toolbar">${Object.entries(PART_STYLE).map(([k, st]) => `<label><input type="checkbox" data-curve="${k}" ${state.curves[k] ? 'checked' : ''}> <span style="border-top:3px ${st.dash ? 'dashed' : 'solid'} ${st.color};display:inline-block;width:18px;vertical-align:middle"></span> ${st.text}</label>`).join('')}</p>
    <div class="chart" id="err-split"></div>
    ${norm === 'h1' ? '<p class="read">The curves show the error values e(x). The H¹ seminorm in the table measures their slopes.</p>' : ''}
    <p class="read">Norms do not add. In the ${name} (squared quantities), with the cross term integrated on its own:</p>
    <div class="table-wrap"><table class="plain">
      <tr><td>‖e_t‖²</td><td>${sci(q.time2)}</td></tr><tr><td>‖e_s‖²</td><td>${sci(q.space2)}</td></tr><tr><td>cross term 2 (e_t, e_s)</td><td>${sci(q.cross)}</td></tr>
      <tr><td>sum of these three</td><td>${sci(q.time2 + q.space2 + q.cross)}</td></tr><tr><td>‖e‖², integrated directly</td><td>${sci(q.total2)}</td></tr></table></div>
    <p class="read">${q.cosine === null ? '' : `The cross term is ${q.cross < 0 ? '<strong>negative</strong>: the two parts partly cancel, so ‖e‖² is smaller than ‖e_t‖² + ‖e_s‖²' : q.cross > 0 ? '<strong>positive</strong>: the two parts reinforce each other, so ‖e‖² is larger than ‖e_t‖² + ‖e_s‖²' : 'zero'} (cosine of the angle between e_t and e_s: ${q.cosine.toFixed(3)}). In every case ‖e‖ ≤ ‖e_t‖ + ‖e_s‖.`}${key === 'max' ? ' The maximum norm has no such identity, only the triangle inequality; the table shows the L² norm and the curves show the pointwise values.' : ''}</p>`;
  return s;
}
function splitChart(run, key) {
  if (!$('err-split') || !lib.error.splitStatus(run, splitNorm(key)).show) return;
  const profile = lib.error.errorProfile(run.fields, run.t), shown = Object.keys(PART_STYLE).filter((k) => state.curves[k]);
  const values = profile.flatMap((seg) => ['total', 'time', 'space'].flatMap((k) => seg[k]));
  chart($('err-split'), { height: 260, x: [0, run.fields.mesh.L], y: pad({ lo: Math.min(0, ...values), hi: Math.max(0, ...values) }), xLabel: 'x',
    yLabel: `pointwise error at t = ${fmt(run.t)}${run.kind === 'exact' ? '' : ' (estimate)'}`,
    lines: [{ pts: [[0, 0], [run.fields.mesh.L, 0]], color: 'var(--c-mesh)', width: 1, opacity: 0.6 },
      ...shown.flatMap((k) => profile.map((seg) => ({ pts: seg.x.map((x, i) => [x, seg[k][i]]), color: PART_STYLE[k].color, width: PART_STYLE[k].width, dash: PART_STYLE[k].dash })))] });
}

/* ---------- C. Mertebe inceleyici ve gözlenen/kuramsal mertebe (Faz 5) ---------- */
function reliableLevels(study, key) {
  return study.available ? study.points.map((q, i) => (q.status?.[key] === 'ok' ? i : -1)).filter((i) => i >= 0) : [];
}
function rateExplorerHtml(which, study, key) {
  const usable = reliableLevels(study, key);
  if (usable.length < 2) return study.available ? '<p class="hint">Rate explorer: fewer than two values pass the acceptance criterion, so there is no pair to compare.</p>' : '';
  let pick = state.pair[which];
  if (!pick || !pick.every((i) => usable.includes(i))) pick = usable.slice(-2);
  const sizeName = which === 'space' ? 'h' : 'Δt', r = lib.error.pairRate(study.points, pick[0], pick[1], key);
  const select = (slot) => `<select data-pair="${which}:${slot}" aria-label="${which} rate level ${slot + 1}">${study.points.map((q, i) => `<option value="${i}" ${i === pick[slot] ? 'selected' : ''} ${usable.includes(i) ? '' : 'disabled'}>${sizeName} = ${fmt(q.size)}${usable.includes(i) ? '' : ' (not usable)'}</option>`).join('')}</select>`;
  const formula = r.rate === null ? esc(r.reason)
    : `r = ln(${sci(r.coarse.error)} / ${sci(r.fine.error)}) / ln(${fmt(r.coarse.size)} / ${fmt(r.fine.size)}) = <strong>${r.rate.toFixed(3)}</strong>; ${study.applicability.applicable ? `theory for a smooth solution in the asymptotic range: ${study.theory[key]}` : 'no theoretical order is claimed for these data'}`;
  return `<p class="toolbar">Rate explorer (${which}): ${select(0)} and ${select(1)}</p><p class="read">${formula}</p>`;
}
function orderHtml() {
  return `<details class="explain" data-open="orderOpen" ${state.orderOpen ? 'open' : ''}><summary>Observed order and theoretical order</summary>
    <p>The observed order r = ln(e₁/e₂) / ln(s₁/s₂) is the slope between two measured points. It equals a constant q only if the error behaves like C·s^q. In practice e = C·s^q (1 + smaller terms), so r approaches q as s decreases, and for coarse s it can lie above or below q.</p>
    <p>An observed order can differ from the theoretical one when: the sizes are not yet in the asymptotic range; the solution is less smooth than the theory assumes (smoothness is not checked); initial and boundary data disagree; terms of opposite sign partly cancel; the reference is not fine enough; or the values approach rounding level. For θ = 1/2 with large Δt·λ_max, stiff components, if the data excite them, are damped slowly.</p>
    <p>An observed order close to theory is consistent with a correct computation but does not prove it: for example, a wrongly entered problem solved correctly shows the same order.</p></details>`;
}

/* ---------- B. Ağ × Δt keşfi (Faz 5) ---------- */
const GRID_STYLE = [{ color: 'var(--c-fem)' }, { color: 'var(--c-ref)', dash: '7 4' }, { color: 'var(--c-basis)', dash: '2 3' }, { color: 'var(--c-err)', dash: '9 3 2 3' }];
function selectedCell() {
  const g = state.grid;
  if (!g?.available) return null;
  const c = state.gridCell && g.rows[state.gridCell[0]]?.cells[state.gridCell[1]] ? state.gridCell : [0, 0];
  return { r: c[0], c: c[1], row: g.rows[c[0]], cell: g.rows[c[0]].cells[c[1]] };
}
function gridHtml(key) {
  const g = state.grid;
  let s = `<h4>Refine one thing at a time</h4>
    <p class="read">Total error for several meshes (rows) and time steps (columns), with your degree p and θ. Along a row only Δt changes; along a column only the mesh.</p>`;
  if (!g) return s + `<p><button type="button" class="primary" id="explore" ${state.gridBusy || state.stale ? 'disabled' : ''}>${state.gridBusy ? 'Computing…' : 'Compute mesh × Δt exploration'}</button></p>`;
  if (g.failure) return s + `<p class="error">${esc(g.failure)}</p>`;
  if (!g.available) return s + `<p class="read">Not available: ${esc(g.reason)}</p>`;
  const pick = selectedCell(), value = (part) => (part ? cell(part, key) : '—');
  s += `${g.notes.map((n) => `<p class="read">${esc(n)}</p>`).join('')}
    <p class="hint">${g.kind === 'exact' ? 'Total errors are against your exact solution.' : `All values are estimates against the nested reference n = ${g.reference.n}, P${g.reference.p}.`} Norm: ${NORM_NAMES[key]}. Click a value or a point.</p>
    <div class="table-wrap"><table class="plain grid-table"><tr><th>mesh</th>${g.levels.map((steps) => `<th>Δt = ${fmt(g.rows[0].cells[g.levels.indexOf(steps)].dt)}</th>`).join('')}<th>space part of this mesh</th></tr>
    ${g.rows.map((row, r) => `<tr><td>n = ${row.n}</td>${row.cells.map((c, i) => `<td><button type="button" class="cell" data-cell="${r}:${i}" aria-pressed="${r === pick.r && i === pick.c}">${c.unstable ? 'unstable' : value(c.total)}</button></td>`).join('')}<td>${value(row.space)}</td></tr>`).join('')}</table></div>
    <div class="chart" id="err-grid"></div>
    <div class="legend">${g.rows.map((row, r) => `<span><i style="border-color:${GRID_STYLE[r].color};border-top-style:${GRID_STYLE[r].dash ? 'dashed' : 'solid'}"></i>n = ${row.n}</span>`).join('')}<span><i style="border-color:var(--c-mesh);border-top-style:dotted"></i>space part of the selected mesh</span></div>`;
  const { row, cell: c } = pick;
  if (c.unstable) s += `<p class="read">Selected: n = ${row.n}, Δt = ${fmt(c.dt)}. This Δt is above the stability limit for this mesh and θ, so no error is reported.</p>`;
  else {
    const ok = [c.total, c.time, row.space].every((q) => q.status[key] === 'ok');
    s += `<div class="table-wrap"><table class="plain"><tr><th>selected: n = ${row.n}, Δt = ${fmt(c.dt)}</th><th>total</th><th>time part (this mesh, this Δt)</th><th>space part (this mesh)</th></tr><tr><td>${NORM_NAMES[key]}</td><td>${value(c.total)}</td><td>${value(c.time)}</td><td>${value(row.space)}</td></tr></table></div>
      ${ok ? `<p class="read">Triangle inequality: |time − space| = ${sci(Math.abs(c.time.errors[key] - row.space.errors[key]))} ≤ total = ${sci(c.total.errors[key])} ≤ time + space = ${sci(c.time.errors[key] + row.space.errors[key])}. The time part is ${(c.time.errors[key] / row.space.errors[key]).toPrecision(3)} times the space part.</p>`
        : '<p class="read">At least one of these values is flagged or at rounding level, so they are not compared.</p>'}`;
  }
  s += `<ul class="read"><li>Along a row: |total − space part| ≤ time part. As the time part becomes small, the total approaches the space part of that mesh; refining Δt alone does not remove it. The approach need not be monotone.</li>
    <li>Along a column: |total − time part| ≤ space part. As the space part becomes small, the total approaches the time part of that mesh, which itself depends on the mesh.</li></ul>`;
  return s;
}
function gridChart(key) {
  const g = state.grid;
  if (!$('err-grid') || !g?.available) return;
  const pick = selectedCell(), lines = [], dots = [], values = [];
  g.rows.forEach((row, r) => {
    const good = row.cells.map((c, i) => ({ c, i })).filter(({ c }) => c.total && c.total.status[key] === 'ok');
    const pts = good.map(({ c }) => [Math.log10(c.dt), Math.log10(c.total.errors[key])]);
    values.push(...pts.map((q) => q[1]));
    if (pts.length > 1) lines.push({ pts, color: GRID_STYLE[r].color, width: r === pick.r ? 2.8 : 1.6, dash: GRID_STYLE[r].dash });
    good.forEach(({ i }, k) => dots.push({ x: pts[k][0], y: pts[k][1], color: GRID_STYLE[r].color, r: r === pick.r && i === pick.c ? 6.5 : 4, cell: `${r}:${i}`, title: `n = ${row.n}, Δt = ${fmt(row.cells[i].dt)}: ${sci(row.cells[i].total.errors[key])}` }));
  });
  if (values.length < 2) { chart($('err-grid'), null); return; }
  const xs = g.rows[0].cells.map((c) => Math.log10(c.dt)), span = Math.max(...xs) - Math.min(...xs);
  const x = [Math.min(...xs) - 0.08 * span, Math.max(...xs) + 0.08 * span];
  if (pick.row.space.status[key] === 'ok') {
    const level = Math.log10(pick.row.space.errors[key]);
    values.push(level);
    lines.push({ pts: [[x[0], level], [x[1], level]], color: 'var(--c-mesh)', width: 1.6, dash: '2 4' });
  }
  const range = logRange(values);
  chart($('err-grid'), { height: 280, x, y: range, yTicks: decades(...range), xTicks: g.rows[0].cells.map((c, i) => ({ v: xs[i], label: fmt(c.dt) })), xLabel: 'Δt (log)', yLabel: `total error, ${NORM_NAMES[key]} (log)${g.kind === 'exact' ? '' : ', estimates'}`, lines, dots });
}
function explore() {
  const d = state.data, version = state.version, report = state.report;
  state.gridBusy = true;
  render();
  setTimeout(() => {
    let grid;
    try {
      const exact = report.run.kind === 'exact' ? report.exact : null;
      grid = lib.error.gridStudy(d.pb, exact);
    } catch (e) { grid = { failure: `The exploration failed: ${e.message}` }; }
    state.gridBusy = false;
    if (state.version === version) { state.grid = grid; state.gridCell = null; }
    render();
  }, 30);
}

/* ---------- D. Sonuçları okuma notları (Faz 5) ----------
   Kurallar transient_notes.js'tedir; burada yalnız üç parçanın (gözlem / olası açıklamalar / nasıl sınanır) gösterimi var. */
function notesHtml(r, key) {
  const norm = splitNorm(key), split = lib.error.splitStatus(r.run, norm).show ? lib.error.decompose(r.run.fields, r.run.t)[norm] : null;
  const notes = window.transientNotes.errorNotes(r, key, split), list = (items) => `<ul>${items.map((t) => `<li>${esc(t)}</li>`).join('')}</ul>`;
  return `<h4>Reading these results</h4>
    <p class="hint">Notes for the ${NORM_NAMES[key]}, triggered by facts in this report. The explanations are possibilities, not a diagnosis.</p>
    ${notes.length ? notes.map((n) => `<div class="note" data-note="${n.id}"><p>${esc(n.observation)}</p><dl><dt>Possible explanations</dt><dd>${list(n.possible)}</dd><dt>How to test</dt><dd>${list(n.test)}</dd></dl></div>`).join('')
      : '<p class="read">No note is triggered for this norm. That is not a certificate that the solution is correct.</p>'}`;
}
/* ---------- F. Küçük deney önerileri (Faz 5). Puan, sınav, hazır veri ya da otomatik doldurma yoktur. ---------- */
function tryHtml() {
  return `<h4>Try it</h4><ul class="read">
    <li><strong>Change only θ.</strong> Note the three error parts, switch θ between 1 and 1/2, run again. Before looking, decide which of e<sub>t</sub> and e<sub>s</sub> can change. Then compare the table and the curves.</li>
    <li><strong>Refine only Δt.</strong> In the mesh × Δt exploration follow one row from large to small Δt. Does the total error always decrease? Compare it with the space part of that mesh.</li>
    <li><strong>Make the data disagree.</strong> Enter an initial temperature that differs from a prescribed end value, run again and see which theoretical orders the page still claims.</li></ul>`;
}

/* ---------- E. Referans tabanlı tahmin nasıl çalışır (Faz 5) ----------
   Açık/kapalı durumu state'tedir: rapor her etkileşimde yeniden çizilir, açılan kutu kapanmasın. */
function referenceHtml() {
  return `<details class="explain" data-open="referenceOpen" ${state.referenceOpen ? 'open' : ''}><summary>How reference-based estimates work</summary>
    <p>A numerical reference w stands in for a solution w* that is not known. The page measures m = ‖v − w‖ (v: the computed solution), while the quantity you want is τ = ‖v − w*‖. The reverse triangle inequality gives <strong>|m − τ| ≤ δ</strong>, where δ = ‖w − w*‖ is the error of the reference.</p>
    <p>δ is not known. The page <strong>estimates</strong> it by η, the difference between the reference and a coarser one (or a sum of two such differences). A value is accepted if η ≤ 2 % of m. This is an <strong>acceptance criterion, not a guaranteed error bound</strong>: only if δ ≤ η also holds does it follow that |m − τ| ≤ 0.02 m, and the page does not establish δ ≤ η. That would be expected if the coarser reference had at least twice the error of the finer one, as in the asymptotic range, which is assumed and not proven.</p>
    <p>A reference computed by the same solver cannot reveal a mistake that both share, in the problem you entered or in the solver. Even with an exact solution, the time and space <em>parts</em> use a numerical time reference.</p></details>`;
}
function reportHtml(d) {
  const r = state.report, key = state.norm;
  if (r.failure) return `<p class="error">${esc(r.failure)}</p>`;
  const { run, space, time, check } = r, exact = run.kind === 'exact';
  let s = '';
  if (r.exactProblem) s += `<div class="banner estimate"><strong>Your exact solution was not used:</strong> ${esc(r.exactProblem)} The results below are estimates against numerical references.</div>`;
  s += exact
    ? `<div class="banner"><strong>True error against your exact solution.</strong> It passed the checks below at sample points; this is numerical evidence, not a proof.</div>
       <div class="table-wrap"><table class="plain"><tr><th>check</th><th>largest sampled mismatch</th><th>allowed (from numerical precision)</th></tr>${check.checks.map((c) => `<tr><td>${esc(c.name)}</td><td>${sci(c.measured)}</td><td>${sci(c.limit)}</td></tr>`).join('')}</table></div>`
    : `<div class="banner estimate"><strong>Estimates, not true errors.</strong> Your solution is compared with a refined numerical solution of the same solver${run.reference ? ` (n = ${run.reference.n}, P${run.reference.p}, ${run.reference.steps} Crank–Nicolson steps)` : ''}. Such a comparison cannot detect a mistake shared by both, for example in the problem you entered or in the solver.</div>`;
  s += `<h4>Your run at t = ${fmt(run.t)} (n = ${d.pb.n}, P${d.pb.p}, Δt = ${fmt(d.pb.dt)}, θ = ${fmt(d.pb.theta)})</h4>
    <div class="table-wrap"><table class="plain"><tr><th>measure</th><th>total ${exact ? '(true error)' : '(estimate)'}</th><th>time part (estimate)</th><th>space part ${exact ? '(of the time-refined solution)' : '(estimate)'}</th></tr>
    ${['l2', 'h1', 'max'].map((k) => `<tr><td>${NORM_NAMES[k]}</td><td>${cell(run.total, k)}</td><td>${cell(run.time, k)}</td><td>${cell(run.space, k)}</td></tr>`).join('')}
    <tr><td>largest error at the nodes</td><td>${run.total ? sci(run.total.errors.nodal) : '—'}</td><td>${run.time ? sci(run.time.errors.nodal) : '—'}</td><td>${run.space ? sci(run.space.errors.nodal) : '—'}</td></tr></table></div>
    <p class="hint">† the <em>estimated</em> uncertainty of the reference exceeds 2 % of this value · r at rounding level · a dash means not available. A value without † passed this acceptance criterion; that does <strong>not</strong> guarantee that it is within 2 % of the true error.</p>
    ${referenceHtml()}
    ${run.notes.length ? `<ul class="warnings">${run.notes.map((n) => `<li>${esc(n)}</li>`).join('')}</ul>` : ''}
    <div class="chart" id="err-history"></div>
    <ul class="read">
      <li><strong>L²</strong> measures the error of the temperature itself, integrated over the whole rod; <strong>H¹ seminorm</strong> measures the error of its gradient ∂T/∂x (the heat flux up to α). The <strong>maximum</strong> is taken over sample points, so it can be slightly below the true maximum. Nodal values are often much more accurate than the curve between them, so a small nodal error alone says little.</li>
      <li><strong>Time part</strong>: difference from the solution on the same mesh with ${run.time ? run.time.steps : 'many'} Crank–Nicolson steps, so the spatial error cancels. <strong>Space part</strong>: what remains with that fine time stepping. The total error is the sum of the two error <em>functions</em>, not of their norms: only total ≤ time + space holds, and the two can partly cancel.</li>
    </ul>`;
  s += splitHtml(run, key);
  s += `<h4>Spatial convergence (h-refinement, P${d.pb.p})</h4>`;
  if (!space.available) s += `<p class="read">Not available: ${esc(space.reason)}</p>`;
  else s += `<p class="read">Time is advanced with ${space.timeSteps} Crank–Nicolson steps on every mesh to keep the time error small. Its size is estimated on the finest mesh only, and that estimate enters the 2 % criterion at every mesh. ${space.kind === 'exact' ? 'Errors are against your exact solution.' : `Values are estimates against the nested reference n = ${space.reference.n}, P${space.reference.p}.`} Your θ and Δt are not used here.</p>
      ${convergenceTable(space, key, 'h', 'elements n', (q) => q.n)}<div class="chart" id="err-space"></div><p class="read">${esc(reading(space, key, 'Space'))}</p>${rateExplorerHtml('space', space, key)}`;
  s += `<h4>Temporal convergence (Δt-refinement, θ = ${fmt(d.pb.theta)})</h4>
    <p class="read">Mesh and θ are yours. Each value is the difference from the same mesh advanced with ${time.referenceSteps} Crank–Nicolson steps: it contains time error only, not the spatial error.${exact ? ' The last column shows the total error against your exact solution. As Δt decreases it approaches the spatial error of this mesh instead of zero; if the time and spatial errors have opposite signs, the total error can even grow while Δt is refined. That is cancellation, not a loss of accuracy of the time scheme.' : ''}</p>
    ${time.notes.map((n) => `<p class="read">${esc(n)}</p>`).join('')}
    ${convergenceTable(time, key, 'Δt', 'time steps', (q) => q.steps)}<div class="chart" id="err-time"></div><p class="read">${esc(reading(time, key, 'Time'))}</p>${rateExplorerHtml('time', time, key)}
    ${orderHtml()}
    <p class="hint">In the convergence plots the solid line is measured; the dashed line has the slope of the theoretical order and is drawn only when that order is claimed.</p>
    <h4>Assumptions behind the theoretical orders</h4>
    <ul class="read"><li>Smooth solution up to t = 0: smooth T₀ and boundary data that agree with each other. Only the agreement at the ends can be checked automatically; smoothness is your assumption.</li>
      <li>Space (uniform meshes, jumps of α at element ends): order p + 1 in L² and maximum norm, p in the H¹ seminorm. No order is claimed for nodal errors.</li>
      <li>Time: order 2 for θ = 1/2, order 1 otherwise, for the semi-discrete system on the fixed mesh. The order shows only when Δt is small enough; large Δt·λ_max (stiff components) can delay it, especially for θ = 1/2.</li></ul>`;
  s += gridHtml(key);
  s += notesHtml(r, key);
  s += tryHtml();
  return s;
}
function drawError(d) {
  const r = state.report;
  if (!r) {
    $('details').innerHTML = `<p class="read">The analysis runs the solver several more times (refined meshes and time steps) and measures the differences. ${state.exactText ? 'Your exact solution will be checked first.' : 'No exact solution was entered, so errors will be estimates against refined numerical references.'}</p>
      <p><button type="button" class="primary" id="analyse" ${state.reportBusy || state.stale ? 'disabled' : ''}>${state.reportBusy ? 'Computing…' : 'Run error analysis'}</button></p>`;
    return;
  }
  $('details').innerHTML = reportHtml(d);
  if (r.failure) return;
  historyErrorChart($('err-history'), r.run, state.norm);
  splitChart(r.run, state.norm);
  gridChart(state.norm);
  if ($('err-space')) convergenceChart($('err-space'), r.space, state.norm, 'h', 'spatial study');
  convergenceChart($('err-time'), r.time, state.norm, 'Δt', 'time study');
}
/* Analiz istekle çalışır (birkaç saniye sürebilir). Tam çözüm denetimden geçmezse KULLANILMAZ ve bu açıkça yazılır. */
function analyse() {
  const d = state.data, version = state.version;
  state.reportBusy = true;
  render();
  setTimeout(() => {
    let report;
    try {
      let exact = null, check = null, exactProblem = '';
      if (state.exactText) {
        try {
          const candidate = lib.error.timeExpression(state.exactText);
          check = lib.error.verifyExact(d.pb, candidate, d.times[d.steps]);
          if (check.ok) exact = candidate; else exactProblem = check.reason;
        } catch (e) { exactProblem = e.message; }
      }
      report = { exact, check, exactProblem, run: lib.error.runError(d.pb, d.result, exact), space: lib.error.spatialStudy(d.pb, exact), time: lib.error.temporalStudy(d.pb, exact) };
    } catch (e) { report = { failure: `The error analysis failed: ${e.message}` }; }
    state.reportBusy = false;
    if (state.version === version) { state.report = report; state.grid = null; state.gridCell = null; state.pair = { space: null, time: null }; }
    render();
  }, 30);
}

/* ---------- 4. ÇİZİM DÖNGÜSÜ ---------- */
function applyTheme() {
  if (state.theme === 'auto') document.documentElement.removeAttribute('data-theme'); else document.documentElement.setAttribute('data-theme', state.theme);
  document.querySelectorAll('[data-theme-choice]').forEach((b) => b.setAttribute('aria-checked', String(b.dataset.themeChoice === state.theme)));
}
function renderForm() {
  const model = $('f-model').value;
  for (const el of document.querySelectorAll('[data-model]')) el.hidden = el.dataset.model !== model;
  $('equation').textContent = model === 'material' ? 'ρc_p ∂T/∂t = ∂/∂x(k ∂T/∂x) + Q' : '∂T/∂t = ∂/∂x(α ∂T/∂x) + Q/(ρc_p)';
  $('theta-custom-row').hidden = $('f-theta').value !== 'custom';
  /* α biçiminde fiziksel Q, q, h ρc_p'ye bölünür; bu verilerden biri varsa ρc_p istenir. */
  let physical = $('f-source').value.trim() !== '';
  for (const side of ['left', 'right']) {
    const type = $(`f-${side}-type`).value;
    $(`${side}-h-row`).hidden = type !== 'convection';
    $(`${side}-value-row`).hidden = !(type === 'convection' || type === 'dirichlet' || type === 'flux');
    $(`${side}-value-label`).textContent = type === 'convection' ? 'T∞(t)' : type === 'flux' ? 'q(t) in' : 'T(t)';
    $(`${side}-help`).textContent = BOUNDARY_HELP[type] || 'Choose what happens at this end.';
    physical = physical || type === 'convection' || type === 'flux';
  }
  $('rhocp-row').hidden = !(model === 'diffusivity' && physical);
}
const BOUNDARY_HELP = {
  dirichlet: 'The temperature of this end is T(t). The heat needed to hold it is computed.',
  flux: 'Heat flux q(t) = k ∂T/∂n through this end; positive heats the rod, negative cools it.',
  convection: 'Exchange with surroundings: −k ∂T/∂n = h (T − T∞). Heat enters when T∞(t) is above the end temperature.',
  insulated: 'No heat crosses this end (q = 0).'
};

function render() {
  applyTheme();
  renderForm();
  const d = state.data;
  $('empty').hidden = !!d;
  $('viewer').hidden = !d;
  if (!d) return;
  const stage = STAGES[state.stage];
  $('stale').hidden = !state.stale;
  $('stage-body').classList.toggle('outdated', state.stale);
  $('stages').innerHTML = STAGES.map((s, i) => `<button type="button" data-stage="${i}" ${i === state.stage ? 'aria-current="step"' : ''}>${i + 1} · ${s.name}</button>`).join('');
  $('stage-title').textContent = stage.title;
  $('stage-text').textContent = typeof stage.text === 'function' ? stage.text(d) : stage.text;
  $('prev-stage').disabled = state.stage === 0;
  $('next-stage').disabled = state.stage === STAGES.length - 1;
  for (const el of document.querySelectorAll('[data-tool]')) el.hidden = !stage.tools.includes(el.dataset.tool);
  $('toolbar').hidden = !stage.tools.length;
  $('node').max = d.mesh.count; $('node').value = state.node; $('node-out').textContent = `${state.node} / ${d.mesh.count}`;
  $('element').max = d.mesh.n; $('element').value = state.element; $('element-out').textContent = `${state.element} / ${d.mesh.n}`;
  $('playbar').hidden = !stage.time;
  $('time').max = d.steps; $('time').value = state.k;
  $('time-out').textContent = `t = ${fmt(d.times[state.k])} · level ${state.k} / ${d.steps}`;
  $('play').textContent = state.playing ? 'Pause' : 'Play';
  $('step-back').disabled = state.k === 0;
  $('step-forward').disabled = state.k === d.steps;

  const key = `${state.version}|${stage.id}`;
  if (key !== formulaKey) {
    formulaKey = key;
    const box = $('formulas');
    box.innerHTML = stage.formulas(d).map((f) => `<div>\\[${esc(f)}\\]</div>`).join('');
    if (window.MathJax?.typesetPromise) window.MathJax.typesetPromise([box]).catch(() => {});
  }
  chart($('chart-a'), null); chart($('chart-b'), null); chart($('chart-c'), null);
  $('sheet-panel').hidden = stage.id !== 'sheet';
  $('legend').innerHTML = ''; $('details').innerHTML = ''; $('probe').textContent = '';
  $('surface').hidden = stage.id !== 'surface';
  stage.draw(d);
}

/* ---------- 5. PROBLEM KURULUMU ----------
   Katman kutuları state.layers'tan çizilir; yalnız katman SAYISI değişince yeniden kurulur (yazarken imleç kaybolmasın),
   aralık yazıları her girişte güncellenir. Bütün değerler readForm() ile tek bir form nesnesine toplanır. */
const MAX_LAYERS = 8;
const LAYER_FIELDS = [['k', 'k(x)', 'conductivity'], ['rho', 'ρ(x)', 'density'], ['cp', 'c_p(x)', 'specific heat']];
function layerBoxes() {
  const many = state.layers.length > 1;
  const box = (i, key, label, placeholder) => `<div class="row"><label for="layer-${i}-${key}">${label}</label><input type="text" id="layer-${i}-${key}" data-layer="${i}" data-key="${key}" value="${esc(state.layers[i][key])}" placeholder="${placeholder}"></div>`;
  return state.layers.map((layer, i) => {
    const last = i === state.layers.length - 1;
    const thickness = !many ? '' : last ? `<div class="row"><label>thickness</label><output id="layer-${i}-rest"></output></div>` : box(i, 'thickness', 'thickness', 'in the units of L');
    return `<div class="layer"><div class="layer-head"><span><b>${many ? `Layer ${i + 1}` : 'Whole rod'}</b> <span id="layer-${i}-range"></span></span>${many ? `<button type="button" class="ghost" data-remove-layer="${i}">remove</button>` : ''}</div>
      ${thickness}${LAYER_FIELDS.map(([key, label, placeholder]) => box(i, key, label, placeholder)).join('')}${many ? box(i, 'source', 'own Q', 'empty: Q(x, t) below') : ''}</div>`;
  }).join('');
}
function buildLayers() {
  $('layers').innerHTML = layerBoxes();
  $('add-layer').disabled = state.layers.length >= MAX_LAYERS;
}
function updateRanges(ranges, L) {
  ranges.forEach((range, i) => {
    const label = $(`layer-${i}-range`), rest = $(`layer-${i}-rest`);
    if (label) label.textContent = range.from !== null && range.to !== null ? `x = ${fmt(range.from)} … ${fmt(range.to)}` : '';
    if (rest) rest.textContent = range.from !== null && L > 0 && L > range.from ? `${fmt(Number((L - range.from).toPrecision(12)))} (rest of the rod)` : 'rest of the rod';
  });
}
/* Çubuk çizimi: katmanlar, eleman uçları, uç koşulları. Eleman ucuna düşmeyen katman sınırı kesik kalın çizgiyle ve
   yazıyla gösterilir. Yalnız girilen veriden çizilir; eksik veride boş kalır. */
function rodSvg(form, ranges) {
  const L = Number(form.L), n = Number(form.n);
  if (!(L > 0)) return '';
  const W = 270, x0 = 8, x1 = W - 8, X = (v) => x0 + (x1 - x0) * v / L, material = form.model === 'material';
  const drawn = material ? ranges : [{ from: 0, to: L }];
  /* Eleman ucuna düşmeyen sınır burada belirlenir (başka bir hata önce bildirilse de çizim doğru kalsın). */
  const onNode = (v) => { const at = v * n / L; return Math.abs(at - Math.round(at)) <= 1e-9 * Math.max(1, at); };
  const fits = !(Number.isInteger(n) && n >= 1) || drawn.slice(0, -1).every((r) => r.to === null || onNode(r.to));
  let s = `<svg viewBox="0 0 ${W} ${fits ? 74 : 87}" role="img" aria-label="rod with material layers, elements and boundary conditions">`;
  drawn.forEach((r, i) => {
    if (r.from === null || r.to === null) return;
    s += `<rect x="${X(r.from)}" y="22" width="${X(r.to) - X(r.from)}" height="22" style="fill:var(--c-mesh)" opacity="${i % 2 ? 0.45 : 0.22}"/>`;
    if (drawn.length > 1) s += `<text x="${(X(r.from) + X(r.to)) / 2}" y="37" text-anchor="middle">${i + 1}</text>`;
  });
  if (Number.isInteger(n) && n >= 1 && n <= 64) for (let e = 0; e <= n; e++) s += `<line x1="${X(e * L / n)}" x2="${X(e * L / n)}" y1="44" y2="50" style="stroke:var(--ink-2)"/>`;
  drawn.slice(0, -1).forEach((r) => {
    if (r.to === null) return;
    const ok = onNode(r.to);
    s += `<line x1="${X(r.to)}" x2="${X(r.to)}" y1="16" y2="52" style="stroke:var(${ok ? '--ink' : '--c-fem'})" stroke-width="${ok ? 1.5 : 2.5}" ${ok ? '' : 'stroke-dasharray="4 2"'}/>`;
  });
  const short = { dirichlet: 'T set', flux: 'flux', convection: 'convection', insulated: 'insulated', '': '?' };
  s += `<text x="${x0}" y="11">x=0: ${short[form.left.type]}</text><text x="${x1}" y="11" text-anchor="end">x=L: ${short[form.right.type]}</text>`;
  s += `<text x="${x0}" y="66">${Number.isInteger(n) && n >= 1 && n <= 64 ? `${n} element${n > 1 ? 's' : ''}, P${esc(form.p)}` : ''}</text><text x="${x1}" y="66" text-anchor="end">L = ${fmt(L)}</text>`;
  if (!fits) s += `<text x="${x0}" y="81">dashed: layer boundary inside an element</text>`;
  return s + '</svg>';
}
/* Hata mesajının hangi kutuya ait olduğu: mesajlar alan adıyla başlar. Bulunamazsa hiçbir kutu işaretlenmez. */
function fieldOf(message) {
  const layer = message.match(/^Layer (\d+) (thickness|k\(x\)|ρ\(x\)|c_p\(x\)|heat source)/);
  if (layer) return `layer-${layer[1] - 1}-${{ thickness: 'thickness', 'k(x)': 'k', 'ρ(x)': 'rho', 'c_p(x)': 'cp', 'heat source': 'source' }[layer[2]]}`;
  const table = [['Length', 'f-L'], ['L must', 'f-L'], ['k(x)', 'layer-0-k'], ['ρ(x)', 'layer-0-rho'], ['c_p(x)', 'layer-0-cp'], ['α', 'f-alpha'], ['ρc_p:', 'f-rhoCp'], ['Heat source', 'f-source'],
    ['Elements', 'f-n-number'], ['Initial', 'f-T0'], ['Time step', 'f-dt'], ['Δt', 'f-dt'], ['Final time', 'f-tEnd'], ['The final time', 'f-tEnd'], ['θ', $('f-theta').value === 'custom' ? 'f-theta-custom' : 'f-theta']];
  for (const [side, name] of [['left', 'Left end'], ['right', 'Right end']]) if (message.startsWith(name))
    return `f-${side}-${message.startsWith(`${name}: choose`) ? 'type' : message.startsWith(`${name} h`) ? 'h' : 'value'}`;
  return table.find(([start]) => message.startsWith(start))?.[1] || null;
}
let invalidField = null;
function renderSetup() {
  const form = readForm(), L = Number(form.L), ranges = lib.data.layerRanges(state.layers, L);
  updateRanges(ranges, L);
  const result = lib.data.preview(form), status = $('setup-status');
  state.preview = result;
  $('rod').innerHTML = rodSvg(form, ranges);
  if (invalidField) $(invalidField)?.removeAttribute('aria-invalid');
  invalidField = null;
  status.className = result.ok && !result.warnings.length ? 'ready' : 'blocked';
  if (result.ok) {
    const limit = Number.isFinite(result.dtCritical) ? ` Stability limit Δt_cr = ${fmt(result.dtCritical)}.` : '';
    status.textContent = `Ready to run: ${result.nodes} nodes (${result.unknowns} unknowns), element length h = ${fmt(result.h)}, ${result.steps} time step${result.steps > 1 ? 's' : ''}.${limit}${result.warnings.length ? ` Warning: ${result.warnings.join(' ')}` : ''}`;
  } else {
    status.textContent = `Not ready: ${result.message}`;
    const untouched = !String(form.L).trim();
    if (!untouched) { invalidField = fieldOf(result.message); if (invalidField) $(invalidField)?.setAttribute('aria-invalid', 'true'); }
  }
  $('setup-fix').innerHTML = result.compatible?.length ? `<span>Use</span>${result.compatible.slice(0, 5).map((n) => `<button type="button" class="ghost" data-use-n="${n}">n = ${n}</button>`).join('')}` : '';
}
let setupTimer = null;
const scheduleSetup = () => { clearTimeout(setupTimer); setupTimer = setTimeout(() => { if (lib) renderSetup(); }, 150); };
function setElements(n) { $('f-n').value = n; $('f-n-number').value = n; }

/* ---------- 6. OYNATMA VE OLAYLAR ---------- */
function stop() { clearTimeout(timer); timer = null; state.playing = false; }
function tick() {
  clearTimeout(timer);
  if (!state.playing) return;
  timer = setTimeout(() => {
    state.k = lib.data.nextFrame(state.data, state.k);
    if (state.k >= state.data.steps) state.playing = false;
    render();
    tick();
  }, TICK_MS / state.speed);
}
function goToStage(i) {
  state.stage = Math.max(0, Math.min(STAGES.length - 1, i));
  if (!STAGES[state.stage].time) stop();
  render();
}
/* Formun TEK okunduğu yer. n sayı kutusundan okunur: yazılan geçersiz değer sürgü tarafından sessizce kırpılmasın. */
const readForm = () => ({
  model: $('f-model').value, layers: state.layers.map((layer) => ({ ...layer })), source: $('f-source').value,
  L: $('f-L').value, n: $('f-n-number').value, p: $('f-p').value, alpha: $('f-alpha').value, rhoCp: $('f-rhoCp').value,
  theta: $('f-theta').value === 'custom' ? $('f-theta-custom').value : $('f-theta').value,
  dt: $('f-dt').value, tEnd: $('f-tEnd').value, T0: $('f-T0').value,
  left: { type: $('f-left-type').value, h: $('f-left-h').value, value: $('f-left-value').value },
  right: { type: $('f-right-type').value, h: $('f-right-h').value, value: $('f-right-value').value }
});
/* Neden düğmeyle: uzun koşu birkaç saniye sürebilir; her tuş vuruşunda yeniden hesaplanmaz. Hata olursa önceki sonuç
   "eski" diye işaretli kalır, yeni problemin sonucuymuş gibi gösterilmez. */
function run(event) {
  event.preventDefault();
  stop();
  $('error').textContent = '';
  $('run').disabled = true; $('run').textContent = 'Computing…';
  setTimeout(() => {
    try {
      if (!lib) throw new Error('The solver files have not loaded yet. Open this page through server.py.');
      /* Kâğıt ve sunucu da çözücünün okuduğu aynı biçimi alır. */
      const form = lib.data.canonicalForm(readForm()), data = lib.data.simulate(form);
      const first = !state.data;
      Object.assign(state, { exactText: $('f-exact').value.trim(), report: null, reportBusy: false, grid: null, gridBusy: false, gridCell: null, pair: { space: null, time: null } });
      Object.assign(state, { form, comparison: null, picked: null, sheetError: '', sheetStep: 0 });
      Object.assign(state, { data, version: state.version + 1, stale: false, k: 0, node: Math.min(data.mesh.count, Math.floor(data.mesh.count / 2) + 1), element: 1 });
      if (first) state.stage = 0;
    } catch (e) {
      $('error').textContent = e.message;
      state.stale = !!state.data;
    }
    $('run').disabled = false; $('run').textContent = 'Run simulation';
    render();
  }, 20);
}

$('form').addEventListener('submit', run);
$('layers').addEventListener('input', (e) => { const i = e.target.dataset.layer; if (i !== undefined) state.layers[Number(i)][e.target.dataset.key] = e.target.value; });
$('layers').addEventListener('click', (e) => {
  const i = e.target.dataset?.removeLayer;
  if (i === undefined) return;
  state.layers.splice(Number(i), 1);
  buildLayers(); changed();
});
$('add-layer').addEventListener('click', () => {
  if (state.layers.length >= MAX_LAYERS) return;
  state.layers.push({ thickness: '', k: '', rho: '', cp: '', source: '' });
  buildLayers(); changed();
});
$('setup-fix').addEventListener('click', (e) => { const n = e.target.dataset?.useN; if (n !== undefined) { setElements(n); changed(); } });
$('f-n').addEventListener('input', () => { $('f-n-number').value = $('f-n').value; });
$('f-n-number').addEventListener('input', () => { const n = Number($('f-n-number').value); if (Number.isInteger(n) && n >= 1 && n <= 64) $('f-n').value = n; });
/* Girdi değişti: ekrandaki sonuç artık "eski"dir; kurulum denetimi yenilenir. */
function changed() {
  if (state.data) { state.stale = true; stop(); }
  render();
  scheduleSetup();
}
$('form').addEventListener('input', changed);
$('form').addEventListener('change', changed);
$('stages').addEventListener('click', (e) => { const b = e.target.closest('[data-stage]'); if (b) goToStage(Number(b.dataset.stage)); });
$('prev-stage').addEventListener('click', () => goToStage(state.stage - 1));
$('next-stage').addEventListener('click', () => goToStage(state.stage + 1));
$('play').addEventListener('click', () => {
  if (state.playing) { stop(); render(); return; }
  if (state.k >= state.data.steps) state.k = 0;
  state.playing = true;
  render();
  tick();
});
$('step-back').addEventListener('click', () => { stop(); state.k = Math.max(0, state.k - 1); render(); });
$('step-forward').addEventListener('click', () => { stop(); state.k = Math.min(state.data.steps, state.k + 1); render(); });
$('reset-time').addEventListener('click', () => { stop(); state.k = 0; render(); });
$('time').addEventListener('input', (e) => { stop(); state.k = Number(e.target.value); render(); });
$('speed').addEventListener('change', (e) => { state.speed = Number(e.target.value); if (state.playing) tick(); });
$('node').addEventListener('input', (e) => { state.node = Number(e.target.value); render(); });
$('element').addEventListener('input', (e) => { state.element = Number(e.target.value); render(); });
for (const [id, key] of [['show-mesh', 'showMesh'], ['show-nodes', 'showNodes'], ['show-parts', 'showParts']])
  $(id).addEventListener('change', (e) => { state[key] = e.target.checked; render(); });
$('reset-camera').addEventListener('click', () => view3d?.resetCamera());
$('camera-view').addEventListener('change', (e) => { state.camera = e.target.value; render(); });
$('compare').addEventListener('change', (e) => { state.compare = e.target.value; render(); });
$('run-compare').addEventListener('click', runCompare);
$('sheet-step').addEventListener('change', (e) => {
  const v = Number(e.target.value);
  state.sheetStep = Number.isInteger(v) ? Math.max(0, Math.min(state.data.steps - 1, v)) : 0;
  render();
});
$('sheet-generate').addEventListener('click', generateSheet);
$('sheet-tex').addEventListener('click', () => download(new Blob([state.sheet.tex], { type: 'application/x-tex' }), 'fem-lab-transient-solution.tex'));
$('sheet-pdf').addEventListener('click', downloadPdf);
$('norm').addEventListener('change', (e) => { state.norm = e.target.value; render(); });
$('stage-body').addEventListener('change', (e) => {
  if (e.target.dataset.curve) { state.curves[e.target.dataset.curve] = e.target.checked; render(); }
  if (e.target.dataset.pair) {
    const [which, slot] = e.target.dataset.pair.split(':');
    const current = [...document.querySelectorAll(`[data-pair^="${which}:"]`)].map((el) => Number(el.value));
    current[Number(slot)] = Number(e.target.value);
    state.pair[which] = current;
    render();
  }
});
/* <details> açılıp kapanınca yalnız durum güncellenir (yeniden çizim gerekmez). toggle olayı kabarcıklanmaz: yakalama kipi. */
$('stage-body').addEventListener('toggle', (e) => { const key = e.target.dataset?.open; if (key) state[key] = e.target.open; }, true);
$('stage-body').addEventListener('click', (e) => {
  if (e.target.id === 'analyse') { analyse(); return; }
  if (e.target.id === 'explore') { explore(); return; }
  const chosen = e.target.closest('[data-cell]');
  if (chosen) { state.gridCell = chosen.dataset.cell.split(':').map(Number); render(); return; }
  const node = e.target.closest('[data-node]'), element = e.target.closest('[data-element]');
  if (node) { state.node = Number(node.dataset.node); render(); }
  else if (element) { state.element = Number(element.dataset.element); render(); }
});
document.querySelectorAll('[data-theme-choice]').forEach((b) => b.addEventListener('click', () => {
  state.theme = b.dataset.themeChoice;
  try { if (state.theme === 'auto') localStorage.removeItem('fem-theme'); else localStorage.setItem('fem-theme', state.theme); } catch (e) { /* depolama kapalı olabilir */ }
  render();
}));
matchMedia('(prefers-color-scheme: dark)').addEventListener('change', render);
window.addEventListener('resize', render);

buildLayers();
render();
loadLibraries().then((loaded) => { lib = loaded; renderSetup(); }).catch((e) => { $('error').textContent = `The solver could not be loaded (${e.message}). Start server.py and open http://localhost:8000/transient.html.`; });
})();
