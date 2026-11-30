/* =====================================================================
   transient_data.js — Time Dependent sayfasının VERİ katmanı: form metni → problem → çözücü çıktısı → çizim verisi.
   Neden ayrı: hesap (transient_core.js), çizim verisi (bu dosya) ve ekran durumu (transient_ui.js, transient3d.js)
   karışmasın. DOM'a dokunmaz; tests_transient_ui.js aynı kodu node ile sınar.
   KURAL: burada yeni bir sayısal yöntem yoktur. Zaman düzeyleri yalnız çözücünün T dizileridir (zamanda ara değer
   üretilmez); uzaydaki ara noktalar yalnız FEM'in kendi tabanıyla (T_h = Σ N_j T_j) hesaplanır. Çözüm dizileri
   dondurulur: çizim kodu sayıları değiştiremez.
   BÖLÜM HARİTASI: 1. girdi · 2. benzetim · 3. uzay eğrileri · 4. zaman · 5. uzay-zaman yüzeyi · 6. sistemler
   ===================================================================== */
(function (root) {
'use strict';

const MAX_SURFACE_ROWS = 121;

/* core: index.html CORE işlevleri; solver: transientHeat(core); basis: femExtension(core) (basis_core.js). */
function transientData(core, solver, basis) {
  const { parseExpression } = core;

  /* ---------- 1. GİRDİ ---------- */

  /* Sayı alanları: boş ya da sayı olmayan metin sessizce 0 sayılmaz. Number() 1.125e-5 yazımını kabul eder. */
  function number(text, label) {
    const s = String(text ?? '').trim();
    if (s === '') throw new Error(`${label}: enter a value.`);
    const v = Number(s);
    if (!Number.isFinite(v)) throw new Error(`${label}: "${s}" is not a number.`);
    return v;
  }

  /* İfade alanları statik çözücünün güvenli ayrıştırıcısını kullanır. Ayrıştırıcı yalnız x değişkenini bilir; zaman
     ifadelerinde t sözcüğü x'e eşlenir ve kullanıcının yazdığı x REDDEDİLİR (uç değeri uzaya bağlı olamaz). */
  function expression(text, variable, label) {
    const s = String(text ?? '').trim();
    if (s === '') throw new Error(`${label}: enter an expression in ${variable} or a number.`);
    const words = s.toLowerCase().match(/[a-z]+/g) || [], other = variable === 't' ? 'x' : 't';
    if (words.includes(other)) throw new Error(`${label}: this is a function of ${variable} only, but it contains "${other}".`);
    const mapped = variable === 't' ? s.toLowerCase().replace(/[a-z]+/g, (w) => (w === 't' ? 'x' : w)) : s;
    let parsed;
    try { parsed = parseExpression(mapped); } catch (e) { throw new Error(`${label}: ${e.message}`); }
    const tex = variable === 't' ? parsed.tex.replace(/(?<![a-zA-Z\\])x(?![a-zA-Z])/g, 't') : parsed.tex;
    return { f: parsed.f, tex };
  }

  /* α: tek sayı (bütün elemanlar) ya da eleman başına virgülle ayrılmış liste (Örnek 3.6 gibi). */
  function alphaList(text, n) {
    const parts = String(text ?? '').split(',').map((s) => s.trim()).filter((s) => s !== '');
    if (!parts.length) throw new Error('α: enter a value (or one value per element, separated by commas).');
    const values = parts.map((s) => number(s, 'α'));
    if (values.length === 1) return Array(n).fill(values[0]);
    if (values.length !== n) throw new Error(`α: ${values.length} values given for ${n} elements. Enter one value or exactly ${n}.`);
    return values;
  }

  function boundary(side, spec, label) {
    if (!spec.type) throw new Error(`${label}: choose a condition type.`);
    if (spec.type === 'insulated') return { bc: { type: 'insulated' }, tex: null };
    const value = expression(spec.value, 't', spec.type === 'convection' ? `${label} T∞(t)` : `${label} T(t)`);
    const bc = { type: spec.type, value: value.f };
    if (spec.type === 'convection') bc.h = number(spec.h, `${label} h`);
    return { bc, tex: value.tex };
  }

  function buildProblem(form) {
    const n = number(form.n, 'Elements n'), p = number(form.p, 'Degree p');
    if (!(Number.isInteger(n) && n >= 1 && n <= 64)) throw new Error('Elements n: an integer in 1–64.');
    const L = number(form.L, 'Length L');
    const left = boundary('left', form.left, 'Left end'), right = boundary('right', form.right, 'Right end');
    const usesRhoCp = [left, right].some((s) => s.bc.type === 'convection');
    const T0 = expression(form.T0, 'x', 'Initial condition T₀(x)');
    const pb = {
      L, n, p, alpha: alphaList(form.alpha, n), rhoCp: usesRhoCp ? number(form.rhoCp, 'ρc_p') : 1,
      theta: number(form.theta, 'θ'), dt: number(form.dt, 'Time step Δt'), tEnd: number(form.tEnd, 'Final time'),
      T0: T0.f, left: left.bc, right: right.bc
    };
    return { pb, tex: { T0: T0.tex, left: left.tex, right: right.tex }, usesRhoCp };
  }

  /* ---------- 2. BENZETİM ---------- */

  const freezeRows = (rows) => { rows.forEach(Object.freeze); return Object.freeze(rows); };

  /* Tek hesap noktası: çözücü bir kez çalışır; bütün görünümler bu nesneyi okur. range, FEM eğrisinin (yalnız düğümlerin
     değil: P2/P3 eğrisi düğüm değerlerini aşabilir) bütün zamanlardaki en küçük ve en büyük örneğidir; eksen bütün
     karelerde sabit kalır, böylece büyüme ve sönme gözle yanıltılmaz. */
  function simulate(form) {
    const spec = buildProblem(form), result = solver.solve(spec.pb, 1);
    freezeRows(result.T); Object.freeze(result.times);
    const data = {
      spec, result, pb: spec.pb, mesh: result.mesh, times: result.times, frames: result.T, steps: result.steps,
      grid: basis.makeGrid(spec.pb.L, spec.pb.n, spec.pb.p)
    };
    data.samplesPerElement = 4 * spec.pb.p + 1;      // 4p aralık: eleman düğümleri örneklerin içindedir
    const shape = sampleShapes(spec.pb.p, data.samplesPerElement);
    let lo = Infinity, hi = -Infinity;
    for (const T of data.frames) for (const nodes of data.mesh.connectivity) for (const N of shape) {
      let v = 0;
      for (let k = 0; k < N.length; k++) v += N[k] * T[nodes[k]];
      if (v < lo) lo = v;
      if (v > hi) hi = v;
    }
    data.range = { lo, hi };
    return data;
  }

  /* ---------- 3. UZAY EĞRİLERİ ---------- */

  const referencePoints = (count) => Array.from({ length: count }, (_, s) => -1 + 2 * s / (count - 1));
  const sampleShapes = (p, count) => referencePoints(count).map((xi) => core.shapeFunctions(p, xi));

  /* T_h(x, t_k), eleman eleman: her parça yalnız o elemanın düğümlerinden hesaplanır (türev düğümde kırılabilir). */
  function curve(data, k, count = data.samplesPerElement) {
    const T = data.frames[k], { h, p } = data.mesh, shape = sampleShapes(p, count), xi = referencePoints(count);
    return data.mesh.connectivity.map((nodes, e) => ({
      element: e + 1,
      x: xi.map((t) => (e + (1 + t) / 2) * h),
      T: shape.map((N) => nodes.reduce((acc, I, a) => acc + N[a] * T[I], 0))
    }));
  }

  /* İmleçle okunan değer: çekirdeğin kendi ara değerlemesi (çizgi üzerinden yaklaşık okuma yapılmaz). */
  const valueAt = (data, k, x) => solver.valueAt(data.mesh, data.frames[k], x);

  /* N_j T_j katkıları toplamdan büyük ya da ters işaretli olabilir; eksen onları da kapsamalı ve bütün zamanlarda sabit
     kalmalıdır. Her yerel N_a'nın örnek uçları bir kez alınır, bütün kareler için T_j ile çarpılır. */
  function partsRange(data, count = 41) {
    const shape = sampleShapes(data.mesh.p, count);
    const ends = Array.from({ length: data.mesh.p + 1 }, (_, a) => [Math.min(...shape.map((N) => N[a])), Math.max(...shape.map((N) => N[a]))]);
    let lo = Math.min(0, data.range.lo), hi = Math.max(0, data.range.hi);
    for (const T of data.frames) for (const nodes of data.mesh.connectivity) nodes.forEach((I, a) => {
      for (const end of ends[a]) { const v = end * T[I]; if (v < lo) lo = v; if (v > hi) hi = v; }
    });
    return { lo, hi };
  }

  const nodalPoints = (data, k) => data.mesh.x.map((x, j) => ({ j: j + 1, x, T: data.frames[k][j] }));

  /* T_h'nin kuruluşu: basis_core.interpolate her eleman için toplamı ve N_j T_j katkılarını verir. */
  const buildUp = (data, k, count = 41) => basis.interpolate(data.grid, [...data.frames[k]], count);
  const globalShape = (data, j, count = 41) => basis.globalBasis(data.grid, j, count);

  /* Girdi fonksiyonu T₀(x) (FEM değil): başlangıçta T_h⁰ = düğüm ara değerlemesi ile farkı görülebilsin. */
  const inputInitial = (data, count = 401) =>
    Array.from({ length: count }, (_, i) => { const x = data.pb.L * i / (count - 1); return { x, T: data.pb.T0(x) }; });

  /* ---------- 4. ZAMAN ---------- */

  const nodeHistory = (data, j) => data.frames.map((T, k) => ({ t: data.times[k], T: T[j - 1] }));
  const nodalExtrema = (data) => data.frames.map((T, k) => ({ t: data.times[k], min: Math.min(...T), max: Math.max(...T) }));

  /* Oynatmada bir tıkta kaç HESAPLANMIŞ düzey ilerlenir. Uzun koşular ~160 tıkta biter; ara kare üretilmez, atlanır. */
  const playbackStride = (steps) => Math.max(1, Math.ceil(steps / 160));
  const nextFrame = (data, k) => Math.min(data.steps, k + playbackStride(data.steps));

  /* ---------- 5. UZAY-ZAMAN YÜZEYİ ---------- */

  /* Satırlar yalnız hesaplanmış zaman düzeyleridir (ilk ve son her zaman dahil). Çok adımda seyreltilir; hangi düzeylerin
     seçildiği döndürülür. Satırlar arasındaki yüzey parçaları yalnız görsel doldurmadır, hesap değildir. */
  function surface(data, maxRows = MAX_SURFACE_ROWS) {
    const rows = Math.min(maxRows, data.steps + 1);
    const levels = Array.from({ length: rows }, (_, r) => Math.round(r * data.steps / (rows - 1)));
    const perElement = 2 * data.mesh.p + 1;
    const x = [], elementColumns = [];
    const first = curve(data, 0, perElement);
    first.forEach((seg, e) => seg.x.forEach((v, s) => { if (e === 0 || s > 0) x.push(v); }));
    for (let e = 0; e <= data.mesh.n; e++) elementColumns.push(e * (perElement - 1));
    const z = levels.map((k) => curve(data, k, perElement).flatMap((seg, e) => (e === 0 ? seg.T : seg.T.slice(1))));
    return { x, levels, t: levels.map((k) => data.times[k]), z, elementColumns, subsampled: rows < data.steps + 1 };
  }

  /* Dünya koordinatları: X = uzay, Y = sıcaklık, Z = −zaman. Dönüşüm doğrusaldır ve burada (3B kodunda değil) tutulur:
     köşe yüksekliklerinin çözüm değerlerine karşılık geldiği tests_transient_ui.js'te tersine çevrilerek sınanır. */
  function surfaceGeometry(data, surf, size = { x: 10, y: 4, z: 8 }) {
    const { lo, hi } = data.range, span = hi - lo || 1, tEnd = data.times[data.steps];
    const map = {
      x: (x) => (x / data.pb.L - 0.5) * size.x,
      y: (T) => (T - lo) / span * size.y,
      z: (t) => (0.5 - t / tEnd) * size.z,
      valueOfY: (y) => y / size.y * span + lo,
      unit: (T) => (T - lo) / span
    };
    const cols = surf.x.length, positions = [], units = [], index = [];
    surf.z.forEach((row, r) => row.forEach((v, c) => { positions.push(map.x(surf.x[c]), map.y(v), map.z(surf.t[r])); units.push(map.unit(v)); }));
    for (let r = 0; r < surf.z.length - 1; r++) for (let c = 0; c < cols - 1; c++) {
      const a = r * cols + c, b = a + 1, d = a + cols, e = d + 1;
      index.push(a, b, d, b, e, d);
    }
    return { positions, units, index, cols, rows: surf.z.length, map, size };
  }

  /* ---------- 6. SİSTEMLER ---------- */

  /* k → k+1 adımının kitap biçimindeki sistemi (3.104), (3.108). Matrisler ve yük ÇÖZÜCÜNÜN işlevlerinden gelir; residual,
     çözücünün Tᵏ⁺¹'inin bu sistemi ne kadar sağladığını gösterir (ekrandaki sistemle ekrandaki sonuç tutarlı mı). */
  function stepSystemAt(data, k) {
    if (!(Number.isInteger(k) && k >= 0 && k < data.steps)) throw new Error('No time step starts at this level.');
    const { result, pb } = data, dt = pb.dt, th = pb.theta;
    const { lhs, rhs } = solver.stepMatrices(result, th, dt);
    const F0 = solver.loadVector(result, data.times[k]), F1 = solver.loadVector(result, data.times[k + 1]);
    const load = F0.map((v, i) => dt * (th * F1[i] + (1 - th) * v));
    const b = rhs.map((row, i) => row.reduce((acc, m, j) => acc + m * data.frames[k][j], 0) + load[i]);
    const A = lhs.map((row) => [...row]);
    for (const d of result.dirichlet) {
      A[d.node] = A[d.node].map((_, j) => (j === d.node ? 1 : 0));
      b[d.node] = d.value(data.times[k + 1]);
    }
    const next = data.frames[k + 1];
    let residual = 0, scale = 0;
    A.forEach((row, i) => {
      const r = row.reduce((acc, a, j) => acc + a * next[j], 0) - b[i];
      residual = Math.max(residual, Math.abs(r));
      scale = Math.max(scale, row.reduce((acc, a, j) => acc + Math.abs(a * next[j]), 0), Math.abs(b[i]));
    });
    return { k, t0: data.times[k], t1: data.times[k + 1], A, b, load, F0, F1, next, residual: scale ? residual / scale : residual };
  }

  /* Büyük matrisin ekranda gösterilecek penceresi: seçili elemanın satırlarını içeren ardışık en çok `limit` indis. */
  function matrixWindow(size, element, p, limit = 9) {
    if (size <= limit) return Array.from({ length: size }, (_, i) => i);
    const start = Math.max(0, Math.min(size - limit, (element - 1) * p - Math.floor((limit - p - 1) / 2)));
    return Array.from({ length: limit }, (_, i) => start + i);
  }

  return { buildProblem, simulate, curve, valueAt, partsRange, nodalPoints, buildUp, globalShape, inputInitial, nodeHistory, nodalExtrema,
    playbackStride, nextFrame, surface, surfaceGeometry, stepSystemAt, matrixWindow };
}

if (typeof module !== 'undefined' && module.exports) module.exports = { transientData };
else root.transientData = transientData;
})(typeof window !== 'undefined' ? window : globalThis);
