/* =====================================================================
   transient_data.js — Time Dependent sayfasının VERİ katmanı: form metni → problem → çözücü çıktısı → çizim verisi.
   Neden ayrı: hesap (transient_core.js), çizim verisi (bu dosya) ve ekran durumu (transient_ui.js, transient3d.js)
   karışmasın. DOM'a dokunmaz; tests_transient_ui.js aynı kodu node ile sınar.
   KURAL: burada yeni bir sayısal yöntem yoktur. Zaman düzeyleri yalnız çözücünün T dizileridir (zamanda ara değer
   üretilmez); uzaydaki ara noktalar yalnız FEM'in kendi tabanıyla (T_h = Σ N_j T_j) hesaplanır. Çözüm dizileri
   dondurulur: çizim kodu sayıları değiştiremez.
   BÖLÜM HARİTASI: 1. girdi (1b. katman satırları ve çalıştırmadan önce denetim: bölüm 10) · 2. benzetim · 3. uzay eğrileri · 4. zaman · 5. uzay-zaman yüzeyi · 6. sistemler · 7. ısı
   dengesi ve akı · 8. keşif karşılaştırmaları · 9. çözüm kâğıdı çapraz kontrolü
   ===================================================================== */
(function (root) {
'use strict';

const MAX_SURFACE_ROWS = 121;

/* core: index.html CORE işlevleri; solver: transientHeat(core); basis: femExtension(core) (basis_core.js). */
function transientData(core, solver, basis) {
  const { parseExpression, CONSTANTS } = core;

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

  /* Q(x,t): iki değişkenli ifade. Statik ayrıştırıcı yalnız x değişkenini bilir, sabitleri tablodan okur: t, her zaman
     değeri için o andaki sabit olarak tanımlanıp ifade yeniden ayrıştırılır (transient_error.timeExpression ile aynı yol;
     ayrıştırıcı ve güvenlik beyaz listesi değişmez). t içermeyen ifade bir kez ayrıştırılır. */
  function spaceTime(text, label) {
    const s = String(text ?? '').trim(), words = s.toLowerCase().match(/[a-z]+/g) || [];
    const parseAt = (t) => {
      CONSTANTS.t = [t, 't'];
      try { return parseExpression(s); }
      catch (e) { throw new Error(`${label}: ${e.message}`); }
      finally { delete CONSTANTS.t; }
    };
    const first = parseAt(0);
    if (!words.includes('t')) return { f: (x) => first.f(x), tex: first.tex, timeDependent: false };
    let time = NaN, g = null;
    return { f: (x, t) => { if (t !== time) { g = parseAt(t).f; time = t; } return g(x); }, tex: first.tex, timeDependent: true };
  }

  /* Katmana göre alan: tek ifade bütün katmanlar için, ya da katman başına ';' ile ayrılmış bir ifade (ifadelerde ';'
     ve ondalık ayracı olarak ',' kullanılmaz). Sayı tutmazsa tahmin yürütülmez. */
  function perLayer(text, count, label) {
    const parts = String(text ?? '').split(';').map((v) => v.trim());
    if (parts.length !== 1 && parts.length !== count)
      throw new Error(`${label}: ${parts.length} expressions given for ${count} material layer${count > 1 ? 's' : ''}. Give one, or one per layer separated by ";".`);
    return Array.from({ length: count }, (_, i) => parts[parts.length === 1 ? 0 : i]);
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

  /* Malzeme katmanları. interfaces: (0, L) içinde artan konumlar (boş: tek malzeme). */
  function materialLayers(form, L) {
    const positions = String(form.interfaces ?? '').split(',').map((v) => v.trim()).filter((v) => v !== '').map((v) => number(v, 'Interfaces'));
    if (!positions.every((v, i) => v > (i ? positions[i - 1] : 0) && v < L)) throw new Error('Interfaces: give increasing positions strictly inside (0, L), separated by commas.');
    const count = positions.length + 1;
    const fields = [['k', 'k(x)'], ['rho', 'ρ(x)'], ['cp', 'c_p(x)']].map(([key, label]) => {
      const parts = perLayer(form[key], count, label);
      return [key, parts.map((text) => ({ ...expression(text, 'x', label), constant: !(text.toLowerCase().match(/[a-z]+/g) || []).includes('x') }))];
    });
    const parsed = Object.fromEntries(fields);
    const layers = Array.from({ length: count }, (_, i) => ({
      to: i < positions.length ? positions[i] : L,
      k: parsed.k[i].f, rho: parsed.rho[i].f, cp: parsed.cp[i].f,
      constant: ['k', 'rho', 'cp'].every((key) => parsed[key][i].constant)
    }));
    const tex = layers.map((layer, i) => ({ from: i ? positions[i - 1] : 0, to: layer.to, k: parsed.k[i].tex, rho: parsed.rho[i].tex, cp: parsed.cp[i].tex }));
    return { layers, tex };
  }

  /* Kaynak Q(x,t); boş: kaynak yok. Katman başına ifade verildiyse x'in katmanı seçilir (kuadratür noktaları eleman
     içinde, arayüzler eleman sınırında olduğundan sınır noktası belirsizliği hesaba girmez). */
  function sourceField(text, layerTex) {
    if (String(text ?? '').trim() === '') return { f: null, tex: null, parts: [] };
    const count = layerTex ? layerTex.length : 1, parts = perLayer(text, count, 'Heat source Q');
    const parsed = parts.map((part) => spaceTime(part, 'Heat source Q(x,t)'));
    if (parsed.every((_, i) => parts[i] === parts[0])) return { f: parsed[0].f, tex: parsed[0].tex, parts: [parsed[0].tex] };
    const ends = layerTex.map((layer) => layer.to);
    const pick = (x) => { const i = ends.findIndex((end) => x < end); return i < 0 ? ends.length - 1 : i; };
    return { f: (x, t) => parsed[pick(x)].f(x, t), tex: null, parts: parsed.map((v) => v.tex) };
  }

  const BOUNDARY_LABEL = { dirichlet: 'T(t)', convection: 'T∞(t)', flux: 'q(t)' };
  function boundary(side, spec, label) {
    if (!spec.type) throw new Error(`${label}: choose a condition type.`);
    if (spec.type === 'insulated') return { bc: { type: 'insulated' }, tex: null };
    const value = expression(spec.value, 't', `${label} ${BOUNDARY_LABEL[spec.type] || 'value'}`);
    const bc = { type: spec.type, value: value.f };
    if (spec.type === 'convection') bc.h = number(spec.h, `${label} h`);
    return { bc, tex: value.tex };
  }

  /* Katman düzenleyicisi → çözücünün ve çözüm kâğıdının okuduğu TEK girdi biçimi (interfaces, k, rho, cp, source).
     Neden dönüşüm: ekranda kullanıcı katman başına kalınlık ve özellik girer; motora ve sunucuya ikinci bir yol açılmaz.
     Kurallar: son katmanın kalınlığı L − (öncekilerin toplamı)'dır (toplam hiçbir zaman L ile çelişemez); katmanın kendi
     Q'su varsa o katmanda genel Q'nun YERİNE geçer, yoksa genel Q (o da boşsa 0) kullanılır. Bir hücreye ';' yazılamaz.
     Arayüz konumları 12 anlamlı basamağa yuvarlanır (0.1 + 0.2 → 0.3); bu, arayüzlerin eleman ucu denetimindeki
     1e-9 toleransının çok altındadır. */
  function canonicalForm(form) {
    if (!(form.model === 'material' && Array.isArray(form.layers))) return form;
    const rows = form.layers, many = rows.length > 1;
    if (!rows.length) throw new Error('Material: add at least one layer.');
    const L = number(form.L, 'Length L');
    if (!(L > 0)) throw new Error('L must be a positive number.');
    const name = (i) => (many ? `Layer ${i + 1} ` : '');
    const cell = (value, i, label) => {
      const text = String(value ?? '').trim();
      if (text.includes(';')) throw new Error(`${name(i)}${label}: write one expression per box (no ";"); add a layer for another material.`);
      return text;
    };
    const positions = [];
    let end = 0;
    rows.slice(0, -1).forEach((row, i) => {
      const thickness = number(row.thickness, `Layer ${i + 1} thickness`);
      if (!(thickness > 0)) throw new Error(`Layer ${i + 1} thickness: must be positive.`);
      end += thickness;
      if (!(end < L * (1 - 1e-9))) throw new Error(`Layer ${i + 1} thickness: layers 1–${i + 1} are already as long as the rod (L = ${L}), leaving nothing for the following layer.`);
      positions.push(Number(end.toPrecision(12)));
    });
    const fields = Object.fromEntries([['k', 'k(x)'], ['rho', 'ρ(x)'], ['cp', 'c_p(x)']].map(([key, label]) => [key, rows.map((row, i) => {
      const text = cell(row[key], i, label);
      expression(text, 'x', `${name(i)}${label}`);                       // hata katman numarasıyla bildirilsin
      return text;
    }).join('; ')]));
    const common = String(form.source ?? '').trim();
    if (common.includes(';')) throw new Error('Heat source Q: write one expression here; give a layer its own Q in the layer box.');
    const own = rows.map((row, i) => (many ? cell(row.source, i, 'heat source') : ''));
    let source = common;
    if (own.some((text) => text !== '')) {
      const parts = own.map((text) => text || common || '0');
      parts.forEach((text, i) => spaceTime(text, `Layer ${i + 1} heat source Q(x,t)`));
      source = parts.join('; ');
    }
    const { layers, ...rest } = form;
    return { ...rest, interfaces: positions.join(', '), ...fields, source };
  }
  /* Katmanların çizim için aralıkları; yarım doldurulmuş formda bilinmeyen sınır null kalır (tahmin edilmez). */
  function layerRanges(rows, L) {
    let from = 0;
    return rows.map((row, i) => {
      const thickness = Number(String(row.thickness ?? '').trim() || NaN);
      const to = i === rows.length - 1 ? (L > 0 ? L : null) : (from !== null && thickness > 0 ? Number((from + thickness).toPrecision(12)) : null);
      const range = { from, to: to !== null && from !== null && to > from && (!(L > 0) || to <= L * (1 + 1e-9)) ? to : null };
      from = range.to;
      return range;
    });
  }

  /* model 'material': k, ρ, c_p (katmanlı olabilir) · 'diffusivity' (varsayılan): kitabın α biçimi. Fiziksel yüzey ve
     hacim verisi (Q, q, h) iki biçimde de aynı birimlerde girilir; α biçimi ρc_p'ye böler, bu yüzden o veriler varsa
     ρc_p istenir. */
  function buildProblem(input) {
    const form = canonicalForm(input);
    const n = number(form.n, 'Elements n'), p = number(form.p, 'Degree p');
    if (!(Number.isInteger(n) && n >= 1 && n <= 64)) throw new Error('Elements n: an integer in 1–64.');
    const L = number(form.L, 'Length L');
    if (!(L > 0)) throw new Error('L must be a positive number.');
    const model = form.model === 'material' ? 'material' : 'diffusivity';
    const left = boundary('left', form.left, 'Left end'), right = boundary('right', form.right, 'Right end');
    const material = model === 'material' ? materialLayers(form, L) : null;
    const source = sourceField(form.source, material?.tex);
    const usesRhoCp = model === 'diffusivity' && (!!source.f || [left, right].some((s) => s.bc.type === 'convection' || s.bc.type === 'flux'));
    const T0 = expression(form.T0, 'x', 'Initial condition T₀(x)');
    const pb = {
      L, n, p,
      ...(material ? { layers: material.layers } : { alpha: alphaList(form.alpha, n), rhoCp: usesRhoCp ? number(form.rhoCp, 'ρc_p') : 1 }),
      source: source.f,
      theta: number(form.theta, 'θ'), dt: number(form.dt, 'Time step Δt'), tEnd: number(form.tEnd, 'Final time'),
      T0: T0.f, left: left.bc, right: right.bc
    };
    return { pb, model, tex: { T0: T0.tex, left: left.tex, right: right.tex, source: source.tex, sourceParts: source.parts, layers: material ? material.tex : null }, usesRhoCp };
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
    return { positions, units, index, cols, rows: surf.z.length, map, size, domain: { L: data.pb.L, tEnd } };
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

  /* ---------- 7. ISI DENGESİ VE AKI ----------
     Sayılar çözücünün kayıtlarından gelir. Güçler bir ADIMA aittir ve θ ağırlıklıdır; grafikte t_n + θΔt anına konur.
     Birim: malzeme biçiminde kesit alanı başına (J/m², W/m²); α biçiminde aynı büyüklükler ρc_p'ye bölünmüştür. */
  function heatSeries(data) {
    const { balance } = data.result, dt = data.pb.dt, th = data.pb.theta;
    return {
      energy: balance.energy.map((E, k) => ({ t: data.times[k], E })),
      power: balance.steps.map((s, k) => ({ t: data.times[k] + th * dt, source: s.source, left: s.left, right: s.right })),
      totals: solver.balanceTotals(data.result, dt)
    };
  }
  /* k. düzeyle biten adımın uç akıları: tutarlı (denge denkleminden) ve doğrudan (k ∂T_h/∂n, aynı θ ağırlıklı alandan). */
  function endFluxes(data, k) {
    if (!(k >= 1 && k <= data.steps)) return null;
    const th = data.pb.theta, mix = data.frames[k].map((v, i) => th * v + (1 - th) * data.frames[k - 1][i]);
    return Object.fromEntries(['left', 'right'].map((side) => [side,
      { consistent: data.result.balance.steps[k - 1][side], direct: solver.directEndFlux(data.pb, data.result, mix, side) }]));
  }
  const fluxProfile = (data, k) => solver.fluxField(data.pb, data.result, data.frames[k], data.samplesPerElement);
  const steady = (data) => solver.steadyState(data.pb, data.result);
  /* En sert ayrık modun büyütme çarpanı g = (1 − (1−θ)Δtλ_max)/(1 + θΔtλ_max). g < 0 ise o mod her adımda işaret
     değiştirir: şema kararlı olsa bile tek bir düzeydeki sıcaklık ve özellikle TÜREV (akı) zamanda salınabilir (özellikle
     başlangıç verisi sınır koşullarıyla uyumsuzsa). Yoksa null. */
  function stiffOscillation(data) {
    const lambda = data.result.stability.lambdaMax, th = data.pb.theta, dt = data.pb.dt;
    if (!(lambda > 0)) return null;
    const g = (1 - (1 - th) * dt * lambda) / (1 + th * dt * lambda);
    return g < 0 ? { factor: g, stiffness: dt * lambda } : null;
  }

  /* ---------- 8. KEŞİF KARŞILAŞTIRMALARI ----------
     Aynı problemden TEK bir ayar değiştirilip çözücü yeniden çalıştırılır; son zamandaki T_h eğrileri ve ısı toplamları
     yan yana konur. Çalıştırılamayan seçenek (uyumsuz ağ, adım sınırı, kararsız θ) neden ile listelenir. */
  const scaledLayers = (pb, key, f) => pb.layers.map((layer) => ({ ...layer, [key]: (x) => f * layer[key](x) }));
  function scaled(pb, what, f) {
    if (what === 'k') return pb.layers ? { ...pb, layers: scaledLayers(pb, 'k', f) } : { ...pb, alpha: pb.alpha.map((a) => f * a) };
    /* Isı sığası ×f, k sabit: α biçiminde α/f ve ρc_p·f. */
    if (what === 'capacity') return pb.layers ? { ...pb, layers: scaledLayers(pb, 'rho', f) } : { ...pb, alpha: pb.alpha.map((a) => a / f), rhoCp: f * pb.rhoCp };
    if (what === 'source') return { ...pb, source: (x, t) => f * pb.source(x, t) };
    const change = (bc) => (bc.type === 'convection' ? { ...bc, h: f * bc.h } : bc);
    return { ...pb, left: change(pb.left), right: change(pb.right) };
  }
  function comparisons(data) {
    const pb = data.pb, convective = [pb.left, pb.right].some((bc) => bc.type === 'convection' && bc.h > 0);
    const steps = data.steps, list = [
      { id: 'degree', name: 'Polynomial degree p', note: 'Same mesh and time step; only the element degree changes.',
        variants: [1, 2, 3, 4].map((p) => ({ label: `P${p}`, base: p === pb.p, make: () => ({ ...pb, p }) })) },
      { id: 'mesh', name: 'Mesh refinement n', note: 'Same degree and time step.',
        variants: [1, 2, 4].map((f) => ({ label: `n = ${f * pb.n}`, base: f === 1, make: () => (f === 1 ? pb : remeshFor(pb, f * pb.n)) })) },
      { id: 'step', name: 'Time step Δt', note: 'Same mesh and θ.',
        variants: [1, 2, 4].map((f) => ({ label: `Δt = ${Number((pb.tEnd / (f * steps)).toPrecision(4))}`, base: f === 1, make: () => ({ ...pb, dt: pb.tEnd / (f * steps) }) })) },
      { id: 'theta', name: 'Time scheme θ', note: 'θ = 0 is only conditionally stable; its stability limit is reported.',
        variants: [1, 0.5, 0].map((th) => ({ label: `θ = ${th}`, base: th === pb.theta, make: () => ({ ...pb, theta: th }) })) },
      { id: 'k', name: pb.layers ? 'Conductivity k × factor' : 'α × factor (conductivity at fixed ρc_p)', note: 'All layers or elements are scaled together.',
        variants: [0.5, 1, 2].map((f) => ({ label: `× ${f}`, base: f === 1, make: () => (f === 1 ? pb : scaled(pb, 'k', f)) })) },
      { id: 'capacity', name: 'Heat capacity ρc_p × factor', note: 'Conductivity is unchanged: a larger capacity slows the temperature change.',
        variants: [0.5, 1, 2].map((f) => ({ label: `× ${f}`, base: f === 1, make: () => (f === 1 ? pb : scaled(pb, 'capacity', f)) })) }
    ];
    if (pb.source) list.push({ id: 'source', name: 'Heat source Q × factor', note: '× 0 switches the source off.',
      variants: [0, 1, 2].map((f) => ({ label: `× ${f}`, base: f === 1, make: () => (f === 1 ? pb : scaled(pb, 'source', f)) })) });
    if (convective) list.push({ id: 'h', name: 'Convection coefficient h × factor', note: 'Large h approaches a prescribed temperature T∞; small h approaches an insulated end.',
      variants: [0.1, 1, 10].map((f) => ({ label: `× ${f}`, base: f === 1, make: () => (f === 1 ? pb : scaled(pb, 'h', f)) })) });
    return list;
  }
  function remeshFor(pb, n) {
    if (pb.layers) return { ...pb, n };
    const uniform = pb.alpha.every((a) => a === pb.alpha[0]);
    if (!uniform && n % pb.n !== 0) throw new Error('With piecewise α the meshes must refine the original mesh.');
    return { ...pb, n, alpha: Array.from({ length: n }, (_, e) => (uniform ? pb.alpha[0] : pb.alpha[Math.floor(e * pb.n / n)])) };
  }
  function explore(data, id) {
    const chosen = comparisons(data).find((c) => c.id === id);
    if (!chosen) throw new Error('Unknown comparison.');
    const xs = Array.from({ length: 201 }, (_, i) => data.pb.L * i / 200);
    const baseValues = xs.map((x) => solver.valueAt(data.mesh, data.frames[data.steps], x));
    const variants = chosen.variants.map((v) => {
      try {
        const pb = v.make(), result = v.base ? data.result : solver.solve(pb, 0), T = result.T[result.steps];
        const values = xs.map((x) => solver.valueAt(result.mesh, T, x)), totals = solver.balanceTotals(result, pb.dt);
        const unstable = pb.dt > result.stability.dtCritical;
        return { label: v.label, base: v.base, ok: true, unstable, points: xs.map((x, i) => [x, values[i]]), min: Math.min(...values), max: Math.max(...values),
          difference: Math.max(...values.map((value, i) => Math.abs(value - baseValues[i]))), energy: result.balance.energy[result.steps], totals, dtCritical: result.stability.dtCritical };
      } catch (e) { return { label: v.label, base: v.base, ok: false, reason: e.message }; }
    });
    return { id, name: chosen.name, note: chosen.note, variants };
  }

  /* ---------- 9. ÇÖZÜM KÂĞIDI ÇAPRAZ KONTROLÜ ----------
     Kâğıdın sayıları sunucudaki İKİNCİ uygulamadan (transient_sheet.py) gelir; burada tarayıcının sayılarıyla yan yana
     konur. Kabul toleransları (bağıl) sezgiseldir ve metne yazılır: sabit katsayılarda iki tarafın integralleri de tamdır
     (1e-9); değişken katsayı ya da kaynakta iki taraf farklı kuadratür kullanır (1e-8); tarayıcı kuadratür uyarısı
     verdiyse integraller yaklaşıktır (1e-5). Uyuşma doğruluk kanıtı değildir. */
  function sheetCheck(data, sheet) {
    const rough = Math.max(data.result.quadrature.matrix, data.result.quadrature.source) > 1e-8;
    const variable = !!data.pb.source || (data.pb.layers ? data.pb.layers.some((l) => !l.constant) : false);
    const relative = rough ? 1e-5 : variable ? 1e-8 : 1e-9;
    const items = [];
    const compare = (name, mine, theirs, tolerance = relative) => {
      let gap = 0, size = 1;
      mine.forEach((v, i) => { gap = Math.max(gap, Math.abs(v - theirs[i])); size = Math.max(size, Math.abs(theirs[i])); });
      const ok = mine.length === theirs.length && gap <= tolerance * size;
      items.push({ ok, text: `${name}: largest difference ${gap.toExponential(1)} (acceptance tolerance ${(tolerance * size).toExponential(0)})` });
    };
    compare(`nodal temperatures at t = ${data.times[data.steps]}`, data.frames[data.steps], sheet.nodal);
    compare(`nodal temperatures after the shown step (level ${sheet.step + 1})`, data.frames[sheet.step + 1], sheet.step_nodal);
    if (sheet.matrices) for (const key of ['M', 'K', 'H'])
      compare(`assembled ${key}`, data.result[key].flat(), sheet.matrices[key].flat(), rough ? 1e-5 : data.pb.layers?.some((l) => !l.constant) ? 1e-8 : 1e-10);
    else items.push({ ok: null, text: 'assembled matrices not compared (more than 65 nodes)' });
    compare('stored energy at the final time', [data.result.balance.energy[data.steps]], [sheet.energy_end]);
    if (rough) items.push({ ok: null, text: 'quadrature warning in the browser run: tolerances relaxed to 1e-5' });
    return items;
  }

  /* Kâğıda eklenecek TARAYICI verisi: bu koşunun düğüm sonucu (karşılaştırma için) ve hata analizi yapılmışsa onun
     sayıları. Hiçbir şey yeniden hesaplanmaz ve yalnız sayı/durum alanları kopyalanır; sunucu bunları katı bir şemayla
     okur, tarayıcıdan metin ya da LaTeX kabul etmez. report: sayfanın hata analizi nesnesi (yoksa null). */
  function sheetExtras(data, report) {
    const browser = { nodal: data.frames[data.steps], energy_end: data.result.balance.energy[data.steps], quadrature: data.result.quadrature };
    if (!report || report.failure || !report.run || !report.space || !report.time) return { browser, analysis: null };
    const keys = ['l2', 'h1', 'max'];
    const pick = (values) => Object.fromEntries(keys.map((k) => [k, values[k]]));
    const measure = (m) => (m ? { errors: pick(m.errors), status: pick(m.status) } : null);
    const study = (s, count, steps) => (!s.available ? { available: false } : {
      available: true,
      points: s.points.map((point) => ({ count: point[count], size: point.size, unstable: !!point.unstable,
        errors: point.unstable ? null : pick(point.errors), status: point.unstable ? null : pick(point.status),
        total: point.total ? pick(point.total) : null })),
      rates: Object.fromEntries(keys.map((k) => [k, s.norms[k].rates])),
      theory: pick(s.theory), applicable: s.applicability.applicable, steps: s[steps]
    });
    return { browser, analysis: {
      n: data.pb.n, p: data.pb.p, dt: data.pb.dt, theta: data.pb.theta, t: data.pb.tEnd, kind: report.run.kind,
      run: { total: measure(report.run.total), time: measure(report.run.time), space: measure(report.run.space), reference: report.run.reference || null },
      space: study(report.space, 'n', 'timeSteps'), time: study(report.time, 'steps', 'referenceSteps')
    } };
  }

  /* ---------- 10. ÇALIŞTIRMADAN ÖNCE DENETİM ----------
     Neden: kullanıcı hatayı "Run"a bastıktan sonra değil, yazarken ve neyin eksik olduğuyla görsün. Aynı kurallar
     kullanılır (buildProblem + çözücünün checkProblem ve assemble işlevleri); ayrı bir doğrulama mantığı yoktur. Sınır
     verisi ve kaynak yalnız ÖRNEK zamanlarda (0, t_end/2, t_end) denenir: aradaki bir tekillik ancak koşuda görülür. */
  function preview(form) {
    const out = { ok: false, message: '', compatible: null, warnings: [] };
    let spec;
    try { spec = buildProblem(form); } catch (e) { return { ...out, message: e.message }; }
    const pb = spec.pb;
    try {
      const steps = solver.checkProblem(pb), asm = solver.assemble(pb), times = [0, pb.tEnd / 2, pb.tEnd];
      const first = asm.mesh.x.map((x) => pb.T0(x));
      if (!first.every(Number.isFinite)) throw new Error('Initial condition T₀(x): not finite at some node of the mesh.');
      for (const t of times) {
        solver.loadVector(asm, t);
        for (const d of asm.dirichlet) if (!Number.isFinite(d.value(t))) throw new Error(`A prescribed temperature is not finite at t = ${t}.`);
      }
      for (const d of asm.dirichlet) {
        const g = d.value(0);
        if (Math.abs(first[d.node] - g) > 1e-9 * Math.max(1, Math.abs(g))) out.warnings.push(`T₀ and the prescribed temperature differ at x = ${asm.mesh.x[d.node]} (${first[d.node]} and ${g}).`);
      }
      const stability = solver.stability(asm, pb.theta);
      if (pb.dt > stability.dtCritical) out.warnings.push(`Δt is above the stability limit Δt_cr = ${Number(stability.dtCritical.toPrecision(4))} for θ = ${pb.theta}: the solution would grow without bound.`);
      return { ...out, ok: true, steps, nodes: asm.mesh.count, unknowns: asm.free.length, h: asm.mesh.h, dtCritical: stability.dtCritical, model: spec.model };
    } catch (e) {
      const counts = pb.layers && pb.L > 0 && !solver.interfacesFit(pb.layers, pb.L, pb.n) ? solver.compatibleElementCounts(pb.layers, pb.L) : null;
      return { ...out, message: e.message, compatible: counts };
    }
  }

  return { canonicalForm, layerRanges, preview, sheetCheck, sheetExtras, buildProblem, simulate, heatSeries, endFluxes, fluxProfile, steady, stiffOscillation, comparisons, explore, curve, valueAt, partsRange, nodalPoints, buildUp, globalShape, inputInitial, nodeHistory, nodalExtrema,
    playbackStride, nextFrame, surface, surfaceGeometry, stepSystemAt, matrixWindow };
}

if (typeof module !== 'undefined' && module.exports) module.exports = { transientData };
else root.transientData = transientData;
})(typeof window !== 'undefined' ? window : globalThis);
