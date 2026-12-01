// Time Dependent sayfasının veri katmanı testleri (transient_data.js):  node tests_transient_ui.js
// Amaç: ekranda çizilen her sayı çözücü çıktısına karşılık geliyor mu. Sayısal doğruluk burada DEĞİL, tests_transient.js
// ve tests_transient.py'de kanıtlanır; görselleştirme doğruluk kanıtı sayılmaz.
const fs = require('fs');
const { transientHeat } = require('./transient_core.js');
const { transientData } = require('./transient_data.js');
const { femExtension } = require('./basis_core.js');

const html = fs.readFileSync(__dirname + '/index.html', 'utf8');
const core = new Function(html.split('/*CORE-START*/')[1].split('/*CORE-END*/')[0]
  + '; return { shapeFunctions, shapeDerivatives, gaussLegendre, solveLinear, luSolve, parseExpression, CONSTANTS };')();
const solver = transientHeat(core), D = transientData(core, solver, femExtension(core));

let failures = 0;
function check(name, ok, info = '') { console.log(`${ok ? 'OK  ' : 'FAIL'} ${name} ${info}`); if (!ok) failures++; }
const close = (a, b, tol = 1e-12) => Math.abs(a - b) <= tol * Math.max(1, Math.abs(a), Math.abs(b));
const errorOf = (fn) => { try { fn(); return ''; } catch (e) { return e instanceof TypeError ? '' : e.message; } };
const form = (patch = {}) => ({
  L: '2', n: '4', p: '2', alpha: '0.5', rhoCp: '2', theta: '0.5', dt: '0.05', tEnd: '1', T0: '1 + x^2 - sin(pi*x)',
  left: { type: 'dirichlet', value: '1 + 3t' }, right: { type: 'convection', h: '4', value: '2 - cos(t)' }, ...patch
});

/* ---------- 1. Girdi ---------- */
{
  const { pb, tex } = D.buildProblem(form());
  check('form → problem: sayılar ve türler', pb.L === 2 && pb.n === 4 && pb.p === 2 && pb.alpha.length === 4 && pb.alpha.every((a) => a === 0.5) && pb.rhoCp === 2 && pb.right.h === 4 && pb.left.type === 'dirichlet');
  check('zaman ifadesi t\'nin, başlangıç ifadesi x\'in fonksiyonu', pb.left.value(2) === 7 && close(pb.right.value(1), 2 - Math.cos(1)) && close(pb.T0(0.5), 0.25));
  check('zaman ifadesinin LaTeX\'i t ile yazılır, fonksiyon adları bozulmaz', /t/.test(tex.left) && !/x/.test(tex.left) && D.buildProblem(form({ left: { type: 'dirichlet', value: 'exp(-t) + tan(t)' } })).tex.left.includes('tan'));
  check('α listesi eleman başına okunur, e-gösterimi kabul edilir', JSON.stringify(D.buildProblem(form({ n: '2', alpha: '1.125e-5, 1.375e-5' })).pb.alpha) === '[0.00001125,0.00001375]');
  check('taşınım yoksa ρc_p istenmez', D.buildProblem(form({ rhoCp: '', right: { type: 'insulated' } })).pb.rhoCp === 1);
  for (const [name, patch, word] of [
    ['boş L', { L: '' }, 'Length'], ['sayı olmayan Δt', { dt: 'abc' }, 'Δt'], ['boş T₀', { T0: ' ' }, 'Initial'], ['uç değerinde x', { left: { type: 'dirichlet', value: '2x' } }, 'Left end'],
    ['T₀ içinde t', { T0: 'x + t' }, 'Initial'], ['uç türü seçilmemiş', { right: { type: '' } }, 'Right end'], ['α sayısı yanlış', { alpha: '1,2,3' }, 'α'], ['taşınımda boş h', { right: { type: 'convection', h: '', value: '1' } }, 'h'],
    ['taşınımda boş ρc_p', { rhoCp: '' }, 'ρc_p'], ['bilinmeyen simge', { T0: 'x + foo(x)' }, 'Initial'], ['n = 65', { n: '65' }, 'Elements']]) {
    const message = errorOf(() => D.buildProblem(form(patch)));
    check(`geçersiz form alanı adıyla reddedilir: ${name}`, message.includes(word), message);
  }
  check('derece ve süre kuralı çözücüden aynen gelir', /degree/.test(errorOf(() => D.simulate(form({ p: '5' })))) && /multiple/.test(errorOf(() => D.simulate(form({ dt: '0.3' })))));
}

/* ---------- 2. Çözücü ↔ çizim verisi ---------- */
const data = D.simulate(form());
{
  const direct = solver.solve(D.buildProblem(form()).pb);
  check('kareler = bağımsız bir solve() çağrısının bütün zaman düzeyleri, bit düzeyinde', JSON.stringify(data.frames) === JSON.stringify(direct.T) && JSON.stringify(data.times) === JSON.stringify(direct.times) && data.frames.length === 21);
  check('ilk düzey t = 0 ve son düzey tam tEnd', data.times[0] === 0 && data.times[data.steps] === 1);
  check('ağ: düğüm sayısı np+1, koordinatlar ve bağlantı çözücüyle ve basis_core ile aynı', data.mesh.count === 9 && data.grid.count === 9 && data.grid.x.every((x, j) => close(x, data.mesh.x[j]))
    && data.grid.connectivity.every((nodes, e) => nodes.every((I, a) => I - 1 === data.mesh.connectivity[e][a])));
  check('çözüm dizileri dondurulmuş: çizim kodu sayı değiştiremez', Object.isFrozen(data.frames) && data.frames.every(Object.isFrozen) && Object.isFrozen(data.times));
  check('başlangıç karesi T₀(x_j)\'dir', data.frames[0].every((v, j) => v === data.pb.T0(data.mesh.x[j])));
  check('Dirichlet ucu her t_k > 0 karesinde T_b(t_k)', data.frames.every((T, k) => k === 0 || T[0] === 1 + 3 * data.times[k]));
  const nodes = D.nodalPoints(data, 7);
  check('düğüm işaretleri = o karenin düğüm değerleri', nodes.every((q, j) => q.j === j + 1 && q.x === data.mesh.x[j] && q.T === data.frames[7][j]));

  /* Eğri: her örnek, burada elle yazılan kuadratik Lagrange formülüyle aynı olmalı (çekirdekten bağımsız). */
  let worst = 0, atNodes = 0, hits = 0;
  for (const k of [0, 7, data.steps]) D.curve(data, k).forEach((seg, e) => seg.x.forEach((x, s) => {
    const u = (x - e * 0.5) / 0.5, T = data.frames[k];
    const hand = (1 - 3 * u + 2 * u * u) * T[2 * e] + 4 * u * (1 - u) * T[2 * e + 1] + u * (2 * u - 1) * T[2 * e + 2];
    worst = Math.max(worst, Math.abs(hand - seg.T[s]));
    const j = data.mesh.x.findIndex((v) => Math.abs(v - x) < 1e-12);
    if (j >= 0) { hits++; atNodes = Math.max(atNodes, Math.abs(seg.T[s] - T[j])); }
    worst = Math.max(worst, Math.abs(solver.valueAt(data.mesh, T, x) - seg.T[s]));
  }));
  check('eğri örnekleri = elle yazılmış P2 ara değerlemesi ve çekirdeğin valueAt\'i', worst < 1e-12, worst.toExponential(1));
  check('eğri her eleman düğümünden geçer (örnekler düğümleri içerir)', hits === 3 * 4 * 3 && atNodes < 1e-12, `${hits} düğüm örneği`);
  check('düşey eksen aralığı bütün karelerin bütün eğri örneklerini kapsar ve değişmez', data.frames.every((_, k) => D.curve(data, k).every((s) => s.T.every((v) => v >= data.range.lo && v <= data.range.hi))));
  check('düşey aralık gerçek uç değerlerdir (şişirilmemiş)', (() => { const all = data.frames.flatMap((_, k) => D.curve(data, k).flatMap((s) => s.T)); return Math.min(...all) === data.range.lo && Math.max(...all) === data.range.hi; })());
  check('imleç değeri = çekirdeğin FEM ara değerlemesi', [0, 0.123, 1.31, 2].every((x) => D.valueAt(data, 9, x) === solver.valueAt(data.mesh, data.frames[9], x)));
  const pr = D.partsRange(data);
  check('katkı ekseni bütün karelerin bütün N_j T_j örneklerini ve toplamı kapsar', pr.lo <= data.range.lo && pr.hi >= data.range.hi
    && data.frames.every((_, k) => D.buildUp(data, k, 41).every((seg) => seg.parts.every((q) => q.values.every((v) => v >= pr.lo - 1e-12 && v <= pr.hi + 1e-12)))));
  const parts = D.buildUp(data, 9);
  check('kuruluş: Σ N_j T_j = çizilen toplam = T_h', parts.every((seg) => seg.T.every((v, s) => close(seg.parts.reduce((a, q) => a + q.values[s], 0), v, 1e-12) && close(v, solver.valueAt(data.mesh, data.frames[9], seg.x[s]), 1e-12))));
  const N3 = D.globalShape(data, 3, 5);
  check('N_j: düğümünde 1, desteği komşu elemanlar', N3.support.join() === '1,2' && close(N3.segs[0].N[4], 1) && close(N3.segs[1].N[0], 1) && N3.segs[2].N.every((v) => v === 0));
  check('girdi T₀ eğrisi kullanıcının ifadesidir (FEM değil)', D.inputInitial(data, 11).every((q) => q.T === data.pb.T0(q.x)));
  const history = D.nodeHistory(data, 5), extrema = D.nodalExtrema(data);
  check('düğüm zaman geçmişi ve uç değerler her kareden birebir', history.every((q, k) => q.t === data.times[k] && q.T === data.frames[k][4]) && extrema.every((q, k) => q.max === Math.max(...data.frames[k]) && q.min === Math.min(...data.frames[k])));
}

/* ---------- 3. Oynatma ---------- */
{
  let k = 0, ticks = 0; const seen = [0];
  while (k < data.steps && ticks < 1000) { k = D.nextFrame(data, k); seen.push(k); ticks++; }
  check('oynatma: yalnız hesaplanmış düzeyler, artan sırada, son düzeyde durur', k === data.steps && seen.every((v, i) => Number.isInteger(v) && (i === 0 || v > seen[i - 1])) && D.nextFrame(data, data.steps) === data.steps);
  check('kısa koşuda hiçbir kare atlanmaz', D.playbackStride(data.steps) === 1 && seen.length === data.steps + 1);
  const long = D.simulate(form({ dt: '0.001' }));
  let m = 0, count = 0; while (m < long.steps) { m = D.nextFrame(long, m); count++; }
  check('uzun koşu ≤ 160 tıkta biter ve son kareye tam ulaşır', count <= 160 && m === long.steps, `${long.steps} adım, ${count} tık`);
}

/* ---------- 4. Uzay-zaman yüzeyi ---------- */
for (const [name, d] of [['21 düzey', data], ['1001 düzey (seyreltilmiş)', D.simulate(form({ dt: '0.001', p: '3', n: '5' }))]]) {
  const s = D.surface(d), g = D.surfaceGeometry(d, s);
  check(`${name}: satırlar hesaplanmış düzeyler, ilk ve son dahil, tekrarsız`, s.levels[0] === 0 && s.levels.at(-1) === d.steps && s.levels.every((k, i) => Number.isInteger(k) && (i === 0 || k > s.levels[i - 1])) && s.levels.length <= 121
    && s.t.every((t, r) => t === d.times[s.levels[r]]) && s.subsampled === (d.steps + 1 > 121));
  check(`${name}: her yüzey değeri o düzeyin T_h'sidir`, s.z.every((row, r) => row.every((v, c) => close(v, solver.valueAt(d.mesh, d.frames[s.levels[r]], s.x[c]), 1e-11))));
  check(`${name}: sütunlar bütün FEM düğümlerini ve eleman sınırlarını içerir`, d.mesh.x.every((x) => s.x.some((v) => Math.abs(v - x) < 1e-12)) && s.elementColumns.every((c, e) => close(s.x[c], e * d.mesh.h)) && s.x.every((v, i) => i === 0 || v > s.x[i - 1]));
  let bad = 0;
  for (let r = 0; r < g.rows; r++) for (let c = 0; c < g.cols; c++) {
    const q = 3 * (r * g.cols + c);
    if (!(close(g.positions[q], g.map.x(s.x[c])) && close(g.map.valueOfY(g.positions[q + 1]), s.z[r][c], 1e-11) && close(g.positions[q + 2], g.map.z(s.t[r])))) bad++;
  }
  check(`${name}: 3B köşe yükseklikleri tersine çevrilince çözüm değerleri çıkar`, bad === 0 && g.positions.length === 3 * g.rows * g.cols);
  check(`${name}: üçgen indisleri geçerli ve sayısı 2(r−1)(c−1)`, g.index.length === 6 * (g.rows - 1) * (g.cols - 1) && g.index.every((i) => i >= 0 && i < g.rows * g.cols));
}

/* ---------- 5. Adım sistemi ---------- */
{
  let worst = 0;
  for (const theta of ['0', '0.5', '1']) {
    const d = D.simulate(form({ theta, dt: theta === '0' ? '0.001' : '0.05', tEnd: theta === '0' ? '0.02' : '1' }));
    for (let k = 0; k < d.steps; k++) worst = Math.max(worst, D.stepSystemAt(d, k).residual);
    const first = D.stepSystemAt(d, 0), own = d.result.systems[0];
    check(`θ = ${theta}: ekrandaki ilk adım sistemi = çözücünün kitap biçimi`, first.A.every((row, i) => row.every((v, j) => v === own.A[i][j])) && first.b.every((v, i) => close(v, own.b[i], 1e-13)));
  }
  check('her adımda çözücünün Tᵏ⁺¹\'i ekrandaki sistemi sağlar (göreli artık)', worst < 1e-12, worst.toExponential(1));
  check('son düzeyden başlayan adım yok', /No time step/.test(errorOf(() => D.stepSystemAt(data, data.steps))));
  check('matris penceresi seçili elemanın bütün düğümlerini içerir', [[193, 1, 3], [193, 33, 3], [193, 64, 3], [65, 40, 1], [7, 2, 2]].every(([size, e, p]) => {
    const w = D.matrixWindow(size, e, p); return w.length === Math.min(9, size) && w[0] >= 0 && w.at(-1) < size && Array.from({ length: p + 1 }, (_, a) => (e - 1) * p + a).every((i) => w.includes(i));
  }));
}

/* ---------- 6. Kitap Örneği form üzerinden ---------- */
{
  const d = D.simulate({ L: '0.1', n: '2', p: '1', alpha: '1.125e-5, 1.375e-5', rhoCp: '4000000', theta: '1', dt: '100', tEnd: '100', T0: '39.18',
    left: { type: 'convection', h: '100', value: '400' }, right: { type: 'dirichlet', value: '39.18' } });
  check('Örnek 3.6 formdan girilince T₁ = 62.157, T₂ = 43.086', Math.abs(d.frames[1][0] - 62.157) < 5e-4 && Math.abs(d.frames[1][1] - 43.086) < 5e-4);
}

/* ---------- Fiziksel model: katmanlar, Q(x,t), akı, ısı dengesi, keşif ---------- */
{
  const material = (patch = {}) => form({ model: 'material', interfaces: '0.5', k: '1; 3 + x', rho: '2', cp: '1; 4', alpha: '', rhoCp: '', source: '2x + sin(t)', n: '4',
    left: { type: 'flux', value: '1 + t' }, right: { type: 'convection', h: '4', value: '2' }, ...patch });
  const { pb, tex, usesRhoCp, model } = D.buildProblem(material());
  check('malzeme biçimi: katmanlar, her alan kendi katmanından', model === 'material' && !usesRhoCp && !pb.alpha && pb.layers.length === 2 && pb.layers[0].to === 0.5 && pb.layers[1].to === 2
    && pb.layers[0].k(0.2) === 1 && pb.layers[1].k(1) === 4 && pb.layers[1].rho(1) === 2 && pb.layers[0].cp(0.1) === 1 && pb.layers[1].cp(1) === 4);
  check('sabit/değişken ayrımı ifadeden gelir', pb.layers[0].constant === true && pb.layers[1].constant === false);
  check('Q(x,t) iki değişkenli okunur; t sabiti sızmaz', close(pb.source(1.5, 2), 3 + Math.sin(2)) && close(pb.source(0.25, 0), 0.5) && !('t' in core.CONSTANTS) && /t/.test(tex.source));
  check('akı koşulu q(t) olarak okunur', pb.left.type === 'flux' && pb.left.value(2) === 3);
  const split = D.buildProblem(material({ source: '5; x t' }));
  check('katman başına kaynak: x’in katmanı seçilir', split.pb.source(0.2, 3) === 5 && split.pb.source(1, 3) === 3 && split.tex.sourceParts.length === 2);
  check('kaynak boşsa kaynak yok', D.buildProblem(material({ source: '  ' })).pb.source === null);
  check('α biçiminde kaynak ya da akı varsa ρc_p istenir', /ρc_p/.test(errorOf(() => D.buildProblem(form({ rhoCp: '', source: '1', right: { type: 'insulated' } }))))
    && /ρc_p/.test(errorOf(() => D.buildProblem(form({ rhoCp: '', right: { type: 'flux', value: '1' } })))));
  for (const [name, patch, word] of [['ifade sayısı katman sayısına uymuyor', { k: '1;2;3' }, 'k(x)'], ['arayüz aralık dışında', { interfaces: '3' }, 'Interfaces'],
    ['arayüzler sıralı değil', { interfaces: '1, 0.5' }, 'Interfaces'], ['boş ρ', { rho: '' }, 'ρ(x)'], ['k içinde t', { k: '1 + t' }, 'k(x)'], ['Q içinde bilinmeyen simge', { source: 'y + t' }, 'Heat source'],
    ['arayüz eleman içinde', { n: '3' }, 'interface falls inside']]) {
    const message = errorOf(() => D.simulate(material(patch)));
    check(`geçersiz malzeme girdisi reddedilir: ${name}`, message.includes(word), message);
  }
  const data = D.simulate(material({ p: '4' }));
  const heat = D.heatSeries(data);
  check('ısı serileri: enerji her düzeyde, güç her adımda; denge kapanır', heat.energy.length === data.steps + 1 && heat.power.length === data.steps && heat.totals.relative < 1e-11 && Math.abs(heat.totals.residual) < 1e-10);
  /* E(0) bağımsız yoldan: ∫ρc_p I_hT₀ dx (eleman başına yüksek kural). */
  const rule = core.gaussLegendre(12);
  let E0 = 0;
  for (let e = 0; e < data.mesh.n; e++) rule.points.forEach((xi, q) => {
    const x = (e + (1 + xi) / 2) * data.mesh.h, layer = data.pb.layers[x < 0.5 ? 0 : 1];
    E0 += rule.weights[q] * data.mesh.h / 2 * layer.rho(x) * layer.cp(x) * solver.valueAt(data.mesh, data.frames[0], x);
  });
  check('çizilen E(0) = ∫ρc_p T_h dx', close(heat.energy[0].E, E0, 1e-11), `${heat.energy[0].E} ↔ ${E0}`);
  const ends = D.endFluxes(data, data.steps);
  check('uç akıları: sol uçta tutarlı akı verilen q’nun θ ağırlıklısı', close(ends.left.consistent, 0.5 * (1 + data.times[data.steps]) + 0.5 * (1 + data.times[data.steps - 1])) && D.endFluxes(data, 0) === null);
  check('akı profili: eleman başına, −k ∂T_h/∂x', D.fluxProfile(data, 3).length === 4 && close(D.fluxProfile(data, 3)[0].q[0], -data.pb.layers[0].k(0) * solver.slopeAt(data.mesh, data.frames[3], 0, -1)));
  check('P4 yüzeyi ve eğrisi düğümlerden geçer', (() => { const c = D.curve(data, data.steps, 5); return c.every((seg, e) => seg.T.every((v, a) => close(v, data.frames[data.steps][e * 4 + a], 1e-11))); })());

  const list = D.comparisons(data).map((c) => c.id);
  check('keşif listesi probleme göre: kaynak ve taşınım varsa onların çarpanları da var', ['degree', 'mesh', 'step', 'theta', 'k', 'capacity', 'source', 'h'].every((id) => list.includes(id)), list.join());
  check('kaynaksız, taşınımsız problemde o karşılaştırmalar yok', (() => { const ids = D.comparisons(D.simulate(form({ right: { type: 'insulated' } }))).map((c) => c.id); return !ids.includes('source') && !ids.includes('h'); })());
  const degree = D.explore(data, 'degree');
  check('derece karşılaştırması: temel seçenek ekrandaki koşunun kendisi', degree.variants.length === 4 && degree.variants[3].base && degree.variants[3].difference === 0 && degree.variants.every((v) => v.ok)
    && degree.variants[0].difference > degree.variants[2].difference, degree.variants.map((v) => v.difference.toExponential(1)).join(', '));
  const k = D.explore(data, 'k');
  const direct = solver.solve({ ...data.pb, layers: data.pb.layers.map((l) => ({ ...l, k: (x) => 2 * l.k(x) })) }, 0);
  check('k × 2 seçeneği = k’yi iki katına çıkararak ayrı çözüm', close(k.variants[2].energy, direct.balance.energy[direct.steps]) && close(k.variants[2].points[100][1], solver.valueAt(direct.mesh, direct.T[direct.steps], 1)));
  const off = D.explore(data, 'source').variants[0];
  check('Q × 0: kaynak toplamı sıfır', off.totals.source === 0);
  const mesh = D.explore(D.simulate(material({ n: '40' })), 'mesh');
  check('ağ karşılaştırmasında sınırı aşan seçenek neden ile listelenir', mesh.variants[2].ok === false && /1–64/.test(mesh.variants[2].reason) && mesh.variants[0].ok);
  const theta = D.explore(D.simulate(material({ n: '32', p: '2' })), 'theta');
  check('θ = 0 kararsızsa işaretlenir ya da nedenle reddedilir', theta.variants[2].ok ? theta.variants[2].unstable : /finite/.test(theta.variants[2].reason));
  /* α biçiminde ısı sığası çarpanı: iletkenlik sabit ⇒ α/f ve ρc_p·f; taşınım ve kaynak fiziksel kalır. */
  const book = D.simulate(form({ source: '3' }));
  const cap = D.explore(book, 'capacity').variants[2];
  const manual = solver.solve({ ...book.pb, alpha: book.pb.alpha.map((a) => a / 2), rhoCp: 2 * book.pb.rhoCp }, 0);
  check('α biçimi, ρc_p × 2', close(cap.points[50][1], solver.valueAt(manual.mesh, manual.T[manual.steps], 0.5)));
  const stiff = D.stiffOscillation(data);
  const lambda = data.result.stability.lambdaMax;
  check('sert mod uyarısı: CN ve büyük Δt·λ_max’ta g < 0', stiff && close(stiff.factor, (1 - 0.5 * data.pb.dt * lambda) / (1 + 0.5 * data.pb.dt * lambda)) && stiff.factor < 0);
  check('sert mod uyarısı: geri Euler’de yok', D.stiffOscillation(D.simulate(material({ theta: '1' }))) === null);
  const steady = D.steady(data);
  check('durağan (dondurulmuş veri) çözüm bu koşulda tek', steady.kind === 'unique' && steady.T.length === data.mesh.count);
}

console.log(failures ? `\n${failures} başarısız` : '\nTümü geçti');
process.exit(failures ? 1 : 0);
