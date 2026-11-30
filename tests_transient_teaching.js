// Faz 5 (öğretim katmanı) testleri:  node tests_transient_teaching.js
// Beklenen değerler sınanan modülden DEĞİL: çekirdeğin valueAt'i ve bu dosyada yazılan ayrı bir kuadratür, kapalı biçim
// çözümler ve üçgen eşitsizliği.
const fs = require('fs');
const { transientHeat } = require('./transient_core.js');
const { transientError } = require('./transient_error.js');

const html = fs.readFileSync(__dirname + '/index.html', 'utf8');
const core = new Function(html.split('/*CORE-START*/')[1].split('/*CORE-END*/')[0]
  + '; return { shapeFunctions, shapeDerivatives, gaussLegendre, solveLinear, luSolve, parseExpression, CONSTANTS };')();
const solver = transientHeat(core), E = transientError(core, solver);

let failures = 0;
function check(name, ok, info = '') { console.log(`${ok ? 'OK  ' : 'FAIL'} ${name} ${info}`); if (!ok) failures++; }
const rel = (a, b) => Math.abs(a / b - 1);
const sci = (v) => (v === null || v === undefined ? '—' : v.toExponential(2));
const D = (value) => ({ type: 'dirichlet', value: typeof value === 'function' ? value : () => value });
const problem = (patch) => {
  const pb = { L: 1, n: 4, p: 1, rhoCp: 1, theta: 1, dt: 0.01, tEnd: 0.1, T0: (x) => Math.sin(Math.PI * x), left: D(0), right: D(0), ...patch };
  if (!pb.alpha) pb.alpha = Array(pb.n).fill(1);
  return pb;
};
const sine = E.timeExpression('exp(-pi^2*t)*sin(pi*x)');
const analyse = (pb, exact) => E.runError(pb, solver.solve(pb), exact);

/* =============== Paket 1: ayrışım ve referans =============== */
const cancelling = problem({});                                   // θ = 1, kaba ağ: parçalar ters işaretli
const reinforcing = problem({ theta: 0 , dt: 0.002 });            // θ = 0: zaman hatası ters yönde
for (const [name, pb, exact] of [['götüren örnek, tam çözüm', cancelling, sine], ['götüren örnek, ince referans', cancelling, null], ['güçlendiren örnek, tam çözüm', reinforcing, sine], ['P2, θ = ½, ince referans', problem({ p: 2, theta: 0.5 }), null]]) {
  const run = analyse(pb, exact), f = run.fields, parts = E.decompose(f, run.t), prof = E.errorProfile(f, run.t);
  /* Noktasal özdeşlik ve toplamın bağımsız hesabı: total, çekirdeğin valueAt'i ve hedef fonksiyonla yeniden kurulur */
  let identity = 0, direct = 0, scale = 0;
  for (const seg of prof) seg.x.forEach((x, i) => {
    identity = Math.max(identity, Math.abs(seg.total[i] - seg.time[i] - seg.space[i]));
    scale = Math.max(scale, Math.abs(seg.total[i]), Math.abs(seg.time[i]), Math.abs(seg.space[i]));
    const inside = Math.min(Math.max(x, seg.x[0] + 1e-12), seg.x.at(-1) - 1e-12);
    if (inside === x) {
      const target = exact ? exact.at(run.t)(x) : solver.valueAt(f.fine.mesh, f.fine.T, x);
      direct = Math.max(direct, Math.abs(solver.valueAt(f.mesh, f.computed, x) - target - seg.total[i]));
    }
  });
  check(`${name}: her noktada e = e_t + e_s (yuvarlama düzeyinde)`, identity <= 1e-12 * Math.max(scale, 1e-3), `${sci(identity)} / ölçek ${sci(scale)}`);
  check(`${name}: toplam eğri = hesaplanan − hedef (çekirdeğin ara değerlemesiyle)`, direct < 1e-11, sci(direct));
  /* Çapraz terim BU DOSYADA, ayrı bir kuadratürle (12 nokta) ve çekirdeğin valueAt'iyle yeniden integre edilir */
  const rule = core.gaussLegendre(12), mesh = exact ? f.mesh : f.fine.mesh;
  let inner = 0, total2 = 0, time2 = 0, space2 = 0;
  for (let e = 0; e < mesh.n; e++) rule.points.forEach((xi, q) => {
    const x = (e + (1 + xi) / 2) * mesh.h, w = rule.weights[q] * mesh.h / 2;
    const v = solver.valueAt(f.mesh, f.computed, x), s = solver.valueAt(f.mesh, f.semi, x), u = exact ? exact.at(run.t)(x) : solver.valueAt(f.fine.mesh, f.fine.T, x);
    inner += w * (v - s) * (s - u); total2 += w * (v - u) ** 2; time2 += w * (v - s) ** 2; space2 += w * (s - u) ** 2;
  });
  check(`${name}: L² çapraz terimi ayrı kuadratürle aynı`, rel(parts.l2.cross, 2 * inner) < 1e-9 && rel(parts.l2.total2, total2) < 1e-9 && rel(parts.l2.time2, time2) < 1e-9 && rel(parts.l2.space2, space2) < 1e-9, `${sci(parts.l2.cross)} / ${sci(2 * inner)}`);
  check(`${name}: ‖e‖² = ‖e_t‖² + ‖e_s‖² + 2(e_t,e_s), L² ve H¹`, parts.l2.residual < 1e-10 && parts.h1.residual < 1e-10, `${sci(parts.l2.residual)}, ${sci(parts.h1.residual)}`);
  check(`${name}: karekökler Faz 4 normlarıyla aynı`, ['l2', 'h1'].every((k) => rel(Math.sqrt(parts[k].total2), run.total.errors[k]) < 1e-9 && rel(Math.sqrt(parts[k].time2), run.time.errors[k]) < 1e-9 && rel(Math.sqrt(parts[k].space2), run.space.errors[k]) < 1e-9));
  check(`${name}: |kosinüs| ≤ 1 (Cauchy–Schwarz)`, Math.abs(parts.l2.cosine) <= 1 + 1e-12 && Math.abs(parts.h1.cosine) <= 1 + 1e-12);
}
{
  const a = E.decompose(analyse(cancelling, sine).fields, 0.1).l2, b = E.decompose(analyse(reinforcing, sine).fields, 0.1).l2;
  check('götüren örnek: çapraz terim negatif, ‖e‖² < ‖e_t‖² + ‖e_s‖²', a.cross < 0 && a.total2 < a.time2 + a.space2 && a.cosine < -0.9, `cos = ${a.cosine.toFixed(3)}`);
  check('güçlendiren örnek: çapraz terim pozitif, ‖e‖² > ‖e_t‖² + ‖e_s‖²', b.cross > 0 && b.total2 > b.time2 + b.space2, `cos = ${b.cosine.toFixed(3)}`);
}
{
  const ok = analyse(cancelling, sine);
  check('ayrışım: bütün parçalar güvenilirken gösterilir', E.splitStatus(ok, 'l2').show && E.splitStatus(ok, 'h1').show);
  const noSpace = analyse(problem({ n: 20, p: 2 }), null), noTime = analyse(problem({ dt: 0.00001, theta: 0.5 }), sine);
  check('ayrışım: uzay hedefi yoksa gösterilmez, nedeni yazılır', !E.splitStatus(noSpace, 'l2').show && /spatial part/.test(E.splitStatus(noSpace, 'l2').reason) && E.decompose(noSpace.fields, 0.1) === null && E.errorProfile(noSpace.fields, 0.1) === null);
  check('ayrışım: zaman referansı yoksa gösterilmez', !E.splitStatus(noTime, 'l2').show && /time reference/.test(E.splitStatus(noTime, 'l2').reason));
  const flagged = { ...ok, space: { ...ok.space, status: { ...ok.space.status, l2: 'reference' } } };
  const rounding = { ...ok, time: { ...ok.time, status: { ...ok.time.status, l2: 'rounding' } } };
  check('ayrışım: † ya da yuvarlama düzeyindeki parça varsa gösterilmez', !E.splitStatus(flagged, 'l2').show && /†/.test(E.splitStatus(flagged, 'l2').reason) && !E.splitStatus(rounding, 'l2').show && /rounding/.test(E.splitStatus(rounding, 'l2').reason));
}
{ /* Arayüz metni: Faz 4'ün fazla kesin ifadeleri kaldırılmış, kabul ölçütü uyarısı var (metnin anlamı elle gözden geçirilir) */
  const ui = fs.readFileSync(__dirname + '/transient_ui.js', 'utf8');
  check('arayüz: "referans yeterince doğru değil" ve "ihmal edilebilir" ifadeleri yok', !/not accurate enough|is negligible|accurate enough reference/.test(ui));
  check('arayüz: kabul ölçütünün garanti olmadığı ve δ ≤ η koşulu yazılı', /not a guaranteed error bound/.test(ui) && /does <strong>not<\/strong> guarantee/.test(ui) && /δ ≤ η/.test(ui));
}

/* =============== Paket 2: ağ × Δt keşfi ve iki noktalı mertebe =============== */
for (const [label, pb, exact] of [['tam çözüm, θ = 1, P1', problem({}), sine], ['ince referans, θ = ½, P2', problem({ p: 2, theta: 0.5 }), null]]) {
  const t = Date.now(), g = E.gridStudy(pb, exact), ms = Date.now() - t;
  check(`keşif (${label}): 4 ağ × 3 Δt, tür doğru, 20 s altında`, g.available && g.meshes.join() === '2,4,8,16' && g.rows.length === 4 && g.rows.every((r) => r.cells.length === 3) && g.kind === (exact ? 'exact' : 'reference') && ms < 20000, `${ms} ms`);
  /* Hücreler doğrudan hesapla aynı: aynı n ve Δt için tek koşu özeti (runError) */
  let worst = 0, compared = 0;
  for (const r of g.rows) for (const c of r.cells) {
    if (c.steps !== 10 || r.n > 8) continue;
    const q = E.remesh(pb, r.n), single = E.runError({ ...q, dt: pb.tEnd / c.steps }, solver.solve({ ...q, dt: pb.tEnd / c.steps }), exact);
    for (const k of ['l2', 'h1']) {
      worst = Math.max(worst, rel(c.time.errors[k], single.time.errors[k])); compared++;
      if (exact) { worst = Math.max(worst, rel(c.total.errors[k], single.total.errors[k]), rel(r.space.errors[k], single.space.errors[k])); compared += 2; }
    }
  }
  check(`keşif (${label}): hücreler tek koşu özetiyle aynı (${compared} değer)`, compared >= 6 && worst < 1e-9, sci(worst));
  let violations = 0, cells = 0;
  for (const r of g.rows) for (const c of r.cells) for (const k of ['l2', 'h1', 'max']) {
    const e = c.total.errors[k], et = c.time.errors[k], es = r.space.errors[k], slack = exact ? 1e-12 : 1e-12;
    cells++;
    if (!(Math.abs(e - es) <= et * (1 + 1e-9) + slack && Math.abs(e - et) <= es * (1 + 1e-9) + slack && e <= et + es + slack)) violations++;
  }
  check(`keşif (${label}): her hücrede üçgen eşitsizliğinin iki yönü (${cells} denetim)`, violations === 0, `${violations} ihlal`);
}
{
  const g = E.gridStudy(problem({}), sine), row = g.rows[1];       // n = 4, θ = 1
  const gaps = row.cells.map((c) => Math.abs(c.total.errors.l2 - row.space.errors.l2));
  check('keşif: satırda Δt küçülürken toplam, o ağın uzay parçasına yaklaşır (burada alttan, yani BÜYÜYEREK)', gaps[0] > gaps[1] && gaps[1] > gaps[2] && row.cells.every((c) => c.total.errors.l2 < row.space.errors.l2) && row.cells[2].total.errors.l2 > row.cells[0].total.errors.l2, gaps.map(sci).join(' → '));
  check('keşif: uzay parçası θ\'dan bağımsız (aynı ağda aynı değer)', E.gridStudy(problem({ theta: 0.5 }), sine).rows.every((r, i) => rel(r.space.errors.l2, g.rows[i].space.errors.l2) < 1e-12));
  const explicit = E.gridStudy(problem({ theta: 0, dt: 0.002 }), sine);
  check('keşif: θ = 0 ve ince ağda kararsız Δt hücreleri işaretlenir, hata üretilmez', explicit.rows.at(-1).cells[0].unstable === true && explicit.rows.at(-1).cells[0].total === null && !explicit.rows[0].cells[0].unstable);
  const none = E.gridStudy(problem({ n: 12, alpha: Array.from({ length: 12 }, (_, e) => 1 + e) }), null);
  check('keşif: ağ ailesi yoksa "yok" ve nedeni', !none.available && /at least two meshes/.test(none.reason));
  const long = E.gridStudy(problem({ dt: 0.0001, theta: 0.5 }), sine);
  check('keşif: çok adımlı koşuda sınır içinde kalır ve yazar', long.levels[0] === 312 && long.referenceSteps <= 20000 && /starts from 312/.test(long.notes.join()));
}
{
  const points = [{ size: 0.5, errors: { l2: 0.5 }, status: { l2: 'ok' } }, { size: 0.25, errors: { l2: 0.125 }, status: { l2: 'ok' } }, { size: 0.125, errors: { l2: 0.03125 }, status: { l2: 'ok' } }, { size: 0.0625, errors: { l2: 0.02 }, status: { l2: 'reference' } }];
  const a = E.pairRate(points, 0, 1, 'l2'), b = E.pairRate(points, 2, 0, 'l2');
  check('iki noktalı mertebe elle hesapla aynı (h², ardışık ve ardışık olmayan çift, ters sırayla)', Math.abs(a.rate - 2) < 1e-14 && Math.abs(b.rate - 2) < 1e-14 && b.coarse.size === 0.5 && b.fine.size === 0.125);
  check('iki noktalı mertebe: güvenilmeyen nokta ve aynı düzey reddedilir', E.pairRate(points, 2, 3, 'l2').rate === null && /acceptance/.test(E.pairRate(points, 2, 3, 'l2').reason) && E.pairRate(points, 1, 1, 'l2').rate === null);
  const study = E.spatialStudy(problem({}), sine);
  check('iki noktalı mertebe, ardışık çiftlerde Faz 4 hızlarıyla aynı', study.norms.l2.rates.every((r, i) => Math.abs(E.pairRate(study.points, i, i + 1, 'l2').rate - r) < 1e-12));
}

/* =============== Paket 3: yorum notları =============== */
const { errorNotes, DEVIATION } = require('./transient_notes.js');
const report = (pb, exact, extra = {}) => ({ exactProblem: '', run: analyse(pb, exact), space: E.spatialStudy(pb, exact), time: E.temporalStudy(pb, exact), ...extra });
const notesOf = (r, norm = 'l2') => errorNotes(r, norm, E.splitStatus(r.run, norm === 'h1' ? 'h1' : 'l2').show ? E.decompose(r.run.fields, r.run.t)[norm === 'h1' ? 'h1' : 'l2'] : null);
const ids = (r, norm) => notesOf(r, norm).map((n) => n.id);
const everything = [];
const collect = (r, norm = 'l2') => { everything.push(...notesOf(r, norm)); return ids(r, norm); };
{
  const clean = collect(report(problem({ p: 1, theta: 0.5, dt: 0.01 }), sine));
  check('temiz örnek: uyumsuzluk, kararsızlık, ret, †, sapma notu yok', !clean.some((id) => /rejected|incompatible|unstable|flagged|deviation|no-rate/.test(id)), clean.join(','));
  const neg = collect(report(cancelling, sine)), pos = collect(report(reinforcing, sine));
  check('götürme notu yalnız çapraz terim negatifken', neg.includes('cancellation') && !pos.includes('cancellation'));
  check('reddedilen tam çözüm notu', collect(report(cancelling, null, { exactProblem: 'it does not satisfy: initial' })).includes('exact-rejected') && !neg.includes('exact-rejected'));
  const jump = collect(report(problem({ T0: () => 1, theta: 0.5, p: 2 }), null));
  check('uyumsuz veri notu; kuramsal sapma ya da "oturmadı" notu çıkmaz', jump.includes('incompatible-data') && !jump.some((id) => /^(deviation|unsettled)/.test(id)), jump.join(','));
  const unstable = collect(report(problem({ n: 8, theta: 0, dt: 0.005 }), sine));
  check('kararsız Δt notu', unstable.includes('unstable-step') && !neg.includes('unstable-step'));
  const fine = report(problem({ p: 3, theta: 0.5 }), null), flagged = collect(fine);
  check('† notu yalnız † değer varken, sayısıyla', flagged.includes('reference-flagged') && !neg.includes('reference-flagged') && /^\d+ value\(s\)/.test(notesOf(fine).find((n) => n.id === 'reference-flagged').observation));
  const patch = problem({ n: 3, p: 2, alpha: Array(3).fill(0.7), theta: 0.75, T0: (x) => (x + 1) ** 2, left: D((t) => 1 + 1.4 * t), right: D((t) => 4 + 1.4 * t) });
  const exactPatch = collect(report(patch, E.timeExpression('(x+1)^2 + 1.4*t')));
  check('yuvarlama ve "mertebe yok" notları', ['rounding-level', 'no-rate-space', 'no-rate-time'].every((id) => exactPatch.includes(id)), exactPatch.join(','));

  /* Sapma ve oturmama kuralları elle kurulmuş çalışma sonuçlarıyla: eşik ve koşullar kesin sınanır */
  const base = report(problem({ theta: 0.5 }), sine);
  const fake = (which, observed, { settled = true, theta = 0.5, stiffness = 5, rates = [observed, observed] } = {}) => {
    const study = { ...base[which], theta, norms: { ...base[which].norms, l2: { rates, observed, settled } }, points: base[which].points.map((q) => ({ ...q, stiffness })) };
    return { ...base, [which]: study };
  };
  const has = (r, id) => ids(r).includes(id);
  check(`sapma notu yalnız |r − q| > ${DEVIATION} iken`, has(fake('time', 2.25), 'deviation-time') && has(fake('time', 1.7), 'deviation-time') && !has(fake('time', 2.15), 'deviation-time') && !has(fake('time', 1.85), 'deviation-time'));
  const stiffText = (r) => (notesOf(r).find((n) => n.id === 'deviation-time')?.possible.join(' ') || '').includes('stiff');
  check('sert mod açıklaması yalnız θ = 1/2 ve Δt·λ_max > 1 iken', stiffText(fake('time', 1.5)) && !stiffText(fake('time', 1.5, { stiffness: 0.5 })) && !stiffText(fake('time', 0.5, { theta: 1 })));
  check('oturmama notu: iki hız uyuşmuyor ya da tek hız', has(fake('space', 2, { settled: false, rates: [1.5, 2] }), 'unsettled-space') && has(fake('space', 2, { settled: false, rates: [null, 2] }), 'unsettled-space') && !has(fake('space', 2), 'unsettled-space'));
  everything.push(...notesOf(fake('time', 1.5)), ...notesOf(fake('time', 2.6)), ...notesOf(fake('space', 1, { settled: false })));
  for (const r of [report(cancelling, sine), report(problem({ n: 20, p: 2 }), null)]) for (const norm of ['l2', 'h1', 'max']) collect(r, norm);

  check(`her notta gözlem, en az bir olası açıklama ve en az bir sınama yolu var (${everything.length} not)`, everything.length > 20 && everything.every((n) => n.id && n.observation && n.possible.length >= 1 && n.test.length >= 1 && [...n.possible, ...n.test].every((t) => typeof t === 'string' && t.length > 5)));
  const forbidden = /\b(because|caused|causes|proves?|proof|guarantee[sd]?|certainly|definitely|must be|is wrong|incorrect|bug)\b/i;
  const bad = everything.flatMap((n) => [n.observation, ...n.possible, ...n.test]).filter((t) => forbidden.test(t));
  check('notlarda kesin teşhis ifadesi yok (yasaklı ifade listesi; anlamı elle gözden geçirilir)', bad.length === 0, bad.slice(0, 2).join(' | '));
}

console.log(failures ? `\n${failures} başarısız` : '\nTümü geçti');
process.exit(failures ? 1 : 0);
