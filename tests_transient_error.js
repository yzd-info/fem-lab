// transient_error.js testleri (Faz 4: hata ölçüleri ve yakınsama):  node tests_transient_error.js
// Beklenen değerler modülden DEĞİL: elle hesaplanan ara değerleme hatası integralleri, kapalı biçim çözümler ve
// yakınsama kuramı.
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
const sci = (v) => (v === null ? '—' : v.toExponential(2));
const list = (v) => v.map((r) => (r === null ? '—' : r.toFixed(3))).join(', ');
const errorOf = (fn) => { try { fn(); return ''; } catch (e) { return e instanceof TypeError ? '' : e.message; } };
const D = (value) => ({ type: 'dirichlet', value: typeof value === 'function' ? value : () => value });
const C = (h, value) => ({ type: 'convection', h, value: () => value });
const problem = (patch) => {
  const pb = { L: 1, n: 4, p: 1, rhoCp: 1, theta: 0.5, dt: 0.005, tEnd: 0.1, T0: (x) => Math.sin(Math.PI * x), left: D(0), right: D(0), ...patch };
  if (!pb.alpha) pb.alpha = Array(pb.n).fill(1);
  return pb;
};

/* ---------- 1. Normlar: elle hesaplanan ara değerleme hataları ----------
   P1, u = x²: eleman içinde hata −s(h − s) → ‖e‖² = h⁵/30, |e|² = h³/3 (eleman başına), maks h²/4.
   P2, u = x³: hata s(s − h/2)(s − h) + ... → ‖e‖² = h⁷/840, |e|² = h⁵/20, maks h³/(12√3). Düğüm hatası ikisinde de 0. */
{
  const n = 5, L = 2, h = L / n;
  /* Örneklenen maksimumun alt sınırı türetilmiştir: tepede f' = 0 olduğundan en yakın örnek (uzaklık ≤ Δ/2) tepeden en
     çok |f''|·Δ²/8 aşağıdadır. Δ = h/40; |f''(tepe)| = 2 (x² hatası) ve √3·h (x³ hatası). */
  const spacing = h / 40;
  for (const [p, text, l2, h1, max, curvature] of [
    [1, 'x^2', Math.sqrt(n * h ** 5 / 30), Math.sqrt(n * h ** 3 / 3), h * h / 4, 2],
    [2, 'x^3', Math.sqrt(n * h ** 7 / 840), Math.sqrt(n * h ** 5 / 20), h ** 3 / (12 * Math.sqrt(3)), Math.sqrt(3) * h]]) {
    const mesh = solver.makeMesh(L, n, p), u = E.timeExpression(text), T = mesh.x.map((x) => u.at(0)(x));
    const e = E.errorExact(mesh, T, u, 0);
    check(`P${p} ara değerleme hatası, tam çözüme: L² elle hesaplanan değer`, rel(e.l2, l2) < 1e-10, `${sci(e.l2)} / ${sci(l2)}`);
    check(`P${p}: H¹ yarı normu elle hesaplanan değer`, rel(e.h1, h1) < 1e-7, `${sci(e.h1)} / ${sci(h1)}`);
    const lowest = max - curvature * spacing ** 2 / 8;
    check(`P${p}: örneklenen maksimum gerçek maksimumun altında, eksiği ≤ |f''|Δ²/8`, e.max <= max * (1 + 1e-12) && e.max >= lowest * (1 - 1e-9), `${e.max.toExponential(5)} ∈ [${lowest.toExponential(5)}, ${max.toExponential(5)}]`);
    check(`P${p}: düğüm hatası 0 iken L² ≠ 0 (yalnız düğümde ölçülseydi hata kaçardı)`, e.nodal < 1e-14 && e.l2 > 1e-4);
    check(`P${p}: kuadratür farkı yuvarlama düzeyinde`, e.quadrature < 1e-10, sci(e.quadrature));
    /* iki FEM fonksiyonunun farkı: ince ağda üst dereceden uzay u'yu TAM temsil eder */
    const fine = solver.makeMesh(L, 4 * n, p + 1), Tf = fine.x.map((x) => u.at(0)(x));
    const b = E.errorBetween(mesh, T, fine, Tf);
    check(`P${p}: iç içe ağda FEM–FEM farkı aynı değerleri verir (tam kuadratür)`, rel(b.l2, l2) < 1e-10 && rel(b.h1, h1) < 1e-10, `${sci(b.l2)}, ${sci(b.h1)}`);
  }
  check('iç içe olmayan ağlar reddedilir', /nested/.test(errorOf(() => E.errorBetween(solver.makeMesh(1, 3, 1), [0, 0, 0, 0], solver.makeMesh(1, 4, 1), [0, 0, 0, 0, 0]))));
  const pw = E.remesh(problem({ n: 2, alpha: [3, 7] }), 6);
  check('parçalı α sıklaştırmada tam taşınır; kat olmayan ağ reddedilir', pw.alpha.join() === '3,3,3,7,7,7' && /refine/.test(errorOf(() => E.remesh(problem({ n: 2, alpha: [3, 7] }), 5))));
}

/* ---------- 2. Tam çözümün denetimi ---------- */
const sine = 'exp(-pi^2*t)*sin(pi*x)';
const mu = (() => { let lo = Math.PI / 2 + 1e-12, hi = Math.PI; for (let i = 0; i < 200; i++) { const m = (lo + hi) / 2; if (2 * Math.sin(m) + 0.7 * m * Math.cos(m) > 0) lo = m; else hi = m; } return (lo + hi) / 2; })();
const robin = `3 + exp(-0.7*(${mu.toFixed(17)})^2*t)*sin((${mu.toFixed(17)})*(1 - x))`;
const robinProblem = (patch = {}) => problem({ alpha: undefined, n: 4, rhoCp: 3, left: C(6, 3), right: D(3), T0: (x) => 3 + Math.sin(mu * (1 - x)), ...patch });
{
  const verify = (pb, text) => E.verifyExact(pb, E.timeExpression(text), pb.tEnd);
  check('iki değişkenli ifade: t duyarlık kaybı olmadan okunur', (() => { const u = E.timeExpression('x + 3t^2'); return u.at(0.1234567890123456)(1) === 1 + 3 * 0.1234567890123456 ** 2; })());
  check('t sabiti ayrıştırıcıda kalıcı değil (başka alanlarda yine bilinmeyen simge)', core.CONSTANTS.t === undefined && errorOf(() => core.parseExpression('t').f(0)) !== '');
  check('boş ve bozuk ifade reddedilir', /Exact/.test(errorOf(() => E.timeExpression(''))) && /Exact/.test(errorOf(() => E.timeExpression('sin(x) + foo'))));
  const good = verify(problem({}), sine);
  check('doğru çözüm kabul edilir (Dirichlet)', good.ok, `bağıl denklem kalıntısı ${sci(good.relativeResidual)}`);
  check('doğru çözüm kabul edilir (taşınım, α = 0.7, ρc_p = 3)', verify(robinProblem({ alpha: Array(4).fill(0.7) }), robin).ok);
  check('doğru çözüm kabul edilir (yalıtılmış)', verify(problem({ left: { type: 'insulated' }, right: { type: 'insulated' }, T0: (x) => Math.cos(Math.PI * x) }), 'exp(-pi^2*t)*cos(pi*x)').ok);
  check('büyük sabit ötelemeli doğru çözüm kabul edilir (400 + sin)', verify(problem({ T0: (x) => 400 + Math.sin(Math.PI * x), left: D(400), right: D(400) }), `400 + ${sine}`).ok);
  const wrong = (name, pb, text, word) => { const r = verify(pb, text); check(`yanlış çözüm reddedilir: ${name}`, !r.ok && r.reason.includes(word), r.reason.slice(0, 90)); };
  wrong('sönüm hızı %0.7 yanlış (9.8 ≠ π²)', problem({}), 'exp(-9.8*t)*sin(pi*x)', 'equation');
  wrong('α yanlış', problem({ alpha: Array(4).fill(1.001) }), sine, 'equation');
  wrong('başlangıç koşulu', problem({ T0: (x) => 1.001 * Math.sin(Math.PI * x) }), sine, 'initial');
  wrong('Dirichlet değeri', problem({ right: D(1e-3) }), sine, 'right boundary');
  wrong('taşınım katsayısında ρc_p unutulmuş', robinProblem({ alpha: Array(4).fill(0.7), rhoCp: 1 }), robin, 'left boundary');
  wrong('yalıtılmış uç sağlanmıyor', problem({ left: { type: 'insulated' } }), sine, 'left boundary');
  wrong('sonlu olmayan ifade', problem({ T0: () => 0 }), 'ln(x - 2)', 'not finite');
  check('parçalı α için tam çözüm kabul edilmez', !verify(problem({ alpha: [1, 2, 1, 1] }), sine).ok && /piecewise/.test(verify(problem({ alpha: [1, 2, 1, 1] }), sine).reason));
}

/* ---------- 3. Uzay yakınsaması ---------- */
const exactSine = E.timeExpression(sine);
for (const p of [1, 2, 3]) {
  const pb = problem({ p });
  const withExact = E.spatialStudy(pb, exactSine), withReference = E.spatialStudy(pb, null);
  for (const [study, label] of [[withExact, 'tam çözüm'], [withReference, 'ince referans']]) {
    const l2 = study.norms.l2, h1 = study.norms.h1;
    check(`uzay P${p} (${label}): L² hızı ≈ ${p + 1}`, study.available && l2.observed !== null && Math.abs(l2.observed - (p + 1)) < 0.2, list(l2.rates));
    check(`uzay P${p} (${label}): H¹ hızı ≈ ${p}`, h1.observed !== null && Math.abs(h1.observed - p) < 0.2, list(h1.rates));
  }
  check(`uzay P${p}: referans türü doğru adlandırılır`, withExact.kind === 'exact' && withReference.kind === 'reference' && withReference.reference.p === 3 && !withExact.reference);
  /* Güvenilir işaretlenen her noktada referans tahmini, gerçek hatadan en çok REFERENCE_SHARE kadar sapmalı */
  let worst = 0, count = 0;
  for (const key of ['l2', 'h1']) withReference.points.forEach((q, i) => {
    if (q.status[key] === 'ok' && withExact.points[i].status[key] === 'ok') { count++; worst = Math.max(worst, rel(q.errors[key], withExact.points[i].errors[key])); }
  });
  check(`uzay P${p}: 'güvenilir' referans değerleri gerçek hatadan ≤ %2 sapar (${count} değer)`, count >= 4 && worst <= E.REFERENCE_SHARE, `${(100 * worst).toFixed(3)} %`);
}
{
  const coarse = E.spatialStudy(problem({ p: 3 }), null);
  check('P3, tam çözüm verilmeden (ince referansla karşılaştırma): en ince ağda referans yetersiz olduğunda nokta "reference" işaretlenir ve hıza katılmaz',
    coarse.points.at(-1).status.l2 === 'reference' && coarse.norms.l2.rates.at(-1) === null);
  const pw = problem({ n: 2, p: 1, alpha: [1, 3], T0: (x) => Math.sin(Math.PI * x) });
  const s = E.spatialStudy(pw, null);
  check('parçalı α: ağlar özgün ağın sıklaştırmasıdır ve L² hızı ≈ 2 (kesinti düğümde)', s.available && s.points.map((q) => q.n).join() === '2,4,8,16' && Math.abs(s.norms.l2.observed - 2) < 0.2, list(s.norms.l2.rates));
  const none = E.spatialStudy(problem({ n: 12, alpha: Array.from({ length: 12 }, (_, e) => 1 + e) }), null);
  check('parçalı α, n = 12, tam çözüm yok: çalışma "yok" ve nedeni yazılı', !none.available && /at least two meshes/.test(none.reason));
}

/* ---------- 4. Zaman yakınsaması ---------- */
for (const [theta, order] of [[1, 1], [0.5, 2], [0, 1]]) {
  const dt = theta === 0 ? 0.002 : 0.01;
  const study = E.temporalStudy(problem({ n: 4, p: 2, theta, dt }), exactSine);
  check(`zaman θ = ${theta}: L², H¹ ve maks hızı ≈ ${order} (aynı ağda referans)`, ['l2', 'h1', 'max'].every((k) => study.norms[k].observed !== null && Math.abs(study.norms[k].observed - order) < 0.15), list(study.norms.l2.rates));
  check(`zaman θ = ${theta}: kuramsal mertebe ${order}, bütün noktalar güvenilir`, study.theory.l2 === order && study.points.every((q) => q.status.l2 === 'ok') && study.kind === 'same-mesh reference');
  if (theta === 0.5) {
    const total = study.points.map((q) => q.total.l2), time = study.points.map((q) => q.errors.l2);
    check('toplam hata uzay hatasında doyar, zaman hatası küçülmeye devam eder (CN)', time[0] / time[2] > 12 && rel(total[1], total[2]) < 0.05 && total[2] > 50 * time[2], `zaman ${time.map(sci).join(' → ')}; toplam ${total.map(sci).join(' → ')}`);
  }
}
{ /* θ = 1, kaba ağ: zaman ve uzay hataları ters işaretli → Δt küçülürken TOPLAM hata büyür ve uzay hatasına yaklaşır */
  const pb = problem({ n: 4, p: 1, theta: 1, dt: 0.01 }), study = E.temporalStudy(pb, exactSine), total = study.points.map((q) => q.total.l2);
  const space = E.runError(pb, solver.solve(pb), exactSine).space.errors.l2;
  check('hataların götürmesi: toplam hata Δt küçülürken büyür, uzay hatasına yaklaşır; zaman hatası yine 1. mertebe', total[0] < total[1] && total[1] < total[2] && total[2] < space && space - total[2] < space - total[0] && Math.abs(study.norms.l2.observed - 1) < 0.1,
    `${total.map(sci).join(' → ')} (uzay ${sci(space)})`);
}
{
  const unstable = E.temporalStudy(problem({ n: 8, p: 1, theta: 0, dt: 0.005 }), null);
  check('θ = 0, kararsız Δt: o düzeyler "unstable", onlardan hız hesaplanmaz', unstable.points[0].unstable === true && unstable.points[0].errors === null && unstable.norms.l2.rates[0] === null);
  const long = E.temporalStudy(problem({ dt: 0.0001, tEnd: 0.1 }), null);
  check('çok adımlı koşu: çalışma sınır içinde daha kaba Δt\'den başlar ve bunu yazar', long.referenceSteps <= 20000 && long.points[0].steps === 312 && /starts from 312/.test(long.notes[0]));
  const jump = problem({ T0: () => 1 });
  check('uyumsuz başlangıç–Dirichlet verisi: kuramsal mertebe iddia edilmez', !E.temporalStudy(jump, null).applicability.applicable && !E.spatialStudy(jump, null).applicability.applicable && E.theoryNotes(problem({})).applicable);
}

/* ---------- 5. Tek koşunun özeti ve ayrım ---------- */
{
  const pb = problem({ n: 4, p: 1, theta: 1, dt: 0.01 }), result = solver.solve(pb);
  const exact = E.runError(pb, result, exactSine), estimate = E.runError(pb, result, null);
  check("tam çözümle: tür 'exact'; referanssız: tür 'reference'", exact.kind === 'exact' && estimate.kind === 'reference' && estimate.reference.n === 64 && estimate.reference.p === 3 && !exact.reference);
  for (const key of ['l2', 'h1', 'max']) check(`üçgen eşitsizliği (${key}): toplam ≤ zaman + uzay`, exact.total.errors[key] <= exact.time.errors[key] + exact.space.errors[key] + 1e-12);
  check('toplam normu zaman + uzay normlarının toplamı DEĞİL (normlar toplanmaz)', Math.abs(exact.total.errors.l2 - exact.time.errors.l2 - exact.space.errors.l2) > 1e-6, `${sci(exact.total.errors.l2)} vs ${sci(exact.time.errors.l2)} + ${sci(exact.space.errors.l2)}`);
  check('zaman parçası tam çözümden bağımsızdır (aynı ağda ölçülür)', exact.time.errors.l2 === estimate.time.errors.l2);
  check('referans tahmini gerçek toplam hataya ≤ %2 yakın', estimate.total.status.l2 === 'ok' && rel(estimate.total.errors.l2, exact.total.errors.l2) < 0.02 && estimate.total.status.h1 === 'ok' && rel(estimate.total.errors.h1, exact.total.errors.h1) < 0.02);
  check('hata geçmişi: t = 0 ve tEnd dahil; son değer özetle aynı', exact.history[0].t === 0 && exact.history.at(-1).t === pb.tEnd && rel(exact.history.at(-1).l2, exact.total.errors.l2) < 1e-12 && rel(estimate.history.at(-1).l2, estimate.total.errors.l2) < 1e-12);
  const direct = E.errorExact(result.mesh, result.T.at(-1), exactSine, pb.tEnd);
  check('özet, hesaplanan çözümün kendi hatasıdır', direct.l2 === exact.total.errors.l2);

  const big = problem({ n: 20, p: 2 }), none = E.runError(big, solver.solve(big), null);
  check('n = 20, tam çözüm yok: uzay/toplam "yok" (uydurulmaz), zaman parçası var, neden yazılı', none.total === null && none.space === null && none.history === null && none.time !== null && /four times/.test(none.notes.join()));
  const manySteps = problem({ dt: 0.00001, tEnd: 0.1 }), noTime = E.runError(manySteps, solver.solve(manySteps), exactSine);
  check('10 000 adım: zaman referansı için yer yok, yalnız toplam hata; neden yazılı', noTime.time === null && noTime.space === null && noTime.total !== null && /time reference/.test(noTime.notes.join()));

  /* Tam çözüm FEM uzayında ve zamanda doğrusal: bütün hatalar yuvarlama düzeyinde, hız TANIMSIZ */
  const patch = problem({ n: 3, p: 2, alpha: Array(3).fill(0.7), theta: 0.75, T0: (x) => (x + 1) ** 2, left: D((t) => 1 + 1.4 * t), right: D((t) => 4 + 1.4 * t) });
  const u = E.timeExpression('(x+1)^2 + 1.4*t');
  check('FEM uzayındaki tam çözüm doğrulanır', E.verifyExact(patch, u, patch.tEnd).ok);
  const r = E.runError(patch, solver.solve(patch), u), s = E.spatialStudy(patch, u), t = E.temporalStudy(patch, u);
  check('FEM uzayındaki tam çözüm: L² "rounding" işaretli', r.total.status.l2 === 'rounding' && r.time.status.l2 === 'rounding', `${sci(r.total.errors.l2)}`);
  check('FEM uzayındaki tam çözüm: uzay ve zaman hızları tanımsız (—), uydurulmaz', s.norms.l2.observed === null && t.norms.l2.observed === null && s.norms.l2.rates.every((v) => v === null));
  check('summarize: güvenilmez noktadan hız çıkmaz', E.summarize([{ size: 1, errors: { l2: 1, h1: 1, max: 1 }, status: { l2: 'ok', h1: 'ok', max: 'ok' } }, { size: 0.5, errors: { l2: 0.25, h1: 0.5, max: 0.25 }, status: { l2: 'reference', h1: 'ok', max: 'rounding' } }]).l2.rates[0] === null);
}

console.log(failures ? `\n${failures} başarısız` : '\nTümü geçti');
process.exit(failures ? 1 : 0);
