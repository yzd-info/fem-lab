// transient_core.js testleri (1B zamana bağlı ısı denklemi, Faz 1):  node tests_transient.js
// Beklenen değerler çekirdekten DEĞİL: kitabın sayfa 83–85'te basılı sayıları, elle yazılı matrisler ve kapalı biçim
// analitik çözümlerden gelir. Python tarafı için:  node tests_transient.js --solve '<JSON>'  (verification/transient_ref.py)
const fs = require('fs');
const { transientHeat } = require('./transient_core.js');

const html = fs.readFileSync(__dirname + '/index.html', 'utf8');
const core = new Function(html.split('/*CORE-START*/')[1].split('/*CORE-END*/')[0]
  + '; return { shapeFunctions, shapeDerivatives, gaussLegendre, solveLinear, luSolve };')();
const X = transientHeat(core);

const poly = (c) => (z) => c.reduce((acc, a, k) => acc + a * z ** k, 0);

/* Python karşılaştırması: sınır değerleri ve T₀ polinom katsayı listesi olarak gelir. */
if (process.argv[2] === '--solve') {
  const pb = JSON.parse(process.argv[3]);
  for (const side of ['left', 'right']) if (pb[side].value) pb[side].value = poly(pb[side].value);
  pb.T0 = poly(pb.T0);
  const r = X.solve(pb);
  console.log(JSON.stringify({ T: r.T, lambdaMax: r.stability.lambdaMax }));
  process.exit(0);
}

let failures = 0;
function check(name, ok, info = '') { console.log(`${ok ? 'OK  ' : 'FAIL'} ${name} ${info}`); if (!ok) failures++; }
const maxAbs = (v) => Math.max(...v.map(Math.abs));
const vecDiff = (a, b) => Math.max(...a.map((v, i) => Math.abs(v - b[i])));
const matDiff = (A, B) => (A.length === B.length ? Math.max(...A.map((row, i) => vecDiff(row, B[i]))) : Infinity);
const scale = (A, s) => A.map((row) => row.map((v) => v * s));
const dirichlet = (value) => ({ type: 'dirichlet', value: typeof value === 'function' ? value : () => value });
const convection = (h, value) => ({ type: 'convection', h, value: typeof value === 'function' ? value : () => value });
const insulated = { type: 'insulated' };
const base = (patch) => ({ L: 1, n: 4, p: 1, alpha: null, rhoCp: 1, theta: 0.5, dt: 0.01, tEnd: 0.1, T0: () => 0, left: dirichlet(0), right: dirichlet(0), ...patch });
const problem = (patch) => { const pb = base(patch); if (!pb.alpha) pb.alpha = Array(pb.n).fill(1); return pb; };

/* ---------- 1. Eleman ve global matrisler (elle yazılı) ---------- */
{
  const h = 0.4, a = 2.5, e1 = X.elementMatrices(1, h, a), e2 = X.elementMatrices(2, h, 1);
  check('P1: M^(e) = (h/6)[[2,1],[1,2]] (3.73)', matDiff(e1.M, scale([[2, 1], [1, 2]], h / 6)) < 1e-14);
  check('P1: K^(e) = (α/h)[[1,−1],[−1,1]] (3.74)', matDiff(e1.K, scale([[1, -1], [-1, 1]], a / h)) < 1e-13);
  check('P2: M^(e) = (h/30)[[4,2,−1],[2,16,2],[−1,2,4]]', matDiff(e2.M, scale([[4, 2, -1], [2, 16, 2], [-1, 2, 4]], h / 30)) < 1e-14);
  check('P2: K^(e) = (1/(3h))[[7,−8,1],[−8,16,−8],[1,−8,7]] (Örnek 3.3)', matDiff(e2.K, scale([[7, -8, 1], [-8, 16, -8], [1, -8, 7]], 1 / (3 * h))) < 1e-13);
  const e3 = X.elementMatrices(3, h, 1);
  check('P3: M^(e) = (h/1680)[[128,99,−36,19],…]', matDiff(e3.M, scale([[128, 99, -36, 19], [99, 648, -81, -36], [-36, -81, 648, 99], [19, -36, 99, 128]], h / 1680)) < 1e-13);
  const asm = X.assemble(problem({ n: 3, left: insulated, right: insulated }));
  check('üç lineer eleman: global M = (h/6)·üçlü köşegen [2,4,4,2]', matDiff(asm.M, scale([[2, 1, 0, 0], [1, 4, 1, 0], [0, 1, 4, 1], [0, 0, 1, 2]], 1 / 18)) < 1e-14);
}

/* ---------- 2. Kitap Örnek 3.6 (s. 82–85) ---------- */
const example36 = (patch = {}) => ({
  L: 0.1, n: 2, p: 1, alpha: [1.125e-5, 1.375e-5], rhoCp: 4e6, theta: 1, dt: 100, tEnd: 100,
  T0: () => 39.18, left: convection(100, 400), right: dirichlet(39.18), ...patch   // h̄ = 100/4e6 = 2.5e-5 m/s
});
{
  const asm = X.assemble(example36()), dt = 37, m = X.stepMatrices(asm, 1, dt);   // genel Δt: kitabın (3.107) simgesel biçimi
  check('Örnek 3.6 (3.107): 120 × sol taraf, genel Δt', matDiff(scale(m.lhs, 120), [
    [2 + 0.030 * dt, 1 - 0.027 * dt, 0], [1 - 0.027 * dt, 4 + 0.060 * dt, 1 - 0.033 * dt], [0, 1 - 0.033 * dt, 2 + 0.033 * dt]]) < 1e-12);
  check('Örnek 3.6 (3.107): 120 × sağ taraf matrisi [[2,1,0],[1,4,1],[0,1,2]]', matDiff(scale(m.rhs, 120), [[2, 1, 0], [1, 4, 1], [0, 1, 2]]) < 1e-12);
  check('Örnek 3.6 (3.107): 120 × Δt F = [1.2Δt, 0, 0]', vecDiff(X.loadVector(asm, 0).map((v) => 120 * dt * v), [1.2 * dt, 0, 0]) < 1e-12);
  const r = X.solve(example36()), sys = r.systems[0], s = (row) => (row === 2 ? 1 : 120);   // Dirichlet satırı ölçeklenmez (3.108)
  check('Örnek 3.6 (s. 85): sistem [[5,−1.7,0],[−1.7,10,−2.3],[0,0,1]]', matDiff(sys.A.map((row, i) => row.map((v) => v * s(i))), [[5, -1.7, 0], [-1.7, 10, -2.3], [0, 0, 1]]) < 1e-11);
  check('Örnek 3.6 (s. 85): sağ taraf [237.54, 235.08, 39.18]', vecDiff(sys.b.map((v, i) => v * s(i)), [237.54, 235.08, 39.18]) < 1e-10);
  check('Örnek 3.6: T1 = 62.157 °C (kitap, 3 ondalık)', Math.abs(r.T[1][0] - 62.157) < 5e-4, r.T[1][0].toFixed(5));
  check('Örnek 3.6: T2 = 43.086 °C (kitap, 3 ondalık)', Math.abs(r.T[1][1] - 43.086) < 5e-4, r.T[1][1].toFixed(5));
  check('Örnek 3.6: MAPLE 3.6 çıktısı (s. 86) 62.1572872001698, 43.0861388240289', vecDiff(r.T[1], [62.1572872001698, 43.0861388240289, 39.18]) < 1e-11);
  check('Örnek 3.6: kitap biçimindeki sistem, serbest bilinmeyenlerden bulunan çözümü sağlar', vecDiff(sys.A.map((row) => row.reduce((acc, a, j) => acc + a * r.T[1][j], 0)), sys.b) < 1e-10);
  const long = X.solve(example36({ tEnd: 20000 }));
  check('Örnek 3.6: T_L = 39.18 her adımda korunur', long.T.every((v) => v[2] === 39.18) && long.steps === 200);
}

/* ---------- 3. θ biçimleri (3.104) ---------- */
{
  const asm = X.assemble(example36()), dt = 100;
  const A = asm.A;
  check('θ = 0: sol tarafta yalnız tutarlı kütle matrisi kalır (s. 82 dipnotu)', matDiff(X.stepMatrices(asm, 0, dt).lhs, asm.M) === 0);
  check('θ = 1/2: sol = M + ½Δt(K+H), sağ = M − ½Δt(K+H)', (() => {
    const m = X.stepMatrices(asm, 0.5, dt);
    return matDiff(m.lhs, asm.M.map((r, i) => r.map((v, j) => v + 0.5 * dt * A[i][j]))) < 1e-18 && matDiff(m.rhs, asm.M.map((r, i) => r.map((v, j) => v - 0.5 * dt * A[i][j]))) < 1e-18;
  })());
  check('θ = 1: sağ tarafta yalnız kütle matrisi', matDiff(X.stepMatrices(asm, 1, dt).rhs, asm.M) === 0);
}

/* ---------- 4. Yakınsama: kapalı biçim analitik çözümler ----------
   L² hatası, düğüm değerleri değil T_h fonksiyonu üzerinden ölçülür (düğümlerde süperyakınsama hızı şişirebilir). */
const gauss = core.gaussLegendre(8);
function l2Error(r, exact) {
  let sum = 0;
  const { mesh } = r, T = r.T[r.T.length - 1], t = r.times[r.times.length - 1];
  for (let e = 0; e < mesh.n; e++) gauss.points.forEach((xi, q) => {
    const x = (e + (1 + xi) / 2) * mesh.h;
    sum += gauss.weights[q] * mesh.h / 2 * (X.valueAt(mesh, T, x) - exact(x, t)) ** 2;
  });
  return Math.sqrt(sum);
}
const rates = (errors) => errors.slice(1).map((e, i) => Math.log2(errors[i] / e));
const fmtList = (v) => v.map((x) => x.toFixed(3)).join(', ');

// 4a. İki uç Dirichlet: T = e^{−απ²t} sin πx
const sine = (x, t) => Math.exp(-(Math.PI ** 2) * t) * Math.sin(Math.PI * x);
// 4b. Kitabın koşul türleri (solda taşınım, sağda sabit sıcaklık), analitik mod: T = T_L + e^{−αμ²t} sin μ(L − x),
//     μ tan değil: x = 0'da α ∂T/∂x = h̄ (T − T_L) ⇒ tan(μL) = −αμ/h̄, μ ∈ (π/2L, π/L).
function robinMode(alpha, hbar, L) {
  let lo = Math.PI / (2 * L) + 1e-12, hi = Math.PI / L;
  for (let i = 0; i < 200; i++) {
    const mid = (lo + hi) / 2;
    if (hbar * Math.sin(mid * L) + alpha * mid * Math.cos(mid * L) > 0) lo = mid; else hi = mid;
  }
  return (lo + hi) / 2;
}
const TL = 3, muR = robinMode(1, 2, 1);
const robinLeft = (x, t) => TL + Math.exp(-muR * muR * t) * Math.sin(muR * (1 - x));
const robinRight = (x, t) => robinLeft(1 - x, t);          // UZANTI: aynı problemin aynalanmışı, taşınım sağ uçta
const convergenceCases = [
  ['Dirichlet–Dirichlet', sine, {}],
  ['taşınım (sol) – Dirichlet (sağ), kitabın koşulları', robinLeft, { left: convection(2, TL), right: dirichlet(TL) }],
  ['Dirichlet (sol) – taşınım (sağ), UZANTI', robinRight, { left: dirichlet(TL), right: convection(2, TL) }]
];
for (const [name, exact, bcs] of convergenceCases) {
  for (const p of [1, 2, 3]) {
    const errors = [2, 4, 8, 16].slice(0, p === 3 ? 3 : 4).map((n) =>
      l2Error(X.solve(problem({ n, p, theta: 0.5, dt: 2e-5, tEnd: 0.05, T0: (x) => exact(x, 0), ...bcs })), exact));
    const rate = rates(errors);
    check(`uzayda L² hızı ≈ ${p + 1}, P${p}, ${name}`, Math.abs(rate[rate.length - 1] - (p + 1)) < 0.2, fmtList(rate));
  }
  for (const [theta, order] of [[1, 1], [0.5, 2]]) {
    const errors = [0.01, 0.005, 0.0025, 0.00125].map((dt) =>
      l2Error(X.solve(problem({ n: 32, p: 3, theta, dt, tEnd: 0.1, T0: (x) => exact(x, 0), ...bcs })), exact));
    const rate = rates(errors);
    check(`zamanda L² hızı ≈ ${order}, θ = ${theta}, ${name}`, Math.abs(rate[rate.length - 1] - order) < 0.1, fmtList(rate));
  }
}
{ // θ = 0 zaman mertebesi: Δt kararlılık sınırının altında kalacak kadar kaba bir ağda, aynı ağın ince-zaman çözümüne göre
  const pb = (dt, theta) => problem({ n: 4, p: 1, theta, dt, tEnd: 0.08, T0: (x) => sine(x, 0) });
  const fine = X.solve(pb(0.08 / 20000, 0.5)).T.at(-1);
  const rate = rates([0.004, 0.002, 0.001, 0.0005].map((dt) => vecDiff(X.solve(pb(dt, 0)).T.at(-1), fine)));
  check('zamanda hız ≈ 1, θ = 0 (kararlı bölgede, aynı ağın yarı-ayrık çözümüne göre)', Math.abs(rate.at(-1) - 1) < 0.1, fmtList(rate));
}

/* ---------- 5. Tam temsil edilen üretilmiş çözümler (patch testi): zamana bağlı sınır değerleri dahil (UZANTI) ----------
   Isı denkleminin polinom çözümleri, y = x + 1:  y² + 2αt  ve  y³ + 6αty. t'de doğrusal ve x'te V_h içinde oldukları için
   her θ ve her Δt'de makine duyarlığında TAM çıkmalıdır. Sınır değerleri analitik ifadeden:
   taşınım −α ∂T/∂n = h̄ (T − T∞) ⇒ solda T∞ = T − α T_x/h̄, sağda T∞ = T + α T_x/h̄. */
{
  const alpha = 0.7, hbar = 1.9, rhoCp = 5;
  const solutions = [
    { p: 2, T: (x, t) => (x + 1) ** 2 + 2 * alpha * t, Tx: (x) => 2 * (x + 1) },
    { p: 3, T: (x, t) => (x + 1) ** 3 + 6 * alpha * t * (x + 1), Tx: (x, t) => 3 * (x + 1) ** 2 + 6 * alpha * t },
    { p: 3, T: (x, t) => (x + 1) ** 2 + 2 * alpha * t, Tx: (x) => 2 * (x + 1) },
    { p: 1, T: (x) => 4 - 3 * x, Tx: () => -3 }
  ];
  for (const s of solutions) {
    const end = (type, side, x) => (type === 'dirichlet' ? dirichlet((t) => s.T(x, t))
      : convection(hbar * rhoCp, (t) => s.T(x, t) + (side === 'left' ? -1 : 1) * alpha * s.Tx(x, t) / hbar));
    let worst = 0;
    for (const theta of [0.5, 0.75, 1, 0]) for (const [l, r] of [['dirichlet', 'dirichlet'], ['convection', 'dirichlet'], ['dirichlet', 'convection'], ['convection', 'convection']]) {
      const L = 1.5, n = 3, dt = theta === 0 ? 1e-3 : 0.13;   // θ = 0 koşullu kararlı: Δt küçük
      const res = X.solve(problem({ L, n, p: s.p, alpha: Array(n).fill(alpha), rhoCp, theta, dt, tEnd: 20 * dt, T0: (x) => s.T(x, 0), left: end(l, 'left', 0), right: end(r, 'right', L) }));
      res.T.forEach((T, k) => { worst = Math.max(worst, vecDiff(T, res.mesh.x.map((x) => s.T(x, res.times[k])))); });
    }
    check(`tam çözüm P${s.p}: ${s.p === 1 ? 'durağan doğrusal' : 'zamana bağlı polinom'}, 4 koşul çifti × θ ∈ {0, ½, ¾, 1}, bütün adımlar`, worst < 1e-9, worst.toExponential(1));
  }
}

/* ---------- 6. Eleman başına farklı α: durağan limit, seri dirençlerden kapalı biçim ---------- */
{
  const alpha = [2, 0.5, 4, 1], h = 0.25, hbar = 3, Tinf = 10, TR = 1;
  const res = X.solve(problem({ n: 4, alpha, theta: 1, dt: 5, tEnd: 500, T0: () => TR, left: convection(hbar, Tinf), right: dirichlet(TR) }));
  const R = alpha.reduce((acc, a) => acc + h / a, 0), flux = (Tinf - TR) / (1 / hbar + R);
  const exact = [Tinf - flux / hbar];
  alpha.forEach((a) => exact.push(exact.at(-1) - flux * h / a));
  check('parçalı α: durağan düğüm sıcaklıkları = seri direnç çözümü (akı sürekliliği)', vecDiff(res.T.at(-1), exact) < 1e-10, vecDiff(res.T.at(-1), exact).toExponential(1));
  const sealed = X.solve(problem({ n: 8, p: 2, theta: 0.5, dt: 0.01, tEnd: 1, T0: (x) => 1 + Math.cos(Math.PI * x) + x, left: insulated, right: insulated }));
  const total = (T) => sealed.M.reduce((acc, row) => acc + row.reduce((a, m, j) => a + m * T[j], 0), 0);   // 1ᵀ M T = ∫ T_h dx
  check('iki uç yalıtılmış: ∫T_h dx her adımda korunur', Math.max(...sealed.T.map((T) => Math.abs(total(T) - total(sealed.T[0])))) < 1e-12);
}

/* ---------- 7. Kararlılık ----------
   TANIMLI PROBLEM: ∂T/∂t − α ∂²T/∂x² = 0, x ∈ (0, 1), α = 1; iki uçta homojen Dirichlet T = 0.
   UZAY İŞLECİ: n = 8 eşit lineer eleman, TUTARLI kütle matrisi; serbest düğümlerde M Ṫ + K T = 0.
   Bu işlecin özçiftleri kapalı biçimdedir (montajdan bağımsız):
       v_k(j) = sin(kπ j h),   λ_k = (6α/h²) (1 − cos kπh) / (2 + cos kπh),   k = 1 … n−1
   Büyütme çarpanı g = (1 − (1−θ)Δtλ)/(1 + θΔtλ). KARARLILIK KOŞULU (θ < 1/2): Δt ≤ Δt_kr = 2/((1−2θ)λ_{n−1}).
   BAŞLANGIÇ VERİSİ: en yüksek mod v_{n−1}. Beklenen: Tᵐ = g^m v_{n−1}, yalnız "büyüyor/büyümüyor" değil, tam değer. */
{
  const n = 8, h = 1 / n, alpha = 1;
  const lambda = (k) => 6 * alpha / h ** 2 * (1 - Math.cos(k * Math.PI * h)) / (2 + Math.cos(k * Math.PI * h));
  const mode = (k) => Array.from({ length: n + 1 }, (_, j) => (j === 0 || j === n ? 0 : Math.sin(k * Math.PI * j * h)));
  const est = X.stability(X.assemble(problem({ n })), 0);
  check('λ_max (ikiye bölme) = kapalı biçim λ_{n−1}', Math.abs(est.lambdaMax / lambda(n - 1) - 1) < 1e-10, `${est.lambdaMax.toFixed(6)} / ${lambda(n - 1).toFixed(6)}`);
  check('θ = 0: Δt_kr = 2/λ_max; tutarlı kütle için kaba ağ sınırı h²/(6α)\'dan büyük', Math.abs(est.dtCritical * lambda(n - 1) / 2 - 1) < 1e-10 && est.dtCritical > h * h / (6 * alpha));
  const run = (theta, dt, steps, v) => X.solve(problem({ n, theta, dt, tEnd: steps * dt, T0: (x) => v[Math.round(x / h)] }));
  for (const theta of [0, 0.25]) for (const ratio of [0.95, 1.05]) {
    const dtcr = 2 / ((1 - 2 * theta) * lambda(n - 1)), dt = ratio * dtcr, steps = 40, v = mode(n - 1);
    const g = (1 - (1 - theta) * dt * lambda(n - 1)) / (1 + theta * dt * lambda(n - 1));
    const res = run(theta, dt, steps, v);
    const err = Math.max(...res.T.map((T, m) => vecDiff(T, v.map((x) => g ** m * x)) / Math.max(1, Math.abs(g) ** m)));
    check(`θ = ${theta}, Δt = ${ratio}·Δt_kr: Tᵐ = g^m v, g = ${g.toFixed(4)} (|g| ${Math.abs(g) > 1 ? '> 1 büyür' : '< 1 söner'}), 40 adım`,
      err < 1e-8 && (ratio > 1 ? Math.abs(g) > 1 && maxAbs(res.T.at(-1)) > 10 * maxAbs(v) * 0.5 : Math.abs(g) < 1 && maxAbs(res.T.at(-1)) < maxAbs(v)), err.toExponential(1));
    check(`θ = ${theta}, Δt = ${ratio}·Δt_kr: uyarı ${ratio > 1 ? 'verilir' : 'verilmez'}`, res.warnings.some((w) => /stability limit/.test(w)) === (ratio > 1));
  }
  // Genel başlangıç verisi: kararlı bölgede M-normu (‖T_h‖_L²) hiçbir adımda artmaz
  const rough = [0, 1, -0.4, 0.9, 0.2, -1, 0.7, 0.3, 0];
  const mNorm = (res, T) => Math.sqrt(res.M.reduce((acc, row, i) => acc + T[i] * row.reduce((a, m, j) => a + m * T[j], 0), 0));
  for (const [theta, ratio] of [[0, 0.999], [0.5, 1000], [0.75, 1000], [1, 1000]]) {
    const dt = ratio * 2 / lambda(n - 1), res = run(theta, dt, 200, rough);
    const norms = res.T.map((T) => mNorm(res, T));
    check(`θ = ${theta}, Δt = ${ratio}·(2/λ_max): ‖T_h‖_L² hiçbir adımda artmaz`, norms.every((v, i) => i === 0 || v <= norms[i - 1] * (1 + 1e-12)));
  }
  /* Genel veride kararsızlık yalnız sınırı aşan moddan gelir: M-dik izdüşüm c_m = vᵀM Tᵐ / vᵀM v, TAM olarak g^m c_0 olmalı
     (g = 1 − 1.05·2 = −1.1). Bu Δt'de diğer modların hepsi |g_k| < 1 koşulunu sağlar; testte ayrıca denetlenir. */
  const dtB = 1.05 * 2 / lambda(n - 1), blow = run(0, dtB, 200, rough), v = mode(n - 1);
  const dotM = (a, b) => blow.M.reduce((acc, row, i) => acc + a[i] * row.reduce((x, m, j) => x + m * b[j], 0), 0);
  const coeff = (T) => dotM(v, T) / dotM(v, v), c0 = coeff(blow.T[0]), gB = 1 - dtB * lambda(n - 1);
  check('θ = 0, Δt = 1.05·Δt_kr: yalnız en yüksek mod sınırın dışında', Array.from({ length: n - 2 }, (_, k) => Math.abs(1 - dtB * lambda(k + 1))).every((a) => a < 1) && Math.abs(gB) > 1);
  check('θ = 0, Δt = 1.05·Δt_kr, genel veri: kararsız modun katsayısı her adımda g^m c₀ (g = −1.1)',
    Math.abs(c0) > 1e-3 && blow.T.every((T, m) => Math.abs(coeff(T) / (gB ** m * c0) - 1) < 1e-8), `c₀ = ${c0.toExponential(2)}, ‖T²⁰⁰‖/‖T⁰‖ = ${(mNorm(blow, blow.T.at(-1)) / mNorm(blow, blow.T[0])).toExponential(2)}`);
}

/* ---------- 8. Girdi denetimi, uyarılar, sayısal sağlamlık ---------- */
{
  const bad = [
    ['θ > 1', { theta: 1.5 }], ['θ < 0', { theta: -0.1 }], ['Δt = 0', { dt: 0 }], ['süre Δt katı değil', { dt: 0.03, tEnd: 0.1 }], ['süre < Δt', { dt: 1, tEnd: 0.5 }],
    ['20000 adımdan fazla', { dt: 1e-6, tEnd: 1 }], ['p = 5 (desteklenmiyor)', { p: 5 }], ['p = 0', { p: 0 }], ['n = 65', { n: 65, alpha: Array(65).fill(1) }], ['n = 2.5', { n: 2.5, alpha: [1, 1] }],
    ['α sayısı eksik', { alpha: [1] }], ['α ≤ 0', { alpha: [1, 1, 0, 1] }], ['ρc_p ≤ 0', { rhoCp: 0 }], ['L < 0', { L: -1 }], ['h < 0', { left: convection(-1, 0) }],
    ['bilinmeyen koşul türü', { left: { type: 'radiation', value: () => 0 } }], ['sınır değeri fonksiyon değil', { left: { type: 'dirichlet', value: 3 } }],
    ['T₀ yok', { T0: undefined }], ['T₀ sonlu değil', { T0: (x) => 1 / x }], ['sınır değeri sonlu değil', { right: dirichlet((t) => (t > 0.05 ? NaN : 0)) }]
  ];
  for (const [name, patch] of bad) {
    let message = '';
    try { X.solve(problem(patch)); } catch (e) { message = e instanceof TypeError ? '' : e.message; }
    check(`geçersiz girdi reddedilir: ${name}`, message.length > 0);
  }
  check('süre = Δt katı, kayan nokta artığıyla (0.3/0.1) kabul edilir ve son zaman tam tEnd', (() => { const r = X.solve(problem({ dt: 0.1, tEnd: 0.3 })); return r.steps === 3 && r.times[3] === 0.3; })());
  const jump = X.solve(problem({ T0: () => 1 }));
  check('uyumsuz başlangıç–sınır verisi uyarılır, T⁰ değiştirilmez, t > 0\'da T_b uygulanır', jump.warnings.filter((w) => /disagree/.test(w)).length === 2 && jump.T[0][0] === 1 && jump.T[1][0] === 0);
  check('uyumlu veride uyarı yok', X.solve(problem({ T0: (x) => x * (1 - x) })).warnings.length === 0);
  const huge = X.solve(problem({ n: 64, p: 3, theta: 1, dt: 1e12, tEnd: 1e12, T0: () => 5, left: dirichlet(2), right: dirichlet(4) }));
  check('çok büyük Δt: sahte "tekil" hatası yok, sonuç durağan çözüm 2 + 2x', vecDiff(huge.T[1], huge.mesh.x.map((x) => 2 + 2 * x)) < 1e-6, vecDiff(huge.T[1], huge.mesh.x.map((x) => 2 + 2 * x)).toExponential(1));
  const single = X.solve(problem({ n: 1, T0: () => 0, left: dirichlet((t) => t), right: dirichlet(1) }));
  check('serbest bilinmeyen yok (tek eleman, iki uç Dirichlet) çalışır', single.T.at(-1)[0] === single.times.at(-1) && single.T.at(-1)[1] === 1);
  const quad = X.solve(problem({ n: 2, p: 2, T0: (x) => x * x, left: insulated, right: insulated }));
  check('valueAt: P2 uzayındaki x² eleman içinde tam', Math.abs(X.valueAt(quad.mesh, quad.T[0], 0.37) - 0.37 ** 2) < 1e-14 && Math.abs(X.valueAt(quad.mesh, quad.T[0], 1) - 1) < 1e-14);
  const started = Date.now();
  X.solve(problem({ n: 64, p: 3, theta: 0.5, dt: 1e-3, tEnd: 2, T0: (x) => sine(x, 0) }));
  const ms = Date.now() - started;
  check('başarım: n = 64, P3, 2000 adım 20 s altında', ms < 20000, `${ms} ms`);
}

console.log(failures ? `\n${failures} başarısız` : '\nTümü geçti');
process.exit(failures ? 1 : 0);
