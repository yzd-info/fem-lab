// transient_core.js'in FİZİKSEL biçimi: k(x), ρ(x), c_p(x), katman arayüzleri, Q(x,t), sıfır olmayan akı, Robin, P4,
// sınır koşulu matrisi, enerji dengesi.   node tests_transient_physics.js
//
// BEKLENEN DEĞERLER ÇEKİRDEKTEN GELMEZ: elle türetilmiş üretilmiş (manufactured) çözümler, kapalı biçim durağan katman
// çözümleri ve korunum yasaları. "Kabul sınırı" yazan her eşik bir sınama ölçütüdür; hata için kanıtlanmış bir üst sınır
// DEĞİLDİR.
const fs = require('fs');
const { transientHeat } = require('./transient_core.js');

const html = fs.readFileSync(__dirname + '/index.html', 'utf8');
const core = new Function(html.split('/*CORE-START*/')[1].split('/*CORE-END*/')[0]
  + '; return { shapeFunctions, shapeDerivatives, gaussLegendre, parseExpression, CONSTANTS };')();
const X = transientHeat(core);
const E = require('./transient_error.js').transientError(core, X);

let failures = 0;
function check(name, ok, info = '') { console.log(`${ok ? 'OK  ' : 'FAIL'} ${name} ${info}`); if (!ok) failures++; }
const vecDiff = (a, b) => Math.max(...a.map((v, i) => Math.abs(v - b[i])));
const errorOf = (f) => { try { f(); return ''; } catch (e) { return e.message; } };
const gauss = core.gaussLegendre(10);
const integrate = (f, a, b, panels = 40) => {
  let sum = 0;
  const h = (b - a) / panels;
  for (let e = 0; e < panels; e++) gauss.points.forEach((xi, q) => { sum += gauss.weights[q] * h / 2 * f(a + (e + (1 + xi) / 2) * h); });
  return sum;
};
function l2Error(r, exact) {
  const { mesh } = r, T = r.T[r.steps], t = r.times[r.steps];
  let sum = 0;
  for (let e = 0; e < mesh.n; e++) gauss.points.forEach((xi, q) => {
    const x = (e + (1 + xi) / 2) * mesh.h;
    sum += gauss.weights[q] * mesh.h / 2 * (X.valueAt(mesh, T, x) - exact(x, t)) ** 2;
  });
  return Math.sqrt(sum);
}
const rates = (errors) => errors.slice(1).map((e, i) => Math.log2(errors[i] / e));
const list = (v) => v.map((x) => x.toFixed(2)).join(', ');

const one = () => 1;
const dirichlet = (value) => ({ type: 'dirichlet', value: typeof value === 'function' ? value : () => value });
const convection = (h, value) => ({ type: 'convection', h, value: typeof value === 'function' ? value : () => value });
const flux = (value) => ({ type: 'flux', value: typeof value === 'function' ? value : () => value });
const insulated = { type: 'insulated' };
const layer = (to, k, rho, cp, constant = false) => ({ to, k: typeof k === 'function' ? k : () => k, rho: typeof rho === 'function' ? rho : () => rho,
  cp: typeof cp === 'function' ? cp : () => cp, constant });

/* ---------- 1. ÜRETİLMİŞ ÇÖZÜM ----------
   T = a(t) φ(x),  a = 1 + 0.5 sin 4t,  φ = sin(2x + 0.3) + 2
   k = 1 + x²,  ρ = 2 + x,  c_p = 1 + 0.5 sin x
   Q = ρ c_p a′ φ − a (k′ φ′ + k φ″)       (elle türetildi) */
const M = (() => {
  const a = (t) => 1 + 0.5 * Math.sin(4 * t), da = (t) => 2 * Math.cos(4 * t);
  const phi = (x) => Math.sin(2 * x + 0.3) + 2, dphi = (x) => 2 * Math.cos(2 * x + 0.3), ddphi = (x) => -4 * Math.sin(2 * x + 0.3);
  const k = (x) => 1 + x * x, dk = (x) => 2 * x, rho = (x) => 2 + x, cp = (x) => 1 + 0.5 * Math.sin(x);
  const T = (x, t) => a(t) * phi(x);
  const Q = (x, t) => rho(x) * cp(x) * da(t) * phi(x) - a(t) * (dk(x) * dphi(x) + k(x) * ddphi(x));
  /* Çubuğa giren akı q = k ∂T/∂n; n = −1 (solda), +1 (sağda). */
  const into = (side, t) => (side === 'left' ? -1 : 1) * k(side === 'left' ? 0 : 1) * a(t) * dphi(side === 'left' ? 0 : 1);
  const H = 3;
  const bc = (kind, side) => {
    const xb = side === 'left' ? 0 : 1;
    if (kind === 'D') return dirichlet((t) => T(xb, t));
    if (kind === 'N') return flux((t) => into(side, t));
    return convection(H, (t) => T(xb, t) + into(side, t) / H);       // q = h (T∞ − T) ⇒ T∞ = T + q/h
  };
  return { a, T, Q, k, rho, cp, into, bc,
    problem: (patch) => ({ L: 1, n: 4, p: 1, layers: [layer(1, k, rho, cp)], source: Q, theta: 0.5, dt: 0.001, tEnd: 0.1, T0: (x) => T(x, 0),
      left: bc('D', 'left'), right: bc('D', 'right'), ...patch }) };
})();

const COMBINATIONS = ['DD', 'DN', 'ND', 'NN', 'DR', 'RD', 'NR', 'RN', 'RR'];
const NAME = { D: 'Dirichlet', N: 'akı', R: 'Robin' };
const exactEnergy = (t) => integrate((x) => M.rho(x) * M.cp(x) * M.T(x, t), 0, 1);

for (const combo of COMBINATIONS) {
  const [l, r] = combo, title = `${combo} (${NAME[l]} – ${NAME[r]})`, bcs = { left: M.bc(l, 'left'), right: M.bc(r, 'right') };
  /* Uzayda mertebe p+1, P1–P4. Crank–Nicolson, Δt = 5e-6: zaman hatası ölçülen uzay hatasının altında kalır
     (bu, mertebenin p+1 çıkmasıyla birlikte doğrulanır). */
  const observed = [1, 2, 3, 4].map((p) => rates((p === 4 ? [2, 4, 8] : [4, 8, 16]).map((n) =>
    l2Error(X.solve(M.problem({ n, p, dt: 5e-6, tEnd: 0.05, ...bcs }), 0), M.T))).at(-1));
  check(`${title}: uzayda L² mertebesi p+1, P1–P4`, observed.every((v, i) => Math.abs(v - (i + 2)) < 0.3), list(observed));
  /* Zamanda mertebe: zamana bağlı Q ve sınır verisi. */
  for (const [theta, order] of [[1, 1], [0.5, 2]]) {
    const o = rates([0.02, 0.01, 0.005, 0.0025].map((dt) => l2Error(X.solve(M.problem({ n: 24, p: 4, theta, dt, tEnd: 0.4, ...bcs }), 0), M.T)));
    check(`${title}: zamanda mertebe ${order} (θ = ${theta}), zamana bağlı veri`, Math.abs(o.at(-1) - order) < 0.12, list(o));
  }
  /* Ayrık enerji dengesi: ΔE = Δt (kaynak + giren akılar), her adımda yuvarlama düzeyinde. */
  for (const theta of [1, 0.5]) {
    const res = X.solve(M.problem({ n: 8, p: 2, theta, dt: 0.005, tEnd: 0.3, ...bcs }), 0);
    const totals = X.balanceTotals(res, 0.005);
    check(`${title}: ayrık enerji dengesi (θ = ${theta})`, totals.relative < 1e-11 && Math.abs(totals.residual) < 1e-10, `en büyük bağıl ${totals.relative.toExponential(1)}`);
  }
  /* Uç akıları sürekli çözümün akısına yakınsar (tutarlı akı; Dirichlet ucunda atılan denklemden). Kabul sınırı 2e-3. */
  const fine = X.solve(M.problem({ n: 32, p: 3, dt: 2e-4, tEnd: 0.1, ...bcs }), 0);
  const mid = 0.1 - 1e-4;                                              // son adımın ortası (θ = ½ akısının zamanı)
  const gaps = ['left', 'right'].map((side) => Math.abs(fine.balance.steps.at(-1)[side] - M.into(side, mid)) / Math.abs(M.into(side, mid)));
  check(`${title}: giren uç akıları = k ∂T/∂n (işaret dahil)`, Math.max(...gaps) < 2e-3, gaps.map((v) => v.toExponential(1)).join(', '));
  const change = fine.balance.energy.at(-1) - fine.balance.energy[0], exact = exactEnergy(0.1) - exactEnergy(0);
  check(`${title}: depolanan enerji değişimi = ∫ρc_p T`, Math.abs(change - exact) < 1e-5 * Math.abs(exact), `${change.toFixed(7)} ↔ ${exact.toFixed(7)}`);
}

/* ---------- 2. TUTARLI VE DOĞRUDAN AKI ---------- */
{
  const dtFine = 2e-4, at = 0.1 - dtFine / 2, run = (n, p) => X.solve(M.problem({ n, p, dt: dtFine, tEnd: 0.1 }), 0);
  for (const p of [1, 2]) {
    const meshes = [4, 8, 16], direct = [], consistent = [];
    for (const n of meshes) {
      const pb = M.problem({ n, p }), r = run(n, p);
      const Tmid = r.T[r.steps].map((v, i) => (v + r.T[r.steps - 1][i]) / 2);
      direct.push(Math.abs(X.directEndFlux(pb, r, Tmid, 'right') - M.into('right', at)));
      consistent.push(Math.abs(r.balance.steps.at(-1).right - M.into('right', at)));
    }
    const rd = rates(direct), rc = rates(consistent);
    check(`P${p}: doğrudan uç akısı k ∂T_h/∂n yaklaşık O(h^p)`, Math.abs(rd.at(-1) - p) < 0.35, list(rd));
    check(`P${p}: tutarlı uç akısı doğrudan akıdan daha doğru`, consistent.every((v, i) => v < direct[i]), `${consistent.at(-1).toExponential(1)} < ${direct.at(-1).toExponential(1)}; mertebe ${list(rc)}`);
  }
}

/* ---------- 3. KATMAN ARAYÜZLERİ ----------
   Kapalı biçim: kaynaksız durağan durumda akı sabit, T parçalı doğrusal. T(0)=0, T(1)=1 ⇒ −akı = 1/Σ(Δx/k). */
{
  const layers = [layer(0.25, 1, 2, 3, true), layer(0.75, 10, 1, 1, true), layer(1, 0.5, 5, 2, true)];
  const q = 1 / (0.25 / 1 + 0.5 / 10 + 0.25 / 0.5);                    // sağdan giren akı = k ∂T/∂x
  const exact = (x) => (x <= 0.25 ? q * x : x <= 0.75 ? q * 0.25 + q * (x - 0.25) / 10 : q * 0.25 + q * 0.05 + q * (x - 0.75) / 0.5);
  const pb = { L: 1, n: 4, p: 1, layers, theta: 1, dt: 0.5, tEnd: 100, T0: () => 0, left: dirichlet(0), right: dirichlet(1) };
  const r = X.solve(pb, 0);
  check('arayüz: uzun süreli çözüm = parçalı doğrusal durağan çözüm (P1, arayüzler düğümde)', vecDiff(r.T[r.steps], r.mesh.x.map(exact)) < 1e-10);
  const steady = X.steadyState(pb, r);
  check('arayüz: steadyState aynı kapalı biçimi verir', steady.kind === 'unique' && vecDiff(steady.T, r.mesh.x.map(exact)) < 1e-12);
  const field = X.fluxField(pb, r, r.T[r.steps], 3).flatMap((s) => s.q);
  check('arayüz: akı −k ∂T_h/∂x bütün katmanlarda aynı (arayüzde süreklilik), eğim ise sıçrar',
    vecDiff(field, field.map(() => -q)) < 1e-10 && Math.abs(X.slopeAt(r.mesh, r.T[r.steps], 0, 1) / X.slopeAt(r.mesh, r.T[r.steps], 1, -1) - 10) < 1e-8);
  check('arayüz: uç akıları dengede (sağdan giren = soldan çıkan)', Math.abs(r.balance.steps.at(-1).right - q) < 1e-10 && Math.abs(r.balance.steps.at(-1).left + q) < 1e-10);
  const asm = X.assemble(pb);
  check('arayüz: her eleman kendi katmanının k ve ρc_p değerini alır', asm.elements.map((e) => e.k).join() === '1,10,10,0.5' && asm.elements.map((e) => e.c).join() === '6,1,1,10');
  const why = errorOf(() => X.solve({ ...pb, n: 3 }));
  check('arayüz eleman içine düşerse reddedilir ve uyumlu n söylenir', /interface falls inside an element/.test(why) && /4, 8, 12/.test(why), why);
  /* 2·0.3/3 kayan noktada 0.19999999999999998'dir: arayüzdeki elemanın katmanı uç noktadan değil ORTA noktadan
     seçilmelidir, yoksa yuvarlama yanlış katsayıyı verir. */
  const rounded = X.assemble({ L: 0.3, n: 3, p: 1, layers: [layer(0.2, 1, 1, 1, true), layer(0.3, 9, 1, 1, true)], left: dirichlet(0), right: dirichlet(1) });
  check('arayüz yuvarlamaya dayanıklı: L = 0.3, n = 3, sınır 0.2', rounded.elements.map((e) => e.k).join() === '1,1,9');
  check('hiçbir n uymuyorsa bu söylenir', /no mesh with at most/.test(errorOf(() => X.solve({ ...pb, layers: [layer(1 / Math.PI, 1, 1, 1), layer(1, 2, 1, 1)] }))));

  /* Süreksiz ρc_p ve k, iki uç yalıtılmış: toplam enerji TAM korunur, sıcaklık E/∫ρc_p'ye gider. */
  const closed = { ...pb, n: 8, p: 2, theta: 0.5, dt: 0.01, tEnd: 20, T0: (x) => Math.exp(-20 * (x - 0.2) ** 2), left: insulated, right: insulated };
  const c = X.solve(closed, 0), drift = Math.max(...c.balance.energy.map((e) => Math.abs(e - c.balance.energy[0])));
  check('yalıtılmış katmanlı çubuk: depolanan enerji korunur', drift < 1e-11 * c.balance.energy[0], drift.toExponential(1));
  const mass = 0.25 * 6 + 0.5 * 1 + 0.25 * 10, final = c.balance.energy[0] / mass;
  const long = X.solve({ ...closed, theta: 1, dt: 0.5, tEnd: 200 }, 0);
  check('yalıtılmış katmanlı çubuk: son sıcaklık = E(0)/∫ρc_p (N–N için yapay Dirichlet yok)', vecDiff(long.T[long.steps], long.T[long.steps].map(() => long.balance.energy[0] / mass)) < 1e-9,
    `${long.T[long.steps][0].toFixed(10)} ↔ ${(long.balance.energy[0] / mass).toFixed(10)} (CN koşusu ${final.toFixed(6)})`);
}

/* ---------- 4. PARÇALI KAYNAK ----------
   k = 1, Q = 2 yalnız [0, 0.5] elemanlarında, T(0)=T(1)=0. Durağan: T'' = −Q ⇒ sol yarıda −x² + 0.75x, sağda 0.25(1−x). */
{
  const exact = (x) => (x <= 0.5 ? -x * x + 0.75 * x : 0.25 * (1 - x));
  /* Kaynak katman sınırında sıçrar. Kuadratür noktaları elemanın İÇİNDE olduğundan eleman yükü tamdır. */
  const pb = { L: 1, n: 4, p: 2, layers: [layer(1, 1, 1, 1, true)], source: (x) => (x < 0.5 ? 2 : 0), theta: 1, dt: 0.1, tEnd: 20, T0: () => 0, left: dirichlet(0), right: dirichlet(0) };
  const r = X.solve(pb, 0);
  check('parçalı sabit kaynak (sıçrama düğümde): P2 durağan çözümü tam verir', vecDiff(r.T[r.steps], r.mesh.x.map(exact)) < 1e-10);
  check('parçalı kaynak: durağan akı dengesi ∫Q + q_sol + q_sağ = 0', Math.abs(r.balance.steps.at(-1).source - 1) < 1e-12 && Math.abs(r.balance.steps.at(-1).source + r.balance.steps.at(-1).left + r.balance.steps.at(-1).right) < 1e-10);
  const inside = X.solve({ ...pb, n: 3, tEnd: 0.1 }, 0);
  check('kaynak sıçraması eleman İÇİNDEYSE kuadratür uyarısı verilir', inside.warnings.some((w) => w.startsWith('Quadrature warning')) && inside.quadrature.source > 1e-3);
}

/* ---------- 5. NEUMANN–NEUMANN: zaman bağımlı problem tekil DEĞİL; durağan sorunun uyumluluğu ayrı ---------- */
{
  const base = { L: 2, n: 4, p: 3, layers: [layer(2, 1.5, 2, 1, true)], theta: 1, dt: 0.1, tEnd: 5, T0: (x) => 1 + x };
  const unbalanced = { ...base, left: flux(3), right: flux(-1) };
  const r = X.solve(unbalanced, 0), E = r.balance.energy;
  check('N–N, net giriş ≠ 0: zaman bağımlı çözüm tektir ve enerji net güçle doğrusal artar', Math.abs(E[r.steps] - E[0] - 2 * 5) < 1e-10, `ΔE = ${(E[r.steps] - E[0]).toFixed(12)}`);
  const none = X.steadyState(unbalanced, r);
  check('N–N, net giriş ≠ 0: durağan çözüm YOK diye raporlanır', none.kind === 'none' && Math.abs(none.net - 2) < 1e-12 && none.T === null);
  const balanced = { ...base, tEnd: 100, dt: 0.5, left: flux(3), right: flux(-3) };
  const s = X.solve(balanced, 0), family = X.steadyState(balanced, s);
  /* Durağan: k T' sabit = −3 ⇒ T = C − 2x; C başlangıç enerjisinden: ∫2·(C − 2x) dx = ∫2(1+x) dx = 8 ⇒ C = 4. */
  check('N–N, net giriş = 0: durağan çözüm sabit eklemeye kadar belirli; sabiti başlangıç enerjisi seçer', family.kind === 'family' && vecDiff(s.T[s.steps], s.mesh.x.map((x) => 4 - 2 * x)) < 1e-9 && vecDiff(family.T, s.T[s.steps]) < 1e-9);
  for (const theta of [0, 0.5, 1]) {
    const short = X.solve({ ...unbalanced, theta, dt: 0.001, tEnd: 0.1 }, 0);
    check(`N–N, θ = ${theta}: adım matrisi pozitif tanımlı, koşu tamamlanır`, short.steps === 100 && X.balanceTotals(short, 0.001).relative < 1e-11);
  }
}

/* ---------- 6. ROBIN'İN SINIR DURUMLARI VE İŞARETLER ---------- */
{
  const base = { L: 1, n: 8, p: 2, layers: [layer(1, 2, 1, 3, true)], theta: 0.5, dt: 0.01, tEnd: 0.5, T0: (x) => 5 * x * (1 - x) + 1, left: dirichlet(1) };
  const zero = X.solve({ ...base, right: convection(0, 100) }, 0), closed = X.solve({ ...base, right: insulated }, 0), noFlux = X.solve({ ...base, right: flux(0) }, 0);
  check('Robin h = 0 ≡ yalıtım ≡ q = 0 (bit düzeyinde)', vecDiff(zero.T[zero.steps], closed.T[closed.steps]) === 0 && vecDiff(noFlux.T[noFlux.steps], closed.T[closed.steps]) === 0);
  const fixed = X.solve({ ...base, right: dirichlet(4) }, 0);
  const gaps = [1e2, 1e4, 1e6, 1e8].map((h) => { const r = X.solve({ ...base, theta: 1, right: convection(h, 4) }, 0); const f = X.solve({ ...base, theta: 1, right: dirichlet(4) }, 0); return vecDiff(r.T[r.steps], f.T[f.steps]); });
  check('Robin h → ∞ Dirichlet çözümüne gider (fark ≈ 1/h)', gaps.every((v, i) => !i || v < gaps[i - 1] / 50) && gaps.at(-1) < 1e-6, gaps.map((v) => v.toExponential(1)).join(', '));
  const asm = X.assemble({ ...base, right: convection(7, 4) });
  check('Robin katkısı: H yalnız uç köşegeninde h, yükte h·T∞', asm.H.flat().filter((v) => v !== 0).length === 1 && asm.H.at(-1).at(-1) === 7 && X.loadVector(asm, 0).at(-1) === 28);
  const energy = (right) => { const r = X.solve({ ...base, T0: () => 1, right }, 0); return [r.balance.energy.at(-1) - r.balance.energy[0], r.balance.steps[0].right]; };
  check('işaret: pozitif akı ısıtır, negatif akı soğutur', energy(flux(5))[0] > 0 && energy(flux(-5))[0] < 0 && energy(flux(5))[1] === 5);
  check('işaret: T∞ > T iken taşınım ısıtır, T∞ < T iken soğutur', energy(convection(4, 9))[0] > 0 && energy(convection(4, -9))[0] < 0 && energy(convection(4, 9))[1] > 0 && energy(convection(4, -9))[1] < 0);
  check('işaret: pozitif kaynak ısıtır', (() => { const r = X.solve({ ...base, T0: () => 1, source: () => 3, right: insulated }, 0); return r.balance.energy.at(-1) > r.balance.energy[0] && Math.abs(r.balance.steps[0].source - 3) < 1e-12; })());
}

/* ---------- 7. YAYINIM BİÇİMİ ≡ MALZEME BİÇİMİ (sabit ρc_p) ----------
   α = k/(ρc_p); Q, h, q FİZİKSEL değerlerle verilir. */
{
  const rhoCp = 4, k = 6;
  const common = { L: 1, n: 5, p: 3, theta: 0.75, dt: 0.02, tEnd: 0.4, T0: (x) => Math.cos(x), source: (x, t) => 7 * x + t, left: flux((t) => 2 + t), right: convection(3, (t) => 5 - t) };
  const a = X.solve({ ...common, alpha: Array(5).fill(k / rhoCp), rhoCp }, 0);
  const b = X.solve({ ...common, layers: [layer(1, k, 2, 2, true)] }, 0);
  check('iki biçim aynı çözümü verir (kaynak, akı, taşınım birlikte)', vecDiff(a.T[a.steps], b.T[b.steps]) < 1e-12);
  check('enerji kayıtları ρc_p kadar ölçeklidir', Math.abs(a.balance.energy.at(-1) * rhoCp - b.balance.energy.at(-1)) < 1e-11 && Math.abs(a.balance.steps[3].left * rhoCp - b.balance.steps[3].left) < 1e-11);
}

/* ---------- 8. DEĞİŞKEN KATSAYIDA KUADRATÜR ---------- */
{
  const asm = X.assemble(M.problem({ n: 3, p: 4 }));
  const h = 1 / 3, shapes = (xi) => core.shapeFunctions(4, xi), slopes = (xi) => core.shapeDerivatives(4, xi);
  let gap = 0;
  asm.elements.forEach((element, e) => {
    for (let i = 0; i <= 4; i++) for (let j = 0; j <= 4; j++) {
      const m = integrate((x) => { const xi = 2 * (x - e * h) / h - 1; return M.rho(x) * M.cp(x) * shapes(xi)[i] * shapes(xi)[j]; }, e * h, (e + 1) * h, 8);
      const kk = integrate((x) => { const xi = 2 * (x - e * h) / h - 1; return M.k(x) * slopes(xi)[i] * slopes(xi)[j] * 4 / (h * h); }, e * h, (e + 1) * h, 8);
      gap = Math.max(gap, Math.abs(m - element.M[i][j]) / 0.3, Math.abs(kk - element.K[i][j]) / 30);
    }
  });
  check('P4, düzgün değişken katsayı: eleman M ve K, 8×10 noktalı bağımsız integralle uyuşur', gap < 1e-11, gap.toExponential(1));
  const smooth = X.solve(M.problem({ n: 4, p: 2 }), 0);
  check('düzgün veride kuadratür denetimi sessiz', smooth.quadrature.matrix < 1e-10 && smooth.quadrature.source < 1e-10 && !smooth.warnings.some((w) => w.startsWith('Quadrature')));
  const kink = X.solve({ ...M.problem({ n: 3, p: 2 }), layers: [layer(1, (x) => 1 + Math.abs(x - 0.5), one, one)], source: null }, 0);
  check('eleman içinde köşeli k: kuadratür uyarısı', kink.warnings.some((w) => w.startsWith('Quadrature warning')), kink.quadrature.matrix.toExponential(1));
}

/* ---------- 9. P4 ---------- */
{
  const h = 0.5, e4 = X.elementMatrices(4, h, 1);
  const sum = e4.M.flat().reduce((a, b) => a + b, 0), rows = Math.max(...e4.K.map((row) => Math.abs(row.reduce((a, b) => a + b, 0))));
  check('P4: Σ M = h, K satır toplamları 0, simetri', Math.abs(sum - h) < 1e-13 && rows < 1e-11 && vecDiff(e4.M.flat(), e4.M[0].map((_, j) => e4.M.map((r) => r[j])).flat()) < 1e-15);
  /* y⁴ + 12αt y² + 12α²t², ısı denkleminin çözümü: x'te 4. derece (V_h içinde), t'de 2. derece → CN zamanda tam değil;
     t'de doğrusal olan y³ + 6αty ise P3 ve P4'te yuvarlama düzeyinde temsil edilir. */
  const exact = (x, t) => (x + 1) ** 3 + 6 * (x + 1) * t;
  const r = X.solve({ L: 1, n: 3, p: 4, alpha: [1, 1, 1], rhoCp: 1, theta: 0.5, dt: 0.05, tEnd: 0.5, T0: (x) => exact(x, 0), left: dirichlet((t) => exact(0, t)), right: flux((t) => 12 + 6 * t) }, 0);
  check('P4 patch testi: tam temsil edilen çözüm, zamana bağlı Dirichlet ve akı', vecDiff(r.T[r.steps], r.mesh.x.map((x) => exact(x, 0.5))) < 1e-10);
  const big = X.solve(M.problem({ n: 64, p: 4, dt: 0.005, tEnd: 0.1 }), 0);
  check('P4, n = 64 (257 düğüm): sonlu ve doğru', l2Error(big, M.T) < 1e-4, l2Error(big, M.T).toExponential(1));
}

/* ---------- 10. KARARLILIK, BÜYÜK VE KÜÇÜK Δt ---------- */
{
  const base = { L: 1, n: 8, p: 2, layers: [layer(0.5, 1, 1, 1, true), layer(1, 4, 2, 1, true)], T0: (x) => Math.sin(Math.PI * x) + (x > 0.4 && x < 0.6 ? 1 : 0), left: dirichlet(0), right: convection(10, 0), theta: 0 };
  const cr = X.stability(X.assemble({ ...base, dt: 1, tEnd: 1 }), 0).dtCritical;
  const run = (factor) => { const dt = cr * factor; const r = X.solve({ ...base, dt, tEnd: dt * 400 }, 0); return Math.max(...r.T[r.steps].map(Math.abs)); };
  check('θ = 0, değişken malzeme + Robin: Δt = 0.98 Δt_cr sönümlü, 1.05 Δt_cr büyüyor', run(0.98) < 1.5 && run(1.05) > 1e3, `${run(0.98).toExponential(1)} / ${run(1.05).toExponential(1)}`);
  const huge = X.solve({ ...base, theta: 1, dt: 1000, tEnd: 5000 }, 0);
  check('θ = 1, çok büyük Δt: sınırlı kalır (kararlılık doğruluk demek değildir)', Math.max(...huge.T[huge.steps].map(Math.abs)) < 1e-6 && !huge.warnings.some((w) => w.includes('stability limit')));
  const tiny = X.solve({ ...base, theta: 1, dt: 1e-9, tEnd: 1e-7 }, 0);
  check('çok küçük Δt: koşu sonlu, enerji dengesi korunur', tiny.T[tiny.steps].every(Number.isFinite) && X.balanceTotals(tiny, 1e-9).relative < 1e-11);
}

/* ---------- 11. GEÇERSİZ GİRDİ ---------- */
{
  const good = M.problem({});
  const cases = [
    ['k bir yerde negatif', { layers: [layer(1, (x) => 1 - 2 * x, one, one)] }, /k must be positive/],
    ['k = 0', { layers: [layer(1, 0, 1, 1)] }, /k must be positive/],
    ['ρ ve c_p İKİSİ de negatif (çarpım pozitif)', { layers: [layer(1, 1, -1, -1)] }, /ρ must be positive/],
    ['c_p sonsuz', { layers: [layer(1, 1, 1, (x) => 1 / (x - 0.5))] }, /c_p must be positive and finite/],
    ['katman L’de bitmiyor', { layers: [layer(0.5, 1, 1, 1)] }, /end at x = L/],
    ['katman sonları artmıyor', { layers: [layer(0.5, 1, 1, 1), layer(0.5, 2, 1, 1), layer(1, 1, 1, 1)] }, /increasing/],
    ['katman yok', { layers: [] }, /At least one/],
    ['hem α hem katman', { alpha: [1, 1, 1, 1], rhoCp: 1 }, /not both/],
    ['kaynak fonksiyon değil', { source: 3 }, /function of \(x, t\)/],
    ['kaynak sonlu değil', { source: (x, t) => 1 / (t - 0.05) }, /source Q is not finite/],
    ['akı değeri sonlu değil', { right: flux((t) => (t > 0.05 ? NaN : 0)) }, /boundary value is not finite/],
    ['h < 0', { right: convection(-1, 0) }, /h ≥ 0/],
    ['θ aralık dışı', { theta: 1.2 }, /θ/],
    ['Δt = 0', { dt: 0 }, /Δt/]
  ];
  for (const [name, patch, pattern] of cases) {
    const message = errorOf(() => X.solve({ ...good, ...patch }));
    check(`geçersiz girdi: ${name}`, pattern.test(message), message);
  }
}

/* ---------- 12. HATA MODÜLÜ YENİ FİZİKTE ---------- */
{
  const exact = E.timeExpression('(1 + 0.5sin(4t))(sin(2x + 0.3) + 2)');
  for (const combo of COMBINATIONS) {
    const pb = M.problem({ n: 4, p: 2, left: M.bc(combo[0], 'left'), right: M.bc(combo[1], 'right') });
    const verdict = E.verifyExact(pb, exact, pb.tEnd);
    check(`${combo}: doğru analitik çözüm (değişken k, ρ, c_p, Q) denetimden geçer`, verdict.ok, verdict.reason);
  }
  const pb = M.problem({ n: 4, p: 2, left: M.bc('N', 'left'), right: M.bc('R', 'right') });
  const rejects = (name, patch, pattern) => { const v = E.verifyExact({ ...pb, ...patch }, exact, pb.tEnd); check(`analitik denetim reddeder: ${name}`, !v.ok && pattern.test(v.reason), v.reason); };
  rejects('kaynağın işareti ters', { source: (x, t) => -M.Q(x, t) }, /equation/);
  rejects('kaynak unutulmuş', { source: null }, /equation/);
  rejects('akının işareti ters', { left: flux((t) => -M.into('left', t)) }, /left boundary/);
  rejects('Robin T∞ yanlış', { right: convection(3, (t) => M.T(1, t)) }, /right boundary/);
  rejects('iki katman', { layers: [layer(0.5, M.k, M.rho, M.cp), layer(1, M.k, M.rho, M.cp)] }, /layer/);

  /* Yayınım biçiminde kaynak ve akı ρc_p'ye bölünerek denetlenir: u = x²t, α = 2, ρc_p = 5, Q = ρc_p (x² − 4t). */
  const dpb = { L: 1, n: 4, p: 2, alpha: Array(4).fill(2), rhoCp: 5, source: (x, t) => 5 * (x * x - 4 * t), theta: 0.5, dt: 0.01, tEnd: 0.1, T0: () => 0, left: flux(0), right: flux((t) => 5 * 2 * 2 * t) };
  const dv = E.verifyExact(dpb, E.timeExpression('x^2 t'), 0.1);
  check('yayınım biçimi + kaynak + akı: analitik çözüm kabul edilir', dv.ok, dv.reason);

  /* Gerçek hata ve uzay mertebesi: değişken katsayılı, kaynaklı, Robin uçlu problem; P1–P4. */
  for (const p of [1, 2, 3, 4]) {
    const q = M.problem({ n: 4, p, theta: 0.5, dt: 0.001, tEnd: 0.1, left: M.bc('D', 'left'), right: M.bc('R', 'right') });
    const study = E.spatialStudy(q, exact);
    check(`uzay çalışması (analitik, değişken katsayı, kaynak, Robin): P${p} L² mertebesi p+1, H¹ mertebesi p`,
      study.available && Math.abs(study.norms.l2.observed - (p + 1)) < 0.3 && Math.abs(study.norms.h1.observed - p) < 0.3,
      study.available ? `${study.norms.l2.observed?.toFixed(2)}, ${study.norms.h1.observed?.toFixed(2)}` : study.reason);
  }
  const q = M.problem({ n: 4, p: 2, theta: 1, dt: 0.01, tEnd: 0.2 }), time = E.temporalStudy(q, exact);
  check('zaman çalışması (zamana bağlı kaynak ve sınır): θ = 1 mertebesi 1', time.available && Math.abs(time.norms.l2.observed - 1) < 0.1, String(time.norms.l2.observed));
  const run = E.runError(q, X.solve(q, 0), exact), split = E.decompose(run.fields, q.tEnd);
  check('tek koşu: gerçek hata ve ayrışım özdeşliği yeni fizikte de sağlanır', run.kind === 'exact' && run.total.errors.l2 > 0 && split.l2.residual < 1e-9, split.l2.residual.toExponential(1));
  const numeric = E.runError(q, X.solve(q, 0), null);
  check('sayısal referans tahmini gerçek hatayla %5 içinde uyuşur (bu vaka için; genel garanti DEĞİL)',
    numeric.kind === 'reference' && Math.abs(numeric.total.errors.l2 / run.total.errors.l2 - 1) < 0.05, `${numeric.total.errors.l2.toExponential(3)} ↔ ${run.total.errors.l2.toExponential(3)}`);
  const hi = M.problem({ n: 4, p: 4, theta: 0.5, dt: 0.01, tEnd: 0.1 });
  check('P4 koşusunda referans derecesi 4', E.runError(hi, X.solve(hi, 0), null).reference.p === 4);

  /* Katmanlı malzemede çalışma ağları arayüzleri korur. */
  const layered = { L: 1, n: 5, p: 1, layers: [layer(0.2, 1, 1, 1, true), layer(1, 6, 2, 1, true)], theta: 0.5, dt: 0.01, tEnd: 0.1, T0: () => 0, left: dirichlet(0), right: flux(1) };
  const study = E.spatialStudy(layered, null);
  check('katmanlı malzeme: çalışma ağları uyumlu (5, 10), referans ve yarısı da uyumlu', study.available && study.points.map((v) => v.n).join() === '5,10' && study.reference.n % 5 === 0 && (study.reference.n / 2) % 5 === 0,
    study.available ? `${study.points.map((v) => v.n)} / ref ${study.reference.n}` : study.reason);
  check('uyumsuz yeniden ağlama reddedilir', /interface/.test(errorOf(() => E.remesh(layered, 7))));
  check('katmanlı koşunun hata özeti ve ağ × Δt keşfi çalışır', E.runError(layered, X.solve(layered, 0), null).total !== null && E.gridStudy(layered, null).available);
}

/* ---------- 13. ÇOK BÜYÜK h'DE ROBIN UÇ AKISI ----------
   q = h (T∞ − T_b) büyük h'de iki yakın sayının farkıdır ve yuvarlamayla bozulur. Referanslar bu ifadeyi KULLANMAZ:
   (a) h → ∞ ayrık çözümü, g = T∞ Dirichlet çözümüne gider (fark O(1/h)); o koşunun uyumlu akısı H içermez;
   (b) kapalı biçim durağan akı q = ΔT/(L/k + 1/h). */
{
  const ambient = (t) => 4 + Math.sin(3 * t);
  const base = (patch) => ({ L: 1, n: 8, p: 2, layers: [layer(1, 1, 1, 1, true)], theta: 1, dt: 0.01, tEnd: 0.2, T0: (x) => 1 + 3 * x, left: dirichlet(1), right: dirichlet(ambient), ...patch });
  const worstGap = (a, b, side) => Math.max(...a.balance.steps.map((st, i) => Math.abs(st[side] - b.balance.steps[i][side]) / Math.max(1, Math.abs(b.balance.steps[i][side]))));
  for (const [theta, p] of [[1, 1], [1, 2], [0.5, 3], [0.5, 4]]) {
    const limit = X.solve(base({ theta, p }), 0);
    const gaps = [1e14, 1e18, 1e30].map((h) => worstGap(X.solve(base({ theta, p, right: convection(h, ambient) }), 0), limit, 'right'));
    check(`h = 1e14, 1e18, 1e30: her adımın Robin akısı = Dirichlet sınırının uyumlu akısı (P${p}, θ = ${theta})`, Math.max(...gaps) < 1e-8, gaps.map((v) => v.toExponential(1)).join(', '));
  }
  {
    const mirrored = base({ left: dirichlet(ambient), right: dirichlet(1), T0: (x) => 4 - 3 * x });
    const limit = X.solve(mirrored, 0), both = X.solve({ ...mirrored, left: convection(1e18, ambient), right: convection(1e18, 1) }, 0);
    check('h = 1e18 iki uçta birden: iki akı da Dirichlet sınırıyla uyuşur', Math.max(worstGap(both, limit, 'left'), worstGap(both, limit, 'right')) < 1e-8);
    /* Kaynakla birlikte: büyük h·T∞ yanında kaynak yükü yuvarlamada yok olur; akı, yükü toplamdan geri çıkararak
       hesaplanmamalıdır. */
    const heated = base({ source: (x, t) => 40 + 25 * x * t }), heatedLimit = X.solve(heated, 0);
    const gaps = [1e18, 1e30].map((h) => worstGap(X.solve({ ...heated, right: convection(h, ambient) }, 0), heatedLimit, 'right'));
    check('h = 1e18, 1e30 ve sıfır olmayan kaynak: Robin akısı Dirichlet sınırıyla uyuşur', Math.max(...gaps) < 1e-8, gaps.map((v) => v.toExponential(1)).join(', '));
    const book = { L: 1, n: 8, p: 2, alpha: Array(8).fill(1.5), rhoCp: 4, theta: 1, dt: 0.01, tEnd: 0.2, T0: (x) => 1 + 3 * x, left: dirichlet(1), right: dirichlet(ambient) };
    check('h = 1e18, yayınım (α) biçimi', worstGap(X.solve({ ...book, right: convection(1e18, ambient) }, 0), X.solve(book, 0), 'right') < 1e-8);
  }
  for (const h of [1, 1e6, 1e12, 1e18, 1e30]) {
    const r = X.solve(base({ dt: 1000, tEnd: 100000, right: convection(h, 4) }), 0), q = 3 / (1 + 1 / h), got = r.balance.steps.at(-1).right;
    const totals = X.balanceTotals(r, 1000);
    check(`durağan Robin akısı = 3/(1 + 1/h), h = ${h}`, Math.abs(got - q) < 1e-8 * q, `${got} ↔ ${q}`);
    check(`h = ${h}: enerji dengesi kapanır`, totals.relative < 1e-8, totals.relative.toExponential(1));
  }
  /* Ters tehlike: iletkenliği çok büyük katmanda ORTA h. Burada götürmeyle bozulan, düğüm denklemi ifadesi olurdu
     (K T farkı). Yöntem bu durumda sınır koşulu ifadesinde KALMALI: kayıtlı akı, hesaplanan sıcaklıklardan
     h (T∞ − T_b) ile aynı olmalı. Mutlak doğruluk yalnız gerçekçi oranlarda iddia edilir: aşırı oranda SICAKLIĞIN
     kendisi duyarlık kaybeder (hata ≈ yuvarlama × oran) ve hiçbir akı ifadesi bunu geri getiremez (belgelenmiş sınır). */
  for (const ratio of [1e4, 1e6, 1e8, 1e12, 1e16]) {
    const r = X.solve({ ...base({ dt: 1000, tEnd: 100000, theta: 1 }), layers: [layer(0.5, 1, 1, 1, true), layer(1, ratio, 1, 1, true)], T0: () => 1, right: convection(5, 4) }, 0);
    const got = r.balance.steps.at(-1).right, fromTemperature = 5 * (4 - r.T[r.steps][r.mesh.count - 1]);
    check(`k oranı ${ratio}, h = 5: kayıtlı akı = hesaplanan sıcaklıktan h (T∞ − T_b)`, Math.abs(got - fromTemperature) < 1e-12 * Math.abs(fromTemperature), `${got} ↔ ${fromTemperature}`);
    if (ratio <= 1e6) {
      const q = 3 / (0.5 + 0.5 / ratio + 0.2);
      check(`k oranı ${ratio}, h = 5: Robin akısı kapalı biçime uyar`, Math.abs(got - q) < 1e-7 * q, `${got} ↔ ${q}`);
    }
  }
  /* Dirichlet ucunun uyumlu akısı H içermez; gerçekçi iletkenlik oranlarında doğrudur. Aşırı oranlardaki bozulma
     belgelenmiş bir sınırdır (docs/TRANSIENT.md) ve burada İDDİA EDİLMEZ. */
  for (const ratio of [1e4, 1e6]) {
    const r = X.solve({ ...base({ dt: 1000, tEnd: 100000 }), layers: [layer(0.5, 1, 1, 1, true), layer(1, ratio, 1, 1, true)], T0: () => 0, left: dirichlet(0), right: dirichlet(1) }, 0);
    const q = 1 / (0.5 + 0.5 / ratio), last = r.balance.steps.at(-1);
    check(`k oranı ${ratio}: iki Dirichlet ucunda uyumlu akı`, Math.abs(last.right - q) < 1e-5 * q && Math.abs(last.left + q) < 1e-5 * q, `${last.left}, ${last.right} ↔ ∓${q}`);
  }
  const closed = X.solve(base({ right: convection(0, 99) }), 0);
  check('h = 0: kayıtlı akı tam sıfır', closed.balance.steps.every((st) => st.right === 0));
}

console.log(failures ? `\n${failures} kontrol BAŞARISIZ` : '\nTümü geçti');
process.exit(failures ? 1 : 0);
