/* =====================================================================
   transient_error.js — zamana bağlı ısı çözümü için HATA ÖLÇÜMÜ ve YAKINSAMA (Faz 4). DOM'a dokunmaz.
   Neden ayrı: çözücü (transient_core.js) DEĞİŞMEZ; burada yalnız onu farklı ağ ve Δt ile çağırıp sonuçları ölçeriz.

   İKİ REFERANS TÜRÜ — her sonuçta `kind` alanı bunu taşır, ekran buna göre adlandırır:
     'exact'      kullanıcının yazdığı kapalı biçim T(x,t). ÖNCE denklem, sınır ve başlangıç koşulları örnek noktalarda
                  sayısal olarak denetlenir (kanıt değil, sayısal tanıklık). Geçerse fark "gerçek hata"dır.
     'reference'  daha ince ayrıklaştırmayla AYNI ÇÖZÜCÜNÜN ürettiği çözüm. Fark yalnız ayrıklaştırma hatasının
                  TAHMİNİdir; modelde ya da çözücüde ortak bir yanlışı göremez. "Gerçek hata" diye adlandırılmaz.

   HATA AYRIMI (u: tam çözüm, u_h(t): yarı-ayrık çözüm (zaman tam), u_hΔt: hesaplanan çözüm):
       u_hΔt − u = (u_hΔt − u_h) + (u_h − u)
     ZAMAN parçası AYNI AĞDA, çok küçük Δt'li Crank–Nicolson referansıyla (u_h yerine) ölçülür: uzay hatası farkta yok olur.
     UZAY parçası zaman referansıyla hesaplanmış u_h ile tam çözümün ya da ince ağın farkıdır.
     Normlar TOPLANMAZ: yalnız üçgen eşitsizliği ‖toplam‖ ≤ ‖zaman‖ + ‖uzay‖ geçerlidir.

   REFERANSIN DOĞRULUĞU VARSAYILMAZ, TAHMİN EDİLİR: referans, bir kaba referansla (yarı sayıda adım ya da eleman)
   karşılaştırılır. Bu fark referans belirsizliğinin TAHMİNİdir; referans hatası için kanıtlanmış bir üst sınır değildir.
   Bir hata değeri ancak fark ≤ REFERENCE_SHARE × hata (%2) ise "güvenilir" işaretlenir. Bu bir KABUL ÖLÇÜTÜDÜR; ölçülen
   hatanın gerçek hatadan en çok %2 saptığını GARANTİ ETMEZ. Gerçek referans hatası bu tahmini aşmasaydı üçgen
   eşitsizliği norm sapmasını yaklaşık %2 ile, iki böyle noktadan bulunan hızın sapmasını yaklaşık
   log2((1+0.02)/(1−0.02)) ≈ 0.06 ile sınırlardı; bu koşul genel olarak kanıtlanmış değildir. Referans tabanlı değerlerin
   gerçek hatayla %2 içinde uyuştuğu yalnız tests_transient_error.js'te SINANAN durumlar için doğrulanmıştır.

   KUADRATÜR: iki FEM fonksiyonunun farkı, iç içe ince ağın her elemanında polinomdur (≤ 6. derece) → 5 noktalı Gauss TAM.
   Tam çözümle fark polinom değildir → 8 nokta, 12 noktayla farkı raporlanır. "Maksimum" hata örneklerden alınır: ALT tahmin.
   BÖLÜM HARİTASI: 1. sabitler · 2. iki değişkenli ifade · 3. tam çözümün denetimi · 4. normlar · 5. referanslar ·
   6. hız · 7. tek koşunun hata özeti · 8. uzay çalışması · 9. zaman çalışması · 10. hata ayrışımı (Faz 5)
   ===================================================================== */
(function (root) {
'use strict';

/* ---------- 1. SABİTLER ---------- */
const REFERENCE_SHARE = 0.02;          // referans belirsizliği / ölçülen hata (yukarıdaki gerekçe)
/* Yuvarlama tabanı: binlerce adımda birikim ~ N·ε ≈ 4000 × 2e-16 ≈ 1e-12; bir basamak payla 1e-11 × çözüm ölçeği.
   Bunun altındaki farklar hata değil yuvarlamadır; hız hesabına katılmaz. Türevde 1/h ile büyür. */
const ROUNDING = 1e-11;
const SETTLED = 0.1;                   // SEZGİSEL: son iki hız bundan yakınsa "oturmuş" denir (yalnız açıklama metnini etkiler)
const MAX_ELEMENTS = 64, MAX_STEPS = 20000, REFERENCE_DEGREE = 3;
const TIME_LEVELS = 3, TIME_REFERENCE = 64;   // Δt, Δt/2, Δt/4 ve Δt/64'lük referans: CN hatası en ince düzeyin ~1/256'sı
const SPACE_STEPS = [2000, 8000, 20000];      // uzay çalışmasında zaman adımı sayısı; yetmezse büyütülür
const KEYS = ['l2', 'h1', 'max'];

function transientError(core, solver) {
  const { shapeFunctions, shapeDerivatives, gaussLegendre, parseExpression, CONSTANTS } = core;
  const EXACT_RULE = gaussLegendre(8), CHECK_RULE = gaussLegendre(12), FEM_RULE = gaussLegendre(5);
  const finite = (v, what) => { if (!Number.isFinite(v)) throw new Error(`${what} is not finite.`); return v; };

  /* ---------- 2. İKİ DEĞİŞKENLİ İFADE ---------- */

  /* Statik ayrıştırıcı yalnız x değişkenini bilir, SABİTLERİ ise tablodan okur. t'yi her zaman değeri için o andaki
     sabit olarak tanımlayıp ifadeyi yeniden ayrıştırırız: ayrıştırıcı (ve güvenlik beyaz listesi) değişmez, sayı metne
     çevrilmediği için duyarlık kaybı olmaz. Sabit hemen silinir; başka alanlarda t yine "bilinmeyen simge"dir. */
  function timeExpression(text) {
    const s = String(text ?? '').trim();
    if (!s) throw new Error('Exact solution: enter an expression in x and t.');
    const cache = new Map();
    const parseAt = (t) => {
      CONSTANTS.t = [t, 't'];
      try { return parseExpression(s); }
      catch (e) { throw new Error(`Exact solution: ${e.message}`); }
      finally { delete CONSTANTS.t; }
    };
    const tex = parseAt(0).tex;
    const at = (t) => {
      if (!cache.has(t)) { if (cache.size > 4000) cache.clear(); cache.set(t, parseAt(t).f); }
      return cache.get(t);
    };
    return { text: s, tex, at };
  }

  /* 4. mertebe merkezi farklar: türev, kullanıcıdan istenmez (yanlış yazılabilir). */
  const d1 = (f, z, d) => (-f(z + 2 * d) + 8 * f(z + d) - 8 * f(z - d) + f(z - 2 * d)) / (12 * d);
  const d2 = (f, z, d) => (-f(z + 2 * d) + 16 * f(z + d) - 30 * f(z) + 16 * f(z - d) - f(z - 2 * d)) / (12 * d * d);
  const slopeStep = (L) => 1e-4 * L;

  /* ---------- 3. TAM ÇÖZÜMÜN DENETİMİ ---------- */

  /* Denetlenen denklem, çözücünün kullandığı biçimdedir:  c ∂u/∂t = ∂/∂x(k ∂u/∂x) + Q.
     Yayınım biçimi: c = 1, k = α (sabit), kaynak ve akılar ρc_p'ye bölünür. Malzeme biçimi: c = ρ(x)c_p(x), k = k(x). */
  function strongForm(pb) {
    if (pb.layers) {
      const layer = pb.layers[0];
      return { c: (x) => layer.rho(x) * layer.cp(x), k: layer.k, scale: 1 };
    }
    const alpha = pb.alpha[0];
    return { c: () => 1, k: () => alpha, scale: 1 / pb.rhoCp };
  }

  /* Neden: kullanıcının yazdığı ifade ancak PROBLEMİN çözümüyse "gerçek hata" denebilir. Başlangıç ve Dirichlet koşulları
     kapalı biçimdir, yalnız yuvarlama beklenir (1e-9 × ölçek). Denklem ve türevli koşullar sonlu farkla sınanır; kabul
     sınırı farkın kendi belirsizliğinden gelir: δ ve 2δ adımlarının farkı (4. mertebede δ'daki gerçek hatanın ~15 katı) +
     yuvarlama payı (64·ε·|T|/δ^k). Rastgele olmayan, düzgün ızgaraya düşmeyen noktalarda sınanır. Bu SAYISAL TANIKLIKTIR,
     kanıt değildir. */
  function verifyExact(pb, exact, tEnd) {
    const fail = (reason, checks = []) => ({ ok: false, reason, checks });
    if (pb.layers && pb.layers.length > 1)
      return fail('there is more than one material layer. One closed-form expression cannot be checked against the interface conditions here, so no exact solution is accepted for layered materials.');
    if (!pb.layers && !pb.alpha.every((a) => a === pb.alpha[0]))
      return fail('α differs between elements. One closed-form expression cannot represent the interface conditions, so no exact solution is accepted for piecewise α.');
    const L = pb.L, eps = Number.EPSILON, form = strongForm(pb);
    const U = (x, t) => exact.at(t)(x);
    const fractions = [0.0713, 0.1931, 0.3317, 0.4609, 0.5893, 0.7193, 0.8461, 0.9377];
    const xs = fractions.map((r) => r * L), ts = [0.0537, 0.217, 0.463, 0.731, 0.977].map((r) => r * tEnd);
    let scale = 0;
    for (const x of [0, ...xs, L]) for (const t of [0, ...ts, tEnd]) {
      const v = U(x, t);
      if (!Number.isFinite(v)) return fail(`the expression is not finite at x = ${x}, t = ${t}.`);
      scale = Math.max(scale, Math.abs(v));
    }
    const size = Math.max(scale, 1), checks = [];
    const add = (name, measured, limit) => checks.push({ name, measured, limit, ok: Number.isFinite(measured) && measured <= limit });

    const start = [0, ...xs, L].map((x) => Math.abs(U(x, 0) - pb.T0(x)));
    add('initial condition |u(x,0) − T₀(x)|', Math.max(...start), 1e-9 * Math.max(size, ...xs.map((x) => Math.abs(pb.T0(x)))));

    const dx = 1e-3 * L, dt = 1e-3 * tEnd;
    let residual = 0, allowance = 0, magnitude = 0;
    for (const x of xs) for (const t of ts) {
      const time = (z) => U(x, z), space = (z) => U(z, t);
      const c = form.c(x), k = form.k(x), source = pb.source ? pb.source(x, t) * form.scale : 0;
      /* (k u_x)_x = k′ u_x + k u_xx; k′ de aynı sonlu farkla (sabit k'de 0). */
      const dk = d1(form.k, x, dx), ut = d1(time, t, dt), ux = d1(space, x, dx), uxx = d2(space, x, dx);
      const spread = c * Math.abs(ut - d1(time, t, 2 * dt)) + k * Math.abs(uxx - d2(space, x, 2 * dx))
        + Math.abs(dk) * Math.abs(ux - d1(space, x, 2 * dx)) + Math.abs(ux) * Math.abs(dk - d1(form.k, x, 2 * dx));
      const rounding = 64 * eps * (size * (c / dt + k / (dx * dx) + Math.abs(dk) / dx) + Math.abs(source) + Math.abs(ux) * k / dx);
      const limit = 2 * spread + rounding;
      const r = Math.abs(c * ut - dk * ux - k * uxx - source);
      /* En kötü ORAN raporlanır: her noktanın kendi belirsizliği vardır. */
      if (allowance === 0 || r / limit > residual / allowance) { residual = r; allowance = limit; }
      magnitude = Math.max(magnitude, c * Math.abs(ut), k * Math.abs(uxx), Math.abs(source));
    }
    add('equation: storage − diffusion − source (worst sample)', residual, allowance);

    for (const side of ['left', 'right']) {
      const bc = pb[side], xb = side === 'left' ? 0 : L, outward = side === 'left' ? -1 : 1, k = form.k(xb);
      let worst = 0, bound = 0;
      for (const t of ts) {
        const space = (z) => U(z, t), u = U(xb, t);
        let r, limit;
        if (bc.type === 'dirichlet') {
          const g = bc.value(t);
          r = Math.abs(u - g); limit = 1e-9 * Math.max(size, Math.abs(g));
        } else {
          /* k ∂u/∂n = q (çubuğa giren akı);  taşınımda q = h (T∞ − u),  yalıtımda q = 0. */
          const slope = d1(space, xb, dx), spread = Math.abs(slope - d1(space, xb, 2 * dx));
          const hbar = bc.type === 'convection' ? bc.h * form.scale : 0;
          const q = bc.type === 'flux' ? bc.value(t) * form.scale : bc.type === 'convection' ? hbar * (bc.value(t) - u) : 0;
          r = Math.abs(k * outward * slope - q);
          limit = k * (2 * spread + 64 * eps * size / dx) + 1e-9 * (Math.abs(q) + hbar * size);
        }
        if (!Number.isFinite(r)) return fail(`the ${side} boundary condition cannot be evaluated.`, checks);
        if (bound === 0 || r / limit > worst / bound) { worst = r; bound = limit; }
      }
      add(`${side} boundary condition (${bc.type})`, worst, bound);
    }
    const bad = checks.filter((c) => !c.ok);
    return { ok: !bad.length, checks, relativeResidual: magnitude ? residual / magnitude : 0,
      reason: bad.length ? `it does not satisfy: ${bad.map((c) => c.name).join('; ')}.` : '' };
  }

  /* ---------- 4. NORMLAR ---------- */

  /* FEM fonksiyonunun eleman e içindeki değeri ve türevi; ξ ∈ [−1, 1]. Çözücünün kendi tabanı. */
  function local(mesh, T, e, xi) {
    const N = shapeFunctions(mesh.p, xi), dN = shapeDerivatives(mesh.p, xi);
    let value = 0, slope = 0;
    mesh.connectivity[e].forEach((I, a) => { value += N[a] * T[I]; slope += dN[a] * T[I]; });
    return { value, slope: slope * 2 / mesh.h };
  }
  function evaluate(mesh, T, x) {
    const e = Math.min(Math.max(Math.floor(x / mesh.h), 0), mesh.n - 1);
    return local(mesh, T, e, 2 * (x - e * mesh.h) / mesh.h - 1);
  }

  /* Ortak norm hesabı: `mesh` üzerinde eleman eleman; difference(e, ξ, x) → { value, slope } farkı verir. */
  function integrate(mesh, rule, difference) {
    let l2 = 0, h1 = 0;
    for (let e = 0; e < mesh.n; e++) rule.points.forEach((xi, q) => {
      const d = difference(e, xi, (e + (1 + xi) / 2) * mesh.h), w = rule.weights[q] * mesh.h / 2;
      l2 += w * d.value * d.value;
      h1 += w * d.slope * d.slope;
    });
    return { l2: Math.sqrt(l2), h1: Math.sqrt(h1) };
  }
  function sampledMax(mesh, difference, count = 41) {
    let worst = 0;
    for (let e = 0; e < mesh.n; e++) for (let s = 0; s < count; s++) {
      const xi = -1 + 2 * s / (count - 1);
      worst = Math.max(worst, Math.abs(difference(e, xi, (e + (1 + xi) / 2) * mesh.h).value));
    }
    return worst;
  }

  /* Tam çözüme hata. Hata yalnız düğümlerde ÖLÇÜLMEZ: L² ve H¹ eleman içinde integre edilir. quadrature: 8 ve 12 noktalı
     kuralların bağıl farkı; derivative: tam çözümün sayısal türevinin H¹'e katabileceği belirsizlik. */
  function errorExact(mesh, T, exact, t) {
    const u = exact.at(t), d = slopeStep(mesh.L);
    const difference = (e, xi, x) => {
      const h = local(mesh, T, e, xi);
      return { value: h.value - finite(u(x), 'The exact solution'), slope: h.slope - d1(u, x, d) };
    };
    const norms = integrate(mesh, EXACT_RULE, difference), check = integrate(mesh, CHECK_RULE, difference);
    let uncertainty = 0;
    for (let e = 0; e < mesh.n; e++) for (const xi of [-0.7, 0.1, 0.8]) {
      const x = (e + (1 + xi) / 2) * mesh.h;
      uncertainty = Math.max(uncertainty, Math.abs(d1(u, x, d) - d1(u, x, 2 * d)));
    }
    return { ...norms, max: sampledMax(mesh, difference), nodal: Math.max(...mesh.x.map((x, j) => Math.abs(T[j] - u(x)))),
      quadrature: Math.max(...['l2', 'h1'].map((k) => (check[k] ? Math.abs(norms[k] - check[k]) / check[k] : 0))),
      derivative: uncertainty * Math.sqrt(mesh.L) };
  }

  /* İki FEM çözümünün farkı. İnce ağ kabanın iç içe bölünmesi olmalı: aksi halde kaba fonksiyon ince elemanın içinde
     kırılır ve Gauss kuralı tam olmaz. Düğüm farkı KABA ağın düğümlerinde alınır. */
  function errorBetween(mesh, T, fine, Tfine) {
    if (fine.n % mesh.n !== 0 || Math.abs(fine.L - mesh.L) > 1e-12 * mesh.L) throw new Error('The reference mesh must be a nested refinement of the mesh.');
    const ratio = fine.n / mesh.n;
    const difference = (e, xi) => {
      const coarse = Math.floor(e / ratio), eta = -1 + 2 * ((e - coarse * ratio) + (1 + xi) / 2) / ratio;
      const a = local(mesh, T, coarse, eta), b = local(fine, Tfine, e, xi);
      return { value: a.value - b.value, slope: a.slope - b.slope };
    };
    return { ...integrate(fine, FEM_RULE, difference), max: sampledMax(fine, difference),
      nodal: Math.max(...mesh.x.map((x, j) => Math.abs(T[j] - evaluate(fine, Tfine, x).value))) };
  }

  /* ---------- 5. REFERANSLAR ---------- */

  /* Aynı sürekli problem, farklı ağ. Malzeme katmanları ağdan bağımsızdır; yalnız arayüzlerin eleman sınırında kalması
     gerekir. Yayınım biçiminde α eleman başına sabit olduğundan yeni eleman sayısı eskisinin katı ise her yeni eleman bir
     eskinin içindedir ve katsayı TAM taşınır; sabit α'da her n serbesttir. */
  const uniformAlpha = (pb) => !pb.layers && pb.alpha.every((a) => a === pb.alpha[0]);
  const meshFits = (pb, n) => (pb.layers ? solver.interfacesFit(pb.layers, pb.L, n) : uniformAlpha(pb) || n % pb.n === 0);
  function remesh(pb, n, p = pb.p) {
    if (!meshFits(pb, n)) throw new Error(pb.layers ? 'A study mesh would put a material interface inside an element.' : 'With piecewise α the study meshes must refine the original mesh.');
    if (pb.layers) return { ...pb, n, p };
    const constant = uniformAlpha(pb);
    return { ...pb, n, p, alpha: Array.from({ length: n }, (_, e) => (constant ? pb.alpha[0] : pb.alpha[Math.floor(e * pb.n / n)])) };
  }
  /* Referans çözümün derecesi kullanıcının derecesinden düşük olamaz (P4 koşusunda referans da P4). */
  const referenceDegree = (pb) => Math.max(REFERENCE_DEGREE, pb.p);
  /* En ince çalışma ağının referansı: n_ref = finest·m ≤ 64 ve n_ref/2 de uyumlu bir ağ olmalı. */
  function referenceElements(pb, finest) {
    let m = Math.floor(MAX_ELEMENTS / finest);
    while (m > 1 && !(Number.isInteger(finest * m / 2) && meshFits(pb, finest * m) && meshFits(pb, finest * m / 2))) m--;
    return finest * m;
  }
  const march = (pb, steps, theta = pb.theta) => solver.solve({ ...pb, theta, dt: pb.tEnd / steps, tEnd: pb.tEnd }, 0);
  const timeReference = (pb, steps) => march(pb, steps, 0.5);       // Crank–Nicolson: ikinci mertebe, koşulsuz kararlı
  const last = (r) => r.T[r.T.length - 1];

  const stepsOf = (pb) => Math.round(pb.tEnd / pb.dt);
  const scaleOf = (r) => Math.max(1e-300, ...r.T[0].map(Math.abs), ...last(r).map(Math.abs));
  const floors = (scale, h) => ({ l2: ROUNDING * scale, h1: ROUNDING * scale / h, max: ROUNDING * scale });

  /* Bir norm değerinin durumu: yuvarlama düzeyinde mi, referans yeterince iyi mi. */
  function judge(error, uncertainty, floor) {
    if (error <= floor) return 'rounding';
    return uncertainty <= REFERENCE_SHARE * error ? 'ok' : 'reference';
  }
  const judgeAll = (errors, uncertainty, floor) => Object.fromEntries(KEYS.map((k) => [k, judge(errors[k], uncertainty[k], floor[k])]));

  /* ---------- 6. HIZ ---------- */

  /* r = log(e_i/e_{i+1}) / log(s_i/s_{i+1}). Yalnız iki ucu da güvenilir noktalardan; aksi halde null ("—"). */
  function rates(points, key) {
    return points.slice(1).map((b, i) => {
      const a = points[i];
      return a.status?.[key] === 'ok' && b.status?.[key] === 'ok' ? Math.log(a.errors[key] / b.errors[key]) / Math.log(a.size / b.size) : null;
    });
  }
  function summarize(points) {
    return Object.fromEntries(KEYS.map((key) => {
      const r = rates(points, key), usable = r.filter((v) => v !== null);
      const tail = r.slice(-2);
      return [key, { rates: r, observed: usable.length ? usable[usable.length - 1] : null,
        settled: tail.length === 2 && tail.every((v) => v !== null) && Math.abs(tail[1] - tail[0]) <= SETTLED }];
    }));
  }

  /* Kuramsal hızların geçerli olduğu koşullardan DENETLENEBİLENLER. Düzgünlük (T₀, sınır verisi) denetlenemez; ekranda
     varsayım olarak yazılır. Uyumsuz başlangıç–Dirichlet verisinde çözüm t = 0'da düzgün değildir: kuramsal hız İDDİA EDİLMEZ. */
  function theoryNotes(pb) {
    const notes = [];
    for (const side of ['left', 'right']) if (pb[side].type === 'dirichlet') {
      const g = pb[side].value(0), v = pb.T0(side === 'left' ? 0 : pb.L);
      if (Math.abs(g - v) > 1e-9 * Math.max(1, Math.abs(g))) notes.push(`Initial and boundary data disagree at the ${side} end.`);
    }
    return { applicable: !notes.length, notes };
  }

  /* ---------- 7. TEK KOŞUNUN HATA ÖZETİ (t = tEnd) ----------
     total   = u_hΔt − (u ya da ince referans)
     time    = u_hΔt − u_h        (aynı ağ, zaman referansı)
     space   = u_h − (u ya da ince ağ + zaman referansı) */
  function runError(pb, result, exact) {
    const steps = stepsOf(pb), mesh = result.mesh, T = last(result), floor = floors(scaleOf(result), mesh.h);
    const out = { kind: exact ? 'exact' : 'reference', t: pb.tEnd, floor, total: null, time: null, space: null, history: null, notes: [] };

    /* Zaman referansı: aynı ağ, Δt/m (m ≤ 64; adım sınırı). Doğruluğu Δt/(m/2) ile ölçülür. */
    let factor = Math.min(TIME_REFERENCE, Math.floor(MAX_STEPS / steps));
    factor -= factor % 2;
    let semi = null;
    if (factor >= 4) {
      semi = timeReference(pb, steps * factor);
      out.fields = { mesh, computed: T, semi: last(semi) };     // Faz 5: ayrışım ve eğriler bu düğüm değerlerinden
      const coarse = timeReference(pb, steps * factor / 2);
      const errors = errorBetween(mesh, T, mesh, last(semi));
      const uncertainty = errorBetween(mesh, last(semi), mesh, last(coarse));
      out.time = { errors, uncertainty, status: judgeAll(errors, uncertainty, floor), steps: steps * factor };
    } else out.notes.push(`No time reference: ${steps} steps leave no room to refine within the limit of ${MAX_STEPS} steps.`);

    /* Uzay referansı: n_ref = n·⌊64/n⌋ ≥ 4n, P3, zaman referansıyla aynı adım sayısı. */
    const multiple = Math.floor(MAX_ELEMENTS / pb.n);
    let fineMesh = null;
    if (semi && multiple >= 4) {
      const even = multiple - (multiple % 2), nRef = pb.n * even;
      const fine = timeReference(remesh(pb, nRef, referenceDegree(pb)), steps * factor);
      const half = timeReference(remesh(pb, nRef / 2, referenceDegree(pb)), steps * factor);
      fineMesh = { fine, n: nRef, uncertainty: errorBetween(half.mesh, last(half), fine.mesh, last(fine)) };
    }

    if (out.fields) {
      if (exact) out.fields.exact = exact;
      else if (fineMesh) out.fields.fine = { mesh: fineMesh.fine.mesh, T: last(fineMesh.fine) };
    }

    if (exact) {
      const errors = errorExact(mesh, T, exact, pb.tEnd);
      const uncertainty = { l2: 0, h1: errors.derivative, max: 0 };
      out.total = { errors, uncertainty, status: judgeAll(errors, uncertainty, floor) };
      if (semi) {
        const s = errorExact(mesh, last(semi), exact, pb.tEnd);
        /* u_h yerine u_h,ref kullanmanın belirsizliği = zaman referansının belirsizliği */
        const u = { l2: out.time.uncertainty.l2, h1: out.time.uncertainty.h1 + s.derivative, max: out.time.uncertainty.max };
        out.space = { errors: s, uncertainty: u, status: judgeAll(s, u, floor) };
      }
      if (errors.quadrature > 1e-3) out.notes.push(`The error integrals of the exact solution change by ${errors.quadrature.toExponential(1)} (relative) with a finer quadrature rule; the solution may vary too fast for this mesh.`);
    } else if (fineMesh) {
      const compare = (values) => {
        const errors = errorBetween(mesh, values, fineMesh.fine.mesh, last(fineMesh.fine));
        const uncertainty = Object.fromEntries(KEYS.map((k) => [k, fineMesh.uncertainty[k] + out.time.uncertainty[k]]));
        return { errors, uncertainty, status: judgeAll(errors, uncertainty, floor) };
      };
      out.total = compare(T);
      out.space = compare(last(semi));
      out.reference = { n: fineMesh.n, p: referenceDegree(pb), steps: out.time.steps };
    } else out.notes.push('No refined spatial reference: it needs at least four times your number of elements within the limit of 64 (n ≤ 16). An exact solution, if you have one, removes this limit.');

    /* Zaman içinde L² ve H¹: yalnız karşılaştırılacak şey her düzeyde varsa (tam çözüm ya da ince referans). */
    if (exact || fineMesh) {
      const count = Math.min(81, steps + 1);
      const levels = Array.from({ length: count }, (_, i) => Math.round(i * steps / (count - 1)));
      out.history = levels.map((k) => {
        const e = exact ? errorExact(mesh, result.T[k], exact, result.times[k])
          : errorBetween(mesh, result.T[k], fineMesh.fine.mesh, fineMesh.fine.T[k * factor]);
        return { t: result.times[k], l2: e.l2, h1: e.h1, max: e.max };
      });
    }
    return out;
  }

  /* ---------- 8. UZAY ÇALIŞMASI (h-sıklaştırma) ----------
     Neden yarı-ayrık: bütün ağlarda zaman, aynı küçük Δt'li Crank–Nicolson ile ilerletilir; kalan zaman hatasının ölçülen
     uzay hatasının %2'sinden küçük olduğu en ince ağda DENETLENİR (yetmezse adım sayısı büyütülür). Kuram (düzgün
     çözüm, eşit ağ, kesintiler düğümlerde): L² ve maks O(h^{p+1}), H¹ O(h^p). */
  function studyMeshes(pb, hasExact) {
    const constant = uniformAlpha(pb) || (!!pb.layers && pb.layers.length === 1);
    const limit = hasExact ? MAX_ELEMENTS : 16;                 // referans en ince ağın en az 4 katı olmalı
    /* Katmanlı malzemede en kaba uyumlu ağdan (en az 2 eleman) başlanır; iki katına çıkarmak arayüzleri korur. */
    const base = constant ? 2 : pb.layers ? solver.compatibleElementCounts(pb.layers, pb.L).find((n) => n >= 2) || MAX_ELEMENTS + 1 : pb.n, meshes = [];
    for (let n = base; n <= (constant ? 16 : limit) && meshes.length < 4; n *= 2) meshes.push(n);
    return meshes;
  }
  function spatialStudy(pb, exact) {
    const meshes = studyMeshes(pb, !!exact), theory = { l2: pb.p + 1, h1: pb.p, max: pb.p + 1 };
    const out = { kind: exact ? 'exact' : 'reference', p: pb.p, theory, applicability: theoryNotes(pb), points: [], available: false };
    if (meshes.length < 2) {
      out.reason = `A mesh study needs at least two meshes with the allowed sizes (the piecewise material on ${pb.n} elements leaves none${exact ? '' : ' without an exact solution'}).`;
      return out;
    }
    const finest = meshes[meshes.length - 1];
    let steps = SPACE_STEPS[0], timeUncertainty;
    for (const candidate of SPACE_STEPS) {
      steps = candidate;
      const a = timeReference(remesh(pb, finest), candidate), b = timeReference(remesh(pb, finest), candidate / 2);
      timeUncertainty = errorBetween(a.mesh, last(a), b.mesh, last(b));
      const e = exact ? errorExact(a.mesh, last(a), exact, pb.tEnd) : null;
      if (!e || KEYS.every((k) => timeUncertainty[k] <= REFERENCE_SHARE * e[k])) break;
    }
    let reference = null, spaceUncertainty = { l2: 0, h1: 0, max: 0 };
    if (!exact) {
      const nRef = referenceElements(pb, finest);
      reference = timeReference(remesh(pb, nRef, referenceDegree(pb)), steps);
      const half = timeReference(remesh(pb, nRef / 2, referenceDegree(pb)), steps);
      spaceUncertainty = errorBetween(half.mesh, last(half), reference.mesh, last(reference));
      out.reference = { n: nRef, p: referenceDegree(pb) };
    }
    for (const n of meshes) {
      const r = timeReference(remesh(pb, n), steps), floor = floors(scaleOf(r), r.mesh.h);
      const errors = exact ? errorExact(r.mesh, last(r), exact, pb.tEnd) : errorBetween(r.mesh, last(r), reference.mesh, last(reference));
      /* Zaman referansı belirsizliği en ince ağda ölçüldü ve bütün ağlar için kullanılır (yarı-ayrık zaman hatası ağa
         zayıf bağlıdır); referans ağ ve tam çözümün sayısal türevi belirsizliği eklenir. */
      const uncertainty = Object.fromEntries(KEYS.map((k) => [k, timeUncertainty[k] + spaceUncertainty[k] + (exact && k === 'h1' ? errors.derivative : 0)]));
      out.points.push({ n, size: r.mesh.h, errors, uncertainty, status: judgeAll(errors, uncertainty, floor) });
    }
    return { ...out, available: true, timeSteps: steps, norms: summarize(out.points) };
  }

  /* ---------- 9. ZAMAN ÇALIŞMASI (Δt-sıklaştırma) ----------
     Kullanıcının ağı ve θ'sı sabit; referans AYNI AĞDA Δt/64'lük Crank–Nicolson. Fark yalnız zaman hatasıdır ve yarı-ayrık
     sisteme göre kuram doğrudan uygulanır: θ = 1/2 için O(Δt²), diğerleri O(Δt). Asimptotik bölge ek olarak Δt·λ'nın
     küçük olmasını ister; büyük Δt·λ_max'ta ölçülen hız kuramsal hızdan sapabilir (metinde λ_max Δt verilir). */
  function temporalStudy(pb, exact) {
    const order = pb.theta === 0.5 ? 2 : 1, theory = { l2: order, h1: order, max: order };
    const out = { kind: 'same-mesh reference', theta: pb.theta, theory, applicability: theoryNotes(pb), points: [], available: false, notes: [] };
    let base = stepsOf(pb);
    const room = Math.floor(MAX_STEPS / TIME_REFERENCE);       // 64·base ≤ 20000
    if (base > room) {
      out.notes.push(`Your run uses ${base} steps; the study starts from ${room} steps (Δt = ${pb.tEnd / room}) so that its reference stays within ${MAX_STEPS} steps.`);
      base = room;
    }
    const reference = timeReference(pb, base * TIME_REFERENCE), coarser = timeReference(pb, base * TIME_REFERENCE / 2);
    const uncertainty = errorBetween(reference.mesh, last(reference), coarser.mesh, last(coarser));
    const floor = floors(scaleOf(reference), reference.mesh.h);
    const stability = solver.stability(reference, pb.theta);
    for (let level = 0; level < TIME_LEVELS; level++) {
      const steps = base * 2 ** level, dt = pb.tEnd / steps;
      const point = { steps, size: dt, stiffness: dt * stability.lambdaMax };
      if (dt > stability.dtCritical) { out.points.push({ ...point, unstable: true, errors: null, status: null }); continue; }
      const r = march(pb, steps);
      const errors = errorBetween(r.mesh, last(r), reference.mesh, last(reference));
      const entry = { ...point, errors, uncertainty, status: judgeAll(errors, uncertainty, floor) };
      /* Tam çözüm varsa toplam hata da verilir: zaman hatası küçülürken toplam hatanın UZAY hatasında doyduğu görülür. */
      if (exact) entry.total = errorExact(r.mesh, last(r), exact, pb.tEnd);
      out.points.push(entry);
    }
    return { ...out, available: true, referenceSteps: base * TIME_REFERENCE, norms: summarize(out.points) };
  }

  /* ---------- 10. HATA AYRIŞIMI (Faz 5) ----------
     Fonksiyonlar için TAM cebirsel özdeşlik:   e = e_t + e_s,   e_t = u_hΔt − ũ_h,   e_s = ũ_h − (u ya da w)
     (ũ_h: aynı ağın zaman referansı; "zaman/uzay" OKUMASI ũ_h ≈ u_h varsayımına dayanır; ayrışım tek seçenek değildir).
     L² ve H¹ yarı normu bir iç çarpımdan geldiği için:   ‖e‖² = ‖e_t‖² + ‖e_s‖² + 2 (e_t, e_s).
     Normlar toplanmaz; çapraz terim negatifse parçalar kısmen birbirini götürür. Maksimum normda böyle bir özdeşlik yoktur. */

  /* Üç hata fonksiyonunun bir noktadaki değeri ve türevi. Toplam, parçalar toplanarak DEĞİL doğrudan "hesaplanan − hedef"
     olarak kurulur; özdeşlik testi bu yüzden boş değildir. Dönüş: integrasyon ağı, kuralı ve parça fonksiyonu. */
  function errorParts(fields, t) {
    const { mesh, computed, semi } = fields;
    const combine = (a, b, c) => ({
      total: { value: a.value - c.value, slope: a.slope - c.slope },
      time: { value: a.value - b.value, slope: a.slope - b.slope },
      space: { value: b.value - c.value, slope: b.slope - c.slope }
    });
    if (fields.exact) {
      const u = fields.exact.at(t), d = slopeStep(mesh.L);
      return { quad: mesh, rule: EXACT_RULE, at: (e, xi, x) => combine(local(mesh, computed, e, xi), local(mesh, semi, e, xi),
        { value: finite(u(x), 'The exact solution'), slope: d1(u, x, d) }) };
    }
    if (!fields.fine) return null;
    const fine = fields.fine, ratio = fine.mesh.n / mesh.n;
    return { quad: fine.mesh, rule: FEM_RULE, at: (e, xi) => {
      const k = Math.floor(e / ratio), eta = -1 + 2 * ((e - k * ratio) + (1 + xi) / 2) / ratio;
      return combine(local(mesh, computed, k, eta), local(mesh, semi, k, eta), local(fine.mesh, fine.T, e, xi));
    } };
  }

  /* ‖e‖², ‖e_t‖², ‖e_s‖² ve (e_t, e_s) AYRI AYRI integre edilir; çapraz terim diğer üç normdan TÜRETİLMEZ.
     residual: özdeşliğin ‖e_t‖² + ‖e_s‖²'ye göre bağıl açığı (yalnız yuvarlama beklenir). */
  function decompose(fields, t) {
    const parts = errorParts(fields, t);
    if (!parts) return null;
    const sum = { l2: [0, 0, 0, 0], h1: [0, 0, 0, 0] }, mesh = parts.quad;
    for (let e = 0; e < mesh.n; e++) parts.rule.points.forEach((xi, q) => {
      const v = parts.at(e, xi, (e + (1 + xi) / 2) * mesh.h), w = parts.rule.weights[q] * mesh.h / 2;
      for (const [norm, key] of [['l2', 'value'], ['h1', 'slope']]) {
        sum[norm][0] += w * v.total[key] ** 2;
        sum[norm][1] += w * v.time[key] ** 2;
        sum[norm][2] += w * v.space[key] ** 2;
        sum[norm][3] += w * v.time[key] * v.space[key];
      }
    });
    const pack = ([total2, time2, space2, inner]) => ({
      total2, time2, space2, cross: 2 * inner,
      cosine: time2 > 0 && space2 > 0 ? inner / Math.sqrt(time2 * space2) : null,
      residual: time2 + space2 > 0 ? Math.abs(total2 - (time2 + space2 + 2 * inner)) / (time2 + space2) : 0
    });
    return { l2: pack(sum.l2), h1: pack(sum.h1) };
  }

  /* x boyunca üç hata eğrisi, eleman eleman (düğümlerde türev kırılabilir). Yalnız FEM tabanı ve hedef fonksiyon. */
  function errorProfile(fields, t, perElement = 21) {
    const parts = errorParts(fields, t);
    if (!parts) return null;
    const mesh = parts.quad, count = Math.max(3, Math.min(perElement, Math.ceil(640 / mesh.n) + 1));
    return Array.from({ length: mesh.n }, (_, e) => {
      const segment = { x: [], total: [], time: [], space: [] };
      for (let s = 0; s < count; s++) {
        const xi = -1 + 2 * s / (count - 1), x = (e + (1 + xi) / 2) * mesh.h, v = parts.at(e, xi, x);
        segment.x.push(x);
        for (const key of ['total', 'time', 'space']) segment[key].push(v[key].value);
      }
      return segment;
    });
  }

  /* Ayrışım ne zaman GÖSTERİLİR: üç parça da var ve hepsi kabul ölçütünden geçmişse. Güvenilmeyen bir parçayla çizilen
     eğri ya da özdeşlik, kullanıcıya olmayan bir bilgi veriyormuş gibi görünürdü; neden yazılır. */
  function splitStatus(run, norm) {
    if (!run.fields || !run.time) return { show: false, reason: 'There is no time reference for this run, so the error cannot be split.' };
    if (!run.total || !run.space) return { show: false, reason: 'There is no target for the spatial part (no exact solution and no refined reference).' };
    const bad = ['total', 'time', 'space'].filter((k) => run[k].status[norm] !== 'ok');
    if (!bad.length) return { show: true, reason: '' };
    const why = bad.map((k) => `the ${k} part is ${run[k].status[norm] === 'rounding' ? 'at rounding level' : 'flagged † (estimated reference uncertainty above 2 %)'}`);
    return { show: false, reason: `Not shown: ${why.join('; ')}.` };
  }

  /* ---------- 11. AĞ × Δt KEŞFİ VE İKİ NOKTALI MERTEBE (Faz 5) ----------
     Her ağda aynı Δt düzeyleri. Her hücrenin toplam hatası; her AĞIN uzay parçası (Δt'den bağımsız, ũ_h − hedef) ve her
     hücrenin zaman parçası. Ters üçgen eşitsizliği her hücrede iki yönü de verir: | ‖e‖ − ‖e_s‖ | ≤ ‖e_t‖ ve
     | ‖e‖ − ‖e_t‖ | ≤ ‖e_s‖. Bu yüzden bir yönde inceltince toplam, ÖTEKİ parçaya yaklaşır (tekdüze olması gerekmez).
     Güvenilirlik ölçütü Faz 4 ile aynıdır. Maliyet için en çok 16 elemanlı ağlar. */
  function gridStudy(pb, exact) {
    const meshes = studyMeshes(pb, !!exact).filter((n) => n <= 16), room = Math.floor(MAX_STEPS / TIME_REFERENCE);
    const base = Math.min(stepsOf(pb), room), levels = Array.from({ length: TIME_LEVELS }, (_, k) => base * 2 ** k);
    const out = { kind: exact ? 'exact' : 'reference', available: false, meshes, levels, rows: [], applicability: theoryNotes(pb), notes: [] };
    if (meshes.length < 2) {
      out.reason = `The exploration needs at least two meshes of at most 16 elements (the piecewise material on ${pb.n} elements leaves fewer).`;
      return out;
    }
    if (stepsOf(pb) > room) out.notes.push(`Your run uses ${stepsOf(pb)} steps; the exploration starts from ${room} steps so that its references stay within ${MAX_STEPS} steps.`);
    const referenceSteps = base * TIME_REFERENCE;
    let fine = null, fineUncertainty = null;
    if (!exact) {
      const nRef = referenceElements(pb, meshes[meshes.length - 1]);
      fine = timeReference(remesh(pb, nRef, referenceDegree(pb)), referenceSteps);
      const half = timeReference(remesh(pb, nRef / 2, referenceDegree(pb)), referenceSteps);
      fineUncertainty = errorBetween(half.mesh, last(half), fine.mesh, last(fine));
      out.reference = { n: nRef, p: referenceDegree(pb), steps: referenceSteps };
    }
    for (const n of meshes) {
      const mesh = remesh(pb, n), semi = timeReference(mesh, referenceSteps), coarser = timeReference(mesh, referenceSteps / 2);
      const timeUncertainty = errorBetween(semi.mesh, last(semi), semi.mesh, last(coarser)), floor = floors(scaleOf(semi), semi.mesh.h);
      const measure = (values) => (exact ? errorExact(semi.mesh, values, exact, pb.tEnd) : errorBetween(semi.mesh, values, fine.mesh, last(fine)));
      const entry = (errors, uncertainty) => ({ errors, uncertainty, status: judgeAll(errors, uncertainty, floor) });
      /* Tam çözümle toplam hatada sayısal referans yoktur (yalnız H¹'de sayısal türev belirsizliği). */
      const against = (errors, withTime) => entry(errors, Object.fromEntries(KEYS.map((k) => [k, exact
        ? (withTime ? timeUncertainty[k] : 0) + (k === 'h1' ? errors.derivative : 0) : fineUncertainty[k] + timeUncertainty[k]])));
      const limit = solver.stability(semi, pb.theta);
      const cells = levels.map((steps) => {
        const dt = pb.tEnd / steps, cell = { steps, dt, stiffness: dt * limit.lambdaMax };
        if (dt > limit.dtCritical) return { ...cell, unstable: true, total: null, time: null };
        const r = march(mesh, steps);
        return { ...cell, total: against(measure(last(r)), false), time: entry(errorBetween(r.mesh, last(r), semi.mesh, last(semi)), timeUncertainty) };
      });
      out.rows.push({ n, h: semi.mesh.h, space: against(measure(last(semi)), true), cells });
    }
    return { ...out, available: true, referenceSteps };
  }

  /* Kullanıcının seçtiği iki noktadan gözlenen mertebe. Güvenilmeyen noktadan mertebe üretilmez; neden döner. */
  function pairRate(points, i, j, norm) {
    const a = points[i], b = points[j];
    if (!a || !b || i === j || a.size === b.size) return { rate: null, reason: 'Choose two different levels.' };
    if (a.status?.[norm] !== 'ok' || b.status?.[norm] !== 'ok') return { rate: null, reason: 'A chosen value did not pass the acceptance criterion or is at rounding level.' };
    const [coarse, fine] = a.size > b.size ? [a, b] : [b, a];
    return { rate: Math.log(coarse.errors[norm] / fine.errors[norm]) / Math.log(coarse.size / fine.size),
      coarse: { size: coarse.size, error: coarse.errors[norm] }, fine: { size: fine.size, error: fine.errors[norm] } };
  }

  return { gridStudy, pairRate, decompose, errorProfile, splitStatus, timeExpression, verifyExact, errorExact, errorBetween, remesh, runError, spatialStudy, temporalStudy, summarize, theoryNotes,
    REFERENCE_SHARE, ROUNDING };
}

if (typeof module !== 'undefined' && module.exports) module.exports = { transientError };
else root.transientError = transientError;
})(typeof window !== 'undefined' ? window : globalThis);
