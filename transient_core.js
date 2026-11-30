/* =====================================================================
   transient_core.js — FEM LAB Time Dependent modülü, Faz 1: 1B zamana bağlı ısı denkleminin SAYISAL çekirdeği (P1–P3).

   Neden ayrı dosya: statik çözücü (index.html, fem_sheet.py, fem_verify.py) ve testleri DEĞİŞMESİN. Statik taraftan yalnız
   index.html CORE bloğundaki shapeFunctions, shapeDerivatives, gaussLegendre, solveLinear, luSolve PARAMETRE olarak alınır;
   hiçbiri kopyalanmaz ya da değiştirilmez. DOM'a dokunmaz.

   Kaynak: D. W. Pepper, J. C. Heinrich, The Finite Element Method: Basic Concepts and Applications, 3. baskı, Bölüm 3.6.
   Gösterim kitabındır: T sıcaklık, α ısıl yayınım (statik çözücüdeki α ile aynı şey DEĞİL: orada (αu′)′ katsayısıdır).
       ∂T/∂t − α ∂²T/∂x² = 0                                           (3.91)
       −K ∂T/∂x + h (T − T∞) = 0,  x = 0                               (3.92)
       T(L, t) = T_L                                                   (3.93)
       T(x, 0) = T₀(x)                                                 (3.94)
       T(x, t) ≈ Σ N_j(x) T_j(t),  ağırlık W_i = N_i                   (3.95)–(3.96), (3.99)–(3.101)
       M Ṫ + (K + H) T = F(t)                                          yarı-ayrık sistem; H ve F sınır teriminden
       [M + θΔt(K+H)] Tⁿ⁺¹ = [M − (1−θ)Δt(K+H)] Tⁿ + Δt [θFⁿ⁺¹ + (1−θ)Fⁿ]   (3.104), (3.114)
   Burada K yalnız yayınım matrisi (K_ij = ∫ α N_i′ N_j′ dx), H taşınım ucunun köşegenindeki h̄ = h/(ρc_p) (3.105),
   F aynı düğümde h̄ T∞(t). Kitabın K sembolü (3.92)'de ısıl iletkenliği de gösterir; kodda iletkenlik yoktur, yalnız α.

   KİTAPTA OLMAYAN (UZANTI) olanlar:
     - taşınım koşulunun SAĞ uçta kullanımı: dış normal n ile −K ∂T/∂n = h (T − T∞) (kitap (3.92)'yi yalnız x = 0'da yazar);
     - T∞(t), T_L(t) zamana bağlı: kitap gösterimi buna izin verir (s. 78) ama zamana bağlı sınır değerli örnek çözmez;
       F için θ ağırlıklı ortalama kullanılır, Dirichlet değeri tⁿ⁺¹'de alınır;
     - "insulated": ∂T/∂x = 0 (taşınımın h = 0 özel hali, doğal koşul);
     - P2/P3 zamana bağlı çözüm (kitabın 3.6 örneği lineer elemanlıdır);
     - kararlılık sınırı Δt_kr (kitap yalnız "θ < 1/2 koşullu kararlı" der).
   Kapsam dışı: kaynak terimi, kütle toplama (lumping), P4, değişken Δt, eleman içinde değişen α.

   BÖLÜM HARİTASI (her bölüm yalnız üsttekileri kullanır)
     1. GİRDİ      — problem denetimi
     2. UZAY       — ağ, eleman matrisleri, montaj
     3. KARARLILIK — serbest düğümlerde λ_max ve Δt_kr
     4. ZAMAN      — θ-yöntemi, zaman adımlama
     5. DEĞERLENDİRME — T_h(x)
   ===================================================================== */
(function (root) {
'use strict';

const MAX_ELEMENTS = 64, MAX_STEPS = 20000;
const BC_TYPES = ['dirichlet', 'convection', 'insulated'];
const SIDES = ['left', 'right'];

/* Neden fabrika: CORE tarayıcıda ve node'da farklı yoldan okunur; iki ortamda da aynı nesne verilir. */
function transientHeat(core) {
  const { shapeFunctions, shapeDerivatives, gaussLegendre, solveLinear, luSolve } = core;
  const zeros = (n) => Array.from({ length: n }, () => new Array(n).fill(0));
  const matVec = (A, v) => A.map((row) => row.reduce((acc, a, j) => acc + a * v[j], 0));

  /* ---------- 1. GİRDİ ---------- */

  /* Neden katı: geçersiz girdi sessizce düzeltilmez. Özellikle süre Δt'nin katı değilse adım sayısını yuvarlamak,
     kullanıcının istemediği bir bitiş zamanında sonuç göstermek olurdu. Dönüş: adım sayısı. */
  function checkProblem(pb) {
    const finite = (v) => typeof v === 'number' && Number.isFinite(v);
    if (!(finite(pb.L) && pb.L > 0)) throw new Error('L must be a positive number.');
    if (!(Number.isInteger(pb.n) && pb.n >= 1 && pb.n <= MAX_ELEMENTS)) throw new Error(`The number of elements must be an integer in 1–${MAX_ELEMENTS}.`);
    if (![1, 2, 3].includes(pb.p)) throw new Error('The time dependent solver supports P1–P3. P4 has not been verified for it.');
    if (!(Array.isArray(pb.alpha) && pb.alpha.length === pb.n && pb.alpha.every((a) => finite(a) && a > 0)))
      throw new Error(`α needs one positive value per element (${pb.n}).`);
    if (!(finite(pb.rhoCp) && pb.rhoCp > 0)) throw new Error('ρc_p must be positive.');
    if (!(finite(pb.theta) && pb.theta >= 0 && pb.theta <= 1)) throw new Error('θ must satisfy 0 ≤ θ ≤ 1 (3.103).');
    if (!(finite(pb.dt) && pb.dt > 0)) throw new Error('Δt must be positive.');
    if (!(finite(pb.tEnd) && pb.tEnd > 0)) throw new Error('The final time must be positive.');
    const ratio = pb.tEnd / pb.dt, steps = Math.round(ratio);
    if (!(steps >= 1 && Math.abs(ratio - steps) <= 1e-9 * steps)) throw new Error('The final time must be an integer multiple of Δt.');
    if (steps > MAX_STEPS) throw new Error(`More than ${MAX_STEPS} time steps: increase Δt or shorten the interval.`);
    for (const side of SIDES) {
      const bc = pb[side];
      if (!(bc && BC_TYPES.includes(bc.type))) throw new Error(`The ${side} boundary condition type must be one of: ${BC_TYPES.join(', ')}.`);
      if (bc.type === 'convection' && !(finite(bc.h) && bc.h >= 0)) throw new Error('The convection coefficient must satisfy h ≥ 0.');
      if (bc.type !== 'insulated' && typeof bc.value !== 'function') throw new Error(`The ${side} boundary value must be a function of t.`);
    }
    if (typeof pb.T0 !== 'function') throw new Error('An initial condition T₀(x) is required (3.94).');
    return steps;
  }

  /* ---------- 2. UZAY ---------- */

  /* Eşit aralıklı ağ. Global numara (0 tabanlı): eleman e, yerel düğüm k → e·p + k; statik çözücüyle aynı kural.
     Neden burada ayrıca: modül statik tarafın kart/arayüz dosyalarına bağlanmasın; yalnız CORE'a bağlıdır. */
  function makeMesh(L, n, p) {
    const h = L / n, count = n * p + 1;
    return {
      L, n, p, h, count,
      x: Array.from({ length: count }, (_, I) => (I === count - 1 ? L : I * h / p)),
      connectivity: Array.from({ length: n }, (_, e) => Array.from({ length: p + 1 }, (_, k) => e * p + k))
    };
  }

  /* M^(e) = ∫ N_i N_j dx (3.109), K^(e) = α ∫ N_i′ N_j′ dx (3.111). Neden p+1 noktalı Gauss: integrandlar en çok 2p dereceli
     polinom ve kural 2p+1 dereceye kadar tam; kitabın tam integraliyle (3.72) aynı sonucu verir. */
  function elementMatrices(p, h, alpha) {
    const rule = gaussLegendre(p + 1), M = zeros(p + 1), K = zeros(p + 1);
    rule.points.forEach((xi, q) => {
      const N = shapeFunctions(p, xi), dN = shapeDerivatives(p, xi), w = rule.weights[q];
      for (let i = 0; i <= p; i++) for (let j = 0; j <= p; j++) {
        M[i][j] += w * N[i] * N[j] * h / 2;                  // dx = (h/2) dξ
        K[i][j] += w * alpha * dN[i] * dN[j] * 2 / h;        // d/dx = (2/h) d/dξ
      }
    });
    return { M, K };
  }

  /* Global M, K ve sınır taşınımı H. Neden H ayrı: kitabın (3.105) ifadesinde sınır terimi eleman matrisinden ayrı görünür
     ve ileride ekranda da ayrı gösterilecektir. */
  function assemble(pb) {
    const mesh = makeMesh(pb.L, pb.n, pb.p), M = zeros(mesh.count), K = zeros(mesh.count), H = zeros(mesh.count);
    const elements = mesh.connectivity.map((nodes, e) => {
      const em = elementMatrices(pb.p, mesh.h, pb.alpha[e]);
      nodes.forEach((I, i) => nodes.forEach((J, j) => { M[I][J] += em.M[i][j]; K[I][J] += em.K[i][j]; }));
      return { nodes, alpha: pb.alpha[e], M: em.M, K: em.K };
    });
    const boundary = {};
    for (const side of SIDES) {
      const node = side === 'left' ? 0 : mesh.count - 1, bc = pb[side];
      const hbar = bc.type === 'convection' ? bc.h / pb.rhoCp : 0;            // h̄ = h/(ρc_p), (3.105)
      H[node][node] += hbar;
      boundary[side] = { node, type: bc.type, hbar, value: bc.value };
    }
    const A = K.map((row, i) => row.map((v, j) => v + H[i][j]));              // uzay işleci K + H
    const dirichlet = SIDES.map((s) => boundary[s]).filter((b) => b.type === 'dirichlet');
    const fixed = new Set(dirichlet.map((b) => b.node));
    const free = Array.from({ length: mesh.count }, (_, i) => i).filter((i) => !fixed.has(i));
    return { mesh, M, K, H, A, elements, boundary, dirichlet, free };
  }

  /* F(t): taşınım uçlarında h̄ T∞(t). Neden fonksiyon: T∞ zamana bağlı olabilir. */
  function loadVector(asm, t) {
    const F = new Array(asm.mesh.count).fill(0);
    for (const side of SIDES) {
      const b = asm.boundary[side];
      if (b.type === 'convection') F[b.node] += b.hbar * b.value(t);
    }
    return F;
  }

  /* ---------- 3. KARARLILIK ---------- */

  /* Cholesky ayrışımı tamamlanabiliyor mu: simetrik matris pozitif tanımlı mı sorusunun sayısal cevabı. */
  function isPositiveDefinite(S) {
    const n = S.length, L = zeros(n);
    for (let j = 0; j < n; j++) {
      let d = S[j][j];
      for (let k = 0; k < j; k++) d -= L[j][k] * L[j][k];
      if (!(d > 0)) return false;
      L[j][j] = Math.sqrt(d);
      for (let i = j + 1; i < n; i++) {
        let s = S[i][j];
        for (let k = 0; k < j; k++) s -= L[i][k] * L[j][k];
        L[i][j] = s / L[j][j];
      }
    }
    return true;
  }

  /* Serbest düğümlerde (K+H) v = λ M v probleminin en büyük özdeğeri. M simetrik pozitif tanımlı olduğundan
     λ > λ_max  ⇔  λM − (K+H) pozitif tanımlı; bu yüzden ikiye bölme yeterlidir.
     Neden kuvvet yinelemesi DEĞİL: yakın özdeğerlerde erken durup λ_max'ı küçük, dolayısıyla Δt_kr'yi gereğinden BÜYÜK
     (güvensiz yönde) bulabilir. */
  function largestEigenvalue(asm) {
    const { free, M, A } = asm;
    if (!free.length) return null;
    const above = (lambda) => isPositiveDefinite(free.map((i) => free.map((j) => lambda * M[i][j] - A[i][j])));
    let lo = 0, hi = 1;
    while (!above(hi)) { lo = hi; hi *= 2; if (!Number.isFinite(hi)) throw new Error('The stability estimate failed.'); }
    for (let it = 0; it < 200 && hi - lo > 1e-13 * hi; it++) {
      const mid = (lo + hi) / 2;
      if (above(mid)) hi = mid; else lo = mid;
    }
    return hi;
  }

  /* Doğrusal, sabit katsayılı M Ṫ + (K+H) T = F için θ-yönteminin her modundaki büyütme çarpanı
     g = (1 − (1−θ)Δtλ)/(1 + θΔtλ). |g| ≤ 1 her λ için: θ ≥ 1/2'de her Δt'de; θ < 1/2'de Δt ≤ 2/((1−2θ)λ_max) iken.
     Bu, tutarlı kütle matrisi içindir (kütle toplama yok). Kararlılık doğruluk ya da salınımsızlık demek DEĞİLDİR:
     −1 < g < 0 olan modlar sönerek işaret değiştirir. */
  function stability(asm, theta) {
    const lambdaMax = largestEigenvalue(asm);
    if (lambdaMax === null) return { lambdaMax: null, dtCritical: Infinity };
    return { lambdaMax, dtCritical: theta < 0.5 ? 2 / ((1 - 2 * theta) * lambdaMax) : Infinity };
  }

  /* ---------- 4. ZAMAN ---------- */

  /* (3.104)'ün sabit matrisleri. Δt ve α zamandan bağımsız olduğu için bir kez kurulur. */
  function stepMatrices(asm, theta, dt) {
    return {
      lhs: asm.M.map((row, i) => row.map((m, j) => m + theta * dt * asm.A[i][j])),
      rhs: asm.M.map((row, i) => row.map((m, j) => m - (1 - theta) * dt * asm.A[i][j]))
    };
  }

  /* Kitabın gösterimi (3.108): Dirichlet satırı birim satır, sağ taraf T_b. Neden yalnız GÖSTERİM: sayısal çözümde birim
     satır (büyüklüğü 1), çok büyük ya da küçük θΔtK ile aynı matriste kalırsa pivot ölçeği bozulur. Çözüm serbest
     bilinmeyenler üzerinden yapılır; iki biçim matematiksel olarak özdeştir (tests_transient.js bunu sınar). */
  function bookSystem(asm, lhs, rhs, values) {
    const A = lhs.map((row) => [...row]), b = [...rhs];
    asm.dirichlet.forEach((d, k) => { A[d.node] = A[d.node].map((_, j) => (j === d.node ? 1 : 0)); b[d.node] = values[k]; });
    return { A, b };
  }

  /* Zaman adımlama. Dönüş: her zaman düzeyinin düğüm değerleri; ileride bütün grafik ve animasyonlar YALNIZ bunları okur.
     T⁰ = T₀(x_i) (3.94). Dirichlet düğümünde T₀ ile T_b(0) uyuşmuyorsa veri SESSİZCE değiştirilmez: T⁰ = T₀ kalır,
     t > 0'da T_b uygulanır ve uyarı verilir. keepSystems: kitap biçiminde saklanacak ilk adım sayısı. */
  function solve(pb, keepSystems = 1) {
    const steps = checkProblem(pb), asm = assemble(pb), { mesh, free, dirichlet } = asm, warnings = [];
    const sample = (f, arg, what) => {
      const v = f(arg);
      if (!Number.isFinite(v)) throw new Error(`${what} is not finite at ${arg}.`);
      return v;
    };
    const first = mesh.x.map((x) => sample(pb.T0, x, 'T₀(x)'));
    for (const d of dirichlet) {
      const g = sample(d.value, 0, 'The boundary value');
      if (Math.abs(first[d.node] - g) > 1e-9 * Math.max(1, Math.abs(g)))
        warnings.push(`Initial and boundary data disagree at x = ${mesh.x[d.node]}: T₀ = ${first[d.node]}, T_b(0) = ${g}. The jump may cause oscillations.`);
    }
    const stab = stability(asm, pb.theta);
    if (pb.dt > stab.dtCritical)
      warnings.push(`Δt = ${pb.dt} exceeds the stability limit Δt_cr = ${stab.dtCritical} for θ = ${pb.theta}: the solution can grow without bound.`);

    const { lhs, rhs: B } = stepMatrices(asm, pb.theta, pb.dt);
    const lhsFree = free.map((i) => free.map((j) => lhs[i][j])), lu = {};
    if (free.length) {
      try { solveLinear(lhsFree, new Array(free.length).fill(0), lu); }
      catch (error) { throw new Error('The time step matrix is numerically singular.'); }
    }
    const times = [0], T = [first], systems = [];
    for (let s = 1; s <= steps; s++) {
      /* Neden tn = s·Δt: Δt'yi biriktirerek toplamak yuvarlama kayması üretir; son düzey tam tEnd olmalıdır. */
      const t0 = times[s - 1], t1 = s === steps ? pb.tEnd : s * pb.dt;
      const F0 = loadVector(asm, t0), F1 = loadVector(asm, t1);
      const full = matVec(B, T[s - 1]).map((v, i) => v + pb.dt * (pb.theta * F1[i] + (1 - pb.theta) * F0[i]));
      const values = dirichlet.map((d) => sample(d.value, t1, 'The boundary value'));
      const next = new Array(mesh.count).fill(0);
      dirichlet.forEach((d, k) => { next[d.node] = values[k]; });
      if (free.length) {
        const reduced = free.map((i) => full[i] - dirichlet.reduce((acc, d, k) => acc + lhs[i][d.node] * values[k], 0));
        luSolve(lu, reduced).forEach((v, k) => { next[free[k]] = v; });
      }
      if (!next.every(Number.isFinite)) throw new Error(`The solution is not finite at t = ${t1}.`);
      if (s <= keepSystems) systems.push({ t: t1, ...bookSystem(asm, lhs, full, values) });
      times.push(t1);
      T.push(next);
    }
    return { ...asm, steps, times, T, systems, stability: stab, warnings };
  }

  /* ---------- 5. DEĞERLENDİRME ---------- */

  /* T_h(x) = Σ N_j(x) T_j. Neden çekirdekte: grafikler ve hata ölçümü ara değerleri FEM'in kendi tabanıyla alsın,
     düğümler arasına bağımsız bir yumuşatma uydurulmasın. */
  function valueAt(mesh, T, x) {
    if (!(x >= -1e-12 * mesh.L && x <= mesh.L * (1 + 1e-12))) throw new Error('x is outside the domain.');
    const e = Math.min(Math.max(Math.floor(x / mesh.h), 0), mesh.n - 1);
    const N = shapeFunctions(mesh.p, 2 * (x - e * mesh.h) / mesh.h - 1);
    return mesh.connectivity[e].reduce((acc, I, k) => acc + N[k] * T[I], 0);
  }

  return { checkProblem, makeMesh, elementMatrices, assemble, loadVector, largestEigenvalue, stability, stepMatrices, solve, valueAt };
}

if (typeof module !== 'undefined' && module.exports) module.exports = { transientHeat };
else root.transientHeat = transientHeat;
})(typeof window !== 'undefined' ? window : globalThis);
