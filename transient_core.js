/* =====================================================================
   transient_core.js — FEM LAB Time Dependent modülü: 1B zamana bağlı ısı iletiminin SAYISAL çekirdeği (P1–P4).

   Neden ayrı dosya: statik çözücü (index.html, fem_sheet.py, fem_verify.py) ve testleri DEĞİŞMESİN. Statik taraftan yalnız
   index.html CORE bloğundaki shapeFunctions, shapeDerivatives, gaussLegendre PARAMETRE olarak alınır; hiçbiri
   kopyalanmaz ya da değiştirilmez. DOM'a dokunmaz.

   PROBLEM (fiziksel biçim, `layers`):
       ρ(x) c_p(x) ∂T/∂t = ∂/∂x ( k(x) ∂T/∂x ) + Q(x,t),     0 < x < L
   PROBLEM (yayınım biçimi, `alpha`; kitabın 3.6 biçimi ve onun kaynaklı hâli):
       ∂T/∂t = ∂/∂x ( α ∂T/∂x ) + Q(x,t)/(ρc_p),             α eleman başına sabit, ρc_p tek sayı
   İkinci biçim birincinin sabit ρc_p ile bölünmüş hâlidir (k = α ρc_p): Q, h ve q her iki biçimde de FİZİKSEL
   değerlerle verilir ve yayınım biçiminde ρc_p'ye bölünür.

   TEK İŞARET KURALI (bütün dosyalar, arayüz, çözüm kâğıdı):
       n dış normal (x = 0'da −1, x = L'de +1). Isı akısı vektörü −k ∂T/∂x. q = k ∂T/∂n = çubuğa GİREN ısı akısı
       (pozitif q ısıtır; dışarı akı −q'dur).
       dirichlet   T = g(t)
       flux        k ∂T/∂n = q(t)                       (Neumann; q = 0 ile "insulated")
       insulated   k ∂T/∂n = 0
       convection  −k ∂T/∂n = h (T − T∞(t)),  h ≥ 0     (Robin; yani q = h (T∞ − T))
   Genel Robin koşulu k ∂T/∂n + h T = r(t), h > 0, T∞ = r/h ile convection biçimidir; ayrı bir tür yoktur.

   ZAYIF FORM (v ağırlık, ikinci türevli terim bir kez kısmi integre edilir):
       ∫ ρc_p v ∂T/∂t dx + ∫ k v′ ∂T/∂x dx = ∫ v Q dx + Σ_uçlar v q
   YARI-AYRIK SİSTEM (T_h = Σ N_j T_j, v = N_i):
       M Ṫ + (K + H) T = F(t)
       M_ij = ∫ ρc_p N_i N_j,  K_ij = ∫ k N_i′ N_j′,  H = taşınım ucunun köşegeninde h,
       F_i = ∫ N_i Q + (taşınım ucunda h T∞, akı ucunda q)
   θ-YÖNTEMİ  (3.104), (3.114):
       [M + θΔt(K+H)] Tⁿ⁺¹ = [M − (1−θ)Δt(K+H)] Tⁿ + Δt [θFⁿ⁺¹ + (1−θ)Fⁿ]

   Kaynak: D. W. Pepper, J. C. Heinrich, The Finite Element Method: Basic Concepts and Applications, 3. baskı, Bölüm
   3.6–3.7 ((3.91)–(3.115), Örnek 3.6; kaynak vektörü (3.112), kaynaklı biçim Problem 3.39). Değişken katsayılı zayıf
   form ve Robin koşulu: Larson & Bengzon, Bölüm 2.3 ve 5.2. Kitaptaki K ve M, ρc_p'ye bölünmüş biçimdir.

   KİTAPTA ÖRNEĞİ OLMAYAN (UZANTI) olanlar: zamana bağlı g, q, T∞; sağ uçta taşınım; x'e bağlı ve katmanlı k, ρ, c_p;
   P2–P4 zaman bağımlı çözüm; kararlılık sınırı Δt_kr; uyumlu (tutarlı) sınır akısı ve ayrık enerji dengesi.
   Kapsam dışı: sıcaklığa bağlı (doğrusal olmayan) özellikler, ışınım, kütle toplama, değişken Δt, 2B/3B.

   BÖLÜM HARİTASI (her bölüm yalnız üsttekileri kullanır)
     1. GİRDİ      — problem denetimi, malzeme/arayüz/ağ uyumu
     2. UZAY       — ağ, eleman matrisleri, montaj, yük, kuadratür denetimi
     3. BANT CEBİRİ ve KARARLILIK — Cholesky, λ_max ve Δt_kr
     4. ZAMAN      — θ-yöntemi, zaman adımlama, ayrık enerji kayıtları
     5. DEĞERLENDİRME — T_h(x), uç akıları, akı alanı, enerji dengesi, durağan durum
   ===================================================================== */
(function (root) {
'use strict';

const MAX_ELEMENTS = 64, MAX_STEPS = 20000;
const MAX_DEGREE = 4;
const BC_TYPES = ['dirichlet', 'flux', 'convection', 'insulated'];
const SIDES = ['left', 'right'];

/* Neden fabrika: CORE tarayıcıda ve node'da farklı yoldan okunur; iki ortamda da aynı nesne verilir. */
function transientHeat(core) {
  const { shapeFunctions, shapeDerivatives, gaussLegendre } = core;
  const zeros = (n) => Array.from({ length: n }, () => new Array(n).fill(0));

  /* ---------- 1. GİRDİ ---------- */

  const finite = (v) => typeof v === 'number' && Number.isFinite(v);

  /* Katman sınırları yalnız eleman sınırlarına düşebilir. Neden REDDEDİLİR: eleman içinde k süreksizse sürekli çözümün
     türevi o noktada kırılır; elemanın polinomu bunu gösteremez, yakınsama mertebesi düşer ve sonuç bunu belli etmez.
     Kullanıcıya uyumlu eleman sayıları söylenir; arayüz sınırı sessizce kaydırmaz. */
  function interfacesFit(layers, L, n) {
    return layers.slice(0, -1).every((layer) => { const r = layer.to * n / L; return Math.abs(r - Math.round(r)) <= 1e-9 * Math.max(1, r) && Math.round(r) > 0 && Math.round(r) < n; });
  }
  function compatibleElementCounts(layers, L) {
    return Array.from({ length: MAX_ELEMENTS }, (_, i) => i + 1).filter((n) => interfacesFit(layers, L, n));
  }
  function checkLayers(pb) {
    if (!(Array.isArray(pb.layers) && pb.layers.length >= 1)) throw new Error('At least one material layer is required.');
    let previous = 0;
    pb.layers.forEach((layer, i) => {
      if (!(finite(layer.to) && layer.to > previous)) throw new Error('Layer ends must be increasing positions inside (0, L].');
      previous = layer.to;
      for (const key of ['k', 'rho', 'cp'])
        if (typeof layer[key] !== 'function') throw new Error(`Layer ${i + 1}: ${key} must be a function of x.`);
    });
    if (Math.abs(previous - pb.L) > 1e-9 * pb.L) throw new Error('The last material layer must end at x = L.');
    if (!interfacesFit(pb.layers, pb.L, pb.n)) {
      const ok = compatibleElementCounts(pb.layers, pb.L);
      throw new Error(`A material interface falls inside an element. Interfaces must lie on element boundaries: `
        + (ok.length ? `choose n from ${ok.slice(0, 8).join(', ')}${ok.length > 8 ? ', …' : ''}.` : `no mesh with at most ${MAX_ELEMENTS} equal elements fits these positions.`));
    }
  }
  /* Elemanın katmanı orta noktasından belirlenir: arayüz düğümünde "hangi taraf" belirsizliği olmaz, her eleman
     katsayısını kendi tarafından alır. */
  function layerOf(pb, e) {
    const mid = (e + 0.5) * pb.L / pb.n, i = pb.layers.findIndex((layer) => mid < layer.to);
    return i < 0 ? pb.layers.length - 1 : i;
  }

  /* Neden katı: geçersiz girdi sessizce düzeltilmez. Özellikle süre Δt'nin katı değilse adım sayısını yuvarlamak,
     kullanıcının istemediği bir bitiş zamanında sonuç göstermek olurdu. Dönüş: adım sayısı. */
  function checkProblem(pb) {
    if (!(finite(pb.L) && pb.L > 0)) throw new Error('L must be a positive number.');
    if (!(Number.isInteger(pb.n) && pb.n >= 1 && pb.n <= MAX_ELEMENTS)) throw new Error(`The number of elements must be an integer in 1–${MAX_ELEMENTS}.`);
    if (!(Number.isInteger(pb.p) && pb.p >= 1 && pb.p <= MAX_DEGREE)) throw new Error(`The polynomial degree must be an integer in 1–${MAX_DEGREE}.`);
    if (pb.layers) {
      if (pb.alpha) throw new Error('Give either material layers (k, ρ, c_p) or α, not both.');
      checkLayers(pb);
    } else {
      if (!(Array.isArray(pb.alpha) && pb.alpha.length === pb.n && pb.alpha.every((a) => finite(a) && a > 0)))
        throw new Error(`α needs one positive value per element (${pb.n}).`);
      if (!(finite(pb.rhoCp) && pb.rhoCp > 0)) throw new Error('ρc_p must be positive.');
    }
    if (pb.source !== undefined && pb.source !== null && typeof pb.source !== 'function') throw new Error('The heat source Q must be a function of (x, t).');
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

  /* Kuadratür noktası sayısı. Sabit katsayıda p+1 noktalı Gauss TAMDIR (integrand en çok 2p dereceli, kural 2p+1'e
     kadar tam). Değişken katsayı ve kaynakta p+4: kural 2p+7 dereceye kadar tamdır, yani katsayı 7. dereceye kadar
     polinomsa kütle matrisi tamdır; düzgün katsayıda hata ayrıklaştırma hatasının çok altındadır. Düzgün olmayan
     katsayı için kural bir İDDİA değil: quadratureCheck farkı ölçer. */
  const rulePoints = (p, constant) => (constant ? p + 1 : p + 4);

  const asFunction = (v) => (typeof v === 'function' ? v : () => v);

  /* M^(e) = ∫ c N_i N_j dx (3.109), K^(e) = ∫ k N_i′ N_j′ dx (3.111). k ve c sayı ya da x'in fonksiyonu; x0 elemanın sol
     ucu. check(x, k, c): kuadratür noktasındaki değerleri doğrulayan geri çağırım (isteğe bağlı). */
  function elementMatrices(p, h, k, c = 1, x0 = 0, points = null, check = null) {
    const constant = typeof k !== 'function' && typeof c !== 'function';
    const rule = gaussLegendre(points || rulePoints(p, constant)), M = zeros(p + 1), K = zeros(p + 1);
    const kf = asFunction(k), cf = asFunction(c);
    rule.points.forEach((xi, q) => {
      const x = x0 + (1 + xi) * h / 2, kv = kf(x), cv = cf(x);
      if (check) check(x, kv, cv);
      const N = shapeFunctions(p, xi), dN = shapeDerivatives(p, xi), w = rule.weights[q];
      for (let i = 0; i <= p; i++) for (let j = 0; j <= p; j++) {
        M[i][j] += w * cv * N[i] * N[j] * h / 2;                  // dx = (h/2) dξ
        K[i][j] += w * kv * dN[i] * dN[j] * 2 / h;                // d/dx = (2/h) d/dξ
      }
    });
    return { M, K };
  }

  /* Elemanın katsayı fonksiyonları. Yayınım biçiminde c = 1, k = α_e (kitabın biçimi: sayılar değişmez). */
  function elementCoefficients(pb, e) {
    if (!pb.layers) return { k: pb.alpha[e], c: 1, constant: true, layer: null };
    const index = layerOf(pb, e), layer = pb.layers[index];
    return layer.constant
      ? { k: layer.k((e + 0.5) * pb.L / pb.n), c: layer.rho((e + 0.5) * pb.L / pb.n) * layer.cp((e + 0.5) * pb.L / pb.n), constant: true, layer: index }
      : { k: layer.k, c: (x) => layer.rho(x) * layer.cp(x), constant: false, layer: index };
  }

  /* Fiziksel parametre denetimi: k, ρ, c_p her elemanın uçlarında ve içinde pozitif ve sonlu olmalı. ρ ve c_p AYRI
     denetlenir (iki negatif değerin çarpımı pozitif görünürdü). Örnekleme bir kanıt değildir: iki örnek arasında işaret
     değiştiren bir ifade kaçabilir; montaj ayrıca kuadratür noktalarını denetler. */
  function checkMaterial(pb) {
    if (!pb.layers) return;
    const h = pb.L / pb.n;
    for (let e = 0; e < pb.n; e++) {
      const layer = pb.layers[layerOf(pb, e)];
      for (let s = 0; s <= 8; s++) {
        const x = (e + s / 8) * h;
        for (const [key, name] of [['k', 'k'], ['rho', 'ρ'], ['cp', 'c_p']]) {
          const v = layer[key](x);
          if (!(finite(v) && v > 0)) throw new Error(`${name} must be positive and finite everywhere; at x = ${Number(x.toPrecision(6))} it is ${v}.`);
        }
      }
    }
  }

  /* Global M, K ve sınır taşınımı H. Neden H ayrı: sınır terimi eleman matrisinden ayrı bir fiziksel katkıdır ve ekranda,
     kâğıtta ayrı gösterilir (3.105). scale: fiziksel yüzey/hacim verisini bu biçime çeviren çarpan (1 ya da 1/ρc_p). */
  function assemble(pb) {
    checkMaterial(pb);
    const mesh = makeMesh(pb.L, pb.n, pb.p), M = zeros(mesh.count), K = zeros(mesh.count), H = zeros(mesh.count);
    const form = pb.layers ? 'material' : 'diffusivity', scale = pb.layers ? 1 : 1 / pb.rhoCp;
    const elements = mesh.connectivity.map((nodes, e) => {
      const co = elementCoefficients(pb, e), x0 = e * mesh.h, mid = x0 + mesh.h / 2;
      const em = elementMatrices(pb.p, mesh.h, co.k, co.c, x0, null, (x, k, c) => {
        if (!(finite(k) && k > 0 && finite(c) && c > 0)) throw new Error(`k and ρc_p must be positive and finite; check x = ${Number(x.toPrecision(6))}.`);
      });
      nodes.forEach((I, i) => nodes.forEach((J, j) => { M[I][J] += em.M[i][j]; K[I][J] += em.K[i][j]; }));
      const kMid = asFunction(co.k)(mid), cMid = asFunction(co.c)(mid);
      return { nodes, alpha: kMid / cMid, k: kMid, c: cMid, constant: co.constant, layer: co.layer, M: em.M, K: em.K };
    });
    const boundary = {};
    for (const side of SIDES) {
      const node = side === 'left' ? 0 : mesh.count - 1, bc = pb[side];
      const hbar = bc.type === 'convection' ? bc.h * scale : 0;            // yayınım biçiminde h̄ = h/(ρc_p), (3.105)
      H[node][node] += hbar;
      boundary[side] = { node, type: bc.type, hbar, value: bc.value, x: side === 'left' ? 0 : pb.L };
    }
    const A = K.map((row, i) => row.map((v, j) => v + H[i][j]));          // uzay işleci K + H
    const dirichlet = SIDES.map((s) => boundary[s]).filter((b) => b.type === 'dirichlet');
    const fixed = new Set(dirichlet.map((b) => b.node));
    const free = Array.from({ length: mesh.count }, (_, i) => i).filter((i) => !fixed.has(i));
    return { mesh, M, K, H, A, elements, boundary, dirichlet, free, form, scale, source: pb.source || null, sourceRule: sourceRule(mesh, pb.p) };
  }

  /* Kaynak kuadratürünün sabit kısmı bir kez hazırlanır: her zaman düzeyinde yalnız Q(x_q, t) hesaplanır. */
  function sourceRule(mesh, p, points = null) {
    const rule = gaussLegendre(points || rulePoints(p, false)), N = rule.points.map((xi) => shapeFunctions(p, xi));
    return mesh.connectivity.map((nodes, e) => rule.points.map((xi, q) => ({
      x: (e + (1 + xi) / 2) * mesh.h, nodes, weights: N[q].map((v) => v * rule.weights[q] * mesh.h / 2)
    })));
  }
  /* F_Q,i(t) = ∫ N_i Q(x,t) dx (3.112), biçimin ölçeğiyle. */
  function sourceVector(asm, t, rule = asm.sourceRule) {
    const F = new Array(asm.mesh.count).fill(0);
    if (!asm.source) return F;
    for (const element of rule) for (const point of element) {
      const q = asm.source(point.x, t);
      if (!Number.isFinite(q)) throw new Error(`The heat source Q is not finite at x = ${Number(point.x.toPrecision(6))}, t = ${t}.`);
      const value = q * asm.scale;
      point.nodes.forEach((I, i) => { F[I] += point.weights[i] * value; });
    }
    return F;
  }
  /* Sınır verisinin yüke ve akıya girdiği tek yer: işaret kuralı burada uygulanır. */
  function boundaryLoad(asm, side, t) {
    const b = asm.boundary[side];
    if (b.type !== 'convection' && b.type !== 'flux') return 0;
    const v = b.value(t);
    if (!Number.isFinite(v)) throw new Error(`The ${side} boundary value is not finite at t = ${t}.`);
    return b.type === 'convection' ? b.hbar * v : asm.scale * v;          // h T∞ ya da çubuğa giren q
  }
  /* F(t) = kaynak + sınır. Neden fonksiyon: Q, T∞ ve q zamana bağlı olabilir. */
  function loadVector(asm, t) {
    const F = sourceVector(asm, t);
    for (const side of SIDES) F[asm.boundary[side].node] += boundaryLoad(asm, side, t);
    return F;
  }

  /* Kuadratür denetimi: aynı eleman matrisleri ve kaynak yükü iki kat noktayla yeniden hesaplanır. Dönen sayı kullanılan
     kuralın HATA TAHMİNİDİR (bağıl en büyük fark); düzgün olmayan (köşeli) katsayı ya da kaynakta büyür. */
  function quadratureCheck(pb, asm, times) {
    const { mesh } = asm, points = rulePoints(pb.p, false) + pb.p + 4;
    let matrix = 0, matrixScale = 0;
    asm.elements.forEach((element, e) => {
      const co = elementCoefficients(pb, e);
      if (co.constant) return;
      const fine = elementMatrices(pb.p, mesh.h, co.k, co.c, e * mesh.h, points);
      for (const key of ['M', 'K']) {
        const size = Math.max(...fine[key].map((row) => Math.max(...row.map(Math.abs))));
        const gap = Math.max(...fine[key].map((row, i) => Math.max(...row.map((v, j) => Math.abs(v - element[key][i][j])))));
        if (gap / size > matrix) matrix = gap / size;
      }
      matrixScale = 1;
    });
    let load = 0;
    if (asm.source) {
      const rule = sourceRule(mesh, pb.p, points);
      let gap = 0, size = 0;
      for (const t of times) {
        const a = sourceVector(asm, t), b = sourceVector(asm, t, rule);
        gap = Math.max(gap, ...a.map((v, i) => Math.abs(v - b[i])));
        size = Math.max(size, ...b.map(Math.abs));
      }
      load = size ? gap / size : gap;
    }
    return { points: rulePoints(pb.p, !matrixScale), sourcePoints: asm.source ? rulePoints(pb.p, false) : null, matrix, source: load };
  }

  /* ---------- 3. BANT CEBİRİ VE KARARLILIK ---------- */

  /* Neden bantlı Cholesky: zaman adımı matrisi M + θΔt(K+H) her geçerli girdide (ρc_p > 0, k > 0, h ≥ 0, θ ≥ 0)
     simetrik pozitif tanımlıdır; pivot seçimi gerekmez. Serbest düğümler ardışık olduğundan bant genişliği p'dir ve
     20 000 adımlık koşular ile referans çözümleri hızlı kalır. Ayrışım tamamlanamıyorsa matris sayısal olarak pozitif
     tanımlı değildir: null döner, çağıran bunu AÇIK bir hata yapar (sessiz yedek çözüm yoktur). */
  function bandCholesky(S, band) {
    const n = S.length, L = Array.from({ length: n }, () => new Float64Array(band + 1));
    for (let j = 0; j < n; j++) {
      let d = S[j][j];
      for (let k = Math.max(0, j - band); k < j; k++) d -= L[j][j - k] * L[j][j - k];
      if (!(d > 0) || !Number.isFinite(d)) return null;
      L[j][0] = Math.sqrt(d);
      for (let i = j + 1; i <= Math.min(n - 1, j + band); i++) {
        let s = S[i][j];
        for (let k = Math.max(0, i - band); k < j; k++) s -= L[i][i - k] * L[j][j - k];
        L[i][i - j] = s / L[j][0];
      }
    }
    return { L, band, n };
  }
  function choleskySolve({ L, band, n }, b) {
    const y = Float64Array.from(b);
    for (let i = 0; i < n; i++) {
      for (let k = Math.max(0, i - band); k < i; k++) y[i] -= L[i][i - k] * y[k];
      y[i] /= L[i][0];
    }
    for (let i = n - 1; i >= 0; i--) {
      for (let k = i + 1; k <= Math.min(n - 1, i + band); k++) y[i] -= L[k][k - i] * y[k];
      y[i] /= L[i][0];
    }
    return Array.from(y);
  }
  /* Bant dışı girdiler sıfırdır; yalnız bandı çarpmak sonucu değiştirmez. */
  function bandMatVec(A, v, band) {
    const n = A.length, out = new Array(n);
    for (let i = 0; i < n; i++) {
      let acc = 0;
      for (let j = Math.max(0, i - band); j <= Math.min(n - 1, i + band); j++) acc += A[i][j] * v[j];
      out[i] = acc;
    }
    return out;
  }

  /* Serbest düğümlerde (K+H) v = λ M v probleminin en büyük özdeğeri. M simetrik pozitif tanımlı olduğundan
     λ > λ_max  ⇔  λM − (K+H) pozitif tanımlı; bu yüzden ikiye bölme yeterlidir.
     Neden kuvvet yinelemesi DEĞİL: yakın özdeğerlerde erken durup λ_max'ı küçük, dolayısıyla Δt_kr'yi gereğinden BÜYÜK
     (güvensiz yönde) bulabilir. */
  function largestEigenvalue(asm) {
    const { free, M, A, mesh } = asm;
    if (!free.length) return null;
    const Mf = free.map((i) => free.map((j) => M[i][j])), Af = free.map((i) => free.map((j) => A[i][j]));
    const above = (lambda) => bandCholesky(Mf.map((row, i) => row.map((m, j) => lambda * m - Af[i][j])), mesh.p) !== null;
    let lo = 0, hi = 1;
    while (!above(hi)) { lo = hi; hi *= 2; if (!Number.isFinite(hi)) throw new Error('The stability estimate failed.'); }
    for (let it = 0; it < 200 && hi - lo > 1e-13 * hi; it++) {
      const mid = (lo + hi) / 2;
      if (above(mid)) hi = mid; else lo = mid;
    }
    return hi;
  }

  /* Doğrusal, zamandan bağımsız katsayılı M Ṫ + (K+H) T = F için θ-yönteminin her modundaki büyütme çarpanı
     g = (1 − (1−θ)Δtλ)/(1 + θΔtλ). |g| ≤ 1 her λ ≥ 0 için: θ ≥ 1/2'de her Δt'de; θ < 1/2'de Δt ≤ 2/((1−2θ)λ_max) iken.
     Bu, tutarlı kütle matrisi içindir (kütle toplama yok). Kararlılık doğruluk ya da salınımsızlık demek DEĞİLDİR:
     −1 < g < 0 olan modlar sönerek işaret değiştirir. */
  function stability(asm, theta) {
    const lambdaMax = largestEigenvalue(asm);
    if (lambdaMax === null || !(lambdaMax > 0)) return { lambdaMax, dtCritical: Infinity };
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

  /* Zaman adımlama. Dönüş: her zaman düzeyinin düğüm değerleri; bütün grafik ve animasyonlar YALNIZ bunları okur.
     T⁰ = T₀(x_i) (3.94): düğüm ara değerlemesi. Dirichlet düğümünde T₀ ile g(0) uyuşmuyorsa veri SESSİZCE değiştirilmez:
     T⁰ = T₀ kalır, t > 0'da g uygulanır ve uyarı verilir. keepSystems: kitap biçiminde saklanacak ilk adım sayısı.

     ENERJİ KAYITLARI (balance): energy[n] = 1ᵀMTⁿ = ∫ ρc_p T_h dx (yayınım biçiminde ∫ T_h dx). Her adımda θ ağırlıklı
     ısı gücü: source = ∫Q, left/right = o uçtan GİREN akı. Taşınımda q = h(T∞ − T_h) (büyük h'de aynı düğümün
     denkleminden, aşağıdaki gerekçeyle; o durumda denge o düğümü bağımsız olarak sınamaz); akı ucunda verilen q; Dirichlet
     ucunda TUTARLI (uyumlu) akı: o düğümün atılan denkleminin kalıntısı
         q_d = [M (Tⁿ⁺¹−Tⁿ)/Δt + (K+H) T_θ − F_θ]_d.
     1ᵀK = 0 olduğundan energy[n+1] − energy[n] = Δt (source + left + right) özdeşliği yuvarlama düzeyinde sağlanmalıdır.
     residual bu özdeşliğin açığıdır: cebirsel TUTARLILIK denetimidir, ayrıklaştırma hatası hakkında bir şey söylemez. */
  function solve(pb, keepSystems = 1) {
    const steps = checkProblem(pb), asm = assemble(pb), { mesh, free, dirichlet, M, A } = asm, band = mesh.p, warnings = [];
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
    const quadrature = quadratureCheck(pb, asm, [0, pb.tEnd / 2, pb.tEnd]);
    if (Math.max(quadrature.matrix, quadrature.source) > 1e-8)
      warnings.push(`Quadrature warning: with more integration points the element matrices change by ${quadrature.matrix.toExponential(1)} and the source load by ${quadrature.source.toExponential(1)} (relative). A coefficient or the source is not smooth inside an element; put its kinks or jumps on element boundaries, or refine the mesh.`);

    const { lhs, rhs: B } = stepMatrices(asm, pb.theta, pb.dt);
    const lhsFree = free.map((i) => free.map((j) => lhs[i][j]));
    const factor = free.length ? bandCholesky(lhsFree, band) : null;
    if (free.length && !factor) throw new Error('The time step matrix is numerically singular (not positive definite in floating point). Check the size of ρc_p, k, h and Δt.');

    const weights = M.map((row) => row.reduce((acc, v) => acc + v, 0));          // 1ᵀM: M simetrik
    const energyOf = (T) => weights.reduce((acc, w, i) => acc + w * T[i], 0);
    const forces = (t) => {
      const source = sourceVector(asm, t), F = [...source], ends = {};
      for (const side of SIDES) { ends[side] = boundaryLoad(asm, side, t); F[asm.boundary[side].node] += ends[side]; }
      return { F, sourceAt: source, source: source.reduce((acc, v) => acc + v, 0), ends };
    };
    const times = [0], T = [first], systems = [], balance = { energy: [energyOf(first)], steps: [] };
    let previous = forces(0);
    for (let s = 1; s <= steps; s++) {
      /* Neden tn = s·Δt: Δt'yi biriktirerek toplamak yuvarlama kayması üretir; son düzey tam tEnd olmalıdır. */
      const t1 = s === steps ? pb.tEnd : s * pb.dt, th = pb.theta;
      const now = forces(t1), T0 = T[s - 1];
      const full = bandMatVec(B, T0, band).map((v, i) => v + pb.dt * (th * now.F[i] + (1 - th) * previous.F[i]));
      const values = dirichlet.map((d) => sample(d.value, t1, 'The boundary value'));
      const next = new Array(mesh.count).fill(0);
      dirichlet.forEach((d, k) => { next[d.node] = values[k]; });
      if (free.length) {
        const reduced = free.map((i) => full[i] - dirichlet.reduce((acc, d, k) => acc + lhs[i][d.node] * values[k], 0));
        choleskySolve(factor, reduced).forEach((v, k) => { next[free[k]] = v; });
      }
      if (!next.every(Number.isFinite)) throw new Error(`The solution is not finite at t = ${t1}.`);

      const mixed = next.map((v, i) => th * v + (1 - th) * T0[i]);
      /* i. düğümün ayrık denkleminin sol tarafı eksi yükü: [M (Tⁿ⁺¹−Tⁿ)/Δt + operator·T_θ]_i − load. size, toplanan
         terimlerin mutlak değerleri toplamıdır: sonucun yuvarlama hatası yaklaşık ε × size büyüklüğündedir. */
      const nodeEquation = (operator, i, load) => {
        let value = -load, size = Math.abs(load);
        for (let j = Math.max(0, i - band); j <= Math.min(mesh.count - 1, i + band); j++) {
          const transport = operator[i][j] * mixed[j];
          value += M[i][j] * (next[j] - T0[j]) / pb.dt + transport;
          size += Math.abs(M[i][j]) * (Math.abs(next[j]) + Math.abs(T0[j])) / pb.dt + Math.abs(transport);
        }
        return { value, size };
      };
      const record = { source: th * now.source + (1 - th) * previous.source };
      for (const side of SIDES) {
        const b = asm.boundary[side], i = b.node, given = th * now.ends[side] + (1 - th) * previous.ends[side];
        if (b.type === 'dirichlet') record[side] = nodeEquation(A, i, th * now.F[i] + (1 - th) * previous.F[i]).value;
        else if (b.type === 'convection') {
          /* Taşınım ucu serbest düğümdür: denklemi [M ΔT/Δt + (K+H) T_θ]_i = F_kaynak,i + h T∞ sağlanır. H ve h T∞ karşı
             tarafa alınırsa  h (T∞ − T_i) = [M ΔT/Δt + K T_θ]_i − F_kaynak,i : iki ifade TAM aritmetikte özdeştir.
             Kayan noktada farklı yerde bozulurlar: soldaki h büyükken (T_i → T∞, iki yakın sayının farkı h ile
             çarpılır), sağdaki k ya da M/Δt büyük, h küçükken. Her adımda, toplanan terimleri DAHA KÜÇÜK olan (yuvarlama
             hatasının birinci mertebe tahmini küçük olan) ifade kullanılır; ayarlanacak bir eşik yoktur.
             Kaynak yükü ayrı tutulur: F_i − h T∞ diye geri çıkarmak aynı götürmeyi geri getirirdi. */
          const hot = b.hbar * mixed[i], equation = nodeEquation(asm.K, i, th * now.sourceAt[i] + (1 - th) * previous.sourceAt[i]);
          record[side] = Math.abs(given) + Math.abs(hot) <= equation.size ? given - hot : equation.value;
        } else record[side] = given;
      }
      const energy = energyOf(next), change = energy - balance.energy[s - 1], input = pb.dt * (record.source + record.left + record.right);
      record.residual = change - input;
      /* Bağıl ölçek: özdeşliğe giren büyüklükler. Enerjinin kendisi de dahildir, çünkü ΔE iki büyük sayının farkıdır. */
      record.scale = weights.reduce((acc, w, i) => acc + Math.abs(w * next[i]), 0) + pb.dt * (Math.abs(record.source) + Math.abs(record.left) + Math.abs(record.right));
      balance.steps.push(record);
      balance.energy.push(energy);

      if (s <= keepSystems) systems.push({ t: t1, ...bookSystem(asm, lhs, full, values) });
      times.push(t1);
      T.push(next);
      previous = now;
    }
    return { ...asm, steps, times, T, systems, balance, stability: stab, quadrature, warnings };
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
  /* Eleman içindeki ∂T_h/∂x (ξ ∈ [−1, 1]). Düğümde iki komşu elemanın değeri FARKLI olabilir; hangi eleman sorulduğu açıktır. */
  function slopeAt(mesh, T, e, xi) {
    const dN = shapeDerivatives(mesh.p, xi);
    return mesh.connectivity[e].reduce((acc, I, k) => acc + dN[k] * T[I], 0) * 2 / mesh.h;
  }
  /* FEM'in türevinden doğrudan akı: q(x) = −k ∂T_h/∂x (pozitif: +x yönünde). Eleman eleman döner; eleman sınırlarında
     sıçrama FEM'in özelliğidir (sürekli çözümde akı süreklidir) ve yumuşatılmaz. */
  function fluxField(pb, asm, T, perElement = 9) {
    return asm.mesh.connectivity.map((_, e) => {
      const k = elementCoefficients(pb, e).k, kf = asFunction(k), segment = { element: e, x: [], q: [] };
      for (let s = 0; s < perElement; s++) {
        const xi = -1 + 2 * s / (perElement - 1), x = (e + (1 + xi) / 2) * asm.mesh.h;
        segment.x.push(x);
        segment.q.push(-kf(x) * slopeAt(asm.mesh, T, e, xi));
      }
      return segment;
    });
  }
  /* Uçtaki DOĞRUDAN akı (çubuğa giren): k ∂T_h/∂n. Tutarlı akıdan farkı bir hata göstergesidir (ölçüsü değildir): doğrudan
     akı O(h^p) yakınsar. */
  function directEndFlux(pb, asm, T, side) {
    const e = side === 'left' ? 0 : asm.mesh.n - 1, xi = side === 'left' ? -1 : 1, x = side === 'left' ? 0 : asm.mesh.L;
    return asFunction(elementCoefficients(pb, e).k)(x) * slopeAt(asm.mesh, T, e, xi) * xi;
  }

  /* Enerji dengesinin koşu toplamı: E(t_end) − E(0) = Σ Δt (kaynak + uçlar) + Σ kalıntı. */
  function balanceTotals(result, dt) {
    const total = { source: 0, left: 0, right: 0, change: result.balance.energy[result.steps] - result.balance.energy[0], residual: 0, relative: 0 };
    for (const step of result.balance.steps) {
      for (const key of ['source', 'left', 'right']) total[key] += dt * step[key];
      total.relative = Math.max(total.relative, step.scale ? Math.abs(step.residual) / step.scale : Math.abs(step.residual));
    }
    total.residual = total.change - total.source - total.left - total.right;
    return total;
  }

  /* VERİ t = tEnd değerinde DONDURULSAYDI oluşacak durağan problem (K+H) T∞ = F(tEnd). Zaman bağımlı çözümden ayrı bir
     sorudur ve ona hiçbir kısıt EKLEMEZ. İki uç da akı/yalıtım (ya da h = 0) ise K+H tekildir (boş uzay: sabitler):
       net = ∫Q + q_sol + q_sağ ≠ 0  →  durağan çözüm YOK (zaman bağımlı çözümde enerji sürekli artar/azalır);
       net = 0  →  durağan çözüm bir sabit eklemeye kadar belirlidir; zaman bağımlı çözümün gideceği sabiti BAŞLANGIÇ
                   ENERJİSİ belirler (burada energy(tEnd) ile aynı enerjili temsilci verilir). */
  function steadyState(pb, result) {
    const asm = result, t = pb.tEnd, F = loadVector(asm, t), n = asm.mesh.count, band = asm.mesh.p;
    const anchored = asm.dirichlet.length > 0 || SIDES.some((s) => asm.boundary[s].type === 'convection' && asm.boundary[s].hbar > 0);
    const values = asm.dirichlet.map((d) => d.value(t));
    const solveFor = (free, fixedNodes, fixedValues) => {
      const factor = bandCholesky(free.map((i) => free.map((j) => asm.A[i][j])), band);
      if (!factor) return null;
      const out = new Array(n).fill(0);
      fixedNodes.forEach((node, k) => { out[node] = fixedValues[k]; });
      const rhs = free.map((i) => F[i] - fixedNodes.reduce((acc, node, k) => acc + asm.A[i][node] * fixedValues[k], 0));
      choleskySolve(factor, rhs).forEach((v, k) => { out[free[k]] = v; });
      return out;
    };
    if (anchored) {
      const T = asm.free.length ? solveFor(asm.free, asm.dirichlet.map((d) => d.node), values) : (() => { const out = new Array(n).fill(0); asm.dirichlet.forEach((d, k) => { out[d.node] = values[k]; }); return out; })();
      return T ? { kind: 'unique', T } : { kind: 'singular', T: null };
    }
    const net = F.reduce((acc, v) => acc + v, 0), size = F.reduce((acc, v) => acc + Math.abs(v), 0);
    if (Math.abs(net) > 1e-10 * Math.max(size, 1e-300)) return { kind: 'none', T: null, net };
    /* Yalnız GÖSTERİM temsilcisi: bir düğüm 0'da tutulup çözülür, sonra enerjisi energy(tEnd) olacak sabit eklenir.
       Uyumlu yükte atılan denklem kendiliğinden sağlanır (satır toplamları sıfır). */
    const base = solveFor(Array.from({ length: n - 1 }, (_, i) => i + 1), [0], [0]);
    if (!base) return { kind: 'singular', T: null, net };
    const weights = asm.M.map((row) => row.reduce((acc, v) => acc + v, 0)), mass = weights.reduce((acc, v) => acc + v, 0);
    const shift = (result.balance.energy[result.steps] - weights.reduce((acc, w, i) => acc + w * base[i], 0)) / mass;
    return { kind: 'family', T: base.map((v) => v + shift), net };
  }

  return { checkProblem, makeMesh, elementMatrices, assemble, loadVector, sourceVector, boundaryLoad, quadratureCheck, bandCholesky, choleskySolve,
    largestEigenvalue, stability, stepMatrices, solve, valueAt, slopeAt, fluxField, directEndFlux, balanceTotals, steadyState,
    interfacesFit, compatibleElementCounts, layerOf, elementCoefficients, MAX_ELEMENTS, MAX_STEPS, MAX_DEGREE };
}

if (typeof module !== 'undefined' && module.exports) module.exports = { transientHeat };
else root.transientHeat = transientHeat;
})(typeof window !== 'undefined' ? window : globalThis);
