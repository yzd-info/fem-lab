// Problem kurulum akışı testleri:  node tests_transient_setup.js
//
// Soru: sayfadaki HER denetim gerçekten çözücüye ulaşıyor mu? Bunun için sayfanın kendi betiği (transient_ui.js)
// DEĞİŞTİRİLMEDEN, transient.html'deki denetimlerden kurulan küçük bir sahte sayfada çalıştırılır: kutulara yazılır,
// sayfanın kendi olay dinleyicileri çalışır, "Run" gönderilir ve çözücüye giden problem nesnesi yakalanıp incelenir.
// Yeni bağımlılık (jsdom) eklememek için sahte sayfa yalnız betiğin kullandığı işlevleri taklit eder; bu yüzden
// yerleşim, çizim ve gerçek tarayıcı davranışı BURADA SINANMAZ (elle denetlenir).
const fs = require('fs');
const { spawnSync } = require('child_process');
const { transientHeat } = require('./transient_core.js');
const { transientData } = require('./transient_data.js');
const { transientError } = require('./transient_error.js');
const { errorNotes, DEVIATION } = require('./transient_notes.js');
const { femExtension } = require('./basis_core.js');

const read = (name) => fs.readFileSync(`${__dirname}/${name}`, 'utf8');
const pageHtml = read('transient.html'), indexHtml = read('index.html'), uiSource = read('transient_ui.js');
const python = process.env.PYTHON || (process.platform === 'win32' ? 'python' : 'python3');

let failures = 0;
function check(name, ok, info = '') { console.log(`${ok ? 'OK  ' : 'FAIL'} ${name} ${info}`); if (!ok) failures++; }
const close = (a, b, tol = 1e-10) => Math.abs(a - b) <= tol * Math.max(1, Math.abs(a), Math.abs(b));

/* ---------- SAHTE SAYFA ---------- */
function makePage() {
  const elements = new Map(), timers = [];
  let clock = 0, sheetRequests = [];
  function element(id, attributes = {}) {
    const listeners = {}, attrs = {};
    return {
      id, tag: attributes.tag || 'div', value: attributes.value ?? '', textContent: '', innerHTML: '', innerText: '', hidden: false, disabled: false, checked: false,
      className: '', dataset: attributes.dataset || {}, style: {}, clientWidth: 600, max: '', children: [],
      classList: { toggle() {}, add() {}, remove() {} },
      addEventListener(type, handler) { (listeners[type] = listeners[type] || []).push(handler); },
      emit(type, event) { for (const handler of listeners[type] || []) handler(event); },
      setAttribute(name, v) { attrs[name] = String(v); }, removeAttribute(name) { delete attrs[name]; }, getAttribute: (name) => attrs[name] ?? null,
      querySelectorAll: () => [], querySelector: () => null, closest: () => null, replaceChildren() {}, append() {}, scrollIntoView() {}
    };
  }
  /* transient.html'deki id'li öğeler; seçim kutusunun başlangıç değeri ilk seçeneği (ya da selected olanı). */
  for (const match of pageHtml.matchAll(/<(input|select|button|div|p|span|section|form|nav|h3)\b([^>]*\sid="([^"]+)"[^>]*)>/g)) {
    const [, tag, attributeText, id] = match;
    let value = attributeText.match(/\svalue="([^"]*)"/)?.[1] ?? '';
    if (tag === 'select') {
      const body = pageHtml.slice(match.index, pageHtml.indexOf('</select>', match.index));
      const options = [...body.matchAll(/<option value="([^"]*)"([^>]*)>/g)];
      value = (options.find((o) => o[2].includes('selected')) || options[0])?.[1] ?? '';
    }
    elements.set(id, element(id, { tag, value }));
  }
  const byModel = [...pageHtml.matchAll(/data-model="(\w+)"/g)].map((m, i) => element(`model-${i}`, { dataset: { model: m[1] } }));
  const document = {
    documentElement: element('html'), activeElement: null,
    getElementById(id) { if (!elements.has(id)) elements.set(id, element(id)); return elements.get(id); },
    querySelectorAll: (selector) => (selector === '[data-model]' ? byModel : []), createElement: () => element('new')
  };
  let simulated = [];
  const window = {
    transientHeat, transientError, femExtension, transientNotes: { errorNotes, DEVIATION },
    /* Yalnız GÖZLEM: veri katmanı aynen çalışır, çözücüye giden form ve sonuç kaydedilir. */
    transientData(...args) {
      const real = transientData(...args);
      return { ...real, simulate(form) { const data = real.simulate(form); simulated.push({ form, data }); return data; } };
    },
    addEventListener() {}, print() {}, MathJax: undefined
  };
  const fetch = async (url, options) => {
    if (url === '/index.html') return { ok: true, text: async () => indexHtml };
    if (url === 'api/sheet') {
      const payload = JSON.parse(options.body);
      sheetRequests.push(payload);
      const run = spawnSync(python, ['fem_sheet.py'], { cwd: __dirname, input: options.body, encoding: 'utf8', maxBuffer: 1 << 26 });
      const body = JSON.parse(run.stdout);
      return { ok: !body.error, json: async () => body };
    }
    return { ok: false, json: async () => ({ error: 'not found' }) };
  };
  const setTimeoutFake = (fn) => { timers.push({ fn, id: ++clock }); return clock; };
  const clearTimeoutFake = (id) => { const i = timers.findIndex((t) => t.id === id); if (i >= 0) timers.splice(i, 1); };
  new Function('window', 'document', 'localStorage', 'matchMedia', 'fetch', 'setTimeout', 'clearTimeout', uiSource)(
    window, document, { getItem: () => null, setItem() {}, removeItem() {} }, () => ({ matches: false, addEventListener() {} }), fetch, setTimeoutFake, clearTimeoutFake);

  const tick = () => new Promise((resolve) => setImmediate(resolve));
  async function flush() {
    for (let round = 0; round < 50; round++) {
      await tick();
      if (!timers.length) return;
      timers.shift().fn();
    }
  }
  const $ = (id) => document.getElementById(id);
  /* Kullanıcının bir kutuya yazması: değer değişir, kutunun ve formun olayları tarayıcıdaki sırayla çalışır. */
  async function type(id, value) {
    const target = $(id);
    target.value = String(value);
    target.emit('input', { target });
    $('form').emit('input', { target });
    await flush();
  }
  /* Katman kutusu: kutu innerHTML ile çizilir; önce GERÇEKTEN çizildiği denetlenir, sonra olay düzenleyiciye gönderilir. */
  async function typeLayer(i, key, value) {
    if (!$('layers').innerHTML.includes(`data-layer="${i}" data-key="${key}"`)) throw new Error(`there is no box for layer ${i + 1} ${key}`);
    const target = { dataset: { layer: String(i), key }, value: String(value) };
    $('layers').emit('input', { target });
    $('form').emit('input', { target });
    await flush();
  }
  async function click(id, target = {}) { $(id).emit('click', { target: { id, dataset: {}, closest: () => null, ...target } }); await flush(); }
  async function run() {
    const before = simulated.length;
    $('form').emit('submit', { preventDefault() {} });
    await flush();
    return simulated.length > before ? simulated[simulated.length - 1] : null;
  }
  async function stage(index) { $('stages').emit('click', { target: { closest: () => ({ dataset: { stage: String(index) } }) } }); await flush(); }
  return { $, type, typeLayer, click, run, stage, flush, sheetRequests, status: () => $('setup-status').textContent };
}

/* Temel problem: iki katman değil, tek malzeme; her iki uçta da kutular görünür olacak koşullar. */
async function basePage() {
  const page = makePage();
  await page.flush();
  await page.type('f-L', '1');
  await page.typeLayer(0, 'k', '2'); await page.typeLayer(0, 'rho', '3'); await page.typeLayer(0, 'cp', '4');
  await page.type('f-n-number', '4'); await page.type('f-p', '2'); await page.type('f-T0', '1 + x');
  await page.type('f-left-type', 'dirichlet'); await page.type('f-left-value', '1 + t');
  await page.type('f-right-type', 'convection'); await page.type('f-right-h', '5'); await page.type('f-right-value', '7');
  await page.type('f-theta', '1'); await page.type('f-dt', '0.1'); await page.type('f-tEnd', '0.5');
  return page;
}

/* Çözücüye giden problemin parmak izi: fonksiyonlar örnek noktalarda değerlendirilir. */
function fingerprint({ data }) {
  const pb = data.pb, xs = [0.1, 0.35, 0.6, 0.9].map((r) => r * pb.L), ts = [0, 0.13, 0.5];
  const side = (bc) => [bc.type, bc.h ?? null, bc.value ? ts.map((t) => bc.value(t)) : null];
  return JSON.stringify([pb.L, pb.n, pb.p, pb.theta, pb.dt, pb.tEnd, xs.map(pb.T0), side(pb.left), side(pb.right),
    pb.layers ? pb.layers.map((l) => [l.to, xs.map(l.k), xs.map(l.rho), xs.map(l.cp)]) : [pb.alpha, pb.rhoCp],
    pb.source ? xs.map((x) => ts.map((t) => pb.source(x, t))) : null, data.frames[data.steps]]);
}

async function main() {
  /* ---------- 1. Boş sayfa ---------- */
  {
    const page = makePage();
    await page.flush();
    check('sayfa boş başlar ve neyin eksik olduğunu söyler', /^Not ready: Length L/.test(page.status()), page.status());
    check('boş formda hiçbir kutu hatalı diye işaretlenmez', page.$('f-L').getAttribute('aria-invalid') === null);
    check('boş formla Run: çözücü çalışmaz, neden yazılır', (await page.run()) === null && /Length L/.test(page.$('error').textContent));
    check('başlangıçta tek malzeme kutuları çizilir, kalınlık sorulmaz', /data-key="k"/.test(page.$('layers').innerHTML) && !/data-key="thickness"/.test(page.$('layers').innerHTML));
  }

  /* ---------- 2. Her denetim çözücüye ulaşıyor ---------- */
  const reference = await (await basePage()).run();
  check('temel problem arayüzden kurulup çalışır', !!reference && reference.data.steps === 5 && reference.data.mesh.count === 9);
  {
    const pb = reference.data.pb;
    check('yazılan değerler çözücüdeki problemle aynı', pb.L === 1 && pb.n === 4 && pb.p === 2 && pb.theta === 1 && pb.dt === 0.1 && pb.tEnd === 0.5 && pb.T0(0.25) === 1.25
      && pb.left.type === 'dirichlet' && pb.left.value(0.5) === 1.5 && pb.right.type === 'convection' && pb.right.h === 5 && pb.right.value(2) === 7
      && pb.layers.length === 1 && pb.layers[0].k(0.5) === 2 && pb.layers[0].rho(0.5) === 3 && pb.layers[0].cp(0.5) === 4 && pb.source === null);
    check('çözümün sol ucu yazılan T(t)’yi izler', close(reference.data.frames[reference.data.steps][0], 1.5));
  }
  const cases = {
    'f-L': ['2', (pb) => pb.L === 2],
    'f-n-number': ['8', (pb) => pb.n === 8],
    'f-n': ['6', (pb) => pb.n === 6],
    'f-p': ['4', (pb) => pb.p === 4],
    'f-T0': ['cos(x)', (pb) => close(pb.T0(1), Math.cos(1))],
    'f-source': ['10x + t', (pb) => close(pb.source(0.5, 2), 7)],
    'f-left-type': ['flux', (pb) => pb.left.type === 'flux' && pb.left.value(1) === 2],
    'f-left-value': ['3 - 2t', (pb) => close(pb.left.value(1), 1)],
    'f-right-type': ['dirichlet', (pb) => pb.right.type === 'dirichlet' && pb.right.value(0) === 7],
    'f-right-h': ['50', (pb) => pb.right.h === 50],
    'f-right-value': ['2 + sin(t)', (pb) => close(pb.right.value(1), 2 + Math.sin(1))],
    'f-theta': ['0.5', (pb) => pb.theta === 0.5],
    'f-dt': ['0.05', (pb, d) => pb.dt === 0.05 && d.steps === 10],
    'f-tEnd': ['1', (pb, d) => pb.tEnd === 1 && d.steps === 10]
  };
  for (const [id, [value, expected]] of Object.entries(cases)) {
    const page = await basePage();
    await page.type(id, value);
    const got = await page.run();
    check(`denetim ${id} = "${value}" çözücüye ulaşır ve sonucu değiştirir`, !!got && expected(got.data.pb, got.data) && fingerprint(got) !== fingerprint(reference), got ? '' : page.$('error').textContent);
  }
  for (const [key, value, read_] of [['k', '9', (l) => l.k(0.5)], ['rho', '1 + x', (l) => l.rho(0.5)], ['cp', '8', (l) => l.cp(0.5)]]) {
    const page = await basePage();
    await page.typeLayer(0, key, value);
    const got = await page.run();
    check(`malzeme kutusu ${key} = "${value}" çözücüye ulaşır`, !!got && close(read_(got.data.pb.layers[0]), key === 'rho' ? 1.5 : Number(value)) && fingerprint(got) !== fingerprint(reference));
  }
  { // sol uçta taşınım: h kutusu yalnız bu durumda görünür
    const page = await basePage();
    await page.type('f-left-type', 'convection'); await page.type('f-left-h', '3');
    const got = await page.run();
    check('denetim f-left-h çözücüye ulaşır', !!got && got.data.pb.left.type === 'convection' && got.data.pb.left.h === 3);
  }
  { // özel θ
    const page = await basePage();
    await page.type('f-theta', 'custom');
    check('"other θ" seçilince θ kutusu görünür ve boşken hazır değildir', page.$('theta-custom-row').hidden === false && /θ/.test(page.status()));
    await page.type('f-theta-custom', '0.7');
    const got = await page.run();
    check('denetim f-theta-custom çözücüye ulaşır', !!got && got.data.pb.theta === 0.7 && fingerprint(got) !== fingerprint(reference));
  }
  { // yayınım biçimi: α ve ρc_p
    const page = await basePage();
    await page.type('f-model', 'diffusivity'); await page.type('f-alpha', '0.5, 1, 0.25, 2'); await page.type('f-rhoCp', '10');
    const got = await page.run();
    check('denetimler f-model, f-alpha, f-rhoCp çözücüye ulaşır', !!got && got.data.pb.alpha.join() === '0.5,1,0.25,2' && got.data.pb.rhoCp === 10 && !got.data.pb.layers && got.data.spec.model === 'diffusivity');
    await page.type('f-rhoCp', '20');
    const other = await page.run();
    check('ρc_p değişince çözüm değişir', !!other && fingerprint(other) !== fingerprint(got));
  }
  { // analitik çözüm kutusu hata analizine ulaşır
    const exactPage = async (exact) => {
      const page = await basePage();
      await page.type('f-L', '1'); await page.type('f-T0', 'sin(pi x)'); await page.type('f-left-value', '0'); await page.type('f-right-type', 'dirichlet'); await page.type('f-right-value', '0');
      await page.typeLayer(0, 'k', '1'); await page.typeLayer(0, 'rho', '1'); await page.typeLayer(0, 'cp', '1');
      await page.type('f-exact', exact); await page.run(); await page.stage(12); await page.click('stage-body', { id: 'analyse' });
      return page.$('details').innerHTML;
    };
    const withExact = await exactPage('exp(-pi^2 t) sin(pi x)'), without = await exactPage('');
    check('denetim f-exact hata analizine ulaşır (gerçek hata ↔ tahmin)', /True error against your exact solution/.test(withExact) && !/Estimates, not true errors/.test(withExact) && /Estimates, not true errors/.test(without) && !/True error against your exact solution/.test(without));
  }
  /* Süs denetim kalmasın: formdaki her denetim yukarıdaki sınamalardan birinde olmalı. */
  {
    const form = pageHtml.slice(pageHtml.indexOf('id="form"'), pageHtml.indexOf('</form>'));
    const ids = [...form.matchAll(/<(?:input|select)\b[^>]*\sid="([^"]+)"/g)].map((m) => m[1]).sort();
    const covered = [...Object.keys(cases), 'f-left-h', 'f-theta-custom', 'f-model', 'f-alpha', 'f-rhoCp', 'f-exact'].sort();
    check('formdaki her kutu bu testte sınanıyor (yeni kutu eklenirse bu satır başarısız olur)', ids.join() === covered.join(), `html: ${ids.filter((i) => !covered.includes(i))} / test: ${covered.filter((i) => !ids.includes(i))}`);
  }

  /* ---------- 3. Sol ve sağ uç bağımsız: 4 × 4 ---------- */
  {
    const types = ['dirichlet', 'flux', 'convection', 'insulated'], bad = [];
    for (const left of types) for (const right of types) {
      const page = await basePage();
      for (const [side, kind, value] of [['left', left, '2 + t'], ['right', right, '3 - t']]) {
        await page.type(`f-${side}-type`, kind);
        if (kind !== 'insulated') await page.type(`f-${side}-value`, value);
        if (kind === 'convection') await page.type(`f-${side}-h`, side === 'left' ? '2' : '6');
      }
      const got = await page.run(), pb = got?.data.pb;
      const ok = !!got && pb.left.type === left && pb.right.type === right && (left === 'insulated' || pb.left.value(1) === 3) && (right === 'insulated' || pb.right.value(1) === 2)
        && (left !== 'convection' || pb.left.h === 2) && (right !== 'convection' || pb.right.h === 6);
      if (!ok) bad.push(`${left}/${right} ${page.$('error').textContent}`);
    }
    check('16 sol × sağ koşul bileşiminin hepsi arayüzden kurulur; zamana bağlı değerler doğru uca gider', !bad.length, bad.join('; '));
  }

  /* ---------- 4. Katmanlı malzeme iş akışı ve çözüm kâğıdı ---------- */
  {
    const page = await basePage();
    await page.type('f-L', '0.5');
    await page.click('add-layer'); await page.click('add-layer');
    const boxes = page.$('layers').innerHTML;
    check('katman ekleme: üç katman, ilk ikisinde kalınlık kutusu, sonuncusu kalanı alır', /data-layer="2" data-key="k"/.test(boxes) && /data-layer="1" data-key="thickness"/.test(boxes) && !/data-layer="2" data-key="thickness"/.test(boxes));
    check('önce yazılan değerler katman eklenince korunur', /data-layer="0" data-key="k" value="2"/.test(boxes));
    check('eksik katman bilgisi katman numarasıyla söylenir', /Layer 1 thickness/.test(page.status()), page.status());
    check('hatalı kutu işaretlenir', page.$('layer-0-thickness').getAttribute('aria-invalid') === 'true');
    await page.typeLayer(0, 'thickness', '0.1'); await page.typeLayer(1, 'thickness', '0.2');
    for (const [i, k, rho, cp] of [[1, '8 + x', '5', '1'], [2, '0.5', '2', '6']]) { await page.typeLayer(i, 'k', k); await page.typeLayer(i, 'rho', rho); await page.typeLayer(i, 'cp', cp); }
    check('katman aralıkları ve kalan kalınlık gösterilir', page.$('layer-0-range').textContent === 'x = 0 … 0.1' && page.$('layer-1-range').textContent === 'x = 0.1 … 0.3'
      && page.$('layer-2-range').textContent === 'x = 0.3 … 0.5' && /^0\.2 \(rest/.test(page.$('layer-2-rest').textContent), [0, 1, 2].map((i) => page.$(`layer-${i}-range`).textContent).join(' | '));
    check('n = 4 iken sınırlar eleman içinde: hazır değil, uyumlu n düğmeleri sunulur', /interface falls inside/.test(page.status()) && /data-use-n="5"/.test(page.$('setup-fix').innerHTML) && /data-use-n="10"/.test(page.$('setup-fix').innerHTML));
    check('çubuk çizimi uyumsuz sınırı belirtir', /layer boundary inside an element/.test(page.$('rod').innerHTML));
    await page.click('setup-fix', { dataset: { useN: '10' } });
    check('"n = 10" düğmesi eleman sayısını ayarlar ve problem hazır olur', page.$('f-n-number').value === '10' && String(page.$('f-n').value) === '10' && /^Ready to run: 21 nodes \(20 unknowns\), element length h = 0\.05, 5 time steps\./.test(page.status()), page.status());
    await page.typeLayer(1, 'source', '4t');
    await page.type('f-source', '100x');
    const got = await page.run(), pb = got?.data.pb;
    check('üç katman çözücüde: sınırlar 0.1 ve 0.3, her katman kendi özelliğiyle', !!got && pb.layers.map((l) => l.to).join() === '0.1,0.3,0.5' && pb.layers.map((l) => l.k(0.2)).join() === '2,8.2,0.5'
      && pb.layers.map((l) => l.rho(0)).join() === '3,5,2' && pb.layers.map((l) => l.cp(0)).join() === '4,1,6', got ? '' : page.$('error').textContent);
    check('katmanın kendi Q’su o katmanda genel Q’nun yerine geçer', !!got && close(pb.source(0.05, 2), 5) && close(pb.source(0.2, 2), 8) && close(pb.source(0.4, 2), 40));
    check('her eleman doğru katmana bağlanır', !!got && got.data.result.elements.map((e) => e.layer).join('') === '0011112222');

    await page.stage(0);
    const formulas = page.$('formulas').innerHTML;
    check('Problem aşaması katmanları, Q’yu ve taşınım koşulunu yazar', /k = 8 \+ x|k = 8 \\,/.test(formulas) && /T_\\infty = 7/.test(formulas) && /h = 5,\\; T_\\infty/.test(formulas), formulas.slice(0, 80));

    await page.stage(13);
    await page.type('sheet-step', '0');
    await page.click('sheet-generate');
    const payload = page.sheetRequests.at(-1);
    check('kâğıt isteği çözücünün kullandığı formun aynısını gönderir', !!payload && payload.module === 'transient' && JSON.stringify(payload.form) === JSON.stringify(got.form)
      && payload.form.interfaces === '0.1, 0.3' && payload.form.k === '2; 8 + x; 0.5' && payload.form.source === '100x; 4t; 100x', payload ? payload.form.source : '(istek yok)');
    const verdict = page.$('sheet-check').innerHTML;
    check('sunucudaki ikinci uygulama aynı problemi çözer (sayfadaki çapraz kontrol geçer)', /Cross-check/.test(verdict) && /✓/.test(verdict) && !/✗/.test(verdict), page.$('sheet-status').textContent);

    /* Kutu koşudan SONRA değişirse: sonuç "eski" sayılır, kâğıt üretilemez, gönderilen form koşununkidir. */
    await page.typeLayer(0, 'k', '99');
    check('girdi koşudan sonra değişirse sonuç eski diye işaretlenir ve kâğıt düğmesi kapanır', page.$('stale').hidden === false && page.$('sheet-generate').disabled === true);

    await page.click('layers', { dataset: { removeLayer: '1' } });
    check('katman silme: iki katman kalır, diğerlerinin değerleri korunur', !/data-layer="2"/.test(page.$('layers').innerHTML) && /data-layer="1" data-key="k" value="0.5"/.test(page.$('layers').innerHTML) && /data-layer="0" data-key="k" value="99"/.test(page.$('layers').innerHTML));
    for (let i = 0; i < 10; i++) await page.click('add-layer');
    check('en çok 8 katman', /data-layer="7"/.test(page.$('layers').innerHTML) && !/data-layer="8"/.test(page.$('layers').innerHTML) && page.$('add-layer').disabled === true);
  }

  /* ---------- 5. Çalıştırmadan önce denetim ---------- */
  {
    const invalid = [
      ['f-L', '-1', /L must be a positive/, 'f-L'], ['f-n-number', '70', /1–64/, 'f-n-number'], ['f-n-number', '2.5', /1–64/, 'f-n-number'], ['f-T0', 'x +', /Initial condition/, 'f-T0'],
      ['f-T0', '1/(x - 0.5)', /not finite/, 'f-T0'], ['f-left-value', '2x', /Left end.*function of t/, 'f-left-value'], ['f-right-h', '-2', /h ≥ 0/, null], ['f-right-h', '', /Right end h/, 'f-right-h'],
      ['f-right-type', '', /Right end: choose/, 'f-right-type'], ['f-source', '1/(t - 0.25)', /heat source Q is not finite/i, null], ['f-dt', '0.3', /integer multiple/, null], ['f-dt', 'abc', /Δt/, 'f-dt'], ['f-tEnd', '', /Final time/, 'f-tEnd']];
    for (const [id, value, message, marked] of invalid) {
      const page = await basePage();
      await page.type(id, value);
      const status = page.status(), got = await page.run();
      check(`Run'dan önce uyarır ve Run çözmez: ${id} = "${value}"`, /^Not ready/.test(status) && message.test(status) && got === null && !!page.$('error').textContent
        && (!marked || page.$(marked).getAttribute('aria-invalid') === 'true'), status);
    }
    const page = await basePage();
    await page.typeLayer(0, 'k', '1 - 2x');
    check('negatif iletkenlik Run’dan önce bildirilir', /k must be positive/.test(page.status()), page.status());
    await page.typeLayer(0, 'k', '2; 3');
    check('kutuya ";" yazılamayacağı söylenir', /one expression per box/.test(page.status()), page.status());
    await page.typeLayer(0, 'k', '2');
    check('düzeltilince yeniden hazır, işaret kalkar', /^Ready to run/.test(page.status()) && page.$('layer-0-k').getAttribute('aria-invalid') === null, page.status());
    await page.type('f-theta', '0');
    check('θ = 0: kararlılık sınırı ve aşıldığında uyarı çalıştırmadan görünür', /Stability limit Δt_cr = /.test(page.status()) && /grow without bound/.test(page.status()), page.status());
    await page.type('f-theta', '1'); await page.type('f-T0', '5');
    check('başlangıç–sınır uyumsuzluğu çalıştırmadan uyarılır', /differ at x = 0/.test(page.status()), page.status());
  }

  /* ---------- 6. Sayfanın kurduğu TeX: kaçış hatası olmasın ---------- */
  {
    /* Şablon metninde tek ters bölü + , ; ! JavaScript tarafından yutulur ve ekrana ",;" gibi basılır. */
    const swallowed = uiSource.split('\n').map((line, i) => [i + 1, line]).filter(([, line]) => /(^|[^\\])(\\\\)*\\[;,!]/.test(line));
    check('transient_ui.js’te yutulan TeX boşluk komutu yok', !swallowed.length, swallowed.map(([i]) => `satır ${i}`).join(', '));
  }

  console.log(failures ? `\n${failures} kontrol BAŞARISIZ` : '\nTümü geçti');
  process.exit(failures ? 1 : 0);
}
main().catch((e) => { console.log(`FAIL test çalıştırılamadı: ${e.stack}`); process.exit(1); });
