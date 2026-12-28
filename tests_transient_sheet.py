#!/usr/bin/env python3
"""tests_transient_sheet.py — zamana bağlı çözüm kâğıdı (transient_sheet.py) ve sunucu yolu:  python3 tests_transient_sheet.py

Aynı FORM METNİ iki tarafa verilir: tarayıcı tarafı transient_data.js + transient_core.js (node), kâğıt tarafı
transient_sheet.py. Karşılaştırmayı sayfanın kendi işlevi (transient_data.sheetCheck) yapar; ayrıca toplamlar ve λ_max
burada doğrudan karşılaştırılır. İki uygulamanın uyuşması formülasyonun doğruluğunu KANITLAMAZ (onu
tests_transient_physics.js sınar); kitap sayıları ve kapalı biçim çözümler ayrıca denetlenir.
pdflatex yoksa derleme kontrolleri atlanır ve bu yazılır.
"""
import json
import math
import re
import shutil
import subprocess
import sys
import threading
import urllib.request

import mpmath
from http.server import ThreadingHTTPServer
from pathlib import Path

import server
import transient_sheet
from fem_sheet import UserError

ROOT = Path(__file__).resolve().parent
passes = failures = 0


def check(name, ok, info=''):
    global passes, failures
    print(f"{'OK  ' if ok else 'FAIL'} {name} {info}")
    passes += bool(ok)
    failures += not ok


BRIDGE = r"""
const fs = require('fs');
const { transientHeat } = require('./transient_core.js');
const { transientData } = require('./transient_data.js');
const { femExtension } = require('./basis_core.js');
const html = fs.readFileSync('index.html', 'utf8');
const core = new Function(html.split('/*CORE-START*/')[1].split('/*CORE-END*/')[0]
  + '; return { shapeFunctions, shapeDerivatives, gaussLegendre, parseExpression, CONSTANTS };')();
const solver = transientHeat(core), D = transientData(core, solver, femExtension(core));
console.log(JSON.stringify(JSON.parse(fs.readFileSync(0, 'utf8')).map(({ form, sheet }) => {
  const data = D.simulate(form);
  return { items: D.sheetCheck(data, sheet), totals: solver.balanceTotals(data.result, data.pb.dt), lambdaMax: data.result.stability.lambdaMax };
})));
"""


def browser_check(pairs):
    run = subprocess.run(['node', '-e', BRIDGE], cwd=ROOT, input=json.dumps(pairs), capture_output=True, text=True, timeout=600)
    if run.returncode:
        raise RuntimeError(run.stderr[-1500:])
    return json.loads(run.stdout)


def end(kind, side):
    value = {'dirichlet': '1 + 0.5 sin(3t)', 'flux': '2 cos(2t)' if side == 'left' else '-1 + t', 'convection': '3 + exp(-t)', 'insulated': ''}[kind]
    return {'type': kind, 'value': value, 'h': '2.5'}


def form(**patch):
    out = {'model': 'material', 'interfaces': '', 'k': '1 + x^2', 'rho': '2 + x', 'cp': '1 + 0.5 sin(x)', 'alpha': '', 'rhoCp': '',
           'source': 'x^2 sin(t) + exp(-t)', 'L': '1', 'n': '4', 'p': '2', 'theta': '0.5', 'dt': '0.01', 'tEnd': '0.2', 'T0': '1 + x - x^2',
           'left': end('dirichlet', 'left'), 'right': end('convection', 'right')}
    out.update(patch)
    return out


EXAMPLE_36 = {'model': 'diffusivity', 'L': '0.1', 'n': '2', 'p': '1', 'alpha': '1.125e-5, 1.375e-5', 'rhoCp': '4000000', 'theta': '1', 'dt': '100', 'tEnd': '100',
              'T0': '39.18', 'source': '', 'left': {'type': 'convection', 'h': '100', 'value': '400'}, 'right': {'type': 'dirichlet', 'value': '39.18'}}


def sheet(problem, step=0, exact='', symbolic=True):
    return transient_sheet.make_sheet({'module': 'transient', 'form': problem, 'step': step, 'exact': exact}, symbolic)


# ---------- 1. kâğıt ↔ tarayıcı ----------
cases = [('kitap Örnek 3.6 (α biçimi)', EXAMPLE_36, 0)]
letters = {'D': 'dirichlet', 'N': 'flux', 'R': 'convection'}
for index, combo in enumerate(['DD', 'DN', 'ND', 'NN', 'DR', 'RD', 'NR', 'RN', 'RR']):
    cases.append((f'{combo}, değişken malzeme, zamana bağlı Q ve sınır, P{index % 4 + 1}',
                  form(p=str(index % 4 + 1), theta=['1', '0.5', '0.75'][index % 3], left=end(letters[combo[0]], 'left'), right=end(letters[combo[1]], 'right')), index % 5))
cases += [
    ('üç katman, katman başına Q, P4', form(interfaces='0.25, 0.75', k='1; 8 + x; 0.2', rho='3; 1; 5', cp='1; 0.5; 2', source='1; x t; 0', n='8', p='4'), 19),
    ('ayrılamayan Q = sin(x − t), P3', form(source='sin(3x - 4t)', n='5', p='3'), 7),
    ('kaynaksız, yalıtılmış–akı, P2', form(source='', left=end('insulated', 'left'), right=end('flux', 'right')), 2),
    ('θ = 0, kararlı adım', form(n='4', p='1', theta='0', dt='0.001', tEnd='0.05'), 30),
    ('α biçimi, kaynak + akı + taşınım, ρc_p', form(model='diffusivity', alpha='0.5, 1, 0.7, 2', rhoCp='4', left=end('flux', 'left'), n='4', p='3'), 4),
    ('65 düğümden büyük ağ (matris karşılaştırılmaz)', form(n='32', p='4', dt='0.02'), 0),
]
results = [sheet(problem, step) for _, problem, step in cases]
checked = browser_check([{'form': problem, 'sheet': result} for (_, problem, _), result in zip(cases, results)])
for (name, problem, _), result, mine in zip(cases, results, checked):
    bad = [item['text'] for item in mine['items'] if item['ok'] is False]
    check(f'kâğıt ↔ tarayıcı: {name}', not bad and sum(item['ok'] is True for item in mine['items']) >= 3, '; '.join(bad))
    scale = max(1.0, *(abs(mine['totals'][k]) for k in ('source', 'left', 'right', 'change')))
    gap = max(abs(mine['totals'][k] - result['totals'][k]) for k in ('source', 'left', 'right', 'change'))
    check(f'ısı toplamları ve λ_max: {name}', gap < 1e-7 * scale and abs(mine['lambdaMax'] - result['lambda_max']) < 1e-8 * mine['lambdaMax'],
          f'{gap:.1e}, {abs(mine["lambdaMax"] / result["lambda_max"] - 1):.1e}')
check('büyük ağda matrisler gönderilmez, bu açıkça listelenir', results[-1]['matrices'] is None and any('not compared' in i['text'] for i in checked[-1]['items']))
check('çapraz kontrol gerçekten yakalar: bozulmuş tek değer', any(item['ok'] is False for item in browser_check(
    [{'form': EXAMPLE_36, 'sheet': {**results[0], 'nodal': [results[0]['nodal'][0] + 1e-4] + results[0]['nodal'][1:]}}])[0]['items']))

# ---------- 2. kitap sayıları ve kâğıdın içeriği ----------
book = results[0]
check('Örnek 3.6: T1 = 62.157, T2 = 43.086 (kitap, s. 85)', abs(book['nodal'][0] - 62.157) < 5e-4 and abs(book['nodal'][1] - 43.086) < 5e-4)
text = book['text']
titles = re.findall(r'^## (\d+)\. (.*)$', text, re.M)
expected = ['Physical problem', 'Input data and traceability', 'Governing equation', 'Initial condition', 'Boundary conditions', 'Material properties', 'Assumptions and scope',
            'Weak form: derivation', 'Boundary terms', 'Spatial discretization', 'Mesh and basis functions', 'Element integrals and matrices', 'Element load vectors', 'Global assembly',
            'Time discretization', 'θ-method', 'Linear system of the step n = 0', 'Parameters', 'Numerical results', 'Heat balance and numerical checks', 'Error analysis',
            'Convergence studies', 'Verification', 'Warnings and diagnostics', 'Interpretation of the results', 'Limits of this sheet']
check('kâğıt bölümleri sırasıyla ve numaralı', [t for _, t in titles] == expected and [int(i) for i, _ in titles] == list(range(1, len(expected) + 1)))
check('eleman matrisleri sabit katsayıda KESİN çarpanla yazılır', r'\frac{1}{3}' in text and 'exact integrals' in text)
check('seçili adım sistemi: matris, sağ taraf, çözüm', r'\mathbf{A} = ' in text and r'\mathbf{b} = ' in text and r'\mathbf{T}^{n+1} = ' in text)
check('analitik çözüm verilmezse doğruluk İDDİA EDİLMEZ', 'NOT assessed' in text.replace('}', '').replace('{', ''))
variable = sheet(cases[10][1], 3)['text']
check('değişken katsayı integralleri yaklaşık diye işaretli', 'Gauss quadrature (approximate' in variable and r'\approx' in variable)
nn = sheet(form(left=end('flux', 'left'), right=end('insulated', 'right')))['text']
flat = re.sub(r'\} \\\\ &\\text\{', ' ', nn)
check('Neumann–Neumann: yapay Dirichlet eklenmediği yazılır', 'no artificial Dirichlet condition is added' in flat)
unstable = sheet(form(source='', theta='0', dt='0.02', tEnd='0.1', n='8'))['text']
check('θ = 0 kararlılık sınırı aşılırsa kâğıt uyarır', 'WARNING' in unstable and 'stability limit' in unstable)
warned = sheet(form(source='', T0='5', left={'type': 'dirichlet', 'value': '0'}, right={'type': 'dirichlet', 'value': '0'}))['text']
check('uyumsuz başlangıç–sınır verisi kâğıtta yazılır', 'disagree' in warned)

# ---------- 3. analitik çözüm denetimi ----------
# T = e^{-t} sin πx, k = 1 + x², ρc_p = 6:  Q = ρc_p T_t − (k T_x)_x.
mms = form(k='1 + x^2', rho='2', cp='3', source='-6 exp(-t) sin(pi x) + pi^2 (1+x^2) exp(-t) sin(pi x) - 2x pi exp(-t) cos(pi x)', T0='sin(pi x)',
           left={'type': 'dirichlet', 'value': '0'}, right={'type': 'flux', 'value': '-2 pi exp(-t)'}, theta='1', tEnd='0.1')
good = sheet(mms, 0, 'exp(-t) sin(pi x)')
check('doğru analitik çözüm sembolik olarak doğrulanır, hatalar raporlanır', good['exact']['status'] == 'verified_symbolic' and 0 < good['exact']['errors']['l2'] < 0.01, str(good['exact']))
fine = sheet({**mms, 'n': '8', 'dt': '0.0005'}, 0, 'exp(-t) sin(pi x)')
check('ince ağ ve Δt ile kâğıttaki gerçek hata küçülür', fine['exact']['errors']['l2'] < good['exact']['errors']['l2'] / 4, f"{good['exact']['errors']['l2']:.2e} → {fine['exact']['errors']['l2']:.2e}")
for name, candidate, patch, word in [('yanlış ifade', 'exp(-2t) sin(pi x)', {}, 'equation'), ('akı işareti ters', 'exp(-t) sin(pi x)', {'right': {'type': 'flux', 'value': '2 pi exp(-t)'}}, 'right boundary'),
                                     ('başlangıç verisi farklı', 'exp(-t) sin(pi x)', {'T0': 'sin(pi x) + x'}, 'initial')]:
    out = sheet({**mms, **patch}, 0, candidate)
    check(f'analitik çözüm reddedilir: {name}', out['exact']['status'] == 'rejected' and word in out['exact']['reason'] and out['exact']['errors'] is None, out['exact']['reason'])
layered = sheet(form(interfaces='0.5', k='1; 2', rho='1', cp='1'), 0, 'x t')
check('katmanlı malzemede analitik çözüm kabul edilmez (denetlenmez)', layered['exact']['status'] == 'not_checked')
check('süre aşımı sonrası ikinci deneme analitik denetimi atlar ve bunu yazar', sheet(mms, 0, 'exp(-t) sin(pi x)', symbolic=False)['exact']['status'] == 'not_checked')

# ---------- 4. geçersiz ve kötü niyetli girdi ----------
bad = [('k negatif', form(k='x - 0.5'), 0, 'must be positive'), ('ρ ve c_p ikisi de negatif', form(rho='-1', cp='-1'), 0, 'must be positive'),
       ('arayüz eleman içinde', form(interfaces='0.3', k='1;2', rho='1', cp='1'), 0, 'interface falls inside'), ('p = 5', form(p='5'), 0, '1–4'),
       ('n = 65', form(n='65'), 0, '1–64'), ('çok fazla adım', form(dt='0.000001', tEnd='1'), 0, 'More than'), ('süre Δt katı değil', form(dt='0.03'), 0, 'multiple'),
       ('adım aralık dışı', form(), 999, 'between 0 and'), ('uç türü yok', form(left={'type': ''}), 0, 'choose'), ('h < 0', form(right={'type': 'convection', 'value': '1', 'h': '-1'}), 0, 'h ≥ 0'),
       ('uç değerinde x', form(left={'type': 'dirichlet', 'value': 'x'}), 0, 'must not depend on x'), ('T₀ içinde t', form(T0='t'), 0, 'must not depend on t'),
       ('k içinde t', form(k='1 + t'), 0, 'must not depend on t'), ('Q sonlu değil', form(source='1/(t - 0.1)'), 0, 'heat source Q cannot be evaluated'), ('boş problem', None, 0, 'does not contain'),
       ('α biçiminde ρc_p yok', form(model='diffusivity', alpha='1'), 0, 'ρc_p'),
       ('kod enjeksiyonu: __import__', form(source="__import__('os').system('true')"), 0, 'unexpected symbol "_"'),
       ('kod enjeksiyonu: nitelik erişimi', form(T0='x.__class__'), 0, 'symbol'), ('kod enjeksiyonu: sayı alanı', form(L='__import__'), 0, 'not a number'),
       ('dev üslü sayı', form(L='1e999999999'), 0, 'not a number'), ('sıfıra yuvarlanan dev üs', form(dt='1e-999999999'), 0, 'must be positive'),
       ('LaTeX enjeksiyonu', form(k='\\input{/etc/passwd}'), 0, 'symbol')]
for name, problem, step, word in bad:
    try:
        sheet(problem, step)
        message = '(hata yok)'
    except UserError as error:
        message = str(error)
    check(f'reddedilir: {name}', word in message, message[:110])

# ---------- 5. LaTeX ----------
latex = shutil.which('pdflatex')
if latex:
    samples = [('Örnek 3.6', book), ('katmanlı, P4', results[10]), ('analitik çözümlü', good), ('büyük ağ', results[-1]), ('analitik reddedilmiş', sheet(mms, 0, 'x t')),
               ('α biçimi, kaynaklı', results[14]), ('yalıtılmış–akı', results[12])]
    for name, result in samples:
        pdf = server.compile_pdf(result['tex'])
        check(f'.tex derlenir: {name}', pdf is not None and pdf[:4] == b'%PDF')
else:
    print('(pdflatex yok: LaTeX derleme kontrolleri ATLANDI)')

# ---------- 5b. çok büyük h'de uç akıları: 80 basamaklı bağımsız ayrık referans ----------
# Eleman matrisleri ELLE yazılır (P2, sabit katsayı), sistem mpmath ile 80 basamakta çözülür. Bu duyarlıkta
# h (T∞ − T_b) güvenle hesaplanır; kâğıdın ve tarayıcının çift duyarlıklı akıları buna karşı sınanır.
def reference_fluxes(h, theta, n=4, steps=10, dt='0.02', k=2, c=3):
    with mpmath.workdps(80):
        h, theta, dt = mpmath.mpf(h), mpmath.mpf(theta), mpmath.mpf(dt)
        length, count = mpmath.mpf(1) / n, 2 * n + 1
        M, K = mpmath.zeros(count), mpmath.zeros(count)
        Me = [[4, 2, -1], [2, 16, 2], [-1, 2, 4]]
        Ke = [[7, -8, 1], [-8, 16, -8], [1, -8, 7]]
        for e in range(n):
            for i in range(3):
                for j in range(3):
                    M[2 * e + i, 2 * e + j] += c * length / 30 * Me[i][j]
                    K[2 * e + i, 2 * e + j] += k / (3 * length) * Ke[i][j]
        A = K.copy()
        A[count - 1, count - 1] += h
        ambient = lambda t: 4 + t
        T = mpmath.matrix([1 + 3 * mpmath.mpf(i) / (count - 1) for i in range(count)])
        free = range(1, count)
        lhs = M + theta * dt * A
        totals = {'left': mpmath.mpf(0), 'right': mpmath.mpf(0)}
        for step in range(1, steps + 1):
            full = (M - (1 - theta) * dt * A) * T
            full[count - 1] += dt * h * (theta * ambient(step * dt) + (1 - theta) * ambient((step - 1) * dt))
            reduced = mpmath.matrix([full[i] - lhs[i, 0] * 1 for i in free])
            solved = mpmath.lu_solve(mpmath.matrix([[lhs[i, j] for j in free] for i in free]), reduced)
            new = mpmath.matrix([1] + [solved[i] for i in range(count - 1)])
            mixed = theta * new + (1 - theta) * T
            totals['right'] += dt * h * (theta * ambient(step * dt) + (1 - theta) * ambient((step - 1) * dt) - mixed[count - 1])
            totals['left'] += dt * sum(M[0, j] * (new[j] - T[j]) / dt + K[0, j] * mixed[j] for j in range(count))
            T = new
        return {key: float(v) for key, v in totals.items()}


def flux_form(h, theta):
    return form(interfaces='', k='2', rho='3', cp='1', source='', n='4', p='2', theta=theta, dt='0.02', tEnd='0.2', T0='1 + 3x',
                left={'type': 'dirichlet', 'value': '1'}, right={'type': 'convection', 'value': '4 + t', 'h': h})


flux_cases = [(h, theta) for theta in ('1', '0.5') for h in ('0.001', '1', '10000', '1e8', '1e12', '1e16', '1e18', '1e22')]
flux_sheets = [sheet(flux_form(h, theta)) for h, theta in flux_cases]
flux_browser = browser_check([{'form': flux_form(h, theta), 'sheet': result} for (h, theta), result in zip(flux_cases, flux_sheets)])
for (h, theta), result, mine in zip(flux_cases, flux_sheets, flux_browser):
    reference = reference_fluxes(h, theta)
    gap = lambda got: max(abs(got[key] - reference[key]) / abs(reference[key]) for key in ('left', 'right'))
    check(f'uç ısı toplamları ↔ 80 basamaklı referans, h = {h}, θ = {theta}: tarayıcı ve kâğıt',
          gap(mine['totals']) < 1e-9 and gap(result['totals']) < 1e-9,
          f"tarayıcı {gap(mine['totals']):.1e}, kâğıt {gap(result['totals']):.1e} (sağ: referans {reference['right']:.9g}, kâğıt {result['totals']['right']:.9g})")
huge = sheet(flux_form('1e18', '1'))
flat_huge = re.sub(r'\} \\\\ &\\text\{', ' ', huge['text'])
written = re.search(r'the end x = L added ([0-9.]+)', flat_huge)
target = reference_fluxes('1e18', '1')['right']
check('h = 1e18: kâğıdın yorum satırı sağ uçtan giren ısıyı doğru yazar', bool(written) and abs(float(written.group(1).rstrip('.')) - target) < 1e-5 * target,
      f"yazılan {written.group(1).rstrip('.') if written else '(yok)'}, referans {target:.6g}")

# Kâğıtta aynı iki tehlike. (1) Kaynakla birlikte çok büyük h: referans, g = T∞ olan Dirichlet koşusunun uyumlu akısı.
with_source = {**flux_form('1e18', '1'), 'source': '40 + 25 x t'}
limit = sheet({**with_source, 'right': {'type': 'dirichlet', 'value': '4 + t'}, 'T0': '1 + 3x'})
for h in ('1e18', '1e30'):
    got = sheet({**with_source, 'right': {'type': 'convection', 'value': '4 + t', 'h': h}})['totals']['right']
    check(f'kâğıt, h = {h} ve sıfır olmayan kaynak: Robin ısısı Dirichlet sınırıyla uyuşur', abs(got - limit['totals']['right']) < 1e-8 * abs(limit['totals']['right']),
          f"{got:.10g} ↔ {limit['totals']['right']:.10g}")
# (2) Aşırı iletken katmanda ORTA h: kayıtlı akı hesaplanan sıcaklıktan h (T∞ − T_b) olarak kalmalı (tek geri Euler adımı).
for ratio in ('10^12', '10^16'):
    stiff = form(interfaces='0.5', k=f'1; {ratio}', rho='1', cp='1', source='', n='8', p='2', theta='1', dt='1000', tEnd='1000', T0='1',
                 left={'type': 'dirichlet', 'value': '1'}, right={'type': 'convection', 'value': '4', 'h': '5'})
    result = sheet(stiff)
    expected = 1000 * 5 * (4 - result['nodal'][-1])
    check(f'kâğıt, k oranı {ratio}, h = 5: kayıtlı ısı = hesaplanan sıcaklıktan Δt h (T∞ − T_b)', abs(result['totals']['right'] - expected) < 1e-11 * abs(expected),
          f"{result['totals']['right']:.12g} ↔ {expected:.12g}")

# ---------- 6. sunucu ----------
httpd = ThreadingHTTPServer(('127.0.0.1', 0), server.Handler)
threading.Thread(target=httpd.serve_forever, daemon=True).start()
url = f'http://127.0.0.1:{httpd.server_address[1]}'


def request(path, payload=None):
    data = None if payload is None else json.dumps(payload).encode()
    try:
        with urllib.request.urlopen(urllib.request.Request(url + path, data=data), timeout=200) as response:
            return response.status, response.read()
    except urllib.error.HTTPError as error:
        return error.code, error.read()


try:
    page = request('/transient.html')[1].decode()
    scripts = re.findall(r'<script src="([^":]+)"></script>', page)
    check('sayfanın bütün yerel betikleri sunulur', len(scripts) >= 5 and all(request('/' + name)[0] == 200 for name in scripts + ['transient3d.js']), str(scripts))
    check('sunucu Python kaynaklarını sunmaz', all(request(path)[0] == 404 for path in ('/transient_sheet.py', '/fem_sheet.py', '/server.py', '/../README.md')))
    status, body = request('/api/sheet', {'module': 'transient', 'form': EXAMPLE_36, 'exact': '', 'step': 0})
    data = json.loads(body)
    check('POST /api/sheet (zaman bağımlı) kâğıdı döndürür', status == 200 and data['module'] == 'transient' and abs(data['nodal'][0] - 62.157) < 5e-4)
    status, body = request('/api/sheet', {'module': 'transient', 'form': {**EXAMPLE_36, 'p': '9'}, 'step': 0})
    check('geçersiz girdi 400 ve okunur mesaj', status == 400 and 'degree' in json.loads(body)['error'])
    status, body = request('/api/sheet', {'module': 'transient', 'form': EXAMPLE_36, 'step': 0, 'tex': '\\input{/etc/passwd}'})
    check('istemcinin gönderdiği LaTeX kullanılmaz', status == 200 and 'passwd' not in json.loads(body)['tex'])
    if latex:
        status, body = request('/api/pdf', {'module': 'transient', 'form': EXAMPLE_36, 'exact': '', 'step': 0})
        check('POST /api/pdf (zaman bağımlı) PDF döndürür', status == 200 and body[:4] == b'%PDF')
    status, body = request('/api/sheet', {'alpha': '1', 'beta': '0', 'gamma': '0', 'f': '1', 'x0': 0, 'x1': 1, 'left': {'type': 'dirichlet', 'value': '0'},
                                          'right': {'type': 'dirichlet', 'value': '0'}, 'n': 2, 'degree': 1, 'method': 'galerkin'})
    check('statik kâğıt yolu aynen çalışır', status == 200 and 'nodal' in json.loads(body) and 'module' not in json.loads(body))
finally:
    httpd.shutdown()

print(f'\n{passes} kontrol geçti' if not failures else f'\n{failures} kontrol BAŞARISIZ ({passes} geçti)')
sys.exit(1 if failures else 0)
