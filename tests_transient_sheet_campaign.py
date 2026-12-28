#!/usr/bin/env python3
"""tests_transient_sheet_campaign.py — ÇÖZÜM KÂĞIDI doğrulama kampanyası (SS01–SS20):  python3 tests_transient_sheet_campaign.py

Motor kampanyası T01–T10'dan AYRIDIR; onların ölçütlerini ve kararlarını değiştirmez.
Sınanan şey KÂĞIDIN METNİDİR: sayılar make_sheet()['text'] içinden okunur ve burada, uygulamanın işlevleri
KULLANILMADAN kurulan beklentilerle karşılaştırılır (kesirli aritmetikle Lagrange matrisleri, tek Fourier kipinin kapalı
biçimli ayrık çözümü, elle çözülen kalıcı durum problemleri, uzay-zamanda tam temsil edilen üretilmiş çözümler,
kendi Gauss eliminasyonu ve Simpson integrali).

BAĞIMSIZLIK SINIRI: beklentiler aynı zayıf formdan ve aynı yazar tarafından türetilmiştir; üçüncü taraf doğrulaması
değildir. Problem girişi ve tarayıcı verisi için tests_transient_sheet.py'nin form yardımcısı ile aynı yazım kullanılır.
Gerçek tarayıcı (DOM, MathJax) burada sınanmaz.

KABUL ÖLÇÜTLERİ (ilk koşudan ÖNCE yazıldı):
  P  = basılan sayı (6 anlamlı basamak):  |fark| ≤ 2e-5·max(|beklenen|, ölçek) ; ölçek her denetimde belirtilir.
  S  = 'a × 10^b' (2 anlamlı basamak):    göreli fark ≤ 0.06.
  Y  = yapı: istenen bölüm/uyarı/durum var, istenmeyen yok.
  Hız: uzay P1 L² son hız 2 ± 0.1; zaman θ=1 hızı 1 ± 0.05, θ=0.5 hızı 2 ± 0.05.
Bir ölçüt sonuçtan sonra değiştirilirse eski ölçüt, sonuç ve gerekçe docs/TRANSIENT.md'ye yazılır.
pdflatex yoksa derleme denetimleri atlanır ve bu yazılır.
"""
import json
import math
import re
import shutil
import subprocess
from fractions import Fraction
from pathlib import Path

import server
import transient_checks
import transient_sheet

ROOT = Path(__file__).resolve().parent
passes = failures = 0


def check(case, name, ok, info=''):
    global passes, failures
    print(f"{'OK  ' if ok else 'FAIL'} {case} {name} {info}")
    passes += bool(ok)
    failures += not ok


def end(kind, value='', h='0'):
    return {'type': kind, 'value': value, 'h': h}


def form(**patch):
    out = {'model': 'material', 'interfaces': '', 'k': '1', 'rho': '1', 'cp': '1', 'alpha': '', 'rhoCp': '', 'source': '',
           'L': '1', 'n': '4', 'p': '1', 'theta': '1', 'dt': '0.01', 'tEnd': '0.1', 'T0': '0',
           'left': end('dirichlet', '0'), 'right': end('dirichlet', '0')}
    out.update(patch)
    return out


def sheet(problem, step=0, exact='', **extra):
    return transient_sheet.make_sheet({'module': 'transient', 'form': problem, 'step': step, 'exact': exact, **extra})


# ---------- kâğıt metni okuyucuları ----------
def section(text, title):
    parts = re.split(r'^## \d+\. ', text, flags=re.M)
    for part in parts:
        if part.split('\n', 1)[0].startswith(title):
            return part
    raise AssertionError(f'section missing: {title}')


def value(token):
    """Basılan sayı: ondalık, 'a\\times 10^{b}' ya da yıldız/r işaretli grup."""
    token = token.strip().replace('{*}', '').replace('^{*}', '').replace('^{r}', '').strip()
    if token.startswith('{') and token.endswith('}'):
        token = token[1:-1]
    m = re.fullmatch(r'(-?[\d.]+)\\times 10\^\{(-?\d+)\}', token)
    return float(m.group(1)) * 10 ** int(m.group(2)) if m else float(token)


NUMBER = r'-?\d+(?:\.\d+)?(?:\\times 10\^\{-?\d+\})?'


def after(text, marker):
    """marker'dan sonraki ilk sayı."""
    i = text.index(marker) + len(marker)
    m = re.compile(NUMBER).search(text, i)
    return value(m.group(0))


def matrix_after(text, marker, start=0):
    i = text.index(marker, start) + len(marker)
    a = text.index('\\begin{bmatrix}', i) + len('\\begin{bmatrix}')
    body = text[a:text.index('\\end{bmatrix}', a)]
    return [[value(c) for c in row.split('&')] for row in body.split('\\\\')]


def vector_after(text, marker):
    return [row[0] for row in matrix_after(text, marker)]


def table(text, header_marker):
    """header_marker içeren array'in \\hline sonrası satırları (hücre metinleri)."""
    i = text.index(header_marker)
    a = text.index('\\hline', i) + len('\\hline')
    body = text[a:text.index('\\end{array}', a)]
    return [[c.strip() for c in row.split('&')] for row in body.split('\\\\') if row.strip()]


def close(got, want, scale=0.0, rel=2e-5):
    return abs(got - want) <= rel * max(abs(want), scale, 1e-12)


def all_close(got, want, scale=0.0, rel=2e-5):
    flat_g = [v for row in got for v in (row if isinstance(row, list) else [row])]
    flat_w = [v for row in want for v in (row if isinstance(row, list) else [row])]
    size = max([scale] + [abs(float(v)) for v in flat_w])
    return len(flat_g) == len(flat_w) and all(close(g, float(w), size, rel) for g, w in zip(flat_g, flat_w))


def final_vector(result):
    return vector_after(section(result['text'], 'Numerical results'), '\\mathbf{T}(t_{end}) =')


def statuses(result):
    rows = table(section(result['text'], 'Verification'), '\\text{check} & \\text{what}')
    return {re.sub(r'\\text\{(.*)\}', r'\1', r[0]): re.sub(r'\\text\{(.*)\}', r'\1', r[2]) for r in rows}


def prose(text):
    """Satırlara bölünmüş metni arama için birleştirir."""
    return re.sub(r'\s+', ' ', ' '.join(m for m in re.findall(r'\\text\{((?:[^{}]|\{[^{}]*\}|\\[{}])*)\}', text)))


def warning_text(result):
    return prose(section(result['text'], 'Warnings and diagnostics'))


# ---------- bağımsız referanslar ----------
def solve(A, b):
    """Kısmi pivotlu Gauss eliminasyonu (float ya da Fraction)."""
    n = len(b)
    M = [list(A[i]) + [b[i]] for i in range(n)]
    for c in range(n):
        pivot = max(range(c, n), key=lambda r: abs(M[r][c]))
        M[c], M[pivot] = M[pivot], M[c]
        for r in range(c + 1, n):
            f = M[r][c] / M[c][c]
            M[r] = [a - f * d for a, d in zip(M[r], M[c])]
    out = [0] * n
    for r in range(n - 1, -1, -1):
        out[r] = (M[r][n] - sum(M[r][j] * out[j] for j in range(r + 1, n))) / M[r][r]
    return out


def polynomial_product(a, b):
    out = [Fraction(0)] * (len(a) + len(b) - 1)
    for i, x in enumerate(a):
        for j, y in enumerate(b):
            out[i + j] += x * y
    return out


def reference_basis(p):
    """[0,1] üzerinde eşit düğümlü Lagrange tabanı, Vandermonde sistemi kesirli çözülerek."""
    V = [[Fraction(j, p) ** m for m in range(p + 1)] for j in range(p + 1)]
    return [solve(V, [Fraction(int(i == j)) for j in range(p + 1)]) for i in range(p + 1)]


def integral01(c):
    return sum(v / (m + 1) for m, v in enumerate(c))


def element_matrices(p, h, k_poly, c_poly):
    """Eleman [0, h]; katsayılar ξ = s/h cinsinden kesir polinomları. M = h ∫ c N N dξ, K = (1/h) ∫ k N' N' dξ."""
    N = reference_basis(p)
    D = [[m * c[m] for m in range(1, p + 1)] for c in N]
    M = [[h * integral01(polynomial_product(c_poly, polynomial_product(N[i], N[j]))) for j in range(p + 1)] for i in range(p + 1)]
    K = [[integral01(polynomial_product(k_poly, polynomial_product(D[i], D[j]))) / h for j in range(p + 1)] for i in range(p + 1)]
    return M, K


def assemble(blocks, p):
    count = len(blocks) * p + 1
    out = [[Fraction(0)] * count for _ in range(count)]
    for e, block in enumerate(blocks):
        for i in range(p + 1):
            for j in range(p + 1):
                out[e * p + i][e * p + j] += block[i][j]
    return out


def mode_amplification(n, dt, theta):
    """Düzgün P1 ağında sin(πx_j) hem M'nin hem K'nin özvektörüdür: λh = (6/h²)(1−cos πh)/(2+cos πh)."""
    h = 1 / n
    lam = 6 / h ** 2 * (1 - math.cos(math.pi * h)) / (2 + math.cos(math.pi * h))
    return lam, (1 - (1 - theta) * dt * lam) / (1 + theta * dt * lam)


def interpolant_errors(n, amplitude, exact_amplitude):
    """e = a·I_h sin(πx) − b·sin(πx): L² ve H¹ yarı normu, eleman başına 200 aralıklı Simpson."""
    h, l2, h1 = 1 / n, 0.0, 0.0
    for e in range(n):
        left, right = amplitude * math.sin(math.pi * e * h), amplitude * math.sin(math.pi * (e + 1) * h)
        slope = (right - left) / h
        for q in range(201):
            x = e * h + h * q / 200
            w = (1 if q in (0, 200) else 4 if q % 2 else 2) * h / 600
            l2 += w * (left + slope * (x - e * h) - exact_amplitude * math.sin(math.pi * x)) ** 2
            h1 += w * (slope - exact_amplitude * math.pi * math.cos(math.pi * x)) ** 2
    return math.sqrt(l2), math.sqrt(h1)


# ---------- SS01 sabit sıcaklık ----------
r = sheet(form(T0='5', left=end('dirichlet', '5'), right=end('dirichlet', '5'), p='2'))
rows = table(section(r['text'], 'Numerical results'), '\\begin{array}{c|ccccc}')
check('SS01', 'sonuç tablosunun bütün sıcaklıkları 5', all(close(value(c), 5, 5) for row in rows for c in row[1:]))
check('SS01', 'son vektör 5 (9 düğüm)', all_close(final_vector(r), [5] * 9))
s = statuses(r)
# İlk ölçüt "V1–V7 PASS" idi ve ölçütün hatasıydı: uç sıcaklığı verilince V7 tanımı gereği uygulanamaz (docs/TRANSIENT.md).
check('SS01', 'V1–V6 PASS, V7 ve V8 NOT APPLICABLE, V9 NOT VERIFIED', all(s[f'V{i}'] == 'PASS' for i in range(1, 7)) and s['V7'] == 'NOT APPLICABLE' and s['V8'] == 'NOT APPLICABLE' and s['V9'] == 'NOT VERIFIED', str(s))
check('SS01', 'temiz problemde WARNING yok', not any(w['severity'] == 'WARNING' for w in r['warnings']))
error_text = prose(section(r['text'], 'Error analysis'))
check('SS01', 'analitik çözümsüz doğruluk iddia edilmez, hata tablosu yok', 'NOT assessed' in error_text and '\\begin{array}' not in section(r['text'], 'Error analysis'))

# ---------- SS02 kalıcı doğrusal profil, Dirichlet–akı ----------
r = sheet(form(k='3', T0='2 + 4x', left=end('dirichlet', '2'), right=end('flux', '12')))
check('SS02', 'T = 2 + 4x korunur', all_close(final_vector(r), [2 + 4 * j / 4 for j in range(5)]))
balance = section(r['text'], 'Heat balance')
check('SS02', 'uç ısıları: x=0 → −12·t, x=L → +12·t', close(after(balance, '\\text{in at } x=0:\\'), -1.2, 1.2) and close(after(balance, '\\text{in at } x=L:\\'), 1.2, 1.2))

# ---------- SS03 iki katmanlı kalıcı durum ----------
r = sheet(form(interfaces='0.5', k='1; 4', rho='1', cp='1', dt='10', tEnd='1000', right=end('dirichlet', '1')))
# Seri dirençler 0.5/1 ve 0.5/4 → q = 1/0.625 = 1.6, arayüz sıcaklığı 0.8.
check('SS03', 'düğüm sıcaklıkları 0, .4, .8, .9, 1', all_close(final_vector(r), [0, 0.4, 0.8, 0.9, 1]))
elements = section(r['text'], 'Element integrals')
check('SS03', 'iki sabit grup bildirilir', '2 constant group(s), 0 variable' in prose(elements))
M, _ = element_matrices(1, Fraction(1, 4), [Fraction(1)], [Fraction(1)])
check('SS03', 'her grubun matrisleri', all_close(matrix_after(elements, 'M^{(1)} ='), M) and all_close(matrix_after(elements, 'K^{(1)} ='), [[4, -4], [-4, 4]]) and all_close(matrix_after(elements, 'K^{(3)} ='), [[16, -16], [-16, 16]]))
K = matrix_after(section(r['text'], 'Global assembly'), '$$\\mathbf{K} =')
check('SS03', 'montajlanmış K: paylaşılan arayüz düğümünde 4 + 16', close(K[2][2], 20) and close(K[2][1], -4) and close(K[2][3], -16))

# ---------- SS04 tek Fourier kipi: ayrık kapalı biçim ----------
n, dt, steps = 8, 0.01, 10
for theta in (1.0, 0.5, 0.75):
    r = sheet(form(n=str(n), theta=str(theta), T0='sin(pi x)'), 0, 'exp(-pi^2 t) sin(pi x)')
    _, g = mode_amplification(n, dt, theta)
    want = [g ** steps * math.sin(math.pi * j / n) for j in range(n + 1)]
    check('SS04', f'θ={theta}: T(t_end) = g^N sin πx_j', all_close(final_vector(r), want, 1.0))
    check('SS04', f'θ={theta}: seçili adımın T^1 = g sin πx_j', all_close(vector_after(section(r['text'], 'Linear system of the step'), '\\mathbf{T}^{n+1} ='), [g * math.sin(math.pi * j / n) for j in range(n + 1)], 1.0))
    errors = section(r['text'], 'Error analysis')
    exact_amplitude = math.exp(-math.pi ** 2 * dt * steps)
    l2, h1 = interpolant_errors(n, g ** steps, exact_amplitude)
    nodal = abs(g ** steps - exact_amplitude)
    got = (after(errors, '\\|T_h - T\\|_{L^2}(t_{end}) ='), after(errors, '|T_h - T|_{H^1}(t_{end}) ='), after(errors, '\\max_j |T_j - T(x_j, t_{end})| ='))
    check('SS04', f'θ={theta}: L², H¹, düğüm hatası bağımsız Simpson ile', close(got[0], l2) and close(got[1], h1) and close(got[2], nodal), f'{got} ↔ {(l2, h1, nodal)}')
    rows = table(errors, '\\text{measure} &')
    l2_step, h1_step = interpolant_errors(n, g, math.exp(-math.pi ** 2 * dt))
    check('SS04', f'θ={theta}: tabloda seçili zaman ve t_end L², H¹; max satırı düğüm hatasından küçük değil',
          close(value(rows[2][1]), l2_step, rel=0.06) and close(value(rows[3][1]), h1_step, rel=0.06) and close(value(rows[2][2]), l2, rel=0.06) and value(rows[1][2]) >= value(rows[0][2]) * 0.999)
    check('SS04', f'θ={theta}: V8 PASS', statuses(r)['V8'] == 'PASS')

# ---------- SS05 pozitif ve negatif kaynak ----------
for sign in (1, -1):
    r = sheet(form(source=str(2 * sign), dt='10', tEnd='1000'))
    check('SS05', f'Q={2 * sign}: kalıcı durumda düğümler ±x(1−x)', all_close(final_vector(r), [sign * j / 4 * (1 - j / 4) for j in range(5)]))
    load = section(r['text'], 'Element load vectors')
    row = table(load, '\\text{elements} &')[0]
    entries = [value(v) for v in row[1].strip('() ').split(',\\ ')]
    check('SS05', f'Q={2 * sign}: dört özdeş elemanın yükü (±0.25, ±0.25) tek satırda', row[0] == '\\text{1, 2, 3, 4}' and all_close(entries, [0.25 * sign] * 2))
    F = vector_after(section(r['text'], 'Global assembly'), '\\mathbf{F}(t_n = 0) =')
    check('SS05', f'Q={2 * sign}: küresel F işaretli', all_close(F, [sign * v for v in (0.25, 0.5, 0.5, 0.5, 0.25)]))

# ---------- SS06 eleman matrisleri p = 1..4 ----------
for p in (1, 2, 3, 4):
    r = sheet(form(p=str(p), k='2', rho='3'))
    elements = section(r['text'], 'Element integrals')
    M, K = element_matrices(p, Fraction(1, 4), [Fraction(2)], [Fraction(3)])
    check('SS06', f'p={p}: M^(1), K^(1) kesirli bağımsız matrislerle', all_close(matrix_after(elements, 'M^{(1)} ='), M) and all_close(matrix_after(elements, 'K^{(1)} ='), K))
    check('SS06', f'p={p}: i ≤ j her integral adımı yazılı', all(f'{name}^{{(1)}}_{{{i}{j}}}' in elements for name in 'MK' for i in range(1, p + 2) for j in range(i, p + 2)))
    table_m = assemble([M] * 4, p)
    if len(table_m) <= 9:
        assembly = section(r['text'], 'Global assembly')
        check('SS06', f'p={p}: montajlanmış M ve K', all_close(matrix_after(assembly, '$$\\mathbf{M} ='), table_m) and all_close(matrix_after(assembly, '$$\\mathbf{K} ='), assemble([K] * 4, p)))


# ---------- SS07 üretilmiş çözümler: uzayda ve zamanda tam temsil edilen T = (1+t)(1+x²) ----------
# k = ρc_p = 1:  Q = T_t − T_xx = (1+x²) − 2(1+t). P2 uzayda tamdır; θ yöntemi zamanda doğrusal çözüm için tamdır.
def mms_end(kind, side):
    if kind == 'D':
        return end('dirichlet', '1+t' if side == 'left' else '2(1+t)')
    # içeri akı q = k ∂T/∂n: x=0'da −T_x = 0, x=1'de +T_x = 2(1+t); Robin: T∞ = T + q/h, h = 3.
    if kind == 'N':
        return end('flux', '0' if side == 'left' else '2(1+t)')
    return end('convection', '1+t' if side == 'left' else '2(1+t) + 2(1+t)/3', '3')


for left in 'DNR':
    for right in 'DNR':
        theta = {'D': '1', 'N': '0.5', 'R': '0.75'}[left]
        r = sheet(form(p='2', theta=theta, source='(1+x^2) - 2(1+t)', T0='1+x^2', left=mms_end(left, 'left'), right=mms_end(right, 'right')), 4, '(1+t)(1+x^2)')
        want = [1.1 * (1 + (j / 8) ** 2) for j in range(9)]
        s = statuses(r)
        check('SS07', f'{left}{right} θ={theta}: T(t_end) tam çözüm, adım T^5 tam çözüm',
              all_close(final_vector(r), want, 2.0) and all_close(vector_after(section(r['text'], 'Linear system of the step'), '\\mathbf{T}^{n+1} ='), [1.05 * (1 + (j / 8) ** 2) for j in range(9)], 2.0))
        check('SS07', f'{left}{right}: V2, V5, V6, V8 PASS; L² hata yuvarlama düzeyinde',
              all(s[k] == 'PASS' for k in ('V1', 'V2', 'V3', 'V5', 'V6', 'V8')) and after(section(r['text'], 'Error analysis'), '\\|T_h - T\\|_{L^2}(t_{end}) =') < 1e-9, str(s))


# ---------- SS08 iki uçta akı: sürekli korunum ----------
r = sheet(form(rho='2', T0='1', left=end('insulated'), right=end('flux', '3'), theta='0.5'))
balance = section(r['text'], 'Heat balance')
check('SS08', 'ΔE = q·t_end = 0.3 ve V7 PASS, V4 uygulanamaz', close(after(balance, '\\Delta E ='), 0.3, 2.0) and statuses(r)['V7'] == 'PASS' and statuses(r)['V4'] == 'NOT APPLICABLE')
check('SS08', 'yapay Dirichlet eklenmediği ve düzey uyarısı yazılır', 'no artificial Dirichlet condition is added' in prose(r['text']) and 'Neither end fixes' in warning_text(r))

# ---------- SS09 Robin kalıcı durum ----------
r = sheet(form(k='2', dt='10', tEnd='1000', right=end('convection', '10', '5')))
# T = a x ve k a = h (10 − a) → a = 50/7.
check('SS09', 'düğümler (50/7) x', all_close(final_vector(r), [50 / 7 * j / 4 for j in range(5)]))
assembly = section(r['text'], 'Global assembly')
H = matrix_after(assembly, '$$\\mathbf{H} =')
check('SS09', 'H yalnız son düğümde 5; F_5 = 50', all_close(H, [[5 if i == j == 4 else 0 for j in range(5)] for i in range(5)]) and all_close(vector_after(assembly, '\\mathbf{F}(t_n = 0) ='), [0, 0, 0, 0, 50]))

# ---------- SS10 uzay ve zaman yakınsaması: kâğıttaki tablolar bağımsız beklentiyle ----------
BRIDGE = r"""
const fs = require('fs');
const { transientHeat } = require('./transient_core.js');
const { transientData } = require('./transient_data.js');
const { transientError } = require('./transient_error.js');
const { femExtension } = require('./basis_core.js');
const core = new Function(fs.readFileSync('index.html', 'utf8').split('/*CORE-START*/')[1].split('/*CORE-END*/')[0]
  + '; return { shapeFunctions, shapeDerivatives, gaussLegendre, parseExpression, CONSTANTS };')();
const solver = transientHeat(core), D = transientData(core, solver, femExtension(core)), E = transientError(core, solver);
console.log(JSON.stringify(JSON.parse(fs.readFileSync(0, 'utf8')).map(({ form, exact }) => {
  const data = D.simulate(form);
  const u = exact ? E.timeExpression(exact) : null;
  if (u && !E.verifyExact(data.pb, u, data.times[data.steps]).ok) throw new Error('exact rejected');
  return D.sheetExtras(data, { run: E.runError(data.pb, data.result, u), space: E.spatialStudy(data.pb, u), time: E.temporalStudy(data.pb, u) });
})));
"""
node = shutil.which('node')
mode = form(n='4', T0='sin(pi x)', dt='0.01', tEnd='0.1')
exact_text = 'exp(-pi^2 t) sin(pi x)'
problems = [{'form': {**mode, 'theta': theta}, 'exact': exact_text} for theta in ('1', '0.5')]
if node:
    run = subprocess.run(['node', '-e', BRIDGE], cwd=ROOT, input=json.dumps(problems), capture_output=True, text=True, timeout=600)
    if run.returncode:
        raise RuntimeError(run.stderr[-1500:])
    extras = json.loads(run.stdout)
    studies = [sheet(p['form'], 0, exact_text, **x) for p, x in zip(problems, extras)]
    for theta, order, r in zip((1.0, 0.5), (1, 2), studies):
        part = section(r['text'], 'Convergence studies')
        space_rows = table(part, 'n & h &')
        expected = []
        for row in space_rows:
            n = int(row[0])
            lam, _ = mode_amplification(n, 0.01, theta)
            expected.append(interpolant_errors(n, math.exp(-lam * 0.1), math.exp(-math.pi ** 2 * 0.1)))
        check('SS10', f'θ={theta}: uzay tablosu L², H¹ = yarı-ayrık kapalı biçim (n = {[int(x[0]) for x in space_rows]})',
              len(space_rows) == 4 and all(close(value(row[2]), e[0], rel=0.06) and close(value(row[4]), e[1], rel=0.06) for row, e in zip(space_rows, expected)))
        check('SS10', f'θ={theta}: son uzay hızı L² 2±0.1, H¹ 1±0.1', abs(float(space_rows[-1][3]) - 2) <= 0.1 and abs(float(space_rows[-1][5]) - 1) <= 0.1)
        time_rows = table(part, '\\Delta t & \\text{steps}')
        reference_steps = int(re.search(r'Reference: (\d+) Crank', part).group(1))
        _, g_ref = mode_amplification(4, 0.1 / reference_steps, 0.5)
        sine_l2 = interpolant_errors(4, 1.0, 0.0)[0]
        wants = [abs(mode_amplification(4, value(row[0]), theta)[1] ** int(row[1]) - g_ref ** reference_steps) * sine_l2 for row in time_rows]
        check('SS10', f'θ={theta}: zaman tablosu L² = |g^N − g_ref^M|·‖I sin‖ (referans {reference_steps} adım)',
              len(time_rows) >= 3 and all(close(value(row[2]), w, rel=0.06) for row, w in zip(time_rows, wants)), str([(row[2], w) for row, w in zip(time_rows, wants)]))
        check('SS10', f'θ={theta}: zaman hızı {order}', all(abs(float(row[3]) - order) <= 0.05 for row in time_rows[1:]), str([row[3] for row in time_rows[1:]]))
        check('SS10', f'θ={theta}: tarayıcı kaynaklı olduğu yazılır; V10 ve V11 PASS', 'NOT recomputed' in prose(part) and statuses(r)['V10'] == 'PASS' and statuses(r)['V11'] == 'PASS')
    # SS11 başka koşuya ait ya da bozulmuş tarayıcı verisi
    stale = sheet({**mode, 'n': '8'}, 0, exact_text, **extras[0])
    check('SS11', 'başka ağın analizi gösterilmez', 'different run' in prose(section(stale['text'], 'Convergence studies')) and not stale['has_analysis'] and statuses(stale)['V10'] == 'NOT VERIFIED')
    tampered = {'browser': {**extras[0]['browser'], 'nodal': [v + 1e-3 for v in extras[0]['browser']['nodal']]}}
    check('SS11', 'bozulmuş tarayıcı sonucu V10 FAIL', statuses(sheet(problems[0]['form'], 0, '', **tampered))['V10'] == 'FAIL')
    EVIL = '\\input{/etc/passwd}'
    hostile = json.loads(json.dumps(extras[0]['analysis']))
    hostile['kind'], hostile['run']['total']['status']['l2'] = EVIL, EVIL
    hostile_browser = {**extras[0]['browser'], 'energy_end': EVIL}
    out = sheet({**problems[0]['form'], 'alpha': EVIL, 'rhoCp': EVIL, 'note': EVIL}, 0, '', analysis=hostile, browser=hostile_browser)
    check('SS11', 'istemci metni (analiz, tarayıcı, kullanılmayan alanlar) kâğıda ve .tex’e girmez',
          'passwd' not in out['text'] and 'passwd' not in out['tex'] and 'could not be read' in prose(section(out['text'], 'Convergence studies')))
    bad_numbers = [{'analysis': {'n': float('inf')}}, {'browser': {'nodal': [10 ** 400] * 5}}, {'analysis': {'n': 4, 'p': 1, 'dt': 10 ** 400}}]
    check('SS11', 'sonsuz ve taşan istemci sayıları kâğıdı düşürmez', all(not sheet(problems[0]['form'], 0, '', **b)['has_analysis'] for b in bad_numbers))
else:
    studies = []
    print('(node yok: SS10 ve SS11 ATLANDI)')

# ---------- SS12 yanlış analitik çözüm ----------
r = sheet(form(T0='sin(pi x)'), 0, 'exp(-t) sin(pi x)')
check('SS12', 'V8 FAIL, WARNING, hata tablosu yok', statuses(r)['V8'] == 'FAIL' and 'not used' in warning_text(r) and '\\begin{array}' not in section(r['text'], 'Error analysis'))

# ---------- SS13 uyarı yayılımı: koşul varken yazılır, yokken yazılmaz ----------
n = 8
r = sheet(form(n='8', T0='sin(pi x)', theta='0', dt='0.02', tEnd='0.1'))
h = 1 / n
lam_max = 6 / h ** 2 * (1 - math.cos((n - 1) * math.pi * h)) / (2 + math.cos((n - 1) * math.pi * h))
text = warning_text(r)
check('SS13', 'θ=0 kararlılık uyarısındaki sınır = 2/λ_max (kapalı biçim)', 'stability limit' in text and close(float(re.search(r'> ([\d.e-]+)\.', text[text.index('stability limit'):]).group(1)), 2 / lam_max, rel=1e-5), text[:200])
r = sheet(form(T0='1'))
check('SS13', 'uyumsuz veri uyarısı iki uçta', warning_text(r).count('Initial and boundary data disagree') == 2)
clean = sheet(form(T0='sin(pi x)', theta='1', dt='0.0005', tEnd='0.005'))
check('SS13', 'temiz problemde kararlılık, uyumsuzluk, kuadratür uyarısı yok', not any(w['severity'] == 'WARNING' for w in clean['warnings']) and 'stability limit' not in warning_text(clean) and 'disagree' not in warning_text(clean))
kink = sheet(form(source='abs(x - 0.3)'))
check('SS13', 'eleman içi köşeli kaynak kuadratür uyarısı verir', 'Quadrature check of this sheet' in warning_text(kink))
smooth = sheet(form(source='x^2'))
check('SS13', 'düzgün kaynak kuadratür uyarısı vermez', 'Quadrature check' not in warning_text(smooth))

# ---------- SS14 değişken katsayı: eleman integralleri ----------
r = sheet(form(p='2', k='1 + x^2', rho='1 + x'))
elements = section(r['text'], 'Element integrals')
h = Fraction(1, 4)
M, K = element_matrices(2, h, [Fraction(1), Fraction(0), h * h], [Fraction(1), h])
check('SS14', 'eleman 1: M ve K tam polinom integralleriyle (kesir)', all_close(matrix_after(elements, 'M^{(1)} \\approx'), M) and all_close(matrix_after(elements, 'K^{(1)} \\approx'), K))
worked = table(elements, 'q & x_q &')
check('SS14', 'örnek (1,1) tablosu: 16 satır; sütun toplamları M11 ve K11', len(worked) == 16 and close(sum(value(row[6]) for row in worked), float(M[0][0]), rel=1e-4) and close(sum(value(row[7]) for row in worked), float(K[0][0]), rel=1e-4))
check('SS14', 'yaklaşık olduğu yazılır, simgesel integral adımı yok', 'NOT evaluated symbolically' in prose(elements) and 'M^{(1)}_{11} =' not in elements)

# ---------- SS15 seçili θ adımı: sistem bağımsız kurulup çözülür ----------
theta, dt = Fraction(3, 4), Fraction(1, 100)
r = sheet(form(T0='x', source='1', theta='0.75', left=end('dirichlet', '0'), right=end('flux', '2')), 0)
step = section(r['text'], 'Linear system of the step')
Me, Ke = element_matrices(1, Fraction(1, 4), [Fraction(1)], [Fraction(1)])
Mg, Kg = assemble([Me] * 4, 1), assemble([Ke] * 4, 1)
F = [Fraction(1, 8), Fraction(1, 4), Fraction(1, 4), Fraction(1, 4), Fraction(1, 8) + 2]
old = [Fraction(j, 4) for j in range(5)]
lhs = [[Mg[i][j] + theta * dt * Kg[i][j] for j in range(5)] for i in range(5)]
carried = [sum((Mg[i][j] - (1 - theta) * dt * Kg[i][j]) * old[j] for j in range(5)) for i in range(5)]
full = [carried[i] + dt * F[i] for i in range(5)]
reduced = solve([row[1:] for row in lhs[1:]], full[1:])
check('SS15', 'sol matris, taşınan terim, yük, r', all_close(matrix_after(step, '\\Delta t\\,\\mathbf{G} ='), lhs) and all_close(vector_after(step, '\\big]\\mathbf{T}^{n} ='), carried)
      and all_close(vector_after(step, '\\Delta t\\,\\mathbf{F}_\\theta ='), [dt * v for v in F]))
check('SS15', 'indirgenmiş sistem ve T^1 kesirli çözümle', all_close(matrix_after(step, '\\text{reduced system (unknown nodes):}'), [row[1:] for row in lhs[1:]]) and all_close(vector_after(step, '$$\\mathbf{T}^{n+1} ='), [0] + reduced))

# ---------- SS16 büyük ağ: kısaltma açıkça yazılır ----------
r = sheet(form(n='64', p='4', source='x', dt='0.02'))
text = prose(r['text'])
check('SS16', 'matris ve yük kısaltmaları bildirilir', 'are abbreviated' in text and 'further rows are not printed' in text and '\\vdots' in r['text'])
check('SS16', 'kâğıt sınırlı uzunlukta (< 120 kB), bütün bölümler yerinde', len(r['text']) < 120_000 and all(section(r['text'], t) for t in ('Element load vectors', 'Verification', 'Warnings and diagnostics')))

# ---------- SS17 yapı ----------
text = smooth['text']
numbers = [int(v) for v in re.findall(r'^## (\d+)\. ', text, re.M)]
check('SS17', 'bölümler 1..26 kesintisiz', numbers == list(range(1, 27)), str(numbers))
verification = section(text, 'Verification')
records = [b for b in verification.split('$$') if re.search(r'V\d+ \[(PASS|CONDITIONAL|FAIL|NOT VERIFIED|NOT APPLICABLE)\]', b)]
check('SS17', 'her denetim: durum, sınıf; uygulananlarda ölçüt, sonuç, kurduğu, kurmadığı',
      len(records) == len(statuses(smooth)) and all('class:' in b and ('Not applicable:' in b or all(w in b for w in ('Criterion:', 'Result:', 'Shows:', 'Does not show:'))) for b in records))
check('SS17', 'toplu puan ve bağımsız üçüncü taraf iddiası yok', 'There is no overall score' in prose(verification) and 'no check here is an independent third-party validation' in prose(text))

# ---------- SS18 V2 duyarlılığı: bozuk montaj yakalanır ----------
pb = transient_sheet.define_problem(form(k='1 + x^2', p='2', source='x', right=end('convection', '1', '2')), 0)
space = transient_sheet.Space(pb)
good = transient_checks.bilinear_check(space, transient_sheet.t, [0.0])['worst']
for key, matrix in (('M', space.M), ('K', space.K), ('H', space.H)):
    saved = matrix[8][8]
    matrix[8][8] = saved * (1 + 1e-6)
    bad = transient_checks.bilinear_check(space, transient_sheet.t, [0.0])['worst']
    matrix[8][8] = saved
    check('SS18', f'{key} tek girişte 1e-6 bozulma V2 eşiğini aşar', max(good.values()) <= transient_checks.BILINEAR_TOL < bad[key], f'{max(good.values()):.1e} → {bad[key]:.1e}')

# ---------- SS20 zamana bağlı yük: iki zaman düzeyi ayrı ----------
# Mutasyon denetiminden SONRA eklendi: t_n ve t_{n+1} yük sütunlarının karışmasını önceki hiçbir denetim görmüyordu.
r = sheet(form(source='t'), 4)
row = table(section(r['text'], 'Element load vectors'), '\\text{elements} &')[0]
got = [[value(v) for v in row[i].strip('() ').split(',\\ ')] for i in (1, 2)]
check('SS20', 'Q = t: eleman yükü Q·h/2, t_n = 0.04 ve t_{n+1} = 0.05 sütunlarında', all_close(got, [[0.005] * 2, [0.00625] * 2]), str(got))


# ---------- SS19 LaTeX ----------
if shutil.which('pdflatex'):
    samples = [('MMS Robin–Robin', sheet(form(p='2', source='(1+x^2) - 2(1+t)', T0='1+x^2', left=mms_end('R', 'left'), right=mms_end('R', 'right')), 0, '(1+t)(1+x^2)')),
               ('büyük ağ', r), ('köşeli kaynak ve uyarılar', kink), ('θ=0 kararsız', sheet(form(n='8', T0='1', theta='0', dt='0.02')))]
    samples += [(f'yakınsama tabloları {i + 1}', s) for i, s in enumerate(studies)]
    for name, result in samples:
        pdf = server.compile_pdf(result['tex'])
        check('SS19', f'.tex derlenir: {name}', pdf is not None and pdf[:4] == b'%PDF')
else:
    print('(pdflatex yok: SS19 ATLANDI)')

print()
if failures:
    raise SystemExit(f'{failures} kontrol BAŞARISIZ ({passes} geçti)')
print(f'{passes} kontrol geçti')
