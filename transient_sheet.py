#!/usr/bin/env python3
"""transient_sheet.py — 1B zamana bağlı ısı iletimi için çözüm kâğıdı (FEM LAB Time Dependent modülü).

Ayrı bir kâğıt altyapısı DEĞİLDİR: güvenli ayrıştırıcı, sayı/matris biçimleyicileri, şekil fonksiyonu türetimi ve LaTeX
belgesi fem_sheet.py'dendir; sunucu yolu (/api/sheet, /api/pdf), "## başlık / $$formül$$" blok biçimi ve MathJax gösterimi
statik çözücüyle aynıdır. fem_sheet.main, module = 'transient' istekleri buraya verir.

İKİNCİ UYGULAMA: tarayıcı çekirdeği (transient_core.js) bu dosyayla kod paylaşmaz. Buradaki montaj, zaman adımlama ve
denge hesabı Python'da yeniden yazılmıştır; sayfa iki sonucu yan yana gösterir. İki uygulama AYNI formülü gerçekler:
uyuşmaları formülün doğruluğunu kanıtlamaz (onu testlerdeki analitik ve üretilmiş çözümler sınar).

PROBLEM VE İŞARET KURALI transient_core.js başlığındakiyle aynıdır:
    ρc_p ∂T/∂t = ∂/∂x(k ∂T/∂x) + Q            (ya da  ∂T/∂t = ∂/∂x(α ∂T/∂x) + Q/(ρc_p))
    n dış normal, q = k ∂T/∂n çubuğa giren akı; taşınımda q = h (T∞ − T).

SAYILAR: sabit katsayılı eleman matrisleri KESİN (rasyonel) yazılır. Değişken katsayı ve kaynak integralleri 16 noktalı
Gauss–Legendre ile alınır (31. dereceye kadar polinomda tam) ve "≈" ile işaretlenir. Zaman adımlama çift duyarlıktır.

DOĞRULAMA, TANI VE İZLENEBİLİRLİK transient_checks.py'dedir (hesap yapar, LaTeX üretmez).

BÖLÜM HARİTASI: 1. girdi · 2. kuadratür ve bant cebiri · 3. uzay · 4. zaman ve denge · 5. analitik çözüm ·
6. kâğıt (6a eleman–montaj–zaman, 6b hata–doğrulama–uyarı) · 7. giriş
"""
import math
import textwrap

import sympy as sp

import fem_sheet as base
import transient_checks as checks
from fem_sheet import UserError, dec, tex_matrix, tex_column

x, s = base.x, base.s
t = sp.Symbol('t', real=True)
MAX_ELEMENTS, MAX_STEPS, GAUSS_POINTS = 64, 20000, 16
SIDES = ('left', 'right')
BC_TYPES = ('dirichlet', 'flux', 'convection', 'insulated')
MATRIX_LIMIT = 65          # çapraz kontrol için gönderilen en büyük düğüm sayısı
SAMPLES_PER_ELEMENT = 40   # en büyük hata için eleman başına örnek sayısı (alt tahmin)
CHECK_POINTS = 24          # kuadratür tanısında karşılaştırılan kural
GROUP_LIMIT, VARIABLE_LIMIT, LOAD_ROWS = 12, 6, 16
TRACE_RAW, TRACE_TEX = 30, 90     # bundan uzun girdi ifadeleri izlenebilirlik tablosunun altında ayrıca yazılır   # kâğıtta kısaltma sınırları; her kısaltma metinde söylenir


# ---------- 1. GİRDİ ----------
def number(text, label):
    """Sayı alanı: tarayıcıdaki Number() ile aynı yazımlar (1.125e-5 dahil). Değer tam kesir olarak saklanır."""
    raw = str(text if text is not None else '').strip()
    if not raw:
        raise UserError(f'{label}: enter a value.')
    try:
        value = float(raw)
    except ValueError:
        raise UserError(f'{label}: "{raw[:40]}" is not a number.')
    if not math.isfinite(value):
        raise UserError(f'{label}: "{raw[:40]}" is not a number.')
    # Kesir HAM METİNDEN değil, sonlu olduğu görülen sayının en kısa yazımından kurulur: '1e-999999999' gibi bir girdi
    # milyar basamaklı bir tam sayı üretmeye çalışırdı. Tarayıcı da aynı çift duyarlıklı sayıyı kullanır.
    return sp.Rational(repr(value))


def expression(text, variables, label):
    """İfade alanı. variables: 'x', 't' ya da 'xt'. Ayrıştırma ve beyaz liste fem_sheet.parse'ındır."""
    raw = str(text if text is not None else '').strip()
    if not raw:
        raise UserError(f'{label}: enter an expression or a number.')
    value = base.parse(raw, label, extra={'t': t})
    forbidden = [v for v, symbol in (('x', x), ('t', t)) if v not in variables and symbol in value.free_symbols]
    if forbidden:
        raise UserError(f'{label}: this must not depend on {forbidden[0]}.')
    if value.has(sp.zoo, sp.nan, sp.oo, sp.I):
        raise UserError(f'{label}: the expression is not a finite real function.')
    return value


def numeric(expr, label):
    """SymPy ifadesi → hızlı Python fonksiyonu f(x, t). Sonlu olmayan ya da karmaşık değer sessizce geçmez."""
    raw = sp.lambdify((x, t), expr, 'math')

    def f(xv, tv):
        try:
            value = float(raw(xv, tv))
        except (ValueError, ZeroDivisionError, OverflowError, TypeError):
            raise UserError(f'{label} cannot be evaluated at x = {xv:g}, t = {tv:g}.')
        if not math.isfinite(value):
            raise UserError(f'{label} is not finite at x = {xv:g}, t = {tv:g}.')
        return value
    return f


def per_layer(text, count, label):
    parts = [v.strip() for v in str(text if text is not None else '').split(';')]
    if len(parts) not in (1, count):
        raise UserError(f'{label}: {len(parts)} expressions given for {count} material layer(s).')
    return [parts[0 if len(parts) == 1 else i] for i in range(count)]


def define_problem(form, step):
    """Form metni (tarayıcıdakiyle aynı alanlar) → problem sözlüğü. Girdi sessizce düzeltilmez."""
    if not isinstance(form, dict):
        raise UserError('The request does not contain a problem.')
    n_value, p_value = number(form.get('n'), 'Elements n'), number(form.get('p'), 'Degree p')
    if not (n_value.is_Integer and 1 <= n_value <= MAX_ELEMENTS):
        raise UserError('Elements n: an integer in 1–64.')
    if not (p_value.is_Integer and 1 <= p_value <= 4):
        raise UserError('The polynomial degree must be an integer in 1–4.')
    n, p = int(n_value), int(p_value)
    L = number(form.get('L'), 'Length L')
    if not L > 0:
        raise UserError('L must be a positive number.')
    theta, dt, t_end = number(form.get('theta'), 'θ'), number(form.get('dt'), 'Time step Δt'), number(form.get('tEnd'), 'Final time')
    if not 0 <= theta <= 1:
        raise UserError('θ must satisfy 0 ≤ θ ≤ 1.')
    if not (dt > 0 and t_end > 0):
        raise UserError('Δt and the final time must be positive.')
    ratio = float(t_end / dt)
    steps = int(round(ratio))
    if not (steps >= 1 and abs(ratio - steps) <= 1e-9 * steps):
        raise UserError('The final time must be an integer multiple of Δt.')
    if steps > MAX_STEPS:
        raise UserError(f'More than {MAX_STEPS} time steps.')
    model = 'material' if form.get('model') == 'material' else 'diffusivity'
    h = L / n

    boundaries = {}
    for side, label in zip(SIDES, ('Left end', 'Right end')):
        spec = form.get(side) or {}
        kind = spec.get('type')
        if kind not in BC_TYPES:
            raise UserError(f'{label}: choose a condition type.')
        bc = {'type': kind, 'value': None, 'h': None}
        if kind != 'insulated':
            bc['value'] = expression(spec.get('value'), 't', f'{label} value')
        if kind == 'convection':
            bc['h'] = number(spec.get('h'), f'{label} h')
            if bc['h'] < 0:
                raise UserError('The convection coefficient must satisfy h ≥ 0.')
        boundaries[side] = bc

    source_text = str(form.get('source') or '').strip()
    layers = []
    if model == 'material':
        positions = [number(v, 'Interfaces') for v in str(form.get('interfaces') or '').split(',') if v.strip()]
        if not all(0 < v < L and (i == 0 or v > positions[i - 1]) for i, v in enumerate(positions)):
            raise UserError('Interfaces: give increasing positions strictly inside (0, L).')
        for v in positions:
            r = float(v / h)
            if abs(r - round(r)) > 1e-9 * max(1.0, r) or not 0 < round(r) < n:
                raise UserError('A material interface falls inside an element. Interfaces must lie on element boundaries.')
        count = len(positions) + 1
        fields = {key: per_layer(form.get(key), count, label) for key, label in (('k', 'k(x)'), ('rho', 'ρ(x)'), ('cp', 'c_p(x)'))}
        ends = positions + [L]
        for i in range(count):
            layers.append({'from': positions[i - 1] if i else sp.Integer(0), 'to': ends[i],
                           **{key: expression(fields[key][i], 'x', key) for key in fields}})
        rho_cp = None
    sources = []
    if source_text:
        parts = per_layer(source_text, len(layers) if layers else 1, 'Heat source Q')
        sources = [expression(part, 'xt', 'Heat source Q(x,t)') for part in parts]
    uses_rho_cp = model == 'diffusivity' and (bool(sources) or any(boundaries[side]['type'] in ('convection', 'flux') for side in SIDES))
    alphas = None
    if model == 'diffusivity':
        items = [v for v in str(form.get('alpha') or '').split(',') if v.strip()]
        if not items:
            raise UserError('α: enter a value (or one value per element).')
        values = [number(v, 'α') for v in items]
        if len(values) not in (1, n):
            raise UserError(f'α: {len(values)} values given for {n} elements.')
        alphas = values * n if len(values) == 1 else values
        if not all(a > 0 for a in alphas):
            raise UserError('α must be positive.')
        rho_cp = number(form.get('rhoCp'), 'ρc_p') if uses_rho_cp else sp.Integer(1)
        if not rho_cp > 0:
            raise UserError('ρc_p must be positive.')
    initial = expression(form.get('T0'), 'x', 'Initial condition T₀(x)')
    if not 0 <= step < steps:
        raise UserError(f'The step to show must be between 0 and {steps - 1}.')
    return {'model': model, 'n': n, 'p': p, 'L': L, 'h': h, 'theta': theta, 'dt': dt, 't_end': t_end, 'steps': steps, 'step': step,
            'layers': layers, 'alphas': alphas, 'rho_cp': rho_cp, 'uses_rho_cp': uses_rho_cp, 'sources': sources,
            'left': boundaries['left'], 'right': boundaries['right'], 'T0': initial,
            'scale': sp.Integer(1) if model == 'material' else 1 / rho_cp}


# ---------- 2. KUADRATÜR VE BANT CEBİRİ ----------
def gauss_legendre(m):
    """Legendre köklerinden m noktalı Gauss kuralı [−1, 1] üzerinde (Newton)."""
    points, weights = [], []
    for i in range(m):
        z = math.cos(math.pi * (i + 0.75) / (m + 0.5))
        for _ in range(100):
            p0, p1 = 1.0, z
            for k in range(2, m + 1):
                p0, p1 = p1, ((2 * k - 1) * z * p1 - (k - 1) * p0) / k
            slope = m * (z * p1 - p0) / (z * z - 1)
            delta = p1 / slope
            z -= delta
            if abs(delta) < 1e-15:
                break
        points.append(z)
        weights.append(2 / ((1 - z * z) * slope * slope))
    return points, weights


def band_cholesky(S, band):
    """Simetrik pozitif tanımlı bant matrisin Cholesky ayrışımı; tanımlı değilse None."""
    size = len(S)
    L = [[0.0] * (band + 1) for _ in range(size)]
    for j in range(size):
        d = S[j][j] - sum(L[j][j - k] ** 2 for k in range(max(0, j - band), j))
        if not (d > 0 and math.isfinite(d)):
            return None
        L[j][0] = math.sqrt(d)
        for i in range(j + 1, min(size, j + band + 1)):
            v = S[i][j] - sum(L[i][i - k] * L[j][j - k] for k in range(max(0, i - band), j))
            L[i][i - j] = v / L[j][0]
    return L


def cholesky_solve(L, band, b):
    size = len(b)
    y = list(b)
    for i in range(size):
        row = L[i]
        for k in range(max(0, i - band), i):
            y[i] -= row[i - k] * y[k]
        y[i] /= row[0]
    for i in range(size - 1, -1, -1):
        for k in range(i + 1, min(size, i + band + 1)):
            y[i] -= L[k][k - i] * y[k]
        y[i] /= L[i][0]
    return y


def band_matvec(A, v, band):
    size = len(v)
    out = [0.0] * size
    for i in range(size):
        lo, hi = max(0, i - band), min(size, i + band + 1)
        out[i] = sum(a * b for a, b in zip(A[i][lo:hi], v[lo:hi]))
    return out


# ---------- 3. UZAY ----------
class Space:
    """Ağ, eleman katsayıları, montaj, yük ve durağan işlemler. Kuadratür noktaları eleman içindedir."""

    def __init__(self, pb):
        self.pb = pb
        n, p = pb['n'], pb['p']
        self.p, self.count = p, n * p + 1
        L, h = float(pb['L']), float(pb['h'])
        self.length, self.h = L, h
        self.nodes = [L if i == self.count - 1 else i * h / p for i in range(self.count)]
        H = sp.Symbol('H', positive=True)
        N, dN = base.lagrange_basis(p, H)
        reference = [sp.expand(Nk.subs(s, s * H)) for Nk in N]              # s ∈ [0, 1] referans biçimi
        self.ref_basis = reference
        self.ref_M = sp.Matrix(p + 1, p + 1, lambda i, j: sp.integrate(reference[i] * reference[j], (s, 0, 1)))
        self.ref_K = sp.Matrix(p + 1, p + 1, lambda i, j: sp.integrate(sp.diff(reference[i], s) * sp.diff(reference[j], s), (s, 0, 1)))
        points, weights = gauss_legendre(GAUSS_POINTS)
        u = [(z + 1) / 2 for z in points]
        shapes = [sp.lambdify(s, Nk, 'math') for Nk in reference]
        slopes = [sp.lambdify(s, sp.diff(Nk, s), 'math') for Nk in reference]
        self.rule = [(ui, w / 2, [float(f(ui)) for f in shapes], [float(f(ui)) for f in slopes]) for ui, w in zip(u, weights)]
        self.shapes, self.slopes = shapes, slopes
        self.time = t                                          # doğrulama katmanı aynı zaman simgesini kullansın
        self.initial = numeric(pb['T0'], 'The initial condition')
        scale = float(pb['scale'])
        self.scale = scale
        self.M = [[0.0] * self.count for _ in range(self.count)]
        self.K = [[0.0] * self.count for _ in range(self.count)]
        self.elements = [self.element(e) for e in range(n)]
        for e, item in enumerate(self.elements):
            for i in range(p + 1):
                for j in range(p + 1):
                    self.M[e * p + i][e * p + j] += item['M'][i][j]
                    self.K[e * p + i][e * p + j] += item['K'][i][j]
        self.H = [[0.0] * self.count for _ in range(self.count)]
        self.ends = {}
        for side in SIDES:
            node = 0 if side == 'left' else self.count - 1
            bc = pb[side]
            hbar = float(bc['h']) * scale if bc['type'] == 'convection' else 0.0
            self.H[node][node] += hbar
            value = numeric(bc['value'], f'The {side} boundary value') if bc['value'] is not None else None
            self.ends[side] = {'node': node, 'type': bc['type'], 'hbar': hbar, 'value': value}
        self.A = [[k + c for k, c in zip(a, b)] for a, b in zip(self.K, self.H)]
        self.fixed = [self.ends[side]['node'] for side in SIDES if pb[side]['type'] == 'dirichlet']
        self.free = [i for i in range(self.count) if i not in self.fixed]
        self.prepare_source()

    def coefficients(self, e):
        """(k, c, katman no) — SymPy ifadeleri. Yayınım biçiminde c = 1, k = α_e."""
        pb = self.pb
        if pb['model'] == 'diffusivity':
            return pb['alphas'][e], sp.Integer(1), None
        mid = (sp.Integer(2 * e + 1) / 2) * pb['h']
        index = next((i for i, layer in enumerate(pb['layers']) if mid < layer['to']), len(pb['layers']) - 1)
        layer = pb['layers'][index]
        for key, label in (('k', 'k'), ('rho', 'ρ'), ('cp', 'c_p')):
            f = numeric(layer[key], label)
            for q in range(9):
                xv = (e + q / 8) * float(pb['h'])
                if not f(xv, 0.0) > 0:
                    raise UserError(f'{label} must be positive everywhere; at x = {xv:g} it is not.')
        return layer['k'], sp.together(layer['rho'] * layer['cp']), index

    def element(self, e):
        k, c, layer = self.coefficients(e)
        p, h = self.p, self.h
        constant = not (k.free_symbols or c.free_symbols)
        kf, cf = numeric(k, 'k'), numeric(c, 'ρc_p')
        M = [[0.0] * (p + 1) for _ in range(p + 1)]
        K = [[0.0] * (p + 1) for _ in range(p + 1)]
        for u, w, N, dN in self.rule:
            xv = (e + u) * h
            kv, cv = kf(xv, 0.0), cf(xv, 0.0)
            if not (kv > 0 and cv > 0):
                raise UserError(f'k and ρc_p must be positive; check x = {xv:g}.')
            for i in range(p + 1):
                for j in range(p + 1):
                    M[i][j] += w * cv * N[i] * N[j] * h
                    K[i][j] += w * kv * dN[i] * dN[j] / h
        return {'M': M, 'K': K, 'k': k, 'c': c, 'constant': constant, 'layer': layer, 'e': e}

    # Kaynak: Q her toplam terimi x'li ve t'li çarpana ayrılabiliyorsa uzay yük vektörleri BİR KEZ hesaplanır
    # (F_Q(t) = Σ S_i(t) F_i); ayrılamıyorsa her zaman düzeyinde kuadratür yapılır.
    def prepare_source(self):
        pb = self.pb
        self.source_terms, self.source_general = [], None
        if not pb['sources']:
            return
        per_element = []
        for e in range(pb['n']):
            index = 0 if len(pb['sources']) == 1 else self.elements[e]['layer']
            per_element.append(pb['sources'][index])
        self.element_source = per_element
        terms = {}
        for e, Q in enumerate(per_element):
            for term in sp.Add.make_args(sp.expand(Q)):
                space_part, time_part = term.as_independent(t, as_Add=False)
                if x in time_part.free_symbols:
                    self.source_general = [numeric(q, 'The heat source Q') for q in per_element]
                    return
                terms.setdefault(time_part, {}).setdefault(e, []).append(space_part)
        for time_part, by_element in terms.items():
            vector = [0.0] * self.count
            for e, parts in by_element.items():
                f = numeric(sp.Add(*parts), 'The heat source Q')
                for u, w, N, _ in self.rule:
                    value = f((e + u) * self.h, 0.0) * w * self.h * self.scale
                    for i in range(self.p + 1):
                        vector[e * self.p + i] += N[i] * value
            self.source_terms.append((numeric(time_part, 'The heat source Q'), vector))

    def source_vector(self, tv):
        F = [0.0] * self.count
        if self.source_general:
            for e, f in enumerate(self.source_general):
                for u, w, N, _ in self.rule:
                    value = f((e + u) * self.h, tv) * w * self.h * self.scale
                    for i in range(self.p + 1):
                        F[e * self.p + i] += N[i] * value
            return F
        for amplitude, vector in self.source_terms:
            a = amplitude(0.0, tv)
            F = [total + a * v for total, v in zip(F, vector)]
        return F

    def element_load(self, e, tv, rule=None):
        """Elemanın kaynak yük vektörü F_Q^(e)(t), montajdaki kuralla (rule verilirse onunla: kuadratür tanısı)."""
        if not self.pb['sources']:
            return [0.0] * (self.p + 1)
        if not hasattr(self, 'source_functions'):
            self.source_functions = [numeric(q, 'The heat source Q') for q in self.element_source]
        f, out = self.source_functions[e], [0.0] * (self.p + 1)
        for u, w, N, _ in (rule or self.rule):
            value = f((e + u) * self.h, tv) * w * self.h * self.scale
            for a in range(self.p + 1):
                out[a] += N[a] * value
        return out

    def reference_rule(self, points):
        """[0, 1] üzerinde (u, w, N, dN): montajın kuralıyla aynı yapı, istenen nokta sayısında."""
        z, weights = gauss_legendre(points)
        return [((v + 1) / 2, w / 2, [float(f((v + 1) / 2)) for f in self.shapes], [float(f((v + 1) / 2)) for f in self.slopes]) for v, w in zip(z, weights)]

    def boundary_load(self, side, tv):
        end = self.ends[side]
        if end['type'] == 'convection':
            return end['hbar'] * end['value'](0.0, tv)
        if end['type'] == 'flux':
            return self.scale * end['value'](0.0, tv)
        return 0.0

    def forces(self, tv):
        source = self.source_vector(tv)
        F = list(source)
        ends = {}
        for side in SIDES:
            ends[side] = self.boundary_load(side, tv)
            F[self.ends[side]['node']] += ends[side]
        return {'F': F, 'source_at': source, 'source': sum(source), 'ends': ends}

    def lambda_max(self):
        """A v = λ M v'nin en büyük özdeğeri: λM − A pozitif tanımlılığıyla ikiye bölme."""
        free = self.free
        if not free:
            return None
        Mf = [[self.M[i][j] for j in free] for i in free]
        Af = [[self.A[i][j] for j in free] for i in free]

        def above(lam):
            return band_cholesky([[lam * m - a for m, a in zip(rm, ra)] for rm, ra in zip(Mf, Af)], self.p) is not None
        lo, hi = 0.0, 1.0
        while not above(hi):
            lo, hi = hi, hi * 2
            if not math.isfinite(hi):
                raise UserError('The stability estimate failed.')
        while hi - lo > 1e-12 * hi:
            mid = (lo + hi) / 2
            if above(mid):
                hi = mid
            else:
                lo = mid
        return hi

    def value(self, T, xv):
        e = min(max(int(math.floor(xv / self.h)), 0), self.pb['n'] - 1)
        u = xv / self.h - e
        return sum(float(f(u)) * T[e * self.p + a] for a, f in enumerate(self.shapes))


# ---------- 4. ZAMAN VE DENGE ----------
def march(space, keep, observer=None):
    """θ-yöntemi; keep: saklanacak düzeyler. observer(k, T_eski, T_yeni, F_eski, F_yeni, t): her adımdan sonra çağrılır
    (doğrulama katmanı için; sayıları değiştirmez). Dönüş: düzeyler, seçili adımın sistemi, enerji ve denge toplamları."""
    pb = space.pb
    dt, theta, steps, chosen = float(pb['dt']), float(pb['theta']), pb['steps'], pb['step']
    M, A, band, free, fixed = space.M, space.A, space.p, space.free, space.fixed
    lhs = [[m + theta * dt * a for m, a in zip(rm, ra)] for rm, ra in zip(M, A)]
    rhs_matrix = [[m - (1 - theta) * dt * a for m, a in zip(rm, ra)] for rm, ra in zip(M, A)]
    factor = band_cholesky([[lhs[i][j] for j in free] for i in free], band) if free else None
    if free and factor is None:
        raise UserError('The time step matrix is numerically singular. Check the size of ρc_p, k, h and Δt.')
    initial = numeric(pb['T0'], 'The initial condition')
    T = [initial(xv, 0.0) for xv in space.nodes]
    weights = [sum(row) for row in M]
    energy = lambda v: sum(w * a for w, a in zip(weights, v))
    levels = {0: list(T)}
    previous = space.forces(0.0)
    start_energy = now_energy = energy(T)
    totals = {'source': 0.0, 'left': 0.0, 'right': 0.0, 'relative': 0.0}
    system, chosen_record = None, None
    dirichlet = [(space.ends[side]['node'], space.ends[side]['value']) for side in SIDES if space.ends[side]['type'] == 'dirichlet']
    t_end = float(pb['t_end'])
    for k in range(1, steps + 1):
        tv = t_end if k == steps else k * dt
        now = space.forces(tv)
        load = [dt * (theta * a + (1 - theta) * b) for a, b in zip(now['F'], previous['F'])]
        carried = band_matvec(rhs_matrix, T, band)
        full = [a + b for a, b in zip(carried, load)]
        values = [(node, f(0.0, tv)) for node, f in dirichlet]
        new = [0.0] * space.count
        for node, v in values:
            new[node] = v
        if free:
            reduced = [full[i] - sum(lhs[i][node] * v for node, v in values) for i in free]
            for i, v in zip(free, cholesky_solve(factor, band, reduced)):
                new[i] = v
        if not all(math.isfinite(v) for v in new):
            raise UserError(f'The solution is not finite at t = {tv:g}: the computation is unstable or overflows.')
        mixed = [theta * a + (1 - theta) * b for a, b in zip(new, T)]

        def node_equation(operator, i, node_load):
            # [M ΔT/Δt + operator·T_θ]_i − load ve toplanan terimlerin büyüklüğü (yuvarlama hatasının ölçeği)
            value, size = -node_load, abs(node_load)
            for j in range(max(0, i - band), min(space.count, i + band + 1)):
                transport = operator[i][j] * mixed[j]
                value += M[i][j] * (new[j] - T[j]) / dt + transport
                size += abs(M[i][j]) * (abs(new[j]) + abs(T[j])) / dt + abs(transport)
            return value, size
        record = {'source': theta * now['source'] + (1 - theta) * previous['source']}
        for side in SIDES:
            end = space.ends[side]
            i = end['node']
            given = theta * now['ends'][side] + (1 - theta) * previous['ends'][side]
            if end['type'] == 'dirichlet':
                record[side] = node_equation(A, i, theta * now['F'][i] + (1 - theta) * previous['F'][i])[0]
            elif end['type'] == 'convection':
                # h (T∞ − T_i) = [M ΔT/Δt + K T_θ]_i − F_kaynak,i (serbest düğümün denklemi): tam aritmetikte özdeş,
                # kayan noktada soldaki büyük h'de, sağdaki büyük k ya da M/Δt'de götürmeyle bozulur. Toplanan terimleri
                # küçük olan kullanılır (ayarlanacak eşik yok).
                hot = end['hbar'] * mixed[i]
                value, size = node_equation(space.K, i, theta * now['source_at'][i] + (1 - theta) * previous['source_at'][i])
                record[side] = given - hot if abs(given) + abs(hot) <= size else value
            else:
                record[side] = given
        new_energy = energy(new)
        residual = (new_energy - now_energy) - dt * (record['source'] + record['left'] + record['right'])
        size = sum(abs(w * v) for w, v in zip(weights, new)) + dt * sum(abs(record[key]) for key in ('source', 'left', 'right'))
        totals['relative'] = max(totals['relative'], abs(residual) / size if size else abs(residual))
        for key in ('source', 'left', 'right'):
            totals[key] += dt * record[key]
        if k - 1 == chosen:
            matrix = [list(row) for row in lhs]
            b = list(full)
            for node, v in values:
                matrix[node] = [1.0 if j == node else 0.0 for j in range(space.count)]
                b[node] = v
            gap = max(abs(sum(a * c for a, c in zip(row, new)) - bi) for row, bi in zip(matrix, b))
            magnitude = max(max(sum(abs(a * c) for a, c in zip(row, new)), abs(bi)) for row, bi in zip(matrix, b))
            system = {'t0': (k - 1) * dt, 't1': tv, 'A': matrix, 'b': b, 'F0': previous['F'], 'F1': now['F'], 'previous': list(T), 'next': list(new),
                      'free_rhs': [full[i] - sum(lhs[i][node] * v for node, v in values) for i in free],
                      'free_lhs': [[lhs[i][j] for j in free] for i in free], 'residual': gap / magnitude if magnitude else gap,
                      'lhs': [list(row) for row in lhs], 'carried': carried, 'load': load, 'full': full, 'values': values}
            chosen_record = dict(record, residual=residual, energy0=now_energy, energy1=new_energy)
            levels[k] = list(new)
        if observer:
            observer(k, T, new, previous['F'], now['F'], tv)
        T, previous, now_energy = new, now, new_energy
        if k in keep:
            levels[k] = list(new)
    totals['change'] = now_energy - start_energy
    totals['residual'] = totals['change'] - totals['source'] - totals['left'] - totals['right']
    return {'levels': levels, 'final': T, 'system': system, 'step_record': chosen_record, 'energy0': start_energy, 'energy_end': now_energy, 'totals': totals}


# ---------- 5. ANALİTİK ÇÖZÜM ----------
def verify_exact(pb, candidate):
    """Kullanıcının T(x,t) ifadesi: güçlü denklem, başlangıç ve iki sınır koşulu SymPy ile. Önce sembolik sadeleştirme;
    sadeleşmezse 30 basamakla örnek noktalarda değerlendirme (kanıt değildir ve öyle yazılır)."""
    if pb['model'] == 'material':
        if len(pb['layers']) > 1:
            return {'status': 'not_checked', 'reason': 'layered materials: one closed-form expression is not checked against interface conditions'}
        layer = pb['layers'][0]
        k, c = layer['k'], layer['rho'] * layer['cp']
    else:
        if len(set(pb['alphas'])) > 1:
            return {'status': 'not_checked', 'reason': 'piecewise α: not checked against interface conditions'}
        k, c = pb['alphas'][0], sp.Integer(1)
    scale = pb['scale']
    Q = pb['sources'][0] * scale if pb['sources'] else sp.Integer(0)
    u = candidate
    conditions = [('equation', c * sp.diff(u, t) - sp.diff(k * sp.diff(u, x), x) - Q, 'xt'), ('initial condition', u.subs(t, 0) - pb['T0'], 'x')]
    for side, xb, normal in (('left', sp.Integer(0), -1), ('right', pb['L'], 1)):
        bc = pb[side]
        flux = (k * sp.diff(u, x) * normal).subs(x, xb)
        if bc['type'] == 'dirichlet':
            residual = u.subs(x, xb) - bc['value']
        elif bc['type'] == 'flux':
            residual = flux - bc['value'] * scale
        elif bc['type'] == 'insulated':
            residual = flux
        else:
            residual = flux - bc['h'] * scale * (bc['value'] - u.subs(x, xb))
        conditions.append((f'{side} boundary condition', residual, 't'))
    all_symbolic = True
    xs = [pb['L'] * sp.Rational(v, 10000) for v in (713, 3317, 5893, 8461)]
    ts = [pb['t_end'] * sp.Rational(v, 1000) for v in (54, 463, 977)]
    for name, residual, variables in conditions:
        if sp.simplify(residual) == 0:
            continue
        all_symbolic = False
        points = [{x: a, t: b} for a in xs for b in ts] if variables == 'xt' else [{x: a} for a in xs] if variables == 'x' else [{t: b} for b in ts]
        for point in points:
            try:
                value = abs(complex(sp.N(residual.subs(point), 30)))
                size = max(1.0, abs(complex(sp.N(u.subs({x: point.get(x, 0), t: point.get(t, 0)}), 30))))
            except (TypeError, ValueError):
                return {'status': 'not_checked', 'reason': f'the {name} residual could not be evaluated'}
            if not value <= 1e-18 * size:
                return {'status': 'rejected', 'reason': f'it does not satisfy the {name}'}
    return {'status': 'verified_symbolic' if all_symbolic else 'verified_numeric', 'reason': ''}


def exact_errors(space, T, u, t_end):
    """Doğrulanmış analitik çözüme göre t = t_end hataları: düğüm, örneklenmiş en büyük (ALT tahmin), L², H¹ yarı normu;
    göreli değerler için tam çözümün aynı ölçüleri. Neden tarayıcıdan alınmaz: bu, kâğıdın kendi (Python) çözümünün
    hatasıdır; iki tarafın normları ayrıca karşılaştırılır (V11)."""
    f, df = numeric(u, 'The exact solution'), numeric(sp.diff(u, x), 'The x derivative of the exact solution')
    nodal = max(abs(v - f(xv, t_end)) for v, xv in zip(T, space.nodes))
    scale_nodal = max(abs(f(xv, t_end)) for xv in space.nodes)
    l2 = h1 = norm_l2 = norm_h1 = largest = scale_max = 0.0
    where = 0.0
    for e in range(space.pb['n']):
        local = [T[e * space.p + a] for a in range(space.p + 1)]
        for q, w, N, dN in space.rule:
            xv = (e + q) * space.h
            exact, slope = f(xv, t_end), df(xv, t_end)
            l2 += w * space.h * (sum(Na * v for Na, v in zip(N, local)) - exact) ** 2
            h1 += w * space.h * (sum(d * v for d, v in zip(dN, local)) / space.h - slope) ** 2
            norm_l2 += w * space.h * exact ** 2
            norm_h1 += w * space.h * slope ** 2
        for i in range(SAMPLES_PER_ELEMENT + 1):
            xv = space.length if (e == space.pb['n'] - 1 and i == SAMPLES_PER_ELEMENT) else (e + i / SAMPLES_PER_ELEMENT) * space.h
            exact = f(xv, t_end)
            gap = abs(space.value(T, xv) - exact)
            scale_max = max(scale_max, abs(exact))
            if gap > largest:
                largest, where = gap, xv
    points = [(xv, f(xv, t_end), space.value(T, xv)) for xv in (space.length * i / 4 for i in range(5))]
    return {'nodal': nodal, 'l2': math.sqrt(l2), 'h1': math.sqrt(h1), 'max': largest, 'max_at': where,
            'norms': {'nodal': scale_nodal, 'l2': math.sqrt(norm_l2), 'h1': math.sqrt(norm_h1), 'max': scale_max}, 'points': points}


# ---------- 6. KÂĞIT ----------
def num(v):
    return dec(v)


def sci(v):
    """Kalıntılar için: dec() 1e-14 altını '0' yazar; denge ve çözüm kalıntısının büyüklüğü görünür kalmalıdır."""
    if v == 0:
        return '0'
    mantissa, exponent = f'{v:.1e}'.split('e')
    return f'{mantissa}\\times 10^{{{int(exponent)}}}'


def mat(rows):
    return tex_matrix(rows, num)


def col(values):
    return tex_column(values, num)


def lx(value):
    return sp.latex(value)


def wrapped(text, width=92):
    """Cümleyi sözcük sınırından satırlara böler; metin kipinde (text komutu içinde) LaTeX hatası verecek karakterleri
    kaçırır. c_p alt simge karakteriyle yazılır."""
    lines = textwrap.wrap(text.replace('c_p', 'cₚ'), width, break_long_words=False, break_on_hyphens=False)
    # Metin kipinde LaTeX'e özel kalan karakterler kaçırılır: bir uyarı ya da ölçüt cümlesi .tex derlemesini bozamaz.
    return [''.join('\\' + ch if ch in '_%&#' else ch for ch in line) for line in lines]


def words(text, width=92):
    """Metin satırları. fem_sheet.text_block yalnız virgülden böler; uzun cümle .tex'te okunmayacak kadar küçülürdü,
    bu yüzden burada SÖZCÜK sınırından bölünür."""
    lines = wrapped(text, width)
    if len(lines) == 1:
        return f'\\text{{{lines[0]}}}'
    return '\\begin{aligned} ' + ' \\\\ '.join(f'&\\text{{{line}}}' for line in lines) + ' \\end{aligned}'


def record(title, fields):
    """Başlık ve girintili alanlar TEK sola dayalı blokta: bir denetimin ya da uyarının parçaları birbirinden kopmaz."""
    lines = [f'&\\text{{{line}}}' for line in wrapped(title)]
    for text in fields:
        lines += [f'&\\quad\\text{{{line}}}' for line in wrapped(text, 88)]
    return '\\begin{aligned} ' + ' \\\\ '.join(lines) + ' \\end{aligned}'


def data_tex(value):
    """Kullanıcının verdiği sayı: tam sayı ya da basit kesir olduğu gibi, ondalık girişler ondalık gösterilir."""
    value = sp.sympify(value)
    if value.is_Rational and not value.is_Integer and value.q > 1000:
        return dec(value)
    return lx(value)


def boundary_lines(pb, side):
    bc = pb[side]
    point = '0' if side == 'left' else data_tex(pb['L'])
    normal = '-\\partial T/\\partial x' if side == 'left' else '\\partial T/\\partial x'
    k = 'k' if pb['model'] == 'material' else '\\alpha'
    if bc['type'] == 'dirichlet':
        return (f'x = {point}:\\qquad T = {lx(bc["value"])}\\qquad \\text{{(prescribed temperature, Dirichlet; essential)}}')
    if bc['type'] == 'flux':
        return (f'x = {point}:\\qquad k\\,\\frac{{\\partial T}}{{\\partial n}} = q(t) = {lx(bc["value"])},\\quad \\frac{{\\partial}}{{\\partial n}} = {normal}'
                '\\qquad \\text{(prescribed heat flux into the rod, Neumann; natural)}')
    if bc['type'] == 'insulated':
        return f'x = {point}:\\qquad {k}\\,\\frac{{\\partial T}}{{\\partial n}} = 0\\qquad \\text{{(insulated; natural)}}'
    return (f'x = {point}:\\qquad -k\\,\\frac{{\\partial T}}{{\\partial n}} = h\\,\\big(T - T_\\infty\\big),\\quad h = {data_tex(bc["h"])},\\quad T_\\infty = {lx(bc["value"])}'
            '\\qquad \\text{(convection, Robin; natural)}')


def weak_boundary_term(pb, side):
    """Sınır teriminin o uçtaki koşuldan sonra aldığı biçim ve denklemdeki yeri."""
    bc = pb[side]
    over = '' if pb['model'] == 'material' else '/\\rho c_p'
    point = '0' if side == 'left' else 'L'
    name = f'x = {point}:\\qquad '
    if bc['type'] == 'dirichlet':
        return name + f'v({point}) = 0,\\ T({point}, t) = g(t)\\qquad \\text{{(the boundary term vanishes; the node equation is replaced by }} T_b = g\\text{{)}}'
    if bc['type'] == 'insulated':
        return name + f'v({point})\\,k\\,\\partial T/\\partial n = 0\\qquad \\text{{(no contribution)}}'
    if bc['type'] == 'flux':
        return name + f'v({point})\\,k\\,\\partial T/\\partial n = v({point})\\,q(t)\\quad\\Rightarrow\\quad F_b \\mathrel{{+}}= q(t){over}\\qquad \\text{{(right-hand side only)}}'
    return (name + f'v({point})\\,k\\,\\partial T/\\partial n = v({point})\\,h\\,(T_\\infty - T)\\quad\\Rightarrow\\quad H_{{bb}} \\mathrel{{+}}= h{over},\\quad F_b \\mathrel{{+}}= h\\,T_\\infty{over}'
            '\\qquad \\text{(system matrix and right-hand side)}')


def rows_of(space, e):
    return [e * space.p + a for a in range(space.p + 1)]


# ---------- 6a. KÂĞIT: ELEMAN, YÜK, MONTAJ, ZAMAN BÖLÜMLERİ ----------
def element_groups(space):
    """Aynı (k, ρc_p) ifadesine sahip sabit katsayılı elemanlar özdeş matris verir (eşit h); değişken katsayılı her
    eleman ayrı gruptur. Gruplama ölçütü kâğıda yazılır."""
    groups = []
    for item in space.elements:
        key = (item['k'], item['c']) if item['constant'] else ('variable', item['e'])
        found = next((g for g in groups if g['key'] == key), None)
        if found:
            found['members'].append(item['e'] + 1)
        else:
            groups.append({'key': key, 'item': item, 'members': [item['e'] + 1]})
    return groups


def member_label(members):
    return ', '.join(map(str, members)) if len(members) <= 8 else f'{members[0]}, {members[1]}, …, {members[-1]} ({len(members)} elements)'


def element_section(D, pb, space, symbolic):
    material, p = pb['model'] == 'material', pb['p']
    k_name, c_name = ('k' if material else '\\alpha'), ('\\rho c_p\\,' if material else '')
    h = pb['h']
    D(f'M^{{(e)}}_{{ij}} = \\int_0^{{h}} {c_name}N_i(s)\\,N_j(s)\\,ds,\\qquad K^{{(e)}}_{{ij}} = \\int_0^{{h}} {k_name}\\,N_i\'(s)\\,N_j\'(s)\\,ds,\\qquad x = x_e + s,\\quad x_e = (e-1)h,\\quad h = {data_tex(h)}')
    local = [sp.expand(N.subs(s, s / h)) for N in space.ref_basis]
    slopes = [sp.diff(N, s) for N in local]
    D('\\begin{aligned} ' + ' \\\\ '.join(f"N_{{{i + 1}}}(s) &= {sp.latex(N)}, &\\quad N_{{{i + 1}}}'(s) &= {sp.latex(dN)}" for i, (N, dN) in enumerate(zip(local, slopes)))
      + ' \\end{aligned}\\qquad \\text{(shape functions on the element, h inserted)}')
    D(words('M and K are symmetric: only the entries with i ≤ j are integrated, the others follow from M_ij = M_ji.'.replace('M_ij = M_ji', 'Mij = Mji')))
    groups = element_groups(space)
    constant = [g for g in groups if g['item']['constant']]
    variable = [g for g in groups if not g['item']['constant']]
    D(words(f'Grouping rule: elements with identical k and ρc_p expressions of a constant value have identical matrices, because all elements have the same length. '
            f'Every element with a coefficient that depends on x is treated separately. Here: {len(constant)} constant group(s), {len(variable)} variable element(s).'))
    if constant:
        first = constant[0]['item']
        e = first['e'] + 1
        D(words(f'Element(s) {member_label(constant[0]["members"])}: constant coefficients, exact integrals.'))
        D((f'\\rho c_p = {data_tex(first["c"])},\\qquad k = {data_tex(first["k"])}' if material else f'\\alpha = {data_tex(first["k"])}'))
        if symbolic:
            D(words(f'Element {e}, every integral: substituted product, expanded integrand, antiderivative, value (exact rational arithmetic).'))
            for name, factor, basis in (('M', first['c'], local), ('K', first['k'], slopes)):
                for i in range(p + 1):
                    for j in range(i, p + 1):
                        step = base.integral(f'{name}^{{({e})}}_{{{i + 1}{j + 1}}}', [(1, [basis[i], factor, basis[j]])], h, True)
                        D(base.format_integral(step))
        else:
            D(words('The symbolic time limit was exceeded: the integral steps are not written. The matrices below use the exact reference integrals.'))
        listed = constant if len(constant) <= GROUP_LIMIT else constant[:3] + [constant[-1]]
        if len(constant) > 1:
            rows = ' \\\\ '.join(f'\\text{{{member_label(g["members"])}}} & {data_tex(g["item"]["c"])} & {data_tex(g["item"]["k"])} & {data_tex(g["item"]["c"] * h)} & {data_tex(g["item"]["k"] / h)}' for g in constant)
            D(words('All constant groups. The integrands of every group are those written above with its own constant coefficient, so each matrix is a factor times a reference matrix:'))
            head = 'c = \\rho c_p & k & c\\,h & k/h' if material else 'c & \\alpha & c\\,h & \\alpha/h'
            D(f'\\begin{{array}}{{l|c|c|c|c}} \\text{{elements}} & {head} \\\\ \\hline {rows} \\end{{array}}')
        D(f'\\hat M_{{ij}} = \\int_0^1 \\hat N_i\\hat N_j\\,d\\xi:\\ \\hat M = {tex_matrix(space.ref_M.tolist(), lx)},\\qquad \\hat K_{{ij}} = \\int_0^1 \\hat N_i\'\\hat N_j\'\\,d\\xi:\\ \\hat K = {tex_matrix(space.ref_K.tolist(), lx)}\\qquad (\\xi = s/h)')
        for g in listed:
            item = g['item']
            number = item['e'] + 1
            D(f'M^{{({number})}} = {data_tex(item["c"] * h)}\\,\\hat M = {mat(item["M"])}\\qquad \\text{{(elements {member_label(g["members"])})}}')
            D(f'K^{{({number})}} = {data_tex(item["k"] / h)}\\,\\hat K = {mat(item["K"])}')
        if len(constant) > len(listed):
            D(words(f'Abbreviation: the matrices of {len(constant) - len(listed)} further constant groups are not printed; each is the factor in the table above times the same reference matrix.'))
    if variable:
        points = space.rule
        D(words(f'Variable coefficients, {GAUSS_POINTS}-point Gauss quadrature (approximate values): these integrals are NOT evaluated symbolically. '
                'On the reference element the rule is exact for polynomial integrands up to degree 31:'))
        D(f'\\int_0^h f(x_e + s)\\,ds \\approx h \\sum_{{q=1}}^{{{GAUSS_POINTS}}} w_q\\,f(x_e + h\\,\\xi_q),\\qquad \\xi = s/h')
        rows = ' \\\\ '.join(f'{q + 1} & {num(u)} & {num(w)}' for q, (u, w, _, _) in enumerate(points))
        D(f'\\begin{{array}}{{c|c|c}} q & \\xi_q & w_q \\\\ \\hline {rows} \\end{{array}}\\qquad \\Big(\\sum_q w_q = 1\\Big)')
        item = variable[0]['item']
        e = item['e']
        D(f'\\text{{element }} {e + 1}:\\qquad ' + (f'\\rho c_p(x) = {lx(item["c"])},\\qquad k(x) = {lx(item["k"])}' if material else f'\\alpha = {lx(item["k"])}'))
        kf, cf = numeric(item['k'], 'k'), numeric(item['c'], 'ρc_p')
        table, sum_m, sum_k = [], 0.0, 0.0
        for q, (u, w, N, dN) in enumerate(points):
            xv = (e + u) * space.h
            term_m, term_k = space.h * w * cf(xv, 0.0) * N[0] * N[0], w * kf(xv, 0.0) * dN[0] * dN[0] / space.h
            sum_m, sum_k = sum_m + term_m, sum_k + term_k
            table.append(f'{q + 1} & {num(xv)} & {num(cf(xv, 0.0))} & {num(kf(xv, 0.0))} & {num(N[0])} & {num(dN[0] / space.h)} & {num(term_m)} & {num(term_k)}')
        D(words('Worked entry (1,1): the other entries use the same points with their own shape function values.'))
        D('\\begin{array}{c|c|c|c|c|c|c|c} q & x_q & \\rho c_p(x_q) & k(x_q) & N_1 & N_1\' & h\\,w_q\\,\\rho c_p N_1^2 & h\\,w_q\\,k\\,(N_1\')^2 \\\\ \\hline ' + ' \\\\ '.join(table) + ' \\end{array}')
        D(f'M^{{({e + 1})}}_{{11}} \\approx \\sum_q = {num(sum_m)},\\qquad K^{{({e + 1})}}_{{11}} \\approx \\sum_q = {num(sum_k)}')
        listed = variable if len(variable) <= VARIABLE_LIMIT else variable[:4] + [variable[-1]]
        for g in listed:
            item = g['item']
            number = item['e'] + 1
            D((f'\\rho c_p(x) = {lx(item["c"])},\\ k(x) = {lx(item["k"])}:' if material else f'\\alpha = {lx(item["k"])}:') + f'\\qquad M^{{({number})}} \\approx {mat(item["M"])}')
            D(f'K^{{({number})}} \\approx {mat(item["K"])}')
        if len(variable) > len(listed):
            D(words(f'Abbreviation: the matrices of {len(variable) - len(listed)} further variable elements are not printed. They are computed with the same rule and enter the assembly below; the assembly checks in the Verification section cover them.'))


def load_section(D, pb, space, run):
    p, n = pb['p'], pb['n']
    over = '' if pb['model'] == 'material' else '/(\\rho c_p)'
    t0, t1 = run['system']['t0'], run['system']['t1']
    D(words('The load vector has an element part from the source and end parts from the boundary data. It is evaluated at both time levels of a step, because the theta method uses both.'))
    if not pb['sources']:
        D(words('There is no heat source: every element source vector is zero.'))
    else:
        D(f'F^{{(e)}}_{{Q,i}}(t) = \\int_0^h N_i(s)\\,Q(x_e + s,\\,t){over}\\,ds \\approx h \\sum_{{q=1}}^{{{GAUSS_POINTS}}} w_q\\,N_i(\\xi_q)\\,Q(x_e + h\\xi_q,\\,t){over}')
        if space.source_general:
            D(words(f'Implementation: Q cannot be split into factors of x and t, so this {GAUSS_POINTS}-point quadrature is repeated at every time level.'))
        else:
            D(words(f'Implementation: Q is a sum of terms am(t) Sm(x). The {GAUSS_POINTS}-point quadrature of each Sm is done once and the vectors are multiplied by am(t) at every time level. These are quadrature values, not symbolic integrals.'))
        e = 0
        f = numeric(space.element_source[e], 'The heat source Q')
        table, total = [], 0.0
        for q, (u, w, N, _) in enumerate(space.rule):
            xv = (e + u) * space.h
            term = space.h * w * N[0] * f(xv, t1) * space.scale
            total += term
            table.append(f'{q + 1} & {num(xv)} & {num(w)} & {num(N[0])} & {num(f(xv, t1))} & {num(term)}')
        D(f'\\text{{element 1:}}\\quad Q(x, t) = {lx(space.element_source[0])}')
        D(words(f'Worked entry i = 1 at t = {t1:g}:'))
        D(f'\\begin{{array}}{{c|c|c|c|c|c}} q & x_q & w_q & N_1(\\xi_q) & Q(x_q, t) & h\\,w_q\\,N_1 Q{over} \\\\ \\hline ' + ' \\\\ '.join(table) + ' \\end{array}')
        D(f'F^{{(1)}}_{{Q,1}}(t = {num(t1)}) \\approx \\sum_q = {num(total)}')
        groups = []
        for e in range(n):
            pair = (space.element_load(e, t0), space.element_load(e, t1))
            key = tuple(float(f'{v:.12g}') for vector in pair for v in vector)
            found = next((g for g in groups if g['key'] == key), None)
            if found:
                found['members'].append(e + 1)
            else:
                groups.append({'key': key, 'members': [e + 1], 'pair': pair})
        listed = groups if len(groups) <= LOAD_ROWS else groups[:LOAD_ROWS - 3] + groups[-3:]
        D(words(f'Element source vectors for all {n} element(s); elements whose two vectors agree to 12 digits share a row. Entries are listed as (F1, ..., F{p + 1}).'))
        row = lambda v: '(' + ',\\ '.join(num(a) for a in v) + ')'
        D(f'\\begin{{array}}{{l|l|l}} \\text{{elements}} & F^{{(e)}}_Q(t_n = {num(t0)}) & F^{{(e)}}_Q(t_{{n+1}} = {num(t1)}) \\\\ \\hline '
          + ' \\\\ '.join(f'\\text{{{member_label(g["members"])}}} & {row(g["pair"][0])} & {row(g["pair"][1])}' for g in listed) + ' \\end{array}')
        if len(groups) > len(listed):
            D(words(f'Abbreviation: {len(groups) - len(listed)} further rows are not printed; those vectors are included in the global vector below.'))
    D(words('Boundary contributions to the load vector (they act on one end node each):'))
    for side in SIDES:
        end = space.ends[side]
        node = end['node'] + 1
        if end['type'] == 'convection':
            D(f'F_{{{node}}} \\mathrel{{+}}= h\\,T_\\infty(t){over}:\\qquad {num(space.boundary_load(side, t0))}\\ (t_n),\\quad {num(space.boundary_load(side, t1))}\\ (t_{{n+1}}),\\qquad H_{{{node}{node}}} = {num(space.H[end["node"]][end["node"]])}')
        elif end['type'] == 'flux':
            D(f'F_{{{node}}} \\mathrel{{+}}= q(t){over}:\\qquad {num(space.boundary_load(side, t0))}\\ (t_n),\\quad {num(space.boundary_load(side, t1))}\\ (t_{{n+1}})')
        elif end['type'] == 'insulated':
            D(f'\\text{{node }} {node}:\\ \\text{{insulated end, no boundary load}}')
        else:
            D(f'\\text{{node }} {node}:\\ \\text{{prescribed temperature: no boundary load; the node equation is replaced (see the boundary condition treatment)}}')


def assembly_section(D, pb, space, run):
    p, n, count = pb['p'], pb['n'], space.count
    t0, t1 = run['system']['t0'], run['system']['t1']
    D('\\mathbf{M} = \\mathsf{A}_{e}\\,M^{(e)},\\quad \\mathbf{K} = \\mathsf{A}_{e}\\,K^{(e)},\\quad \\mathbf{F}_Q = \\mathsf{A}_{e}\\,F_Q^{(e)}\\qquad \\text{(entries of shared nodes are added)}')
    D(f'\\text{{local node }} a = 1..{p + 1} \\text{{ of element }} e \\to \\text{{global node }} (e-1)\\,{p} + a,\\qquad \\mathbf{{M}}, \\mathbf{{K}}, \\mathbf{{H}} \\in \\mathbb{{R}}^{{{count}\\times{count}}},\\quad \\mathbf{{F}} \\in \\mathbb{{R}}^{{{count}}}')
    shown = list(range(n)) if n <= 12 else [0, 1, 2, None, n - 1]
    comma = ',\\ '
    rows = ' \\\\ '.join('\\dots & \\dots' if e is None else f'{e + 1} & ({comma.join(str(e * p + a + 1) for a in range(p + 1))})' for e in shown)
    D(f'\\begin{{array}}{{c|c}} e & \\text{{global nodes of local nodes }} 1..{p + 1} \\\\ \\hline {rows} \\end{{array}}')
    if n > 1:
        shared, first, second = p + 1, space.elements[0], space.elements[1]
        for key, label in (('M', 'M'), ('K', 'K')):
            D(f'{label}_{{{shared},{shared}}} = {label}^{{(1)}}_{{{p + 1}{p + 1}}} + {label}^{{(2)}}_{{11}} = {num(first[key][p][p])} + {num(second[key][0][0])} = {num(first[key][p][p] + second[key][0][0])}\\qquad \\text{{(node shared by elements 1 and 2)}}')
        if pb['sources']:
            a, b = space.element_load(0, t1)[p], space.element_load(1, t1)[0]
            D(f'F_{{Q,{shared}}}(t_{{n+1}}) = F^{{(1)}}_{{Q,{p + 1}}} + F^{{(2)}}_{{Q,1}} = {num(a)} + {num(b)} = {num(a + b)}')
    D(f'\\mathbf{{M}} = {mat(space.M)}')
    D(f'\\mathbf{{K}} = {mat(space.K)}')
    if any(any(row) for row in space.H):
        D(f'\\mathbf{{H}} = {mat(space.H)}\\qquad \\text{{(non-zero only at convective end nodes)}}')
    D(f'\\mathbf{{F}}(t_n = {num(t0)}) = {col(run["system"]["F0"])},\\qquad \\mathbf{{F}}(t_{{n+1}} = {num(t1)}) = {col(run["system"]["F1"])}\\qquad (\\mathbf{{F}} = \\mathbf{{F}}_Q + \\text{{boundary loads}})')
    if count > base.MATRIX_CAP:
        D(words(f'Large matrices ({count} × {count}) are abbreviated: first four and last two rows and columns. They are banded (an entry is zero when the two node numbers differ by more than {p}).'))
    if space.fixed:
        free = f'{space.free[0] + 1}, \\dots, {space.free[-1] + 1}' if len(space.free) > 8 else ', '.join(str(i + 1) for i in space.free)
        blank = '\\ '
        D(f'\\text{{prescribed nodes }} d = \\{{{", ".join(str(i + 1) for i in space.fixed)}\\}},\\qquad \\text{{free nodes }} f = \\{{{free if space.free else blank}\\}}')
        D(words('Prescribed temperatures are eliminated: their node equations are removed and their known values are moved to the right-hand side (shown for the selected step below).'))
    else:
        D(words('No temperature is prescribed: all node equations are solved.'))


def time_section(D, pb):
    D('\\mathbf{M}\\,\\dot{\\mathbf{T}} + \\mathbf{G}\\,\\mathbf{T} = \\mathbf{F}(t),\\qquad \\mathbf{G} = \\mathbf{K} + \\mathbf{H}')
    D('\\dot{\\mathbf{T}} \\approx \\frac{\\mathbf{T}^{n+1} - \\mathbf{T}^{n}}{\\Delta t},\\qquad (\\cdot)_\\theta = \\theta\\,(\\cdot)^{n+1} + (1-\\theta)\\,(\\cdot)^{n}')
    D('\\mathbf{M}\\,\\frac{\\mathbf{T}^{n+1} - \\mathbf{T}^{n}}{\\Delta t} + \\mathbf{G}\\,\\big(\\theta\\,\\mathbf{T}^{n+1} + (1-\\theta)\\,\\mathbf{T}^{n}\\big) = \\theta\\,\\mathbf{F}^{n+1} + (1-\\theta)\\,\\mathbf{F}^{n}')
    D('\\text{multiply by } \\Delta t \\text{ and move the known level to the right:}')
    D(f't_n = n\\,\\Delta t,\\qquad \\Delta t = {data_tex(pb["dt"])},\\qquad {pb["steps"]}\\ \\text{{steps}}')


def step_section(D, pb, space, run):
    chosen, steps = pb['step'], pb['steps']
    system = run['system']
    which = 'the first step' if chosen == 0 else ('the last step' if chosen == steps - 1 else 'an intermediate step')
    if steps == 1:
        which = 'the only step of the run'
    D(words(f'Shown: step n = {chosen} of n = 0, ..., {steps - 1}, which is {which}. The step is selected on the page. With a constant time step and time-independent coefficients the left-hand matrix is the same in every step; the right-hand side changes with Tⁿ and the data, so the numbers below belong to this step only.'.replace('Tⁿ', 'the old temperatures')))
    D(f't_n = {num(system["t0"])} \;\\to\; t_{{n+1}} = {num(system["t1"])},\\qquad \\mathbf{{T}}^{{n}} = {col(system["previous"])}')
    D(f'\\mathbf{{M}} + \\theta\\Delta t\\,\\mathbf{{G}} = {mat(system["lhs"])}')
    D(f'\\big[\\mathbf{{M}} - (1-\\theta)\\Delta t\\,\\mathbf{{G}}\\big]\\mathbf{{T}}^{{n}} = {col(system["carried"])},\\qquad \\Delta t\\,\\mathbf{{F}}_\\theta = {col(system["load"])}')
    D(f'\\mathbf{{r}} = \\big[\\mathbf{{M}} - (1-\\theta)\\Delta t\\,\\mathbf{{G}}\\big]\\mathbf{{T}}^{{n}} + \\Delta t\\,\\mathbf{{F}}_\\theta = {col(system["full"])}')
    if space.fixed:
        D(',\\qquad '.join(f'T_{{{node + 1}}}^{{n+1}} = g(t_{{n+1}}) = {num(value)}' for node, value in system['values']))
        D(words('The solved system is written as A T = b: A is the left-hand matrix above with the prescribed rows replaced.'))
        D(f'\\text{{system with the prescribed rows replaced:}}\\quad \\mathbf{{A}} = {mat(system["A"])},\\qquad \\mathbf{{b}} = {col(system["b"])}')
        if space.free:
            D('\\big(\\mathbf{M} + \\theta\\Delta t\\,\\mathbf{G}\\big)_{ff}\\,\\mathbf{T}_f^{n+1} = \\mathbf{r}_f - \\big(\\mathbf{M} + \\theta\\Delta t\\,\\mathbf{G}\\big)_{fd}\\,\\mathbf{g}^{n+1}')
            D(f'\\text{{reduced system (unknown nodes):}}\\quad {mat(system["free_lhs"])}\\,\\mathbf{{T}}_f^{{n+1}} = {col(system["free_rhs"])}')
    else:
        D(words('No row is replaced: the solved system A T = b has the left-hand matrix above and b = r.'))
        D(f'\\mathbf{{A}} = {mat(system["A"])},\\qquad \\mathbf{{b}} = {col(system["b"])}\\qquad \\text{{(no prescribed rows)}}')
    D(words('Solution: banded Cholesky factorization of the symmetric positive definite matrix of the unknown nodes (computed once), then one forward and one back substitution per step.'))
    D(f'\\mathbf{{T}}^{{n+1}} = {col(system["next"])},\\qquad \\frac{{\\max|\\mathbf{{A}}\\mathbf{{T}}^{{n+1}} - \\mathbf{{b}}|}}{{\\text{{scale}}}} = {sci(system["residual"])}')


def element_polynomials(D, pb, space, run):
    """Parça parça yaklaşık çözüm: her elemanda T_h(x_e + s) = Σ N_a T_a, ξ = s/h cinsinden katsayılarla."""
    p, n = pb['p'], pb['n']
    shown = list(range(n)) if n <= 8 else [0, 1, None, n - 1]
    lines = []
    for e in shown:
        if e is None:
            lines.append('\\dots')
            continue
        local = [run['final'][e * p + a] for a in range(p + 1)]
        coefficients = [sum(float(sp.Poly(space.ref_basis[a], s).coeff_monomial(s ** m)) * local[a] for a in range(p + 1)) for m in range(p + 1)]
        text = num(coefficients[0])
        for m in range(1, p + 1):
            value = coefficients[m]
            if abs(value) < 1e-12 * max(1.0, max(abs(v) for v in local)):
                continue
            text += (' - ' if value < 0 else ' + ') + num(abs(value)) + '\\,\\xi' + (f'^{{{m}}}' if m > 1 else '')
        lines.append(f'T_h^{{({e + 1})}} &\\approx {text}')
    D('x = x_e + h\\,\\xi,\\quad 0 \\le \\xi \\le 1\\qquad \\text{(finite element solution at } t_{end} \\text{, element by element; coefficients rounded)}')
    D('\\begin{aligned} ' + ' \\\\ '.join(line if '&' in line else f'&{line}' for line in lines) + ' \\end{aligned}')


# ---------- 6b. KÂĞIT: HATA, YAKINSAMA, DOĞRULAMA, UYARILAR ----------
def error_section(D, pb, space, run, exact):
    if exact is None:
        D(words('No exact solution was given. The accuracy of the numbers above is NOT assessed in this sheet. The Error stage of the page estimates the error against refined numerical references (estimates, not bounds).'))
        return
    if exact['status'] not in ('verified_symbolic', 'verified_numeric'):
        D(f'\\text{{candidate }} {lx(exact["u"])}')
        D(words(f'The given expression is not used: {exact["reason"]}. No error is computed from it.'))
        return
    level = 'verified symbolically' if exact['status'] == 'verified_symbolic' else 'verified numerically at sample points with 30 digits (not a proof)'
    D(f'T(x, t) = {lx(exact["u"])}')
    D(words(f'Given exact solution: equation, initial and both boundary conditions {level}. The errors below are errors of this one computation (space and time together) against that expression.'))
    D('e = T_h - T:\\qquad \\max_j |T_j - T(x_j)|\\ \\text{(nodes only)},\\quad \\max_x |e|\\ \\text{(sampled)},\\quad \\|e\\|_{L^2} = \\Big(\\int_0^L e^2 dx\\Big)^{1/2},\\quad |e|_{H^1} = \\Big(\\int_0^L (\\partial_x e)^2 dx\\Big)^{1/2}')
    final, chosen = exact['errors'], exact['errors_step']

    def relative(key):
        size = final['norms'][key]
        return num(final[key] / size) if size > 1e-12 else '\\text{undefined}'
    names = (('nodal', '\\max_j |T_j - T(x_j)|'), ('max', '\\max_x |e|'), ('l2', '\\|e\\|_{L^2}'), ('h1', '|e|_{H^1}'))
    rows = ' \\\\ '.join(f'{label} & {sci(chosen[key])} & {sci(final[key])} & {relative(key)}' for key, label in names)
    D(f'\\begin{{array}}{{l|c|c|c}} \\text{{measure}} & t_{{n+1}} = {num(run["system"]["t1"])} & t_{{end}} = {data_tex(pb["t_end"])} & \\text{{relative at }} t_{{end}} \\\\ \\hline {rows} \\end{{array}}')
    D(f'\\max_j |T_j - T(x_j, t_{{end}})| = {num(final["nodal"])},\\qquad \\|T_h - T\\|_{{L^2}}(t_{{end}}) = {num(final["l2"])},\\qquad |T_h - T|_{{H^1}}(t_{{end}}) = {num(final["h1"])},\\qquad \\max_x |T_h - T| \\approx {num(final["max"])}')
    D(words(f'Relative values are divided by the same measure of the exact solution at the final time. The maximum is taken over {SAMPLES_PER_ELEMENT + 1} points per element (largest at x = {final["max_at"]:.6g}): it is a LOWER estimate of the true maximum. L2 and H1 use {GAUSS_POINTS}-point Gauss quadrature per element; H1 is the seminorm, not the full norm. A small nodal error does not describe the error between nodes.'))
    rows = ' \\\\ '.join(f'{num(xv)} & {num(value)} & {num(mine)} & {sci(mine - value)}' for xv, value, mine in final['points'])
    D(f'\\begin{{array}}{{c|c|c|c}} x & T(x, t_{{end}}) & T_h(x, t_{{end}}) & T_h - T \\\\ \\hline {rows} \\end{{array}}\\qquad \\text{{(pointwise)}}')


FLAGS = {'ok': '', 'reference': '^{*}', 'rounding': '^{r}'}
NORM_LABEL = {'l2': 'L^2', 'h1': 'H^1', 'max': '\\max'}


def flagged(errors, status, key):
    # Üs iki kez yazılamaz (10^{-6}^{*}): değer gruplanır, işaret grubun üssü olur.
    return '{' + sci(errors[key]) + '}' + (FLAGS[status[key]] if status else '')


def convergence_section(D, pb, analysis, note):
    if analysis is None:
        D(words(f'Not included: {note}. The sheet does not run convergence studies itself.'))
        return
    D(words('Source of these numbers: the error analysis of the page for this same run, passed to the sheet. They are computed by the BROWSER solver and are NOT recomputed by this Python sheet.'))
    if analysis['kind'] == 'exact':
        D(words('Reference: the exact solution entered on the page, accepted by the page checks.'))
    else:
        reference = analysis['reference']
        D(words('Reference: refined numerical solutions of the same solver. All values are ESTIMATES, not true errors; a mistake shared by the solver and its reference cannot be seen.'
                + (f' Spatial reference: n = {reference["n"]}, P{reference["p"]}, {reference["steps"]} Crank-Nicolson steps.' if reference else '')))
    D('^{*}\\ \\text{estimated reference uncertainty above 2 per cent of the value};\\quad ^{r}\\ \\text{rounding level};\\quad \\text{--- not available (a rate needs two accepted values)}')
    run = analysis['run']
    rows = []
    for key in NORMS_ORDER:
        cells = []
        for part in ('total', 'time', 'space'):
            block = run[part]
            cells.append('\\text{---}' if block is None else flagged(block['errors'], block['status'], key))
        rows.append(f'{NORM_LABEL[key]} & ' + ' & '.join(cells))
    D('\\begin{array}{c|c|c|c} \\text{this run, } t_{end} & \\text{total} & \\text{time part} & \\text{space part} \\\\ \\hline ' + ' \\\\ '.join(rows) + ' \\end{array}')
    D(words('Time part: difference from the same mesh advanced with a much finer Crank-Nicolson time step, so the spatial error cancels. Space part: what remains with that fine time stepping. The norms of the parts do not add up to the total.'))

    def rate(value):
        return '\\text{---}' if value is None else f'{value:.2f}'
    for name, title, symbol in (('space', 'Spatial convergence (h refinement): time is advanced with a fine Crank-Nicolson step on every mesh, so the values measure the SPATIAL error.', 'n'),
                                ('time', 'Temporal convergence (time step refinement): same mesh, difference from a much finer Crank-Nicolson run on that mesh, so the values measure the TIME error only.', '\\Delta t')):
        study = analysis[name]
        if study is None:
            D(words(('Spatial' if name == 'space' else 'Temporal') + ' study: not available for this problem (the page states why).'))
            continue
        D(words(title))
        if name == 'space':
            D(words(f'Time steps used on every mesh: {study["reference_steps"]}. The remaining time error is estimated on the finest mesh only.'))
        else:
            D(words(f'Reference: {study["reference_steps"]} Crank-Nicolson steps on the same mesh.'))
        rows = []
        for index, point in enumerate(study['points']):
            first = str(point['count']) if name == 'space' else num(point['size'])
            second = num(point['size']) if name == 'space' else str(point['count'])
            if point['unstable']:
                rows.append(f'{first} & {second} & \\text{{unstable}} & & & & & ')
                continue
            cells = []
            for key in NORMS_ORDER:
                cells.append(flagged(point['errors'], point['status'], key))
                cells.append('' if index == 0 else rate(study['rates'][key][index - 1] if index - 1 < len(study['rates'][key]) else None))
            rows.append(f'{first} & {second} & ' + ' & '.join(cells))
        heads = ('n & h' if name == 'space' else '\\Delta t & \\text{steps}')
        D(f'\\begin{{array}}{{c|c|c|c|c|c|c|c}} {heads} & \\|e\\|_{{L^2}} & r & |e|_{{H^1}} & r & \\max |e| & r \\\\ \\hline ' + ' \\\\ '.join(rows) + ' \\end{array}\\qquad r = \\frac{\\log(e_1/e_2)}{\\log(s_1/s_2)}')
        if study['applicable']:
            D(f'\\text{{theoretical order (smooth solution): }} L^2\\ {study["theory"]["l2"]:g},\\quad H^1\\ {study["theory"]["h1"]:g},\\quad \\max\\ {study["theory"]["max"]:g}')
            D(words('The theory assumes a smooth solution up to t = 0; only the agreement of initial and boundary data at the ends is checked. Compare the observed rates with it; they are measurements, not a guarantee.'))
        else:
            D(words('No theoretical order is claimed: the initial and boundary data disagree.'))
        if name == 'time' and analysis['kind'] == 'exact' and any(point['total'] for point in study['points']):
            rows = ' \\\\ '.join(f'{num(point["size"])} & {sci(point["total"]["l2"])} & {sci(point["total"]["h1"])} & {sci(point["total"]["max"])}' for point in study['points'] if point['total'])
            D(words('Total error against the exact solution for the same time steps: it approaches the spatial error of this mesh and then stops decreasing. Do not read an order from it.'))
            D(f'\\begin{{array}}{{c|c|c|c}} \\Delta t & \\|e\\|_{{L^2}} & |e|_{{H^1}} & \\max |e| \\\\ \\hline {rows} \\end{{array}}')


NORMS_ORDER = ('l2', 'h1', 'max')


def verification_section(D, items):
    D(words('Each check states what it compares, its criterion, the result, and what it does and does not show. The class says how independent it is of the computation: "independent evaluation" compares with continuous integrals of the entered data (same weak form); "continuous reference" uses a conservation law or a verified exact solution; "solver consistency" and "algebraic identity" reuse the assembled matrices; "cross-check" is a second implementation of the same formulas. There is no overall score. Thresholds are acceptance criteria, not error bounds.'))
    rows = ' \\\\ '.join(f'\\text{{{item["id"]}}} & {words(item["name"], 60)} & \\text{{{item["status"]}}}' for item in items)
    D(f'\\begin{{array}}{{l|l|l}} \\text{{check}} & \\text{{what}} & \\text{{status}} \\\\ \\hline {rows} \\end{{array}}')
    for item in items:
        title = f'{item["id"]} [{item["status"]}] {item["name"]} (class: {item["class"]})'
        if item['status'] == 'NOT APPLICABLE':
            D(record(title, [f'Not applicable: {item["result"]}.']))
        else:
            D(record(title, [f'Criterion: {item["criterion"]}.', f'Result: {item["result"]}.', f'Shows: {item["shows"]}.', f'Does not show: {item["not_shows"]}.']))


def warning_section(D, warnings):
    if not warnings:
        D(words('None of the conditions checked by this sheet occurred. This is not a statement that the result is correct or accurate.'))
        return
    for index, item in enumerate(warnings, 1):
        D(record(f'{index}. {item["severity"]}: {item["condition"]}',
                 [f'Meaning: {item["meaning"]}', f'Possible impact: {item["impact"]}', f'Limitation: {item["limitation"]}']))


def trace_section(D, rows, pb):
    D(words('Every input used by this sheet: the text received from the page, the internal value, its meaning and unit. The program performs NO unit conversion and NO unit check: units are listed for the SI system and any consistent system may be used.'))
    shown, long = [], []
    for field, raw, value, meaning, unit, how in rows:
        mark = {'number': '\\text{same number}', 'two parsers': '\\text{two parsers agree}', 'not compared': '\\text{not compared}', False: '\\text{DISAGREE}'}[how]
        internal = data_tex(value) if how == 'number' else lx(value)
        name = f'\\text{{{field.replace("c_p", "cₚ")}}}'
        if len(raw) > TRACE_RAW or len(internal) > TRACE_TEX:
            shown.append(f'{name} & \\text{{see below}} & \\text{{see below}} & {mark}')
            long.append((name, raw, internal))
        else:
            shown.append(f'{name} & {base.raw_tex(raw)} & {internal} & {mark}')
    D('\\begin{array}{l|l|l|l} \\text{field} & \\text{received text} & \\text{internal value} & \\text{equivalence} \\\\ \\hline ' + ' \\\\ '.join(shown) + ' \\end{array}')
    # Uzun ifadeler tabloyu okunmayacak kadar küçültürdü: karakteri değiştirilmeden satırlara bölünüp ayrı yazılır.
    for name, raw, internal in long:
        pieces = [raw[i:i + 70] for i in range(0, len(raw), 70)]
        D('\\begin{aligned} &' + name + '\\text{, received text:} \\\\ ' + ' \\\\ '.join(f'&\\quad {base.raw_tex(piece)}' for piece in pieces) + ' \\end{aligned}')
        D(f'{name}\\text{{, internal value: }}\\ {internal}')
    seen = []
    for field, _, _, meaning, unit, _ in rows:
        entry = (field.split(',')[0].split(' ')[0] if field.startswith(('interface', 'alpha', 'Q,', 'k,', 'rho,', 'cp,')) else field, meaning, unit)
        if entry not in seen:
            seen.append(entry)
    D('\\begin{array}{l|l|l} \\text{field} & \\text{meaning} & \\text{SI unit} \\\\ \\hline '
      + ' \\\\ '.join(f'\\text{{{a.replace("c_p", "cₚ")}}} & \\text{{{b.replace("c_p", "cₚ").replace("_", " ")}}} & \\text{{{c}}}' for a, b, c in seen) + ' \\end{array}')
    D(words('Transformations: numbers are read as double precision values and stored as exact fractions of their shortest decimal form. Expressions are parsed by a whitelist parser (decimals become exact fractions, ^ is a power, adjacent factors multiply) and compared with SymPy\'s own grammar at sample points. Layer thicknesses are converted to interface positions by the page before sending; the thicknesses themselves are not received by this sheet.'.replace('^', 'the caret')))
    D(words('Model: materials form with k, ρ, c_p.' if pb['model'] == 'material' else 'Model: diffusivity form; M uses the factor 1, K uses α, and physical Q, q and h are divided by ρc_p.'))


def build_sheet(pb, space, run, exact, lambda_max, report):
    """report: {trace, items, warnings, analysis, analysis_note, symbolic}. Bu işlev yalnız biçimler; hata, doğrulama
    ve uyarı verisi dışarıda hesaplanıp verilir (eleman ve nokta tabloları aynı Space nesnesinden yazılır)."""
    blocks = []
    add = blocks.append
    D = lambda body: add(f'$${body}$$')
    counter = [0]

    def section(title):
        counter[0] += 1
        add(f'## {counter[0]}. {title}')

    material = pb['model'] == 'material'
    p, n, count, theta, dt, steps, chosen = pb['p'], pb['n'], space.count, float(pb['theta']), float(pb['dt']), pb['steps'], pb['step']
    t_end = float(pb['t_end'])
    k_name = 'k' if material else '\\alpha'
    c_name = '\\rho c_p\\,' if material else ''
    over = '' if material else '/(\\rho c_p)'
    sources = bool(pb['sources'])

    section('Physical problem')
    D(words('Transient heat conduction in a rod of constant cross-section, one space dimension: find the temperature T(x, t).'))
    D(f'0 < x < L = {data_tex(pb["L"])},\\qquad 0 < t \\le t_{{end}} = {data_tex(pb["t_end"])}')
    D(words('Heat is stored in the material, moves along the rod by conduction, '
            + ('is generated or removed inside the rod by the source Q, ' if sources else 'there is no internal heat source, ')
            + 'and crosses the two ends according to the boundary conditions.'))

    section('Input data and traceability')
    trace_section(D, report['trace'], pb)

    section('Governing equation')
    if material:
        D('\\rho(x)\\,c_p(x)\\,\\frac{\\partial T}{\\partial t} = \\frac{\\partial}{\\partial x}\\Big(k(x)\\,\\frac{\\partial T}{\\partial x}\\Big)' + (' + Q(x, t)' if sources else ''))
    else:
        D('\\frac{\\partial T}{\\partial t} = \\frac{\\partial}{\\partial x}\\Big(\\alpha\\,\\frac{\\partial T}{\\partial x}\\Big)' + (' + \\frac{Q(x, t)}{\\rho c_p}' if sources else ''))
        D(words('Diffusivity form of the textbook (α = k/(ρc_p)): physical data h, q and Q are divided by ρc_p. For elements with different α the interface condition is continuity of α ∂T/∂x, which is the physical heat flux only if ρc_p is the same everywhere.'))
    D(words('Sign convention: n is the outward normal (n = −1 at x = 0, +1 at x = L). The heat flux vector is −k ∂T/∂x, and q = k ∂T/∂n is the heat flux INTO the rod (positive q adds heat).'))
    if sources:
        if len(pb['sources']) == 1:
            D(f'Q(x, t) = {lx(pb["sources"][0])}')
        else:
            for layer, Q in zip(pb['layers'], pb['sources']):
                D(f'{data_tex(layer["from"])} < x < {data_tex(layer["to"])}:\\qquad Q = {lx(Q)}')

    section('Initial condition')
    D(f'T(x, 0) = T_0(x) = {lx(pb["T0"])}')
    D('T_j(0) = T_0(x_j)\\qquad \\text{(nodal interpolation of the initial data)}')
    for side in SIDES:
        if pb[side]['type'] == 'dirichlet':
            node = space.ends[side]['node']
            start = run['levels'][0][node]
            given = space.ends[side]['value'](0.0, 0.0)
            if abs(start - given) > 1e-9 * max(1.0, abs(given)):
                D(words(f'The initial value {start:g} and the prescribed temperature {given:g} disagree at x = {space.nodes[node]:g}. The data are not changed: the initial state keeps T0, the prescribed value acts from the first step. The exact solution is then not smooth at t = 0.'))

    section('Boundary conditions')
    for side in SIDES:
        D(boundary_lines(pb, side))
    if all(pb[side]['type'] in ('flux', 'insulated') or (pb[side]['type'] == 'convection' and pb[side]['h'] == 0) for side in SIDES):
        D(words('Neither end fixes the temperature level. The time dependent problem is still uniquely solvable (the initial condition fixes the level); no artificial Dirichlet condition is added. Only the separate STEADY problem would be singular.'))

    section('Material properties')
    if material:
        rows = ' \\\\ '.join(f'{{[}}{data_tex(layer["from"])},\\ {data_tex(layer["to"])}{{]}} & {lx(layer["k"])} & {lx(layer["rho"])} & {lx(layer["cp"])}' for layer in pb['layers'])
        D(f'\\begin{{array}}{{c|c|c|c}} \\text{{layer}} & k(x) & \\rho(x) & c_p(x) \\\\ \\hline {rows} \\end{{array}}')
        for i, layer in enumerate(pb['layers']):
            if not (layer['k'].free_symbols or layer['rho'].free_symbols or layer['cp'].free_symbols):
                D(f'\\text{{layer }} {i + 1}:\\quad \\alpha = \\frac{{k}}{{\\rho c_p}} \\approx {num(layer["k"] / (layer["rho"] * layer["cp"]))}\\qquad \\text{{(thermal diffusivity, derived; the computation uses k and }}\\rho c_p\\text{{)}}')
        if len(pb['layers']) > 1:
            D(words('Interfaces lie on element ends, so each element integrates a single material. At an interface T is continuous (shared node) and the weak form imposes continuity of the heat flux k ∂T/∂x naturally; the computed flux of the finite element solution is continuous only in the limit of mesh refinement (it is exactly continuous in special cases).'))
    else:
        distinct = pb['alphas'] if len(pb['alphas']) <= 8 else pb['alphas'][:4] + [None] + pb['alphas'][-1:]
        D('\\alpha^{(e)} = \\big(' + ',\\ '.join('\\dots' if a is None else data_tex(a) for a in distinct) + '\\big)')
        if pb['uses_rho_cp']:
            D(f'\\rho c_p = {data_tex(pb["rho_cp"])}')

    section('Assumptions and scope')
    for line in ('One-dimensional conduction; constant cross-section (all heat quantities per unit cross-section area).',
                 'Material properties do not depend on temperature or time (linear problem); no radiation, no phase change.',
                 'k > 0 and ρc_p > 0 (checked at sample and quadrature points), convection coefficient h ≥ 0.',
                 'Galerkin method with equally spaced Lagrange nodes, equal elements, consistent (not lumped) mass matrix, constant time step.'):
        D(words(line))

    section('Weak form: derivation')
    D(f'\\text{{multiply by a test function }} v(x) \\text{{ and integrate:}}\\quad \\int_0^L v\\,{c_name}\\frac{{\\partial T}}{{\\partial t}}\\,dx = \\int_0^L v\\,\\frac{{\\partial}}{{\\partial x}}\\Big({k_name}\\,\\frac{{\\partial T}}{{\\partial x}}\\Big)dx'
      + (f' + \\int_0^L v\\,Q{over}\\,dx' if sources else ''))
    D(f'\\int_0^L v\\,\\frac{{\\partial}}{{\\partial x}}\\Big({k_name}\\,\\frac{{\\partial T}}{{\\partial x}}\\Big)dx = \\Big[v\\,{k_name}\\,\\frac{{\\partial T}}{{\\partial x}}\\Big]_0^L - \\int_0^L {k_name}\\,\\frac{{dv}}{{dx}}\\,\\frac{{\\partial T}}{{\\partial x}}\\,dx\\qquad \\text{{(integration by parts, once)}}')
    D(f'\\Big[v\\,{k_name}\\,\\frac{{\\partial T}}{{\\partial x}}\\Big]_0^L = v(L)\\,{k_name}\\frac{{\\partial T}}{{\\partial n}}\\Big|_L + v(0)\\,{k_name}\\frac{{\\partial T}}{{\\partial n}}\\Big|_0\\qquad \\big(\\partial/\\partial n = -\\partial/\\partial x \\text{{ at }} x = 0\\big)')
    D(f'\\int_0^L v\\,{c_name}\\frac{{\\partial T}}{{\\partial t}}\\,dx + \\int_0^L {k_name}\\,v\'\\,\\frac{{\\partial T}}{{\\partial x}}\\,dx = ' + (f'\\int_0^L v\\,Q{over}\\,dx + ' if sources else '')
      + f'\\sum_{{b \\in \\{{0, L\\}}}} v(b)\\,{k_name}\\frac{{\\partial T}}{{\\partial n}}\\Big|_b')

    section('Boundary terms')
    for side in SIDES:
        D(weak_boundary_term(pb, side))

    section('Spatial discretization')
    D('T(x, t) \\approx T_h(x, t) = \\sum_{j=1}^{N} N_j(x)\\,T_j(t),\\qquad v = N_i\\ \\text{(Galerkin: weighting functions = basis functions)}')
    D('\\mathbf{M}\\,\\dot{\\mathbf{T}} + (\\mathbf{K} + \\mathbf{H})\\,\\mathbf{T} = \\mathbf{F}(t)')
    D(f'M_{{ij}} = \\int_0^L {c_name}N_i N_j\\,dx,\\qquad K_{{ij}} = \\int_0^L {k_name}\\,N_i\'\\,N_j\'\\,dx,\\qquad H_{{bb}} = h{over}\\ \\text{{at a convective end}}')
    D('F_i(t) = ' + (f'\\int_0^L N_i\\,Q{over}\\,dx + ' if sources else '') + f'\\delta_{{ib}}\\,\\big(h\\,T_\\infty(t)\\ \\text{{or}}\\ q(t)\\big){over}')

    section('Mesh and basis functions')
    D(f'n = {n},\\qquad p = {p},\\qquad h = L/n = {data_tex(pb["h"])},\\qquad N = np + 1 = {count}')
    nodes = space.nodes if count <= 12 else space.nodes[:5] + [None] + space.nodes[-3:]
    D('\\big[x_j\\big] = \\big(' + ',\\ '.join('\\dots' if v is None else num(v) for v in nodes) + '\\big),\\qquad \\text{local node } k = 1..p+1 \\text{ of element } e \\to j = (e-1)p + k')
    H = sp.Symbol('h', positive=True)
    N_engine, _ = base.lagrange_basis(p, H)
    D(words('Shape functions on one element, derived from polynomial interpolation. The coefficients a of the derivation are the nodal temperatures of the element.'))
    for block in base.format_shape(base.shape_function_construction(p, H, N_engine)):
        D(block)

    section('Element integrals and matrices')
    element_section(D, pb, space, report['symbolic'])

    section('Element load vectors')
    load_section(D, pb, space, run)

    section('Global assembly')
    assembly_section(D, pb, space, run)

    section('Time discretization')
    time_section(D, pb)

    section('θ-method')
    D('\\big[\\mathbf{M} + \\theta\\Delta t\\,(\\mathbf{K}+\\mathbf{H})\\big]\\mathbf{T}^{n+1} = \\big[\\mathbf{M} - (1-\\theta)\\Delta t\\,(\\mathbf{K}+\\mathbf{H})\\big]\\mathbf{T}^{n} + \\Delta t\\,\\big[\\theta\\,\\mathbf{F}^{n+1} + (1-\\theta)\\,\\mathbf{F}^{n}\\big]')
    scheme = {1.0: 'backward (implicit) Euler, first order in time', 0.5: 'Crank–Nicolson, second order in time for smooth data', 0.0: 'forward Euler, first order, conditionally stable; the consistent M is still solved at every step'}
    D(f'\\theta = {data_tex(pb["theta"])}\\qquad ' + words(scheme.get(theta, 'first order in time') + '.'))
    D(words('The general rule: theta = 1 is backward Euler, theta = 1/2 is Crank–Nicolson, theta = 0 is the explicit (forward Euler) scheme. For theta at least 1/2 the method is linearly stable for every time step; below 1/2 it is stable only up to the limit 2 / ((1 − 2θ) λmax). Only theta = 1/2 is second order. Large time steps with theta below 1 can give values that oscillate in time although the scheme is stable.'))
    D('\\text{prescribed temperatures: the row of node } b \\text{ is replaced by } T_b^{n+1} = g(t_{n+1})')

    section(f'Linear system of the step n = {chosen}')
    step_section(D, pb, space, run)

    section('Parameters')
    rows = [('L', data_tex(pb['L'])), ('n', str(n)), ('p', str(p)), ('h', data_tex(pb['h'])), ('\\text{nodes}', str(count)), ('\\text{free nodes}', str(len(space.free))),
            ('\\theta', data_tex(pb['theta'])), ('\\Delta t', data_tex(pb['dt'])), ('t_{end}', data_tex(pb['t_end'])), ('\\text{steps}', str(steps))]
    for side in SIDES:
        if pb[side]['type'] == 'convection':
            rows.append((f'h_{{\\text{{{side}}}}}', data_tex(pb[side]['h'])))
    D('\\begin{array}{c|c} \\text{parameter} & \\text{value} \\\\ \\hline ' + ' \\\\ '.join(f'{a} & {b}' for a, b in rows) + ' \\end{array}')

    section('Numerical results')
    picked = sorted({0, chosen + 1, steps // 4, steps // 2, 3 * steps // 4, steps} & set(run['levels']))
    columns = list(range(count)) if count <= 6 else sorted({0, count // 4, count // 2, 3 * count // 4, count - 1})
    header = ' & '.join(f'T(x={num(space.nodes[j])})' for j in columns)
    body = ' \\\\ '.join(f'{num(t_end if k == steps else k * dt)} & ' + ' & '.join(num(run['levels'][k][j]) for j in columns) for k in picked)
    D(f'\\begin{{array}}{{c|{"c" * len(columns)}}} t & {header} \\\\ \\hline {body} \\end{{array}}')
    D(f'\\mathbf{{T}}(t_{{end}}) = {col(run["final"])}')
    samples = [pb['L'] * sp.Rational(i, 4) for i in range(5)]
    D(',\\quad '.join(f'T_h({data_tex(v)}, t_{{end}}) = {num(space.value(run["final"], float(v)))}' for v in samples[:3]))
    D(',\\quad '.join(f'T_h({data_tex(v)}, t_{{end}}) = {num(space.value(run["final"], float(v)))}' for v in samples[3:]))

    element_polynomials(D, pb, space, run)

    section('Heat balance and numerical checks')
    totals = run['totals']
    energy_name = '\\int_0^L \\rho c_p T_h\\,dx' if material else '\\int_0^L T_h\\,dx'
    D(f'E = {energy_name}\\ ' + ('\\text{(stored energy per unit cross-section)}' if material else '\\text{(stored energy divided by }\\rho c_p\\text{)}'))
    D(f'E(0) = {num(run["energy0"])},\\qquad E(t_{{end}}) = {num(run["energy_end"])},\\qquad \\Delta E = {num(totals["change"])}')
    D(f'\\text{{source}} = {num(totals["source"])},\\qquad \\text{{in at }} x=0:\\ {num(totals["left"])},\\qquad \\text{{in at }} x=L:\\ {num(totals["right"])}')
    D(f'\\Delta E - (\\text{{source}} + q_0 + q_L) = {sci(totals["residual"])},\\qquad \\text{{largest relative residual of one step: }} {sci(totals["relative"])}')
    record = run['step_record']
    D(f'\\text{{step }} {chosen}:\\quad E^{{n+1}} - E^{{n}} = {num(record["energy1"] - record["energy0"])},\\quad \\Delta t\\,(S + q_0 + q_L)_\\theta = {num(dt * (record["source"] + record["left"] + record["right"]))}')
    D(words('Heat flux entering at an end with prescribed temperature is the consistent flux recovered from the equation of that node. At a convective end h (T∞ − T) is evaluated through that node equation when this loses fewer digits (very large h). The balance is an algebraic consistency check; it says nothing about the discretization error.'))
    if lambda_max is not None:
        limit = 2 / ((1 - 2 * theta) * lambda_max) if theta < 0.5 else None
        D(f'\\lambda_{{max}}\\big((\\mathbf{{K}}+\\mathbf{{H}})v = \\lambda\\mathbf{{M}}v\\big) \\approx {num(lambda_max)},\\qquad ' +
          (f'\\Delta t_{{cr}} = \\frac{{2}}{{(1-2\\theta)\\lambda_{{max}}}} \\approx {num(limit)}' if limit else '\\text{linearly stable for every } \\Delta t\\ (\\theta \\ge 1/2)'))

    section('Error analysis')
    error_section(D, pb, space, run, exact)

    section('Convergence studies')
    convergence_section(D, pb, report['analysis'], report['analysis_note'])

    section('Verification')
    verification_section(D, report['items'])

    section('Warnings and diagnostics')
    warning_section(D, report['warnings'])

    section('Interpretation of the results')
    start, final = run['levels'][0], run['final']
    D(words(f'Nodal temperatures lie in [{min(start):.6g}, {max(start):.6g}] at t = 0 and in [{min(final):.6g}, {max(final):.6g}] at t = {t_end:g}.'))
    parts = [('the source', totals['source']), ('the end x = 0', totals['left']), ('the end x = L', totals['right'])]
    tolerance = 1e-12 * max(1.0, abs(run['energy0']), abs(run['energy_end']))
    contributions = '; '.join(f'{name} {"added" if v > tolerance else "removed" if v < -tolerance else "exchanged no net heat"}' + (f' {abs(v):.6g}' if abs(v) > tolerance else '') for name, v in parts)
    trend = 'rose' if totals['change'] > tolerance else 'fell' if totals['change'] < -tolerance else 'did not change'
    D(words(f'The stored energy {trend}' + (f' by {abs(totals["change"]):.6g}' if trend != 'did not change' else '') + f': {contributions}.'))
    if lambda_max is not None:
        if theta < 0.5 and dt > 2 / ((1 - 2 * theta) * lambda_max):
            D(words('WARNING: the time step exceeds the stability limit for this θ. The computed values can grow without bound and must not be read as temperatures.'))
        elif theta < 1 and dt * lambda_max * (1 - theta) > 1:
            D(words(f'Δt·λmax = {dt * lambda_max:.3g}: the stiffest discrete modes change sign from step to step in this scheme (amplification factor negative). Oscillations in time are possible although the scheme may be stable.'))
        else:
            D(words('No discrete mode has a negative amplification factor for this Δt and θ. This does not measure accuracy and does not exclude spatial oscillations of the finite element solution.'))
    D(words('Stability is not accuracy. To judge accuracy, refine the mesh and the time step and compare, or use a verified exact solution.'))

    section('Limits of this sheet')
    for line in ('The numbers are floating point results of a second Python implementation of the same formulas as the browser solver; agreement of the two does not prove the formulation.',
                 'This sheet, the browser solver and their tests have the same authors; no check here is an independent third-party validation.',
                 'Known numerical limits (measured in particular tests, no warning is guaranteed): extreme conductivity ratios lose digits; very narrow sources can be missed by quadrature; time-dependent data are sampled only at the time levels; with incompatible data Crank–Nicolson can drop to first order.',
                 'No analytical solution is searched for automatically: only an expression entered by the user is used, and only after it is checked.',
                 'Quadrature of non-polynomial or non-smooth coefficients and sources is approximate; kinks or jumps inside an element reduce the accuracy.',
                 'Linear one-dimensional heat conduction only.'):
        D(words(line))
    return '\n\n'.join(blocks)


# ---------- 7. GİRİŞ ----------
def make_sheet(payload, symbolic=True):
    """payload: {form, exact, step, browser?, analysis?}. browser: sayfanın bu koşudaki son sonucu; analysis: sayfadaki
    hata çözümlemesi (ikisi de yalnız sayısal, katı şema). symbolic=False (süre aşımı sonrası ikinci deneme): analitik
    denetim ve adım adım integraller atlanır."""
    try:
        step = int(payload.get('step', 0))
    except (TypeError, ValueError, OverflowError):
        raise UserError('The step to show must be an integer.')
    form = payload.get('form')
    pb = define_problem(form, step)
    space = Space(pb)
    steps = pb['steps']
    monitor = checks.StepMonitor(space, float(pb['dt']), float(pb['theta']), steps)
    run = march(space, {steps // 4, steps // 2, 3 * steps // 4, steps}, monitor)
    lambda_max = space.lambda_max()
    exact = None
    text_exact = str(payload.get('exact') or '').strip()
    if text_exact:
        candidate = expression(text_exact, 'xt', 'Exact solution')
        if symbolic:
            verdict = verify_exact(pb, candidate)
        else:
            verdict = {'status': 'not_checked', 'reason': 'the symbolic check did not finish in time'}
        exact = {**verdict, 'u': candidate}
        if verdict['status'].startswith('verified'):
            exact['errors'] = exact_errors(space, run['final'], candidate, float(pb['t_end']))
            exact['errors_step'] = exact_errors(space, run['system']['next'], candidate, run['system']['t1'])
    browser = checks.parse_browser(payload.get('browser'), space)
    analysis, analysis_note = checks.parse_analysis(payload.get('analysis'), pb)
    times = [run['system']['t0'], run['system']['t1']]
    bilinear = checks.bilinear_check(space, t, times)
    quadrature = checks.quadrature_diagnostic(space, [0.0, float(pb['t_end']) / 2, float(pb['t_end'])], space.reference_rule(CHECK_POINTS))
    trace = checks.traceability(form, pb, text_exact, exact['u'] if exact else None, t)
    items = checks.verification_items(pb, space, run, monitor, bilinear, quadrature, exact, browser, analysis, trace)
    warnings = checks.diagnostics(pb, space, run, exact, lambda_max, quadrature, browser, analysis, analysis_note)
    report = {'trace': trace, 'items': items, 'warnings': warnings, 'analysis': analysis, 'analysis_note': analysis_note, 'symbolic': symbolic}
    text = build_sheet(pb, space, run, exact, lambda_max, report)
    matrices = {'M': space.M, 'K': space.K, 'H': space.H} if space.count <= MATRIX_LIMIT else None
    return {'module': 'transient', 'text': text, 'tex': base.build_tex(text), 'nodal': run['final'], 'step': step,
            'step_nodal': run['system']['next'], 'matrices': matrices, 'energy_end': run['energy_end'], 'totals': run['totals'],
            'lambda_max': lambda_max, 'has_analysis': analysis is not None,
            'verification': [{key: item[key] for key in ('id', 'name', 'class', 'status', 'result')} for item in items],
            'warnings': warnings,
            'exact': None if exact is None else {'status': exact['status'], 'reason': exact['reason'],
                                                 'errors': None if not exact.get('errors') else {key: exact['errors'][key] for key in ('nodal', 'l2', 'h1', 'max')}}}
