#!/usr/bin/env python3
"""transient_checks.py — zamana bağlı çözüm kâğıdının DOĞRULAMA, TANI ve İZLENEBİLİRLİK katmanı. LaTeX üretmez.

Neden ayrı dosya: kâğıt (transient_sheet.py) hesaplar ve yazar; "bu sayılara neden güvenilebilir?" sorusunun denetimleri
ondan ayrı durmalı ki hangi denetimin neyi paylaştığı okunabilsin. Genel bir doğrulama çerçevesi değildir: yalnız bu
modülün kâğıdı içindir. Statik çözücünün doğrulaması (fem_verify.py) DEĞİŞMEZ ve burada kullanılmaz.

BAĞIMSIZLIK SINIFLARI (her denetim birini taşır; kâğıt aynen yazar):
  'independent evaluation'  montajlanan matrislerin etkisi, KULLANICININ katsayı ifadelerinin sürekli integraliyle (mpmath)
                            karşılaştırılır: referans matrisler, eleman döngüsü, bağlantı ve 16 noktalı kural kullanılmaz.
                            Aynı zayıf formu paylaşır; formülasyonun kendisini kanıtlamaz.
  'solver consistency'      aynı M, K, F ile denklemin sağlandığı: çözüm adımı denetlenir, montaj değil.
  'algebraic identity'      cebirsel olarak kendiliğinden sağlanması gereken özdeşlik (kanıt gücü en düşük).
  'continuous reference'    çözücüden bağımsız sürekli korunum yasası ya da kullanıcının doğrulanmış analitik çözümü.
  'cross-check'             aynı formülün ikinci uygulaması (tarayıcı); uyuşma doğruluk kanıtı DEĞİLDİR.

DURUMLAR: PASS · CONDITIONAL · FAIL · NOT VERIFIED · NOT APPLICABLE. Toplu bir puan ya da "doğrulandı" hükmü üretilmez.
Eşikler yuvarlama düzeyine göre seçilmiş KABUL ÖLÇÜTLERİDİR, hata için kanıtlanmış sınır değildir.
"""
import math

import mpmath
import sympy as sp

import fem_sheet as base

BILINEAR_TOL = 1e-9        # göreli (toplanan terimlerin mutlak toplamına göre)
RESIDUAL_TOL = 1e-8        # adım denklemi kalıntısı, satırdaki terim büyüklüğüne göre
BALANCE_TOL = 1e-9         # enerji özdeşliği ve sürekli korunum, göreli
NORM_TOL = 1e-3            # tarayıcı ile kâğıdın hata normları (farklı kuadratür kuralları), göreli
QUADRATURE_WARNING = 1e-8  # tarayıcıdaki eşikle aynı (transient_core.js, quadratureCheck sonucu için)
RESIDUAL_STEPS = 500       # kalıntısı denetlenen en çok adım (daha uzun koşuda eşit aralıklı örnek, ilk ve son dahil)


def sampled_steps(steps):
    """Kalıntısı denetlenecek adımlar. Neden örnek: 20 000 adımlık koşuda her adımı yeniden çarpmak süre sınırını zorlar;
    hangi adımların denetlendiği kâğıda yazılır."""
    if steps <= RESIDUAL_STEPS:
        return set(range(1, steps + 1))
    return {1, steps} | {1 + round(i * (steps - 1) / (RESIDUAL_STEPS - 1)) for i in range(RESIDUAL_STEPS)}


class StepMonitor:
    """march() her adımdan sonra çağırır. Neden: kâğıt yalnız birkaç düzeyi saklar; adım denklemi ve öngörülen sıcaklıklar
    bütün düzeyler bellekte tutulmadan denetlensin. Kalıntı, bant çarpımı ve Cholesky KULLANILMADAN, satır satır düz
    toplamla yeniden hesaplanır (aynı M, K+H, F: çözüm denetimi)."""

    def __init__(self, space, dt, theta, steps):
        self.space, self.dt, self.theta = space, dt, theta
        self.chosen = sampled_steps(steps)
        self.residual, self.residual_step, self.prescribed, self.count = 0.0, 0, 0.0, 0

    def __call__(self, k, old, new, f_old, f_new, tv):
        space, theta = self.space, self.theta
        for side in ('left', 'right'):
            end = space.ends[side]
            if end['type'] == 'dirichlet':
                self.prescribed = max(self.prescribed, abs(new[end['node']] - end['value'](0.0, tv)))
        if k not in self.chosen:
            return
        self.count += 1
        band = space.p
        for i in space.free:
            value, size = 0.0, 0.0
            for j in range(max(0, i - band), min(space.count, i + band + 1)):
                storage = space.M[i][j] * (new[j] - old[j]) / self.dt
                transport = space.A[i][j] * (theta * new[j] + (1 - theta) * old[j])
                value += storage + transport
                size += abs(space.M[i][j]) * (abs(new[j]) + abs(old[j])) / self.dt + abs(transport)
            load = theta * f_new[i] + (1 - theta) * f_old[i]
            size += abs(load)
            ratio = abs(value - load) / size if size else abs(value - load)
            if ratio > self.residual:
                self.residual, self.residual_step = ratio, k


# ---------- sürekli integraller (bağımsız değerlendirme) ----------
def coefficient_pieces(pb):
    """Katsayının tek bir ifadeyle verildiği aralıklar: (x0, x1, k, c, Q). Eleman bilgisi yalnız yayınım biçiminde
    (α eleman başına verilir) ve katman başına Q için kullanılır."""
    zero = sp.Integer(0)
    if pb['model'] == 'material':
        sources = pb['sources']
        return [(layer['from'], layer['to'], layer['k'], layer['rho'] * layer['cp'],
                 zero if not sources else sources[0 if len(sources) == 1 else i]) for i, layer in enumerate(pb['layers'])]
    pieces = []
    Q = pb['sources'][0] if pb['sources'] else zero
    for e, alpha in enumerate(pb['alphas']):
        x0, x1 = e * pb['h'], (e + 1) * pb['h']
        if pieces and pieces[-1][2] == alpha:
            pieces[-1] = (pieces[-1][0], x1, alpha, sp.Integer(1), Q)
        else:
            pieces.append((x0, x1, alpha, sp.Integer(1), Q))
    return pieces


def continuous_integral(expr, x0, x1):
    """∫ expr dx, mpmath Gauss–Legendre (uyarlamalı derece). Polinomda SymPy ile tam. Dönüş: (değer, hata tahmini)."""
    if expr == 0:
        return 0.0, 0.0
    if expr.is_polynomial(base.x):
        antiderivative = sp.Poly(expr, base.x).integrate().as_expr()
        value = antiderivative.subs(base.x, x1) - antiderivative.subs(base.x, x0)
        return float(value), 0.0
    f = sp.lambdify(base.x, expr, 'mpmath')
    with mpmath.workdps(20):
        lo = mpmath.mpf(str(sp.N(x0, 25)))
        hi = mpmath.mpf(str(sp.N(x1, 25)))
        value, error = mpmath.quad(f, [lo, hi], method='gauss-legendre', error=True)
    return float(value), float(error)


def bilinear_check(space, t_symbol, times):
    """Her a, b ≤ p için v = (x/L)^a, w = (x/L)^b polinomları V_h içindedir. O halde montaj doğruysa
        vᵀ M w = ∫ ρc_p v w dx,   vᵀ K w = ∫ k v' w' dx,   vᵀ H w = Σ h̄ v(x_b) w(x_b),
        vᵀ F(t) = ∫ v Q dx (ölçekli) + Σ_uçlar v(x_b) (h̄ T∞ ya da q̄)
    tam aritmetikte özdeşliktir. Sol taraf montajlanan listelerden, sağ taraf kullanıcının ifadelerinden hesaplanır."""
    pb, x = space.pb, base.x
    L = pb['L']
    pieces = coefficient_pieces(pb)
    powers = [(x / L) ** a for a in range(space.p + 1)]
    nodal = [[(node / space.length) ** a for node in space.nodes] for a in range(space.p + 1)]
    worst = {'M': 0.0, 'K': 0.0, 'H': 0.0, 'F': 0.0}
    quadrature_error = 0.0

    def compare(key, got, scale, want):
        size = max(scale, abs(want), 1e-300)
        worst[key] = max(worst[key], abs(got - want) / size)

    def quadratic_form(matrix, v, w):
        value, scale = 0.0, 0.0
        for i in range(space.count):
            for j in range(max(0, i - space.p), min(space.count, i + space.p + 1)):
                term = v[i] * matrix[i][j] * w[j]
                value += term
                scale += abs(term)
        return value, scale

    for a in range(space.p + 1):
        for b in range(a, space.p + 1):
            for key, matrix, build in (('M', space.M, lambda k, c: c * powers[a] * powers[b]),
                                       ('K', space.K, lambda k, c: k * sp.diff(powers[a], x) * sp.diff(powers[b], x))):
                want = 0.0
                for x0, x1, k, c, _ in pieces:
                    value, error = continuous_integral(sp.sympify(build(k, c)), x0, x1)
                    want += value
                    quadrature_error = max(quadrature_error, error / max(abs(value), 1.0))
                got, scale = quadratic_form(matrix, nodal[a], nodal[b])
                compare(key, got, scale, want)
            want = 0.0
            for side, position in (('left', 0.0), ('right', 1.0)):
                if pb[side]['type'] == 'convection':
                    want += float(pb[side]['h'] * pb['scale']) * position ** a * position ** b
            got, scale = quadratic_form(space.H, nodal[a], nodal[b])
            compare('H', got, scale, want)
    for tv in times:
        forces = space.forces(tv)
        exact_t = sp.Rational(repr(float(tv)))
        for a in range(space.p + 1):
            want = 0.0
            for x0, x1, _, _, Q in pieces:
                if Q != 0:
                    value, error = continuous_integral(sp.sympify(Q.subs(t_symbol, exact_t) * powers[a] * pb['scale']), x0, x1)
                    want += value
                    quadrature_error = max(quadrature_error, error / max(abs(value), 1.0))
            for side, position, xb in (('left', 0.0, sp.Integer(0)), ('right', 1.0, L)):
                bc = pb[side]
                if bc['type'] in ('flux', 'convection'):
                    data = float(bc['value'].subs(t_symbol, exact_t))
                    want += position ** a * float(pb['scale']) * (data * float(bc['h']) if bc['type'] == 'convection' else data)
            terms = [v * f for v, f in zip(nodal[a], forces['F'])]
            compare('F', sum(terms), sum(abs(v) for v in terms), want)
    return {'worst': worst, 'quadrature_error': quadrature_error, 'pairs': (space.p + 1) * (space.p + 2) // 2, 'times': list(times)}


# ---------- kuadratür tanısı ----------
def quadrature_diagnostic(space, times, rule24):
    """Değişken katsayı ve kaynak için 16 noktalı kuralın sonucu 24 noktalıyla karşılaştırılır (göreli en büyük fark).
    rule24: [(u, w, N, dN)] referans [0, 1] üzerinde."""
    from transient_sheet import numeric                       # tek sayısal değerlendirici (döngüsel içe aktarma olmasın)
    matrix, source = 0.0, 0.0
    for item in space.elements:
        if item['constant']:
            continue
        kf, cf = numeric(item['k'], 'k'), numeric(item['c'], 'ρc_p')
        for key, weight in (('M', lambda u, N, dN, i, j: cf((item['e'] + u) * space.h, 0.0) * N[i] * N[j] * space.h),
                            ('K', lambda u, N, dN, i, j: kf((item['e'] + u) * space.h, 0.0) * dN[i] * dN[j] / space.h)):
            size = max(abs(v) for row in item[key] for v in row) or 1.0
            for i in range(space.p + 1):
                for j in range(space.p + 1):
                    fine = sum(w * weight(u, N, dN, i, j) for u, w, N, dN in rule24)
                    matrix = max(matrix, abs(fine - item[key][i][j]) / size)
    if space.pb['sources']:
        gap, size = 0.0, 0.0
        for tv in times:
            for e, Q in enumerate(space.element_source):
                coarse, fine = space.element_load(e, tv), space.element_load(e, tv, rule24)
                gap = max(gap, *(abs(c - f) for c, f in zip(coarse, fine)))
                size = max(size, *(abs(f) for f in fine))
        source = gap / size if size else gap
    return {'matrix': matrix, 'source': source}


# ---------- tarayıcıdan gelen veri: katı şema ----------
STATUS = ('ok', 'reference', 'rounding')
NORMS = ('l2', 'h1', 'max')


def _number(value, optional=False):
    if value is None and optional:
        return None
    if isinstance(value, bool) or not isinstance(value, (int, float)) or not math.isfinite(value):
        raise ValueError('not a finite number')
    return float(value)


def _list(value, limit):
    if not isinstance(value, list) or len(value) > limit:
        raise ValueError('not a short list')
    return value


def _norms(block):
    return {key: _number(block[key]) for key in NORMS}


def _status(block):
    out = {key: block[key] for key in NORMS}
    if not all(v in STATUS for v in out.values()):
        raise ValueError('unknown status')
    return out


def _measure(block):
    return None if block is None else {'errors': _norms(block['errors']), 'status': _status(block['status'])}


def parse_browser(block, space):
    """Tarayıcının bildirdiği sonuç. Neden katı: bu sayılar kâğıda girer; yalnız sonlu sayılar kabul edilir, METİN hiç
    alınmaz (LaTeX'e istemci metni giremesin). Uymayan blok yok sayılır ve kâğıt bunu yazar."""
    try:
        nodal = [_number(v) for v in _list(block['nodal'], space.count)]
        if len(nodal) != space.count:
            return None
        return {'nodal': nodal, 'energy_end': _number(block['energy_end']),
                'quadrature': {'matrix': _number(block['quadrature']['matrix']), 'source': _number(block['quadrature']['source'])}}
    except (KeyError, TypeError, ValueError, OverflowError):
        return None


def parse_analysis(block, pb):
    """transient_error.js sonuçlarının sayısal alt kümesi. Yalnız AYNI koşuya (n, p, Δt, θ, t_end) aitse kabul edilir."""
    if block is None:
        return None, 'the error analysis of the page had not been run when this sheet was generated'
    try:
        same = (int(block['n']) == pb['n'] and int(block['p']) == pb['p']
                and all(abs(_number(block[key]) - float(pb[name])) <= 1e-12 * max(1.0, abs(float(pb[name])))
                        for key, name in (('dt', 'dt'), ('theta', 'theta'), ('t', 't_end'))))
        if not same:
            return None, 'the supplied analysis belongs to a different run and is not shown'
        if block['kind'] not in ('exact', 'reference'):
            raise ValueError('kind')
        out = {'kind': block['kind'], 'run': {key: _measure(block['run'][key]) for key in ('total', 'time', 'space')}}
        reference = block['run'].get('reference')
        out['reference'] = None if reference is None else {key: int(_number(reference[key])) for key in ('n', 'p', 'steps')}
        for name in ('space', 'time'):
            study = block[name]
            if not study['available']:
                out[name] = None
                continue
            points = []
            for point in _list(study['points'], 12):
                unstable = bool(point.get('unstable', False))
                points.append({'count': int(_number(point['count'])), 'size': _number(point['size']), 'unstable': unstable,
                               'errors': None if unstable else _norms(point['errors']), 'status': None if unstable else _status(point['status']),
                               'total': None if point.get('total') is None else _norms(point['total'])})
            rates = {key: [_number(v, optional=True) for v in _list(study['rates'][key], 11)] for key in NORMS}
            out[name] = {'points': points, 'rates': rates, 'theory': _norms(study['theory']), 'applicable': bool(study['applicable']),
                         'reference_steps': int(_number(study['steps']))}
        return out, ''
    except (KeyError, TypeError, ValueError, AttributeError, OverflowError):
        return None, 'the supplied analysis data could not be read and are not shown'


# ---------- girdi izlenebilirliği ----------
def _sample_points(pb):
    return [(float(pb['L']) * a, float(pb['t_end']) * b) for a, b in ((0.113, 0.07), (0.317, 0.29), (0.531, 0.53), (0.739, 0.71), (0.911, 0.97))]


def second_parser_agrees(raw, internal, pb, t_symbol):
    """Aynı metin SymPy'nin kendi dilbilgisiyle (fem_sheet.independent_parse) ayrıştırılır ve örnek noktalarda iç
    gösterimle karşılaştırılır. YALNIZ beyaz listeli ayrıştırıcıdan geçmiş metne çağrılır (güvenlik koşulu)."""
    try:
        other = base.independent_parse(raw)
        other = other.xreplace({s: (base.x if s.name == 'x' else t_symbol) for s in other.free_symbols if s.name in ('x', 't')})
        for xv, tv in _sample_points(pb):
            point = {base.x: xv, t_symbol: tv}
            mine, theirs = complex(sp.N(internal.subs(point), 20)), complex(sp.N(other.subs(point), 20))
            if abs(mine - theirs) > 1e-12 * max(1.0, abs(mine)):
                return False
        return True
    except Exception:                                           # ikinci dilbilgisi okuyamadıysa: karşılaştırılamadı
        return None


def traceability(form, pb, exact_text, exact_value, t_symbol):
    """Satırlar: (alan, kullanıcının metni, iç gösterim ya da None, yorum, birim (SI), eşdeğerlik)."""
    rows = []

    def number(field, raw, value, meaning, unit):
        rows.append((field, str(raw).strip(), value, meaning, unit, 'number' if float(str(raw).strip()) == float(value) else False))

    def expression(field, raw, value, meaning, unit):
        agrees = second_parser_agrees(str(raw).strip(), value, pb, t_symbol)
        rows.append((field, str(raw).strip(), value, meaning, unit, 'two parsers' if agrees else ('not compared' if agrees is None else False)))

    material = pb['model'] == 'material'
    number('L', form.get('L'), pb['L'], 'rod length, domain 0 ≤ x ≤ L', 'm')
    number('n', form.get('n'), sp.Integer(pb['n']), 'number of equal elements', '-')
    number('p', form.get('p'), sp.Integer(pb['p']), 'polynomial degree', '-')
    if material:
        positions = [v.strip() for v in str(form.get('interfaces') or '').split(',') if v.strip()]
        for i, raw in enumerate(positions):
            number(f'interface {i + 1}', raw, pb['layers'][i]['to'], 'layer boundary (the page derives it from the layer thicknesses)', 'm')
        for key, meaning, unit in (('k', 'conductivity', 'W/(m K)'), ('rho', 'density', 'kg/m³'), ('cp', 'specific heat', 'J/(kg K)')):
            parts = [v.strip() for v in str(form.get(key)).split(';')]
            for i, layer in enumerate(pb['layers']):
                label = key if len(pb['layers']) == 1 else f'{key}, layer {i + 1}'
                expression(label, parts[0 if len(parts) == 1 else i], layer[key], meaning, unit)
    else:
        items = [v.strip() for v in str(form.get('alpha')).split(',') if v.strip()]
        shown = range(len(items)) if len(items) <= 8 else [0, 1, 2, len(items) - 1]
        for i in shown:
            number(f'alpha {i + 1}' if len(items) > 1 else 'alpha', items[i], pb['alphas'][i],
                   'thermal diffusivity' + (', one per element' if len(items) > 1 else ', used on every element'), 'm²/s')
        if pb['uses_rho_cp']:
            number('rho c_p', form.get('rhoCp'), pb['rho_cp'], 'physical Q, q and h are divided by this value', 'J/(m³ K)')
    if pb['sources']:
        parts = [v.strip() for v in str(form.get('source')).split(';')]
        for i, Q in enumerate(pb['sources']):
            label = 'Q' if len(pb['sources']) == 1 else f'Q, layer {i + 1}'
            expression(label, parts[0 if len(parts) == 1 else i], Q, 'volumetric source; positive adds heat', 'W/m³')
    expression('T0', form.get('T0'), pb['T0'], 'initial temperature', '°C or K')
    for side, label in (('left', 'x = 0'), ('right', 'x = L')):
        bc, spec = pb[side], form.get(side) or {}
        if bc['type'] != 'insulated':
            meaning, unit = {'dirichlet': ('prescribed temperature g(t)', '°C or K'), 'flux': ('heat flux INTO the rod q(t)', 'W/m²'),
                             'convection': ('ambient temperature T∞(t)', '°C or K')}[bc['type']]
            expression(f'{label} value', spec.get('value'), bc['value'], meaning, unit)
        if bc['type'] == 'convection':
            number(f'{label} h', spec.get('h'), bc['h'], 'convection coefficient', 'W/(m² K)')
    number('theta', form.get('theta'), pb['theta'], 'time scheme parameter', '-')
    number('dt', form.get('dt'), pb['dt'], 'constant time step', 's')
    number('t end', form.get('tEnd'), pb['t_end'], f'final time = {pb["steps"]} steps', 's')
    if exact_text:
        expression('exact T(x,t)', exact_text, exact_value, 'reference supplied by the user, checked below', '°C or K')
    return rows


# ---------- doğrulama özeti ----------
def verification_items(pb, space, run, monitor, bilinear, quadrature, exact, browser, analysis, trace):
    """Yapılandırılmış denetim listesi. Her madde: kimlik, ad, sınıf, durum, ölçüt, sonuç, kurduğu, kurmadığı."""
    items = []

    def add(code, name, kind, status, criterion, result, shows, not_shows):
        items.append({'id': code, 'name': name, 'class': kind, 'status': status, 'criterion': criterion, 'result': result, 'shows': shows, 'not_shows': not_shows})

    bad = [row[0] for row in trace if row[5] is False]
    skipped = [row[0] for row in trace if row[5] == 'not compared']
    add('V1', 'Input reading', 'independent evaluation', 'FAIL' if bad else ('CONDITIONAL' if skipped else 'PASS'),
        'numbers equal the typed value in double precision; expressions agree between two parsers at 5 sample points (relative 1e-12)',
        (f'disagreement in: {", ".join(bad)}' if bad else (f'not comparable: {", ".join(skipped)}' if skipped else f'all {len(trace)} listed entries agree')),
        'the listed inputs were read as written', 'that the data describe the intended physical problem, or that the units are consistent')

    rough = max(quadrature['matrix'], quadrature['source']) > QUADRATURE_WARNING
    worst = bilinear['worst']
    largest = max(worst.values())
    if bilinear['quadrature_error'] > BILINEAR_TOL:
        status = 'NOT VERIFIED'
    elif largest <= BILINEAR_TOL:
        status = 'PASS'
    else:
        status = 'CONDITIONAL' if rough else 'FAIL'
    add('V2', 'Assembled M, K, H and F against continuous integrals', 'independent evaluation', status,
        f'relative difference at most {BILINEAR_TOL:.0e} for all global polynomials v, w of degree up to p ({bilinear["pairs"]} pairs; F at the two times of the shown step)'
        + ('; the quadrature diagnostic is above its threshold, so a mismatch is reported as CONDITIONAL' if rough else ''),
        'largest relative differences: ' + ', '.join(f'{key} {value:.1e}' for key, value in worst.items())
        + (f'; reference integral error estimate {bilinear["quadrature_error"]:.1e}' if bilinear['quadrature_error'] else ''),
        'assembly, connectivity, coefficient and layer placement, source and boundary signs, as far as these polynomials see them',
        'that the weak form itself is correct (it is shared), or the action of the matrices on functions outside these polynomials')

    initial_gap = max(abs(v - space.initial(xv, 0.0)) for v, xv in zip(run['levels'][0], space.nodes))
    add('V3', 'Initial state', 'solver consistency', 'PASS' if initial_gap == 0 else 'FAIL', 'T(0) equals the initial function at every node',
        f'largest difference {initial_gap:.1e}', 'the initial data enter at the nodes', 'agreement between nodes: the initial state is the nodal interpolant')

    if space.fixed:
        add('V4', 'Prescribed temperatures', 'solver consistency', 'PASS' if monitor.prescribed == 0 else 'FAIL',
            'the prescribed node equals g(t) at the new level of every step', f'largest difference {monitor.prescribed:.1e} over {pb["steps"]} steps',
            'the Dirichlet data enter at every new time level', 'anything about the solution away from these nodes')
    else:
        add('V4', 'Prescribed temperatures', 'solver consistency', 'NOT APPLICABLE', '-', 'no end has a prescribed temperature', '-', '-')

    sampled = 'all steps' if monitor.count == pb['steps'] else f'{monitor.count} of {pb["steps"]} steps, evenly spaced including the first and the last'
    add('V5', 'Step equations', 'solver consistency', 'PASS' if monitor.residual <= RESIDUAL_TOL else 'FAIL',
        f'free rows of M(T new - T old)/dt + (K+H) T(theta) - F(theta): relative to the row terms at most {RESIDUAL_TOL:.0e}',
        f'largest {monitor.residual:.1e} (step {monitor.residual_step}); checked: {sampled}',
        'the linear systems of the time march were solved with the assembled matrices', 'that M, K or F are right (see V2), or any accuracy')

    totals = run['totals']
    add('V6', 'Discrete energy balance', 'algebraic identity', 'PASS' if totals['relative'] <= BALANCE_TOL else 'FAIL',
        f'largest relative residual of one step at most {BALANCE_TOL:.0e}', f'{totals["relative"]:.1e}',
        'the reported source and end heat rates are consistent with the change of stored energy',
        'accuracy; at a prescribed-temperature end the flux is recovered from that node equation, so the balance holds there by construction, '
        'and at a prescribed-flux end the reported flux is the given value itself')

    reason = None
    if any(pb[side]['type'] == 'dirichlet' or (pb[side]['type'] == 'convection' and pb[side]['h'] != 0) for side in ('left', 'right')):
        reason = 'an end temperature or convection is prescribed, so the boundary heat is not known from the data alone'
    elif any(Q.has(space.time) for Q in pb['sources']) or any(pb[side]['type'] == 'flux' and pb[side]['value'].has(space.time) for side in ('left', 'right')):
        reason = 'the source or a flux depends on time, so the time integration error of the theta rule would enter'
    if reason:
        add('V7', 'Continuous heat conservation', 'continuous reference', 'NOT APPLICABLE', '-', reason, '-', '-')
    else:
        rate = sum(continuous_integral(sp.sympify(Q * pb['scale']), x0, x1)[0] for x0, x1, _, _, Q in coefficient_pieces(pb))
        for side in ('left', 'right'):
            if pb[side]['type'] == 'flux':
                rate += float(pb[side]['value'] * pb['scale'])
        expected = rate * float(pb['t_end'])
        size = max(abs(run['energy0']), abs(run['energy_end']), abs(expected), 1e-300)
        gap = abs(totals['change'] - expected) / size
        status = 'PASS' if gap <= BALANCE_TOL else ('CONDITIONAL' if rough else 'FAIL')
        add('V7', 'Continuous heat conservation', 'continuous reference', status,
            f'E(t end) - E(0) equals t end times (integral of Q + prescribed fluxes), relative to the energy at most {BALANCE_TOL:.0e}',
            f'computed change {totals["change"]:.12g}, from the data alone {expected:.12g}, relative difference {gap:.1e}',
            'the total heat entering the discrete system matches the data, independently of the solver',
            'the distribution of temperature: two different sources with equal total power give the same balance')

    if exact is None:
        add('V8', 'Analytical reference', 'continuous reference', 'NOT APPLICABLE', '-', 'no exact solution was given', '-', '-')
    else:
        status = {'verified_symbolic': 'PASS', 'verified_numeric': 'CONDITIONAL', 'rejected': 'FAIL'}.get(exact['status'], 'NOT VERIFIED')
        add('V8', 'Analytical reference supplied by the user', 'continuous reference', status,
            'equation, initial condition and both end conditions: symbolic simplification to zero (PASS), or only 30-digit values at sample points (CONDITIONAL)',
            {'verified_symbolic': 'verified symbolically', 'verified_numeric': 'verified numerically at sample points (not a proof)'}.get(exact['status'], f'not used: {exact.get("reason", "")}'),
            'whether the given expression solves the stated problem (FAIL means the expression is rejected, not that the finite element run is wrong)',
            'the accuracy of the finite element solution')

    add('V9', 'Accuracy of the computed temperatures', 'continuous reference', 'NOT VERIFIED',
        'no accuracy criterion is defined: the acceptable error depends on the use',
        ('errors against the verified reference are listed in the Error analysis section' if exact and exact['status'].startswith('verified')
         else 'no verified reference; the errors are not known'),
        '-', 'that the result is accurate enough for a purpose; refine n and dt and compare')

    if browser is None:
        add('V10', 'Browser solver', 'cross-check', 'NOT VERIFIED', '-', 'no browser result was supplied with this sheet', '-', '-')
    else:
        variable = bool(pb['sources']) or any(not item['constant'] for item in space.elements)
        tolerance = 1e-5 if max(browser['quadrature'].values()) > QUADRATURE_WARNING else (1e-8 if variable else 1e-9)
        size = max(1.0, *(abs(v) for v in run['final']))
        gap = max(abs(a - b) for a, b in zip(browser['nodal'], run['final'])) / size
        energy_gap = abs(browser['energy_end'] - run['energy_end']) / max(1.0, abs(run['energy_end']))
        add('V10', 'Browser solver (second implementation of the same formulas)', 'cross-check', 'PASS' if max(gap, energy_gap) <= tolerance else 'FAIL',
            f'final nodal temperatures and stored energy agree within a relative {tolerance:.0e}',
            f'largest relative differences: temperatures {gap:.1e}, energy {energy_gap:.1e}',
            'the two implementations compute the same numbers', 'correctness: both implement the same formulation')

    if analysis and exact and exact['status'].startswith('verified') and analysis['kind'] == 'exact' and analysis['run']['total']:
        pairs = []
        for key in ('l2', 'h1'):
            theirs, mine = analysis['run']['total']['errors'][key], exact['errors'][key]
            pairs.append((key, abs(theirs - mine) / max(mine, 1e-300), analysis['run']['total']['status'][key] == 'rounding'))
        judged = [gap for _, gap, rounding in pairs if not rounding]
        add('V11', 'Error norms of the page against this sheet', 'cross-check',
            'NOT APPLICABLE' if not judged else ('PASS' if max(judged) <= NORM_TOL else 'FAIL'),
            f'L2 and H1 errors against the same reference agree within a relative {NORM_TOL:.0e} (different quadrature rules)',
            ', '.join(f'{key}: {gap:.1e}' + (' (at rounding level, not judged)' if rounding else '') for key, gap, rounding in pairs),
            'two implementations of the error norms agree', 'that either solution is accurate')
    return items


# ---------- uyarılar ----------
def diagnostics(pb, space, run, exact, lambda_max, quadrature, browser, analysis, analysis_note):
    """Yalnız uygulamanın gerçekten ölçtüğü ya da belgelediği durumlar; eşikler motorunkilerle aynıdır, yeni eşik yoktur.
    Her uyarı: ciddiyet, koşul, anlam, olası etki, sınırlama."""
    out = []

    def add(severity, condition, meaning, impact, limitation):
        out.append({'severity': severity, 'condition': condition, 'meaning': meaning, 'impact': impact, 'limitation': limitation})

    theta, dt = float(pb['theta']), float(pb['dt'])
    incompatible = False
    for side in ('left', 'right'):
        end = space.ends[side]
        if end['type'] != 'dirichlet':
            continue
        start, given = run['levels'][0][end['node']], end['value'](0.0, 0.0)
        if abs(start - given) > 1e-9 * max(1.0, abs(given)):
            incompatible = True
            add('WARNING', f'Initial and boundary data disagree at x = {space.nodes[end["node"]]:g} (T0 = {start:g}, g(0) = {given:g}).',
                'The exact solution has a jump at t = 0 and is not smooth there.',
                'Early temperatures and fluxes can oscillate; for theta = 1/2 a drop to first order in time was observed in a documented test.',
                'No theoretical convergence order is claimed for such data. The data are not altered.')
    if lambda_max is not None:
        if theta < 0.5 and dt > 2 / ((1 - 2 * theta) * lambda_max):
            add('WARNING', f'The time step exceeds the stability limit: dt = {dt:g} > {2 / ((1 - 2 * theta) * lambda_max):.6g}.',
                'At least one discrete mode grows in every step.', 'The computed numbers can grow without bound and must not be read as temperatures.',
                'The limit uses the largest eigenvalue of this mesh.')
        elif theta < 1 and dt * lambda_max * (1 - theta) > 1:
            add('NOTICE', f'dt times lambda max = {dt * lambda_max:.3g}: the stiffest discrete modes change sign from step to step.',
                'Their amplification factor is negative although the scheme may be stable.', 'Temperatures and especially end fluxes of a single level can oscillate.',
                'Stability is not accuracy.')
    if max(quadrature.values()) > QUADRATURE_WARNING:
        add('WARNING', f'Quadrature check of this sheet (16 against 24 points, relative): matrices {quadrature["matrix"]:.1e}, source {quadrature["source"]:.1e}.',
            'A coefficient or the source is not well integrated inside an element, for example because of a kink, a jump or a very narrow feature.',
            'Element matrices or load vectors, and everything computed from them, may be inaccurate.',
            'The comparison cannot see a feature that falls between the points of both rules.')
    if browser and max(browser['quadrature'].values()) > QUADRATURE_WARNING:
        add('WARNING', f'Quadrature check reported by the browser solver (relative): matrices {browser["quadrature"]["matrix"]:.1e}, source {browser["quadrature"]["source"]:.1e}.',
            'The browser uses fewer integration points than this sheet and detected a change when adding points.',
            'The browser curves and the cross-check can differ from this sheet.', 'Put kinks and jumps on element boundaries, or refine the mesh.')
    if all(pb[side]['type'] in ('flux', 'insulated') or (pb[side]['type'] == 'convection' and pb[side]['h'] == 0) for side in ('left', 'right')):
        add('NOTICE', 'Neither end fixes the temperature level.', 'Only the initial condition and the heat balance fix the mean temperature.',
            'With extremely large time steps the level can lose digits (measured in the documented known limitations).', 'The separate steady problem is singular.')
    time_dependent = any(Q.has(space.time) for Q in pb['sources']) or any(pb[side]['value'] is not None and pb[side]['value'].has(space.time) for side in ('left', 'right'))
    if time_dependent:
        add('NOTICE', 'The source or boundary data depend on time.', 'The theta method reads them only at the time levels.',
            'A feature shorter than dt can be missed without any other warning, and the energy balance still closes.', 'Choose dt well below the shortest time scale of the data and compare with a smaller dt.')
    if any(not item['constant'] for item in space.elements) or pb['sources']:
        add('NOTICE', 'Variable coefficients or a source are integrated numerically.', 'These element integrals are quadrature values, not symbolic results.',
            'For smooth data the quadrature error is far below the discretization error; this is not guaranteed for non-smooth data.', '16-point Gauss rule per element in this sheet.')
    if exact is not None and not exact['status'].startswith('verified'):
        add('WARNING', 'The supplied exact solution is not used.', exact.get('reason') or 'It could not be verified.', 'No errors against it are reported.', 'Only a verified expression is used as a reference.')
    if analysis is None:
        add('NOTICE', 'No convergence study is included: ' + analysis_note + '.', 'The sheet itself does not refine the mesh or the time step.',
            'The accuracy of the numbers is not assessed by refinement here.', 'Run the Error stage of the page and generate the sheet again.')
    return out
