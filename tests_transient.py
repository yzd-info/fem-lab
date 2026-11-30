#!/usr/bin/env python3
"""Zamana bağlı ısı denklemi (Faz 1) bağımsız testleri:  python3 tests_transient.py

transient_core.js (node tests_transient.js --solve) ↔ verification/transient_ref.py (Bernstein tabanı, tam kesirli).
Statik çözücünün testlerine (tests.py) dokunmaz.
"""
import json
import subprocess
import sys
from fractions import Fraction
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE / 'verification'))
import transient_ref as R  # noqa: E402

failures = 0


def check(name, ok, info=''):
    global failures
    print(('OK   ' if ok else 'FAIL ') + name, info)
    failures += not ok


def js_solve(prob):
    out = subprocess.run(['node', str(HERE / 'tests_transient.js'), '--solve', json.dumps(prob)],
                         capture_output=True, text=True, check=True, timeout=120)
    return json.loads(out.stdout)


def D(*c):
    return {'type': 'dirichlet', 'value': list(c)}


def C(h, *c):
    return {'type': 'convection', 'h': h, 'value': list(c)}


INSULATED = {'type': 'insulated'}
EXAMPLE_36 = {'L': 0.1, 'n': 2, 'p': 1, 'alpha': [1.125e-5, 1.375e-5], 'rhoCp': 4e6, 'theta': 1, 'dt': 100, 'tEnd': 100,
              'T0': [39.18], 'left': C(100, 400), 'right': D(39.18)}

# 0. Referansın kendisi kitabı tek başına yeniden üretmeli (JS'e bakmadan)
T1 = R.solve(EXAMPLE_36, 1)[1]
check('referans tek başına: Örnek 3.6 T1 = 62.157, T2 = 43.086 (kitap), T3 = 39.18 tam',
      round(float(T1[0]), 3) == 62.157 and round(float(T1[1]), 3) == 43.086 and T1[2] == Fraction('39.18'),
      f'T1 = {T1[0]}, T2 = {T1[1]}')
check('referans tek başına: tam kesirler kitabın 120 ölçekli sistemini sağlar',
      5 * T1[0] - Fraction('1.7') * T1[1] == Fraction('237.54')
      and -Fraction('1.7') * T1[0] + 10 * T1[1] - Fraction('2.3') * T1[2] == Fraction('235.08'))

# 1. JS ↔ referans: bütün zaman düzeylerinde düğüm değerleri
CASES = [
    ('Örnek 3.6, θ = 1, 8 adım', {**EXAMPLE_36, 'tEnd': 800}),
    ('Örnek 3.6, θ = ½', {**EXAMPLE_36, 'theta': 0.5, 'tEnd': 500}),
    ('Örnek 3.6, θ = 0, Δt = 10 s', {**EXAMPLE_36, 'theta': 0, 'dt': 10, 'tEnd': 60}),
    ('P2, n = 3, parçalı α, θ = ½', {**EXAMPLE_36, 'p': 2, 'n': 3, 'alpha': [1e-5, 2e-5, 1.5e-5], 'theta': 0.5, 'tEnd': 500}),
    ('P3, n = 2, parçalı α, θ = 1', {**EXAMPLE_36, 'p': 3, 'tEnd': 500}),
    ('P1, iki uç Dirichlet, T_b(t) zamana bağlı, uyumsuz T₀, θ = ¾',
     {'L': 1, 'n': 4, 'p': 1, 'alpha': [1, 2, 0.5, 1], 'rhoCp': 1, 'theta': 0.75, 'dt': 0.05, 'tEnd': 0.3,
      'T0': [1, 2, -3], 'left': D(0, 4, 5), 'right': D(2, -1)}),
    ('P2, iki uç taşınım, T∞(t) zamana bağlı, θ = ½',
     {'L': 2, 'n': 3, 'p': 2, 'alpha': [0.3, 1.1, 0.7], 'rhoCp': 4, 'theta': 0.5, 'dt': 0.2, 'tEnd': 1.2,
      'T0': [0, 1, 0.5], 'left': C(6, 2, 3), 'right': C(10, -1, 0, 2)}),
    # θ ≠ ½ ve T∞(t): F üzerindeki θ ağırlıkları yer değiştirirse yalnız böyle bir vakada görünür
    ('P2, iki uç taşınım, T∞(t) zamana bağlı, θ = ¾',
     {'L': 1, 'n': 3, 'p': 2, 'alpha': [1, 0.5, 2], 'rhoCp': 2, 'theta': 0.75, 'dt': 0.1, 'tEnd': 0.6,
      'T0': [1, 1], 'left': C(4, 1, 5), 'right': C(6, 2, -3, 4)}),
    ('P3, Dirichlet (sol) + taşınım (sağ, UZANTI), θ = 1',
     {'L': 1.5, 'n': 3, 'p': 3, 'alpha': [1, 0.25, 2], 'rhoCp': 2, 'theta': 1, 'dt': 0.1, 'tEnd': 0.5,
      'T0': [1, 0, -1, 1], 'left': D(1, 1), 'right': C(3, 5)}),
    ('P3, yalıtılmış + taşınım, θ = 0',
     {'L': 1, 'n': 2, 'p': 3, 'alpha': [1, 1.5], 'rhoCp': 1, 'theta': 0, 'dt': 0.0005, 'tEnd': 0.003,
      'T0': [2, -1, 3], 'left': INSULATED, 'right': C(2, 1)}),
    ('P2, iki uç yalıtılmış, θ = ½',
     {'L': 1, 'n': 4, 'p': 2, 'alpha': [1, 1, 1, 1], 'rhoCp': 1, 'theta': 0.5, 'dt': 0.02, 'tEnd': 0.1,
      'T0': [0, 0, 1], 'left': INSULATED, 'right': INSULATED}),
]
for name, prob in CASES:
    steps = round(prob['tEnd'] / prob['dt'])
    ref, js = R.solve(prob, steps), js_solve(prob)
    scale = max(1.0, max(abs(float(v)) for row in ref for v in row))
    gap = (max(abs(float(r) - j) for rr, jj in zip(ref, js['T']) for r, j in zip(rr, jj)) / scale
           if len(js['T']) == len(ref) and all(len(a) == len(b) for a, b in zip(ref, js['T'])) else float('inf'))
    check(f'JS ↔ bağımsız referans: {name} ({steps} adım)', gap < 1e-12, f'{gap:.1e}')
    lam_ref = R.largest_eigenvalue(prob)
    rel = abs(js['lambdaMax'] / lam_ref - 1)
    check(f'λ_max: JS ikiye bölme ↔ mpmath özdeğer çözücüsü: {name}', rel < 1e-9, f'{rel:.1e}')

print(f'\n{failures} başarısız' if failures else '\nTümü geçti')
sys.exit(1 if failures else 0)
