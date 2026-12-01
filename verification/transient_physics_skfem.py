#!/usr/bin/env python3
"""transient_physics_skfem.py — zamana bağlı ısı çekirdeğinin FİZİKSEL biçiminin scikit-fem + scipy ile doğrulanması:
    python3 verification/transient_physics_skfem.py

Neden ayrı dosya: transient_skfem.py kitabın yayınım biçimini (eleman başına sabit α, kaynaksız) doğrular ve değişmedi.
Buradaki problem:   ρ(x) c_p(x) ∂T/∂t = ∂/∂x(k(x) ∂T/∂x) + Q(x,t)
    uçlar: T = g(t)  |  k ∂T/∂n = q(t)  |  −k ∂T/∂n = h (T − T∞(t))
    m(u,v) = ∫ ρc_p u v,  a(u,v) = ∫ k u' v' + Σ_Robin h u v,  ℓ_t(v) = ∫ Q v + Σ_Robin h T∞ v + Σ_akı q v
Eleman montajı, yük integralleri ve Dirichlet elemesi scikit-fem'indir (uç terimleri 1B nokta değeridir); k, ρ, c_p, Q ve sınır verisi iki tarafa da aynı VERİ
olarak gider, matrisler çekirdekten alınmaz.

KATMANLAR
  A  operatörler M, K, H ve yük F(t)                                  (yuvarlama + kuadratür)
  B  θ yörüngesi, bütün düzeyler, dokuz sınır koşulu bileşimi         (θ döngüsü burada yazıldı: formülü sınamaz,
                                                                       uygulamayı sınar)
  C  yarı-ayrık referans: SciPy Radau, θ formülü KULLANILMADAN; zamanda mertebe
  D  λ_max: scipy.linalg.eigh
  F  tutarlı uç akısı ve depolanan enerji: scikit-fem matrislerinden bağımsız hesap; ayrıca SÜREKLİ korunum yasası
     E(t_end) − E(0) = ∫∫Q + ∫(giren akılar) dt, SciPy yarı-ayrık çözümüyle

TOLERANSLAR yuvarlama modelinden gelen SEZGİSEL kabul sınırlarıdır (SAFETY = 100); hata için kanıtlanmış üst sınır
değildir. Katsayılar polinom ya da düşük dalga sayılı sinüstür; sinüste çekirdeğin p+4 noktalı kuralının farkı da
sınıra girer (QUADRATURE_ALLOWANCE).

KAPSAMADIKLARI: zayıf formun kendisi (iki tarafa da biz veriyoruz; onu tests_transient_physics.js'teki üretilmiş
çözümler sınar); düzgün olmayan katsayılar.
"""
import json
import subprocess
import sys
import warnings
from pathlib import Path

import numpy as np
import scipy.linalg
from scipy.integrate import solve_ivp
from scipy.sparse import csr_matrix
from skfem import MeshLine, Basis, BilinearForm, LinearForm, asm, condense, solve

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT / 'verification'))
from skfem_reference import element_for, change_of_basis   # noqa: E402  statik doğrulamanın taban dönüşümü (salt okunur)

EPS = float(np.finfo(float).eps)
SAFETY, CEILING, QUADRATURE_ALLOWANCE = 100.0, 1e-7, 1e-10
SIDES = ('left', 'right')
warnings.filterwarnings('ignore', message='.*encountered in matmul')     # macOS Accelerate'in yersiz uyarıları
failures = passes = 0


def check(name, value, ok, limit=''):
    global failures, passes
    ok = bool(ok)
    print(f"{'OK  ' if ok else 'FAIL'} {name}  [{value}{'  ·  sınır ' + limit if limit else ''}]")
    failures += not ok
    passes += ok


def within(name, error, tol):
    check(name, f'{error:.1e}', np.isfinite(error) and error <= tol and tol <= CEILING, f'{tol:.1e}')


# ---------- 1. veri ve çekirdek köprüsü ----------
# Fonksiyon verisi: [c0, c1, …] polinom ya da {"sine": [taban, genlik, dalga, faz]}.
def value(spec, z):
    if isinstance(spec, dict):
        base, amp, wave, phase = spec['sine']
        return base + amp * np.sin(wave * z + phase)
    return sum(c * z ** k for k, c in enumerate(spec)) + 0 * z


def derivative(spec, z):
    if isinstance(spec, dict):
        _, amp, wave, phase = spec['sine']
        return amp * wave * np.cos(wave * z + phase)
    return sum(k * c * z ** (k - 1) for k, c in enumerate(spec) if k > 0) + 0 * z


# Çekirdek olduğu gibi çalıştırılır. Kaynak, ayrılabilir terimlerin toplamıdır: Q = Σ X_i(x)·S_i(t).
BRIDGE = r"""
const fs = require('fs');
const { transientHeat } = require('./transient_core.js');
const html = fs.readFileSync('index.html', 'utf8');
const core = new Function(html.split('/*CORE-START*/')[1].split('/*CORE-END*/')[0]
  + '; return { shapeFunctions, shapeDerivatives, gaussLegendre };')();
const X = transientHeat(core), input = JSON.parse(fs.readFileSync(0, 'utf8'));
const fn = (s) => (Array.isArray(s) ? (z) => s.reduce((a, c, k) => a + c * z ** k, 0)
  : (z) => s.sine[0] + s.sine[1] * Math.sin(s.sine[2] * z + s.sine[3]));
console.log(JSON.stringify(input.map((pb) => {
  const p = { ...pb, T0: fn(pb.T0), layers: pb.layers.map((l) => ({ to: l.to, k: fn(l.k), rho: fn(l.rho), cp: fn(l.cp), constant: false })) };
  if (pb.source) {
    const terms = pb.source.map(([fx, ft]) => [fn(fx), fn(ft)]);
    p.source = (x, t) => terms.reduce((a, [f, g]) => a + f(x) * g(t), 0);
  }
  for (const side of ['left', 'right']) p[side] = pb[side].value === undefined ? pb[side] : { ...pb[side], value: fn(pb[side].value) };
  const r = X.solve(p);
  const out = { times: r.times, lambdaMax: r.stability.lambdaMax, balance: r.balance, warnings: r.warnings };
  if (pb.finalOnly) return { ...out, T: [r.T[r.T.length - 1]] };
  return { ...out, T: r.T, M: r.M, K: r.K, H: r.H, F: r.times.map((t) => X.loadVector(r, t)) };
})));
"""


def run_core(problems):
    run = subprocess.run(['node', '-e', BRIDGE], cwd=ROOT, input=json.dumps(problems), capture_output=True, text=True, timeout=600)
    if run.returncode != 0:
        raise RuntimeError('çekirdek çalıştırılamadı: ' + run.stderr.strip()[-800:])
    return json.loads(run.stdout)


# ---------- 2. scikit-fem uzay modeli ----------
class Space:
    def __init__(self, pb):
        n, p, L = pb['n'], pb['p'], float(pb['L'])
        self.pb, self.n, self.p = pb, n, p
        h = L / n
        self.nodes = np.linspace(0, L, n * p + 1)
        mesh = MeshLine(np.linspace(0, L, n + 1))
        element = element_for(p)
        order = 2 * p + 12                                     # değişken katsayı için çekirdekten bağımsız, yüksek kural
        basis = Basis(mesh, element, intorder=order)
        self.Phi = change_of_basis(basis, element, n, p)
        ends = [layer['to'] for layer in pb['layers']]
        # Elemanın katmanı orta noktasından; kuadratür noktaları eleman içinde olduğundan nokta bazında da aynı sonuç.
        layer_index = lambda x: np.clip(np.searchsorted(ends, (np.floor(x / h) + 0.5) * h, side='right'), 0, len(ends) - 1)

        def piecewise(key):
            def f(x):
                index = layer_index(x)
                return sum(np.where(index == i, value(layer[key], x), 0.0) for i, layer in enumerate(pb['layers']))
            return f
        k, rho, cp = piecewise('k'), piecewise('rho'), piecewise('cp')
        self.M = asm(BilinearForm(lambda u, v, w: rho(w.x[0]) * cp(w.x[0]) * u * v), basis).toarray()
        self.K = asm(BilinearForm(lambda u, v, w: k(w.x[0]) * u.grad[0] * v.grad[0]), basis).toarray()
        N = basis.N
        self.H = np.zeros((N, N))
        self.source = [(asm(LinearForm(lambda v, w, f=fx: value(f, w.x[0]) * v), basis), ft) for fx, ft in pb.get('source') or []]
        self.ends, self.fixed, self.end_vector = {}, {}, {}
        for side, position in zip(SIDES, (0.0, L)):
            bc = pb[side]
            vertex = int(np.argmin(np.abs(mesh.p[0] - position)))
            dof = int(basis.nodal_dofs[0, vertex])
            assert np.allclose(self.Phi[0 if side == 'left' else -1], np.eye(N)[dof], atol=1e-14), 'uç değeri tek köşe dofu olmalı'
            self.ends[side] = dof
            if bc['type'] == 'dirichlet':
                self.fixed[dof] = bc['value']
            elif bc['type'] in ('convection', 'flux'):
                # 1B'de uç "integrali" nokta değeridir ve uç değeri yalnız köşe dofunun katsayısıdır (üstte denetlendi):
                # ℓ(v) = c·v(uç) → c·e_dof,  Robin matrisi c·e_dof e_dofᵀ. scikit-fem FacetBasis BİLEREK kullanılmaz:
                # 11.0.0 sürümünde ElementLinePp (P3, P4) için sağ uç yükünü yanlış yerel dofa yazdığı ölçüldü.
                end = np.zeros(N)
                end[dof] = 1.0
                coefficient = float(bc['h']) if bc['type'] == 'convection' else 1.0
                if bc['type'] == 'convection':
                    self.H += coefficient * np.outer(end, end)
                self.end_vector[side] = (coefficient * end, bc['value'])
        self.A = self.K + self.H
        self.fix = np.array(sorted(self.fixed), dtype=int)
        self.free = np.setdiff1d(np.arange(N), self.fix)
        inverse = np.linalg.inv(self.Phi)
        self.nodal_matrix = lambda S: inverse.T @ S @ inverse
        self.nodal_vector = lambda F: inverse.T @ F
        self.kappa_phi = float(np.linalg.cond(self.Phi))
        # Sabit 1 fonksiyonunun katsayıları: enerji E = 1ᵀ M c.
        self.ones = np.linalg.solve(self.Phi, np.ones(N))

    def load(self, t):
        F = np.zeros(self.M.shape[0])
        for vector, ft in self.source:
            F += vector * value(ft, t)
        for vector, data in self.end_vector.values():
            F += vector * value(data, t)
        return F

    def boundary(self, t):
        return np.array([value(self.fixed[d], t) for d in self.fix], dtype=float)

    def initial(self):
        return np.linalg.solve(self.Phi, value(self.pb['T0'], self.nodes))

    def theta_march(self, theta, dt, times):
        c = self.initial()
        out = [c]
        lhs = csr_matrix(self.M + theta * dt * self.A)
        for t0, t1 in zip(times[:-1], times[1:]):
            rhs = (self.M - (1 - theta) * dt * self.A) @ c + dt * (theta * self.load(t1) + (1 - theta) * self.load(t0))
            if self.fix.size:
                known = np.zeros(c.size)
                known[self.fix] = self.boundary(t1)
                c = solve(*condense(lhs, rhs, x=known, D=self.fix))
            else:
                c = solve(lhs, rhs)
            out.append(c)
        return np.array(out)

    def step_input(self, theta, dt, c0, c1, t0, t1):
        """Bir adımda uçlardan giren θ ağırlıklı akılar ve kaynak gücü, scikit-fem nesnelerinden."""
        mix = theta * c1 + (1 - theta) * c0
        load = theta * self.load(t1) + (1 - theta) * self.load(t0)
        residual = self.M @ (c1 - c0) / dt + self.A @ mix - load
        out = {'source': float(sum((vector @ self.ones) * (theta * value(ft, t1) + (1 - theta) * value(ft, t0)) for vector, ft in self.source))}
        for side in SIDES:
            bc, dof = self.pb[side], self.ends[side]
            given = (lambda t: value(bc['value'], t)) if 'value' in bc else None
            if bc['type'] == 'dirichlet':
                out[side] = float(residual[dof])
            elif bc['type'] == 'flux':
                out[side] = float(theta * given(t1) + (1 - theta) * given(t0))
            elif bc['type'] == 'convection':
                out[side] = float(bc['h'] * (theta * given(t1) + (1 - theta) * given(t0) - mix[dof]))
            else:
                out[side] = 0.0
        return out

    def semidiscrete(self, t_end, rtol=1e-12):
        """M_ff ċ_f = F_f − A_ff c_f − A_fd g − M_fd ġ (SciPy Radau; θ formülü yok). Uyumlu başlangıç verisi ister."""
        f, d = self.free, self.fix
        Mff, Aff = self.M[np.ix_(f, f)], self.A[np.ix_(f, f)]
        c0 = self.initial()
        assert np.allclose(c0[d], self.boundary(0.0), atol=1e-12), 'uyumlu başlangıç verisi gerekir'

        def forcing(t):
            rhs = self.load(t)[f]
            if d.size:
                rate = np.array([derivative(self.fixed[i], t) for i in d], dtype=float)
                rhs = rhs - self.A[np.ix_(f, d)] @ self.boundary(t) - self.M[np.ix_(f, d)] @ rate
            return rhs
        lin = -np.linalg.solve(Mff, Aff)
        run = solve_ivp(lambda t, y: lin @ y + np.linalg.solve(Mff, forcing(t)), (0.0, t_end), c0[f], method='Radau',
                        rtol=rtol, atol=0.1 * rtol, jac=lin, dense_output=True)
        assert run.success, run.message

        def full(t):
            c = np.zeros(c0.size)
            c[f] = run.sol(t)
            if d.size:
                c[d] = self.boundary(t)
            return c
        return full, run.y[:, -1]


# ---------- 3. vakalar ----------
def D(*value_):
    return {'type': 'dirichlet', 'value': list(value_)}


def N(*value_):
    return {'type': 'flux', 'value': list(value_)}


def R(h, *value_):
    return {'type': 'convection', 'h': h, 'value': list(value_)}


INSULATED = {'type': 'insulated'}
SINE = lambda *q: {'sine': list(q)}
MATERIALS = {
    'tek katman, polinom': [{'to': 1.0, 'k': [1, 0.5, 1], 'rho': [2, 1], 'cp': [1, 0, 0.5]}],
    'tek katman, sinüs': [{'to': 1.0, 'k': SINE(2, 0.5, 2, 0.3), 'rho': [2], 'cp': SINE(1.5, 0.4, 1.5, 0)}],
    'üç katman': [{'to': 0.25, 'k': [1], 'rho': [3], 'cp': [1]}, {'to': 0.75, 'k': [8, 2], 'rho': [1], 'cp': [0.5]}, {'to': 1.0, 'k': [0.2], 'rho': [5], 'cp': [2, 1]}],
}
SOURCE = [[[1, 2, -1], SINE(2, 1, 3, 0)], [[0, 0, 4], [0, 1]]]          # Q = (1+2x−x²)(2+sin 3t) + 4x²·t
# T0 uç verisiyle uyumlu: T0 = 1 + 2x − x²  ⇒ T0(0) = 1, T0(1) = 2.
T0 = [1, 2, -1]
ENDS = {'D': (D(1, 0.5), D(2, -1, 3)), 'N': (N(0.7, 2), N(-1.2, 0, 4)), 'R': (R(5, 1.5, 2), R(0.8, 3, -2))}
COMBINATIONS = ['DD', 'DN', 'ND', 'NN', 'DR', 'RD', 'NR', 'RN', 'RR']


def problem(material, p, n, theta, dt, steps, left, right, source=SOURCE, **extra):
    return {'L': 1.0, 'n': n, 'p': p, 'layers': MATERIALS[material], 'source': source, 'theta': theta, 'dt': dt, 'tEnd': steps * dt,
            'T0': T0, 'left': left, 'right': right, **extra}


def main():
    cases = []
    for index, combo in enumerate(COMBINATIONS):
        material = list(MATERIALS)[index % 3]
        for p in (1, 2, 3, 4):
            theta = (1.0, 0.5, 0.75)[(index + p) % 3]
            cases.append((f'{combo} {material} P{p} θ={theta}', problem(material, p, 4, theta, 0.02, 10, ENDS[combo[0]][0], ENDS[combo[1]][1])))
    cases.append(('θ=0 kararlı adım, üç katman P2', problem('üç katman', 2, 4, 0.0, 1e-5, 20, ENDS['D'][0], ENDS['R'][1])))
    cases.append(('yalıtılmış–akı, kaynaksız', problem('üç katman', 3, 8, 0.5, 0.01, 10, INSULATED, ENDS['N'][1], source=None)))

    print('Katman A, B, D, F: operatörler, yörünge, λ_max, uç akıları ve enerji')
    outputs = run_core([pb for _, pb in cases])
    for (name, pb), out in zip(cases, outputs):
        space = Space(pb)
        times = np.array(out['times'])
        kappa = space.kappa_phi ** 2
        base = SAFETY * EPS * kappa + QUADRATURE_ALLOWANCE
        gap = 0.0
        for key in ('M', 'K', 'H'):
            mine = space.nodal_matrix(getattr(space, key))
            gap = max(gap, np.max(np.abs(np.array(out[key]) - mine)) / max(np.max(np.abs(mine)), 1.0))
        for t, F in zip(times[::5], np.array(out['F'])[::5]):
            mine = space.nodal_vector(space.load(t))
            gap = max(gap, np.max(np.abs(F - mine)) / max(np.max(np.abs(mine)), 1.0))
        within(f'A {name}: M, K, H, F(t)', gap, base)
        coefficients = space.theta_march(pb['theta'], pb['dt'], times)
        trajectory = coefficients @ space.Phi.T
        scale = max(1.0, np.max(np.abs(trajectory)))
        S = space.M + pb['theta'] * pb['dt'] * space.A
        steps = len(times) - 1
        tol = SAFETY * EPS * np.linalg.cond(S[np.ix_(space.free, space.free)]) * space.kappa_phi * steps + QUADRATURE_ALLOWANCE
        within(f'B {name}: yörünge ({steps} adım)', np.max(np.abs(np.array(out['T']) - trajectory)) / scale, tol)
        reference = float(scipy.linalg.eigh(space.A[np.ix_(space.free, space.free)], space.M[np.ix_(space.free, space.free)], eigvals_only=True)[-1])
        within(f'D {name}: λ_max', abs(out['lambdaMax'] - reference) / reference, 1e-12 + SAFETY * EPS * np.linalg.cond(space.M) + QUADRATURE_ALLOWANCE)
        # F: akılar ve enerji. Ölçek: adımdaki en büyük güç.
        flux_gap, flux_scale = 0.0, 1.0
        for s in range(steps):
            mine = space.step_input(pb['theta'], pb['dt'], coefficients[s], coefficients[s + 1], times[s], times[s + 1])
            record = out['balance']['steps'][s]
            for key in ('source', 'left', 'right'):
                flux_gap = max(flux_gap, abs(record[key] - mine[key]))
                flux_scale = max(flux_scale, abs(mine[key]))
        energy = np.array([space.ones @ space.M @ c for c in coefficients])
        energy_gap = np.max(np.abs(np.array(out['balance']['energy']) - energy)) / max(1.0, np.max(np.abs(energy)))
        within(f'F {name}: uç akıları ve kaynak gücü', flux_gap / flux_scale, max(tol * 100, 1e-9))
        within(f'F {name}: depolanan enerji', energy_gap, tol)

    print('\nKatman C: zamanda yakınsama, SciPy Radau yarı-ayrık referansına karşı (θ formülü kullanılmaz)')
    t_end = 0.2
    for combo, material, p in (('DD', 'tek katman, sinüs', 2), ('DR', 'üç katman', 3), ('NN', 'tek katman, polinom', 4), ('RN', 'üç katman', 1)):
        left, right = ENDS[combo[0]][0], ENDS[combo[1]][1]
        for theta, order in ((1.0, 1), (0.5, 2)):
            counts = [100, 200, 400]
            base_pb = problem(material, p, 4, theta, t_end / counts[0], counts[0], left, right)
            space = Space(base_pb)
            _, free_final = space.semidiscrete(t_end)
            _, free_loose = space.semidiscrete(t_end, rtol=1e-10)
            runs = run_core([{**base_pb, 'dt': t_end / s, 'finalOnly': True} for s in counts])
            reference = np.zeros(space.M.shape[0])
            reference[space.free] = free_final
            if space.fix.size:
                reference[space.fix] = space.boundary(t_end)
            nodal = space.Phi @ reference
            errors = [np.max(np.abs(np.array(r['T'][0]) - nodal)) for r in runs]
            rate = np.log2(errors[-2] / errors[-1])
            check(f'C {combo} {material} P{p} θ={theta}: zamanda mertebe {order}', f'{rate:.3f}', abs(rate - order) < 0.1, f'{order} ± 0.1')
            check(f'C {combo} {material} P{p} θ={theta}: referans belirsizliği en küçük hatanın %1’inden küçük',
                  f'{np.max(np.abs(free_final - free_loose)):.1e} / {errors[-1]:.1e}', np.max(np.abs(free_final - free_loose)) < 0.01 * errors[-1])

    print('\nKatman F (sürekli korunum): E(t_end) − E(0) = ∫(kaynak + giren akı) dt, yarı-ayrık SciPy çözümüyle')
    pb = problem('üç katman', 3, 4, 0.5, t_end / 4000, 4000, ENDS['R'][0], ENDS['N'][1], finalOnly=True)
    space = Space(pb)
    full, _ = space.semidiscrete(t_end)
    from scipy.integrate import quad

    def power(t):
        c = full(t)
        mix = sum((vector @ space.ones) * value(ft, t) for vector, ft in space.source)
        mix += pb['left']['h'] * (value(pb['left']['value'], t) - c[space.ends['left']])
        return float(mix + value(pb['right']['value'], t))
    supplied = quad(power, 0.0, t_end, limit=200, epsabs=1e-11, epsrel=1e-11)[0]
    change = space.ones @ space.M @ full(t_end) - space.ones @ space.M @ full(0.0)
    out = run_core([pb])[0]
    core_change = out['balance']['energy'][-1] - out['balance']['energy'][0]
    within('F scipy: yarı-ayrık enerji değişimi = integre edilen güç', abs(change - supplied) / abs(change), 1e-8)
    within('F çekirdek (CN, 4000 adım) ↔ scipy enerji değişimi', abs(core_change - change) / abs(change), 1e-7)

    print(f"\n{passes} kontrol geçti" if not failures else f"\n{failures} kontrol BAŞARISIZ ({passes} geçti)")
    return 1 if failures else 0


if __name__ == '__main__':
    sys.exit(main())
