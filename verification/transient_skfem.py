#!/usr/bin/env python3
"""transient_skfem.py — zamana bağlı ısı çekirdeğinin scikit-fem + scipy ile doğrulanması:
    python3 verification/transient_skfem.py

Neden var: transient_core.js ile verification/transient_ref.py aynı geliştirme sürecinden çıktı. scikit-fem ayrı bir
ekibin yazdığı FEM kütüphanesidir; scipy'nin matris üsteli ve Radau çözücüsü ise θ-formülünü hiç kullanmaz.
scikit-fem yoksa betik HATA verir (sessiz atlama yok).

PROBLEM (Pepper & Heinrich 3.6):  ∂T/∂t − ∂/∂x(α ∂T/∂x) = 0,  α eleman başına sabit.
  Zayıf form:  m(u,v) = ∫ u v dx,   a(u,v) = ∫ α u' v' dx + Σ_taşınım uçları h̄ u v,   ℓ_t(v) = Σ h̄ T∞(t) v,   h̄ = h/(ρc_p)
  Uç integralleri scikit-fem FacetBasis ile alınır (1B'de uç noktasındaki değer).

TABAN VE SIRALAMA DÖNÜŞÜMÜ (karşılaştırmadan önce zorunlu):
  Çekirdek: eşit aralıklı düğümsel Lagrange, bilinmeyen = düğüm değeri T_J, J soldan sağa 0 … np.
  scikit-fem: kendi dof sıralaması; P3'te (ElementLinePp) iç fonksiyonlar HİYERARŞİKtir, katsayıları düğüm değeri değildir.
      Φ[J, m] = ψ_m(x_J)   ⇒   T = Φ c,      M_düğüm = Φ⁻ᵀ M Φ⁻¹,   F_düğüm = Φ⁻ᵀ F
  Φ, skfem_reference.change_of_basis ile elemanın kendi lbasis'inden kurulur (statik doğrulamayla aynı yol).
  Zaman hesapları scikit-fem'in KENDİ katsayı uzayında yapılır; yalnız sonuç T = Φ c ile düğüm değerine çevrilir.
  Dirichlet: uç köşe dofunun katsayısı uçtaki değerin kendisidir (iç fonksiyonlar uçta sıfır; betik bunu denetler);
  eleme scikit-fem'in condense() işleviyle yapılır.

KATMANLAR VE BAĞIMSIZLIK DÜZEYİ
  A  operatörler M, K, H, F(t)      uzay montajı tamamen scikit-fem'in
  B  θ yörüngesi, bütün düzeyler    montaj ve Dirichlet elemesi scikit-fem'in; θ DÖNGÜSÜ burada yazıldı (aynı formül:
                                    çekirdeğin kodunu paylaşmaz ama formülü sınamaz)
  C  zamanda yakınsama              yarı-ayrık M ċ = −A c + F, θ formülü OLMADAN: sabit veride expm, zamana bağlı veride Radau
  D  λ_max                          scipy.linalg.eigh(A, M)   (çekirdek: Cholesky ile ikiye bölme)
  E  analitik çözümler, uzay mertebesi   ortak-mod hatasına karşı: iki uygulamanın uyuşması doğruluk sayılmaz

TOLERANSLAR (ε = 2.2e-16 çift duyarlık). Hepsi yuvarlama modelinden ya da asimptotik kuramdan gelir; SAFETY = 100,
yuvarlama sınırlarındaki bilinmeyen sabit için seçilmiş sezgisel bir paydır. Her satır ölçülen değeri ve sınırı yazar;
CEILING, sınırın koşul sayısıyla anlamsız büyümesini engeller.
  A: integrandlar ≤ 2p dereceli polinom, iki tarafta kuadratür TAM → yalnız yuvarlama; taban dönüşümü Φ⁻ᵀ(·)Φ⁻¹
     hatayı en çok κ(Φ)² ile büyütür.                         tol = SAFETY·ε·κ(Φ)²
  B: iki taraf aynı doğrusal özyinelemeyi farklı tabanda çözer; adım başına geriye-kararlı çözüm hatası ~ ε·κ(S),
     S = M + θΔtA (serbest dof), N adımda en çok N katı, T = Φc ile κ(Φ).   tol = SAFETY·ε·κ(S)·κ(Φ)·N
  D: çekirdeğin ikiye bölmesi 1e-13 bağıl genişlikte durur; pozitif tanımlılık sınaması ve eigh ~ ε·κ(M) belirsiz.
     tol = 1e-13 + SAFETY·ε·κ(M)
  C: θ-yönteminin global hatası O(Δt) (θ ≠ ½), O(Δt²) (θ = ½). Asimptotik bölge için en kaba adımda Δt·λ_max ≤ 1
     (θ = 0 için bu, kararlılık sınırı 2/λ_max'ın da altındadır). İki ardışık yarılamanın hızı beklenenin ±0.1'inde.
     Referans hatası ölçülür ve en küçük θ hatasından en az 100 kat küçük olmalı (ayrıca denetlenir).
  E: düzgün çözümde L² hatası O(h^{p+1}); en ince ağ çiftinde hız p+1 ± 0.2 (kaba ağda üst mertebe terimler görünür).
     Çekirdeğin zaman hatası uzay hatasının %1'inden küçük olmalı (aksi halde ölçülen hız uzay hızı sayılamaz).

KAPSAMADIKLARI: zayıf formun kendisi (scikit-fem'e de biz veriyoruz; onu E ve kitap testleri sınar); sağ uçtaki
taşınımın işaret seçimi (kitap dışı uzantı: A yalnız uygulamayı, E analitik olarak formülasyonu sınar); uyumsuz
başlangıç–Dirichlet verisinde zaman mertebesi (yalnız yörünge, B); diğer denklem aileleri.

BÖLÜM HARİTASI: 1. çekirdek köprüsü · 2. scikit-fem uzay modeli · 3. scipy zaman referansları · 4. vakalar ve A, B, D ·
5. zaman yakınsaması (C) · 6. analitik (E)
"""
import json
import subprocess
import sys
import warnings
from pathlib import Path

import numpy as np
import scipy.linalg
from scipy.integrate import solve_ivp
from scipy.optimize import brentq
from scipy.sparse import csr_matrix
from skfem import MeshLine, Basis, FacetBasis, BilinearForm, LinearForm, Functional, asm, condense, solve
import skfem

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT / 'verification'))
from skfem_reference import element_for, change_of_basis   # noqa: E402  statik doğrulamanın taban dönüşümü (salt okunur)

EPS = float(np.finfo(float).eps)
SAFETY = 100.0
CEILING = 1e-8
SIDES = ('left', 'right')
# numpy 2.0 + macOS Accelerate matmul'da yersiz "divide by zero/overflow" uyarıları verir (skfem_reference'taki not);
# uyarılar susturulur, sonuçların sonlu olduğu ise açıkça denetlenir.
warnings.filterwarnings('ignore', message='.*encountered in matmul')

failures = 0
passes = 0


def check(name, value, ok, limit=''):
    global failures, passes
    ok = bool(ok)
    print(f"{'OK  ' if ok else 'FAIL'} {name}  [{value}{'  ·  sınır ' + limit if limit else ''}]")
    failures += not ok
    passes += ok


def within(name, error, tol):
    check(name, f'{error:.1e}', np.isfinite(error) and error <= tol and tol <= CEILING, f'{tol:.1e}')


# ---------- 1. çekirdek köprüsü ----------
# Problem tanımı iki tarafa da aynı VERİ olarak gider: polinom katsayıları [c0, c1, …] ya da
# {"sine": [taban, genlik, dalga_sayısı, faz]} → taban + genlik·sin(k z + φ).
def value(spec, z):
    if isinstance(spec, dict):
        base, amp, wave, phase = spec['sine']
        return base + amp * np.sin(wave * z + phase)
    return sum(c * z ** k for k, c in enumerate(spec)) + 0 * z


def derivative(spec, t):
    """Sınır verisinin türevi (yalnız polinom): yarı-ayrık Dirichlet bağlaşımı M_fd ġ ister."""
    return sum(k * c * t ** (k - 1) for k, c in enumerate(spec) if k > 0) + 0 * t


# Neden node -e: çekirdek olduğu gibi çalıştırılır; transient_core.js ve mevcut testler değiştirilmez.
BRIDGE = r"""
const fs = require('fs');
const { transientHeat } = require('./transient_core.js');
const html = fs.readFileSync('index.html', 'utf8');
const core = new Function(html.split('/*CORE-START*/')[1].split('/*CORE-END*/')[0]
  + '; return { shapeFunctions, shapeDerivatives, gaussLegendre, solveLinear, luSolve };')();
const X = transientHeat(core), input = JSON.parse(fs.readFileSync(0, 'utf8'));
const fn = (s) => (Array.isArray(s) ? (z) => s.reduce((a, c, k) => a + c * z ** k, 0)
  : (z) => s.sine[0] + s.sine[1] * Math.sin(s.sine[2] * z + s.sine[3]));
console.log(JSON.stringify(input.map((pb) => {
  const p = { ...pb, T0: fn(pb.T0) };
  for (const side of ['left', 'right']) p[side] = pb[side].value === undefined ? pb[side] : { ...pb[side], value: fn(pb[side].value) };
  const r = X.solve(p);
  const out = { x: r.mesh.x, times: r.times, lambdaMax: r.stability.lambdaMax };
  if (pb.finalOnly) return { ...out, T: [r.T[r.T.length - 1]] };
  return { ...out, T: r.T, M: r.M, K: r.K, H: r.H, F: r.times.map((t) => X.loadVector(r, t)) };
})));
"""


def run_core(problems):
    run = subprocess.run(['node', '-e', BRIDGE], cwd=ROOT, input=json.dumps(problems), capture_output=True, text=True, timeout=300)
    if run.returncode != 0:
        raise RuntimeError('çekirdek çalıştırılamadı: ' + run.stderr.strip()[-800:])
    return json.loads(run.stdout)


# ---------- 2. scikit-fem uzay modeli ----------
class Space:
    """Bir problemin scikit-fem montajı, KENDİ dof sıralamasında. Çekirdeğin hiçbir çıktısı buraya girmez."""

    def __init__(self, pb):
        n, p, L = pb['n'], pb['p'], float(pb['L'])
        self.n, self.p, self.L, self.pb = n, p, L, pb
        h = L / n
        self.nodes = np.linspace(0, L, n * p + 1)
        self.mesh = MeshLine(np.linspace(0, L, n + 1))
        assert np.all(np.diff(self.mesh.p[0]) > 0) and np.array_equal(self.mesh.t, np.array([np.arange(n), np.arange(1, n + 1)])), \
            'change_of_basis elemanların soldan sağa sıralı olmasını varsayar'
        element = element_for(p)
        self.basis = Basis(self.mesh, element, intorder=2 * p + 4)          # 2p dereceli integrand için fazlasıyla tam
        self.Phi = change_of_basis(self.basis, element, n, p)
        alphas = np.asarray(pb['alpha'], dtype=float)
        alpha = lambda x: alphas[np.clip(np.floor(x / h).astype(int), 0, n - 1)]   # kuadratür noktaları eleman içindedir
        self.M = asm(BilinearForm(lambda u, v, w: u * v), self.basis).toarray()
        self.K = asm(BilinearForm(lambda u, v, w: alpha(w.x[0]) * u.grad[0] * v.grad[0]), self.basis).toarray()
        N = self.basis.N
        self.H = np.zeros((N, N))
        self.loads = {}
        self.fixed = {}                                                       # köşe dofu → sınır verisi
        for side, position in zip(SIDES, (0.0, L)):
            bc = pb[side]
            if bc['type'] == 'convection':
                hbar = float(bc['h']) / float(pb['rhoCp'])
                end = FacetBasis(self.mesh, element, facets=self.mesh.facets_satisfying(lambda x, a=position: np.isclose(x[0], a)), intorder=2 * p + 4)
                self.H += asm(BilinearForm(lambda u, v, w, c=hbar: c * u * v), end).toarray()
                self.loads[side] = (asm(LinearForm(lambda v, w, c=hbar: c * v), end), bc['value'])
            elif bc['type'] == 'dirichlet':
                vertex = int(np.argmin(np.abs(self.mesh.p[0] - position)))
                dof = int(self.basis.nodal_dofs[0, vertex])
                row = self.Phi[0 if side == 'left' else -1]
                assert np.allclose(row, np.eye(N)[dof], atol=1e-14), 'uç değeri tek bir köşe dofunun katsayısı olmalı'
                self.fixed[dof] = bc['value']
        self.A = self.K + self.H
        self.fix = np.array(sorted(self.fixed), dtype=int)
        self.free = np.setdiff1d(np.arange(N), self.fix)
        inverse = np.linalg.inv(self.Phi)
        self.to_nodal_matrix = lambda S: inverse.T @ S @ inverse
        self.to_nodal_vector = lambda F: inverse.T @ F
        self.kappa_phi = float(np.linalg.cond(self.Phi))
        assert all(np.all(np.isfinite(q)) for q in (self.M, self.K, self.H, self.to_nodal_matrix(self.M)))

    def load(self, t):
        F = np.zeros(self.basis.N)
        for vector, data in self.loads.values():
            F += vector * value(data, t)
        return F

    def boundary(self, t):
        return np.array([value(self.fixed[d], t) for d in self.fix], dtype=float)

    def initial(self):
        """T⁰: düğüm değerleri T₀(x_J) olan FEM fonksiyonunun katsayıları (verilen veri değiştirilmez)."""
        return np.linalg.solve(self.Phi, value(self.pb['T0'], self.nodes))

    def theta_march(self, theta, dt, times):
        """Katman B. θ döngüsü burada; Dirichlet elemesi scikit-fem condense/solve ile."""
        c = self.initial()
        out = [self.Phi @ c]
        lhs = csr_matrix(self.M + theta * dt * self.A)
        for t0, t1 in zip(times[:-1], times[1:]):
            rhs = (self.M - (1 - theta) * dt * self.A) @ c + dt * (theta * self.load(t1) + (1 - theta) * self.load(t0))
            if self.fix.size:
                known = np.zeros(self.basis.N)
                known[self.fix] = self.boundary(t1)
                c = solve(*condense(lhs, rhs, x=known, D=self.fix))
            else:
                c = solve(lhs, rhs)
            out.append(self.Phi @ c)
        return np.array(out)

    def free_blocks(self):
        f, d = self.free, self.fix
        pick = lambda S, cols: S[np.ix_(f, cols)]
        return pick(self.M, f), pick(self.A, f), pick(self.M, d), pick(self.A, d)

    def lambda_max(self):
        Mff, Aff, _, _ = self.free_blocks()
        return float(scipy.linalg.eigh(Aff, Mff, eigvals_only=True)[-1])

    def l2_error(self, c, exact):
        """‖T_h − T‖_L², scikit-fem'in kendi ara değerlemesi ve yüksek mertebeli kuadratürüyle."""
        fine = Basis(self.mesh, element_for(self.p), intorder=2 * self.p + 10)
        squared = Functional(lambda w: (w['uh'] - exact(w.x[0])) ** 2)
        return float(np.sqrt(squared.assemble(fine, uh=fine.interpolate(c))))


# ---------- 3. scipy zaman referansları (θ formülü kullanılmaz) ----------
def semidiscrete(space, t_end, method, rtol=1e-12):
    """Serbest dof: M_ff ċ_f = F_f(t) − A_ff c_f − A_fd g(t) − M_fd ġ(t). Uyumlu veri (g(0) = T₀) varsayılır.
    method 'expm': veri zamandan bağımsızsa tam çözüm (genişletilmiş matrisin üsteli). 'radau': örtük Runge–Kutta."""
    Mff, Aff, Mfd, Afd = space.free_blocks()
    c0 = space.initial()
    assert np.allclose(c0[space.fix], space.boundary(0.0), atol=1e-12), 'zaman referansı uyumlu başlangıç verisi ister'

    def forcing(t):
        rhs = space.load(t)[space.free]
        if space.fix.size:
            rate = np.array([derivative(space.fixed[d], t) for d in space.fix], dtype=float) if method == 'radau' else 0 * space.fix
            rhs = rhs - Afd @ space.boundary(t) - Mfd @ rate
        return rhs

    lin = -np.linalg.solve(Mff, Aff)
    if method == 'expm':
        data = [v for _, v in space.loads.values()] + list(space.fixed.values())
        assert all(isinstance(v, list) and len(v) == 1 for v in data), 'expm yalnız sabit sınır verisinde tamdır'
        m = len(space.free)
        big = np.zeros((m + 1, m + 1))
        big[:m, :m] = lin
        big[:m, m] = np.linalg.solve(Mff, forcing(0.0))
        free = (scipy.linalg.expm(big * t_end) @ np.append(c0[space.free], 1.0))[:m]
    else:
        run = solve_ivp(lambda t, y: lin @ y + np.linalg.solve(Mff, forcing(t)), (0.0, t_end), c0[space.free],
                        method='Radau', rtol=rtol, atol=0.1 * rtol, jac=lin)
        assert run.success, run.message
        free = run.y[:, -1]
    c = np.zeros(space.basis.N)
    c[space.free] = free
    if space.fix.size:
        c[space.fix] = space.boundary(t_end)
    assert np.all(np.isfinite(c))
    return c


def D(*c):
    return {'type': 'dirichlet', 'value': list(c)}


def C(h, *c):
    return {'type': 'convection', 'h': h, 'value': list(c)}


INSULATED = {'type': 'insulated'}


def problem(L, n, p, alpha, rhoCp, theta, dt, steps, T0, left, right, **extra):
    return {'L': L, 'n': n, 'p': p, 'alpha': alpha, 'rhoCp': rhoCp, 'theta': theta, 'dt': dt, 'tEnd': steps * dt,
            'T0': T0, 'left': left, 'right': right, **extra}


# ---------- 4. vakalar: A (operatörler), B (yörünge), D (λ_max) ----------
CASES = [
    ('V1 Örnek 3.6: P1, parçalı α, taşınım + Dirichlet, θ=1',
     problem(0.1, 2, 1, [1.125e-5, 1.375e-5], 4e6, 1, 100, 8, [39.18], C(100, 400), D(39.18))),
    ('V2 P2, parçalı α, iki uç taşınım, T∞(t), θ=½',
     problem(2, 3, 2, [0.3, 1.1, 0.7], 4, 0.5, 0.2, 8, [0, 1, 0.5], C(6, 2, 3), C(10, -1, 0, 2))),
    ('V3 P3, Dirichlet(t) sol + taşınım sağ (uzantı), θ=¾',
     problem(1.5, 3, 3, [1, 0.25, 2], 2, 0.75, 0.1, 6, [1, 0, -1, 1], D(1, 1), C(3, 5, -2))),
    ('V4 P1, iki uç Dirichlet(t), başlangıç verisi UYUMSUZ, θ=½',
     problem(1, 4, 1, [1, 2, 0.5, 1], 1, 0.5, 0.05, 8, [1, 2, -3], D(0, 4, 5), D(2, -1))),
    ('V5 P3, yalıtılmış + taşınım, θ=0 (kararlı Δt)',
     problem(1, 2, 3, [1, 1.5], 1, 0, 0.0005, 8, [2, -1, 3], INSULATED, C(2, 1))),
    ('V6 P2, iki uç yalıtılmış, θ=½',
     problem(1, 4, 2, [1, 3, 0.5, 2], 1, 0.5, 0.02, 8, [0, 0, 1], INSULATED, INSULATED)),
]


def time_grid(pb):
    """Zaman düzeyleri ÇEKİRDEKTEN DEĞİL problem tanımından: t_k = k·Δt. Çekirdeğin ağı ayrıca bununla karşılaştırılır."""
    steps = int(round(pb['tEnd'] / pb['dt']))
    return np.array([k * pb['dt'] for k in range(steps + 1)])


def same_time(a, b, scale):
    return np.shape(a) == np.shape(b) and np.all(np.abs(np.asarray(a) - np.asarray(b)) <= 10 * EPS * scale)


def layers_abd():
    results = run_core([pb for _, pb in CASES])
    for (name, pb), core in zip(CASES, results):
        space = Space(pb)
        print(f'-- {name}   (κ(Φ) = {space.kappa_phi:.1f})')
        assert np.allclose(core['x'], space.nodes, rtol=0, atol=1e-12 * pb['L']), 'düğüm sıralaması uyuşmuyor'
        times = time_grid(pb)
        check('A  zaman ağı: t_k = k·Δt, k = 0 … N', f'N = {len(times) - 1}', same_time(core['times'], times, pb['tEnd']))
        tol_a = SAFETY * EPS * space.kappa_phi ** 2
        for label, ref in (('M', space.M), ('K', space.K), ('H', space.H)):
            nodal = space.to_nodal_matrix(ref)
            scale = np.abs(nodal).max() or 1.0
            within(f'A  {label}: en büyük mutlak fark / en büyük eleman', float(np.abs(np.array(core[label]) - nodal).max() / scale), tol_a)
        loads = np.array([space.to_nodal_vector(space.load(t)) for t in times])
        scale = np.abs(loads).max() or 1.0
        within('A  F(t), bütün zaman düzeyleri', float(np.abs(np.array(core['F']) - loads).max() / scale), tol_a)

        ref = space.theta_march(pb['theta'], pb['dt'], times)
        mine = np.array(core['T'])
        assert ref.shape == mine.shape and np.all(np.isfinite(ref))
        S = (space.M + pb['theta'] * pb['dt'] * space.A)[np.ix_(space.free, space.free)]
        tol_b = SAFETY * EPS * float(np.linalg.cond(S)) * space.kappa_phi * (len(times) - 1)
        within(f'B  θ yörüngesi, {len(times)} zaman düzeyi: maks|ΔT| / maks(1, |T|)',
               float(np.abs(mine - ref).max() / max(1.0, np.abs(ref).max())), tol_b)

        Mff = space.free_blocks()[0]
        within('D  λ_max: ikiye bölme ↔ scipy.linalg.eigh (bağıl)', abs(core['lambdaMax'] / space.lambda_max() - 1),
               1e-13 + SAFETY * EPS * float(np.linalg.cond(Mff)))
    # Yalıtılmış çubukta ∫T_h dx korunur: scikit-fem integraliyle, çekirdeğin kendi M'si kullanılmadan
    space, T = Space(CASES[5][1]), np.array(results[5]['T'])
    one = Functional(lambda w: w['uh'])
    totals = np.array([one.assemble(space.basis, uh=space.basis.interpolate(np.linalg.solve(space.Phi, row))) for row in T])
    within('A  V6: ∫T_h dx korunumu (scikit-fem integrali)', float(np.abs(totals - totals[0]).max() / abs(totals[0])), SAFETY * EPS * 100)


# ---------- 5. zamanda yakınsama (C) ----------
TIME_CASES = [
    ('sabit veri, taşınım + Dirichlet (referans: expm)', 'expm',
     dict(L=1, n=4, p=2, alpha=[0.5, 1, 0.8, 1.2], rhoCp=2, T0=[1, 2, -1], left=C(5, 3), right=D(2)), 0.2),
    ('T∞(t), iki uç taşınım (referans: Radau)', 'radau',
     dict(L=1, n=3, p=2, alpha=[1, 0.4, 0.7], rhoCp=1, T0=[1, 1, -1], left=C(2, 1, 4, -3), right=C(1, 0, 2)), 0.2),
    ('T_b(t) uyumlu Dirichlet, iki uç (referans: Radau)', 'radau',
     dict(L=1, n=4, p=1, alpha=[1, 0.6, 1.4, 0.9], rhoCp=1, T0=[1, 2, -2], left=D(1, 3, -4), right=D(1, -2, 5)), 0.2),
]


def layer_c():
    for name, method, base, t_end in TIME_CASES:
        probe = Space({**base, 'theta': 1, 'dt': t_end, 'tEnd': t_end})
        lam = probe.lambda_max()
        exact = probe.Phi @ semidiscrete(probe, t_end, method)
        # Referansın hatası VARSAYILMAZ, ölçülür: sabit veride expm ↔ Radau (iki farklı yol); zamana bağlı veride Radau
        # rtol 1e-12 ↔ 1e-10 farkı (gevşek koşunun hata ölçeği; sıkı koşunun hatası bundan küçüktür).
        other = probe.Phi @ semidiscrete(probe, t_end, 'radau', rtol=1e-12 if method == 'expm' else 1e-10)
        floor = float(np.abs(other - exact).max())
        print(f'-- C {name}: λ_max = {lam:.1f}')
        within('C  referans hatası ölçeği: ' + ('expm ↔ Radau' if method == 'expm' else 'Radau rtol 1e-12 ↔ 1e-10'),
               floor / max(1.0, float(np.abs(exact).max())), CEILING)
        start = int(np.ceil(t_end * lam))                                    # Δt·λ_max ≤ 1
        for theta, order in ((1, 1), (0.5, 2), (0, 1)):
            steps = [start, 2 * start, 4 * start]
            runs = run_core([{**base, 'theta': theta, 'dt': t_end / s, 'tEnd': (t_end / s) * s, 'finalOnly': True} for s in steps])
            assert all(same_time(r['times'][-1], t_end, t_end) for r in runs), 'çekirdeğin son zamanı istenen zaman değil'
            errors = [float(np.abs(np.array(r['T'][0]) - exact).max()) for r in runs]
            rate = [float(np.log2(errors[i] / errors[i + 1])) for i in range(2)]
            check(f'C  θ = {theta}: zaman hatasının mertebesi (N = {steps}, en küçük hata {errors[-1]:.1e})',
                  ', '.join(f'{r:.3f}' for r in rate),
                  all(abs(r - order) <= 0.1 for r in rate) and errors[-1] > 100 * floor, f'{order} ± 0.1; en küçük hata > 100 × referans hatası')


# ---------- 6. analitik çözümler ve uzayda yakınsama (E) ----------
def analytic_cases():
    """Üç kapalı biçim mod; α ≠ 1 ve ρc_p ≠ 1 ki h̄ = h/(ρc_p) hatası görünsün.
    Taşınım–Dirichlet: T = T_L + e^{−αμ²t} sin μ(L−x); x = 0'da α ∂T/∂x = h̄ (T − T_L) ⇒ h̄ sin μL + αμ cos μL = 0."""
    alpha, L, TL, h, rho = 0.7, 1.0, 3.0, 6.0, 3.0
    hbar = h / rho
    mu = brentq(lambda m: hbar * np.sin(m * L) + alpha * m * np.cos(m * L), np.pi / (2 * L) + 1e-9, np.pi / L - 1e-12, xtol=1e-15)
    decay = lambda k, t: np.exp(-alpha * k * k * t)
    return alpha, rho, [
        ('Dirichlet–Dirichlet: e^{−απ²t} sin πx', D(0), D(0), {'sine': [0.0, 1.0, float(np.pi), 0.0]},
         lambda x, t: decay(np.pi, t) * np.sin(np.pi * x)),
        ('taşınım (sol) – Dirichlet (sağ), kitabın koşulları', C(h, TL), D(TL), {'sine': [TL, 1.0, -float(mu), float(mu * L)]},
         lambda x, t: TL + decay(mu, t) * np.sin(mu * (L - x))),
        ('Dirichlet (sol) – taşınım (sağ), UZANTI', D(TL), C(h, TL), {'sine': [TL, 1.0, float(mu), 0.0]},
         lambda x, t: TL + decay(mu, t) * np.sin(mu * x)),
    ]


def layer_e():
    alpha, rho, cases = analytic_cases()
    t_end, dt = 0.05, 2.5e-5
    for name, left, right, T0, exact in cases:
        print(f'-- E {name}')
        for p in (1, 2, 3):
            meshes = [2, 4, 8] if p == 3 else [2, 4, 8, 16]
            problems = [problem(1.0, n, p, [alpha] * n, rho, 0.5, dt, int(round(t_end / dt)), T0, left, right, finalOnly=True) for n in meshes]
            core = run_core(problems)
            assert all(same_time(r['times'][-1], t_end, t_end) for r in core), 'çekirdeğin son zamanı istenen zaman değil'
            ref_errors, core_errors, gaps = [], [], []
            for pb, result in zip(problems, core):
                space = Space(pb)
                c_ref = semidiscrete(space, t_end, 'expm')                    # zaman hatası yok: yalnız uzay hatası
                c_core = np.linalg.solve(space.Phi, np.array(result['T'][0]))
                target = lambda x: exact(x, t_end)
                ref_errors.append(space.l2_error(c_ref, target))
                core_errors.append(space.l2_error(c_core, target))
                gaps.append(space.l2_error(c_core - c_ref, lambda x: 0 * x))
            for who, errors in (('scikit-fem + expm', ref_errors), ('çekirdek', core_errors)):
                rate = np.log2(np.array(errors[:-1]) / np.array(errors[1:]))
                check(f'E  P{p} {who}: analitik çözüme L² hatası {errors[-1]:.2e}, uzay mertebesi',
                      ', '.join(f'{r:.3f}' for r in rate), abs(rate[-1] - (p + 1)) <= 0.2, f'son değer {p + 1} ± 0.2')
            share = max(g / e for g, e in zip(gaps, ref_errors))
            check(f'E  P{p} çekirdek − yarı-ayrık referans farkı, uzay hatasının oranı olarak', f'{share:.1e}', share <= 0.01, '0.01')


if __name__ == '__main__':
    print(f'scikit-fem {skfem.__version__} · numpy {np.__version__} · scipy {scipy.__version__}')
    layers_abd()
    layer_c()
    layer_e()
    print(f'\n{passes} OK, {failures} başarısız')
    sys.exit(1 if failures else 0)
