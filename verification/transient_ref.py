"""transient_ref.py — 1B zamana bağlı ısı denklemi için transient_core.js'ten BAĞIMSIZ referans (Faz 1).

Neden bağımsız sayılır: JS tarafının hiçbir fonksiyonu çağrılmaz ve kuruluşu da tekrarlanmaz.
  JS                                          bu dosya
  nodal Lagrange tabanı (ξ ∈ [−1, 1])         Bernstein tabanı (s ∈ [0, 1]); katsayılar düğüm değeri DEĞİLDİR
  Gauss kuadratürü                            kapalı formül ∫₀¹ B_i^p B_j^q ds
  Tⁿ⁺¹ için (3.104) sistemi                   artım δ = cⁿ⁺¹ − cⁿ için sistem
  kayan nokta, LU                             tam kesirli (Fraction) Gauss–Jordan
Dayandığı olgu: Galerkin çözümü sonlu boyutlu uzaya (parçalı P_p, sürekli) bağlıdır, o uzayın seçilen tabanına değil.
Farklı tabanla kurulan iki hesap aynı T_h fonksiyonunu vermelidir; karşılaştırma yalnız düğümlerdeki T_h DEĞERLERİ
üzerindendir. Ortak olan yalnız matematiğin kendisidir: zayıf form, θ-yöntemi (3.104) ve sürekli (C⁰) uzay.

Sınır değerleri ve T₀, iki tarafın da tam olarak hesaplayabilmesi için polinom katsayı listesidir: [c0, c1, ...] → Σ c_k z^k.

BÖLÜM HARİTASI: 1. Bernstein elemanı · 2. montaj · 3. artımlı θ-adımı · 4. özdeğerler (kararlılık)
"""
from fractions import Fraction
from math import comb

import mpmath as mp


def frac(v):
    """Ondalık girdi yazıldığı gibi okunur (0.1 → 1/10), ikili kayan nokta karşılığı olarak değil."""
    return Fraction(str(v))


def poly(coeffs, z):
    return sum((frac(c) * z ** k for k, c in enumerate(coeffs)), Fraction(0))


# ---------- 1. Bernstein elemanı ----------
def bernstein_product(p, i, q, j):
    """∫₀¹ B_i^p B_j^q ds = C(p,i) C(q,j) / (C(p+q, i+j) (p+q+1)); aralık dışı indisli B sıfırdır."""
    if not (0 <= i <= p and 0 <= j <= q):
        return Fraction(0)
    return Fraction(comb(p, i) * comb(q, j), comb(p + q, i + j) * (p + q + 1))


def element_matrices(p, h, alpha):
    """dB_i^p/ds = p (B_{i−1}^{p−1} − B_i^{p−1}); dx = h ds."""
    mass = [[h * bernstein_product(p, i, p, j) for j in range(p + 1)] for i in range(p + 1)]
    stiff = [[alpha / h * p * p * sum(si * sj * bernstein_product(p - 1, a, p - 1, b)
                                      for a, si in ((i - 1, 1), (i, -1)) for b, sj in ((j - 1, 1), (j, -1)))
              for j in range(p + 1)] for i in range(p + 1)]
    return mass, stiff


def node_values_matrix(p):
    """V_ki = B_i^p(k/p): katsayılardan elemanın eşit aralıklı noktalarındaki T_h değerlerine."""
    return [[comb(p, i) * Fraction(k, p) ** i * (1 - Fraction(k, p)) ** (p - i) for i in range(p + 1)] for k in range(p + 1)]


def gauss_jordan(A, b):
    n = len(b)
    rows = [list(A[i]) + [b[i]] for i in range(n)]
    for c in range(n):
        pivot = next(r for r in range(c, n) if rows[r][c] != 0)
        rows[c], rows[pivot] = rows[pivot], rows[c]
        for r in range(n):
            if r != c and rows[r][c] != 0:
                factor = rows[r][c] / rows[c][c]
                rows[r] = [a - factor * v for a, v in zip(rows[r], rows[c])]
    return [rows[i][n] / rows[i][i] for i in range(n)]


# ---------- 2. montaj ----------
def operators(prob):
    """Bernstein tabanında kütle matrisi ve uzay işleci (yayınım + sınır taşınımı). Uç katsayıları uçtaki değerin
    kendisidir (B_0(0) = B_p(1) = 1, diğerleri 0); bu yüzden sınır terimi yalnız uç katsayısına girer."""
    n, p = prob['n'], prob['p']
    h = frac(prob['L']) / n
    size = n * p + 1
    mass = [[Fraction(0)] * size for _ in range(size)]
    oper = [[Fraction(0)] * size for _ in range(size)]
    for e in range(n):
        m, k = element_matrices(p, h, frac(prob['alpha'][e]))
        for i in range(p + 1):
            for j in range(p + 1):
                mass[e * p + i][e * p + j] += m[i][j]
                oper[e * p + i][e * p + j] += k[i][j]
    convection, fixed = {}, {}
    for side, node in (('left', 0), ('right', size - 1)):
        bc = prob[side]
        if bc['type'] == 'convection':
            hbar = frac(bc['h']) / frac(prob['rhoCp'])
            oper[node][node] += hbar
            convection[node] = (hbar, bc['value'])
        elif bc['type'] == 'dirichlet':
            fixed[node] = bc['value']
    free = [i for i in range(size) if i not in fixed]
    return {'mass': mass, 'oper': oper, 'convection': convection, 'fixed': fixed, 'free': free, 'size': size, 'h': h}


# ---------- 3. artımlı θ-adımı ----------
def solve(prob, steps):
    """M δ/Δt + A (cⁿ + θ δ) = θFⁿ⁺¹ + (1−θ)Fⁿ, yalnız serbest test fonksiyonları; Dirichlet katsayısında
    δ = T_b(tⁿ⁺¹) − cⁿ. Dönüş: her zaman düzeyinde global düğümlerdeki T_h değerleri."""
    n, p = prob['n'], prob['p']
    op = operators(prob)
    mass, oper, size, free = op['mass'], op['oper'], op['size'], op['free']
    theta, dt = frac(prob['theta']), frac(prob['dt'])
    V = node_values_matrix(p)
    # T⁰: T_h'nin düğüm değerleri T₀(x_i) olacak Bernstein katsayıları (eleman eleman; uçlar komşuyla aynı çıkar)
    c = [Fraction(0)] * size
    for e in range(n):
        values = [poly(prob['T0'], e * op['h'] + op['h'] * Fraction(k, p)) for k in range(p + 1)]
        for i, v in enumerate(gauss_jordan(V, values)):
            c[e * p + i] = v

    def nodal(coeffs):
        out = [Fraction(0)] * size
        for e in range(n):
            for k in range(p + 1):
                out[e * p + k] = sum(V[k][i] * coeffs[e * p + i] for i in range(p + 1))
        return out

    def load(t):
        F = [Fraction(0)] * size
        for node, (hbar, value) in op['convection'].items():
            F[node] += hbar * poly(value, t)
        return F

    history = [nodal(c)]
    for s in range(steps):
        t0, t1 = s * dt, (s + 1) * dt
        F0, F1 = load(t0), load(t1)
        delta = [Fraction(0)] * size
        for node, value in op['fixed'].items():
            delta[node] = poly(value, t1) - c[node]
        S = [[mass[i][j] + theta * dt * oper[i][j] for j in range(size)] for i in range(size)]
        rhs = [dt * (theta * F1[i] + (1 - theta) * F0[i] - sum(oper[i][j] * c[j] for j in range(size)))
               - sum(S[i][d] * delta[d] for d in op['fixed']) for i in free]
        if free:
            for i, v in zip(free, gauss_jordan([[S[i][j] for j in free] for i in free], rhs)):
                delta[i] = v
        c = [a + d for a, d in zip(c, delta)]
        history.append(nodal(c))
    return history


# ---------- 4. özdeğerler ----------
def largest_eigenvalue(prob, digits=40):
    """Serbest katsayılarda A v = λ M v'nin en büyük özdeğeri: M = L Lᵀ ile L⁻¹ A L⁻ᵀ simetrik problemine indirilip
    mpmath'in simetrik özdeğer çözücüsüyle (40 basamak) hesaplanır. Özdeğerler tabandan bağımsızdır."""
    op = operators(prob)
    free = op['free']
    with mp.workdps(digits):
        to_mp = lambda S: mp.matrix([[mp.mpf(S[i][j].numerator) / S[i][j].denominator for j in free] for i in free])
        M, A = to_mp(op['mass']), to_mp(op['oper'])
        inv = mp.inverse(mp.cholesky(M))
        reduced = inv * A * inv.T
        reduced = (reduced + reduced.T) / 2
        values = mp.eigsy(reduced, eigvals_only=True)
        return float(max(values))
