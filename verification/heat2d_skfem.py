#!/usr/bin/env python3
"""Independent Q4 cross-check for the 2D heat module using scikit-fem and NumPy.

This is a cross-implementation check, not independent verification of the weak form: both codes are
given the same book problem. The book's published nodal values provide the separate external target.
"""
from pathlib import Path
import json
import subprocess

import numpy as np
from skfem import MeshQuad, Basis, FacetBasis, ElementQuad1, BilinearForm, LinearForm, asm

ROOT = Path(__file__).resolve().parents[1]

# Neden: the JS solver is invoked as shipped, and only numeric outputs cross the process boundary.
def javascript_result(problem):
    bridge = """
const X=require('./heat2d_core.js'); const p=JSON.parse(require('fs').readFileSync(0,'utf8'));
const r=X.solve(p); console.log(JSON.stringify({T:Array.from(r.frames[r.frames.length-1]),residual:r.selected.residual}));
"""
    proc = subprocess.run(['node', '-e', bridge], cwd=ROOT, input=json.dumps(problem), text=True,
                          capture_output=True, timeout=30)
    if proc.returncode:
        raise RuntimeError(proc.stderr)
    return json.loads(proc.stdout)


# Neden: scikit-fem assembles the bilinear volume and boundary forms on its own Q1 mesh and dof numbering.
def reference(problem):
    mesh = MeshQuad.init_tensor(np.linspace(0, problem['Lx'], problem['nx'] + 1),
                                np.linspace(0, problem['Ly'], problem['ny'] + 1))
    element = ElementQuad1()
    basis = Basis(mesh, element, intorder=4)

    @BilinearForm
    def mass(u, v, w):
        return problem['C'] * u * v

    @BilinearForm
    def conduct(u, v, w):
        return problem['Kxx'] * u.grad[0] * v.grad[0] + problem['Kyy'] * u.grad[1] * v.grad[1]

    M = asm(mass, basis).toarray()
    K = asm(conduct, basis).toarray()
    H, F = np.zeros_like(M), np.zeros(basis.N)
    for side, predicate in (
        ('right', lambda x: np.isclose(x[0], problem['Lx'])),
        ('bottom', lambda x: np.isclose(x[1], 0)),
        ('top', lambda x: np.isclose(x[1], problem['Ly']))
    ):
        bc = problem['boundaries'][side]
        facets = mesh.facets_satisfying(predicate)
        fb = FacetBasis(mesh, element, facets=facets, intorder=4)
        if bc['type'] == 'robin':
            @BilinearForm
            def robin(u, v, w):
                return bc['h'] * u * v

            @LinearForm
            def ambient(v, w):
                return bc['h'] * bc['ambient'] * v

            H += asm(robin, fb).toarray()
            F += asm(ambient, fb)

    fixed = basis.get_dofs(lambda x: np.isclose(x[0], 0)).all()
    free = np.setdiff1d(np.arange(basis.N), fixed)
    fixed_values = np.full(fixed.size, problem['boundaries']['left']['value'], dtype=float)
    A = M + problem['theta'] * problem['dt'] * (K + H)
    B = M - (1 - problem['theta']) * problem['dt'] * (K + H)
    T = np.full(basis.N, problem['T0'], dtype=float)
    T[fixed] = fixed_values
    for _ in range(round(problem['tEnd'] / problem['dt'])):
        rhs = B @ T + problem['dt'] * F
        rhs[free] -= A[np.ix_(free, fixed)] @ fixed_values
        T[free] = np.linalg.solve(A[np.ix_(free, free)], rhs[free])
        T[fixed] = fixed_values
    return mesh.p, T


problem = {
    'Lx': 1, 'Ly': 1, 'nx': 3, 'ny': 2, 'Kxx': 15, 'Kyy': 15, 'C': 1, 'Q': 0, 'T0': 0,
    'dt': 0.01, 'tEnd': 0.21, 'theta': 1,
    'boundaries': {'left': {'type': 'dirichlet', 'value': 1000},
                   'right': {'type': 'robin', 'h': 120, 'ambient': 1500},
                   'bottom': {'type': 'robin', 'h': 120, 'ambient': 1500},
                   'top': {'type': 'robin', 'h': 120, 'ambient': 1500}}
}
js = javascript_result(problem)
points, ref = reference(problem)
mapped = np.array([ref[np.argmin(np.sum((points.T - np.array([x, y])) ** 2, axis=1))]
                   for y in np.linspace(0, 1, 3) for x in np.linspace(0, 1, 4)])
error = float(np.max(np.abs(mapped - np.asarray(js['T']))))
if error > 2e-9 or js['residual'] > 1e-12:
    raise SystemExit(f'FAIL independent scikit-fem Q4 cross-check: nodal error {error:.3e}, residual {js["residual"]:.3e}; JS={np.asarray(js["T"]).round(5)}; REF={mapped.round(5)}')
print(f'PASS scikit-fem independent Q4 assembly/time solve: max nodal difference {error:.3e}; step residual {js["residual"]:.3e}')
