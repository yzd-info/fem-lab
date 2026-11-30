# Time Dependent module: 1D transient heat equation

**Status:** a verified starting core for the 1D transient heat equation, with a visual interface. It does not validate
transient finite elements in general: only the equation, elements and conditions listed under *Supported scope* are
covered. The static solver does not load any of these files.

## Interface

Start `python3 server.py` and open <http://localhost:8000/transient.html> (also linked from the main page). The page
starts empty. Enter α (one value, or one per element), L, the mesh, T(x, 0), a condition at each end (values may depend
on t), θ, Δt and the final time, then run the simulation.

Stages: problem · domain and conditions · mesh · basis functions · approximation · spatial system · time scheme ·
evolution · space–time surface · analysis.

What the figures show:

- **Time:** every frame is a time level computed by the solver. Playback may skip levels in long runs; the slider and
  the step buttons reach every level. Nothing is interpolated in time.
- **Space:** dots are nodal values; curves between nodes are T_h = Σ N_j T_j.
- **Space–time surface:** rows are computed levels (at most 121, first and last included; the page states when levels
  are left out). Facets between rows are a linear fill for display. The red section is exactly the selected level.
- No reference solution is attached, so **no error is reported**.

The figures are not evidence that the solution is correct; that evidence is in *Verification* below.

Reference: [1] D. W. Pepper and J. C. Heinrich, *The Finite Element Method: Basic Concepts and Applications with
MATLAB®, MAPLE, and COMSOL*, 3rd ed., CRC Press, 2017, Section 3.6 (pp. 77–86) and (3.109)–(3.115) (pp. 91–93).
Equation numbers below are the book's.

## Formulation

| Step | Expression | Source |
|---|---|---|
| Strong form | ∂T/∂t − α ∂²T/∂x² = 0 | (3.91) |
| Convection at x = 0 | −K ∂T/∂x + h (T − T∞) = 0 | (3.92) |
| Fixed temperature | T(L, t) = T_L | (3.93) |
| Initial condition | T(x, 0) = T₀(x) | (3.94) |
| Approximation, Galerkin weights | T ≈ Σ N_j(x) T_j(t), W_i = N_i | (3.95)–(3.96), (3.99) |
| Semi-discrete system | M Ṫ + (K + H) T = F(t) | (3.101); matrix form (3.109)–(3.113) |
| θ-method | [M + θΔt(K+H)] Tⁿ⁺¹ = [M − (1−θ)Δt(K+H)] Tⁿ + Δt [θFⁿ⁺¹ + (1−θ)Fⁿ] | (3.104), (3.114) |

M_ij = ∫ N_i N_j dx, K_ij = ∫ α N_i′ N_j′ dx. The convection end adds h̄ = h/(ρc_p) to the diagonal entry of H and
h̄ T∞ to F (3.105). Splitting the boundary term into H and F is a rearrangement of (3.104)–(3.105).

The notation is the book's. **α is the thermal diffusivity here;** in the static solver α is the coefficient in (αu′)′.

For θ = 0 the left-hand side is still the consistent mass matrix, so the step is not fully explicit (footnote, p. 82).
Mass lumping is not implemented.

### Dirichlet ends

The book replaces the row of a fixed node by an identity row (3.108). The core reports the system in that form, but
solves the equivalent system for the free unknowns, so that the pivot scale does not depend on Δt.

If T₀ differs from T_b(0) at a fixed end, the data are not altered: T⁰ = T₀, T_b applies for t > 0, and a warning is
returned.

### Beyond the textbook

These are extensions made for this module, not statements from [1].

| Extension | How it is checked |
|---|---|
| Convection at the right end: −K ∂T/∂n = h (T − T∞), n the outward normal | exact polynomial solutions, mirrored analytical mode, independent reference |
| Time-dependent T∞(t) and T_b(t); θ-weighted load, T_b taken at tⁿ⁺¹ | exact polynomial solutions (all θ), independent reference. The book allows the notation (p. 78) but works no such example |
| Insulated end (h = 0) | conservation of ∫T_h dx |
| P2 and P3 in time-dependent problems (Example 3.6 is linear) | convergence rates, independent reference |
| Critical time step | see below |

## Stability

For this linear problem with constant coefficients, symmetric positive definite M and symmetric positive
semidefinite K + H, each mode (K+H) v = λ M v is multiplied per step by

    g = (1 − (1−θ) Δt λ) / (1 + θ Δt λ).

For θ ≥ ½, |g| ≤ 1 for every Δt. For θ < ½, |g| ≤ 1 for all modes exactly when Δt ≤ Δt_cr = 2 / ((1−2θ) λ_max).
λ_max is computed on the free unknowns by bisection with a Cholesky positive-definiteness test.

Stability does not imply accuracy or freedom from oscillation: modes with −1 < g < 0 alternate in sign while decaying.
No discrete maximum principle is claimed, so overshoots can occur, for example for a small Δt with the consistent mass
matrix or for θ = ½ with a large Δt.

**Test problem** (`tests_transient.js`, section 7): α = 1 on (0, 1), T = 0 at both ends, 8 equal linear elements,
consistent mass. The eigenpairs have the closed form v_k(j) = sin(kπjh), λ_k = (6α/h²)(1 − cos kπh)/(2 + cos kπh).
Starting from v₇ at θ = 0 and 0.25 with Δt = 0.95 and 1.05 Δt_cr, the computed Tᵐ is compared with gᵐ v₇ at every step.
With general initial data the coefficient of the unstable mode is compared with gᵐ c₀, and below the limit
‖T_h‖ in L² must not increase.

## Supported scope

- One scalar unknown, 1D, uniform mesh, 1–64 elements, **P1–P3**. P4 is rejected: it has not been verified in time.
- α > 0, constant in each element. No source term.
- Boundary types: `dirichlet`, `convection`, `insulated`. A prescribed non-zero flux is not implemented.
- Constant Δt, 0 ≤ θ ≤ 1, final time an integer multiple of Δt, at most 20 000 steps.
- Dense matrices. All time levels are kept in memory.

Invalid input raises an error; nothing is silently adjusted.

## Verification

Run from the repository root:

```bash
node tests_transient.js
```

```bash
python3 tests_transient.py
```

```bash
node tests_transient_ui.js
```

`tests_transient_ui.js` checks that the data drawn on the page corresponds to the solver output (mesh, nodes, time
levels, interpolation, boundary values, surface vertices, displayed step system). The drawing code itself has no
automated browser test.

| Evidence | What is compared | Independent of the core because |
|---|---|---|
| Textbook benchmark | Example 3.6: (3.107), the ×120 system on p. 85, T₁ = 62.157, T₂ = 43.086, MAPLE output on p. 86 | numbers printed in the book |
| Hand matrices | (3.73), (3.74), Example 3.3, P2/P3 mass matrices | written out in the test |
| Analytical modes | L² convergence, space (≈ p + 1) and time (θ = 1: ≈ 1, θ = ½: ≈ 2, θ = 0: ≈ 1) | closed-form solutions; for θ = 0 the reference is a fine-step solution on the same mesh (not independent; order check only) |
| Exact polynomial solutions | (x+1)² + 2αt, (x+1)³ + 6αt(x+1), linear steady state; machine precision for every θ | closed form, including time-dependent boundary data |
| Piecewise α | steady limit against series resistances | closed form |
| Second discretisation | `verification/transient_ref.py`: nodal values at every time level and λ_max | Bernstein basis, closed-form integrals, increment form of the θ-step, exact rational arithmetic; eigenvalues by `mpmath` |

The reference and the core share only the mathematics: the weak form, the θ-method and the continuous piecewise
polynomial space. An error in that shared formulation would not be detected by their comparison; the textbook and
analytical checks cover it.

## Files

| File | Role |
|---|---|
| `transient_core.js` | numerical core, no DOM; receives shape functions, quadrature and LU from the CORE block of `index.html` |
| `transient_data.js` | data for the figures, no DOM: input parsing, curves, surface vertices, step system |
| `transient.html`, `transient_ui.js` | page, UI state, SVG figures, playback |
| `transient3d.js` | space–time surface (Three.js 0.160.0, loaded only for that stage) |
| `verification/transient_ref.py` | independent reference |
| `tests_transient.js`, `tests_transient.py`, `tests_transient_ui.js` | tests (not yet part of the CI workflow) |
| `docs/TRANSIENT.md` | this page |
