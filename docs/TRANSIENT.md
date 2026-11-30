# Time Dependent module: 1D transient heat equation

**Status:** a verified starting core for the 1D transient heat equation, with a visual interface. It does not validate
transient finite elements in general: only the equation, elements and conditions listed under *Supported scope* are
covered. The static solver does not load any of these files.

## Interface

Start `python3 server.py` and open <http://localhost:8000/transient.html> (also linked from the main page). The page
starts empty. Enter α (one value, or one per element), L, the mesh, T(x, 0), a condition at each end (values may depend
on t), θ, Δt and the final time, then run the simulation.

Stages: problem · domain and conditions · mesh · basis functions · approximation · spatial system · time scheme ·
evolution · space–time surface · analysis · error.

What the figures show:

- **Time:** every frame is a time level computed by the solver. Playback may skip levels in long runs; the slider and
  the step buttons reach every level. Nothing is interpolated in time.
- **Space:** dots are nodal values; curves between nodes are T_h = Σ N_j T_j.
- **Space–time surface:** rows are computed levels (at most 121, first and last included; the page states when levels
  are left out). Facets between rows are a linear fill for display. The red section is exactly the selected level.
- Errors are reported only in the **error** stage, on request (see *Error analysis and convergence*).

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

## Error analysis and convergence

Computed by `transient_error.js` at the final time (and, for the error history, at up to 81 time levels). The solver is
not changed; it is only run again with other meshes and time steps.

### Two kinds of reference

| Kind | What it is | What the difference means |
|---|---|---|
| exact | a closed form T(x, t) typed by the user (optional field) | **true error**, after the expression has passed the checks below |
| reference | a refined solution **of the same solver** | an **estimate** of the discretisation error. A mistake shared by both, in the problem entered or in the solver, cannot be seen |

**Checks on an exact solution.** At sample points: the initial condition and Dirichlet values (closed forms, so only
rounding is allowed: 1e-9 × scale); the equation and derivative boundary conditions with fourth-order finite
differences, whose allowance comes from their own uncertainty (twice the change between steps δ and 2δ, plus
64 ε·max|T|/δ^k rounding). This is numerical evidence, not a proof, and a change smaller than the allowance cannot be
detected. A rejected expression is not used, and the page says why. **No exact solution is accepted for piecewise α**:
a single expression cannot represent the interface conditions.

### Norms

With e the difference between the two functions:

- L²: (∫ e² dx)^½; H¹ **seminorm**: (∫ (∂e/∂x)² dx)^½. Both are integrated element by element, never from nodal values.
- Difference of two finite element solutions: the reference mesh is a nested refinement, so e is a polynomial on every
  reference element and five-point Gauss quadrature is exact.
- Difference from an exact solution: eight-point Gauss; the change against twelve points is monitored. ∂T/∂x of the
  exact solution is a fourth-order finite difference whose uncertainty enters the H¹ reliability check.
- Maximum: largest value at 41 points per element, so a **lower estimate** of the true maximum.
- Nodal: largest difference at the nodes of the coarse mesh. No convergence order is claimed for it (nodal values can
  be much more accurate than the function between them).

### Separating time and space

With u the exact solution, u_h(t) the semi-discrete solution (exact in time) and u_hΔt the computed one:
u_hΔt − u = (u_hΔt − u_h) + (u_h − u).

- **Time part:** u_hΔt minus the solution **on the same mesh** with up to 64 times as many Crank–Nicolson steps. The
  spatial error is common to both and cancels. It is an estimate because u_h is itself computed.
- **Space part:** that time-refined solution minus the exact solution, or minus a nested reference with
  n_ref = n·⌊64/n⌋ elements, P3, and the same time steps.

The two **functions** add up to the total error; their **norms do not**. Only ‖total‖ ≤ ‖time‖ + ‖space‖ holds. The
parts can have opposite signs: for backward Euler on a coarse mesh the total error can grow while Δt is refined, as it
approaches the spatial error (this case is tested).

### How reference accuracy is judged

Each reference is compared with a coarser one (half the time steps, or half the elements). That difference, or the sum
of the two differences when both mesh and time step enter (plus, for H¹ against an exact solution, the uncertainty of its
numerical derivative), is the **estimated** uncertainty η. It is not a proven upper bound on the error of the reference.
A value m is marked reliable only if **η ≤ 2 % of m**. This is an **acceptance criterion**, not a guarantee that m is
within 2 % of the true error.

What the triangle inequality gives: let v be the computed function, w the numerical reference and w\* the solution that
w stands in for. With m = ‖v − w‖, the wanted value τ = ‖v − w\*‖ and the reference error δ = ‖w − w\*‖,

    |m − τ| ≤ δ.

The bound involves δ, which is unknown, not η. **Only if δ ≤ η also holds** does an accepted value satisfy
|m − τ| ≤ 0.02 m, that is 0.98 m ≤ τ ≤ 1.02 m; for two such values, with h or Δt halved, the observed order then
differs from the order of the true errors by at most log₂(1.02/0.98) ≈ 0.06. The code does not establish δ ≤ η. For a
single difference ‖w − w_c‖ with a coarser reference w_c it would follow if the error of w_c were at least twice δ,
because ‖w − w_c‖ ≥ ‖w_c − w\*‖ − δ. Such a reduction is expected in the asymptotic convergence range, which is assumed
here and not proven. (For the maximum, these inequalities refer to maxima over the same sample points.)

The agreement within 2 % that `tests_transient_error.js` observes between reference-based values and true errors is a
result for the tested problems only.

Values that fail the criterion are marked † and excluded from rates. Differences below 1e-11 × solution scale
(accumulated rounding; divided by h for H¹) are marked r. If no rate can be formed, "—" is shown.

### Convergence studies

| | Spatial (h) | Temporal (Δt) |
|---|---|---|
| Fixed | degree p; time advanced with 2000 Crank–Nicolson steps (with an exact solution raised to 8000 or 20 000 if the time uncertainty requires it) | your mesh and θ |
| Refined | n = 2, 4, 8, 16 (piecewise α: your mesh and its doublings, up to 16, or 64 with an exact solution) | Δt, Δt/2, Δt/4, starting from at most 312 steps |
| Compared with | exact solution, or nested P3 reference | same mesh, 64 times finer Crank–Nicolson |
| Check | time uncertainty measured on the finest mesh and applied to all meshes | reference uncertainty measured |
| Theory | p + 1 in L² and maximum, p in H¹ | 2 for θ = ½, 1 otherwise |

The observed order is r = log(e₁/e₂)/log(s₁/s₂) for consecutive values. The page prints it next to the theoretical
order and does not issue a pass or fail verdict. "Settled" (the last two rates within 0.1) is a heuristic that only
changes the wording. A time level with Δt above the stability limit (θ < ½) is marked unstable.

**Assumptions.** The theoretical orders need a solution that is smooth up to t = 0, uniform meshes with jumps of α at
element ends, and, for time, Δt small enough to be in the asymptotic range (Δt·λ_max is listed). Only the agreement of
T₀ with Dirichlet values is checked; if they disagree, **no theoretical order is claimed**. Smoothness itself is not
checked.

### When something is not available

| Situation | Result |
|---|---|
| no exact solution and n > 16 | no spatial or total error for your run (the reference cannot be 4 times finer within 64 elements); the time part is still computed |
| more than 5000 time steps | no time reference for your run (20 000-step limit) |
| piecewise α with too few admissible meshes | no spatial study |
| exact solution inside the finite element space | errors at rounding level, no rate |

## Teaching layer in the error stage

Nothing here is a new numerical method; the solver is only run again. Additions to the error stage:

| Section | Content | Mathematics |
|---|---|---|
| Where does the error come from? | total, time and space error as functions of x; table of squared norms with the cross term | e = e_t + e_s, ‖e‖² = ‖e_t‖² + ‖e_s‖² + 2 (e_t, e_s) |
| Rate explorer | observed order between any two accepted levels of either study | r = ln(e₁/e₂)/ln(s₁/s₂) |
| Refine one thing at a time | total error on meshes of 2–16 elements × 3 time steps, with the time part of each cell and the space part of each mesh | \| ‖e‖ − ‖e_s‖ \| ≤ ‖e_t‖ and \| ‖e‖ − ‖e_t‖ \| ≤ ‖e_s‖ |
| Reading these results | notes as *observation / possible explanations / how to test* (`transient_notes.js`) | — |
| How reference-based estimates work, Try it | short explanation and three suggested experiments | see *How reference accuracy is judged* |

**Decomposition.** e_t = u_hΔt − ũ_h and e_s = ũ_h − u (or ũ_h − w), where ũ_h is the time-refined solution on the same
mesh. The identity for the functions is exact for any ũ_h; reading the parts as time and space error assumes
ũ_h ≈ u_h. The split is a choice: separating the error at fixed Δt first would give other parts. The norm identity holds
for L² and the H¹ seminorm, which come from inner products, not for the maximum norm. The total, each part and the
inner product (e_t, e_s) are integrated separately; the cross term is not obtained from the three norms. The section is
shown only when all three parts exist and pass the reference criterion; otherwise the page states why. With a numerical
reference all three are estimates.

**Exploration.** Rows share a mesh, columns a Δt (your Δt, halved twice, starting from at most 312 steps). Every value is
judged by the same acceptance criterion; unstable cells (θ < ½) get no error. Along a row the total approaches the space
part of that mesh as the time part becomes small, not necessarily monotonically.

**Notes.** A note is triggered only by something already in the report: a rejected exact solution, disagreeing data, an
unstable step, flagged or rounding-level values, no or unsettled observed order, an observed order more than 0.2 from
the theoretical one, or a negative cross term. The 0.2 and the 0.1 for "settled" are **display heuristics**, not tests
of correctness. Stiffness is offered as a possible explanation only for θ = ½ with Δt·λ_max > 1. The absence of notes
does not show that a solution is correct.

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

```bash
python3 verification/transient_skfem.py
```

```bash
node tests_transient_error.js
```

```bash
node tests_transient_teaching.js
```

`verification/transient_skfem.py` needs the verification-only packages (`python3 -m pip install -r verification/requirements-verify.txt`:
scikit-fem 11.0.0, with NumPy and SciPy). The application does not need them. The script fails, it does not skip, when
they are missing.

Each of these commands is a step of the CI workflow (`.github/workflows/ci.yml`), which is configured to run on pull
requests and on pushes to `main`, with Python 3.9 and 3.12.

`tests_transient_teaching.js` checks the decomposition identity pointwise and the cross term with a second quadrature
written in the test, when the decomposition is hidden, the exploration cells against single runs and the two triangle
inequalities, two-level orders, and when each note is and is not triggered. A list of forbidden phrases guards the note
wording; it cannot show that the explanations are right.

`tests_transient_error.js` checks the norms against interpolation errors integrated by hand, the acceptance and
rejection of exact solutions, spatial and temporal orders (also that reference-based values marked reliable agree with
the true errors within 2 % in the tested cases), the labelling, and the cases in which no value or rate should be
produced. It tests `transient_error.js` only, not how the page displays the results.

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
analytical checks cover it. Both were also written in the same development process, which is why a third-party library
is used as well.

### Verification against scikit-fem and SciPy

`verification/transient_skfem.py` assembles the problem with scikit-fem (its own elements, quadrature and boundary
integrals) and runs the core unchanged through `node`.

**Basis and ordering.** scikit-fem orders its unknowns differently, and for P3 its interior functions are hierarchical,
so their coefficients are not nodal values. With Φ[J, m] = ψ_m(x_J), built from the element's own basis functions,
T = Φc, M_nodal = Φ⁻ᵀMΦ⁻¹ and F_nodal = Φ⁻ᵀF. Matrices are compared only after this transformation. Time integration
runs on scikit-fem's own coefficients. At a fixed end the vertex coefficient equals the boundary value (the script
checks this) and is eliminated with scikit-fem's `condense`.

| Layer | Compared | Independence | Pass criterion |
|---|---|---|---|
| A | time grid; M, K, H, F(t); ∫T_h dx for an insulated rod | assembly by scikit-fem | max difference / largest entry ≤ 100 ε κ(Φ)² |
| B | nodal values at every time level (6 cases) | scikit-fem matrices and Dirichlet elimination. **The θ loop is written in the script**, so the formula itself is not tested here | max\|ΔT\| / max(1, \|T\|) ≤ 100 ε κ(S) κ(Φ) N, S = M + θΔtA on the free unknowns |
| C | order of the core's time error (3 cases, θ = 1, ½, 0) | semi-discrete system solved without the θ formula: matrix exponential for constant data, Radau for time-dependent data | orders 1, 2, 1 within ±0.1, starting at Δt λ_max ≤ 1; measured reference error at least 100 times below the smallest θ error |
| D | λ_max | `scipy.linalg.eigh` on scikit-fem matrices | relative difference ≤ 1e-13 + 100 ε κ(M) |
| E | L² error against three closed-form solutions, P1–P3 | exact solutions; the error is integrated by scikit-fem; scikit-fem with the matrix exponential is measured the same way | order p+1 within ±0.2 on the finest pair; time error of the core below 1 % of the spatial error |

**Why these tolerances.** In A and B both sides are exact in exact arithmetic (the quadrature is exact for these
polynomial integrands, and both run the same linear recursion), so only rounding remains. It is amplified by the
condition number of the basis change and, per time step, of the step matrix. The 1e-13 in D is the stopping width of
the core's bisection. The factor 100 is a heuristic allowance for the unknown constant in these rounding bounds; every
bound is also required to be at most 1e-8, so that a large condition number cannot make a check vacuous. The script
prints each measured value next to its bound. C and E use the asymptotic orders of the θ-method (O(Δt), or O(Δt²) for
θ = ½) and of degree-p elements for smooth solutions (O(h^{p+1}) in L²).

**Agreement is not correctness.** In a one-off sensitivity run on copies of the files (not part of CI), the same error
was planted in both the core and the scikit-fem model. With the mass matrix scaled by 1.02 on both sides, layers A to D
passed and only the analytical layer E failed.

**Not verified by this script:**

- The weak form itself: scikit-fem is given the form written by us. Layer E and the textbook benchmark test it.
- The θ formula in B (shared by construction); C tests the order of the result without using it.
- The sign choice for convection at the right end: A–D only confirm that two implementations agree; E tests it with a
  mirrored analytical mode.
- Time accuracy with initial data that disagree with a Dirichlet value (trajectory only, layer B).
- Uniform meshes only, α constant per element; no source term; no equation other than this heat equation.

## Files

| File | Role |
|---|---|
| `transient_core.js` | numerical core, no DOM; receives shape functions, quadrature and LU from the CORE block of `index.html` |
| `transient_data.js` | data for the figures, no DOM: input parsing, curves, surface vertices, step system |
| `transient.html`, `transient_ui.js` | page, UI state, SVG figures, playback |
| `transient3d.js` | space–time surface (Three.js 0.160.0, loaded only for that stage) |
| `transient_error.js`, `tests_transient_error.js` | error norms, convergence studies, decomposition and exploration, and tests |
| `transient_notes.js`, `tests_transient_teaching.js` | interpretation notes; tests of the teaching layer |
| `verification/transient_ref.py` | independent reference |
| `verification/transient_skfem.py` | verification against scikit-fem and SciPy |
| `tests_transient.js`, `tests_transient.py`, `tests_transient_ui.js` | tests, run in CI |
| `docs/TRANSIENT.md` | this page |
