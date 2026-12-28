# Time Dependent module: 1D transient heat conduction

Linear transient heat conduction in one space dimension, solved by Galerkin finite elements and the θ-method, with a
staged interface, heat balance, error analysis, comparisons and a written solution sheet. It covers this problem class
only (see *Supported scope*); it is not a general transient finite element solver. The static solver does not load any
of these files.

## Interface

Start `python3 server.py` and open <http://localhost:8000/transient.html> (also linked from the main page). The page
starts empty; the whole problem is defined in the left panel.

### Defining a problem

| Control | What it does | Reaches the solver as |
|---|---|---|
| model | materials k, ρ, c_p, or the textbook diffusivity α | `layers` or `alpha` |
| length L | the rod is 0 ≤ x ≤ L | `L` |
| material layers: **+ Add material layer**, *remove* (up to 8) | one box set per layer; one layer is a single material | `layers[i]` |
| thickness | for every layer but the last; the last fills the rest of the rod, and each layer's x-range is shown | `layers[i].to` (cumulative) |
| k(x), ρ(x), c_p(x) | per layer; numbers or expressions of x | `layers[i].k`, `.rho`, `.cp` |
| α, ρc_p (diffusivity model) | one α or n values; ρc_p appears when Q, a flux or convection is used | `alpha`, `rhoCp` |
| Q(x, t) | heat source in the whole rod; empty: none | `source` |
| own Q (in a layer box, with two or more layers) | **replaces** Q(x, t) inside that layer | `source` |
| elements n (number box or slider) | 1–64 equal elements | `n` |
| degree p | P1–P4 | `p` |
| T(x, 0) | initial temperature, number or expression of x | `T0` |
| x = 0 and x = L: type | chosen independently: prescribed temperature, heat flux in, convection, insulated | `left.type`, `right.type` |
| T(t), q(t) in, T∞(t) | value for that type; may depend on t | `left.value`, `right.value` |
| h | convection coefficient, a constant ≥ 0 | `left.h`, `right.h` |
| scheme, θ | backward Euler, Crank–Nicolson, forward Euler, or any θ in [0, 1] | `theta` |
| time step Δt, duration | the duration must be a multiple of Δt (at most 20 000 steps) | `dt`, `tEnd` |
| exact solution (optional) | used only by the error analysis and the solution sheet, after checks | not part of the solved problem |

**Your problem** (above *Run*, pinned there on wide screens) updates while you type. It draws the rod with its layers,
element ends and end conditions, and either states what is still missing, naming and outlining the box, or says the
problem is ready, with the number of nodes, unknowns, h, the number of time steps and, for θ < ½, the stability limit.
A layer boundary inside an element is drawn dashed; once the rest of the problem is complete, buttons offer element
counts that fit. It also warns about a step above the stability limit and about initial data that disagree with a
prescribed temperature. It uses the solver's own checks; time-dependent values are sampled only at t = 0, half and the
end of the duration, so a singularity in between appears only when the run is made.

**Path of the values:** boxes → `readForm()` (`transient_ui.js`) → `canonicalForm()` and `buildProblem()`
(`transient_data.js`; layer rows become interface positions and one expression per layer) → `solver.solve(pb)`. The
form of the run, not the current boxes, is sent to `/api/sheet`, where `transient_sheet.define_problem` reads it again
independently. After any change the results are marked as belonging to the previous problem and the sheet button is
disabled until the next run. Inputs are not saved when the page is reloaded.

| Stage | Shows |
|---|---|
| Problem, Domain, Mesh, Basis, Approximation | the equation with your data and the sign convention, boundary and initial data, nodes and connectivity, N_j, T_h = Σ N_j T_j |
| Space system | weak form with the boundary terms, element and assembled M, K, H, F(t), quadrature check |
| Time scheme | θ-method and the linear system of the selected step |
| Evolution | computed time levels and the history of a node |
| Space–time | 3D surface T_h(x, t): preset views (3D, T over x, T over t, x–t map), selected time level and node history, click to read a value, colour scale |
| Analysis | nodal extrema, stability limit, warnings |
| Heat balance | stored energy, source and boundary heat rates, flux profile −k ∂T_h/∂x, consistent and direct end fluxes, balance residual, steady state for the final data |
| Explore | final-time curves and heat totals with one setting changed: p, n, Δt, θ, k, ρc_p, Q, h |
| Error | error norms, convergence studies, decomposition (below) |
| Solution sheet | written derivation for this run, cross-check against the browser, `.tex` and PDF download |

What the figures show:

- **Time:** every frame is a time level computed by the solver. Playback may skip levels in long runs; the slider and
  the step buttons reach every level. Nothing is interpolated in time.
- **Space:** dots are nodal values; curves between nodes are T_h = Σ N_j T_j.
- **Space–time surface:** rows are computed levels (at most 121, first and last included; the page states when levels
  are left out). Facets between rows are a linear fill for display. A clicked point selects the nearest computed level.
- Accuracy is measured only in the **error** stage, on request. A difference between two runs in *Explore* is not an
  error measurement.

The figures are not evidence that the solution is correct; that evidence is in *Verification* below.

References: [1] D. W. Pepper and J. C. Heinrich, *The Finite Element Method: Basic Concepts and Applications with
MATLAB®, MAPLE, and COMSOL*, 3rd ed., CRC Press, 2017, Section 3.6 (pp. 77–86) and (3.109)–(3.115) (pp. 91–93);
equation numbers below are the book's. [2] M. G. Larson and F. Bengzon, *The Finite Element Method: Theory,
Implementation, and Applications*, Springer, Section 2.3 (variable coefficients, Robin conditions) and Chapter 5
(heat equation).

## Formulation

Two ways to enter the same kind of problem:

| Model | Equation | Material data |
|---|---|---|
| materials | ρ(x) c_p(x) ∂T/∂t = ∂/∂x(k(x) ∂T/∂x) + Q(x, t) | k, ρ, c_p: expressions of x, one material or layers |
| diffusivity (textbook, [1]) | ∂T/∂t = ∂/∂x(α ∂T/∂x) + Q(x, t)/(ρc_p) | α constant in each element; one ρc_p |

The second is the first divided by a **constant** ρc_p (α = k/(ρc_p)). Q, q and h are always entered with their
physical values; the diffusivity model divides them by ρc_p. With different α in different elements the interface
condition of this form is continuity of α ∂T/∂x, which is the physical heat flux only if ρc_p is the same everywhere;
use the materials model otherwise. **α is the thermal diffusivity here;** in the static solver α is the coefficient in
(αu′)′.

### Sign convention (code, page and sheet)

n is the outward normal (−1 at x = 0, +1 at x = L). The heat flux vector is −k ∂T/∂x. **q = k ∂T/∂n is the heat flux
into the rod**; positive q heats it. Fluxes in the balance are "into the rod"; the flux profile −k ∂T/∂x is positive in
the +x direction.

| Condition | Meaning | In the discrete system |
|---|---|---|
| prescribed temperature | T = g(t) | node eliminated; value taken at tⁿ⁺¹ |
| heat flux in (Neumann) | k ∂T/∂n = q(t) | F_b += q |
| convection (Robin) | −k ∂T/∂n = h (T − T∞(t)), h ≥ 0 | H_bb += h, F_b += h T∞ |
| insulated | k ∂T/∂n = 0 | nothing (same as q = 0 or h = 0, tested bit for bit) |

A general Robin condition k ∂T/∂n + h T = r(t) with h > 0 is the convection condition with T∞ = r/h. All nine pairs of
prescribed temperature, flux and Robin conditions at the two ends are tested, with time-dependent data.

### Weak form and discrete system

    ∫ ρc_p v ∂T/∂t dx + ∫ k v′ ∂T/∂x dx = ∫ v Q dx + Σ_ends v k ∂T/∂n

With T ≈ Σ N_j(x) T_j(t) and v = N_i: M Ṫ + (K + H) T = F(t), where M_ij = ∫ ρc_p N_i N_j, K_ij = ∫ k N_i′ N_j′ and
F_i = ∫ N_i Q plus the boundary terms of the table ((3.101), (3.109)–(3.113); source vector (3.112)). Time:

    [M + θΔt(K+H)] Tⁿ⁺¹ = [M − (1−θ)Δt(K+H)] Tⁿ + Δt [θFⁿ⁺¹ + (1−θ)Fⁿ]      (3.104), (3.114)

For θ = 0 the left-hand side is still the consistent mass matrix, so the step is not fully explicit (footnote, p. 82).
Mass lumping is not implemented. The initial state is the nodal interpolation T_j⁰ = T₀(x_j). If T₀ differs from g(0)
at a prescribed end, the data are not altered: T⁰ = T₀, g applies from the first step, and a warning is returned.

The book replaces the row of a fixed node by an identity row (3.108). The core reports the system in that form but
solves the equivalent system for the free unknowns. That matrix is symmetric positive definite for every accepted input,
so a banded Cholesky factorization is used; if it fails in floating point the run stops with an error.

### Both ends without a prescribed temperature

With flux or insulated conditions at both ends, **the time dependent problem is not singular**: M is positive definite,
so M + θΔt K is invertible and the initial condition fixes the temperature level. No artificial Dirichlet value or
mean-value constraint is added. Only the separate *steady* problem K T = F is singular. The heat balance stage treats it
separately, for the data frozen at the final time: if the net heat input is not zero there is no steady state; if it is
zero, steady states differ by a constant and the stored energy of the computed solution selects the one shown.

### Material layers and interfaces

Each layer has a thickness (the last one takes the rest of the rod), k, ρ, c_p and optionally its own Q. Internally the
layers become interface positions and one expression per layer. **An interface must be an element end**; otherwise the input is rejected and the compatible element counts are
listed. Each element therefore integrates one material; the element's layer is chosen by its midpoint. T is continuous
by the shared node and flux continuity is the natural condition of the weak form; the flux of the finite element
solution jumps at element ends and becomes continuous with refinement (exactly continuous in special cases such as
piecewise linear steady states). Properties may not depend on temperature or time.

### Input validation and quadrature

k, ρ and c_p must each be positive and finite: they are sampled at nine points per element and checked again at the
quadrature points (ρ and c_p separately, so two negative values cannot pass as a positive product). Sampling is not a
proof for every x. Non-finite source, boundary or initial values stop the run.

Constant coefficients use p + 1 Gauss points (exact). Variable coefficients and the source use p + 4. After assembly
the element matrices and the source load are recomputed with more points; a relative change above 1e-8 produces a
quadrature warning, typically a kink or jump inside an element. The change is an estimate of the quadrature error, not
a bound.

### Heat balance and boundary fluxes

E = 1ᵀM T = ∫ ρc_p T_h dx (diffusivity model: ∫ T_h dx). For each step the core records the θ-weighted source and the
heat entering at each end. At a convective end this is h (T∞ − T_b) (see below); at a flux end the given q; at a prescribed
temperature the **consistent flux**, the residual of the equation of that node:

    q_b = [ M (Tⁿ⁺¹ − Tⁿ)/Δt + (K + H) T_θ − F_θ ]_b

Because the rows of K sum to zero, Eⁿ⁺¹ − Eⁿ = Δt (source + q_0 + q_L) holds to rounding. The reported residual is an
**algebraic consistency check**; with a prescribed temperature its end flux is defined by that very equation. It says
nothing about the discretisation error. The direct flux k ∂T_h/∂n converges like O(h^p); in the tests the consistent
flux is more accurate.

**Convective end: two forms of the same flux.** A convective end is a free node, so its discrete equation holds:

    h (T∞ − T_b) = [ M (Tⁿ⁺¹ − Tⁿ)/Δt + K T_θ ]_b − F_Q,b          (F_Q: source load only)

The two sides are identical in exact arithmetic. In floating point they fail in different places. The left side
subtracts two nearly equal numbers and multiplies by h: for large h the stored temperature does not carry T∞ − T_b any
more (before this was changed, h = 10¹⁸ could report −1024 where the flux is 3, while the temperatures were right).
The right side does not contain h, but it cancels when k or M/Δt is large and h is moderate. For each step and end, the
browser core and the solution sheet (separate implementations) use the side whose summed term magnitudes are smaller,
which is a first-order estimate of its rounding error, not a proven bound. There is no tuned threshold. The source load
is kept separately; recovering it as F − h T∞ would cancel again. Temperatures are not affected. When the right side is
used, the energy balance is an identity at that node, as at a prescribed temperature, and no longer checks it
independently.

*Verified* (`tests_transient_physics.js`, `tests_transient_sheet.py`): against an 80-digit solution of the same discrete
system (P2, four elements, θ = 1 and ½, h = 10⁻³ to 10²²) the end heat totals of both implementations agree to a
relative 1e-9 or better; for h = 10¹⁴ to 10³⁰ every step agrees with the consistent flux of the Dirichlet problem
T = T∞ (cases with P1–P4 without a source, and one with P2 and a source); steady closed forms up to h = 10³⁰. With a very conductive layer and
moderate h the reported flux stays equal to h (T∞ − T_b) of the computed temperature (its accuracy is then that of the
temperature, see *Known limitations*).

If θ < 1 and the stiffest mode has a negative amplification factor (Δt·λ_max (1−θ) > 1), the page says so: values and
especially fluxes of single time levels can then oscillate although the scheme is stable, notably for θ = ½ with
initial data that do not satisfy the boundary conditions.

### Beyond the textbook

Extensions made for this module, not statements from [1].

| Extension | How it is checked |
|---|---|
| Variable and layered k, ρ, c_p in time | manufactured solution (orders p+1 in space, 1 or 2 in time), layered closed forms, conservation, scikit-fem |
| Source Q(x, t) in the time dependent solver ([1] gives F in (3.112); no worked transient example is reproduced) | manufactured solution, piecewise closed form, scikit-fem |
| Time-dependent g(t), q(t), T∞(t); convection at the right end | manufactured solution for all nine boundary pairs, mirrored analytical mode, scikit-fem |
| P2–P4 in time-dependent problems (Example 3.6 is linear) | convergence orders, patch tests, scikit-fem |
| Consistent end flux and discrete energy balance | exact fluxes of the manufactured solution, independent computation with scikit-fem matrices |
| Critical time step | see *Stability* |

## Error analysis and convergence

Computed by `transient_error.js` at the final time (and, for the error history, at up to 81 time levels). The solver is
not changed; it is only run again with other meshes and time steps.

### Two kinds of reference

| Kind | What it is | What the difference means |
|---|---|---|
| exact | a closed form T(x, t) typed by the user (optional field) | **true error**, after the expression has passed the checks below |
| reference | a refined solution **of the same solver** | an **estimate** of the discretisation error. A mistake shared by both, in the problem entered or in the solver, cannot be seen |

**Checks on an exact solution.** At sample points, for the equation actually solved (storage − diffusion − source,
with variable k and ρc_p): the initial condition and Dirichlet values (closed forms, so only
rounding is allowed: 1e-9 × scale); the equation and derivative boundary conditions with fourth-order finite
differences, whose allowance comes from their own uncertainty (twice the change between steps δ and 2δ, plus
64 ε·max|T|/δ^k rounding). This is numerical evidence, not a proof, and a change smaller than the allowance cannot be
detected. A rejected expression is not used, and the page says why. **No exact solution is accepted for layered
materials or piecewise α**: interface conditions are not checked here. The solution sheet checks a given expression
separately with SymPy (below).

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
  n_ref = n·⌊64/n⌋ elements, degree max(3, p), and the same time steps.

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
| Refined | n = 2, 4, 8, 16 (layers: the coarsest compatible mesh and its doublings; piecewise α: your mesh and its doublings; up to 16, or 64 with an exact solution) | Δt, Δt/2, Δt/4, starting from at most 312 steps |
| Compared with | exact solution, or nested reference of degree max(3, p) | same mesh, 64 times finer Crank–Nicolson |
| Check | time uncertainty measured on the finest mesh and applied to all meshes | reference uncertainty measured |
| Theory | p + 1 in L² and maximum, p in H¹ | 2 for θ = ½, 1 otherwise |

The observed order is r = log(e₁/e₂)/log(s₁/s₂) for consecutive values. The page prints it next to the theoretical
order and does not issue a pass or fail verdict. "Settled" (the last two rates within 0.1) is a heuristic that only
changes the wording. A time level with Δt above the stability limit (θ < ½) is marked unstable.

**Assumptions.** The theoretical orders need a solution that is smooth up to t = 0 within each material, uniform meshes
with material jumps at element ends, and, for time, Δt small enough to be in the asymptotic range (Δt·λ_max is listed). Only the agreement of
T₀ with Dirichlet values is checked; if they disagree, **no theoretical order is claimed**. Smoothness itself is not
checked.

### When something is not available

| Situation | Result |
|---|---|
| no exact solution and n > 16 | no spatial or total error for your run (the reference cannot be 4 times finer within 64 elements); the time part is still computed |
| more than 5000 time steps | no time reference for your run (20 000-step limit) |
| layers or piecewise α with too few admissible meshes | no spatial study |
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

For this linear problem with coefficients independent of time, symmetric positive definite M and symmetric positive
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
‖T_h‖ in L² must not increase. `tests_transient_physics.js` repeats the limit with layered materials and a Robin end.

## Solution sheet

`transient_sheet.py` (derivation and layout) and `transient_checks.py` (verification, diagnostics, input traceability),
reached through the same `/api/sheet` and `/api/pdf` routes as the static sheet, using its safe parser (with t as an
additional variable), formatters, integral steps, shape function derivation and LaTeX document. Sections (26):
physical problem, **input data and traceability**, governing equation, initial and boundary conditions, material
properties, assumptions, weak form derivation, boundary terms, spatial discretisation, basis functions, **element
integrals and matrices**, **element load vectors**, global assembly, time discretisation, θ-method, the linear system of
a chosen step, parameters, results, heat balance and checks, **error analysis**, **convergence studies**,
**verification**, **warnings and diagnostics**, interpretation, limits. The bold sections are new.

- **Element integrals.** Constant coefficients: every integral M_ij and K_ij (i ≤ j) of the first group is written as
  substituted product → expanded integrand → antiderivative → value, in exact rational arithmetic; further constant
  groups (equal k and ρc_p) are listed with their factors and matrices (all groups are shown up to 12; beyond that a
  factor table for every element and the matrices of the first three groups and the last). Variable coefficients and
  sources are **not** integrated symbolically: the 16-point Gauss table is printed, one entry (1,1) is worked out
  point by point, and the element matrices are marked approximate (≤ 6 variable elements in full, else the first four
  and the last). Without symbolic time (server fallback) the integral steps are omitted and the sheet says so.
- **Load vectors.** The implementation is stated (separable source: spatial vectors computed once and scaled; otherwise
  quadrature at every level), one entry is worked out, and the element vectors at t_n and t_{n+1} of the shown step are
  tabulated (identical rows grouped; at most 16 rows), then the boundary contributions.
- **Assembly and step.** Local → global table, shared-node sums, M, K, H, F at both levels, prescribed/free nodes;
  the step section names which step it is (first / intermediate / last; chosen on the page) and writes the left-hand
  matrix, the carried term, the load, the replaced rows, the reduced system and the residual. The left-hand matrix is
  constant over the steps, the right-hand side is not: the sheet says that its numbers belong to this step only.
- **Errors.** Only with a verified exact solution: nodal, sampled maximum (a lower estimate), L² and H¹ seminorm, at
  the shown step and at the final time, absolute and relative, plus a pointwise table. Otherwise "NOT assessed".
- **Convergence studies.** The sheet does not run them. If the Error analysis of the page was run **for the same run**
  (n, p, Δt, θ, t_end), its spatial and temporal tables, observed rates, theoretical orders and the reliability flags
  of `transient_error.js` are passed to the sheet (`sheetExtras` in `transient_data.js`) and printed, labelled as
  computed by the browser. Nothing is recomputed in Python. Analysis of another run is refused and the sheet says so.
- **Verification.** Ten to eleven numbered checks, each with class, criterion, result, what it shows and what it does
  not show, and a status PASS / CONDITIONAL / FAIL / NOT VERIFIED / NOT APPLICABLE (no overall score):

| Check | Class | Content |
|---|---|---|
| V1 | independent evaluation | every input read by the whitelist parser and by SymPy's own grammar (5 sample points) |
| V2 | independent evaluation | assembled M, K, H, F against mpmath/SymPy continuous integrals of the entered data for all polynomials of degree ≤ p; shares the weak form |
| V3–V5 | solver consistency | initial state, prescribed temperatures at every step, row-by-row step residual (at most 500 evenly spaced steps for long runs; stated) |
| V6 | algebraic identity | discrete energy balance; at Dirichlet and flux ends it holds by construction (stated) |
| V7 | continuous reference | total heat entering equals the integral of the data; only when no end temperature or convection is prescribed and the data do not depend on time |
| V8 | continuous reference | the user's exact solution (symbolic PASS; numeric-only CONDITIONAL; rejected FAIL) |
| V9 | – | accuracy: always NOT VERIFIED (no criterion is defined) |
| V10 | cross-check | browser final temperatures and stored energy |
| V11 | cross-check | page error norms against the sheet's, with an exact solution |

- **Warnings** come only from conditions the engine measures or documents: incompatible initial and boundary data,
  time step above the θ < ½ limit, stiff negative amplification, the sheet's own 16-vs-24-point quadrature check, the
  browser's quadrature check, no temperature anchor, time-dependent data sampled at the levels, numerical integration,
  a rejected exact solution, no convergence study. Each states condition, meaning, impact and limitation. No new
  thresholds. "None occurred" is not a statement of correctness.
- **Traceability.** Every input actually used: received text, internal value, meaning, SI unit, equivalence. Fields not
  used by the chosen model are never printed (they are unvalidated). The program converts no units and checks none.
- The sheet is a **second implementation** in Python of the same formulas; agreement with the browser does not prove the
  formulation. No check in the sheet is independent third-party validation.
- The interpretation section consists of fixed statements triggered by computed quantities; no language model is used.
  No analytical solution is searched for automatically; only an expression entered by the user is used.
- The server never accepts LaTeX or free text from the browser: the browser data are read with a strict numeric schema
  (finite numbers and fixed status words only). Without `pdflatex` the page falls back to the print dialog.
- Run time: the 64-element P4 case with 20 000 steps needs about 20–40 s of CPU, below the server limit of 60 s for
  the symbolic attempt (the numeric fallback has another 60 s). The checks added about 5 s over the earlier sheet.

## Supported scope

- One scalar unknown, 1D, uniform mesh, 1–64 elements, **P1–P4** (equally spaced nodes).
- Materials: k(x) > 0, ρ(x) > 0, c_p(x) > 0 in layers with interfaces at element ends, or element-wise constant α.
- Source Q(x, t), optionally one expression per layer.
- At each end: prescribed temperature g(t), heat flux q(t), convection h ≥ 0 with T∞(t) (constant h), or insulated.
- Constant Δt, 0 ≤ θ ≤ 1, final time an integer multiple of Δt, at most 20 000 steps. All time levels are kept in memory.

Not supported: temperature- or time-dependent properties, time-dependent h, radiation, phase change, point sources,
interfaces inside elements, contact resistance, advection, mass lumping, variable time steps, P5 or higher, 2D/3D.
Invalid input raises an error; nothing is silently adjusted.

## Known limitations

Each entry separates what the software does from what was measured in particular test problems. The measured numbers
belong to those problems; they are not bounds. None of these raises an error, and unless stated otherwise the page
gives no warning.

**Rapidly varying data in time.** The θ-method reads Q(x, t), g(t), q(t) and T∞(t) only at the time levels. A feature
shorter than Δt, or an oscillation with a period near Δt, can be missed or aliased, and the energy balance still closes
because it uses the same samples. *Observed* with a source in an insulated rod (L = 1, k = ρc_p = 1, θ = ½, t = 1,
Δt = 0.01): Q = 1 − cos(2πt/0.01) supplied 0 instead of 1; the pulse exp(−((t − 0.505)/0.003)²) supplied 23 % of its
heat. In both runs the error analysis, which refines Δt, reported a large time error. Time-dependent boundary data are
sampled in the same way; this was not measured separately. *What to do:* choose Δt well below the shortest time scale
of the data and compare with a smaller Δt.

**Crank–Nicolson with incompatible data.** If T₀ differs from a prescribed end temperature, the initial state keeps
T₀ at that node and the prescribed value acts from the first step. *Observed* for T₀ = 1 with both ends 0 (k = ρc_p = 1,
L = 1, 32 cubic elements, t = 0.1, against the Fourier series): for halved Δt the maximum error decreased with order
1.00 for θ = ½, as for θ = 1; with the compatible T₀ = sin πx it was 2.00. The page warns that the data disagree and
claims no theoretical order, but the warning does not say that the order drops.

**Very narrow sources.** The quadrature warning compares two Gauss rules. A source that falls between the points of both
is invisible to the check. *Observed* (8 quadratic elements on L = 1, a Gaussian exp(−((x − 0.43)/w)²), insulated ends):
for w = 10⁻⁴ the heat was lost completely and the warning appeared; for w = 10⁻⁵ and 10⁻⁷ it was lost **without** a
warning. Point sources are not supported.

**Extreme conductivity ratios.** Double precision limits both fluxes and, in some set-ups, temperatures. *Observed* in a
steady two-layer rod (k = 1 and R, 16 quadratic elements). With T = 0 and 1 prescribed (exact end flux ≈ 2),
temperatures stayed accurate, but the consistent flux at the end of the conductive layer was 2.0003 for R = 10¹⁰,
1.85 for 10¹² and 192 for 10¹⁶. With T = 1 at x = 0 and convection (h = 5, T∞ = 4) on the conductive side (8 elements),
the **temperature** itself lost accuracy: end errors of about 1e-10 (R = 10⁴), 1e-9 (10⁶), 1e-6 (10⁸) and 1e-2 (10¹²),
and the Robin flux error is h times that. *Verified* by tests, at R = 10⁴ and 10⁶: both prescribed-end fluxes, and the Robin
flux against the closed form. A large balance residual in the heat balance stage can indicate this loss; there
is no specific warning.

**Very large time steps with no temperature anchor (Neumann–Neumann).** With flux or insulated conditions at both ends,
only the M term fixes the temperature level; when Δt K dominates it, the level loses digits. *Observed* for one backward
Euler step (L = 1, k = ρc_p = 1, balanced end fluxes ±1): maximum temperature error about 3e-7 (Δt = 10⁶), 9e-5 (10⁸),
8e-3 (10¹⁰), 0.8 (10¹²) and 35 (10¹³), without a warning; Δt = 10¹⁵ was rejected as numerically singular. These steps
are many orders of magnitude longer than the diffusion time of the problem (about 1).

**Browsers.** The page was checked by hand in one desktop browser engine, including emulated 320 and 375 px widths. It
has **not** been validated in Safari or in browsers on real mobile devices, and there is no automated real-browser test.

**Inputs are not saved.** Reloading the page clears the problem and the results; only the colour theme is remembered.

## Verification

All checks of the repository, including these, run with one command (it reports what it does not run):

```bash
python3 run_checks.py
```

```bash
python3 run_checks.py --transient
```

| Command | Content |
|---|---|
| `node tests_transient.js` | textbook benchmark, hand matrices, analytical modes, exact polynomials, stability, invalid input |
| `python3 tests_transient.py` | core against a second discretisation in exact rational arithmetic (diffusivity form, no source) |
| `node tests_transient_physics.js` | materials, interfaces, source, flux, Robin, P4, the nine boundary pairs, energy balance, fluxes, error module on the new physics |
| `node tests_transient_ui.js` | data drawn on the page against the solver output |
| `node tests_transient_setup.js` | the setup workflow: the page's own script on a minimal fake page; every form control reaches the solver, the 16 end-condition pairs, the layer editor, the pre-run check, the sheet request |
| `python3 verification/transient_skfem.py` | diffusivity form against scikit-fem and SciPy |
| `python3 verification/transient_physics_skfem.py` | materials form against scikit-fem and SciPy |
| `node tests_transient_error.js` | norms, exact-solution checks, convergence orders |
| `node tests_transient_teaching.js` | decomposition, exploration, notes |
| `python3 tests_transient_sheet.py` | sheet against the browser solution, sheet content, exact-solution verdicts, invalid and hostile input, LaTeX compilation (skipped without `pdflatex`), server routes |
| `python3 tests_transient_sheet_campaign.py` | solution sheet campaign SS01–SS20 (104 checks): numbers read from the sheet text against expectations built without the application's functions |

The two scikit-fem scripts need `python3 -m pip install -r verification/requirements-verify.txt` (scikit-fem 11.0.0,
with NumPy and SciPy); they fail, they do not skip, without it. The application does not need them. Each command is a
step of the CI workflow; `run_checks.py` checks that its list and the workflow agree.

There is no automated test in a real browser. `tests_transient_setup.js` runs `transient_ui.js` on a fake page, so it
covers the wiring from the controls to the solver but not layout, SVG or 3D drawing; `transient3d.js` is only checked
for syntax. The fake page fails the test if a form control is added without a check for it. In one-off runs on copies,
twelve deliberate disconnections or faults (for example an ignored box, swapped ends, a dropped layer source, an
unused extra box) each made it fail.

### Solution sheet campaign (SS01–SS20)

Separate from the engine campaign T01–T10 (their records and decisions are unchanged). `tests_transient_sheet_campaign.py`
reads the numbers from the **text** of the sheet and compares them with expectations that do not call the
application: exact rational Lagrange matrices (P1–P4), the closed-form discrete solution of one Fourier mode
(θ = 1, ½, ¾), hand-solved steady problems (constant, linear, two layers, source of either sign, Robin), solutions
represented exactly in space and time (T = (1 + t)(1 + x²), all nine boundary pairs), own Gaussian elimination and
Simpson integration for the error norms and for one θ step. Pre-registered acceptance criteria are in the file header
(6 digits printed: 2·10⁻⁵ relative; two digits in scientific notation: 6 %). Covered: constant T, steady linear,
two-layer steady, single mode, positive and negative source, spatial and temporal convergence tables with orders,
Neumann, Robin, mixed, manufactured, time-dependent data, with and without exact solution, wrong exact solution,
warning presence and absence, quadrature kink, variable coefficients, abbreviation of large meshes, structure of the
sheet, hostile and mismatched browser data, LaTeX compilation of seven sheets. Invalid input is covered by
`tests_transient_sheet.py`.

*Mutation controls* (one-off, on temporary copies): 14 deliberate faults in the sheet and its data path (swapped error
columns, dropped integral steps, dropped warning, V2 comparison disabled, mixed load levels, wrong convergence column,
printed unused field, deleted section, wrong carried term, swapped space/time study, reversed flux sign in V7,
silenced warnings, wrong matrix printed). 13 were caught at the first run; the load-level fault (t_n ↔ t_{n+1}) was
**not** caught, SS20 was added, and it is caught.

*Criterion corrections after the first run* (disclosed): the SS01 criterion "V1–V7 PASS" was wrong, because V7 is
by definition not applicable when an end temperature is prescribed; it became "V1–V6 PASS, V7 NOT APPLICABLE". Two
test-reader bugs (a wrong matrix marker in SS03, a wrong reference-step reader in SS10) were fixed, and one check that had been
written so that it could never fail was replaced before the first complete run; no tolerance was changed.

Not covered: the sheet in other browsers or a narrow pane (long text lines scroll horizontally), PDF layout beyond
compilation, extreme conductivity ratios, and the accuracy of results (V9 is always NOT VERIFIED). One manual run in
the built-in browser (a variable-coefficient P2 problem with exact solution, before and after the error analysis) was
made for this change; it is not automated.

### Kinds of evidence

| Evidence | What is compared | Independent of the core because |
|---|---|---|
| Textbook benchmark | Example 3.6: (3.107), the ×120 system on p. 85, T₁ = 62.157, T₂ = 43.086, MAPLE output on p. 86 | numbers printed in the book |
| Hand matrices | (3.73), (3.74), Example 3.3, P2/P3 mass matrices; P4 identities | written out in the test |
| Analytical modes | L² convergence in space and time | closed-form solutions; for θ = 0 a fine-step solution on the same mesh (order check only) |
| Manufactured solution | T = (1 + ½ sin 4t)(sin(2x + 0.3) + 2), variable k, ρ, c_p, derived Q and boundary data; for each of the nine boundary pairs: space orders p+1 (P1–P4), time orders 1 and 2, end fluxes, energy change | data derived by hand in the test |
| Closed forms | layered steady state (series resistance), piecewise source, Neumann–Neumann limits, polynomial patch solutions | closed form |
| Second discretisation | `verification/transient_ref.py` | Bernstein basis, exact rational arithmetic, increment form |
| Third-party library | the two scikit-fem scripts | assembly by scikit-fem; time references by matrix exponential or Radau |

Agreement between two implementations is not correctness: both can share a wrong formulation. The textbook,
analytical and manufactured checks are the ones that test the formulation. All thresholds in the tests are acceptance
criteria for those cases, not proven error bounds.

### Verification against scikit-fem and SciPy

Both scripts run the core unchanged through `node` and give both sides the same data, never matrices.

**Basis and ordering.** scikit-fem orders its unknowns differently, and for P3 and P4 its interior functions are
hierarchical, so their coefficients are not nodal values. With Φ[J, m] = ψ_m(x_J), built from the element's own basis
functions, T = Φc, M_nodal = Φ⁻ᵀMΦ⁻¹ and F_nodal = Φ⁻ᵀF. Matrices are compared only after this transformation; time
integration runs on scikit-fem's own coefficients.

| Layer | Compared | Independence |
|---|---|---|
| A | M, K, H, F(t) (diffusivity script also the time grid and ∫T_h dx) | assembly by scikit-fem |
| B | nodal values at every time level | scikit-fem matrices and Dirichlet elimination. **The θ loop is written in the script**, so the formula itself is not tested here |
| C | time orders against a semi-discrete solution computed without the θ formula (matrix exponential or Radau) | the reference error is measured and required to be far below the θ errors |
| D | λ_max | `scipy.linalg.eigh` |
| E (diffusivity) | L² error against closed-form solutions | exact solutions |
| F (materials) | end fluxes, source power, stored energy; and the continuous conservation law with a SciPy semi-discrete solution | computed from scikit-fem matrices |

Tolerances in A, B, D and F come from rounding models (condition numbers of the basis change and step matrix, factor
100, plus a small quadrature allowance for non-polynomial coefficients); each is capped so that it cannot become
vacuous, and printed next to the measured value.

In the materials script the 1D end terms are built directly as point values at the end vertex unknown. scikit-fem's
`FacetBasis` is not used there: with scikit-fem 11.0.0 and `ElementLinePp` (P3, P4) it was observed to place the load
of the right end on a wrong local unknown.

**Sensitivity (one-off runs on copies, not part of CI).** With the same error planted in the core and in the
scikit-fem model (mass matrix × 1.02), layers A–D of the diffusivity script passed and only the analytical layer
failed. For the new physics, nine errors planted one at a time in the core (flux sign, source scaling, Robin matrix
term, θ weights, capacity, frozen coefficient, layer choice, consistent flux, source quadrature) each made
`tests_transient_physics.js` fail; the unchanged copy passed.

**Not verified:** adaptive or non-uniform meshes; convergence with interfaces for a transient exact solution (layered
cases are checked by steady closed forms, conservation and scikit-fem); non-smooth data beyond the warnings; behaviour
in browsers other than the one used for manual checks.

## Files

| File | Role |
|---|---|
| `transient_core.js` | numerical core, no DOM; receives shape functions and quadrature from the CORE block of `index.html` |
| `transient_data.js` | data for the figures, no DOM: input parsing, curves, surface vertices, step system, heat balance, comparisons, sheet cross-check |
| `transient.html`, `transient_ui.js` | page, UI state, SVG figures, playback |
| `transient3d.js` | space–time surface (Three.js 0.160.0, loaded only for that stage) |
| `transient_error.js`, `tests_transient_error.js` | error norms, convergence studies, decomposition and exploration, and tests |
| `transient_notes.js`, `tests_transient_teaching.js` | interpretation notes; tests of the teaching layer |
| `verification/transient_ref.py` | independent reference |
| `verification/transient_skfem.py`, `verification/transient_physics_skfem.py` | verification against scikit-fem and SciPy |
| `transient_sheet.py`, `transient_checks.py`, `tests_transient_sheet.py`, `tests_transient_sheet_campaign.py` | solution sheet, its verification layer, and their tests |
| `tests_transient.js`, `tests_transient.py`, `tests_transient_ui.js`, `tests_transient_physics.js`, `tests_transient_setup.js` | tests, run in CI |
| `run_checks.py` | runs all local checks |
| `docs/TRANSIENT.md` | this page |
