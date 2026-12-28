# 2D transient heat conduction — scoped model and verification

## Purpose

This page teaches a first 2D transient heat-conduction problem with a rectangular Q4 mesh. It is an independent module;
the 1D static and transient numerical cores are unchanged. The interface starts with blank inputs.

## Supported model

For a unit-thickness rectangle Ω = [0,Lₓ] × [0,Lᵧ], the implemented equation is

\[
C\,T_{,t} = (K_{xx}T_{,x})_{,x} + (K_{yy}T_{,y})_{,y} + Q,
\]

where Kₓₓ, Kᵧᵧ, C and Q are spatially and temporally constant scalars. The mesh is uniform and structured, with
counter-clockwise bilinear quadrilateral elements. The weak form uses the inward heat-input convention
qᵢₙ = (D∇T)·n; the physical heat-flux vector displayed in the canvas is −D∇T. On a convection edge,
qᵢₙ = h(T∞ − T). The semi-discrete equation is

\[
M\dot{T} + (K+H)T = F_Q + F_q + F_\infty.
\]

The θ update is [M + θΔt(K+H)]Tⁿ⁺¹ = [M − (1−θ)Δt(K+H)]Tⁿ + ΔtF. θ is restricted to 0.5 through 1.
Volume integrals use tensor 2×2 Gauss quadrature; straight-edge integrals use 2-point Gauss quadrature. For the
constant coefficients and affine rectangular elements supported here, these rules exactly integrate the Q4 mass,
conductivity, Robin and constant-load integrands up to floating-point roundoff.

## Inputs and outputs

Inputs: Lₓ, Lᵧ, element counts nₓ,nᵧ, Kₓₓ,Kᵧᵧ, volumetric capacity C, uniform Q, scalar initial T₀, Δt, t_end,
θ, and one boundary type/data set for each outer edge. All quantities must use a consistent unit system. The app does
not convert units. The number of time steps must be an integer implied by t_end/Δt; the core rejects incompatible
values and unsupported or nonfinite inputs.

The canvas evaluates the Q4 interpolant at the selected stored time level. It can show the mesh, approximate isotherm
segments, and vectors −D∇T evaluated within elements. The probe reports a Q4-interpolated temperature and elementwise
gradient-derived flux. Flux is generally discontinuous across element boundaries; the arrows are not a recovered,
smoothed flux field. Animation advances over computed levels and does not invent intermediate states.

The solution sheet presents the input model and signs, weak form, Q4 basis, representative local M and K, local-to-global
connectivity, final-step system, final nodal temperatures, stored-energy history samples, residual and balance samples.
The energy balance's Dirichlet contribution is reconstructed from constrained-row residuals; the resulting closure is
an algebraic identity check, not independent verification of boundary heat. The free-row residual checks the discrete
linear equations, not the error relative to the continuum solution.

## Verification evidence

Run:

```sh
node tests_heat2d.js
python verification/heat2d_skfem.py
python3 run_checks.py --heat2d
```

`tests_heat2d.js` checks exact rational Q4 mass and conductivity matrices, anisotropic conductivity, partition of unity,
symmetry, integrated source and flux loads, Robin edge terms, positive and negative source evolution, energy balance,
boundary signs, residuals, invalid input rejection, and the 12-node book example. Its references are closed-form
integrals, conservation identities and the published numerical benchmark.

`verification/heat2d_skfem.py` assembles and advances the same rectangular Q4 problem through scikit-fem and NumPy,
then compares nodal values with the JavaScript engine. This is an independent implementation cross-check with shared
mathematical assumptions; it is not independent validation of the governing model. The book benchmark uses the
published §5.10 table (shown to two decimal places) and its stated Q4 setup. Its agreement is evidence of reproduction
of that example, not an exact-solution error estimate.

The new page was also checked in a real browser using the §5.10 input, including solve, time stepping, visual field
rendering and report generation. The report check caught and fixed typed-array string coercion that previously omitted
the nodal table rows. Browser checks are manual and are not a continuous-integration browser automation suite.

## Current limitations

- Rectangular axis-aligned geometry and uniform structured Q4 meshes only; no triangles or unstructured mesh.
- Constant diagonal K, constant C and uniform time-independent source only; no layers, variable or coupled material data.
- Constant boundary data only; no time-dependent boundary conditions or source.
- Uniform scalar initial temperature only. Dirichlet nodes are initialized to prescribed values, so general initial-field
  compatibility is not modeled or diagnosed.
- θ ∈ [0.5,1] only; no explicit method, adaptive stepping or nonlinear solve.
- No automatic analytical solution, general L²/H¹ error norms, mesh/time convergence study, or recovered flux estimator.
- No PDF endpoint or dedicated `.tex` export for this page. The report is printable from the browser; actual PDF output
  depends on the browser's print-to-PDF support.
- Tested equations and benchmark do not establish universal correctness or experimental validity.

## Book alignment

The notation follows Pepper–Heinrich Chapter 5, §5.10: x,y, Kₓₓ,Kᵧᵧ, Q4 shape functions, element/global matrices,
and θ time integration. The reference is the book's 3×2 rectangular fin setup and its tabulated Q4 values. No book text
or figures are reproduced in this documentation.
