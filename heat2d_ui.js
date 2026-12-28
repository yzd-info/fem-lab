/* =====================================================================
   heat2d_ui.js — input, field rendering and educational report for the 2D Q4 heat module.
   The solver remains in heat2d_core.js; every visual value is sampled from its computed Q4 field.
   ===================================================================== */
(() => {
  'use strict';
  const $ = (id) => document.getElementById(id);
  let result = null, dirty = true, timer = null, view = { mesh: true, contours: true, flux: true }, transform = null;

  // Neden: a numeric field is accepted only when the user supplied a finite value; blank inputs never become zero silently.
  function numeric(id, label) {
    const raw = $(id).value.trim(), value = Number(raw);
    if (!raw || !Number.isFinite(value)) throw new Error(`${label}: enter a finite number.`);
    return value;
  }

  // Neden: boundary inputs need the same blank-field rejection as the main numeric controls.
  function inputNumber(element, label) {
    const raw = element.value.trim(), value = Number(raw);
    if (!raw || !Number.isFinite(value)) throw new Error(`${label}: enter a finite number.`);
    return value;
  }

  // Neden: DOM controls are mapped explicitly to the solver schema so book notation and internal names stay auditable.
  function readForm() {
    const boundaries = {};
    for (const section of document.querySelectorAll('.bc')) {
      const side = section.dataset.side, type = section.querySelector('.type').value;
      if (!type) throw new Error(`Choose a boundary condition on ${side}.`);
      boundaries[side] = { type };
      if (type === 'dirichlet' || type === 'flux') boundaries[side].value = inputNumber(section.querySelector('.value'), `${side} value`);
      if (type === 'robin') {
        boundaries[side].h = inputNumber(section.querySelector('.h'), `${side} h`);
        boundaries[side].ambient = inputNumber(section.querySelector('.ambient'), `${side} ambient temperature`);
      }
    }
    return {
      elementType: $('elementType').value,
      Lx: numeric('Lx', 'Lx'), Ly: numeric('Ly', 'Ly'), nx: numeric('nx', 'elements x'), ny: numeric('ny', 'elements y'),
      Kxx: numeric('Kxx', 'Kxx'), Kyy: numeric('Kyy', 'Kyy'), C: numeric('C', 'ρ cₚ'), Q: numeric('Q', 'Q'), T0: numeric('T0', 'T0'),
      dt: numeric('dt', 'Δt'), tEnd: numeric('tEnd', 't end'), theta: numeric('theta', 'θ'), boundaries
    };
  }

  // Neden: visibility follows the selected edge type and prevents unused boundary fields from looking active.
  function updateBoundaryControls(section) {
    const type = section.querySelector('.type').value;
    section.querySelector('.value-row').hidden = !['dirichlet', 'flux'].includes(type);
    section.querySelector('.h-row').hidden = type !== 'robin';
    section.querySelector('.ambient-row').hidden = type !== 'robin';
  }

  // Neden: a compact, sequential palette communicates temperature magnitude without adding decorative encoding.
  function color(value, min, max) {
    const stops = [[68, 1, 84], [59, 82, 139], [33, 145, 140], [94, 201, 98], [253, 231, 37]];
    const f = max > min ? Math.max(0, Math.min(1, (value - min) / (max - min))) : 0.5;
    const z = f * (stops.length - 1), i = Math.min(stops.length - 2, Math.floor(z)), a = z - i;
    const c = stops[i].map((v, k) => Math.round(v + a * (stops[i + 1][k] - v)));
    return `rgb(${c[0]},${c[1]},${c[2]})`;
  }

  // Neden: canvas coordinates preserve the rectangle's aspect ratio and keep physical x/y positions directly inspectable.
  function mapPoint(x, y) {
    return [transform.left + x / result.problem.Lx * transform.width,
      transform.top + transform.height - y / result.problem.Ly * transform.height];
  }

  // Neden: marching-squares intersections come from Q4 field samples rather than interpolated time animation.
  function drawContours(ctx, field, nx, ny, min, max) {
    const levels = 8;
    for (let levelIndex = 1; levelIndex <= levels; levelIndex++) {
      const target = min + (max - min) * levelIndex / (levels + 1);
      ctx.beginPath();
      const cross = (a, b, va, vb) => {
        if ((va < target && vb < target) || (va > target && vb > target) || va === vb) return null;
        const t = (target - va) / (vb - va);
        return [a[0] + t * (b[0] - a[0]), a[1] + t * (b[1] - a[1])];
      };
      for (let j = 0; j < ny; j++) for (let i = 0; i < nx; i++) {
        const points = [[i, j], [i + 1, j], [i + 1, j + 1], [i, j + 1]];
        const values = points.map(([x, y]) => field[y * (nx + 1) + x]);
        const hits = [];
        for (let e = 0; e < 4; e++) {
          const k = (e + 1) % 4;
          const q = cross(points[e], points[k], values[e], values[k]);
          if (q) hits.push(mapPoint(q[0] * result.problem.Lx / nx, q[1] * result.problem.Ly / ny));
        }
        for (let k = 0; k + 1 < hits.length; k += 2) { ctx.moveTo(...hits[k]); ctx.lineTo(...hits[k + 1]); }
      }
      ctx.strokeStyle = 'rgba(10,15,20,.68)'; ctx.lineWidth = 1.1; ctx.stroke();
    }
  }

  // Neden: edge labels tie the rendered field to the exact boundary data used by the solver.
  function boundaryLabel(side) {
    const bc = result.problem.boundaries[side];
    if (bc.type === 'dirichlet') return `T=${fmt(bc.value)}`;
    if (bc.type === 'flux') return `qᵢₙ=${fmt(bc.value)}`;
    if (bc.type === 'robin') return `h=${fmt(bc.h)}, T∞=${fmt(bc.ambient)}`;
    return 'insulated';
  }

  // Neden: every displayed contour, mesh edge and flux arrow is drawn from the selected computed time level.
  function draw() {
    if (!result) return;
    const canvas = $('field'), rect = canvas.getBoundingClientRect(), dpr = window.devicePixelRatio || 1;
    canvas.width = Math.max(1, Math.round(rect.width * dpr)); canvas.height = Math.max(1, Math.round(rect.height * dpr));
    const ctx = canvas.getContext('2d'); ctx.setTransform(dpr, 0, 0, dpr, 0, 0); ctx.clearRect(0, 0, rect.width, rect.height);
    const ink = getComputedStyle(document.documentElement).getPropertyValue('--ink').trim() || '#111';
    const margin = { left: 62, right: 68, top: 43, bottom: 48 };
    const scale = Math.min((rect.width - margin.left - margin.right) / result.problem.Lx, (rect.height - margin.top - margin.bottom) / result.problem.Ly);
    transform = { left: margin.left + ((rect.width - margin.left - margin.right) - scale * result.problem.Lx) / 2,
      top: margin.top + ((rect.height - margin.top - margin.bottom) - scale * result.problem.Ly) / 2,
      width: scale * result.problem.Lx, height: scale * result.problem.Ly };
    let min = Infinity, max = -Infinity;
    for (const frame of result.frames) for (const value of frame) { min = Math.min(min, value); max = Math.max(max, value); }
    const step = Number($('time').value);
    const T = result.frames[step];
    const gx = result.problem.nx * 8, gy = result.problem.ny * 8, field = new Float64Array((gx + 1) * (gy + 1));
    for (let j = 0; j <= gy; j++) for (let i = 0; i <= gx; i++) {
      field[j * (gx + 1) + i] = result.sample(step, i * result.problem.Lx / gx, j * result.problem.Ly / gy).temperature;
    }
    for (let j = 0; j < gy; j++) for (let i = 0; i < gx; i++) {
      const v = (field[j * (gx + 1) + i] + field[j * (gx + 1) + i + 1] + field[(j + 1) * (gx + 1) + i] + field[(j + 1) * (gx + 1) + i + 1]) / 4;
      const [x0, y0] = mapPoint(i * result.problem.Lx / gx, (j + 1) * result.problem.Ly / gy);
      const [x1, y1] = mapPoint((i + 1) * result.problem.Lx / gx, j * result.problem.Ly / gy);
      ctx.fillStyle = color(v, min, max); ctx.fillRect(x0, y0, x1 - x0 + 0.4, y1 - y0 + 0.4);
    }
    if (view.contours) drawContours(ctx, field, gx, gy, min, max);
    const corners = [mapPoint(0, 0), mapPoint(result.problem.Lx, 0), mapPoint(result.problem.Lx, result.problem.Ly), mapPoint(0, result.problem.Ly)];
    ctx.strokeStyle = ink; ctx.lineWidth = 1.5; ctx.beginPath(); ctx.moveTo(...corners[0]); corners.slice(1).forEach((p) => ctx.lineTo(...p)); ctx.closePath(); ctx.stroke();
    if (view.mesh) {
      ctx.strokeStyle = 'rgba(15,20,25,.53)'; ctx.lineWidth = 0.75;
      for (let i = 1; i < result.problem.nx; i++) { const a = mapPoint(i * result.problem.Lx / result.problem.nx, 0), b = mapPoint(i * result.problem.Lx / result.problem.nx, result.problem.Ly); ctx.beginPath(); ctx.moveTo(...a); ctx.lineTo(...b); ctx.stroke(); }
      for (let j = 1; j < result.problem.ny; j++) { const a = mapPoint(0, j * result.problem.Ly / result.problem.ny), b = mapPoint(result.problem.Lx, j * result.problem.Ly / result.problem.ny); ctx.beginPath(); ctx.moveTo(...a); ctx.lineTo(...b); ctx.stroke(); }
      if (result.problem.elementType === 'T3') for (let j = 0; j < result.problem.ny; j++) for (let i = 0; i < result.problem.nx; i++) {
        const a = mapPoint(i * result.problem.Lx / result.problem.nx, j * result.problem.Ly / result.problem.ny);
        const b = mapPoint((i + 1) * result.problem.Lx / result.problem.nx, (j + 1) * result.problem.Ly / result.problem.ny);
        ctx.beginPath(); ctx.moveTo(...a); ctx.lineTo(...b); ctx.stroke();
      }
    }
    if (view.flux) {
      const stride = Math.max(1, Math.ceil(Math.max(result.problem.nx, result.problem.ny) / 12));
      const data = [];
      for (let j = 0; j < result.problem.ny; j += stride) for (let i = 0; i < result.problem.nx; i += stride) {
        const x = (i + 0.5 * Math.min(stride, result.problem.nx - i)) * result.problem.Lx / result.problem.nx;
        const y = (j + 0.5 * Math.min(stride, result.problem.ny - j)) * result.problem.Ly / result.problem.ny;
        const q = result.sample(step, x, y).flux; data.push({ x, y, q, m: Math.hypot(q[0], q[1]) });
      }
      const qmax = Math.max(...data.map((d) => d.m), 1e-30), unit = Math.min(result.problem.Lx / result.problem.nx, result.problem.Ly / result.problem.ny) * 0.38;
      ctx.strokeStyle = 'rgba(8,12,17,.84)'; ctx.fillStyle = 'rgba(8,12,17,.84)'; ctx.lineWidth = 1.5;
      for (const d of data) {
        if (!d.m) continue;
        const length = unit * (0.22 + 0.78 * d.m / qmax), ex = d.x + length * d.q[0] / d.m, ey = d.y + length * d.q[1] / d.m;
        const [x0, y0] = mapPoint(d.x, d.y), [x1, y1] = mapPoint(ex, ey), angle = Math.atan2(y1 - y0, x1 - x0), head = 5;
        ctx.beginPath(); ctx.moveTo(x0, y0); ctx.lineTo(x1, y1); ctx.stroke();
        ctx.beginPath(); ctx.moveTo(x1, y1); ctx.lineTo(x1 - head * Math.cos(angle - 0.5), y1 - head * Math.sin(angle - 0.5)); ctx.lineTo(x1 - head * Math.cos(angle + 0.5), y1 - head * Math.sin(angle + 0.5)); ctx.closePath(); ctx.fill();
      }
    }
    const label = (text, x, y, align = 'center') => { ctx.fillStyle = ink; ctx.font = '11px var(--mono)'; ctx.textAlign = align; ctx.fillText(text, x, y); };
    label(boundaryLabel('top'), transform.left + transform.width / 2, transform.top - 15);
    label(boundaryLabel('bottom'), transform.left + transform.width / 2, transform.top + transform.height + 29);
    label(boundaryLabel('left'), transform.left - 8, transform.top + transform.height / 2, 'right');
    label(boundaryLabel('right'), transform.left + transform.width + 8, transform.top + transform.height / 2, 'left');
    label(`x = 0 … ${fmt(result.problem.Lx)}`, transform.left + transform.width / 2, rect.height - 7);
    $('legend-min').textContent = fmt(min); $('legend-max').textContent = fmt(max);
    updateReadout(step);
  }

  // Neden: fixed-precision formatting keeps probes and report tables readable without concealing scale.
  function fmt(value) {
    if (!Number.isFinite(value)) return '—';
    return Math.abs(value) >= 1e5 || (Math.abs(value) > 0 && Math.abs(value) < 1e-3) ? value.toExponential(3) : Number(value.toPrecision(6)).toString();
  }

  // Neden: the headline values come from the stored state and residual at the currently selected real time level.
  function updateReadout(step) {
    const rowSum = result.energy[step];
    $('time-value').textContent = `t = ${fmt(result.times[step])}`;
    $('time-metric').textContent = fmt(result.times[step]); $('energy').textContent = fmt(rowSum);
    $('residual').textContent = step ? result.records[step - 1].residual.toExponential(2) : 'initial';
    $('probe').textContent = `Time level ${step} / ${result.problem.steps}; use the pointer to read a field value.`;
  }

  // Neden: compact matrices expose the element calculation while explicitly abbreviating large assembled systems.
  function matrixTable(values, rowLimit = 18) {
    const n = values.length, chosen = n <= rowLimit ? Array.from({ length: n }, (_, i) => i) : [...Array.from({ length: 5 }, (_, i) => i), n - 2, n - 1];
    return `<div class="matrix"><table><tbody>${chosen.map((i) => `<tr><th>${i + 1}</th>${chosen.map((j) => `<td>${fmt(values[i][j])}</td>`).join('')}</tr>`).join('')}</tbody></table></div>${n > rowLimit ? `<p class="note">${n}×${n} matrix; first five and last two rows/columns displayed. The solver retains the symmetric band.</p>` : ''}`;
  }

  // Neden: the sheet states the actual model, quadrature, assembly, selected step and evidence limits for this run.
  function reportHTML(r) {
    const p = r.problem, a = r.matrices, step = r.selected, N = p.nodeCount;
    const localM = a.local.M.map((row) => Array.from(row)), localK = a.local.K.map((row) => Array.from(row));
    const elem1 = a.elements[0], elem2 = a.elements[1] || elem1, nloc = p.elementType === 'T3' ? 3 : 4;
    const shapeBlock = p.elementType === 'T3'
      ? '<div class="math">Aₑ = ½ det[x₂−x₁, x₃−x₁; y₂−y₁, y₃−y₁], &nbsp; Nᵢ=(aᵢ+bᵢx+cᵢy)/(2Aₑ), &nbsp; bᵢ=yⱼ−yₖ, cᵢ=xₖ−xⱼ.</div><p>For the listed counter-clockwise node order, Nᵢ(xⱼ,yⱼ)=δᵢⱼ and ΣNᵢ=1. Tₕ=ΣNᵢTᵢ is linear in each triangle; its gradient is constant within the element and may jump across edges.</p>'
      : '<div class="math">N₁=(1−ξ)(1−η)/4, N₂=(1+ξ)(1−η)/4, N₃=(1+ξ)(1+η)/4, N₄=(1−ξ)(1+η)/4.</div><p>On an axis-aligned rectangle J=diag(hₓ/2,hᵧ/2), detJ=hₓhᵧ/4. Tₕ=ΣNᵢTᵢ is bilinear within each element.</p>';
    const elementIntegralBlock = p.elementType === 'T3'
      ? `<p>Using ∂Nᵢ/∂x=bᵢ/(2Aₑ), ∂Nᵢ/∂y=cᵢ/(2Aₑ) and ∫ₑNᵢNⱼdA=Aₑ(1+δᵢⱼ)/12:</p><div class="math">Mᵉᵢⱼ=C Aₑ(1+δᵢⱼ)/12; &nbsp; Kᵉᵢⱼ=(Kₓₓbᵢbⱼ+Kᵧᵧcᵢcⱼ)/(4Aₑ); &nbsp; fᵉ=Q Aₑ[1,1,1]ᵀ/3.</div><p>The first two counter-clockwise triangle orientations are shown from the assembled mesh:</p><h3>Triangle 1: ${elem1.ids.map((id) => id + 1).join('–')}</h3><p>Aₑ=${fmt(elem1.area)}; coordinates are read from the structured grid.</p><h3>Mᵉ₁</h3>${matrixTable(elem1.localM.map((row) => Array.from(row)), 3)}<h3>Kᵉ₁</h3>${matrixTable(elem1.localK.map((row) => Array.from(row)), 3)}<p>Element load fᵉ₁=${Array.from(elem1.localSource, fmt).join(', ')}. The other diagonal orientation has its own gradient matrix:</p><h3>Kᵉ₂ · nodes ${elem2.ids.map((id) => id + 1).join('–')}</h3>${matrixTable(elem2.localK.map((row) => Array.from(row)), 3)}`
      : `<p>Each entry is the integral of the displayed basis products. Tensor 2×2 Gauss points ξ,η=±1/√3 with weights 1 integrate the constant-coefficient Q4 mass, conductivity and uniform-load terms exactly (up to roundoff). Thus Mᵉ=C hₓhᵧ/36 [[4,2,1,2],…] and fᵉ=Qhₓhᵧ[1,1,1,1]ᵀ/4.</p><h3>Mᵉ, element 1</h3>${matrixTable(localM, 4)}<h3>Kᵉ, element 1</h3>${matrixTable(localK, 4)}<p>Element load fᵉ₁=${Array.from(elem1.localSource, fmt).join(', ')}. Rectangle elements are equivalent here because the grid and material coefficients are uniform.</p>`;
    const denseA = Array.from({ length: N }, (_, i) => Array.from({ length: N }, (_, j) => {
      if (a.dirichlet.has(i) || a.dirichlet.has(j)) return i === j && a.dirichlet.has(i) ? 1 : 0;
      return r.timeA.get(i, j);
    }));
    const rhs = Array.from(step.rhs);
    for (const [node, value] of a.dirichlet) {
      for (let i = 0; i < N; i++) if (!a.dirichlet.has(i)) rhs[i] -= r.timeA.get(i, node) * value;
      rhs[node] = value;
    }
    const rhsTable = rhs.map((v, i) => [i + 1, v]);
    // Neden: time frames are Float64Array instances, whose map coerces HTML strings to NaN instead of building rows.
    const nodeRows = Array.from(r.frames[p.steps], (v, i) => `<tr><td>${i + 1}</td><td>${fmt(Math.floor(i / (p.nx + 1)) * p.Ly / p.ny)}</td><td>${fmt(i % (p.nx + 1) * p.Lx / p.nx)}</td><td>${fmt(v)}</td></tr>`).join('');
    const mapPick = a.elements.length <= 16 ? a.elements.map((_, i) => i) : [...Array.from({ length: 12 }, (_, i) => i), a.elements.length - 1];
    const mapRows = mapPick.map((i) => { const e = a.elements[i]; return `<tr><td>${i + 1}</td><td>${e.i + 1}, ${e.j + 1}</td><td>${e.ids.map((id) => id + 1).join(', ')}</td><td>${fmt(e.area)}</td></tr>`; }).join('');
    const balances = [0, Math.floor((p.steps - 1) / 2), p.steps - 1].filter((v, i, arr) => arr.indexOf(v) === i).map((i) => r.balance[i]).map((b) => `<tr><td>${b.step}</td><td>${fmt(b.energyRate)}</td><td>${fmt(b.source)}</td><td>${fmt(b.fluxIn + b.convectionIn + b.dirichletIn)}</td><td>${b.mismatch.toExponential(2)}</td></tr>`).join('');
    const bcs = Object.entries(p.boundaries).map(([side, bc]) => `<tr><td>${side}</td><td>${bc.type}</td><td>${bc.type === 'dirichlet' || bc.type === 'flux' ? fmt(bc.value) : bc.type === 'robin' ? `h=${fmt(bc.h)}, T∞=${fmt(bc.ambient)}` : '0'}</td></tr>`).join('');
    return `<h2>Mathematical solution sheet</h2><button class="ghost" id="download-tex" type="button">Download LaTeX (.tex)</button>
      <details open><summary>1. Problem and input data</summary><p>Ω=[0,${fmt(p.Lx)}]×[0,${fmt(p.Ly)}], unit thickness; ${p.nx}×${p.ny} rectangular cells; element ${p.elementType}; ${N} nodes and ${a.elements.length} elements. Kₓₓ=${fmt(p.Kxx)}, Kᵧᵧ=${fmt(p.Kyy)}, C=ρcₚ=${fmt(p.C)}, Q=${fmt(p.Q)}, T₀=${fmt(p.T0)}. Inputs are used as supplied with no unit conversion; use one consistent unit system.</p><div class="matrix"><table><thead><tr><th>Edge</th><th>Condition</th><th>Data</th></tr></thead><tbody>${bcs}</tbody></table></div><p>n is outward. The entered qᵢₙ=(D∇T)·n is positive into Ω. The plotted physical flux is −D∇T; the book's outward heat flux is q_book=−qᵢₙ. Robin: qᵢₙ=h(T∞−T).</p></details>
      <details><summary>2. Governing equation and weak form</summary><div class="math">C Tₜ = ∇·(D∇T)+Q, &nbsp; D=diag(Kₓₓ,Kᵧᵧ).</div><p>Multiply by w, integrate over Ω, and integrate the diffusion term by parts. Split Γ into prescribed-temperature ΓD, flux ΓN, Robin ΓR and insulated edges:</p><div class="math">∫Ω CwTₜ dΩ + ∫Ω ∇w·D∇T dΩ + ∫ΓR hwT dΓ = ∫Ω wQ dΩ + ∫ΓN wqᵢₙ dΓ + ∫ΓR hwT∞ dΓ.</div><div class="math">M Ṫ +(K+H)T=F, &nbsp; Mᵢⱼ=∫Ω CNᵢNⱼdΩ, &nbsp; Kᵢⱼ=∫Ω ∇Nᵢ·D∇NⱼdΩ.</div><p>Dirichlet values are imposed by symmetric row/column elimination; their removed-column contribution is moved to the right side.</p></details>
      <details open><summary>3. ${p.elementType} interpolation and element integrals</summary>${shapeBlock}${elementIntegralBlock}<p>Robin edge terms: Hᵉ=h∫ΓeNᵀN ds and f∞ᵉ=hT∞∫ΓeNᵀds. Prescribed inward flux contributes fᵉq=∫ΓeNᵀqᵢₙds. Two-point Gauss on a straight edge integrates these linear-edge products exactly.</p></details>
      <details><summary>4. Mesh, numbering and assembly</summary><p>The structured generator first places nodes at xᵢ=iLₓ/nₓ, yⱼ=jLᵧ/nᵧ with global number g(i,j)=j(nₓ+1)+i (zero-based in code; one-based below). ${p.elementType === 'T3' ? 'Each cell is split along the bottom-left to top-right diagonal into two counter-clockwise T3 triangles: (bottom-left,bottom-right,top-right) and (bottom-left,top-right,top-left).' : 'Each cell is one counter-clockwise Q4 quadrilateral.'} No diagonal node is added. Element rows map local indices to global nodes; every shared-node entry is the sum of its incident element contributions.</p><div class="nodes"><table><thead><tr><th>Element</th><th>Cell (i,j), 1-based</th><th>Global nodes, 1-based/local order</th><th>Area</th></tr></thead><tbody>${mapRows}</tbody></table></div>${a.elements.length > mapPick.length ? '<p class="note">Connectivity abbreviates repeated elements; first 16 and final element are shown.</p>' : ''}<p>Global matrices M, K and H are ${N}×${N}; the solver stores their symmetric lower bands and factors the constrained θ left matrix once.</p></details>
      <details open><summary>5. Time discretization and selected algebraic step</summary><p>For tⁿ⁺¹=tⁿ+Δt, the θ method evaluates the spatial operator at Tθ=θTⁿ⁺¹+(1−θ)Tⁿ. θ=1 gives backward Euler; θ=1/2 gives Crank–Nicolson. The selected parameter is θ=${fmt(p.theta)}; Δt=${fmt(p.dt)}.</p><div class="math">[M+θΔt(K+H)]Tⁿ⁺¹=[M−(1−θ)Δt(K+H)]Tⁿ+ΔtF.</div><p>Displayed actual final step ${step.step}: n=${step.step - 1}→${step.step}, t=${fmt(step.t0)}→${fmt(step.t1)}. The left matrix is time-independent for this constant-data model; the carried state and right-hand side are step-specific.</p><h3>Constrained left matrix</h3>${matrixTable(denseA, 18)}<h3>Constrained right-hand side after Dirichlet elimination</h3><div class="nodes"><table><tbody>${rhsTable.map(([i, v]) => `<tr><td>${i}</td><td>${fmt(v)}</td></tr>`).join('')}</tbody></table></div></details>
      <details open><summary>6. Computed result and balance</summary><p>Final time t=${fmt(p.tEnd)}; values are the finite-element nodal coefficients and the field visualization interpolates them using the selected ${p.elementType} basis.</p><div class="nodes"><table><thead><tr><th>Node</th><th>y</th><th>x</th><th>T</th></tr></thead><tbody>${nodeRows}</tbody></table></div><p>Stored energy per unit thickness E=1ᵀMT. The balance separates volume source, prescribed inward flux, Robin exchange and Dirichlet heat reconstructed from constrained-row residuals. The Dirichlet term is residual-derived; closure is an algebraic consistency check, not independent flux evidence.</p><div class="nodes"><table><thead><tr><th>Step</th><th>ΔE/Δt</th><th>Source</th><th>Boundary in</th><th>Mismatch</th></tr></thead><tbody>${balances}</tbody></table></div><p>Maximum free-row relative step residual: ${step.residual.toExponential(3)}. This tests the discrete equations, not continuum accuracy.</p></details>
      <details><summary>7. Verification and limitations</summary><p>The displayed local matrices and source are the values used by assembly. T3 element integrals are closed-form for affine triangles and constant coefficients; Q4 uses exact tensor 2×2 Gauss for this supported model. The test suite compares both local element families with independent closed-form matrices and tests affine-field reproduction, source conservation, boundary signs and the book's Chapter 5 §5.10 Q4 fin table.</p><p>The published fin table is a rounded numerical benchmark, not an exact solution. No general analytical error norm or mesh convergence study is claimed. This mesh generator is structured rectangular only; it does not yet generate arbitrary or adaptive/unstructured geometry. Material and loads remain constant; initial temperature is a uniform scalar. The energy closure and residual are consistency checks, not proof of continuum accuracy.</p></details>`;
  }

  // Neden: LaTeX dışa aktarımı HTML raporundan değil, aynı çözüm nesnesindeki gerçek ayrık veriden kurulur.
  function latexNumber(value) {
    if (!Number.isFinite(value)) return '\\text{not finite}';
    const raw = Number(value).toPrecision(9).replace(/\.?0+$/, '');
    const match = raw.match(/^(-?\d+(?:\.\d+)?)(?:e([+-]?\d+))?$/i);
    return match && match[2] ? `${match[1]}\\times 10^{${Number(match[2])}}` : raw;
  }

  // Neden: büyük sistemler çıktıyı kullanılamaz hale getirmeden, hangi satır ve sütunların kısaltıldığını açıkça belirtir.
  function latexMatrix(values, limit = 12) {
    const n = values.length;
    const ids = n <= limit ? Array.from({ length: n }, (_, i) => i) : [...Array.from({ length: 5 }, (_, i) => i), n - 2, n - 1];
    const rows = ids.map((i) => ids.map((j) => latexNumber(values[i][j])).join(' & '));
    if (n > limit) rows.splice(5, 0, ids.map((_, j) => j === 0 ? '\\vdots' : j === ids.length - 1 ? '\\vdots' : '\\cdots').join(' & '));
    return `\\begin{bmatrix}${rows.join(' \\\\ ')}\\end{bmatrix}`;
  }

  // Neden: indirgenmiş sağ taraf ve saha katsayıları aynı aralıkta kısaltılarak rapor okunabilir ama denetlenebilir tutulur.
  function latexVector(values, limit = 30) {
    const n = values.length, ids = n <= limit ? Array.from({ length: n }, (_, i) => i) : [...Array.from({ length: 14 }, (_, i) => i), -1, ...Array.from({ length: 5 }, (_, i) => n - 5 + i)];
    return `\\begin{bmatrix}${ids.map((i) => i < 0 ? '\\vdots' : latexNumber(values[i])).join(' \\\\ ')}\\end{bmatrix}`;
  }

  // Neden: bu metin kaydedildiğinde girdiler, türetim, seçili sistem ve sonuçlar mevcut hesapla aynı sürümde kalır.
  function latexDocument(r) {
    const p = r.problem, a = r.matrices, step = r.selected, N = p.nodeCount;
    const denseA = Array.from({ length: N }, (_, i) => Array.from({ length: N }, (_, j) => {
      if (a.dirichlet.has(i) || a.dirichlet.has(j)) return i === j && a.dirichlet.has(i) ? 1 : 0;
      return r.timeA.get(i, j);
    }));
    const rhs = Array.from(step.rhs);
    for (const [node, value] of a.dirichlet) {
      for (let i = 0; i < N; i++) if (!a.dirichlet.has(i)) rhs[i] -= r.timeA.get(i, node) * value;
      rhs[node] = value;
    }
    const edgeLines = Object.entries(p.boundaries).map(([side, bc]) => {
      const data = bc.type === 'dirichlet' || bc.type === 'flux' ? latexNumber(bc.value) : bc.type === 'robin' ? `$h=${latexNumber(bc.h)},\\;T_\\infty=${latexNumber(bc.ambient)}$` : '$q_{in}=0$';
      return `${side} & ${bc.type} & ${data}`;
    }).join('\\\\\n');
    const e1 = a.elements[0], e2 = a.elements[1] || e1;
    const elementMath = p.elementType === 'T3'
      ? `A_e=\\frac12\\det\\begin{bmatrix}x_2-x_1&x_3-x_1\\\\y_2-y_1&y_3-y_1\\end{bmatrix},\\quad N_i=\\frac{a_i+b_ix+c_iy}{2A_e},\\quad b_i=y_j-y_k,\\quad c_i=x_k-x_j.\\\\
\\int_eN_iN_j\\,dA=\\frac{A_e}{12}(1+\\delta_{ij}),\\quad M^e_{ij}=\\frac{CA_e}{12}(1+\\delta_{ij}),\\quad K^e_{ij}=\\frac{K_{xx}b_ib_j+K_{yy}c_ic_j}{4A_e},\\quad f^e=\\frac{QA_e}{3}\\begin{bmatrix}1&1&1\\end{bmatrix}^{T}.\\\\
e_1:\\;A=${latexNumber(e1.area)},\\;nodes=${e1.ids.map((id) => id + 1).join(',')}.\\\\
K^{e_1}=${latexMatrix(e1.localK, 3)}.\\\\
M^{e_1}=${latexMatrix(e1.localM, 3)},\\qquad f^{e_1}=${latexVector(e1.localSource, 3)}.\\\\
e_2:\\;nodes=${e2.ids.map((id) => id + 1).join(',')}.\\\\
K^{e_2}=${latexMatrix(e2.localK, 3)}.`
      : `N_1=\\frac{(1-\\xi)(1-\\eta)}4,\\;N_2=\\frac{(1+\\xi)(1-\\eta)}4,\\;N_3=\\frac{(1+\\xi)(1+\\eta)}4,\\;N_4=\\frac{(1-\\xi)(1+\\eta)}4.\\\\
J=\\operatorname{diag}(h_x/2,h_y/2),\\;dA=\\det(J)d\\xi d\\eta,\\quad M^e_{ij}=C\\int_{-1}^1\\!\\int_{-1}^1N_iN_j\\det(J)d\\xi d\\eta,\\quad K^e_{ij}=\\int_e(K_{xx}N_{i,x}N_{j,x}+K_{yy}N_{i,y}N_{j,y})dA.\\\\
Tensor 2\\times2 Gauss: \\xi,\\eta=\\pm1/\\sqrt3,\\;w=1.\\quad f^e=Qh_xh_y[1,1,1,1]^T/4.\\\\
M^{e_1}=${latexMatrix(e1.localM, 4)},\\quad K^{e_1}=${latexMatrix(e1.localK, 4)},\\quad f^{e_1}=${latexVector(e1.localSource, 4)}.`;
    const nodal = Array.from(r.frames[p.steps]);
    return `\\documentclass[11pt]{article}
\\usepackage[utf8]{inputenc}
\\usepackage[T1]{fontenc}
\\usepackage{amsmath,amssymb,booktabs,geometry,graphicx}\n\\setcounter{MaxMatrixCols}{64}
\\geometry{margin=24mm}
\\title{FEM LAB -- 2D Transient Heat Conduction Solution Sheet}
\\author{FEM LAB}
\\date{}
\\begin{document}
\\maketitle
\\section{Problem data and conventions}
\\[\\Omega=[0,${latexNumber(p.Lx)}]\\times[0,${latexNumber(p.Ly)}],\\quad n_x=${p.nx},\\;n_y=${p.ny},\\;element=\\text{${p.elementType}},\\;N=${N},\\;n_e=${a.elements.length}.\\]
\\[K_{xx}=${latexNumber(p.Kxx)},\\;K_{yy}=${latexNumber(p.Kyy)},\\;C=${latexNumber(p.C)},\\;Q=${latexNumber(p.Q)},\\;T_0=${latexNumber(p.T0)},\\;\\Delta t=${latexNumber(p.dt)},\\;\\theta=${latexNumber(p.theta)},\\;t_{end}=${latexNumber(p.tEnd)}.\\] Units are not converted; a consistent unit system is required.
\\[q_{in}=(D\\nabla T)\\cdot n>0\\;\\text{into }\\Omega,\\qquad q_{physical}=-D\\nabla T.\\]
\\begin{center}\\begin{tabular}{lll}\\toprule Edge&Condition&Data\\\\\\midrule
${edgeLines}\\\\\\bottomrule\\end{tabular}\\end{center}
\\section{Weak formulation}
\\[C T_{,t}=\\nabla\\cdot(D\\nabla T)+Q,\\quad D=\\operatorname{diag}(K_{xx},K_{yy}).\\]
For test function $w$, integration by parts and the inward-flux convention give
\\[\\int_\\Omega CwT_{,t}d\\Omega+\\int_\\Omega\\nabla w\\cdot D\\nabla T d\\Omega+\\int_{\\Gamma_R}hwT d\\Gamma=\\int_\\Omega wQd\\Omega+\\int_{\\Gamma_N}wq_{in}d\\Gamma+\\int_{\\Gamma_R}hwT_\\infty d\\Gamma.\\]
With $T_h=\\sum_jN_jT_j$ and $w=N_i$: $M\\dot T+(K+H)T=F$.
\\section{${p.elementType} interpolation and evaluated element terms}
\\[\\begin{aligned}${elementMath}\\end{aligned}\\]
\\section{Mesh and assembly}
Global node numbering is $g(i,j)=j(n_x+1)+i$ (zero-based in code). ${p.elementType === 'T3' ? 'Each rectangular cell is split on its bottom-left to top-right diagonal into (BL,BR,TR) and (BL,TR,TL), both counter-clockwise.' : 'Each rectangular cell is one counter-clockwise Q4.'}
The element-to-global map is listed in the browser report; assembled entries sum all incident element contributions. $M,K,H$ are $${N}\\times${N}$; symmetric lower-band storage is used.
\\section{Selected theta step}
\\[ [M+\\theta\\Delta t(K+H)]T^{n+1}=[M-(1-\\theta)\\Delta t(K+H)]T^n+\\Delta tF.\\]
Final computed step: $${step.step-1}\\to${step.step}$, $t=${latexNumber(step.t0)}\\to${latexNumber(step.t1)}$. After symmetric Dirichlet elimination:
\\[\\resizebox{\\textwidth}{!}{$A_c=${latexMatrix(denseA)},\\qquad b_c=${latexVector(rhs)}$}\\]
\\section{Computed solution and checks}
Final nodal coefficient vector (the report abbreviates it when large):
\\[T^{${p.steps}}=${latexVector(nodal)}.\\]
The maximum free-row relative residual is $${latexNumber(step.residual)}$. Energy closure is an algebraic consistency check; Dirichlet heat is reconstructed from constrained-row residuals and is not independent flux evidence. The book fin table is a rounded numerical benchmark, not an exact solution.
\\end{document}
`;
  }

  // Neden: açık bir indirme düğmesi kullanıcıya raporu LaTeX olarak saklama ve kendi derleyicisinde denetleme olanağı verir.
  function downloadTex() {
    if (!result || dirty) return;
    const blob = new Blob([latexDocument(result)], { type: 'application/x-tex;charset=utf-8' });
    const link = document.createElement('a'); link.href = URL.createObjectURL(blob); link.download = 'fem-lab-2d-solution.tex'; link.click();
    window.setTimeout(() => URL.revokeObjectURL(link.href), 1000);
  }

  // Neden: a solve is committed to the view only after input validation and the full time history succeed.
  function run() {
    stop();
    $('status').className = 'status'; $('status').textContent = 'Solving Q4 system…'; $('run').disabled = true;
    try {
      const input = readForm();
      result = FEMHeat2D.solve(input); dirty = false;
      $('placeholder').hidden = true; $('print').disabled = false;
      $('time').max = String(result.problem.steps); $('time').value = String(result.problem.steps); $('time').disabled = false; $('play').disabled = false;
      const elementCount = result.mesh.elements.length;
      $('count').textContent = `${result.problem.nodeCount} / ${elementCount} ${result.problem.elementType}`;
      $('status').textContent = `Solved ${result.problem.steps} θ-method steps with ${result.problem.elementType} elements.`;
      $('sheet').innerHTML = reportHTML(result);
      $('download-tex').addEventListener('click', downloadTex);
      draw();
      if (window.MathJax && MathJax.typesetPromise) MathJax.typesetPromise([$('sheet')]);
    } catch (error) {
      result = null; $('placeholder').hidden = false; $('status').className = 'status error'; $('status').textContent = error.message;
      $('print').disabled = true; $('time').disabled = true; $('play').disabled = true;
    } finally { $('run').disabled = false; }
  }

  // Neden: animation advances only across stored time levels; it cannot imply an uncomputed temporal interpolation.
  function play() {
    if (!result) return;
    if (timer) { stop(); return; }
    $('play').textContent = 'Pause';
    timer = window.setInterval(() => {
      const next = Number($('time').value) >= result.problem.steps ? 0 : Number($('time').value) + 1;
      $('time').value = String(next); draw();
    }, 240);
  }

  // Neden: timer cleanup prevents stale animation callbacks after a new solve.
  function stop() {
    if (timer) window.clearInterval(timer);
    timer = null; if ($('play')) $('play').textContent = 'Play';
  }

  // Neden: input edits mark numerical output stale rather than leaving a report that appears to match new values.
  function markDirty() {
    if (!result) return;
    dirty = true; stop(); $('status').className = 'status'; $('status').textContent = 'Inputs changed. Solve again before using the displayed results.';
  }

  // Neden: pointer probes read the same Q4 polynomial used to paint the selected frame.
  function probe(event) {
    if (!result || !transform) return;
    const box = $('field').getBoundingClientRect();
    const px = (event.clientX - box.left) * $('field').clientWidth / box.width;
    const py = (event.clientY - box.top) * $('field').clientHeight / box.height;
    const x = (px - transform.left) / transform.width * result.problem.Lx;
    const y = (transform.top + transform.height - py) / transform.height * result.problem.Ly;
    if (x < 0 || x > result.problem.Lx || y < 0 || y > result.problem.Ly) return;
    const q = result.sample(Number($('time').value), x, y);
    $('probe').textContent = `x=${fmt(x)}, y=${fmt(y)} · T=${fmt(q.temperature)} · qₓ=${fmt(q.flux[0])}, qᵧ=${fmt(q.flux[1])}`;
  }

  // Neden: type-dependent fields are enabled together, so the input form mirrors exactly what the solver reads.
  for (const section of document.querySelectorAll('.bc')) {
    section.querySelector('.type').addEventListener('change', () => { updateBoundaryControls(section); markDirty(); });
  }
  for (const field of document.querySelectorAll('.form input,.form select')) field.addEventListener('input', markDirty);
  $('run').addEventListener('click', run);
  $('print').addEventListener('click', () => { if (result && !dirty) window.print(); });
  $('time').addEventListener('input', () => { stop(); draw(); });
  $('play').addEventListener('click', play);
  $('field').addEventListener('pointermove', probe);
  $('field').addEventListener('pointerleave', () => { if (result) updateReadout(Number($('time').value)); });
  for (const button of document.querySelectorAll('[data-layer]')) button.addEventListener('click', () => {
    const layer = button.dataset.layer; view[layer] = !view[layer]; button.setAttribute('aria-pressed', String(view[layer])); draw();
  });
  for (const button of document.querySelectorAll('[data-theme]')) button.addEventListener('click', () => {
    const theme = button.dataset.theme;
    if (theme === 'auto') document.documentElement.removeAttribute('data-theme'); else document.documentElement.dataset.theme = theme;
    document.querySelectorAll('[data-theme]').forEach((b) => b.setAttribute('aria-pressed', String(b === button)));
    draw();
  });
  window.addEventListener('resize', draw);
})();
