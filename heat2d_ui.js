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
    const mapRows = a.elements.slice(0, 12).map((e, i) => `<tr><td>${i + 1}</td><td>${e.ids.map((id) => id + 1).join(', ')}</td></tr>`).join('');
    const balances = [0, Math.floor((p.steps - 1) / 2), p.steps - 1].filter((v, i, arr) => arr.indexOf(v) === i).map((i) => r.balance[i]).map((b) => `<tr><td>${b.step}</td><td>${fmt(b.energyRate)}</td><td>${fmt(b.source)}</td><td>${fmt(b.fluxIn + b.convectionIn + b.dirichletIn)}</td><td>${b.mismatch.toExponential(2)}</td></tr>`).join('');
    const bcs = Object.entries(p.boundaries).map(([side, bc]) => `<tr><td>${side}</td><td>${bc.type}</td><td>${bc.type === 'dirichlet' || bc.type === 'flux' ? fmt(bc.value) : bc.type === 'robin' ? `h=${fmt(bc.h)}, T∞=${fmt(bc.ambient)}` : '0'}</td></tr>`).join('');
    return `<h2>Mathematical solution sheet</h2>
      <details open><summary>1. Problem, inputs and conventions</summary><p>Rectangle Ω=[0,${fmt(p.Lx)}]×[0,${fmt(p.Ly)}], unit thickness; ${p.nx}×${p.ny} Q4 elements, ${N} nodes. Kₓₓ=${fmt(p.Kxx)}, Kᵧᵧ=${fmt(p.Kyy)}, C=ρcₚ=${fmt(p.C)}, Q=${fmt(p.Q)}, T₀=${fmt(p.T0)}. The program performs no unit conversion; one consistent unit system is required.</p><div class="matrix"><table><tbody>${bcs}</tbody></table></div><p>n is outward. The FEM LAB input qᵢₙ=(D∇T)·n is positive into Ω. The book's outward heat flux is q_book=−qᵢₙ. For convection qᵢₙ=h(T∞−T).</p></details>
      <details open><summary>2. Governing equation and weak form</summary><div class="math">C ∂T/∂t = ∂/∂x(Kₓₓ ∂T/∂x)+∂/∂y(Kᵧᵧ ∂T/∂y)+Q</div><p>Multiply by w and integrate over Ω. Green's identity, with the inward-flux convention above, gives:</p><div class="math">∫Ω Cw Tₜ dΩ + ∫Ω ∇w·D∇T dΩ + ∫ΓR h wT dΓ = ∫Ω wQ dΩ + ∫ΓN wqᵢₙ dΓ + ∫ΓR hwT∞ dΓ.</div><p>With T_h=ΣNⱼTⱼ and w=Nᵢ: M Ṫ+(K+H)T=F(t).</p><div class="math">Mᵢⱼ=∫Ω C NᵢNⱼ dΩ; Kᵢⱼ=∫Ω (KₓₓNᵢ,ₓNⱼ,ₓ+KᵧᵧNᵢ,ᵧNⱼ,ᵧ)dΩ.</div></details>
      <details><summary>3. Q4 basis, element integrals and source</summary><p>Natural coordinates ξ,η∈[−1,1], node order counter-clockwise from bottom-left:</p><div class="math">N₁=(1−ξ)(1−η)/4, N₂=(1+ξ)(1−η)/4, N₃=(1+ξ)(1+η)/4, N₄=(1−ξ)(1+η)/4.</div><p>On an axis-aligned rectangle J=diag(hₓ/2,hᵧ/2), detJ=hₓhᵧ/4. Each M and K entry is integrated with the tensor 2×2 Gauss rule (ξ,η=±1/√3; weights 1,1), exact for constant coefficients on this element. Boundary mass/load integrals use two-point Gauss. Uniform Q gives fᵉ=Q hₓhᵧ[1,1,1,1]ᵀ/4.</p><p>Representative element matrices computed for this input:</p><h3>Mᵉ</h3>${matrixTable(localM, 4)}<h3>Kᵉ</h3>${matrixTable(localK, 4)}<p>Robin edge: Hᵉ=h∫NᵀN ds and f∞ᵉ=hT∞∫Nᵀds. Neumann edge: fᵉ=qᵢₙ∫Nᵀds. The same local Q4 form is assembled for each element; the table below makes the connectivity explicit.</p><div class="nodes"><table><thead><tr><th>Element</th><th>Global nodes (1-based)</th></tr></thead><tbody>${mapRows}</tbody></table></div>${a.elements.length > 12 ? '<p class="note">Only the first 12 connectivity rows are displayed.</p>' : ''}</details>
      <details><summary>4. Assembly and θ time step</summary><p>Element entries add to global positions through the listed local-to-global map. Dirichlet rows and columns are symmetrically eliminated; known values move to the right-hand side.</p><div class="math">[M+θΔt(K+H)]Tⁿ⁺¹=[M−(1−θ)Δt(K+H)]Tⁿ+ΔtF, &nbsp; θ=${fmt(p.theta)}, Δt=${fmt(p.dt)}.</div><p>Backward Euler is θ=1; Crank–Nicolson is θ=1/2. The first release restricts θ to [1/2,1], uses consistent capacity, and reuses one banded Cholesky factorization for all steps.</p><p>Displayed system is the final step, n=${step.step - 1}→${step.step}, t=${fmt(step.t0)}→${fmt(step.t1)}. Its right side includes the carried state and ΔtF; fixed rows are shown after elimination.</p><h3>Constrained left matrix</h3>${matrixTable(denseA, 18)}<h3>Constrained right side</h3><div class="nodes"><table><tbody>${rhsTable.map(([i, v]) => `<tr><td>${i}</td><td>${fmt(v)}</td></tr>`).join('')}</tbody></table></div></details>
      <details open><summary>5. Results and balance</summary><p>Temperature at the final computed time t=${fmt(p.tEnd)}. Intermediate frames are the actual θ-method time levels; the view does not invent in-between states.</p><div class="nodes"><table><thead><tr><th>Node</th><th>y</th><th>x</th><th>T</th></tr></thead><tbody>${nodeRows}</tbody></table></div><p>Stored energy per unit thickness is E=1ᵀMT. The balance includes source, prescribed inward flux, Robin exchange and the Dirichlet contribution from the constrained-row residual. A small balance residual is an algebraic consistency check; the Dirichlet heat is residual-derived and is not independent evidence.</p><div class="nodes"><table><thead><tr><th>Step</th><th>ΔE/Δt</th><th>Source</th><th>Total boundary in</th><th>Mismatch</th></tr></thead><tbody>${balances}</tbody></table></div><p>Maximum free-row relative step residual: ${step.residual.toExponential(3)}. This checks the solved discrete equations, not discretization accuracy.</p></details>
      <details><summary>6. Verification evidence and limits</summary><p>For this run, the element quadrature is exact for constant coefficients and rectangular Q4 elements. The global solve is checked by free-row residual and discrete energy balance. The test suite separately checks exact local matrices and the book's §5.10 fin benchmark against scikit-fem and the published table.</p><p>No general error norm is reported unless an independently specified exact solution is available. The book's fin table is a coarse numerical comparison, not an exact solution. Mesh convergence, arbitrary geometries, triangles, variable coefficients, time-varying data, nonlinear materials, radiation and explicit θ&lt;1/2 are outside this first release.</p></details>`;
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
      $('count').textContent = `${result.problem.nodeCount} / ${result.problem.nx * result.problem.ny}`;
      $('status').textContent = `Solved ${result.problem.steps} θ-method steps. Field values are computed Q4 interpolation; arrows are −D∇T.`;
      $('sheet').innerHTML = reportHTML(result);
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
