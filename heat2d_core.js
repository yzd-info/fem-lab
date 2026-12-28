/* =====================================================================
   heat2d_core.js — FEM LAB: 2D transient heat conduction on a rectangular Q4 mesh.

   PURPOSE: keep the first 2D model small enough to inspect element by element while solving a real
   time-dependent conduction problem. This module is DOM-free so the same numerical path is testable in Node.

   MODEL (unit thickness): C T_t = div(D grad T) + Q,
   D = diag(Kxx, Kyy), C = rho c_p. The inward boundary heat flux is
   q_in = (D grad T)·n. For convection q_in = h(T_inf - T), which adds H to the left and h T_inf to F.
   The book writes outward heat flux q_book = -(D grad T)·n, hence q_in = -q_book.

   Q4 uses bilinear N_i on [-1,1]^2 and 2x2 Gauss integration; the rectangular Jacobian is constant.
   Global matrices use symmetric lower-band storage and a banded Cholesky solve. No dense global solve,
   external package, or production 1D solver is used.
   ===================================================================== */
(function (root, factory) {
  const api = factory();
  if (typeof module !== 'undefined' && module.exports) module.exports = api;
  if (root) root.FEMHeat2D = api;
})(typeof globalThis !== 'undefined' ? globalThis : this, function () {
  'use strict';

  const MAX_NODES = 400;
  const MAX_STEPS = 2000;
  const GAUSS = [-1 / Math.sqrt(3), 1 / Math.sqrt(3)];
  const SIGNS = [[-1, -1], [1, -1], [1, 1], [-1, 1]];

  // Neden: tüm kullanıcı girdileri tek noktada sonlu, pozitiflik ve ayrık ağ koşullarına göre kapatılır.
  function validate(input) {
    const finite = (name, value, positive = false, nonnegative = false) => {
      const v = Number(value);
      if (!Number.isFinite(v) || (positive && v <= 0) || (nonnegative && v < 0)) {
        throw new Error(`${name} must be ${positive ? 'positive' : 'finite'}${nonnegative ? ' and nonnegative' : ''}.`);
      }
      return v;
    };
    const integer = (name, value, min, max) => {
      const v = Number(value);
      if (!Number.isInteger(v) || v < min || v > max) throw new Error(`${name} must be an integer from ${min} to ${max}.`);
      return v;
    };
    if (!input || typeof input !== 'object') throw new Error('A problem object is required.');
    const p = {
      elementType: input.elementType || 'Q4',
      Lx: finite('Lx', input.Lx, true), Ly: finite('Ly', input.Ly, true),
      nx: integer('nx', input.nx, 1, 32), ny: integer('ny', input.ny, 1, 32),
      Kxx: finite('Kxx', input.Kxx, true), Kyy: finite('Kyy', input.Kyy, true),
      C: finite('C', input.C, true), Q: finite('Q', input.Q),
      T0: finite('T0', input.T0), dt: finite('dt', input.dt, true),
      tEnd: finite('tEnd', input.tEnd, true), theta: finite('theta', input.theta)
    };
    if (!['Q4', 'T3'].includes(p.elementType)) throw new Error('Element type must be Q4 or T3.');
    if (p.theta < 0.5 || p.theta > 1) throw new Error('For this first 2D release, theta must be in [0.5, 1].');
    const steps = Math.round(p.tEnd / p.dt);
    if (steps < 1 || steps > MAX_STEPS || Math.abs(steps * p.dt - p.tEnd) > 1e-10 * Math.max(p.tEnd, 1)) {
      throw new Error(`tEnd must be an integer multiple of dt with 1 to ${MAX_STEPS} steps.`);
    }
    p.steps = steps;
    p.nodeCount = (p.nx + 1) * (p.ny + 1);
    if (p.nodeCount > MAX_NODES) throw new Error(`The mesh has ${p.nodeCount} nodes; the limit is ${MAX_NODES}.`);
    p.boundaries = {};
    for (const side of ['left', 'right', 'bottom', 'top']) {
      const raw = input.boundaries && input.boundaries[side] ? input.boundaries[side] : { type: 'insulated' };
      if (!['dirichlet', 'flux', 'robin', 'insulated'].includes(raw.type)) throw new Error(`Unsupported boundary type on ${side}.`);
      const bc = { type: raw.type };
      if (bc.type === 'dirichlet') bc.value = finite(`${side} temperature`, raw.value);
      if (bc.type === 'flux') bc.value = finite(`${side} inward heat flux`, raw.value);
      if (bc.type === 'robin') {
        bc.h = finite(`${side} h`, raw.h, true);
        bc.ambient = finite(`${side} ambient temperature`, raw.ambient);
      }
      p.boundaries[side] = bc;
    }
    return p;
  }

  // Neden: Q4 temel fonksiyonlarını ve doğal koordinat türevlerini tek biçimde kullanmak integral hatalarını azaltır.
  function shape(xi, eta) {
    const N = SIGNS.map(([a, b]) => (1 + a * xi) * (1 + b * eta) / 4);
    const dXi = SIGNS.map(([a, b]) => a * (1 + b * eta) / 4);
    const dEta = SIGNS.map(([a, b]) => b * (1 + a * xi) / 4);
    return { N, dXi, dEta };
  }

  // Neden: row-major numbering makes every Q4 coupling fit a predictable narrow global band.
  function nodeId(i, j, nx) { return j * (nx + 1) + i; }

  // Neden: a single storage accessor preserves symmetry and bounds memory by mesh bandwidth.
  function band(size, width, values) {
    const data = values || new Float64Array(size * (width + 1));
    return {
      size, width, data,
      get(i, j) {
        if (i < j) [i, j] = [j, i];
        return i - j > width ? 0 : data[i * (width + 1) + i - j];
      },
      add(i, j, value) {
        if (i < j) [i, j] = [j, i];
        if (i - j > width) throw new Error('Band storage invariant failed.');
        data[i * (width + 1) + i - j] += value;
      },
      set(i, j, value) {
        if (i < j) [i, j] = [j, i];
        if (i - j > width) {
          if (value !== 0) throw new Error('Band storage invariant failed.');
          return;
        }
        data[i * (width + 1) + i - j] = value;
      },
      clone() { return band(size, width, new Float64Array(data)); }
    };
  }

  // Neden: each rectangular element uses the book's bilinear reference shape with an explicit constant Jacobian.
  function elementMatrices(p) {
    const hx = p.Lx / p.nx, hy = p.Ly / p.ny, detJ = hx * hy / 4;
    const M = Array.from({ length: 4 }, () => new Float64Array(4));
    const K = Array.from({ length: 4 }, () => new Float64Array(4));
    for (const xi of GAUSS) for (const eta of GAUSS) {
      const q = shape(xi, eta);
      const gx = q.dXi.map((v) => 2 * v / hx), gy = q.dEta.map((v) => 2 * v / hy);
      for (let i = 0; i < 4; i++) for (let j = 0; j < 4; j++) {
        M[i][j] += p.C * q.N[i] * q.N[j] * detJ;
        K[i][j] += (p.Kxx * gx[i] * gx[j] + p.Kyy * gy[i] * gy[j]) * detJ;
      }
    }
    return { M, K, hx, hy, detJ };
  }

  // Neden: T3 integrallerini alan koordinatlarından kapalı biçimde kurmak, üçgen eleman için sayısal quadrature'a gerek bırakmaz.
  function triangleMatrices(p, points) {
    const [[x1, y1], [x2, y2], [x3, y3]] = points;
    const det = (x2 - x1) * (y3 - y1) - (x3 - x1) * (y2 - y1);
    if (!(det > 0)) throw new Error('Triangle nodes must be counter-clockwise and have positive area.');
    const area = det / 2;
    const bx = [y2 - y3, y3 - y1, y1 - y2];
    const by = [x3 - x2, x1 - x3, x2 - x1];
    const M = Array.from({ length: 3 }, (_, i) => Float64Array.from({ length: 3 }, (_, j) => p.C * area * (i === j ? 2 : 1) / 12));
    const K = Array.from({ length: 3 }, (_, i) => Float64Array.from({ length: 3 }, (_, j) =>
      (p.Kxx * bx[i] * bx[j] + p.Kyy * by[i] * by[j]) / (4 * area)));
    return { M, K, area, det, bx, by };
  }

  // Neden: rectangle corners and row-major numbering define one reproducible structured mesh before either element family is assembled.
  function cellPoint(i, j, p) { return [i * p.Lx / p.nx, j * p.Ly / p.ny]; }

  // Neden: edge contributions use two-point Gauss integration, exact for the Q4 boundary products.
  function edgeIntegral(length, callback) {
    let out = 0;
    for (const s of GAUSS) {
      const N = [(1 - s) / 2, (1 + s) / 2];
      out += callback(N) * length / 2;
    }
    return out;
  }

  // Neden: one assembly routine is the numerical definition shared by the solver and report diagnostics.
  function assemble(p) {
    const n = p.nodeCount, width = p.nx + 2;
    const M = band(n, width), K = band(n, width), H = band(n, width);
    const F = new Float64Array(n), dirichlet = new Map(), elements = [];
    let local = p.elementType === 'Q4' ? elementMatrices(p) : null;
    for (let j = 0; j < p.ny; j++) for (let i = 0; i < p.nx; i++) {
      const bl = nodeId(i, j, p.nx), br = nodeId(i + 1, j, p.nx), tr = nodeId(i + 1, j + 1, p.nx), tl = nodeId(i, j + 1, p.nx);
      const cell = p.elementType === 'Q4' ? [{ ids: [bl, br, tr, tl], local }] : [
        { ids: [bl, br, tr], local: triangleMatrices(p, [cellPoint(i, j, p), cellPoint(i + 1, j, p), cellPoint(i + 1, j + 1, p)]) },
        { ids: [bl, tr, tl], local: triangleMatrices(p, [cellPoint(i, j, p), cellPoint(i + 1, j + 1, p), cellPoint(i, j + 1, p)]) }
      ];
      for (const item of cell) {
        const ids = item.ids, e = item.local, count = ids.length;
        const localSource = Float64Array.from({ length: count }, () => p.elementType === 'Q4' ? p.Q * e.detJ : p.Q * e.area / 3);
        elements.push({ i, j, ids, type: p.elementType, area: e.area || e.detJ * 4, localM: e.M, localK: e.K, localSource });
        for (let a = 0; a < count; a++) {
          F[ids[a]] += p.elementType === 'Q4' ? p.Q * e.detJ : p.Q * e.area / 3;
          for (let b = 0; b <= a; b++) { M.add(ids[a], ids[b], e.M[a][b]); K.add(ids[a], ids[b], e.K[a][b]); }
        }
      }
    }
    if (p.elementType === 'T3') local = triangleMatrices(p, [cellPoint(0, 0, p), cellPoint(1, 0, p), cellPoint(1, 1, p)]);
    const edgeNodes = {
      left: Array.from({ length: p.ny }, (_, j) => [nodeId(0, j, p.nx), nodeId(0, j + 1, p.nx)]),
      right: Array.from({ length: p.ny }, (_, j) => [nodeId(p.nx, j, p.nx), nodeId(p.nx, j + 1, p.nx)]),
      bottom: Array.from({ length: p.nx }, (_, i) => [nodeId(i, 0, p.nx), nodeId(i + 1, 0, p.nx)]),
      top: Array.from({ length: p.nx }, (_, i) => [nodeId(i, p.ny, p.nx), nodeId(i + 1, p.ny, p.nx)])
    };
    const edgeLength = { left: p.Ly / p.ny, right: p.Ly / p.ny, bottom: p.Lx / p.nx, top: p.Lx / p.nx };
    for (const side of Object.keys(edgeNodes)) {
      const bc = p.boundaries[side];
      for (const ids of edgeNodes[side]) {
        if (bc.type === 'dirichlet') {
          for (const id of ids) {
            if (dirichlet.has(id) && Math.abs(dirichlet.get(id) - bc.value) > 1e-12 * Math.max(1, Math.abs(bc.value))) {
              throw new Error('Different prescribed temperatures meet at a corner.');
            }
            dirichlet.set(id, bc.value);
          }
        } else if (bc.type === 'flux') {
          for (const s of GAUSS) {
            const N = [(1 - s) / 2, (1 + s) / 2];
            F[ids[0]] += N[0] * bc.value * edgeLength[side] / 2;
            F[ids[1]] += N[1] * bc.value * edgeLength[side] / 2;
          }
        } else if (bc.type === 'robin') {
          for (let a = 0; a < 2; a++) for (let b = 0; b <= a; b++) {
            const integral = edgeIntegral(edgeLength[side], (N) => N[a] * N[b]);
            H.add(ids[a], ids[b], bc.h * integral);
          }
          for (let a = 0; a < 2; a++) F[ids[a]] += bc.h * bc.ambient * edgeIntegral(edgeLength[side], (N) => N[a]);
        }
      }
    }
    return { M, K, H, F, dirichlet, elements, edgeNodes, local, width };
  }

  // Neden: banded Cholesky exploits the SPD capacity-plus-conduction matrix without a dense global solve.
  function factor(matrix) {
    const n = matrix.size, w = matrix.width, L = band(n, w);
    for (let i = 0; i < n; i++) {
      for (let j = Math.max(0, i - w); j <= i; j++) {
        let value = matrix.get(i, j);
        const first = Math.max(0, i - w, j - w);
        for (let k = first; k < j; k++) value -= L.get(i, k) * L.get(j, k);
        if (i === j) {
          if (!(value > 0) || !Number.isFinite(value)) throw new Error(`The reduced system is not positive definite at row ${i}.`);
          L.set(i, j, Math.sqrt(value));
        } else L.set(i, j, value / L.get(j, j));
      }
    }
    return L;
  }

  // Neden: triangular solves reuse the one factorization for every time level.
  function solveFactored(L, b) {
    const n = L.size, w = L.width, y = new Float64Array(n), x = new Float64Array(n);
    for (let i = 0; i < n; i++) {
      let v = b[i];
      for (let j = Math.max(0, i - w); j < i; j++) v -= L.get(i, j) * y[j];
      y[i] = v / L.get(i, i);
    }
    for (let i = n - 1; i >= 0; i--) {
      let v = y[i];
      for (let j = i + 1; j <= Math.min(n - 1, i + w); j++) v -= L.get(j, i) * x[j];
      x[i] = v / L.get(i, i);
    }
    return x;
  }

  // Neden: matrix-vector products visit only the assembled band, so time marching scales with the structured mesh.
  function multiply(A, x) {
    const out = new Float64Array(A.size), w = A.width;
    for (let i = 0; i < A.size; i++) {
      for (let j = Math.max(0, i - w); j <= Math.min(A.size - 1, i + w); j++) out[i] += A.get(i, j) * x[j];
    }
    return out;
  }

  // Neden: this helper forms the exact θ left matrix and carried matrix once, avoiding per-step assembly drift.
  function timeMatrices(a, p) {
    const A = band(a.M.size, a.width), B = band(a.M.size, a.width);
    for (let i = 0; i < A.size; i++) for (let j = Math.max(0, i - A.width); j <= i; j++) {
      const g = a.K.get(i, j) + a.H.get(i, j);
      A.set(i, j, a.M.get(i, j) + p.theta * p.dt * g);
      B.set(i, j, a.M.get(i, j) - (1 - p.theta) * p.dt * g);
    }
    return { A, B };
  }

  // Neden: Dirichlet data are imposed by symmetric elimination, preserving the SPD solve and boundary values.
  function applyDirichlet(A, rhs, fixed) {
    const out = A.clone();
    for (const [node, value] of fixed) {
      for (let i = Math.max(0, node - out.width); i <= Math.min(out.size - 1, node + out.width); i++) {
        if (i !== node) {
          rhs[i] -= out.get(i, node) * value;
          out.set(i, node, 0);
        }
      }
    }
    for (const [node, value] of fixed) { out.set(node, node, 1); rhs[node] = value; }
    return out;
  }

  // Neden: edge interpolation supplies field probes and flux vectors from the actual Q4 finite element field.
  function evaluate(p, mesh, T, x, y) {
    const xx = Math.max(0, Math.min(p.Lx, x)), yy = Math.max(0, Math.min(p.Ly, y));
    const i = Math.min(p.nx - 1, Math.floor(xx / (p.Lx / p.nx)));
    const j = Math.min(p.ny - 1, Math.floor(yy / (p.Ly / p.ny)));
    if (p.elementType === 'T3') {
      const r = xx / (p.Lx / p.nx) - i, s = yy / (p.Ly / p.ny) - j;
      const bl = nodeId(i, j, p.nx), br = nodeId(i + 1, j, p.nx), tr = nodeId(i + 1, j + 1, p.nx), tl = nodeId(i, j + 1, p.nx);
      const ids = s <= r ? [bl, br, tr] : [bl, tr, tl];
      const points = ids.map((id) => [id % (p.nx + 1) * p.Lx / p.nx, Math.floor(id / (p.nx + 1)) * p.Ly / p.ny]);
      const e = triangleMatrices(p, points), area2 = e.det;
      const [x1, y1] = points[0], [x2, y2] = points[1], [x3, y3] = points[2];
      const N = [((x2-x)*(y3-y) - (x3-x)*(y2-y))/area2, ((x3-x)*(y1-y) - (x1-x)*(y3-y))/area2, ((x1-x)*(y2-y) - (x2-x)*(y1-y))/area2];
      const gx = e.bx.map((v) => v / area2), gy = e.by.map((v) => v / area2);
      let temperature = 0, tx = 0, ty = 0;
      for (let a = 0; a < 3; a++) { temperature += N[a] * T[ids[a]]; tx += gx[a] * T[ids[a]]; ty += gy[a] * T[ids[a]]; }
      return { temperature, grad: [tx, ty], flux: [-p.Kxx * tx, -p.Kyy * ty] };
    }
    const xi = 2 * (xx / (p.Lx / p.nx) - i) - 1, eta = 2 * (yy / (p.Ly / p.ny) - j) - 1;
    const ids = [nodeId(i, j, p.nx), nodeId(i + 1, j, p.nx), nodeId(i + 1, j + 1, p.nx), nodeId(i, j + 1, p.nx)];
    const q = shape(xi, eta), gx = q.dXi.map((v) => 2 * v / (p.Lx / p.nx)), gy = q.dEta.map((v) => 2 * v / (p.Ly / p.ny));
    let temperature = 0, tx = 0, ty = 0;
    for (let a = 0; a < 4; a++) { temperature += q.N[a] * T[ids[a]]; tx += gx[a] * T[ids[a]]; ty += gy[a] * T[ids[a]]; }
    return { temperature, grad: [tx, ty], flux: [-p.Kxx * tx, -p.Kyy * ty] };
  }

  // Neden: energy and boundary rates make the conservation diagnostic interpretable in the same units as the model.
  function energy(p, a, T) {
    const ones = new Float64Array(T.length).fill(1), mT = multiply(a.M, T);
    return ones.reduce((sum, _, i) => sum + mT[i], 0);
  }

  // Neden: solve returns the exact frames, chosen-step algebra and checks needed by the view and teaching report.
  function solve(input) {
    const p = validate(input), a = assemble(p), { A, B } = timeMatrices(a, p);
    const fixed = a.dirichlet;
    const Aconstrained = applyDirichlet(A, new Float64Array(p.nodeCount), fixed);
    const L = factor(Aconstrained);
    let T = new Float64Array(p.nodeCount).fill(p.T0);
    for (const [node, value] of fixed) T[node] = value;
    const frames = [new Float64Array(T)], times = [0], records = [], energyValues = [energy(p, a, T)];
    for (let step = 1; step <= p.steps; step++) {
      const carried = multiply(B, T), rhs = new Float64Array(p.nodeCount);
      for (let i = 0; i < rhs.length; i++) rhs[i] = carried[i] + p.dt * a.F[i];
      const raw = new Float64Array(rhs);
      for (const [node, value] of fixed) {
        for (let i = Math.max(0, node - A.width); i <= Math.min(A.size - 1, node + A.width); i++) {
          if (!fixed.has(i)) rhs[i] -= A.get(i, node) * value;
        }
        rhs[node] = value;
      }
      const next = solveFactored(L, rhs);
      let residual = 0, scale = 0;
      const lhs = multiply(A, next);
      for (let i = 0; i < next.length; i++) if (!fixed.has(i)) {
        residual = Math.max(residual, Math.abs(lhs[i] - raw[i]));
        scale = Math.max(scale, Math.abs(lhs[i]), Math.abs(raw[i]));
      }
      const e = energy(p, a, next);
      records.push({ step, t0: (step - 1) * p.dt, t1: step * p.dt, residual: residual / Math.max(scale, 1), previous: new Float64Array(T), next: new Float64Array(next), carried, rhs: new Float64Array(raw), energy0: energyValues.at(-1), energy1: e });
      T = next; frames.push(new Float64Array(T)); times.push(step * p.dt); energyValues.push(e);
    }
    return { problem: p, mesh: { nx: p.nx, ny: p.ny, nodes: p.nodeCount, elements: a.elements }, matrices: a, timeA: A, timeB: B,
      frames, times, records, energy: energyValues, selected: records[Math.max(0, records.length - 1)],
      elementMatrices: a.local, sample: (step, x, y) => evaluate(p, a, frames[step], x, y),
      balance: balance(p, a, frames, records) };
  }

  // Neden: the balance labels prescribed-Dirichlet heat as a residual-derived contribution, not independent evidence.
  function balance(p, a, frames, records) {
    return records.map((r, index) => {
      const thetaT = r.previous.map((v, i) => (1 - p.theta) * v + p.theta * r.next[i]);
      let fluxIn = 0, convectionIn = 0;
      const edgeNodes = a.edgeNodes;
      for (const side of Object.keys(edgeNodes)) {
        const bc = p.boundaries[side];
        const length = side === 'left' || side === 'right' ? p.Ly / p.ny : p.Lx / p.nx;
        for (const ids of edgeNodes[side]) {
          if (bc.type === 'flux') fluxIn += bc.value * length;
          if (bc.type === 'robin') {
            for (const s of GAUSS) {
              const N = [(1 - s) / 2, (1 + s) / 2];
              const Tb = N[0] * thetaT[ids[0]] + N[1] * thetaT[ids[1]];
              convectionIn += bc.h * (bc.ambient - Tb) * length / 2;
            }
          }
        }
      }
      const source = p.Q * p.Lx * p.Ly;
      const lhs = multiply(a.M, r.next.map((v, i) => (v - r.previous[i]) / p.dt));
      const gT = multiply(sumBands(a.K, a.H), thetaT);
      let dirichletIn = 0;
      for (let i = 0; i < p.nodeCount; i++) if (a.dirichlet.has(i)) dirichletIn += lhs[i] + gT[i] - a.F[i];
      const rate = (r.energy1 - r.energy0) / p.dt;
      const mismatch = rate - source - fluxIn - convectionIn - dirichletIn;
      return { step: index + 1, energyRate: rate, source, fluxIn, convectionIn, dirichletIn, mismatch };
    });
  }

  // Neden: the balance needs K+H but must not mutate either assembled operator.
  function sumBands(A, B) {
    const out = band(A.size, A.width);
    for (let i = 0; i < A.size; i++) for (let j = Math.max(0, i - A.width); j <= i; j++) out.set(i, j, A.get(i, j) + B.get(i, j));
    return out;
  }

  return { validate, shape, elementMatrices, triangleMatrices, assemble, factor, solveFactored, solve, evaluate, balance,
    MAX_NODES, MAX_STEPS, GAUSS };
});
