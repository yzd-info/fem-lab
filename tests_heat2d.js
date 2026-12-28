/* 2D heat conduction tests. References are closed-form Q4 integrals, conservation identities and Pepper–Heinrich §5.10. */
'use strict';
const fs = require('fs');
const X = require('./heat2d_core.js');
let failures = 0, checks = 0;

// Neden: tests report all numerical conditions so a failed invariant is directly diagnosable.
function check(name, ok, detail = '') {
  checks++;
  if (ok) console.log(`OK   ${name}`);
  else { failures++; console.log(`FAIL ${name}${detail ? ` — ${detail}` : ''}`); }
}

// Neden: a normalized model factory keeps every perturbation tied to the same validated test problem.
function problem(changes = {}) {
  return {
    Lx: 1, Ly: 1, nx: 1, ny: 1, Kxx: 1, Kyy: 1, C: 1, Q: 0, T0: 300,
    dt: 0.1, tEnd: 0.2, theta: 0.5,
    boundaries: { left: { type: 'insulated' }, right: { type: 'insulated' }, bottom: { type: 'insulated' }, top: { type: 'insulated' } },
    ...changes
  };
}

// Neden: known local matrices detect shape, Jacobian, quadrature and symmetric-storage errors independently of a solve.
function maxDiff(A, B) {
  let d = 0;
  for (let i = 0; i < A.length; i++) for (let j = 0; j < A[i].length; j++) d = Math.max(d, Math.abs(A[i][j] - B[i][j]));
  return d;
}

// Neden: test-only dense expansion makes global assembly and symmetry visible without sharing the solver's storage path.
function dense(matrix) {
  return Array.from({ length: matrix.size }, (_, i) => Array.from({ length: matrix.size }, (_, j) => matrix.get(i, j)));
}

const local = X.elementMatrices(X.validate(problem()));
const Mref = [[4, 2, 1, 2], [2, 4, 2, 1], [1, 2, 4, 2], [2, 1, 2, 4]].map((r) => r.map((v) => v / 36));
const Kref = [[4, -1, -2, -1], [-1, 4, -1, -2], [-2, -1, 4, -1], [-1, -2, -1, 4]].map((r) => r.map((v) => v / 6));
check('unit-square Q4 consistent capacity matrix equals exact rational integral', maxDiff(local.M, Mref) < 2e-15, `${maxDiff(local.M, Mref)}`);
check('unit-square Q4 conduction matrix equals exact rational integral', maxDiff(local.K, Kref) < 2e-15, `${maxDiff(local.K, Kref)}`);
const anisotropic = X.elementMatrices(X.validate(problem({ Kxx: 3, Kyy: 5 })));
const anisotropicRef = [[8 / 3, -1 / 6, -4 / 3, -7 / 6], [-1 / 6, 8 / 3, -7 / 6, -4 / 3],
  [-4 / 3, -7 / 6, 8 / 3, -1 / 6], [-7 / 6, -4 / 3, -1 / 6, 8 / 3]];
check('anisotropic Q4 conduction matrix matches exact Kxx/Kyy integral', maxDiff(anisotropic.K, anisotropicRef) < 3e-15, `${maxDiff(anisotropic.K, anisotropicRef)}`);
check('local shape functions form a partition of unity at an interior point', Math.abs(X.shape(0.31, -0.27).N.reduce((a, b) => a + b, 0) - 1) < 2e-15);

const triInput = problem({ elementType: 'T3', Kxx: 2, Kyy: 3, C: 1, nx: 1, ny: 1 });
const triLocal = X.triangleMatrices(X.validate(triInput), [[0, 0], [1, 0], [1, 1]]);
const triKRef = [[1, -1, 0], [-1, 2.5, -1.5], [0, -1.5, 1.5]];
const triMRef = [[2, 1, 1], [1, 2, 1], [1, 1, 2]].map((row) => row.map((v) => v / 24));
check('T3 triangle conductivity matrix matches its closed-form area-coordinate integral', maxDiff(triLocal.K, triKRef) < 2e-15);
check('T3 consistent capacity matrix matches A/12 times [2,1,1]', maxDiff(triLocal.M, triMRef) < 2e-15);
const triMesh = X.assemble(X.validate(problem({ elementType: 'T3', nx: 2, ny: 3, Q: 8 })));
check('T3 structured mesh splits every rectangle into two positively oriented triangles', triMesh.elements.length === 12 && triMesh.elements.every((e) => e.type === 'T3' && e.area > 0));
check('T3 source vector integrates to Q times the rectangle area', Math.abs(triMesh.F.reduce((a, b) => a + b, 0) - 8) < 2e-14);
const triAffine = X.validate(problem({ elementType: 'T3', nx: 2, ny: 2 }));
const triAssembly = X.assemble(triAffine);
const affineNodal = Float64Array.from({ length: triAffine.nodeCount }, (_, id) => {
  const x = id % (triAffine.nx + 1) * triAffine.Lx / triAffine.nx;
  const y = Math.floor(id / (triAffine.nx + 1)) * triAffine.Ly / triAffine.ny;
  return 2 + 3 * x - 4 * y;
});
const affineProbe = X.evaluate(triAffine, triAssembly, affineNodal, 0.37, 0.61);
check('T3 interpolation reproduces affine temperature and constant gradient exactly',
  Math.abs(affineProbe.temperature - (2 + 3 * 0.37 - 4 * 0.61)) < 2e-14 && maxDiff([affineProbe.grad], [[3, -4]]) < 2e-14);
const triPlus = X.solve(problem({ elementType: 'T3', nx: 2, ny: 2, Q: 5, tEnd: 0.4 }));
check('T3 insulated uniform source follows the exact spatially uniform Q t/C evolution',
  triPlus.frames.at(-1).every((v) => Math.abs(v - 302) < 2e-12) && Math.abs(triPlus.balance.at(-1).mismatch) < 1e-10);

const assembled = X.assemble(X.validate(problem({ nx: 2, ny: 2 })));
const KM = dense(assembled.K), MM = dense(assembled.M);
check('assembled matrices remain symmetric with no doubled off-diagonal terms', maxDiff(KM, KM[0].map((_, j) => KM.map((r) => r[j]))) < 2e-15 && maxDiff(MM, MM[0].map((_, j) => MM.map((r) => r[j]))) < 2e-15);
const sourceAssembly = X.assemble(X.validate(problem({ nx: 2, ny: 2, Q: 8 })));
check('constant-source Q4 vector integrates to total source power', Math.abs(sourceAssembly.F.reduce((a, b) => a + b, 0) - 8) < 2e-14);
const fluxAssembly = X.assemble(X.validate(problem({ boundaries: { left: { type: 'flux', value: 7 } } })));
check('inward Neumann load integrates to q times boundary length', Math.abs(fluxAssembly.F.reduce((a, b) => a + b, 0) - 7) < 2e-14);
const robinAssembly = X.assemble(X.validate(problem({ boundaries: { right: { type: 'robin', h: 6, ambient: 100 } } })));
check('Robin edge matrix and ambient load integrate to hL and hT∞L', Math.abs(dense(robinAssembly.H).flat().reduce((a, b) => a + b, 0) - 6) < 2e-14 && Math.abs(robinAssembly.F.reduce((a, b) => a + b, 0) - 600) < 2e-12);

const plus = X.solve(problem({ Q: 5, tEnd: 0.4 }));
const minus = X.solve(problem({ Q: -5, tEnd: 0.4 }));
check('positive uniform source raises an insulated uniform state by Q t / C', plus.frames.at(-1).every((v) => Math.abs(v - 302) < 2e-12));
check('negative uniform source lowers an insulated uniform state by Q t / C', minus.frames.at(-1).every((v) => Math.abs(v - 298) < 2e-12));
check('source sign perturbation is observable in all nodal temperatures', plus.frames.at(-1).every((v, i) => v > minus.frames.at(-1)[i]));
check('insulated uniform-source discrete energy balance closes to rounding', Math.abs(plus.balance.at(-1).mismatch) < 1e-10);

const robin = X.solve(problem({
  boundaries: { left: { type: 'dirichlet', value: 400 }, right: { type: 'robin', h: 20, ambient: 300 }, bottom: { type: 'insulated' }, top: { type: 'insulated' } }
}));
check('Robin edge has the correct sign: ambient below fixed wall extracts heat', robin.balance.at(-1).convectionIn < 0);
check('Dirichlet heat is a residual-derived balance contribution and closes the balance', Math.abs(robin.balance.at(-1).mismatch) < 1e-10 && Number.isFinite(robin.balance.at(-1).dirichletIn));
check('free-row discrete time-step residual is small', robin.selected.residual < 1e-12, `${robin.selected.residual}`);

const book = X.solve({
  Lx: 1, Ly: 1, nx: 3, ny: 2, Kxx: 15, Kyy: 15, C: 1, Q: 0, T0: 0,
  dt: 0.01, tEnd: 0.21, theta: 1,
  boundaries: { left: { type: 'dirichlet', value: 1000 }, right: { type: 'robin', h: 120, ambient: 1500 },
    bottom: { type: 'robin', h: 120, ambient: 1500 }, top: { type: 'robin', h: 120, ambient: 1500 } }
});
const expectedBookRows = [
  [1000, 1447.18, 1467.48, 1493.81],
  [1000, 1207.86, 1401.87, 1477.81],
  [1000, 1447.18, 1467.48, 1493.81]
];
let bookDiff = 0;
for (let j = 0; j <= 2; j++) for (let i = 0; i <= 3; i++) bookDiff = Math.max(bookDiff, Math.abs(book.frames.at(-1)[j * 4 + i] - expectedBookRows[j][i]));
check('Pepper–Heinrich §5.10 12-node rectangular fin reproduces published Q4 nodal table', bookDiff < 0.03, `max absolute difference ${bookDiff}`);
check('book fin has 21 time steps and the reported last system is step 21', book.problem.steps === 21 && book.selected.step === 21);
check('book fin energy balance closes and each free equation is solved', Math.abs(book.balance.at(-1).mismatch) < 1e-7 && book.selected.residual < 1e-12);

const uiSource = fs.readFileSync(require.resolve('./heat2d_ui.js'), 'utf8');
check('solution-sheet rows preserve strings when reading Float64Array frames',
  /Array\.from\(r\.frames\[p\.steps\],/.test(uiSource) && !/r\.frames\[p\.steps\]\.map\(/.test(uiSource));
check('2D UI exposes T3 and Q4 and passes the selected element to the engine',
  /id="elementType"/.test(fs.readFileSync(require.resolve('./heat2d.html'), 'utf8')) && /elementType: \$\('elementType'\)\.value/.test(uiSource));
check('T3 mesh drawing includes the documented cell diagonal', /result\.problem\.elementType === 'T3'/.test(uiSource) && /mapPoint\(\(i \+ 1\)/.test(uiSource));
check('solution sheet documents T3 area-coordinate shape and closed-form integrals',
  /Nᵢ=\(aᵢ\+bᵢx\+cᵢy\)\/\(2Aₑ\)/.test(uiSource) && /Aₑ\(1\+δᵢⱼ\)\/12/.test(uiSource));
check('solution sheet provides an actual LaTeX source download from computed results',
  /function latexDocument\(r\)/.test(uiSource) && /new Blob\(\[latexDocument\(result\)\]/.test(uiSource));

for (const [name, input] of [
  ['theta below supported unconditional-stability range', problem({ theta: 0.49 })],
  ['noninteger step count', problem({ tEnd: 0.25 })],
  ['zero conductivity', problem({ Kxx: 0 })],
  ['oversized mesh', problem({ nx: 32, ny: 32 })],
  ['nonfinite source', problem({ Q: Infinity })],
  ['conflicting corner temperatures', problem({ boundaries: { left: { type: 'dirichlet', value: 0 }, bottom: { type: 'dirichlet', value: 1 } } })]
]) {
  let rejected = false;
  try { X.solve(input); } catch (_) { rejected = true; }
  check(`invalid input rejected: ${name}`, rejected);
}

console.log(`\n${checks} checks · ${failures} failed`);
process.exit(failures ? 1 : 0);
