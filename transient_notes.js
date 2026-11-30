/* =====================================================================
   transient_notes.js — hata raporu için BAĞLAMA DUYARLI notlar (Faz 5). DOM'a dokunmaz, sayı hesaplamaz.
   Neden ayrı dosya: not kuralları arayüzden bağımsız sınanabilsin (tests_transient_teaching.js).
   KURAL: her not üç parçadır:
     observation  raporda zaten bulunan bir OLGU (sayı ya da işaret),
     possible     OLASI açıklamalar (teşhis değil; hiçbiri "neden budur" diye sunulmaz),
     test         kullanıcının bu açıklamaları kendisinin sınayabileceği yollar.
   Not çıkmaması çözümün doğru olduğu anlamına gelmez; ekran bunu ayrıca yazar.
   Girdi: report = { exactProblem, run, space, time } (transient_error.js çıktıları), norm = 'l2' | 'h1' | 'max',
   split = decompose(...)[l2 | h1] ya da null (yalnız splitStatus gösterime izin veriyorsa verilir).
   ===================================================================== */
(function (root) {
'use strict';

/* SEZGİSEL gösterim eşiği: son gözlenen mertebe kuramsal olandan bundan fazla ayrılıyorsa not gösterilir. Bir doğruluk
   ya da hata ölçütü DEĞİLDİR; yalnız notun görünüp görünmeyeceğini belirler. */
const DEVIATION = 0.2;
const NAMES = { space: 'Spatial study', time: 'Time study' };

function errorNotes(report, norm, split) {
  const { run, space, time, exactProblem } = report, notes = [];
  const add = (id, observation, possible, test) => notes.push({ id, observation, possible, test });
  const studies = [['space', space], ['time', time]].filter(([, s]) => s.available);

  if (exactProblem) add('exact-rejected', 'Your exact solution did not pass the checks and was not used.',
    ['the expression contains a typing mistake', 'it solves a different problem (α, a boundary value or the initial condition differs)', 'it varies too fast for the sampled finite difference checks'],
    ['read which check is named in the message above and compare it with your inputs']);

  if (!time.applicability.applicable) add('incompatible-data', `The initial and boundary data disagree: ${time.applicability.notes.join(' ')}`,
    ['the solution is then not smooth at t = 0, so the usual orders are not claimed', 'observed orders may be lower or irregular, especially for θ = 1/2'],
    ['make T₀ agree with the prescribed end values, run again and compare the observed orders']);

  if (time.points.some((q) => q.unstable)) add('unstable-step', 'At least one Δt of the time study is above the stability limit for θ < 1/2 on this mesh.',
    ['the step is too large for the stiffest mode that the mesh can represent'],
    ['compare Δt with the critical time step in the Analysis stage', 'choose a smaller Δt or θ ≥ 1/2']);

  const parts = [run.total, run.time, run.space].filter(Boolean);
  const points = studies.flatMap(([, s]) => s.points).filter((q) => q.status);
  const count = (status) => [...parts, ...points].filter((q) => q.status[norm] === status).length;
  const flagged = count('reference'), rounding = count('rounding');
  if (flagged) add('reference-flagged', `${flagged} value(s) in this norm are flagged †: the estimated reference uncertainty exceeds 2 % of the value. They are left out of the observed orders.`,
    ['the value is small compared with how much the reference still changes when it is coarsened', 'the compared mesh or time step is close to that of the reference'],
    ['if you know an exact solution, enter it', 'use fewer elements, so that the reference mesh is relatively finer', 'use fewer time steps, so that the time reference has more room to refine']);
  if (rounding) add('rounding-level', `${rounding} value(s) in this norm are at rounding level (marked r) and are left out of the observed orders.`,
    ['the exact solution may lie, or almost lie, in the finite element space', 'the solution may have decayed to a very small size by the final time'],
    ['try a shorter final time or data that the elements cannot represent exactly']);

  for (const [which, study] of studies) {
    const result = study.norms[norm], usable = result.rates.filter((r) => r !== null);
    if (!usable.length) {
      add(`no-rate-${which}`, `${NAMES[which]}: no observed order can be formed in this norm.`,
        ['fewer than two neighbouring values pass the acceptance criterion and lie above rounding level'],
        ['see the notes on flagged or rounding-level values']);
      continue;
    }
    if (!study.applicability.applicable) continue;
    if (!result.settled) add(`unsettled-${which}`, `${NAMES[which]}: ${usable.length < 2 ? 'only one observed order is available' : 'the last two observed orders do not agree within 0.1'}.`,
      ['the sizes may not yet be in the asymptotic range', 'the solution may be less smooth than the theory assumes (smoothness is not checked)', 'the reference may influence the values'],
      ['compare other pairs of levels in the rate explorer', 'refine further where the solver limits allow it']);
    const theory = study.theory[norm], gap = result.observed - theory;
    if (Math.abs(gap) > DEVIATION) {
      const possible = ['the sizes may not yet be in the asymptotic range', 'the solution may be less smooth than the theory assumes (smoothness is not checked)'];
      if (gap > 0) possible.push('higher order terms, or cancellation between error terms, can raise the observed order at coarse sizes');
      else possible.push('the reference may influence the finest values');
      /* Sert mod açıklaması yalnız koşulu SAĞLANIYORSA sayılır: θ = 1/2 ve kullanılan en ince çiftin kaba üyesinde Δt·λ_max > 1. */
      if (which === 'time' && study.theta === 0.5) {
        const last = result.rates.reduce((found, r, i) => (r !== null ? i : found), 0), stiffness = study.points[last].stiffness;
        if (stiffness > 1) possible.push(`θ = 1/2 damps stiff components only slowly (Δt·λ_max = ${stiffness.toPrecision(3)} at these levels), which matters if the data excite them`);
      }
      add(`deviation-${which}`, `${NAMES[which]}: the last observed order is ${result.observed.toFixed(2)} and the theoretical order is ${theory}; they differ by more than ${DEVIATION} (a display threshold, not a test of correctness).`,
        possible, ['compare other pairs of levels in the rate explorer', which === 'time' ? 'start the study from a smaller Δt (run with a smaller time step)' : 'compare with a smoother initial condition']);
    }
  }

  if (split && split.cross < 0) add('cancellation', `The cross term of the time and space parts is negative (cosine ${split.cosine.toFixed(2)}), so in this norm ‖e‖² is smaller than ‖e_t‖² + ‖e_s‖².`,
    [norm === 'h1' ? 'over much of the rod the slopes of the two error parts may have opposite signs' : 'over much of the rod the two error parts may have opposite signs'],
    ['in the mesh × Δt exploration, refine only Δt on your mesh: the total approaches the space part of that mesh and does not have to decrease']);
  return notes;
}

if (typeof module !== 'undefined' && module.exports) module.exports = { errorNotes, DEVIATION };
else root.transientNotes = { errorNotes, DEVIATION };
})(typeof window !== 'undefined' ? window : globalThis);
