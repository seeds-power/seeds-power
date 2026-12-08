// Power and sample size engine: the 7 tests of v1, plus the mixed ANOVA.
// Every test is described by: how to compute power from its parameters, and which parameter is the sample size.
import { qt, qf, qchisq, pnt, sfNcF, sfNcChisq, powerCorrelationExact } from './stats.js';

// ---- power functions (one per test) ----

function powerT(d, df, lambda, alpha, tails) {
  if (tails === 2) {
    const c = qt(1 - alpha / 2, df);
    return (1 - pnt(c, df, lambda)) + pnt(-c, df, lambda);
  }
  const c = qt(1 - alpha, df);
  return 1 - pnt(c, df, lambda);
}

export const TESTS = {
  // t test, 2 independent groups (equal sizes). n = size of EACH group.
  ttestIndependent: {
    label: 'Two independent groups (t test)',
    sizeParam: 'n', effectParam: 'd', minSize: 2, effectRange: [1e-4, 10],
    defaults: { alpha: 0.05, tails: 2 },
    power: (p) => powerT(p.d, 2 * p.n - 2, Math.abs(p.d) * Math.sqrt(p.n / 2), p.alpha, p.tails),
    total: (p, n) => 2 * n,
  },
  // t test, one sample or paired. n = total number of observations (or pairs).
  ttestOneSample: {
    label: 'One sample / paired (t test)',
    sizeParam: 'n', effectParam: 'd', minSize: 2, effectRange: [1e-4, 10],
    defaults: { alpha: 0.05, tails: 2 },
    power: (p) => powerT(p.d, p.n - 1, Math.abs(p.d) * Math.sqrt(p.n), p.alpha, p.tails),
    total: (p, n) => n,
  },
  // One-way ANOVA between subjects. n = size of EACH group.
  anovaBetween: {
    label: 'One-way ANOVA (between subjects)',
    sizeParam: 'n', effectParam: 'f', minSize: 2, effectRange: [1e-4, 10],
    defaults: { alpha: 0.05, k: 3 },
    power: (p) => {
      const N = p.n * p.k, d1 = p.k - 1, d2 = N - p.k;
      return sfNcF(qf(1 - p.alpha, d1, d2), d1, d2, p.f * p.f * N);
    },
    total: (p, n) => n * p.k,
  },
  // Repeated measures ANOVA, one group, m measurements. n = number of participants.
  anovaRepeated: {
    label: 'Repeated measures ANOVA (one group)',
    sizeParam: 'n', effectParam: 'f', minSize: 2, effectRange: [1e-4, 10],
    defaults: { alpha: 0.05, m: 3, rho: 0.5, eps: 1 },
    power: (p) => {
      const d1 = (p.m - 1) * p.eps, d2 = (p.n - 1) * (p.m - 1) * p.eps;
      const lambda = p.f * p.f * p.n * p.m * p.eps / (1 - p.rho);
      return sfNcF(qf(1 - p.alpha, d1, d2), d1, d2, lambda);
    },
    total: (p, n) => n,
  },
  // Mixed ANOVA: one between-subjects factor (g groups, equal sizes) x one within-subjects factor (m measurements).
  // G*Power convention. effect = 'between' (group), 'within' (measurement) or 'interaction'. n = size of EACH group.
  mixedAnova: {
    label: 'Mixed ANOVA (between x within)',
    sizeParam: 'n', effectParam: 'f', minSize: 2, effectRange: [1e-4, 10],
    defaults: { alpha: 0.05, g: 2, m: 3, rho: 0.5, eps: 1, effect: 'interaction' },
    power: (p) => {
      const N = p.n * p.g;
      let d1, d2, lambda;
      if (p.effect === 'between') {
        d1 = p.g - 1; d2 = N - p.g;
        lambda = p.f * p.f * N * p.m / (1 + (p.m - 1) * p.rho);
      } else {
        d1 = (p.effect === 'within' ? p.m - 1 : (p.g - 1) * (p.m - 1)) * p.eps;
        d2 = (N - p.g) * (p.m - 1) * p.eps;
        lambda = p.f * p.f * N * p.m * p.eps / (1 - p.rho);
      }
      return sfNcF(qf(1 - p.alpha, d1, d2), d1, d2, lambda);
    },
    total: (p, n) => n * p.g,
  },
  // Pearson correlation, exact distribution (bivariate normal model). n = total sample size.
  correlation: {
    label: 'Pearson correlation',
    sizeParam: 'n', effectParam: 'r', minSize: 5, effectRange: [1e-3, 0.99],
    defaults: { alpha: 0.05, tails: 2 },
    power: (p) => powerCorrelationExact(Math.abs(p.r), p.n, p.alpha, p.tails === 2),
    total: (p, n) => n,
  },
  // Multiple linear regression, R2 deviation from zero (fixed model). n = total sample size.
  regression: {
    label: 'Multiple linear regression (R2 deviation from zero)',
    sizeParam: 'n', effectParam: 'f2', minSize: null, effectRange: [1e-4, 10],
    defaults: { alpha: 0.05, p: 3 },
    power: (p) => {
      const d1 = p.p, d2 = p.n - p.p - 1;
      return sfNcF(qf(1 - p.alpha, d1, d2), d1, d2, p.f2 * p.n);
    },
    total: (p, n) => n,
  },
  // Chi-square test (goodness of fit / independence). n = total sample size.
  chisquare: {
    label: 'Chi-square test',
    sizeParam: 'n', effectParam: 'w', minSize: 2, effectRange: [1e-4, 5],
    defaults: { alpha: 0.05, df: 2 },
    power: (p) => sfNcChisq(qchisq(1 - p.alpha, p.df), p.df, p.w * p.w * p.n),
    total: (p, n) => n,
  },
};

function spec(test) {
  const t = TESTS[test];
  if (!t) throw new Error(`Unknown test: ${test}`);
  return t;
}
function minSizeFor(test, params) {
  const t = spec(test);
  return t.minSize ?? (params.p + 2);
}

// ---- public API ----

// Power for given parameters (sample size included in params).
export function power(test, params) {
  const t = spec(test);
  const p = { ...t.defaults, ...params };
  return t.power(p);
}

// Smallest sample size reaching the target power. params = everything except the sample size.
export function solveN(test, params, target = 0.8, maxSize = 1e6) {
  const t = spec(test);
  const p = { ...t.defaults, ...params };
  const f = (n) => t.power({ ...p, [t.sizeParam]: n });
  let lo = minSizeFor(test, p);
  if (f(lo) >= target) return finish(lo);
  let hi = Math.max(lo * 2, 8);
  while (f(hi) < target) {
    lo = hi; hi *= 2;
    if (hi > maxSize) throw new Error('Required sample size is too large (effect too small).');
  }
  while (hi - lo > 1) { // invariant: f(lo) < target <= f(hi)
    const mid = Math.floor((lo + hi) / 2);
    if (f(mid) >= target) hi = mid; else lo = mid;
  }
  return finish(hi);
  function finish(n) {
    // safety: make sure that n is minimal even if power is not perfectly monotone numerically
    const min = minSizeFor(test, p);
    while (n > min && f(n - 1) >= target) n--;
    return { n, total: t.total(p, n), power: f(n) };
  }
}

// Smallest detectable effect for a given sample size and target power. params must include the sample size.
export function solveEffect(test, params, target = 0.8) {
  const t = spec(test);
  const p = { ...t.defaults, ...params };
  const f = (e) => t.power({ ...p, [t.effectParam]: e });
  let [lo, hi] = t.effectRange;
  if (f(hi) < target) throw new Error('Target power cannot be reached with this sample size.');
  for (let i = 0; i < 200; i++) {
    const mid = 0.5 * (lo + hi);
    if (f(mid) < target) lo = mid; else hi = mid;
    if (hi - lo < 1e-10) break;
  }
  return { effect: hi, power: f(hi) };
}

// Power curve: list of {n, total, power} for n from nMin to nMax.
export function curve(test, params, nMin, nMax, points = 40) {
  const t = spec(test);
  const p = { ...t.defaults, ...params };
  const out = [];
  const step = Math.max(1, Math.round((nMax - nMin) / (points - 1)));
  for (let n = nMin; n <= nMax; n += step) {
    out.push({ n, total: t.total(p, n), power: t.power({ ...p, [t.sizeParam]: n }) });
  }
  return out;
}
