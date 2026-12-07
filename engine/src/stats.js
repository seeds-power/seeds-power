// Statistical distributions, no dependencies.
// Central: normal, t, F, chi-square. Non-central: t, F, chi-square.
// Exact power of the Pearson correlation test (bivariate normal model).

const EPS = 1e-15;
const SQRT_2PI = Math.sqrt(2 * Math.PI);

// ---------- special functions ----------

const LANCZOS = [
  0.99999999999980993, 676.5203681218851, -1259.1392167224028,
  771.32342877765313, -176.61502916214059, 12.507343278686905,
  -0.13857109526572012, 9.9843695780195716e-6, 1.5056327351493116e-7,
];

export function lgamma(x) {
  if (x < 0.5) return Math.log(Math.PI / Math.abs(Math.sin(Math.PI * x))) - lgamma(1 - x);
  x -= 1;
  let a = LANCZOS[0];
  const t = x + 7.5;
  for (let i = 1; i < 9; i++) a += LANCZOS[i] / (x + i);
  return 0.5 * Math.log(2 * Math.PI) + (x + 0.5) * Math.log(t) - t + Math.log(a);
}

// Regularized lower incomplete gamma P(a, x)
export function pgamma(a, x) {
  if (x <= 0) return 0;
  if (!isFinite(x)) return 1;
  const gln = lgamma(a);
  if (x < a + 1) {
    let ap = a, sum = 1 / a, del = sum;
    for (let n = 0; n < 100000; n++) {
      ap += 1; del *= x / ap; sum += del;
      if (Math.abs(del) < Math.abs(sum) * EPS) break;
    }
    return sum * Math.exp(-x + a * Math.log(x) - gln);
  }
  return 1 - qgammaCF(a, x, gln);
}
// Regularized upper incomplete gamma Q(a, x)
export function qgamma(a, x) {
  if (x <= 0) return 1;
  if (!isFinite(x)) return 0;
  const gln = lgamma(a);
  if (x < a + 1) return 1 - pgamma(a, x);
  return qgammaCF(a, x, gln);
}
function qgammaCF(a, x, gln) {
  const FPMIN = 1e-300;
  let b = x + 1 - a, c = 1 / FPMIN, d = 1 / b, h = d;
  for (let i = 1; i < 100000; i++) {
    const an = -i * (i - a);
    b += 2;
    d = an * d + b; if (Math.abs(d) < FPMIN) d = FPMIN;
    c = b + an / c; if (Math.abs(c) < FPMIN) c = FPMIN;
    d = 1 / d;
    const del = d * c;
    h *= del;
    if (Math.abs(del - 1) < EPS) break;
  }
  return Math.exp(-x + a * Math.log(x) - gln) * h;
}

// Regularized incomplete beta I_x(a, b)
export function pbeta(x, a, b) {
  if (x <= 0) return 0;
  if (x >= 1) return 1;
  const bt = Math.exp(lgamma(a + b) - lgamma(a) - lgamma(b) + a * Math.log(x) + b * Math.log1p(-x));
  if (x < (a + 1) / (a + b + 2)) return bt * betacf(x, a, b) / a;
  return 1 - bt * betacf(1 - x, b, a) / b;
}
function betacf(x, a, b) {
  const FPMIN = 1e-300;
  const qab = a + b, qap = a + 1, qam = a - 1;
  let c = 1, d = 1 - qab * x / qap;
  if (Math.abs(d) < FPMIN) d = FPMIN;
  d = 1 / d;
  let h = d;
  for (let m = 1; m <= 100000; m++) {
    const m2 = 2 * m;
    let aa = m * (b - m) * x / ((qam + m2) * (a + m2));
    d = 1 + aa * d; if (Math.abs(d) < FPMIN) d = FPMIN;
    c = 1 + aa / c; if (Math.abs(c) < FPMIN) c = FPMIN;
    d = 1 / d; h *= d * c;
    aa = -(a + m) * (qab + m) * x / ((a + m2) * (qap + m2));
    d = 1 + aa * d; if (Math.abs(d) < FPMIN) d = FPMIN;
    c = 1 + aa / c; if (Math.abs(c) < FPMIN) c = FPMIN;
    d = 1 / d;
    const del = d * c;
    h *= del;
    if (Math.abs(del - 1) < EPS) break;
  }
  return h;
}

// ---------- normal ----------

export function pnorm(x) {
  if (x === 0) return 0.5;
  const p = 0.5 * qgamma(0.5, x * x / 2); // = P(Z > |x|)
  return x > 0 ? 1 - p : p;
}

// ---------- central distributions ----------

export function pt(t, df) {
  const x = df / (df + t * t);
  const p = 0.5 * pbeta(x, df / 2, 0.5);
  return t > 0 ? 1 - p : p;
}
export function pf(x, d1, d2) { // lower tail
  if (x <= 0) return 0;
  return pbeta(d1 * x / (d1 * x + d2), d1 / 2, d2 / 2);
}
export function pchisq(x, k) { return pgamma(k / 2, x / 2); }

// Generic quantile by bisection on a monotone increasing cdf over [0, inf)
function qpos(cdf, p) {
  let lo = 0, hi = 1;
  while (cdf(hi) < p) { lo = hi; hi *= 2; if (hi > 1e12) break; }
  for (let i = 0; i < 200; i++) {
    const mid = 0.5 * (lo + hi);
    if (cdf(mid) < p) lo = mid; else hi = mid;
    if (hi - lo < 1e-13 * Math.max(1, hi)) break;
  }
  return 0.5 * (lo + hi);
}
export function qt(p, df) { // p > 0.5 only needed; handle symmetry
  if (p === 0.5) return 0;
  if (p < 0.5) return -qt(1 - p, df);
  return qpos((t) => pt(t, df), p);
}
export function qf(p, d1, d2) { return qpos((x) => pf(x, d1, d2), p); }
export function qchisq(p, k) { return qpos((x) => pchisq(x, k), p); }

// ---------- non-central distributions ----------

// Poisson weights, iterate from the mode outward. fn(j, weight) returns the term to sum.
function poissonMixture(mu, fn) {
  if (mu <= 0) return fn(0, 1);
  const mode = Math.floor(mu);
  const logw = (j) => -mu + j * Math.log(mu) - lgamma(j + 1);
  let sum = 0;
  for (let j = mode; j < mode + 100000; j++) {
    const w = Math.exp(logw(j));
    sum += w * fn(j);
    if (w < 1e-18 && j > mu) break;
  }
  for (let j = mode - 1; j >= 0; j--) {
    const w = Math.exp(logw(j));
    sum += w * fn(j);
    if (w < 1e-18) break;
  }
  return sum;
}

// P(X > x) for non-central chi-square (df k, non-centrality lambda)
export function sfNcChisq(x, k, lambda) {
  return poissonMixture(lambda / 2, (j) => qgamma(k / 2 + j, x / 2));
}

// P(F' > x) for non-central F
export function sfNcF(x, d1, d2, lambda) {
  const y = d2 / (d2 + d1 * x); // = 1 - d1 x/(d1 x + d2)
  return poissonMixture(lambda / 2, (j) => pbeta(y, d2 / 2, d1 / 2 + j));
}

// P(T' <= t) for non-central t, algorithm AS 243 (Lenth, 1989), as used in R (pnt)
export function pnt(t, df, delta) {
  let negdel = false, tt = t, del = delta;
  if (t < 0) { negdel = true; tt = -t; del = -delta; }
  let tnc;
  const x = tt * tt / (tt * tt + df);
  if (x > 0) {
    const lambda = del * del;
    let p = 0.5 * Math.exp(-0.5 * lambda);
    let q = Math.sqrt(2 / Math.PI) * p * del;
    let s = 0.5 - p;
    let a = 0.5;
    const b = 0.5 * df;
    const rxb = Math.pow(1 - x, b);
    const albeta = 0.5 * Math.log(Math.PI) + lgamma(b) - lgamma(0.5 + b);
    let xodd = pbeta(x, a, b);
    let godd = 2 * rxb * Math.exp(a * Math.log(x) - albeta);
    let tnc0 = b * x;
    let xeven = tnc0 < 1e-16 ? tnc0 : 1 - rxb;
    let geven = tnc0 * rxb;
    tnc = p * xodd + q * xeven;
    for (let it = 1; it <= 10000; it++) {
      a += 1;
      xodd -= godd;
      xeven -= geven;
      godd *= x * (a + b - 1) / a;
      geven *= x * (a + b - 0.5) / (a + 0.5);
      p *= lambda / (2 * it);
      q *= lambda / (2 * it + 1);
      tnc += p * xodd + q * xeven;
      s -= p;
      if (s < -1e-10) break;
      if (s >= 0) {
        const errbd = 2 * s * (xodd - godd);
        if (Math.abs(errbd) < 1e-12) break;
      }
    }
  } else {
    tnc = 0;
  }
  tnc += pnorm(-del);
  tnc = Math.min(tnc, 1);
  return negdel ? 1 - tnc : tnc;
}
export function sfNcT(t, df, delta) { return 1 - pnt(t, df, delta); }

// ---------- exact power of the correlation test (bivariate normal model) ----------

function hyp2f1Half(c, x) { // 2F1(1/2, 1/2; c; x)
  let term = 1, sum = 1;
  for (let k = 0; k < 20000; k++) {
    term *= ((k + 0.5) * (k + 0.5)) / ((k + c) * (k + 1)) * x;
    sum += term;
    if (Math.abs(term) < 1e-17 * Math.abs(sum)) break;
  }
  return sum;
}
// density of the sample correlation r, N observations, population correlation rho (Hotelling / Fisher)
function densityR(r, N, rho) {
  const logConst = Math.log(N - 2) + lgamma(N - 1) - lgamma(N - 0.5) - Math.log(SQRT_2PI);
  const logd = logConst
    + ((N - 1) / 2) * Math.log1p(-rho * rho)
    + ((N - 4) / 2) * Math.log1p(-r * r)
    - (N - 1.5) * Math.log1p(-rho * r);
  if (logd < -700) return 0;
  return Math.exp(logd) * hyp2f1Half(N - 0.5, (1 + rho * r) / 2);
}
// 8-point Gauss-Legendre nodes/weights on [-1, 1]
const GL_X = [0.1834346424956498, 0.5255324099163290, 0.7966664774136267, 0.9602898564975363];
const GL_W = [0.3626837833783620, 0.3137066458778873, 0.2223810344533745, 0.1012285362903763];
function integrate(f, a, b, panels) {
  const h = (b - a) / panels;
  let total = 0;
  for (let i = 0; i < panels; i++) {
    const mid = a + (i + 0.5) * h, half = h / 2;
    let s = 0;
    for (let j = 0; j < 4; j++) {
      s += GL_W[j] * (f(mid + half * GL_X[j]) + f(mid - half * GL_X[j]));
    }
    total += s * half;
  }
  return total;
}
// Power of the test of H0: rho = 0 against rho = r (exact distribution). Integrates in Fisher's z = atanh(r).
export function powerCorrelationExact(rho, N, alpha, twoSided) {
  const tcrit = qt(1 - (twoSided ? alpha / 2 : alpha), N - 2);
  const rcrit = tcrit / Math.sqrt(tcrit * tcrit + N - 2);
  const zc = Math.atanh(rcrit);
  const zr = Math.atanh(rho);
  const sd = 1 / Math.sqrt(N - 3);
  const dens = (z) => { const r = Math.tanh(z); return densityR(r, N, rho) * (1 - r * r); };
  const upper = Math.max(Math.abs(zr), zc) + 14 * sd + 0.5;
  const tail = (a, b) => (b <= a ? 0 : integrate(dens, a, b, Math.max(20, Math.ceil((b - a) / (0.35 * sd)))));
  let p = tail(zc, upper);
  if (twoSided) p += tail(-upper, -zc);
  return Math.min(1, p);
}
