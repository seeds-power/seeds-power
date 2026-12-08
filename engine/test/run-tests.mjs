// Automatic tests: compares the engine to reference values computed with Python/scipy.
import { readFileSync } from 'node:fs';
import { fileURLToPath } from 'node:url';
import { dirname, join } from 'node:path';
import { pnt, sfNcF, sfNcChisq, qt, qf, qchisq } from '../src/stats.js';
import { power, solveN } from '../src/power.js';

const here = dirname(fileURLToPath(import.meta.url));
const ref = JSON.parse(readFileSync(join(here, 'reference.json'), 'utf8'));

let failures = 0;
const fail = (msg) => { failures++; console.log('  FAIL ' + msg); };

// 1. distribution functions
console.log('1) Distribution functions vs scipy');
let nDist = 0, worst = 0;
for (const c of ref.dist) {
  let got;
  if (c.kind === 'nct_cdf') got = pnt(c.t, c.df, c.delta);
  else if (c.kind === 'ncf_sf') got = sfNcF(c.x, c.d1, c.d2, c.lambda_);
  else if (c.kind === 'ncchisq_sf') got = sfNcChisq(c.x, c.k, c.lambda_);
  else if (c.kind === 'qt') got = qt(c.p, c.df);
  else if (c.kind === 'qf') got = qf(c.p, c.d1, c.d2);
  else if (c.kind === 'qchisq') got = qchisq(c.p, c.k);
  const tol = c.kind.startsWith('q') ? 1e-8 * Math.max(1, Math.abs(c.expected)) : 1e-8;
  const err = Math.abs(got - c.expected);
  worst = Math.max(worst, c.kind.startsWith('q') ? err / Math.max(1, Math.abs(c.expected)) : err);
  nDist++;
  if (!(err <= tol)) fail(`${c.kind} got ${got}, expected ${c.expected}`);
}
console.log(`  ${nDist} values checked, worst error ${worst.toExponential(2)}`);

// 2. the 70 validation cases
console.log(`2) Validation cases (${ref.cases.length})`);
let okCases = 0;
for (const c of ref.cases) {
  let ok = true;
  const r = solveN(c.test, c.params, c.target);
  const nGot = r.n;
  const expected = c.expectedN;
  if (nGot !== expected) { ok = false; fail(`${c.id}: N got ${nGot}, expected ${expected}`); }
  if (Math.abs(r.power - c.expectedPower) > 1e-3) { ok = false; fail(`${c.id}: power got ${r.power.toFixed(5)}, expected ${c.expectedPower.toFixed(5)}`); }
  if (!(r.power >= c.target)) { ok = false; fail(`${c.id}: power below target`); }
  const below = power(c.test, { ...c.params, n: nGot - 1 });
  if (!(below < c.target)) { ok = false; fail(`${c.id}: power at N-1 is ${below.toFixed(5)}, not below target`); }
  if (ok) okCases++;
}
console.log(`  ${okCases} / ${ref.cases.length} cases passed`);

// 3. stress test: random parameters vs scipy
console.log('3) Random parameter sets vs scipy');
const stress = JSON.parse(readFileSync(join(here, 'stress.json'), 'utf8'));
let worstP = 0, badP = 0;
for (const [test, params, exp] of stress) {
  const e = Math.abs(power(test, params) - exp);
  worstP = Math.max(worstP, e);
  if (!(e < 1e-7)) { badP++; fail(`${test} ${JSON.stringify(params)}: error ${e}`); }
}
console.log(`  ${stress.length} power values checked, worst error ${worstP.toExponential(2)}, ${badP} bad`);

console.log(failures === 0 ? '\nALL TESTS PASSED' : `\n${failures} FAILURE(S)`);
process.exit(failures === 0 ? 0 : 1);
