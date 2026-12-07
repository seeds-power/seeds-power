# Sample size engine (v0.1)

Calculation engine, no dependency. Runs in a browser (ES modules) and in Node.

## Tests covered
ttestIndependent, ttestOneSample, anovaBetween, anovaRepeated, correlation (exact), regression, chisquare.

## Use
```js
import { solveN, power, solveEffect, curve } from './src/index.js';
solveN('ttestIndependent', { d: 0.5 }, 0.8);          // { n: 64, total: 128, power: 0.8015 }
power('anovaBetween', { f: 0.25, k: 3, n: 53 });      // 0.8049
solveEffect('ttestIndependent', { n: 64 }, 0.8);      // { effect: 0.499, power: 0.8 }
curve('correlation', { r: 0.3 }, 10, 200, 30);        // [{ n, total, power }, ...]
```

## Run the tests
`node test/run-tests.mjs` (needs Node 18 or later)
