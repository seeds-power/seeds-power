# SEEDS

**Sample size and power, made visual.**

SEEDS (Sample size Estimation, Effects, Designs & Simulation) is a free calculator for sample size, power and detectable effect size. It runs entirely in your browser: nothing is sent anywhere.

## Tests available (v1)

- t test, two independent groups
- t test, one sample or paired
- One-way ANOVA, between groups
- One-way repeated-measures ANOVA (one group)
- Pearson correlation (exact method)
- Multiple regression (overall R², fixed model)
- Chi-square (goodness of fit and independence)

Each test works in three modes: find the sample size, find the power, or find the smallest detectable effect. The page also draws the power curve, gives a ready-to-copy sentence for a methods section, and includes a "Help me choose" assistant.

## Use it

Open `index.html` in a browser, or use the hosted version (see the repository's website link).

## How results are checked

Open `validation.html`. It re-runs, in your browser, 70 reference cases, 105 probability values and 897 random parameter sets compared with SciPy, plus anchor cases verified by hand in G*Power. The same checks can be run from the command line:

```
cd engine
node test/run-tests.mjs
```

## Limits

- Group sizes are assumed equal.
- The repeated-measures ANOVA follows the G*Power convention for effect size.
- Provided as is, without warranty. Check results that matter against a second tool.

## Roadmap

Mixed (between + within) designs, then Monte Carlo simulation, then Poisson, binomial and mixed models.

## Licence and citation

MIT licence (see `LICENSE`). Citation details will be added in `CITATION.cff` once a DOI is issued.
