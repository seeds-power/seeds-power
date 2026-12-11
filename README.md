# SEEDS

**Sample size Estimation, Effects, Designs & Simulation**

> Alpha version, work in progress. Results are validated (see below) but the tool is not yet a finished release.

SEEDS (Sample size Estimation, Effects, Designs & Simulation) is a free calculator for sample size, power and detectable effect size. It runs entirely in your browser: nothing is sent anywhere.

## Languages

The interface is available in English (default) and French. Use the EN / FR switch at the top right; the choice is remembered in the browser. The validation page is in English only.

## Tests available (v1)

- t test, two independent groups
- t test, one sample or paired
- One-way ANOVA, between groups
- One-way repeated-measures ANOVA (one group)
- Mixed ANOVA, one between-subjects factor × one within-subjects factor (tests of the group effect, the measurement effect or the interaction)
- Pearson correlation (exact method)
- Multiple regression (overall R², fixed model)
- Chi-square (goodness of fit and independence)

Each test works in three modes: find the sample size, find the power, or find the smallest detectable effect. The page also draws the power curve, gives a ready-to-copy sentence for a methods section, and includes a "Help me choose" assistant.

## Use it

Open `index.html` in a browser, or use the hosted version (see the repository's website link).

## How results are checked

Open `validation.html`. It re-runs, in your browser, 100 reference cases, 105 probability values and 1,047 random parameter sets compared with SciPy, plus anchor cases verified by hand in G*Power. The same checks can be run from the command line:

```
cd engine
node test/run-tests.mjs
```

## Limits

- Group sizes are assumed equal.
- The repeated-measures and mixed ANOVAs follow the G*Power convention for effect size. For the mixed ANOVA the total sample size is a multiple of the number of groups.
- Provided as is, without warranty. Check results that matter against a second tool.

## Roadmap

Mixed designs with several factors, then Monte Carlo simulation, then Poisson, binomial and mixed models.

## Author

Clement F. A. Andrieu ([ORCID 0000-0003-4158-3049](https://orcid.org/0000-0003-4158-3049))

## References and credits

SEEDS is an independent implementation written from published formulas. It is not affiliated with G*Power or any other software named here, which are used only as points of comparison.

- Cohen, J. (1988). *Statistical power analysis for the behavioral sciences* (2nd ed.). Lawrence Erlbaum.
- Lenth, R. V. (1989). Algorithm AS 243: Cumulative distribution function of the non-central t distribution. *Applied Statistics, 38*(1), 185-189.
- Faul, F., Erdfelder, E., Lang, A.-G., & Buchner, A. (2007). G*Power 3: A flexible statistical power analysis program for the social, behavioral, and biomedical sciences. *Behavior Research Methods, 39*, 175-191.
- Faul, F., Erdfelder, E., Buchner, A., & Lang, A.-G. (2009). Statistical power analyses using G*Power 3.1: Tests for correlation and regression analyses. *Behavior Research Methods, 41*, 1149-1160.
- Virtanen, P., et al. (2020). SciPy 1.0: Fundamental algorithms for scientific computing in Python. *Nature Methods, 17*, 261-272.

## Licence and citation

MIT licence (see `LICENSE`). A DOI and a fixed citation will be added later.
