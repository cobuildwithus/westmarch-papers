# Audit: Inflammatory biomarkers show sex-specific associations with cardiometabolic disease and coronary atherosclerosis as assessed by coronary CT angiography

DOI: `10.1016/j.ajpc.2026.101718` (Bittner et al., Am J Prev Cardiol). Pinned reading copy SHA-256 `cacc53c6…0618`.

## What was audited
This is a short research letter with one two-panel table: BMI tertiles × sex for women (n=94) and men (n=207). `run.py` parses every number from the pinned text, so nothing is hardcoded. It then recomputes:
- percentages and Pearson χ² p-values for all 16 categorical 2×3 rows;
- the Spearman ρ→p conversion (t-approximation, n = sex total);
- internal consistency of OR, 95% CI and p for all 11 reported odds ratios;
- mean-count identities (#CVRF, #HRP features);
- median/IQR against the %≥10.6 mm³ figure;
- a reconstruction of 2×2 tables implied by the women's ORs;
- the stated Bonferroni correction;
- formal sex comparisons the paper did not run.

## Finding (`claimedState: supported`)
**The core arithmetic reproduces. A few specific text claims and inferential labels do not.**

Reproduced cleanly:
- **χ²:** 16/16 table p-values match Pearson χ² (e.g. women: hyperlipidemia 0.026 → "0.03", VP≥10.6 mm³ 0.053 → "0.05"; men: diabetes 0.033 → "0.03").
- **Percentages:** 16/16 match.
- **Odds ratios:** 11/11 OR/CI/p triplets are internally consistent (Wald p computed from the CI is within rounding).
- **Mean counts:** #CVRF and #HRP means equal the sums of the component prevalences (women 1.81/2.23/2.32 vs 1.8/2.2/2.3; HRP 0.97/1.32/1.39 vs 1.0/1.3/1.4).
- **Plaque quantiles:** the vulnerable-plaque median/IQR agree with the %≥10.6 mm³ figures.
- **≥1 HRP feature:** the "56% to 77%" figure fits the component rows.

Discrepancies:
1. **Text contradicts Table B.** The Results say that in men, "the prevalence of diabetes, hypertension and number of CVRF increased (p < 0.01)" across tertiles.
   - Table B gives diabetes p=0.03 (recomputed 0.0327) and hypertension p=0.05 (0.0491); only #CVRF is <0.01.
   - Diabetes does not "increase" either: 7.0%, 4.3%, 16.7% is not monotonic, and the linear-trend p is 0.057.
2. **Spearman reporting slips (men).**
   - IL-1a ρ=−0.190 is given as "p > 0.01", but the computed p is 0.006 (almost certainly a typo for "<").
   - Hypertension ρ=0.170 is given as "p = 0.02", but the computed p is 0.014 at n=207. It would round to 0.02 only if ≥3 values were missing (n ≤ 204).
   - Diabetes ρ=0.134 (p=0.054) is described as a positive correlation.
3. **The stated Bonferroni correction is not reflected in the headline results.**
   - Twenty cytokines are listed, so α=0.0025.
   - None of the men's cytokine correlations survives that threshold (smallest p=0.006). That includes the IL-6 decrease highlighted in the abstract and conclusion: Spearman p=0.010, Kruskal–Wallis p=0.01, logistic p=0.026/0.016.
   - Women's IL-1a (p=0.0021) survives within one sex but not at 0.05/40.
   - Under the global null, P(≥1 false positive among 20 tests) ≈ 0.64.
4. **"Sex-specific" and "only in women" claims lack interaction tests.**
   - Recomputed from the table counts, the tertile×sex interaction for VP≥10.6 mm³ has LR p=0.136, so "only in women" is not statistically established.
   - The IL-1a sign reversal between sexes *is* robust: Fisher z=4.1, p≈4e-5.
5. **The ORs imply undisclosed dichotomization.** A single split of the women into 44 "low-BMI" and 50 "high-BMI" exactly reproduces the hyperlipidemia (36/50 vs 20/44), hypertension (41/50 vs 26/44) and VP≥10.6 ORs and CIs, and it is the *only* split that does. So "BMI" in the logistic models is a binary variable with an unreported cut, not continuous BMI. IL-1a "as outcome" was likewise dichotomized (implied 49 positives).

## Strongest innocent explanations
- **(1)** may be an editing slip: "p < 0.01" was meant for #CVRF only. The table itself is correct.
- **(2)** could reflect missing values (n < 207) or simple typos.
- **(3)** SPSS applies Bonferroni automatically to pairwise post-hoc tertile comparisons, so the sentence may refer only to those. Cytokines are also correlated, which makes Bonferroni conservative.
- The authors do label the work "exploratory/hypothesis-generating".
- **(5)** Dichotomizing at a median or clinical cut is common; the ORs are internally consistent with it.

None of these discrepancies changes a table value. Only the strength of the text claims is affected.

## What would resolve it
- An author correction or clarification of the men's tertile sentence and the Spearman p-values.
- A statement of exactly which tests Bonferroni was applied to.
- The BMI and IL-1a/IL-6 cut-points and per-sex n with complete data.
- Sex×BMI interaction tests run on the individual-level data (n=301).

## Reproduce
`python3 run.py` with `/inputs/manifest.json` and `/inputs/<sha256>` mounted writes `/out/result.json`, which contains the `findings`, every check, and the cited passages ±1 paragraph.
