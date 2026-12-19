# Audit: Association of Off-Hours ED Presentation With Clinical Outcomes, Resource Utilization, and Return Visits

DOI `10.1016/j.acepjo.2026.100543` (JACEP Open; Martini, Petrie, Querin). This is a retrospective cohort of 2,441,533 encounters at 21 Mayo Clinic EDs. Pinned reading copy SHA-256 `fae48016…2162`. The copy has no tables or figures, so only the prose was audited.

`run.py` uses only the standard library and works offline. It uses regex anchors to find each passage and parses every number from the pinned text, then writes `/out/result.json`. When the input file is empty, the regex anchors fail and the script exits with an error. The output cites each passage verbatim along with the paragraph on either side.

## 1. Numbers that check out (calibrated null for arithmetic)
- **Flow:** 2,565,014 − 123,481 = 2,441,533, and 123,481 is 4.814% of the total (reported as 4.8%).
- **Time categories:** 1,236,081 + 494,831 + 640,126 + 70,495 = 2,441,533. The recomputed shares are 50.63/20.27/26.22/2.89%, against 50.6/20.3/26.2/2.9% reported. The regions sum to 100.0%.
- **Age:** the overall mean of 48.0 implies a pooled weekend+holiday mean of 46.96. That falls inside the reported 44.0–50.2 range, so the figures are consistent.
- **CIs:** every aOR/CI is symmetric on the log scale (main and cluster-robust estimates).
  - I computed the crude Wald SE assuming each category has the overall event rate (0.45% mortality, 18.6% admission, 5.9% return).
  - Implied SE ÷ that crude SE, as a range over 2-decimal rounding of the CI bounds:
    - mortality: 0.85–1.04, 1.00–1.22 and 0.94–1.01
    - 72-h return (weeknight): 0.83–1.39
  - The reported CIs are therefore consistent with the reported counts and rates.
- **Calendar:** the 10 listed holidays give 1,513 weekdays, 619 weekend days and 60 holidays (2019–2024). That works out to 1,144, 1,034 and 1,175 encounters per day. A holiday volume slightly above the weekday volume is plausible, so I don't flag it.

## 2. Finding A: the conclusion that index under-imaging did not explain returns rests on a gap in the opposite direction
The abstract and body say patients who returned were "no less likely to have been imaged at the index visit than those who did not (51.6% vs 52.3%)". Read in the order stated, returners were imaged **0.7 percentage points less often**. That is the direction the under-imaging hypothesis predicts.
- **Precision:** discharged ≈ N·(1 − 0.186 − 0.018), which gives about 114,664 returners at 5.9%. Then z = 4.60 (p ≈ 4e-6), with a 95% CI for the gap of 0.40–1.00 pp. If every encounter is used as the denominator, z = 5.16. The difference is statistically distinguishable whenever there are more than about 19,570 returners.
- **Sensitivity of the test:** I treated OR as RR and applied the category shares, which makes the off-hours excess about 10.6% of all returns.
  - If the entire excess came from un-imaged patients, the gap would be about 5.55 pp. The observed 0.7 pp equals about 12.6% mediation (95% range 7–18%) if there is no confounding.
  - So the comparison argues against under-imaging explaining **most** of the excess. It does not support "no less likely" or "return visits were not explained by index under-imaging", and taken at face value it is more consistent with partial mediation than with none.
- **Admission on return:** 24.3–26.4% of returns were admitted, the same across categories. With a weeknight return aOR of 1.29, returns that ended in admission are about 1.19–1.40× more common after weeknight visits. So the clinically meaningful returns also rise.

## 3. Finding B: a "cluster-robust SE" refit changes a point estimate
The Methods say the models were "refit with cluster-robust standard errors by ED". In the main model, holiday inpatient mortality is aOR 1.17 (1.05–1.31). In the clustered model it is **1.15** (1.02–1.30).
- Sandwich SEs do not change logistic coefficients. The weeknight-return aOR, for example, stays at 1.29 while its CI widens 1.74×.
- The only sample difference stated is 48 unattributable encounters. Even allowing for rounding, the shift (Δlog OR ≥ 0.0086) needs at least 2.7 holiday deaths among those 48. About 0.006 would be expected (≈317 holiday deaths overall).
- The clustered model was therefore probably GEE, a mixed model, ED fixed effects or a different sample, not just a different variance estimator.

## 4. Minor reporting inconsistencies
- The abstract says the models adjusted for "site". The Methods covariates are "site region", and the text confirms "region-adjusted overall models".
- Holidays are described as "US federal holidays", but the list has 10 and leaves out Juneteenth, which was a federal holiday in 4 of the 6 study years (2021–2024).

## Strongest innocent explanations
- **A:** The authors interpret by magnitude rather than significance, and 0.7 pp is clinically small. "No less likely" may mean "not meaningfully less likely", and the order of the numbers could be reversed. The pooled crude comparison is confounded in an unknown direction: sicker patients are both imaged and more likely to return. The denominators are my reconstructions; the paper does not report them. The underlying point stands either way: this comparison cannot carry the mechanistic conclusion.
- **B:** The clustering analysis may have used GEE or a random intercept (an ICC is reported) and been loosely called "cluster-robust SEs". The direction and the substantive conclusion are unchanged.
- **Minor items:** "site" is probably shorthand. Leaving out Juneteenth may have been deliberate, to keep the holiday definition the same across years.

## What would resolve it
- The supplementary tables: the number of returners and non-returners, imaging by return status **within each index-time category**, and an adjusted mediation or return model that includes index imaging.
- The exact estimator (sandwich vs GEE vs mixed) and the N used in the clustered models.
- Confirmation of the adjustment set (site vs region) and the holiday list.

Severity: modest. No arithmetic errors; the main effect estimates look internally consistent. The findings concern an over-strong mechanistic statement and a methods description that doesn't match the reported estimates.
