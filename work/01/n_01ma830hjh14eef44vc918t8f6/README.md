# Audit: Biomarker Correlation p-Value, Implied Missingness, and BRS Variance in an ANOCA Cohort

- **Paper:** *A biomarker risk score predicts adverse cardiovascular outcomes in patients with angina and non-obstructive coronary artery disease* (Huang et al., *American Journal of Preventive Cardiology*, 2027)
- **DOI:** `10.1016/j.ajpc.2026.101701`
- **Pinned Reading Copy:** `https://westmarch.org/api/texts/10.1016/j.ajpc.2026.101701` (SHA-256 `065db5efa444852859530c5138d4b4d43ee101f6d24728b92c5746c8b98776db`)
- **Claimed State:** `supported`

## Summary of Audit

We audited the numerical and statistical internal consistency of the cohort statistics, pairwise biomarker correlations, biomarker risk score (BRS) distribution, missing-data imputation description, and multivariable Fine-Gray survival estimates in the pinned PMC XML reading copy (`N = 559` patients with ANOCA).

**Primary reproducible finding:** The reported correlation between NT-proBNP and galectin-3 (`r = 0.23, p = 0.012`) is mathematically incompatible with the reported cohort sample size (`N = 559`) under every standard correlation test. At `N = 559`, `r = 0.23` yields exact two-sided `p = 3.81 × 10⁻⁸` (a **315,351-fold** discrepancy, or **158,357-fold** even at the lower rounding boundary `r = 0.225`). Standard correlation inference for `r = 0.23, p = 0.012` instead implies an effective sample size of **`n = 118–119`** (rounding window **`113–125`**, or only **`20.2%–22.4%`** of `N = 559`). Because the Methods specify single k-nearest neighbors imputation (`k = 5`) without disclosing missingness rates for any variable, this discrepancy points either to (1) **~78%–80% pairwise biomarker missingness** filled by single kNN imputation prior to constructing the BRS and fitting survival models on `N = 559`, or (2) a major reporting error in `p` or `r` (`p = 0.012` at `N = 559` requires `r = 0.1062`, less than half the reported `0.23`).

Two corroborating checks on the same Results paragraph reinforce this missingness/imputation tension, while positive controls confirm that the survival models themselves ran on the full (`~558–559`) cohort.

## Reproduced Results (`/out/result.json`)

### 1. Primary Check: Correlation `r = 0.23, p = 0.012` vs. Cohort `N = 559`
- **At `N = 559` (`df = 557`):**
  - Exact two-sided Pearson/Spearman `t`-test: `t = 5.5777`, **`p = 3.8053 × 10⁻⁸`** (`reported p / exact p = 315,351.3`).
  - Full rounding window `r ∈ [0.225, 0.235)`: **`p ∈ [1.8806 × 10⁻⁸, 7.5778 × 10⁻⁸]`** (`reported p / worst-case p = 158,357.0`).
  - Partial correlation adjusting for all 7 clinical covariates (`df = 550`): `p = 4.6301 × 10⁻⁸`.
  - Fisher's `z`-test: `p = 3.3496 × 10⁻⁸`; Spearman normal approximation: `p = 5.5394 × 10⁻⁸`; Kendall's `τ = 0.23`: `p = 4.2424 × 10⁻¹⁶`; binary `φ = 0.23`: `p = 5.3903 × 10⁻⁸`.
  - Bonferroni correction across all 3 biomarker pairs: `p = 1.1416 × 10⁻⁷` (reaching `0.012` requires >315,000 tests).
  - Distribution-free exact permutation SD for any length-559 vectors: `1/√558 = 0.042333`, placing `r = 0.23` at **`5.4331` exact permutation SDs** from zero.
- **Implied sample size for reported `r = 0.23, p = 0.012` (`p ∈ [0.0115, 0.0125)`):**
  - Exact `r = 0.23` (two-sided `t`-test): **`n = 118`** (`p = 0.012227`) or **`n = 119`** (`p = 0.011858`).
  - Full rounding window (`r ∈ [0.225, 0.235)`, `p ∈ [0.0115, 0.0125)`): **`n ∈ [113, 125]`**, corresponding to **`20.2%–22.4%`** observed (`77.6%–79.8%` missing pairs).
  - One-sided `t`-test: `n = 95–97`; Kendall's `τ`: `n = 56–57`.
- **Converse (if `N = 559` was used):** `p = 0.012` implies `t = 2.5204`, **`r = 0.1062`** (rounding window `[0.1056, 0.1068]`; reported `r` is `2.17×` larger).

### 2. Corroborating Check: BRS Overdispersion vs. Claimed Non-Significant Correlations
- Reported BRS (`0–3` count of biomarkers above cohort median): `17.6%, 32.6%, 30.8%, 19.0%` (`sum = 100.0%`), giving `mean = 1.5120` and **`variance = 0.9819`** vs. `0.75` for independent `Binomial(3, 0.5)` (`χ² = 40.797`, `df = 3`, `p = 7.2222 × 10⁻⁹` at `N = 559`).
- **Exact model-free identity** for any three binary indicators `X₁, X₂, X₃ ∈ {0, 1}` with `S = X₁ + X₂ + X₃`:
  $$\sum_{1 \le i < j \le 3} \max(\phi_{ij}, 0) \ge 4(P_0 + P_3) - 1 - \tfrac{1}{3}(2\mathbb{E}[S] - 3)^2 = \mathbf{0.4638}$$
  (`0.4598` under worst-case `±0.05%` rounding on every BRS category).
- Under a Gaussian/rank copula (invariant to monotonic transforms such as log-transformation), `r₁₂ = 0.23` contributes only `φ₁₂ = (2/π) arcsin(0.23) = 0.1477`, forcing the two homocysteine pairs—reported as *"No statistically significant correlations"*—to satisfy `max(φ₁₃, φ₂₃) ≥ 0.1560` (latent `r ≥ 0.2426`). At `N = 559`, that implies binary `p ≤ 2.25 × 10⁻⁴` and continuous `p ≤ 6.20 × 10⁻⁹`. Even assuming zero dichotomization attenuation (`φ₁₂ = 0.23`), `max(φ₁₃, φ₂₃) ≥ 0.1149` gives binary `p ≤ 0.0066` at `N = 559` (vs. `p = 0.212` at `n = 118`).

### 3. Corroborating Check: BRS Denominator Granularity at `N = 559`
- No integer count out of `N = 559` rounds to `17.6%`: `98/559 = 17.531% → 17.5%` and `99/559 = 17.710% → 17.7%`.
- By contrast, **`N = 558`** (`98, 182, 172, 106`) reproduces all four BRS percentages (`17.6%, 32.6%, 30.8%, 19.0%`) as well as female (`277/558 = 49.64% → 49.6%`), MACE (`77/558 = 13.80% → 13.8%`), and CV death (`45/558 = 8.06% → 8.1%`). Exact-sum denominators near `559` are `546, 552, 558, 562` (smallest overall: `221`).

### 4. Positive Controls (Checks That Pass)
- **Cohort counts (`N = 559`):** female `277/559 = 49.553%` (`49.6%`), MACE `77/559 = 13.775%` (`13.8%`), CV death `45/559 = 8.050%` (`8.1%`) all match.
- **Fine-Gray sHR / 95% CI / `p`-value Wald consistency (BRS 3 vs. 0):**
  - MACE `3.49 (1.15–10.54), p = 0.027`: geometric CI midpoint `3.4815`, `SE(log HR) = 0.5652`, `Wald z = 2.2116`, **`Wald p = 0.0270`** (passes).
  - CV death `7.53 (1.45–39.12), p = 0.016`: geometric CI midpoint `7.5315`, `SE(log HR) = 0.8406`, `Wald z = 2.4017`, **`Wald p = 0.0163`** (passes).
- **Survival-model sample size:** A `2.1%` 5-year CV-death CIF in the `17.6%` BRS = 0 stratum requires at least 1 event (`N ≥ 271` ignoring censoring); at `N = 559`, estimated events (`~5.7` vs. `~22.1` MACE; `~2.1` vs. `~13.8` CV deaths) give unadjusted `SE ≈ 0.470` and `0.746`, aligning with the covariate-adjusted `SE = 0.565` and `0.841` and confirming the Fine-Gray models used the full (`~558–559`) cohort (not `n ≈ 118`). Note that CV death has `4.5` events per variable across 10 predictors (`7.7` for MACE) with apparent C-statistic gains of `+10.5` and `+9.5` percentage points and no reported internal validation.

## Strongest Innocent / Alternative Explanations

1. **Pre-imputation complete-case correlation (`n ≈ 118–119`):** The authors may have computed pairwise correlations accurately on unimputed complete biomarker pairs before applying kNN (`k = 5`) imputation to complete the `N = 559` dataset. This makes `r = 0.23, p = 0.012` arithmetically exact for that subset and also helps explain why the post-imputation BRS variance exceeds what unimputed correlations predict (kNN imputation from shared clinical covariates induces positive inter-biomarker correlation). **However, this explanation is not benign:** it implies ~78%–80% pairwise missingness (e.g., one biomarker ~79% missing or two biomarkers each ~55% missing) handled by single deterministic kNN imputation with zero disclosure of missingness rates and no propagation of imputation uncertainty into the Fine-Gray CIs, `p`-values, or C-statistics.
2. **Simple typographical/transcription error in `p` or `r`:** If `r = 0.23` was computed on `N = 559` and `p = 0.012` was transcribed in error (true `p = 3.81 × 10⁻⁸`, e.g., copied from a different test), or if true `r = 0.11` was misprinted as `0.23`, the error would be a localized reporting mistake that does not invalidate the Fine-Gray sHRs or C-statistic gains (which pass internal Wald checks).
3. **Raw skewed Pearson attenuation for BRS variance:** If correlations were computed with Pearson's `r` on untransformed right-skewed biomarker concentrations (despite Methods noting non-normality), extreme outliers could attenuate continuous Pearson `r` relative to median-dichotomized `φ`. This could explain the BRS variance tension independently of kNN imputation, though it cannot explain `r = 0.23, p = 0.012` at `N = 559` under standard software `t`-tests.
4. **Forced-100% rounding or 1-patient exclusion for `17.6%`:** The impossible `17.6%` at `N = 559` could benignly reflect either `N = 558` (1 patient missing BRS) or manually adjusting `(99, 182, 172, 106)/559 = (17.7%, 32.6%, 30.8%, 19.0%)` (sum `100.1%`) down by `0.1%` to force `100.0%`.
5. **Uninspected figure graphics:** The pinned PMC XML reading copy includes full text and `Fig. 1` captions but not rendered pixel images of `Fig. 1A–D`; `Fig. 1A` may list exact group counts (`N`) clarifying `558` vs. `559` or missingness.

## What Would Definitively Resolve This

1. **Author disclosure of pre-imputation missingness and correlation `n`:** Exact non-missing counts for NT-proBNP, galectin-3, homocysteine, and all three pairwise complete-case overlaps, plus confirmation of whether `r = 0.23, p = 0.012` used Pearson or Spearman, raw or log-transformed values, and unimputed (`n ≈ 118`) or imputed (`N = 559`) data.
2. **Inspection of published `Fig. 1A–D` images** for exact BRS stratum `N` counts and any missing-data annotations.
3. **Sensitivity analysis:** Re-running the Fine-Gray models and C-statistic/NRI/IDI comparisons on (a) complete unimputed cases and (b) multiple imputation (Rubin's rules) with internal validation (bootstrap/cross-validation) if biomarker missingness was indeed substantial.
