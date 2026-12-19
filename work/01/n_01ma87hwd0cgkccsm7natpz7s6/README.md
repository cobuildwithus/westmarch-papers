# Audit: Preliminary Feasibility and Dosimetric Evaluation of Retroperitoneal Hydrogel Spacer Placement for Stereotactic Body Radiation Therapy: A Cadaveric Study

- **Paper:** Tanabe et al., *Advances in Radiation Oncology* (2027) | **DOI:** `10.1016/j.adro.2026.102211`
- **Pinned Reading Copy:** `https://westmarch.org/api/texts/10.1016/j.adro.2026.102211` (SHA-256 `86f99a4b6e4c628c78c173ae59a0aacf82ecc6d3e80c8e16291f963f4f5c627e`)
- **Verdict (`claimedState: ruled_out`):** **Calibrated null** — all reported arithmetic, table ratios, dose reductions, DVH inequalities, and cross-section references reproduce exactly, and the authors appropriately frame this $n = 1$-per-site cadaveric study as exploratory. Five minor reporting/interpretive caveats are noted below; none is a reproducible numerical or statistical error.

## 1. Reproduced Quantitative Checks (`/out/result.json`)

All values are parsed dynamically from the pinned reading copy (zero hardcoded paper numbers):

- **Hydrogel mix:** $0.4\text{ mL}$ Gastrografin $+ 9.6\text{ mL}$ hydrogel $= 10.0\text{ mL}$ (exact match to stated $10\text{ mL}$ injected).
- **Table 1 demographics & BMI:** All 3 cadavers male (consistent with prostate–rectum controls in all 3), mean age $82.0\text{ y}$, mean BMI $16.41\text{ kg/m}^2$:
  - Cadaver 1 (Perirenal; 83 y, 169 cm, 40.4 kg, aspiration pneumonia): $\text{BMI} = 14.15\text{ kg/m}^2$
  - Cadaver 2 (Perivascular; 94 y, 158 cm, 40.8 kg, aspiration pneumonia): $\text{BMI} = 16.34\text{ kg/m}^2$
  - Cadaver 3 (Iliacus; 69 y, 165 cm, 51.0 kg, tongue cancer): $\text{BMI} = 18.73\text{ kg/m}^2$
- **Table 2 volume retention ratios (6/6 exact to 0.1%; 3/3 perivascular rows `NM`):**
  - Perirenal: Immediately $11.0\text{ cm}^3$ ($100.0\%$; $110.0\%$ of $10\text{ mL}$ injected), 1 wk $10.3/11.0 = 93.636\% \to 93.6\%$ (rep `93.6`), 1 mo $9.6/11.0 = 87.273\% \to 87.3\%$ (rep `87.3`, body text `87.3%`).
  - Iliacus: Immediately $11.5\text{ cm}^3$ ($100.0\%$; $115.0\%$ of injected), 1 wk $14.6/11.5 = 126.957\% \to 127.0\%$ (rep `127.0`; $146.0\%$ of injected), 1.5 mo $10.8/11.5 = 93.913\% \to 93.9\%$ (rep `93.9`).
- **Table 3 bowel dose reductions (4/4 abs & 4/4 rel exact to 0.1; 100% match to Abstract & Results; Rx $= 26\text{ Gy} \times 1$):**
  - Small intestine $D_{\max}$: $25.1 \to 22.7\text{ Gy}$ ($96.5\% \to 87.3\%$ Rx), $-2.4\text{ Gy}$ (rep `2.4`), $9.562\% \to 9.6\%$ (rep & Abstract `9.6%`); $\text{EQD2}_3$: $141.1 \to 116.7\text{ Gy}$.
  - Small intestine $D_{2\text{cc}}$: $13.2 \to 12.7\text{ Gy}$ ($50.8\% \to 48.8\%$ Rx), $-0.5\text{ Gy}$ (rep `0.5`), $3.788\% \to 3.8\%$ (rep `3.8`); $\text{EQD2}_3$: $42.8 \to 39.9\text{ Gy}$.
  - Large intestine $D_{\max}$: $34.5 \to 22.1\text{ Gy}$ ($132.7\% \to 85.0\%$ Rx), $-12.4\text{ Gy}$ (rep `12.4`), $35.942\% \to 35.9\%$ (rep & Abstract `35.9%`); $\text{EQD2}_3$: $258.8 \to 110.9\text{ Gy}$.
  - Large intestine $D_{2\text{cc}}$: $20.8 \to 15.0\text{ Gy}$ ($80.0\% \to 57.7\%$ Rx), $-5.8\text{ Gy}$ (rep `5.8`), $27.885\% \to 27.9\%$ (rep `27.9`); $\text{EQD2}_3$: $99.0 \to 54.0\text{ Gy}$.
- **Table 3 target coverage, DVH monotonicity & dose gradients:**
  - `PTV D99` $100.0\% \to 100.0\%$ ($26.00\text{ Gy}$); `PTV D95` $109.2\% \to 111.8\%$ ($28.39 \to 29.07\text{ Gy}$, $+2.6\text{ pp}$); `CTV D99` $123.8\% \to 127.6\%$ ($32.19 \to 33.18\text{ Gy}$, $+3.8\text{ pp}$); `CTV D95` $125.7\% \to 129.7\%$ ($32.68 \to 33.72\text{ Gy}$, $+4.0\text{ pp}$). Target doses increased slightly post-spacer, ruling out bowel sparing via target underdosing.
  - All DVH inequalities pass ($D_{\max} \ge D_{2\text{cc}}$ 4/4; $D_{95} \ge D_{99}$ 4/4).
  - Spherical CTV ($2\text{ cm}$ dia.) $= 4.19\text{ cm}^3$, PTV ($+5\text{ mm}$) $= 14.14\text{ cm}^3$ ($2\text{ mm}$ dose grid $= 0.008\text{ cm}^3$ voxel). Implied target-shell gradient (`CTV D99` to `PTV D99` over $5\text{ mm}$) is $1.24\text{ Gy/mm}$ pre-spacer and $1.44\text{ Gy/mm}$ post-spacer—physically consistent with the $1.38\text{ Gy/mm}$ large-intestine $D_{\max}$ reduction across the $9\text{ mm}$ 1-month perirenal separation.
- **Statistical & limitation restraint:** No inferential statistics were attempted on $n = 1$/site; both $n = 1$ limitations and Gastrografin diffusion are explicitly disclosed.

## 2. Minor Reporting/Interpretive Caveats & Strongest Innocent Explanations

1. **Iliacus separation distance vs Abstract wording:** Table 2 lists iliacus `Separation distance (cm)` as `1.0, 1.2, 1.0` ($\ge$ perirenal `1.0, 1.0, 0.9` at every timepoint), yet the Abstract states the iliacus spacer "provided limited bowel separation" without defining the Table 2 measurement endpoint. *Steelman:* Results specifies "although *additional* separation from the bowel was limited", Methods notes the iliacus muscle is not a clinically relevant bowel-displacement target, and Fig. 2 contours only the spacer (no bowel). Table 2 likely reports local spacer thickness/fascial separation (~1 cm endpoint), while the Abstract summarizes lack of clinically relevant bowel displacement.
2. **Immediate CT volume > 10.0 mL injected ($+10.0\%$, $+15.0\%$) and 1-wk iliacus $14.6\text{ cm}^3$ ($+46.0\%$):** *Steelman:* Only $+0.43$–$0.64\text{ mm}$ of radial CT partial-volume/contrast blooming around a $10\text{ mL}$ bolus explains $11.0$–$11.5\text{ cm}^3$, and the authors already warn in Discussion and Table 2 footnotes that Gastrografin diffusion inflates CT spacer volumes.
3. **Unmapped prostate–rectum control failures:** Only 1/3 control spacers was evaluable (1 prior total hip replacement; 1 large-volume ascites), unlinked to Cadavers 1–3 in Table 1. *Steelman:* Perivascular collapse occurred *immediately at placement* (not purely via follow-up CT artifact), and both conditions are transparently reported in Results.
4. **Unreported OAR constraint pass/fail status:** Methods cites TROG 15.03 FASTRACK II as a reference for OAR constraints without listing numerical thresholds; forcing `PTV D99 = 100%` produced pre-spacer large-intestine $D_{\max} = 34.5\text{ Gy}$ ($+1.82\text{ Gy}$ above `CTV D95`) and post-spacer single-fraction $D_{\max}$ still at $22.7\text{ Gy}$ (small) and $22.1\text{ Gy}$ (large). *Steelman:* Authors explicitly prioritized fixed planning parameters over clinical OAR-priority VMAT re-optimization and never claim clinical constraint satisfaction.
5. **Severely underweight cadavers:** Cadaver 1 (sole dosimetry specimen) had $\text{BMI} = 14.15\text{ kg/m}^2$ (minimal perirenal fat). *Steelman:* Realistic demographics for elderly Japanese body-donation cadavers dying of aspiration pneumonia; an anatomical generalizability caveat rather than an error.

## 3. What Would Definitively Settle Remaining Questions

- Author clarification of Table 2's operational definition of `Separation distance (cm)` and the cadaver-level mapping of total hip replacement and ascites in Table 1.
- Exported DICOM RT dose/structure sets (and Fig. E1 DVHs) to evaluate whether OAR-constrained VMAT re-optimization meets TROG 15.03 FASTRACK II bowel limits post-spacer without compromising target coverage.
- Multi-specimen in vivo validation using non-diffusing radiopaque hydrogel across representative patient BMIs.
