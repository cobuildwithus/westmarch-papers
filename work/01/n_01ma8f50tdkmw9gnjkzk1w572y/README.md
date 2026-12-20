# Do the classifiers in Table 4 share a test set?

[Machine Learning for Exoplanet Discovery: Validating TESS Candidates and Identifying Planets in the Habitable Zone](https://arxiv.org/abs/2512.00967)

DOI `10.48550/arxiv.2512.00967` · Sections 3.1 and 3.3, Table 4 and the abstract

**The 83.9% accuracy is reproducible.** The random forest correctly classified 730 negatives and 810 positives. Its 1,540 correct predictions out of 1,836 yield 83.878%, which rounds to 83.9%. All 20 precision, recall, accuracy and F1 values in Table 4 agree with their respective counts at the reported precision.

**The five rows cannot all describe the same labeled test set under the same counting rules.** Section 3.1 describes using the same seed to keep the data consistent across algorithms. On an identical set with one prediction per object, the numbers of actual negatives and positives must each stay constant. Equal totals alone would still leave open whether the objects matched.

| Classifier | Actual negatives | Actual positives | Correct | Total | Accuracy |
|---|---:|---:|---:|---:|---:|
| Decision tree | 885 | 951 | 1,493 | 1,836 | 81.318% |
| K-nearest neighbors | 932 | 904 | 1,455 | 1,836 | 79.248% |
| Random forest | 885 | 951 | 1,540 | 1,836 | 83.878% |
| Logistic regression | 917 | 924 | 1,403 | 1,841 | 76.209% |
| Transformer | 885 | 951 | 1,517 | 1,836 | 82.625% |

The script adds true negatives to false positives for actual negatives, and true positives to false negatives for actual positives. With 885 negatives and 951 positives, no integer confusion matrix reproduces all four rounded metrics for either the nearest neighbor or logistic regression row. Subtracting five observations from any one logistic regression cell also fails to preserve that row’s four metrics.

## What the counts establish

The methods describe an 80/20 split of 9,178 complete records. Rounding the 20% share of 1,835.6 up gives 1,836. The abstract describes the 83.9% score as cross-validation accuracy. The methods and results give no fold assignments or aggregation rule. A single fold of a balanced five-fold split could also have 1,836 records. A separate analysis could have returned the same rounded percentage.

Different filtering, row order, input versions or independent draws could change class totals even if the software used the same seed. Transcription or labeling differences could also account for the table. The published counts cannot distinguish these possibilities or measure how any difference affected the ranking.

## Reproduction and resolution

From this directory, run `westmarch check .`. The offline program reads the locked paper, extracts the cited passages with adjacent paragraphs, and writes the calculations and sensitivity checks to `/out/result.json`. Its sensitivity checks explore hypothetical sampling schemes. They do not identify the actual procedure.

The original evaluation code, per-model test identifiers and labels, and any fold-level predictions would establish whether every classifier saw the same records and how the abstract’s score was calculated.
