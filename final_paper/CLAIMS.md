# Claim and figure map

[English PDF](ECE639_Final_Paper_EN.pdf) · [Русский PDF](ECE639_Final_Paper_RU.pdf) · [Verification](CHECKS.md) · [Build](README.md)

Page numbers, equations and tables agree across editions. All analysis inputs below come from [revision 44fdbcbea2e23041baed8a9e49bcde6931a8bbe8](https://github.com/DimitriBolt/ECE639-CO2-Sensor-Detection/tree/44fdbcbea2e23041baed8a9e49bcde6931a8bbe8). Figures use their paper numbers. Saved file prefixes retain the stage numbering.

## What each number measures

| Setting | Known quantity | Reportable quantity |
|---|---|---|
| Simulated Gaussian windows | Generated hypothesis, fitted parameters, dependence law and threshold | Model probabilities and finite test fractions for false alarms, detection and misses |
| Transformed measured windows | Window identity and imposed scale | Fraction flagged, paired change and conditional interval |
| Original measured windows | Measurements and fixed decisions | Window alarm counts and fractions, with dependence from overlap and persistence |
| Physical failure | Independent state labels unavailable | No confirmed failure, field sensitivity or field false-alarm estimate |

## Evidence by page

| Page | Claim or mathematical step | Source and reproduction |
|---|---|---|
| 1 | The site, motivating audit and plateau question | [LEO facility](https://biosphere2.org/research/research-initiatives/landscape-evolution-observatory-leo), [audit identification and digest](../DATA_ACCESS.md), [original proposal](../output/pdf/ECE_639_Project_Proposal_CO2_Dimitri_Bolt.pdf). The audit supplies motivation. |
| 1, 5, 8 | Abstract results | Tables 3 and 4 below. The denominator in the contraction experiment is always 136. |
| 2 | West inventory, 90 days, 80 channels, 76 with data, 442,905 source rows | [Inventory](../output/ece639_co2/tables/stage01_2026-10-29/sensor_inventory.csv), [summary](../output/ece639_co2/tables/stage01_2026-10-29/analysis_summary.json), [time zone](../output/ece639_co2/data/stage01_2026-10-29/timezone_confirmation.json). Count rows of the inventory with positive `raw_records` and sum that column. The inventory total covers more than the three analyzed channels. |
| 2 | Sensors 1004, 1005, 1020, geometry, 8,638 records each and 8,632 usable out of 8,639 slots | [Selected sensors](../output/ece639_co2/tables/stage01_2026-10-29/selected_sensors.csv). Coordinates are in meters. The reporting grid allows seconds of jitter. Coverage rounds to 99.919%. |
| 2 | Filters, 15-minute nominal cadence, consecutive windows, two four-hour guards and disjoint periods | [Configuration](../output/ece639_co2/data/stage01_2026-10-29/analysis_config.json), [preparation and window rules](../output/ece639_co2/scripts/stage01_analysis.py), [overlap checks](../output/ece639_co2/tables/stage02_2026-10-30/partition_overlap_checks.csv). Sixteen readings span fifteen nominal intervals. |
| 2–4 | Table 1 and Eqs. (3)–(7). Fitted Gaussian laws and sufficient statistics | [Training estimates](../output/ece639_co2/tables/stage02_2026-10-30/training_parameter_estimates.csv), [fixed models](../output/ece639_co2/data/stage02_2026-10-30/models_and_config.json), [derivation](../output/ece639_co2/details/02_gaussian_lrt_derivation.md). Divisors are N for the training fit and n for a test window. Sensor 1020 supplies no fitted hypothesis. |
| 3, 12 | Eqs. (1)–(2) and Appendix A. Neyman–Pearson comparison and factorization | Week 3, Thm. 3.1 and Week 4, Ex. 3.4, cited in [references](references.tex). On the LRT boundary the optional randomization attains size exactly. Empirical rules keep a strict comparison. The Laplace example illustrates the limit of sufficiency. |
| 4 | Table 2 and Eq. (8). Field thresholds, 102 alarms out of 2,049 per rule | [Two saved cutoffs by n](../output/ece639_co2/tables/stage02_2026-10-30/real_calibration_thresholds.csv), [three at n = 16](../stage03/thresholds.csv). Order index 1 + ceil(0.95 × 2048) = 1947, counting from 1. Apply to negative variance before reversing the inequality. |
| 5, 13 | Table 3 and Appendix B. A and B, lengths 4, 8 and 16 | [Settings](../output/ece639_co2/data/stage02_2026-10-30/models_and_config.json), [simulation cutoffs](../output/ece639_co2/tables/stage02_2026-10-30/simulation_thresholds.csv), [operating points](../output/ece639_co2/tables/stage02_2026-10-30/simulation_results.csv), [saved scores](../output/ece639_co2/data/stage02_2026-10-30/simulation_evaluation_scores.parquet), [ROC coordinates](../output/ece639_co2/tables/stage02_2026-10-30/simulation_roc.parquet). Separate calibration and evaluation streams, shared null sample across A and B. |
| 5–6 | Scenario B at n = 16 distinguishes nominal, fitted and observed levels | In the [results](../output/ece639_co2/tables/stage02_2026-10-30/simulation_results.csv) select B, 16, zero correlation and Gaussian LRT. The target is 0.05, the fitted null gives 0.0483198973 at −406.32125285, and evaluation gives 1,047/20,000. The mean AUC is 0.501709165. With 20,000 successes the Wilson lower endpoint is 0.999807964. |
| 6, 13 | Eq. (9), Table 6. Temporal sensitivity | [Lag summary](../output/ece639_co2/tables/stage01_2026-10-29/lag1_summary.csv) gives 0.6076278112 for 91 blocks from 1004 over the extract. The illustrative AR(1) uses 0.61. In [simulation results](../output/ece639_co2/tables/stage02_2026-10-30/simulation_results.csv), filter A, 16, LRT. The three false-alarm numerators are 954, 3,951 and 1,087 with denominator 20,000. |
| 7, 14 | Prof. Wu's comment, Eq. (10), Table 7 and Q–Q diagnostics | Instructor feedback supplied by the student, [speaker Q&A](../presentation/SPEAKER_EN.md), [diagnostics](../stage03/diagnostics.csv) and [definitions](../stage03/robustness.py). For each sensor use 4,317 training readings and 267 disjoint windows. The model SD for the mean is the fitted reading SD divided by four. The fitted central ranges describe agreement with the reference distribution. |
| 8, 15 | Eqs. (11), (12), (D.1) and Table 4. Contraction and uncertainty | [Input hashes, dates and identity checks](../stage03/checks.json), [rates and intervals](../stage03/controlled_rates.csv), [paired rule differences](../stage03/paired_detector_differences.csv), [method](../stage03/REPORT_EN.md). Four scales × 136 windows. At half SD the variance is one quarter. The absolute gain is 116/136 = 85.3 percentage points. Resample 23 local end dates in circular blocks of three, 6,000 replicates, seed 63903. |
| 1, 9 | Table 5. Original rolling windows and the scale of manual review | [Field summary](../output/ece639_co2/tables/stage02_2026-10-30/real_evaluation_summary.csv). The total is 3 × (2,180 + 2,168 + 2,144) = 19,476. The 61/2,144 rolling alarms for 1004 at n = 16 use a different denominator from 3/136 in the disjoint subset. Zero discordant windows concerns only the two Stage 2 rules. The checks proposed for 1005 and 1020 use the positions in Figure 2 and the patterns in Figure 8. They are recommendations for follow-up. |
| 10 | Interpretation and next work | [Label status](../output/ece639_co2/data/stage01_2026-10-29/ground_truth_status.json), [research plan](../ROADMAP.md), [speaker script](../presentation/SPEAKER_EN.md) and [Russian notes](../presentation/NOTES_RU.md). The 5% target applies to a single window under the null. Counting runs of alarms is a proposed way to estimate workload. No sensor, profile or annual episode rate was estimated. The 14 planned profiles and the roughly 14-year multi-slope archive describe future work. Coverage must be established for each sensor. |

## Three likelihood-ratio settings

| Setting | Alternative and calibration | Consequence |
|---|---|---|
| Scenario A | Mean and variance from 1005. Simulated null calibration. | The score peaks at a finite mean for any fixed window variance. Appendix A completes the square. |
| Scenario B | Mean from 1004, variance from 1005. Separate simulated cutoff for this score. | The score ranks squared distance from the common population mean. Its radius uses n degrees of freedom. |
| Field LRT | Same fitted ratio as A. Threshold calibrated on measured 1004 windows. | The alternative remains fixed during contraction about each window's own mean. Eq. (12) explains why a positive score change can leave every decision unchanged. |

The empirical low-variance rule uses only the window variance. Subtracting the window mean removes one degree of freedom in the i.i.d. normal reference. This rule differs from the matched-mean LRT.

## Figure inventory

[Shared captions and paths](figures.tex) · [Geometry, equations and tables](shared.tex) · [Submitted presentation](../presentation/ECE639_CO2_Detection.pdf)

| Figure / page | Illustration | Original |
|---|---|---|
| 1 / 1 | Centered measured traces, August 20 | [Presentation image](../presentation/assets/ordinary_centered.jpg), from [Stage 1](../output/ece639_co2/figures/03_ordinary_vs_plateau.png) |
| 2 / 2 | English profile drawing | Typeset from the [slide 3 layout](../presentation/main.tex) and [selected coordinates](../output/ece639_co2/tables/stage01_2026-10-29/selected_sensors.csv) |
| 3 / 4 | Fitted marginal models | [12](../output/ece639_co2/figures/stage02/12_gaussian_density_models.png) |
| 4 / 5 | ROC curves and calibrated points | [14](../output/ece639_co2/figures/stage02/14_roc_curves.png) |
| 5 / 6 | Independent and AR(1) calibration | [16](../output/ece639_co2/figures/stage02/16_temporal_correlation_effect.png) |
| 6 / 7 | Histograms and reference densities | [19](../stage03/figures/19_distributions.jpg) |
| 7 / 8 | Training example of the contraction | [21](../stage03/figures/21_real_window.jpg) |
| 8 / 9 | Original records and rolling alarms | [17](../output/ece639_co2/figures/stage02/17_real_measurements_and_alarms.png) |
| 9 / 13 | Window length | [15](../output/ece639_co2/figures/stage02/15_detection_vs_window.png) |
| 10 / 14 | Q–Q plots, including tails | [20](../stage03/figures/20_quantiles.jpg) |
| 11 / 15 | Three rules and paired contrasts | [22](../stage03/figures/22_detection_performance.jpg) |

The LaTeX layout crops the standalone heading above Stage 2 panels to avoid duplicated figure numbers. Captions supply the context. All archived image bytes are unchanged.
