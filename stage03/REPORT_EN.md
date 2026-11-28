# Does a Gaussian detector notice when a CO₂ sensor goes quiet?

**ECE 639 · Stage 3 · LEO West.** An artificially flattened record can keep its original mean. On 136 non-overlapping evaluation windows from sensor 1004, halving the within-window standard deviation increased alarms under a simple lower-variance rule from 6 to 122. The two frozen field rules each flagged the same three windows before and after the change. [Русский](REPORT_RU.md) · [Results notebook](03_robustness.ipynb)

## Prof. Changlong Wu's question about representation

Let $y_1,\ldots,y_n$ be independent observations from one Gaussian distribution, with unknown mean and variance. Write $m=n^{-1}\sum_i y_i$ and $v=n^{-1}\sum_i(y_i-m)^2$ in ppm². The likelihood depends on the measurements only through $(m,v)$ because

$$
\sum_i(y_i-\mu)^2 = n v + n(m-\mu)^2.
$$

The factorization criterion gives sufficiency for the Gaussian location–scale family. It also permits evaluation of the two fixed Gaussian likelihoods in Stage 2. For other distributions the moments can omit information about shape and tails. In a correlated sequence, even the order of observations can matter. I therefore treat the moments as features in field data and check their behavior empirically. A plug-in LRT inherits the Neyman–Pearson optimality statement only under the relevant simple, specified models and appropriate null calibration.

## How closely do the observations follow the model?

Training was 1 August–14 September 2026, Phoenix time. Each sensor supplied 4,317 valid readings and 267 disjoint windows of 16 readings. The fitted marginal Gaussian uses each sensor's training mean and maximum-likelihood variance. Under independent observations, the window mean has standard deviation $\sigma/4$, and $16v/\sigma^2$ has a $\chi^2_{15}$ distribution. A separate Gaussian fit to the window means is shown as a descriptive overlay. All Q–Q plots include the tails. [Histograms and densities](figures/19_distributions.jpg) · [Q–Q plots](figures/20_quantiles.jpg) · [Quantiles and full ranges](diagnostics.csv)

| Sensor | Reading skewness | Observed SD of window means / i.i.d. prediction, ppm | Window means inside model's central 95% | Variances inside model's central 95% |
|---|---:|---:|---:|---:|
| 1004 | −1.04 | 37.23 / 10.20 | 52.8% | 1.9% |
| 1005 | +0.10 | 1.17 / 0.96 | 89.9% | 93.3% |
| 1020 | −8.95 | 43.50 / 31.43 | 92.1% | 21.3% |

Sensor 1004 has a long lower tail and its means vary much more than the i.i.d. formula predicts. Sensor 1005 is closer to the fitted marginal Gaussian. Sensor 1020 has an especially pronounced lower tail, and its window variances span several orders of magnitude. Serial persistence and changing levels can both contribute to the discrepancy. The plots do not distinguish their causes.

## A paired test on real windows

I retained the Stage 2 dates, chronological guard of four hours at each boundary, contiguous valid segments and strict thresholds. The existing field LRT compares reference 1004 with high-level plateau model 1005 (Scenario A). The matched-mean alternative in the earlier Monte Carlo study is a different hypothesis. For comparability all three rules use the same 2,049 rolling calibration windows from sensor 1004, 15 September–6 October. The two existing cutoffs are frozen. Calibration places the new cutoff in the lower 5% tail using the original strict exceedance convention applied to $-v$. Ties at the cutoff give no alarm. Each rule flagged 102/2,049 calibration windows. [Thresholds](thresholds.csv) · [Stage 2 detector](../output/ece639_co2/details/02_gaussian_lrt_derivation.md)

| Rule | Alarm condition |
|---|---|
| Upper concentration | $m>624.6666$ ppm |
| Field Gaussian LRT | $\log(p_1/p_0)>-10{,}433{,}218.0801$ |
| Lower variance | $v<106.2188$ ppm² (SD below 10.31 ppm) |

From the previously examined 7–29 October evaluation period, I retained every earliest eligible window whose first sample followed the last sample of the preceding selected window. Each of the 136 original windows contains 16 actual observations. For each one I formed $y_i^{(\lambda)}=m+\lambda(y_i-m)$. The centered residuals sum to zero, so the transformed mean is $m$. Each residual about that mean is multiplied by $\lambda$, giving $v_\lambda=\lambda^2 v$. All 544 window/condition pairs were checked against these identities. Maximum discrepancies were $1.14\times10^{-13}$ ppm and $5.97\times10^{-13}$ ppm². [One measured window](figures/21_real_window.jpg) · [Animation](animations/variability_reduction.mp4) · [Numerical checks](checks.json)

| Remaining SD | Concentration | Gaussian LRT | Lower variance | Increase for lower variance, percentage points (95% interval) |
|---|---:|---:|---:|---:|
| Original | 3/136 (2.2%) | 3/136 (2.2%) | 6/136 (4.4%) | Reference |
| 1/2 | 3/136 (2.2%) | 3/136 (2.2%) | 122/136 (89.7%) | +85.3 (+79.6, +90.6) |
| 1/4 | 3/136 (2.2%) | 3/136 (2.2%) | 135/136 (99.3%) | +94.9 (+90.5, +98.5) |
| 1/10 | 3/136 (2.2%) | 3/136 (2.2%) | 136/136 (100%) | +95.6 (+92.0, +98.6) |

The intervals are percentile intervals for the **paired change** with fixed thresholds. I resampled blocks of three consecutive local dates, wrapping at the boundary of the 23-day series (6,000 replicates, seed 63903). Every window on a sampled end date carried all four variants and three rules together. The intervals describe sampling variation within this short record, conditional on the assumed block length. Dependence extending over longer periods and threshold-estimation uncertainty are additional sources of variation. [Performance figure](figures/22_detection_performance.jpg) · [Rates](controlled_rates.csv) · [Paired rule comparisons](paired_detector_differences.csv)

## What follows from this experiment?

The Gaussian experiment captured the behavior of specified alternatives. On real windows a Gaussian high-plateau score was insensitive to this form of variability loss, while one directly calibrated feature detected the imposed change. The mean threshold is invariant by construction. The numerical LRT score can move without crossing its cutoff. A lower-tail rule can also flag genuinely quiet atmospheric or soil conditions. Evaluation had been viewed in earlier work. There are no independent service or calibration labels, no physical-failure rate estimate, and no guaranteed field false-alarm rate.

I have incorporated this pilot into the broader CO₂ transport research under Prof. Ildar Gabitov. The next task is to identify usable three-depth periods at 14 vertical profiles, estimate depth-specific reference behavior on earlier dates, and compare flags across depths in later years before using those intervals to interpret CO₂ gradients. The multi-slope audit covers roughly 14 years. Usable coverage is established separately for each profile. [Research plan](../ROADMAP.md) · [Data and audit provenance](../DATA_ACCESS.md)

Data for this study were provided by the Landscape Evolution Observatory Project, Biosphere 2, University of Arizona.
