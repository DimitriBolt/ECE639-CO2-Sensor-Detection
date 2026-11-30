# English speaker script

**Main talk, slides 1–13.** Budget about nine minutes, including a short clip. The four appendix slides are available for questions. [PDF](ECE639_CO2_Detection.pdf) · [Animation player](play.html) · [Пояснения по-русски](NOTES_RU.md)

### 1. Statistical detection of unreliable CO₂ records · 0:00–0:28

How can we automatically identify suspicious intervals in carbon dioxide sensor records, even when the reported concentration looks normal? I studied this problem at Biosphere 2 using short windows of real measurements. I will compare statistical detection rules for two patterns: unusually high, nearly constant readings and a loss of variability without a large change in concentration.

### 2. A laboratory for Earth and space · 0:28–1:05

Biosphere 2 began as an experiment in the self-sustaining environments that people might one day need in space. Today it provides a controlled setting for Earth science. The photograph shows part of the Landscape Evolution Observatory. Each of its three artificial basalt hillslopes has more than eighteen hundred sensors and sampling devices. These instruments follow the movement of water and gases through a landscape. Reviewing that volume of measurements by hand is a practical challenge.

### 3. The reliability problem · 1:05–1:42

Look at the two green dots in the left profile. They measure carbon dioxide at different depths at the same location. The sensor to their right samples another position on the West slope. A nearly constant record poses an immediate question. Is the soil environment really stable, or has the instrument stopped tracking changes? Professor Ildar Gabitov documented suspicious patterns in his audit. I use a statistical alarm to flag an interval for further investigation, not to declare a sensor faulty. I will explain how these alarms are generated when I introduce the detection rules on slide 8.

### 4. Why a questionable measurement matters · 1:42–2:16

This illustration comes from Lorenz's model of convection. I started the same three equations twice, changing the initial value of one variable by only one ten-thousandth. At the beginning the two traces are almost indistinguishable. Later their peaks occur at different times. The example shows how an input discrepancy can matter when interpreting a nonlinear model. This illustrates why measurement quality matters. My project addresses a different question: how to flag suspicious intervals in carbon dioxide records. I do not simulate or measure the effect of sensor errors on climate dynamics.

### 5. Research question and experimental data · 2:16–2:57

I asked whether a short window of sixteen consecutive readings can flag two types of suspicious behavior: a high plateau and unusually small fluctuations at an ordinary concentration. The second type matters because a sensor can stop tracking changes without reporting a high value. At the nominal cadence, sixteen readings represent a four-hour observation window. I used ninety days of records from LEO West, with the time boundaries shown here. Sensor 1004 provided a reference with ordinary variability; sensor 1005 showed a persistent high plateau. I reserved sensor 1020, which has a high level and occasional excursions, for an additional field application. Model fitting came first, calibration used later dates, and evaluation used October. The analysis kept gaps and required complete windows.

### 6. What an anomaly can look like · 2:57–3:33

These two series come from the same August day. I subtracted each sensor's daily mean and plotted the residuals on the same scale. Sensor 1004 moves by tens of parts per million. Sensor 1005 stays near its daily mean, which was around five thousand parts per million. Both the high level and the small deviations make it interesting. A moving window that straddles the start of a plateau can temporarily have high variance even when the settled plateau is quiet.

### 7. Two statistics from ECE 639 · 3:33–4:13

The mean tells us where the window sits. The variance tells us how far the observations spread around that mean. Likelihood measures how well a specified statistical model accounts for the observed window. For independent Gaussian readings, the likelihood of any mean and variance depends on the window only through these two numbers. In that precise sense the pair is sufficient. Professor Changlong Wu cautioned that the real data may not be Gaussian. If the distribution has unusual tails, or if the order of readings matters, sufficiency is no longer guaranteed. I therefore examine the model fit and test these features directly on real measurement windows.

### 8. Detector design · 4:13–4:56

I compared three rules. The first flags a high average concentration. The second calculates a log likelihood ratio for the trained reference and high-plateau models. Both rules come from the earlier stage of the project. The third asks whether the window variance lies unusually low in the calibration data. All three cutoffs used the same 2,049 reference windows and a target of five percent. I froze them before this comparison. The variance cutoff corresponds to a standard deviation of about ten parts per million.

### 9. Monte Carlo results · 4:56–5:40

In the Gaussian simulation, each hypothesis supplied twenty thousand evaluation windows. When the alternative represented a high, narrow plateau, both detectors found every simulated example at their calibrated operating points. I then kept the alternative mean equal to the reference mean and reduced its variance. The likelihood ratio built for that alternative again detected every example, while the high-concentration rule detected none. These are deliberately well-separated simulated cases. The matched-mean likelihood ratio is different from the fixed high-plateau score used on field records.

### 10. Correlation and non-Gaussian data · 5:40–6:26

Two observations put the model into perspective. First, when simulated neighbors had correlation of point six one, the original high-plateau LRT threshold produced about twenty percent false alarms. Calibrating under the same dependence brought that figure back close to five percent. Second, look at the training window means for sensor 1004. Their measured standard deviation was thirty-seven parts per million. Independence predicted about ten. The observations move together or change level over time, and their distribution has a longer lower tail than the fitted Gaussian.

### 11. Controlled variability loss · 6:26–7:28

I therefore took 136 non-overlapping real windows from sensor 1004. Within each window I multiplied every deviation from its own mean by the same factor. Watch the line contract toward its mean. Halving that factor halves the standard deviation and divides the variance by four, with no Gaussian noise added. At half variability the lower-variance rule flagged 122 windows, compared with six originally. The two older rules still flagged the same three. The paired increase for the new rule was about eighty-five percentage points. These are controlled changes to actual measurements, with the original and modified versions always compared together.

*Speaking cue: use the player on slide 11. The clip is about seven seconds and can run during the explanation.*

### 12. Real field alarms · 7:28–8:08

Here I return to the original October records. The earlier Stage 2 analysis used all eligible rolling windows, so its denominator is larger than the one in the paired experiment. Both field rules flagged 61 of 2,144 windows for sensor 1004 and every eligible window for 1005 and 1020. The small historical illustration on the right shows how a fixed score reacts to a separate transition. We have no independent service or calibration log to tell us which alarms correspond to physical failures.

### 13. My next study under Prof. Gabitov · 8:08–9:05

I have incorporated this mini-research project into a larger study of carbon dioxide transport at Biosphere 2. I will continue it under Professor Ildar Gabitov's supervision. My next target is fourteen vertical profiles with three sensors at different depths in each. The wider observatory record spans roughly fourteen years. I will first determine when all three depths have usable measurements. I will calibrate each depth on earlier periods, freeze the cutoffs, and compare alarms across depths in later years. That will let us mark questionable intervals before interpreting a vertical concentration gradient as evidence about transport. The pilot gives us a specific starting point: check how the readings vary as well as how high they are.

## Optional responses to questions

### Prof. Wu's question: Why use a Gaussian model if the measurements may not be Gaussian?

**Suggested spoken answer (about 40 seconds).** The Gaussian model was my initial working assumption because it gives a tractable likelihood-ratio detector. Under independent Gaussian sampling, the window mean and variance are sufficient statistics. However, I do not assume that real sensor measurements necessarily satisfy these conditions. I checked the empirical distributions and temporal dependence, and then tested three fixed detection rules on real measurement windows with artificially reduced variability, without adding Gaussian noise. I use the mean and variance as informative features, rather than claiming universal sufficiency. The empirical variance threshold detected the imposed variability loss, but it does not guarantee a five-percent false-alarm probability in the field or identify confirmed physical failures.

**Slides to show:** [slide 14 — Gaussian likelihood and sufficiency](ECE639_CO2_Detection.pdf#page=14) for the mathematical justification; [slide 10 — The field data challenge the Gaussian model](ECE639_CO2_Detection.pdf#page=10) and [slide 15 — Empirical versus model quantiles](ECE639_CO2_Detection.pdf#page=15) for model mismatch; [slide 11 — A quiet window can keep its original mean](ECE639_CO2_Detection.pdf#page=11) for the controlled real-data experiment. On slide 11, point out that the low-variance rule flagged 122 of 136 modified windows versus 6 of 136 originals, while the two fixed Stage 2 rules each retained 3 alarms. The field Gaussian LRT was designed for a high plateau, not the matched-mean alternative; its limited response does not contradict Neyman–Pearson optimality under the specified models.

**14 · Sufficiency.** The within-window sum of squares plus the displacement of the mean accounts for the full quadratic term. Exact sufficiency follows for the independent Gaussian family. Physical failure probabilities need external labels.

**15 · Q–Q plots.** Each row corresponds to a sensor. The left and middle columns compare with Gaussian reference quantiles. The right column compares variance with a scaled chi-square reference. Systematic curvature or separation from the diagonal shows where that reference fails.

**16 · Paired uncertainty.** A sampled date carries every original window and all of its transformed versions together. Resampling blocks of three dates retains some serial dependence. The intervals condition on this record and the fitted cutoffs.

**17 · Credits.** The facility and data are credited to Biosphere 2 and the Landscape Evolution Observatory. The audit, historical motivation, photographs and AI assistance are identified on the slide and in the source notes.
