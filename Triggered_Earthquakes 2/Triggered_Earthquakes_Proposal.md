# [New problem] How sharp is the break in the magnitude distribution of triggered earthquakes?

## Field

Geophysics — statistical seismology and earthquake triggering

## Statement

A magnitude 3 earthquake can trigger both smaller and larger earthquakes nearby. Smaller earthquakes are more common. If we group the triggered earthquakes by magnitude, does their number drop more steeply once we pass magnitude 3? Or does the drop become steeper gradually, for example, between magnitudes 2.9 and 3.1?

Use the Southern California earthquake catalog to estimate the width of this transition around the magnitude of the triggering earthquake. If the catalog cannot tell the two cases apart, how wide could the transition be and still look sharp?

## Best known result

Nandan, Ouillon and Sornette (2019) [1] found evidence in California for two slopes in the magnitude distribution of directly triggered earthquakes. The slope became steeper near the magnitude of the triggering earthquake. Taroni (2024) [3] used a different test and found no significant magnitude correlation after accounting for missing events in Southern California. This makes it important to check which earthquakes the network may have missed.

Sornette and Petrillo (30 November 2026, preprint) [2] compared a sharp break at the triggering magnitude with a model that uses a single slope for each triggering magnitude. The sharp model gained 24.84 nats in total log score on 9,568 events in 2019–2022 and 8.82 nats in 2023–2025. Moving the break down or up by 0.25 magnitude units reduced the 2019–2022 score by 14.5 and 15.8 nats, respectively, with all other parameters fixed.

These comparisons help locate the change in slope. A gradual transition centered at the same magnitude could also fit the data. The authors explicitly leave the sharpness of this change open on [page 7, “Open questions”](https://arxiv.org/pdf/2611.41350v1#page=7).

## Why it matters

Some models predict a sharp change in slope at the magnitude of the triggering earthquake [1, 2]. Measuring the width would test that prediction and help assess how the choice of model affects the estimated chance that a triggered earthquake exceeds its trigger in size.

## How an answer can be checked

### What to measure

Let $M$ be the magnitude of a possible trigger and $m$ the magnitude of an earthquake it directly triggers. Estimate the transition width $w$ in local magnitude units. A reference model for the reported magnitude is

```math
\log p_w(m\mid M)=C_w(M)-\beta(m-1.50)-\delta h_w(m-M).
```

For each trigger and width, choose $C_w(M)$ so the probabilities sum to one over magnitudes 1.50 through 4.49 in steps of 0.01. For a sharp break use $h_0(x)=|x|$. For $w>0$ use

```math
h_w(x)=
\begin{cases}
x^2/w+w/4 & |x|<w/2, \\
|x| & |x|\geq w/2.
\end{cases}
```

For $\delta>0$, the slope of log probability changes from $-(\beta-\delta)$ to $-(\beta+\delta)$. A sharp break changes the slope without a jump in the probability curve. For a trigger of magnitude 3 and a width of 0.20, the change starts at 2.90 and ends at 3.10. If $\delta=0$, there is no break and its width cannot be identified.

### Data and scoring

Use the 1981–2025 Hauksson–Yang–Shearer catalog [4]. Select $33 \leq \mathrm{latitude}<35.5$ and $-119.5 \leq \mathrm{longitude}<-115.5$ in degrees. Keep local earthquakes with GrowClust locations, horizontal error $0 \leq e_h<1$ km and local magnitude $1.50 \leq M_L<4.50$.

We found 19,323 eligible events from 2016 through 2025. Use the following split for the reference comparison.

| Period | Events | Role |
|---|---:|---|
| 2016–2018 | 5,207 | Use the first 300 days for history. Fit the magnitude laws on the remaining 3,593 events. |
| 2019–2022 | 8,727 | Develop the analysis and compare predictions. |
| 2023–2025 | 5,389 | Freeze the analysis before a separate evaluation. Our pilot only counted these events. Study [2] already analyzed this public period. |

For each eligible event, predict its reported magnitude given its time, location and earlier events. The actual trigger is unknown. Average over a background component and possible earlier triggers using the same weights for every competing shape. The pilot considers eligible events in the preceding 300 days within 50 km. Simultaneous events cannot trigger each other. Never choose a trigger using future magnitudes.

Score each prediction by the natural logarithm of the probability assigned to the observed magnitude. Sum the scores over the same events. A positive difference in nats favors the first model. This comparison concerns the size of an event given that it occurred.

### Preliminary numerical evidence from the proposer

**Can we detect a change in slope?** We fitted each model separately on the training period. On the 8,727 development events, the sharp model gained **69.09 nats** over a single slope for triggered earthquakes. A gradual transition of width 0.20 gained **68.78 nats** over the same baseline. Both improved on that baseline in every year from 2019 through 2022. The gradual model retained **99.6% of the sharp model’s gain**.

**Can we measure the width?** The table gives the sharp model's total score minus each alternative's score. The pilot uses a smaller sample and simpler spatial and magnitude models than [2].

| Alternative | Difference in nats | Quarters favoring the sharp model |
|---|---:|---:|
| One slope for all triggered events | +69.088 | 13 of 16 |
| One slope that varies linearly with trigger magnitude | +29.912 | 14 of 16 |
| A common break at magnitude 3.13 for all triggers | +42.401 | 13 of 16 |
| Gradual change over 0.05 magnitude units | +0.018 | 11 of 16 |
| Gradual change over 0.10 | +0.078 | 9 of 16 |
| Gradual change over 0.20 | +0.307 | 10 of 16 |
| Gradual change over 0.40 | +0.918 | 10 of 16 |
| Gradual change over 0.80 | +1.277 | 10 of 16 |

The common-break fit reached its allowed upper bound of $\delta=1$, so its score depends on that constraint. Against width 0.20, the sharp model gained just 0.000035 nats per event on average. It scored lower in 2019 and higher in each of the next three years.

We resampled 16 calendar quarters with replacement 10,000 times, using the same draws for every model. We kept the fits fixed and rescaled the mean difference per event to 8,727 events. For width 0.20 the 95th percentile of the absolute change was 0.418 nats. The resulting range around the observed difference was **−0.111 to +0.725 nats**. The ranges included zero for all five positive widths. They describe score variability and cannot establish a confidence interval for the physical width. [Figure and score ranges](https://github.com/yzshi5/Triggered-Earthquake-Magnitudes/blob/9cf955bb0f45fdf162f313b96b07ebccd1380e06/Triggered_Earthquakes/evidence/transition.png) · [Event scores](https://github.com/yzshi5/Triggered-Earthquake-Magnitudes/blob/9cf955bb0f45fdf162f313b96b07ebccd1380e06/Triggered_Earthquakes/evidence/primary.csv)

**How does moving the break compare with widening it?** We fixed the slopes and weights at the sharp model’s values. For each possible trigger, we moved the break or widened the transition and normalized the probabilities again. We measured the loss relative to a sharp break at the trigger’s magnitude.

| Change applied to every trigger | Example for magnitude 3 | Total score loss across 8,727 events |
|---|---|---:|
| Move the break down by 0.25 | Sharp break at 2.75 | 20.011 nats |
| Move it down by 0.10 | Sharp break at 2.90 | 5.648 nats |
| Move it up by 0.10 | Sharp break at 3.10 | 0.595 nats |
| Move it up by 0.25 | Sharp break at 3.25 | 11.064 nats |
| Keep the center and widen the transition to 0.20 | Gradual change from 2.90 to 3.10 | 0.351 nats |

The centered gradual model lost 0.351 nats with fixed slopes and 0.307 nats with separately fitted slopes. Both comparisons show how closely a gradual transition can match the sharp model. The four shifts test only a few locations and cannot rule out smaller offsets.

**Where does the gain come from?** Of the 8,727 events, 2,242 occurred within 20 km and 24 hours after a local earthquake of reported magnitude 3.5 or larger. These events made up **25.7% of the sample and contributed 76.6% of the gain over no break**. When we excluded them from scoring and kept the histories unchanged, 6,485 events remained. The gain over no break fell to 16.18 nats and the gain over width 0.20 fell to 0.071 nats. This concentration makes it important to check both earthquake clustering and missed detections.

In a separate check, we doubled the spatial scale used to weight possible triggers and refitted the models on the training period. The gain over width 0.20 was 0.312 nats on the full sample, close to the original 0.307 nats.

**How much could the later sample resolve?** We considered a hypothetical sample of 5,389 events. We used the fitted sharp model’s parameters for both laws and changed only the width. Both laws share the same background, trigger weighting rules and conditional distributions of times and locations. Under these assumptions, with fixed sample size and no extra information from selection, the power to reject a sharp break when the true width is 0.20 is **at most 18%** at a 5% false positive rate. The [technical note](https://github.com/yzshi5/Triggered-Earthquake-Magnitudes/blob/9cf955bb0f45fdf162f313b96b07ebccd1380e06/Triggered_Earthquakes/Technical_Note.md#5-a-separate-bound-on-the-power-of-a-width-test) gives the derivation. This is a bound for a simplified experiment. We used only the event count from 2023–2025 and did not score its magnitudes.

### What would count as an answer?

1. **Estimate the width or bound the resolution.** Compare the five positive widths above with zero width, a single slope and a break fixed at one common magnitude. Report a calibrated 95% confidence set for the width. Allow for the possibility that there is no break. Alternatively, give a sharp model and a gradual model that both fit the observations and quantify how reliably they can be distinguished. Explain which conclusions apply to reported magnitudes and which extend to the underlying earthquake sizes.
2. **Check the uncertainty.** Simulate catalogs with known widths, including zero, and repeat the full fitting procedure. Report coverage, false positive rates and power. Vary magnitude errors for both events, rounding, missed detections after large earthquakes and uncertainty about which events triggered others. Test another smooth transition shape and repeat the analysis after removing individual swarms.
3. **Make the evidence reproducible.** Supply the catalog checksum, event IDs, fitted parameters, per-event log probabilities, simulation settings and runnable code. Report 2023–2025 separately and disclose any prior use of those data. A program can rebuild the sample and check the scores and simulations. Expert review should assess the observation model and the physical interpretation.

**Reproducing the pilot.** The [pilot code](https://github.com/yzshi5/Triggered-Earthquake-Magnitudes/blob/9cf955bb0f45fdf162f313b96b07ebccd1380e06/Triggered_Earthquakes/pilot.py), [fitted parameters](https://github.com/yzshi5/Triggered-Earthquake-Magnitudes/blob/9cf955bb0f45fdf162f313b96b07ebccd1380e06/Triggered_Earthquakes/evidence/report.json) and [score checks](https://github.com/yzshi5/Triggered-Earthquake-Magnitudes/blob/9cf955bb0f45fdf162f313b96b07ebccd1380e06/Triggered_Earthquakes/evidence/checks.json) reproduce the original comparisons. For the fixed-slope experiment, use the sharp fit and replace the argument $m-M$ in the transition function with $m-M-s$, where $s$ is the shift in the table. Recompute the normalizing constant for every candidate trigger. The supplementary script `profile_evidence.py` repeats this calculation and groups scores by year and proximity to larger earthquakes.

## Sources

1. Nandan, Ouillon and Sornette (2019), [Magnitude of Earthquakes Controls the Size Distribution of Their Triggered Events](https://doi.org/10.1029/2018JB017118).
2. Sornette and Petrillo (2026), [Earthquake magnitude dependence: Scale invariance through local broken scaling](https://arxiv.org/abs/2611.41350), preprint v1. See Fig. 2, Eq. (11), Table I and “Open questions” on page 7.
3. Taroni (2024), [Are the magnitudes of earthquakes in Southern California, with incompleteness removed, correlated?](https://doi.org/10.1093/gji/ggae007).
4. Hauksson, Yang and Shearer (2012), [Waveform Relocated Earthquake Catalog for Southern California](https://doi.org/10.1785/0120120010). Use the [1981–2025 release from SCEDC](https://scedc.caltech.edu/data/alt-2011-dd-hauksson-yang-shearer.html), updated 27 February 2026. The [Caltech/USGS Southern California Seismic Network](https://doi.org/10.7914/SN/CI) provided the parametric data archived at the [Southern California Earthquake Data Center](https://doi.org/10.7909/C3WD3xH1).

## Materials

https://github.com/yzshi5/Triggered-Earthquake-Magnitudes/tree/main/Triggered_Earthquakes

## Tools used

We used Codex to review the literature, formulate the problem, run and test a Python pilot with NumPy and SciPy, and draft the proposal. The proposer identified the model as GPT-6.3 Astra Max.

## Contributors

Yaozhong Shi | California Institute of Technology | | yzshi5 | proposer
