# [New problem] How sharp is the break in the magnitude distribution of triggered earthquakes?

## Field

Geophysics — statistical seismology and earthquake triggering

## Statement

A magnitude 3 earthquake can trigger both smaller and larger earthquakes nearby. Smaller earthquakes are more common. If we group the triggered earthquakes by magnitude, does their number drop more steeply once we pass magnitude 3? Or does the drop become steeper gradually, for example, between magnitudes 2.9 and 3.1?

Use the Southern California earthquake catalog to estimate the width of this transition around the magnitude of the triggering earthquake. If the catalog cannot tell the two cases apart, how wide could the transition be and still look sharp?

## Best known result

Nandan, Ouillon and Sornette (2019) [1] found evidence in California for two different slopes in the magnitude distribution of directly triggered earthquakes. The change in slope was close to the magnitude of the triggering earthquake.

Sornette and Petrillo (30 November 2026, preprint) [2] found that a model with a sharp change at the triggering magnitude improved the total log score by 24.84 nats in 2019–2022 and 8.82 nats in 2023–2025. Their comparison model allows the slope to vary with the triggering magnitude but uses a single slope for each possible trigger. A gradual transition can have the same two outer slopes as a sharp one. The authors explicitly leave this distinction open in the “Open questions” paragraph.

Taroni (2024) [3] found no significant magnitude correlation after accounting for catalog incompleteness in a different test. This makes missed events an important control.

## Why it matters

Some models of earthquake sequences predict a sharp change at the magnitude of the triggering event [1, 2]. Measuring the width would test this prediction and help assess the chance that a triggered earthquake is larger than its trigger.

## How an answer can be checked

**Target.** Let $M$ be the magnitude of a possible trigger and $m$ the magnitude of a directly triggered event. Measure the width $w$ in local magnitude units. A reference model for the conditional log probability of a reported magnitude is

```math
\log p_w(m\mid M) = C_w(M) - \beta (m-1.50) - \delta h_w(m-M).
```

Here $C_w(M)$ normalizes the probabilities over reported magnitudes from 1.50 to 4.49 in steps of 0.01 for each trigger and width. For $w=0$, use $h_0(x)=|x|$. For $w>0$, use

```math
h_w(x)=
\begin{cases}
x^2/w + w/4 & |x| < w/2, \\
|x| & |x| \geq w/2.
\end{cases}
```

For positive $\delta$, the log slope changes from $-(\beta-\delta)$ to $-(\beta+\delta)$ across an interval of width $w$ centered at $M$. Compare widths of 0, 0.05, 0.10, 0.20, 0.40 and 0.80. Include a model with no change in slope and one with a break fixed at the same magnitude for every trigger. If $\delta=0$, the width is undefined. Allow this outcome.

**Data and test.** Use the 1981–2025 Hauksson–Yang–Shearer catalog [4]. Use $33 \leq \mathrm{latitude} < 35.5$ and $-119.5 \leq \mathrm{longitude} < -115.5$ in degrees. Retain local earthquakes with GrowClust locations, horizontal error $0 \leq e_h < 1$ km and local magnitude $1.50 \leq M_L < 4.50$. Fit on 2016–2018, develop on 2019–2022 and freeze the analysis before checking 2023–2025 separately. The last period is public and has been studied in [2].

For each event, score the probability assigned to its reported magnitude given its time, location and earlier events. Average over possible earlier triggers and a background component. Use the same weights across competing shapes. Never select the trigger by looking for the largest event in the completed sequence.

**Evidence required.** Provide runnable code, event IDs, per-event scores, fitted parameters and a calibrated 95% confidence set for the width, or a quantitative bound on what the data can resolve. Test coverage and power on simulated catalogs with known widths. Include magnitude errors, rounding, missed events after large shocks and uncertainty in triggering. Check sensitivity to the assumed transition shape and to removing individual swarms. Separate conclusions about reported magnitudes from claims about the underlying earthquake sizes.

A program can rebuild the sample, recompute the probabilities and repeat the simulations. A resolution limit should exhibit a sharp model and a gradual model consistent with the observations and quantify how difficult they are to distinguish. Expert review is needed for the physical assumptions and the observation model.

**Pilot.** On 8,727 events in 2019–2022, the sharp model gained 69.09 nats over a model with no break and 42.40 nats over a common break at magnitude 3.13. Its gain over a gradual transition of width 0.20 was only 0.31 nats in total. It scored better in 10 of 16 quarters. The width remains unresolved. The pilot did not score 2023–2025.

## Sources

1. Nandan, Ouillon and Sornette (2019), [Magnitude of Earthquakes Controls the Size Distribution of Their Triggered Events](https://doi.org/10.1029/2018JB017118).
2. Sornette and Petrillo (2026), [Earthquake magnitude dependence: Scale invariance through local broken scaling](https://arxiv.org/abs/2611.41350), preprint v1. See Eq. (11), Table I, “Swarms and replication” and “Open questions” in the End Matter.
3. Taroni (2024), [Are the magnitudes of earthquakes in Southern California, with incompleteness removed, correlated?](https://doi.org/10.1093/gji/ggae007).
4. Hauksson, Yang and Shearer (2012), [Waveform Relocated Earthquake Catalog for Southern California](https://doi.org/10.1785/0120120010). Use the [1981–2025 release from SCEDC](https://scedc.caltech.edu/data/alt-2011-dd-hauksson-yang-shearer.html), updated 27 February 2026. The [Caltech/USGS Southern California Seismic Network](https://doi.org/10.7914/SN/CI) provided the parametric data archived at the [Southern California Earthquake Data Center](https://doi.org/10.7909/C3WD3xH1).

## Tools used

We used Codex to review the literature, formulate the problem, run and test a Python pilot with NumPy and SciPy, and draft the proposal. The proposer identified the model as GPT-6.3 Astra Max.

## Contributors

Yaozhong Shi | California Institute of Technology | | yzshi5 | proposer
