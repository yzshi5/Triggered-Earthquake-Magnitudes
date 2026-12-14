# How sharp is the break in the magnitude distribution of triggered earthquakes?

## Field

Geophysics — statistical seismology and earthquake triggering

## Statement

A magnitude 3 earthquake can trigger both smaller and larger earthquakes. Does their frequency drop more steeply right at magnitude 3, or does the slope change gradually around 3?

Use local earthquakes from 2016–2025 in the Hauksson–Yang–Shearer Southern California catalog within $33 \leq \mathrm{lat} \lt 35.5$ and $-119.5 \leq \mathrm{lon} \lt -115.5$ degrees. For the trigger history, keep catalog magnitudes of at least 1.50 with no upper limit. Require horizontal error below 1 km for GrowClust, or below 2 km with RMS travel-time residual below 0.40 s for other locations. Score only GrowClust targets with $1.50 \leq M_L \lt 4.50$. Average over the background and all eligible earlier triggers within 300 days and 50 km.

Let $M$ and $m$ be the reported local magnitudes of a possible trigger and its directly triggered event. Use the catalog magnitude as a flagged proxy when a trigger lacks a local magnitude. On the target grid from 1.50 to 4.49 in steps of 0.01, use

```math
p_w(m\mid M) \propto \exp[-\beta(m-1.50)-\delta h_w(m-M)], \qquad \beta>\delta\geq0.
```

Set $h_0(x)=\lvert x\rvert$. For $w>0$, set $h_w(x)=x^2/w+w/4$ when $\lvert x\rvert \lt w/2$ and $h_w(x)=\lvert x\rvert$ elsewhere. The full transition width $w$ runs from $M-w/2$ to $M+w/2$ in $M_L$ units. For $\delta>0$, zero width means a sharp break. For $\delta=0$, there is no break and the width is unidentifiable.

Report a simulation-calibrated 95% confidence set for the apparent width in reported magnitudes, with no break as a separate possibility. If zero width remains plausible, how wide could the transition be? Distinguish this apparent width from the physical width before measurement errors, rounding and missed detections.

## Best known result

Nandan, Ouillon and Sornette (2019) [1] found evidence in California for two slopes in the magnitude distribution of directly triggered earthquakes. The slope became steeper near the magnitude of the triggering earthquake. Taroni (2024) [3] used a different test and found no significant magnitude correlation after accounting for missing events in Southern California. This makes it important to check which earthquakes the network may have missed.

Sornette and Petrillo (30 November 2026, preprint) [2] compared a sharp break at the triggering magnitude with a model that uses a single slope for each triggering magnitude. The sharp model gained 24.84 nats in total log score on 9,568 events in 2019–2022 and 8.82 nats in 2023–2025. Moving the break down or up by 0.25 magnitude units reduced the 2019–2022 score by 14.5 and 15.8 nats, respectively, with all other parameters fixed.

These comparisons help locate the change in slope. A gradual transition centered at the same magnitude could also fit the data. The authors explicitly leave the sharpness of this change open on [page 7, “Open questions”](https://arxiv.org/pdf/2611.41350v1#page=7).

## Why it matters

Some models predict a sharp change in slope at the magnitude of the triggering earthquake [1, 2]. Measuring the width would test that prediction and help assess how the choice of model affects the estimated chance that a triggered earthquake exceeds its trigger in size.

## How an answer can be checked

### Separate possible triggers from scored events

Use local earthquakes (`le`) from the February 2026 release [4] in the period and region above. Apply the location cuts in [2, Supplement S9] using the method-specific fields in [5]. Require nonnegative errors and residuals wherever a cut is applied.

| Role | Selection |
|---|---|
| Trigger history | Start from the HYS reported magnitude of at least 1.50, with no upper limit or magnitude-type restriction. For GrowClust (`gc`), require horizontal error below 1 km. For `1d` and `3d`, require horizontal error below 2 km and RMS travel-time residual below 0.40 s. |
| Fitted or scored targets | From this history select `gc` events with an explicit local magnitude (`l`) in $[1.50,4.50)$. The upper cutoff applies only to targets. |

**Magnitude scale.** Freeze membership using the HYS release. For triggers without an explicit local magnitude, look up the Southern California network's $M_L$ by event ID [5]. Use a unique match when available. Flag missing or ambiguous matches and retain the HYS value as a proxy. Keep the event even when the linked magnitude crosses a threshold. Use the same trigger magnitude for its weight and the center of its transition. Repeat with the original HYS values to assess sensitivity. This selection does not claim completeness in $M_L$ below the HYS reporting cut.

| Period | History pool | Target subset | Use |
|---|---:|---:|---|
| 2016–2018 | 5,568 | 5,207 | Initialize histories for 300 days. Fit magnitude laws on the remaining 3,593 targets. |
| 2019–2022 | 9,590 | 8,727 | Compare predictions and develop methods. |
| 2023–2025 | 5,992 | 5,389 | Counted only in both pilots. Freeze methods before evaluating separately. This public period was used in [2]. |

These counts overlap by design. Every target also enters the history for later events. The target definition is narrower than in [2].

### Score the same targets under every model

For each eligible target, predict its reported magnitude given its time, location, eligibility and earlier history. Use only strictly earlier candidates at most 300 days and 50 km away. Simultaneous events cannot trigger one another. Account for the unknown trigger with a weighted mixture of the background law and the candidate laws. Compute weights from the complete eligible history before applying any exclusion to the scored events. Keep the weights fixed across competing shapes. Never use the current or a future magnitude to choose a trigger.

Normalize each component over the 300 target bins for each trigger magnitude, including magnitudes outside those bins. Sum the natural logs of the resulting mixture probabilities at the observed magnitudes. Compare the sharp model with widths 0.05, 0.10, 0.20, 0.40 and 0.80, a single slope, a slope varying with trigger magnitude and a break at a common magnitude.

Report all targets and repeat the comparison outside the first hour and the first 24 hours within 20 km of any earlier trigger with $M\geq4.0$. Keep the histories and fitted parameters unchanged in these comparisons. In [2, Table I and Supplement S9], 548 of 9,568 targets in the first hour contributed 40% of the gain over a trigger-dependent single slope. That comparison concerns a different model and sample.

### Revised pilot evidence

The original pilot restricted triggers to the target sample. The revised pilot adds 1,224 possible triggers in 2016–2022, including 1,079 non-GrowClust events. We found local magnitudes for 1,221 of the added events, including all eight with HYS magnitude at least 4.50. Three use flagged proxies. The expanded history changes the candidate lists of 8,700 of the 8,727 development targets.

The table gives the total log score of the sharp model minus the alternative in nats. Positive values favor the sharp model. Each model was fitted on pre-2019 targets.

| History and evaluation subset | Targets | Versus one slope | Versus width 0.20 |
|---|---:|---:|---:|
| Revised history with linked local magnitudes | 8,727 | +71.182 | +0.278 |
| Same history, outside the first hour | 8,316 | +39.835 | +0.207 |
| Same history, outside the first day | 7,055 | +26.388 | +0.151 |
| Same candidate lists, original HYS magnitudes | 8,727 | +72.439 | +0.264 |
| Original restricted pilot, for comparison | 8,727 | +69.088 | +0.307 |

The sharp model beat the width-0.20 model in 10 of 16 quarters with linked local magnitudes. Resampling quarters 10,000 times with fits fixed gave a descriptive score range of −0.122 to +0.677 nats. This range measures score variability. It cannot establish a confidence interval for the width. The small score difference leaves the sharpness question open.

### What would count as an answer?

1. Construct a 95% confidence set on a parameter space with one no-break state and all nonnegative widths for a break. Report the compatible widths and whether zero is included. State if no finite upper limit is supported. The largest point on a trial grid alone cannot establish such a limit.
2. Calibrate the full procedure on simulated clustered catalogs under no break, a sharp break, weak slope changes and positive widths. Repeat selection, fitting and trigger inference in each simulation. Report coverage, false-positive rates, power and Monte Carlo uncertainty. Vary errors in both magnitudes, rounding, location errors, missed detections and uncertain trigger assignments. Test a second smoothing family and remove major swarms in turn.
3. Separate the apparent transition from a physical transition. A physical claim requires an explicit observation model. If different physical widths fit comparably well, report the limits of identification. Supply the catalog version and checksum, event IDs, magnitude matches, fitted parameters, per-event log probabilities, simulation settings and runnable code. Report 2023–2025 separately and disclose prior use.

The [revised pilot](./README.md) provides the data selection, weights, fitted models and score checks. Its role is to demonstrate the problem and its difficulty. The calibrated inference remains open.

## Sources

1. Nandan, Ouillon and Sornette (2019), [Magnitude of Earthquakes Controls the Size Distribution of Their Triggered Events](https://doi.org/10.1029/2018JB017118).
2. Sornette and Petrillo (2026), [Earthquake magnitude dependence: Scale invariance through local broken scaling](https://arxiv.org/abs/2611.41350), preprint v1. See Fig. 2, Eq. (11), Table I and “Open questions” on page 7. See also [Supplement S9](https://arxiv.org/pdf/2611.41350v1#page=14).
3. Taroni (2024), [Are the magnitudes of earthquakes in Southern California, with incompleteness removed, correlated?](https://doi.org/10.1093/gji/ggae007).
4. Hauksson, Yang and Shearer (2012), [Waveform Relocated Earthquake Catalog for Southern California](https://doi.org/10.1785/0120120010). Use the [1981–2025 release from SCEDC](https://scedc.caltech.edu/data/alt-2011-dd-hauksson-yang-shearer.html), updated 27 February 2026. The [Caltech/USGS Southern California Seismic Network](https://doi.org/10.7914/SN/CI) provided the parametric data archived at the [Southern California Earthquake Data Center](https://doi.org/10.7909/C3WD3xH1).
5. SCEDC, [HYS format notes](https://service.scedc.caltech.edu/ftp/catalogs/hauksson/Socal_DD/NOTES_hys_1981_2022_rev_A.pdf) and [FDSN event service](https://service.scedc.caltech.edu/fdsnws/event/1/). We queried all available magnitudes by event ID on 14 December 2026 for the 2016–2022 history.

## Materials

[Revised pilot and reproduction instructions](README.md)

## Tools used

We used GPT-6.3 Astra Max with Codex to help draft the proposal and develop, run and check the Python pilot with NumPy and SciPy. We used the SCEDC event service to check the magnitude scale of potential triggers.
