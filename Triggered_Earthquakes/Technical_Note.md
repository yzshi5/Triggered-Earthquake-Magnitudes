# What the catalog can resolve

The [proposal](Triggered_Earthquakes_Proposal.md) asks how the frequency of triggered earthquakes changes around the magnitude of a possible trigger. This note describes a reproducible catalog comparison and a separate mathematical calculation for a restricted model. Both motivate the open question.

## 1. Which events enter the comparison?

The [SCEDC Hauksson–Yang–Shearer release](https://scedc.caltech.edu/data/alt-2011-dd-hauksson-yang-shearer.html) has 808,517 rows. The pilot uses the 2016–2025 interval. The geographic window is $33 \leq \mathrm{lat} < 35.5$ and $-119.5 \leq \mathrm{lon} < -115.5$ in degrees. Use the relocated coordinates. The [column definitions](https://service.scedc.caltech.edu/ftp/catalogs/hauksson/Socal_DD/NOTES_sc_1981_2019.pdf) specify the horizontal error in kilometers in column 20. We require an error in $[0,1)$, excluding negative placeholders. The flags `le l gc` select local earthquakes with local magnitudes and GrowClust locations. The magnitude range is $1.50 \leq M_L < 4.50$.

| Window | Eligible events | Use |
|---|---:|---|
| First 300 days from 1 January 2016 | 1,614 | Initialize the event history and contribute to background counts |
| Remainder of 2016 through 2018 | 3,593 | Fit magnitude laws and contribute to background counts |
| 2019–2022 | 8,727 | Compare frozen fits and inspect sensitivity |
| 2023–2025 | 5,389 | Count only |
| Total | 19,323 | |

The 2016–2022 sample contains 14 extra rows sharing a timestamp with another retained event. IDs are distinct. We keep them and exclude simultaneous events from one another's histories. Events above the upper magnitude cut are absent from the primary trigger set. This restriction and the location filters can change the apparent distribution.

The 2023–2025 period was analyzed by [Sornette and Petrillo (2026)](https://arxiv.org/abs/2611.41350). A future evaluation on those data is retrospective. Our pilot did not fit or score those events.

## 2. How are potential triggers weighted?

For event $j$, condition on its time, location and eligibility. The predictive mass for its reported magnitude is

```math
P_j(m)=a_{0j}B(m)+\sum_{i<j} a_{ij} f_w(m\mid M_i).
```

The weights sum to one. An earlier eligible event is a candidate if it occurred at most 300 days earlier and within 50 km. The coefficients below approximate a time and space triggering model using constants reported in the End Matter of [Sornette and Petrillo](https://arxiv.org/abs/2611.41350). The background and the finite windows are choices for this pilot. These weights express uncertainty about association and do not identify causal links.

Use a local planar projection with 111.195 km per degree of latitude and that value times the cosine of 34.25 degrees per degree of longitude. For separation $r$ in km and lag $t$ in days, define $p=0.936$, $c=0.000285$ and $D_i=0.005s^2\exp[0.8(M_i-1.5)]$ in square km. The spatial scale factor $s$ is one for the main analysis and two for the sensitivity check. The unnormalized rate for a possible trigger is

```math
q_{ij}=0.297 e^{0.871(M_i-1.5)}
\frac{(1-p)(t+c)^{-p}}{(300+c)^{1-p}-c^{1-p}}
\frac{D_i(2500+D_i)}{2500\pi (r^2+D_i)^2}.
```

Divide the region into forty half-degree squares. For each square use a background rate of $0.5(n_c+1)/(1096 A)$, where $n_c$ counts all 2016–2018 events in the square and $A$ is its projected area in square km. Normalize this rate and all $q_{ij}$ together for each event. The evaluation uses identical weights for all candidate magnitude laws at a given spatial scale. The current target's magnitude never enters its weights. Earlier observed magnitudes update the history while fitted parameters remain fixed.

## 3. What is fitted?

The probability space consists of 300 reported values from 1.50 through 4.49 in increments of 0.01. The grid records reporting precision. It does not measure magnitude accuracy. The background law $B$ is proportional to $\exp[-\beta_b(m-1.50)]$. Each trigger has its own normalized probability mass over this same grid.

For the main family, the [proposal](Triggered_Earthquakes_Proposal.md) defines a quadratic transition joining two straight lines in log probability. At zero width the probability stays continuous in the underlying curve while its log slope changes abruptly. For positive width the log slope changes linearly across the interval. The outer slopes and the center have the same interpretation for all widths. The figure shows the negative derivative of the continuous log curve for illustration. The actual scores use discrete masses.

| Model key | Triggered magnitude law |
|---|---|
| `no_bend` | A single exponential with its own slope for triggered events |
| `linear_slope` | A single exponential with a decay coefficient that changes linearly with the trigger magnitude, $\beta+g(M-2.5)$ |
| `fixed_break` | Two branches joined at one fitted magnitude shared by every trigger |
| `0.00` | Two branches joined sharply at each candidate trigger's magnitude |
| `0.05` to `0.80` | A gradual transition centered at each trigger's magnitude |

We maximize conditional training log scores with L-BFGS-B independently for every model. The bounds on $\beta_b$ and $\beta$ are 1.1 to 4.5. The change parameter $\delta$ ranges from 0 to 1, and $g$ ranges from −0.45 to 0.45. The common-break control tests all 300 candidate centers in training and retains the best fit. Its fitted center is 3.13 and its change parameter reaches the upper bound. Treat this comparison as specific to the tested constraints. A different bound could change it. The sharp model fitted $\beta_b=2.25465$, $\beta=2.14734$ and $\delta=0.43440$.

The paper used a different event set, a spatially varying magnitude law and a different smooth comparator. Its Eq. (11) uses an exponential dependence of the slope on trigger magnitude. Our linear control is simpler. The new comparison is between sharp and rounded versions of a two-slope model.

## 4. How variable are the reported scores?

Each row of the exported CSV files gives log probabilities for the same event. For each alternative subtract its log probability from the sharp model's. Sum these paired differences by calendar quarter. Quarter zero is January through March 2019. We draw 16 quarters with replacement 10,000 times using NumPy's default generator with seed 1729. All models share each draw. Multiply each resampled mean per event by 8,727 to retain the original scale.

For each model, the plotted radius is the 95th percentile of the absolute displacement from the original total, using the higher empirical quantile. In `checks.json`, the corresponding radius for the maximum displacement across all five positive widths is 2.368 nats. In `report.json`, the radius additionally includes the three controls and is 35.163 nats for the main fit. The bars are descriptive. There are just 16 quarters, sequences can cross boundaries, and the fits remain fixed in every resample. These bars cannot establish coverage for the physical width.

| Sensitivity check | Events scored | Sharp minus no bend | Sharp minus width 0.20 |
|---|---:|---:|---:|
| Primary | 8,727 | +69.088 | +0.307 |
| Double the spatial scale and refit on the training period | 8,727 | +71.602 | +0.312 |
| Exclude targets near recent larger shocks | 6,485 | +16.184 | +0.071 |

The last row uses the original predictions. Exclude a target if an earlier local event of reported magnitude at least 3.5 occurred within the previous 24 hours and within 20 km. The screen uses all reported magnitude types and a 0.3° map margin, leaving the histories unchanged. The `day_clear` field equals one for retained targets. This check changes the target population and cannot correct all detection biases.

## 5. A separate bound on the power of a width test

Consider two fully specified laws for a sequence of exactly $n$ reported magnitudes. Fix the same parameters in both, using the primary sharp fit for illustration. One has zero width and the other has width $w$. They start with the same history, use the same background and compute the same weights for any given past and current time and position. Conditional on the past, the time and position mechanism is shared. The sample size and eligibility supply no extra information. These restrictions define a hypothetical experiment.

For each candidate trigger, compare the discrete distributions with the squared Hellinger distance. Let

```math
h_*^2=\max_M\frac{1}{2}\sum_m
\left(\sqrt{f_0(m\mid M)}-\sqrt{f_w(m\mid M)}\right)^2.
```

The affinity of two discrete laws is the sum of square roots of their paired probability products. A component pair has affinity at least $1-h_*^2$. By Cauchy–Schwarz, mixtures with the same weights have affinity at least the weighted average of their component affinities. Hence this lower bound holds at every common history, including histories where the background dominates. Repeatedly summing over the last magnitude and integrating over the shared time and location law gives a lower bound on joint affinity of $\rho=(1-h_*^2)^n$.

Let a test reject the sharp law with probability $a$ under that law and with probability $u$ under the specified gradual alternative. Grouping the outcomes by the test decision increases affinity by Cauchy–Schwarz. Consequently

```math
\rho\leq\sqrt{a u}+\sqrt{(1-a)(1-u)}.
```

For $a\leq\alpha$ and $\rho>\sqrt{\alpha}$ this implies

```math
u\leq\left(\sqrt{\alpha}\,\rho+\sqrt{1-\alpha}\sqrt{1-\rho^2}\right)^2.
```

For smaller affinity lower bounds use the trivial upper bound of one. For $n=5389$, the same count as the later period, the calculation at $w=0.20$ gives a maximum squared Hellinger distance of about $4.21545\times 10^{-6}$ and a joint affinity of at least 0.97754. At a 5% false positive rate the test power is at most about **18%** in this experiment. The reported numbers use floating-point arithmetic. The sample counts needed for 80% power in `checks.json` are necessary conditions only.

This bound uses identical fixed parameters, whereas the observational comparison refits parameters for each width. Its application to the real catalog would require justifying the model, the observation mechanism and the conditioning assumptions. It provides no measured power for 2023–2025. A different law for times, locations, latent magnitude errors or selection could change the information available.

## 6. What would settle the question?

A credible answer could constrain a finite range of widths or show quantitatively why a physically meaningful range is indistinguishable. A useful evaluation would repeat the full fitting and selection process on synthetic sequences with known widths. It would vary detection immediately after larger shocks, errors in both magnitudes, spatial background rates and trigger assignment. Report how often a nominal 95% set contains the truth and how often a sharp transition is rejected for each simulated width, including zero. A single preferred width by score alone cannot establish an exact physical discontinuity in slope.
