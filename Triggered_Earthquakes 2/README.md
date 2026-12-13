# How sharp is the break in the magnitude distribution of triggered earthquakes?

[Problem statement and sources](Triggered_Earthquakes_Proposal.md) · [Model and resolution calculation](Technical_Note.md) · [Saved comparisons](evidence/checks.json)

Suppose a magnitude 3 earthquake triggers a group of nearby earthquakes. Does their frequency drop more steeply right at magnitude 3, or does the slope change gradually from 2.9 to 3.1? Both possibilities can produce very similar observations. This repository provides a pilot study for an open problem in statistical seismology.

![For a magnitude 3 trigger, the sharp model has a step in the rate of decline while gradual models have ramps. The sharp model gains 0.31 nats over a transition of width 0.20. The range from resampling calendar quarters crosses zero.](evidence/transition.png)

The left panel illustrates idealized slopes at common parameters. The right panel compares actual predictions from separately fitted models. Each score uses the target's observed time and location and the earlier catalog. The question concerns earthquake size given that a qualifying event occurred.

## What the pilot found

We fitted the models on pre-2019 data. The table reports the sum of the sharp model's log probabilities minus the sum for each alternative, over 8,727 events in 2019–2022. Positive values favor a sharp break at the triggering magnitude. A nat is one unit of natural log score.

| Alternative | Difference in total nats | Quarters favoring a sharp break |
|---|---:|---:|
| One slope for all triggered events | +69.088 | 13 of 16 |
| A single slope that depends on the triggering magnitude | +29.912 | 14 of 16 |
| A common break at magnitude 3.13 for all triggers | +42.401 | 13 of 16 |
| Gradual change over 0.05 magnitude units | +0.018 | 11 of 16 |
| Gradual change over 0.10 | +0.078 | 9 of 16 |
| Gradual change over 0.20 | +0.307 | 10 of 16 |
| Gradual change over 0.40 | +0.918 | 10 of 16 |
| Gradual change over 0.80 | +1.277 | 10 of 16 |

The sharp model performed better than the three simpler alternatives in this pilot. Its advantage over a width of 0.20 was only about 0.000035 nats per event. A descriptive resampling range ran from −0.11 to +0.72 nats in total. The pilot leaves the width unresolved. We counted the 5,389 eligible events in 2023–2025 and left their magnitudes unscored. Earlier research has already used that public period.

The calculations here illustrate the difficulty of the problem. A full answer still requires calibrated uncertainty and realistic treatment of missed events, reporting errors, uncertain triggering and spatial variation. The scripts check the pilot calculations. The Physics Commons problem remains open for independent methods and expert assessment.

## Check the saved results

The pilot runs on a CPU. Use Python 3.12 with NumPy and SciPy. No catalog download is needed for these checks. Run the commands from the directory containing this file.

```bash
python3 -m venv .venv
source .venv/bin/activate
python -m pip install -r requirements.txt
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
python -m unittest -v
python check.py
```

The eight tests cover transition slopes, probability normalization, common breaks, derivatives, event ordering, power bounds and saved results. The checker reads both score tables, recomputes paired score differences and checks the quarter totals, resampling and sensitivity calculations. The separate power calculation uses a hypothetical fixed sample size.

## Reproduce the pilot from the public catalog

Download the [1981–2025 SCEDC catalog](https://scedc.caltech.edu/data/alt-2011-dd-hauksson-yang-shearer.html) updated 27 February 2026. This is one 152.8 MB text file. There are no waveform downloads or GPU requirements. The raw catalog is distributed by SCEDC and is excluded from this package.

```bash
curl -fL 'https://scedc.caltech.edu/ftp/catalogs/hauksson/Socal_DD/sc_1981_2025_1d_3d_gc_soda_noqb_10_1_SCSN.gc' -o catalog.gc
python pilot.py catalog.gc replay
python check.py replay
python check.py replay --json > replay/checks.json
python compare.py evidence replay
python profile_evidence.py catalog.gc > replay/profile.json
```

The pilot checks the SHA-256 digest before analysis. The reference file contains 152,809,713 bytes with digest

```text
0435c757694bcf75ec53eca97e89c752a3c82d360ab81e413322ee9c20a43844
```

If SCEDC revises the file, identify the release before comparing results. The reference run used Python 3.12.16, NumPy 2.3.5 and SciPy 1.17.0 with a single BLAS thread. The optional figure can be regenerated with `python -m pip install matplotlib==3.10.8` followed by `python figure.py`.

## Additional comparisons in the proposal

[profile_evidence.py](profile_evidence.py) runs the supplementary checks using the same catalog and saved pre-2019 fits. The first part of [profile.json](evidence/profile.json) groups the original log scores by year and by proximity to larger earthquakes. In both groups each shape has its own training fit. The second part keeps the sharp model's parameters and weights fixed and changes only the center or the width. For a shift $s$, replace $h_w(m-M)$ by $h_w(m-M-s)$ and recompute the normalizer for each trigger.

The field `sharp_minus_alternative_observed` sums the differences in log probability at the 8,727 observed magnitudes. For comparison, `sum_conditional_kl_if_sharp` averages the same log ratios over all possible magnitudes under the sharp law at each observed history, then adds them across events. The histories are held fixed. This gives a model-based measure of separation for those histories. It does not estimate detection power in a new catalog.

For a centered width of 0.20, the observed loss is 0.351 nats with fixed slopes and 0.307 nats with separately fitted slopes. The corresponding sum of conditional KL divergences with fixed slopes is 0.026 nats. No magnitudes from 2023–2025 were scored.

## Evidence files

| File | Content |
|---|---|
| [primary.csv](evidence/primary.csv) | Event ID, calendar quarter, exclusion flag, background weight and natural log probabilities for nine models |
| [double_spatial_scale.csv](evidence/double_spatial_scale.csv) | The same events under a wider spatial triggering kernel |
| [profile.json](evidence/profile.json) | Annual and proximity summaries, plus shifts and widths at fixed parameters |
| [report.json](evidence/report.json) | Sample counts, fitted parameters, total and quarterly differences, resampling and exclusions |
| [checks.json](evidence/checks.json) | Recomputed differences, variability, sensitivity to omitting one quarter and the separate power bound |
| [Technical_Note.md](Technical_Note.md) | Definitions, assumptions, calculation details and limitations |

## Data and attribution

We used parametric data from the [Caltech/USGS Southern California Seismic Network](https://doi.org/10.7914/SN/CI) archived by the [Southern California Earthquake Data Center](https://doi.org/10.7909/C3WD3xH1). The [Hauksson, Yang and Shearer catalog](https://doi.org/10.1785/0120120010) supplies the relocated events. See the [SCEDC format notes](https://service.scedc.caltech.edu/ftp/catalogs/hauksson/Socal_DD/NOTES_sc_1981_2019.pdf).

The open question and several reference constants come from [Sornette and Petrillo (2026)](https://arxiv.org/abs/2611.41350). Our selection, weights, probability models and estimates differ from theirs. The [proposal](Triggered_Earthquakes_Proposal.md) lists the sources, contributor and tools used.
