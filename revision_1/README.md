# How sharp is the break in triggered earthquake magnitudes?

[Revised proposal](Proposal.md) · [Review request](https://github.com/OpenRSI-Foundation/physics-commons/issues/861#issuecomment-7697133332) · [Results and parameters](evidence/report.json)

The revised pilot separates the set of possible triggers from the earthquakes we score. A large shock can affect later predictions even when its own magnitude lies outside the scoring range. The original pilot used the same narrow filters for both roles.

**Result.** On 8,727 targets from 2019–2022, the sharp model gains 71.182 nats over a single slope but only 0.278 nats over a transition of width 0.20. Removing the first hour near large shocks from scoring reduces the latter difference to 0.207 nats. These small differences motivate the resolution question. The pilot provides neither a calibrated confidence set for width nor a measurement of the physical transition.

## What changed

1. Apply the location rule for each method before building the history. Retain large shocks and qualifying 1D and 3D solutions. The HYS release uses different fields for the different location methods. The non-GrowClust rows used here have a blank magnitude-type field. Filtering on the local-magnitude flag alone would drop them again.
2. Keep 15,158 history events in 2016–2022. Of these, 13,934 meet the earlier target criteria and 1,224 enter only as possible triggers. The added records include 1,079 non-GrowClust locations. The first 300 days contain 1,726 history events, including 1,614 target-eligible events. The original 3,593 training and 8,727 development targets are unchanged.
3. Join missing or nonlocal magnitude types to CI local magnitudes by event ID. Preserve the HYS location, time and membership. Refit the laws with both the linked magnitudes and the original HYS magnitudes. Build a separate probability row for each trigger magnitude. The 300 target bins impose no upper bound on a trigger.
4. Compare scores on all targets, outside the first hour and outside the first day within 20 km of an earlier event of magnitude at least 4.0. A masked event can still trigger later events. These are score exclusions, so the fits stay fixed.
5. Use 2023–2025 for counts only. No history IDs or scores for that period are included. Earlier studies used this period. A subsequent analysis should disclose prior exposure and freeze the procedure first.

The [original pilot](https://github.com/yzshi5/Triggered-Earthquake-Magnitudes/tree/9cf955bb0f45fdf162f313b96b07ebccd1380e06/Triggered_Earthquakes) remains available for comparison. Its old score tables, location-shift experiments and illustrative power bound refer to a different history. The new pilot does not use those results for inference.

## Main comparison

Each entry is the sharp model's total natural log score minus the alternative's. All comparisons within a column use identical weights and targets, with parameters fitted separately on training events.

| Alternative | Linked local magnitudes | HYS magnitudes |
|---|---:|---:|
| One slope for all triggers | +71.182 | +72.439 |
| One slope varying linearly with trigger magnitude | +35.375 | +31.077 |
| Common break fixed at the training optimum of 3.20 | +42.857 | +44.110 |
| Width 0.05 | +0.009 | +0.007 |
| Width 0.10 | +0.061 | +0.057 |
| Width 0.20 | +0.278 | +0.264 |
| Width 0.40 | +0.856 | +0.810 |
| Width 0.80 | +1.371 | +1.192 |

The common-break fit reached its upper bound of 1 on the half-contrast in both columns. The result for that model depends on this constraint.

### Near larger shocks

The time windows include only strictly positive lags. The day includes the first hour. Each target counts once even if several large events precede it.

| Magnitudes for weighting and masking | Targets scored | Number | Sharp minus trigger-dependent single slope | Sharp minus width 0.20 |
|---|---|---:|---:|---:|
| Linked | All | 8,727 | +35.375 | +0.278 |
| Linked | Inside first hour | 411 | +10.713 | +0.070 |
| Linked | Outside first hour | 8,316 | +24.662 | +0.207 |
| Linked | Outside first day | 7,055 | +15.260 | +0.151 |
| HYS | All | 8,727 | +31.077 | +0.264 |
| HYS | Inside first hour | 512 | +9.759 | +0.054 |
| HYS | Outside first hour | 8,215 | +21.317 | +0.209 |
| HYS | Outside first day | 7,003 | +13.192 | +0.129 |

Switching the magnitude scale changes which earlier events meet the 4.0 threshold. The full candidate lists remain identical. Their weights can change. The linked first-hour subset contributes 30.3% of the gain over the trigger-dependent single slope. Sornette and Petrillo report 40% on their own selection and model. The two studies use different targets, background rates and magnitude models.

### How much does the history matter?

The original model has 4,554,767 candidate pairs. The revised model has 5,034,194. Of the 8,727 targets, 8,700 gain at least one candidate, 8,564 have a candidate located without GrowClust and two have only the background term. A candidate at or above 4.50 appears for 3,334 targets under HYS magnitudes and 3,987 under linked magnitudes. A candidate is a possible trigger, not an observed causal relationship.

| File in [evidence](evidence/) | History used in the fit | Sharp minus width 0.20, nats |
|---|---|---:|
| [linked.csv](evidence/linked.csv) | Full history, linked local magnitudes where available | +0.278 |
| [expanded.csv](evidence/expanded.csv) | Full history, HYS magnitudes | +0.264 |
| [legacy.csv](evidence/legacy.csv) | Original target-only history | +0.307 |
| [below450.csv](evidence/below450.csv) | Full HYS history with the old upper cutoff restored for comparison | +0.291 |
| [minus020.csv](evidence/minus020.csv) | Subtract 0.20 from the 1,224 additional HYS magnitudes | +0.280 |
| [plus020.csv](evidence/plus020.csv) | Add 0.20 to the 1,224 additional HYS magnitudes | +0.234 |

The last two rows are stress tests. Membership, the masks and the target bins remain fixed in both. They do not estimate a conversion between magnitude scales. Only the first two runs fit all nine models. The other four compare a sharp break, no break and width 0.20.

## Magnitude linkage

The [magnitude table](linked_ml.csv) records 1,224 event IDs queried in nine batches at SCEDC on 14 December 2026. We used a unique CI magnitude of type `Ml`, including nonpreferred measurements. The fields `ml_id` and `preferred` identify that measurement and whether it was the preferred magnitude. The SCEDC service returned a local magnitude for 1,221 events. Event 37488924 lacked a matching local magnitude. No record was returned for 39116535 or 39141727. These three retained HYS values of 1.50, 1.91 and 1.88 as flagged proxies. Blank `ml` fields mark these cases.

All eight qualifying shocks with HYS magnitude at least 4.50 have a linked local magnitude. Six have a blank HYS type and two have type `w`. With the linked values, seven remain at or above 4.50 and eight others cross upward. Thirty linked values fall below 1.50. No event was discarded when its linked magnitude crossed either threshold. We did not search below the original HYS cutoff for additional events. The result is conditional on HYS membership and uses retrospective magnitude revisions. It cannot measure a latent physical width on its own.

## Prediction and fitting

See [the proposal](Proposal.md) for the smoothing family. For a target at a given time and location, the reference model is a mixture conditional on target eligibility. Each component is normalized on the same 300 reported local-magnitude bins. This is a direct model for selected targets. The background and triggering rates are working weights for this conditional model.

Use 111.195 km per degree of latitude and multiply by the cosine of 34.25° for longitude. Index background cells on a 0.5° grid from the southwest corner. For a cell of area $A$ with $N$ pre-2019 target-eligible events, use a background rate of $(N+1)/(2 \times 1096 \times A)$ per day per square kilometer. This background estimate includes the first 300 days. Only later training targets enter the magnitude likelihood. Use the pre-2019 estimate throughout evaluation.

For an earlier candidate with magnitude $M$, lag $t$ in days and distance $r$ in km, take $0<t\leq300$, $r\leq50$, $D=0.005\exp[0.8(M-1.5)]$, $p=0.936$ and $c=0.000285$ days. The working rate is

```math
q=0.297\,e^{0.871(M-1.5)}
\frac{(1-p)(t+c)^{-p}}{(300+c)^{1-p}-c^{1-p}}
\frac{D(2500+D)}{2500\pi(r^2+D)^2}.
```

Divide the background rate and all candidate rates by their sum. Equal origin times cannot trigger each other. Conditional on these weights, the background decays exponentially on the target grid. Fit its slope and the central triggered slope in [1.1, 4.5] and the half-contrast in [0, 1]. For the linear-slope comparator, add a fitted coefficient times $M-2.5$ to the triggered slope, with coefficient between −0.45 and 0.45. For the common break, search each target bin as a possible center. The code uses bounded L-BFGS-B with analytical gradients.

For the descriptive range, draw 16 calendar quarters with replacement 10,000 times using NumPy seed 1729. Rescale each paired per-event difference to 8,727 events. Add and subtract the 95th percentile of absolute deviations from the observed total with the higher order statistic convention. With linked magnitudes the range is [−0.122, +0.677] nats. This procedure keeps the fits fixed. The full simulation and refitting needed for a 95% confidence set on width are tasks for a future solution.

## Reproduce

Run these commands inside `revision_1` with Python 3.12. The first check uses the saved files alone.

```bash
python3 -m venv .venv
source .venv/bin/activate
python -m pip install -r requirements.txt
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
python check.py
```

To rebuild the results from the catalog, download the February 2026 release from [SCEDC](https://scedc.caltech.edu/data/alt-2011-dd-hauksson-yang-shearer.html). The text file is about 153 MB and is excluded from this folder. The pilot verifies its SHA-256 before use.

```bash
curl -fL 'https://scedc.caltech.edu/ftp/catalogs/hauksson/Socal_DD/sc_1981_2025_1d_3d_gc_soda_noqb_10_1_SCSN.gc' -o catalog.gc
python pilot_revised.py catalog.gc replay
python check.py replay
```

The archived linked magnitudes are sufficient for the pilot. To query SCEDC again, run `python recover_ml.py catalog.gc new_mls.csv`. This optional script checks its result against the archived digest. If the service revises a magnitude, inspect the difference before comparing runs.

[history.csv](evidence/history.csv) contains event IDs, roles, date groups and large-event indicators through 2022. The score tables contain one row per development target, quarter indices 0–15, candidate counts, weight shares, exclusion indicators, background probabilities and natural log probabilities. In [report.json](evidence/report.json), the parameter order is background slope, central slope, half-contrast or linear coefficient, then the common center if applicable. The checker recalculates the reported differences and resampling ranges. It tests cut boundaries, tied times, gradients and large triggers. If the original pilot is present in the parent repository it also compares three original log probabilities for every target.

## Sources and credit

Yaozhong Shi, California Institute of Technology. We used data from the [Caltech/USGS Southern California Seismic Network](https://doi.org/10.7914/SN/CI) archived by the [Southern California Earthquake Data Center](https://doi.org/10.7909/C3WD3xH1). The [Hauksson, Yang and Shearer release](https://doi.org/10.1785/0120120010) supplies the relocated events. See the [format documentation](https://service.scedc.caltech.edu/ftp/catalogs/hauksson/Socal_DD/NOTES_hys_1981_2022_rev_A.pdf) and [SCEDC event query documentation](https://service.scedc.caltech.edu/fdsnws/event/1/).

The location cuts, first-hour comparison and several kernel parameters follow [Sornette and Petrillo, Table I and Supplement S9](https://arxiv.org/pdf/2611.41350v1#page=14). See [the proposal](Proposal.md) for the scientific references and AI assistance disclosure.
