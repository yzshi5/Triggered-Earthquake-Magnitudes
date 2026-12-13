"""Distinguish changing the location of a break from changing its width.

Run from this folder with the catalog used by pilot.py.
  python profile_evidence.py catalog.gc
All development results are retrospective. This script never scores 2023-2025.
"""
import argparse
import csv
import json
import math
from pathlib import Path

import numpy as np

import pilot

HERE = Path(__file__).resolve().parent
EVIDENCE = HERE / 'evidence'


def read_scores(key):
    with (EVIDENCE / (key + '.csv')).open(newline='') as f:
        rows = list(csv.DictReader(f))
    return {k: np.array([float(row[k]) for row in rows]) for k in rows[0]}


def summarize(scores):
    sharp = scores['0.00']
    delta = sharp - scores['0.20']
    year = 2019 + scores['quarter_index'].astype(int) // 4
    near = scores['day_clear'] == 0

    def subset(mask):
        return {
            'events': int(mask.sum()),
            'sharp_minus_no_bend': math.fsum((sharp - scores['no_bend'])[mask]),
            'width_020_minus_no_bend': math.fsum((scores['0.20'] - scores['no_bend'])[mask]),
            'sharp_minus_width_020': math.fsum(delta[mask]),
        }

    return {
        'all': subset(np.ones_like(near)),
        'years': {str(y): subset(year == y) for y in range(2019, 2023)},
        'within_24h_and_20km': subset(near),
        'remaining': subset(~near),
    }


def location_and_width(catalog, scores):
    # Reconstruct the development histories, then keep their weights and the
    # sharp model parameters unchanged across all comparisons. No refitting.
    events, counts = pilot.read_catalog(catalog)
    idx, bg, W = pilot.weights(events)
    dev = events['time'][idx] >= pilot.START
    idx, bg, W = idx[dev], bg[dev], W[dev]
    report = json.loads((EVIDENCE/'report.json').read_text())
    if counts != report['counts']:
        raise ValueError('Sample counts changed')
    np.testing.assert_array_equal(events['event_id'][idx], scores['event_id'])
    np.testing.assert_array_equal(events['day_clear'][idx], scores['day_clear'])
    np.testing.assert_allclose(bg, scores['background_weight'], atol=1e-12, rtol=0)
    params = report['experiments']['primary']['parameters']['0.00']
    y = events['bin'][idx]
    offset = pilot.M[None, :] - pilot.M[:, None]

    def predictions(shift, width):
        shape = pilot.hinge(offset - shift, width)
        b, f = pilot.laws(params, shape)
        p = W @ f + bg[:, None] * b[None, :]
        np.testing.assert_allclose(p.sum(axis=1), 1, atol=2e-12, rtol=0)
        if (p <= 0).any():
            raise ValueError('Mass must be positive')
        return p

    p0 = predictions(0., 0.)
    rows = np.arange(len(y))
    np.testing.assert_allclose(np.log(p0[rows, y]), scores['0.00'], atol=2e-12, rtol=0)
    results = []
    # +/-0.25 follows the published shift experiment. +/-0.10 puts a sharp
    # change at either endpoint of the reference width-0.20 transition.
    shifts = [(s, 0.) for s in (-.25, -.10, .10, .25)]
    for shift, width in shifts + [(0., w) for w in pilot.WIDTHS[1:]]:
        p = predictions(shift, width)
        lr = np.log(p0) - np.log(p)
        # This is a sum of conditional KL divergences at the observed histories.
        # It is not a sequence forecast or an unconditional power calculation.
        kl = (p0 * lr).sum(axis=1)
        if np.min(kl) < -1e-12:
            raise ArithmeticError('Negative conditional divergence')
        results.append({
            'shift': shift,
            'width': width,
            'sharp_minus_alternative_observed': math.fsum(lr[rows, y]),
            'sum_conditional_kl_if_sharp': math.fsum(kl),
        })
    return results


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('catalog', type=Path)
    args = parser.parse_args()
    primary = read_scores('primary')
    doubled = read_scores('double_spatial_scale')
    np.testing.assert_array_equal(primary['event_id'], doubled['event_id'])
    summary = {
        'units': 'Total nats, 2019 through 2022',
        'separate_pre_2019_fits': {
            'primary': summarize(primary),
            'double_spatial_scale': summarize(doubled),
        },
        'fixed_sharp_parameters_and_primary_histories': location_and_width(args.catalog, primary),
    }
    print(json.dumps(summary, indent=2, allow_nan=False))


if __name__ == '__main__':
    main()
