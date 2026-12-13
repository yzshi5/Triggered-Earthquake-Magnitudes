"""Compare the supplied pilot to a local rerun using the pinned catalog."""
import argparse
import csv
import json
from pathlib import Path

import numpy as np
from check import check, OTHERS


def compare(reference, replay):
    first, second = [check(p) for p in (reference, replay)]
    a, b = [json.loads((p/'report.json').read_text()) for p in (reference, replay)]
    for field in ('catalog_sha256', 'counts'):
        if a[field] != b[field]:
            raise ValueError(f'Mismatch in {field}')
    keys = {'primary', 'double_spatial_scale'}
    if set(a['experiments']) != keys or set(b['experiments']) != keys:
        raise ValueError('Missing or unexpected experiment')
    for key in sorted(keys):
        for name in ['0.00']+OTHERS:
            np.testing.assert_allclose(a['experiments'][key]['parameters'][name],
                                       b['experiments'][key]['parameters'][name],
                                       rtol=0, atol=2.e-5)
        np.testing.assert_allclose(first['scores'][key]['total_gains'],
                                   second['scores'][key]['total_gains'],
                                   rtol=0, atol=2.e-3)
        with (reference/(key+'.csv')).open() as one, (replay/(key+'.csv')).open() as two:
            tab1, tab2 = csv.DictReader(one), csv.DictReader(two)
            cols = ['background_weight', '0.00']+OTHERS
            errs = []
            for r,s in zip(tab1,tab2,strict=True):
                for tag in ['event_id', 'quarter_index', 'day_clear']:
                    if r[tag] != s[tag]:
                        raise ValueError(f'Mismatch in {tag} for event {r["event_id"]}')
                errs.append([abs(float(r[col])-float(s[col])) for col in cols])
            worst = np.max(errs)
            if not np.isfinite(worst) or worst > 5.e-5:
                raise ValueError(f'Maximum deviation {worst} exceeds tolerance')
            print(f'{key}: {len(errs)} rows checked, max absolute difference {worst:.3g}')


if __name__ == '__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('reference', type=Path)
    parser.add_argument('replay', type=Path)
    args=parser.parse_args()
    compare(args.reference, args.replay)
