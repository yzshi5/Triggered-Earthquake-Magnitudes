"""Audit exported log scores, replay the calendar-quarter bootstrap and bound test power."""
import argparse
import csv
import json
import math
from pathlib import Path

import numpy as np

from pilot import M, WIDTHS, laws, predictor_spec

ROOT = Path(__file__).resolve().parent
WIDTH_NAMES = [f"{w:.2f}" for w in WIDTHS[1:]]
OTHERS = ["no_bend","linear_slope","fixed_break"] + WIDTH_NAMES


def power_max(rho, size=.05):
    """Upper bound on test power given a lower bound on Hellinger affinity."""
    if not (0 <= size <= 1 and 0 <= rho <= 1):
        raise ValueError('Expected probabilities')
    if rho <= math.sqrt(size):
        return 1.
    return (math.sqrt(size)*rho + math.sqrt((1-size)*(1-rho**2)))**2


def resolution(par,n):
    _,f = laws(par, predictor_spec('0.00'))
    rows=[]
    for name in WIDTH_NAMES:
        _,q = laws(par, predictor_spec(name))
        # Stable computation of 1 - sum sqrt(f q) for each parent magnitude.
        h2 = .5*((np.sqrt(f)-np.sqrt(q))**2).sum(axis=1)
        hmax = float(h2.max())
        lr = math.log1p(-hmax)
        rho = math.exp(n*lr)
        # Necessary condition for power .8 at size .05. This is not a sufficiency claim.
        needed = math.ceil(math.log(math.sqrt(.05*.80)+math.sqrt(.95*.20))/lr)
        rows.append(dict(width=float(name),max_squared_hellinger=hmax,
                         maximizing_parent=float(M[h2.argmax()]),joint_affinity_lower=rho,
                         power_upper_at_size_05=power_max(rho),necessary_n_for_80pct=needed))
    return rows


def close(a,b):
    np.testing.assert_allclose(a,b,atol=1e-8,rtol=1e-10)


def audit(path,record):
    if record['models']!=OTHERS:
        raise ValueError('Unexpected comparison set')
    ids=[]
    block=[]
    clear=[]
    diffs=[]
    back=[]
    with path.open(newline='') as f:
        for row in csv.DictReader(f):
            ids.append(int(row['event_id']))
            block.append(int(row['quarter_index']))
            clear.append(int(row['day_clear']))
            back.append(float(row['background_weight']))
            v = np.array([float(row[k]) for k in ['0.00']+OTHERS])
            if (v>0).any() or not np.isfinite(v).all():
                raise ValueError('Invalid score')
            diffs.append(v[0]-v[1:])
    if len(ids)!=len(set(ids)) or set(block)!=set(range(16)) or set(clear)-{0,1}:
        raise ValueError('Invalid event keys or flags')
    close(np.mean(back),record['mean_background_weight'])
    close(sum(clear),record['day_clear_n'])
    d = np.array(diffs)
    clear = np.array(clear,dtype=bool)
    close(d[clear].sum(0),record['day_clear_totals'])
    close(d.sum(0),record['totals'])
    blocks = np.eye(16)[block].T
    counts = blocks.sum(axis=1)
    totals = blocks @ d
    close(counts,record['counts'])
    close(totals,record['quarters'])
    # Independent implementation using the multiplicity of each sampled quarter.
    rng = np.random.default_rng(1729)
    draws = rng.integers(0,16,(10000,16))
    freq = np.stack([(draws==j).sum(1) for j in range(16)],axis=1)
    resamples = len(ids)*(freq@totals)/(freq@counts)[:,None]
    change = abs(resamples-d.sum(0))
    def q95(z):
        return np.quantile(z,.95,axis=0,method="higher")
    close(q95(change.max(1)),record['radius'])
    radius=float(q95(change[:,-len(WIDTH_NAMES):].max(1)))
    return ids,dict(total_gains=d.sum(0).tolist(),pointwise_radii=q95(change).tolist(),
             joint_width_radius=radius,positive_quarters=(totals>0).sum(0).tolist(),
             least_gain_omitting_one_quarter=(d.sum(0)-totals.max(0)).tolist(),
             most_gain_omitting_one_quarter=(d.sum(0)-totals.min(0)).tolist())


def check(directory):
    summary = json.loads((directory/"report.json").read_text())
    ids=None
    results = {}
    for key,rec in summary['experiments'].items():
        keys,stats = audit(directory/(key+'.csv'),rec)
        if ids is not None and keys!=ids:
            raise ValueError("Event ordering changed between fits")
        ids=keys
        results[key]=stats
    if len(ids)!=summary['counts']['2019_2022']:
        raise ValueError('Target count mismatch')
    params = summary['experiments']['primary']['parameters']['0.00']
    n = summary['counts']['2023_2025_count_only']
    return dict(order=OTHERS,comparison="sharp minus alternative, total nats",
                scores=results,hypothetical_n=n,common_parameters=params,
                fixed_parameter_resolution=resolution(params,n))


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('directory',nargs='?',type=Path,default=ROOT/'evidence')
    p.add_argument('--json',action='store_true')
    a=p.parse_args()
    r=check(a.directory)
    if a.json:
        print(json.dumps(r,indent=2,allow_nan=False))
        return
    s=r['scores']['primary']
    print("Checked primary and doubled-scale log scores against the exported reports.")
    print("Sharp minus each alternative in total nats")
    for name,val in zip(OTHERS,s['total_gains']):
        print(f"  {name:14} {val:9.5f}")
    print(f"Joint quarter bootstrap radius over five positive widths: {s['joint_width_radius']:.5f}")
    print("Hypothetical fixed-parameter experiment only. Number of draws:",r['hypothetical_n'])
    for row in r['fixed_parameter_resolution']:
        print(f"  Width {row['width']:.2f}, power upper bound {row['power_upper_at_size_05']:.4f} at 5% size")

if __name__=='__main__':
    main()
