"""Revised pilot for Physics Commons #861. Only count eligible events after 2022.

Adapted from the proposer's Triggered_Earthquakes/pilot.py at 9cf955b.
Run python pilot_revised.py catalog.gc replay
"""

from __future__ import annotations

import argparse
import csv
import hashlib
import json
import math
from collections import Counter
from datetime import date
from pathlib import Path

import numpy as np
from scipy.optimize import minimize
from scipy.sparse import csr_matrix

HASH = "0435c757694bcf75ec53eca97e89c752a3c82d360ab81e413322ee9c20a43844"
M = np.arange(150, 450) / 100  # support of the scored local magnitudes only
X = M - 1.5
WIDTHS = (0.0, 0.05, 0.10, 0.20, 0.40, 0.80)
EPOCH = date(2016, 1, 1)
DAY = 86400000
START = (date(2019, 1, 1) - EPOCH).days
END = (date(2023, 1, 1) - EPOCH).days
K = 111.195
KX = K * math.cos(math.radians(34.25))
COLS = (
    "ms",
    "event_id",
    "lat",
    "lon",
    "mag100",
    "year",
    "month",
    "method",
    "kind",
    "target",
)


def quality(method, horizontal, rms):
    if method == "gc":
        return 0 <= horizontal < 1
    return method in ("1d", "3d") and 0 <= horizontal < 2 and 0 <= rms < 0.4


def read_catalog(path):
    with path.open("rb") as fp:
        if hashlib.file_digest(fp, "sha256").hexdigest() != HASH:
            raise ValueError(
                "Expected the SCEDC February 2026 release. Verify the catalog checksum."
            )
    counts, records = Counter(), []
    with path.open(encoding="ascii") as fp:
        for s in fp:
            year = int(s[:4])
            if not 2016 <= year <= 2025 or s[178:180] != "le":
                continue
            t = s.split()
            lat, lon, mag = float(t[7]), float(t[8]), float(t[10])
            if not (33 <= lat < 35.5 and -119.5 <= lon < -115.5 and mag >= 1.50):
                continue
            method, kind = s[183:185], s[181].strip() or "blank"
            # The non-GrowClust formats have blank fields. Whitespace offsets differ.
            if not quality(method, float(s[122:130]), float(s[138:146])):
                continue
            target = method == "gc" and kind == "l" and mag < 4.50
            period = (
                "2016_2018"
                if year < 2019
                else "2019_2022"
                if year < 2023
                else "2023_2025"
            )
            for key, flag in [
                ("history", True),
                ("target", target),
                ("non_gc", method != "gc"),
                ("non_l", kind != "l"),
                ("at_least_450", mag >= 4.50),
            ]:
                counts[period + "_" + key] += int(flag)
            if year >= 2023:
                continue
            mo, d, h, mi = map(int, t[1:5])
            ms = (
                (date(year, mo, d) - EPOCH).days * DAY
                + (h * 3600 + mi * 60) * 1000
                + round(float(t[5]) * 1000)
            )
            if abs(100 * mag - round(100 * mag)) > 1e-7:
                raise ValueError("Unexpected magnitude precision")
            records.append(
                (
                    ms,
                    int(t[6]),
                    lat,
                    lon,
                    round(100 * mag),
                    year,
                    mo,
                    method,
                    kind,
                    target,
                )
            )
    records.sort()
    a = {k: np.array(v) for k, v in zip(COLS, zip(*records))}
    if len(set(a["event_id"])) != len(records):
        raise ValueError("duplicate event IDs")
    a["cell"] = 8 * np.floor((a["lat"] - 33) * 2).astype(int) + np.floor(
        (a["lon"] + 119.5) * 2
    ).astype(int)
    a["quarter"] = 4 * (a["year"] - 2019) + (a["month"] - 1) // 3
    counts["initial_300d_targets"] = int(sum(a["target"] & (a["ms"] < 300 * DAY)))
    counts["initial_300d_history"] = int(sum(a["ms"] < 300 * DAY))
    return a, dict(counts)


def linked_magnitudes(a):
    """Join local magnitudes by event ID after fixing the HYS history membership."""
    marks = a["mag100"].copy()
    path = Path(__file__).resolve().parent / "linked_ml.csv"
    with path.open() as fp:
        raw = list(csv.DictReader(fp))
    lookup = {int(r["event_id"]): r for r in raw}
    selected = np.flatnonzero(a["kind"] != "l")
    if len(lookup) != len(raw) or set(a["event_id"][selected]) != set(lookup):
        raise ValueError("Event ID mismatch for linked magnitudes")
    for j in selected:
        r = lookup[a["event_id"][j]]
        if (
            round(float(r["hys_m"]) * 100) != marks[j]
            or r["method"] != a["method"][j]
            or (r["type"] or "blank") != a["kind"][j]
        ):
            raise ValueError("HYS attributes changed")
        if r["ml"]:
            marks[j] = round(float(r["ml"]) * 100)
    return marks


def candidate_range(times, t):
    return np.arange(
        np.searchsorted(times, t - 300 * DAY, side="left"),
        np.searchsorted(times, t, side="left"),
    )


def weights(a, mode="expanded", offset=0):
    """Use the same target background rate in every arm. Offset is in hundredths."""
    t = a["ms"]
    selected = a["target"]
    # Background is for eligible targets. Do not dilute the comparison by
    # changing the definition of a background event along with the source set.
    rate = (
        0.5
        * (1 + np.bincount(a["cell"][selected & (t < START * DAY)], minlength=40))
        / (START * 0.25 * KX * K)
    )
    targets = np.flatnonzero(selected & (t >= 300 * DAY))
    bg = rate[a["cell"][targets]].copy()
    x, y = KX * (a["lon"] + 119.5), K * (a["lat"] - 33)
    source = {
        "expanded": np.ones(len(t), bool),
        "legacy": selected,
        "below450": a["mag100"] < 450,
        "linked": np.ones(len(t), bool),
    }[mode]
    reference = linked_magnitudes(a) if mode == "linked" else a["mag100"]
    mag100 = reference + offset * (a["kind"] != "l")
    # Separate observed trigger marks from the 300-bin target support.
    grid, cols = np.unique(mag100, return_inverse=True)
    m = mag100 / 100
    c, p = 0.000285, 0.936
    norm = (1 - p) / ((300 + c) ** (1 - p) - c ** (1 - p))
    d = 0.005 * np.exp(0.8 * (m - 1.5))
    k = 0.297 * np.exp(0.871 * (m - 1.5)) * norm * d * (2500 + d) / (np.pi * 2500)
    data, indices, indptr = [], [], [0]
    diag = {
        name: np.zeros(len(targets), dtype=np.int64)
        for name in [
            "n_candidates",
            "n_other_location",
            "n_ge450",
            "n_added",
            "hour",
            "day",
        ]
    }
    for name in ["weight_ge450", "weight_other_location", "weight_added"]:
        diag[name] = np.zeros(len(targets))
    for r, j in enumerate(targets):
        cand = candidate_range(t, t[j])
        r2 = (x[cand] - x[j]) ** 2 + (y[cand] - y[j]) ** 2
        # Use the full history for both masks. Only the linked run uses Ml for masking.
        near = (r2 <= 400) & (reference[cand] >= 400)
        dt = t[j] - t[cand[near]]
        diag["hour"][r] = np.any(dt <= DAY // 24)
        diag["day"][r] = np.any(dt <= DAY)
        mask = (r2 <= 2500) & source[cand]
        ii, rr = cand[mask], r2[mask]
        q = k[ii] * ((t[j] - t[ii]) / DAY + c) ** (-p) / (rr + d[ii]) ** 2
        total = bg[r] + q.sum()
        bg[r] /= total
        w = q / total
        diag["n_candidates"][r] = len(ii)
        for key, flag in [
            ("other_location", a["method"][ii] != "gc"),
            ("ge450", reference[ii] >= 450),
            ("added", ~selected[ii]),
        ]:
            diag["n_" + key][r] = np.count_nonzero(flag)
            diag["weight_" + key][r] = w[flag].sum()
        mass = np.bincount(cols[ii], weights=w, minlength=len(grid))
        nonzero = np.flatnonzero(mass)
        data.extend(mass[nonzero])
        indices.extend(nonzero)
        indptr.append(len(data))
    mix = csr_matrix((data, indices, indptr), shape=(len(targets), len(grid)))
    np.testing.assert_allclose(bg + mix.sum(1).A1, 1, atol=1e-12, rtol=0)
    return targets, bg, mix, grid / 100, diag


def hinge(x, width):
    """Absolute value with a quadratic join of total width w, measured in ML units."""
    if width < 0:
        raise ValueError("negative transition width")
    if width == 0:
        return np.abs(x)
    return np.where(abs(x) < width / 2, x * x / width + width / 4, abs(x))


def predictor_spec(name, sources):
    # Return fixed matrix multiplied by parameter 3 in the negative log mass.
    if name == "no_bend":
        return np.zeros((len(sources), len(M)))
    if name == "linear_slope":
        return (sources[:, None] - 2.5) * X[None, :]
    return hinge(M[None, :] - sources[:, None], float(name))


def laws(par, shape):
    """Return background mass and a source-magnitude by target-magnitude table."""
    bg, beta, delta = par
    b = np.exp(-bg * X)
    f = np.exp(-beta * X[None, :] - delta * shape)
    return b / b.sum(), f / f.sum(1, keepdims=True)


class Score:
    def __init__(self, magbin, bg, mix, shape):
        self.idx, self.g, self.shape = magbin, bg, shape
        coo = mix.tocoo()
        self.r, self.c, self.w = coo.row, coo.col, coo.data
        self.pair = magbin[coo.row]

    def prob_and_grad(self, par):
        b, f = laws(par, self.shape)
        y, g, r, c, w, j = self.idx, self.g, self.r, self.c, self.w, self.pair
        z = w * f[c, j]
        back = g * b[y]
        mass = back + np.bincount(r, weights=z, minlength=len(y))
        resp = z / mass[r]
        db = np.dot(back / mass, X[y] - b @ X)
        da = np.dot(resp, X[j] - (f @ X)[c])
        dd = np.dot(resp, self.shape[c, j] - (f * self.shape).sum(axis=1)[c])
        return mass, np.array([db, da, dd])

    def obj(self, par):
        m, g = self.prob_and_grad(par)
        return -np.log(m).sum(), g


def fit(name, train_y, train_bg, train_mix, sources):
    score = Score(train_y, train_bg, train_mix, predictor_spec(name, sources))
    bounds = [(1.1, 4.5), (1.1, 4.5)]
    bounds += [
        (0.0, 0.0)
        if name == "no_bend"
        else (-0.45, 0.45)
        if name == "linear_slope"
        else (0.0, 1.0)
    ]
    initial = [2.25, 2.20, 0.0 if name in ("no_bend", "linear_slope") else 0.35]
    opt = minimize(
        score.obj,
        initial,
        jac=True,
        method="L-BFGS-B",
        bounds=bounds,
        options={"ftol": 1e-13, "gtol": 1e-7, "maxiter": 200},
    )
    if not opt.success:
        raise ArithmeticError(opt.message)
    return opt.x


def fixed_law(par):
    """A common break location in every triggered-event distribution."""
    bg, beta, delta, center = par
    z = np.abs(M - center)
    b = np.exp(-bg * X)
    f = np.exp(-beta * X - delta * z)
    return b / b.sum(), f / f.sum(), z


def fit_fixed(y, g):
    """Profile a common break on the grid. All triggered components coincide."""
    best = np.inf
    winner = None
    for center in M:

        def objective(par, center=center):
            b, f, z = fixed_law([*par, center])
            prob = g * b[y] + (1 - g) * f[y]
            post = g * b[y] / prob
            grad = np.array(
                [
                    post @ (X[y] - b @ X),
                    (1 - post) @ (X[y] - f @ X),
                    (1 - post) @ (z[y] - f @ z),
                ]
            )
            return -np.log(prob).sum(), grad

        result = minimize(
            objective,
            [2.25, 2.2, 0.35],
            method="L-BFGS-B",
            jac=True,
            bounds=[(1.1, 4.5), (1.1, 4.5), (0.0, 1.0)],
            options={"ftol": 1e-12, "gtol": 1e-6, "maxiter": 200, "maxls": 80},
        )
        if not result.success:
            raise ArithmeticError(str((center, result.message, result.x, result.jac)))
        if result.fun < best:
            best = result.fun
            winner = [*result.x, float(center)]
    return winner


def run(a, mode, offset, full):
    targets, bg, mix, sources, diag = weights(a, mode, offset)
    train = a["ms"][targets] < START * DAY
    ix = targets[~train]
    bins = a["mag100"][targets] - 150
    b0, b1 = bg[train], bg[~train]
    w0, w1 = mix[train], mix[~train]
    models = ["no_bend", "0.00", "0.20"]
    if full:
        models = ["no_bend", "linear_slope", "fixed_break"] + [
            f"{w:.2f}" for w in WIDTHS
        ]
    params, logs = {}, {}
    for model in models:
        if model == "fixed_break":
            params[model] = fit_fixed(bins[train], b0)
            b, f, _ = fixed_law(params[model])
            logs[model] = np.log(b1 * b[bins[~train]] + (1 - b1) * f[bins[~train]])
        else:
            par = fit(model, bins[train], b0, w0, sources)
            params[model] = par.tolist()
            test = Score(bins[~train], b1, w1, predictor_spec(model, sources))
            mass, _ = test.prob_and_grad(par)
            logs[model] = np.log(mass)
    out = dict(
        event_id=a["event_id"][ix],
        quarter=a["quarter"][ix],
        **{k: v[~train] for k, v in diag.items()},
        background=b1,
        **logs,
    )
    return out, params


def stats(rows, params):
    q = rows["quarter"]
    masks = {
        "all": q >= 0,
        "hour": rows["hour"] == 1,
        "outside_hour": rows["hour"] == 0,
        "day": rows["day"] == 1,
        "outside_day": rows["day"] == 0,
    }
    result = {}
    for k, mask in masks.items():
        result[k] = {
            "n": int(mask.sum()),
            "sharp_minus": {
                name: float(math.fsum((rows["0.00"] - rows[name])[mask]))
                for name in params
                if name != "0.00"
            },
        }
    delta = rows["0.00"] - rows["0.20"]
    qt = np.bincount(q, weights=delta, minlength=16)
    draws = np.random.default_rng(1729).integers(0, 16, (10000, 16))
    obs = math.fsum(delta)
    resamples = len(q) * qt[draws].sum(1) / np.bincount(q)[draws].sum(1)
    rad = float(np.quantile(abs(resamples - obs), 0.95, method="higher"))
    result["width020_quarters"] = {
        "quarters": qt.tolist(),
        "radius": rad,
        "range": [obs - rad, obs + rad],
        "positive": int(sum(qt > 0)),
    }
    result["history_coverage"] = {
        k: int(sum(rows["n_" + k] > 0)) for k in ["added", "ge450", "other_location"]
    }
    return result


def dump(path, cols):
    with path.open("w", newline="") as f:
        wr = csv.writer(f, lineterminator="\n")
        wr.writerow(cols)
        wr.writerows(zip(*cols.values()))


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("catalog", type=Path)
    ap.add_argument("out", type=Path)
    args = ap.parse_args()
    args.out.mkdir(exist_ok=True, parents=True)
    a, counts = read_catalog(args.catalog)
    print(counts, flush=True)
    ml = linked_magnitudes(a)
    payload = Path(__file__).resolve().with_name("linked_ml.csv").read_bytes()
    report = {
        "catalog_sha256": HASH,
        "linked_sha256": hashlib.sha256(payload).hexdigest(),
        "counts": counts,
        "experiments": {},
    }
    # IDs and classification only. The downloadable SCEDC catalog supplies raw measurements.
    dump(
        args.out / "history.csv",
        {
            "event_id": a["event_id"],
            "year": a["year"],
            "location": a["method"],
            "mag_type": a["kind"],
            "target": a["target"].astype(int),
            "ge450": (a["mag100"] >= 450).astype(int),
            "linked_ge450": (ml >= 450).astype(int),
            "warmup": (a["ms"] < 300 * DAY).astype(int),
        },
    )
    for name, mode, offset in [
        ("expanded", "expanded", 0),
        ("linked", "linked", 0),
        ("legacy", "legacy", 0),
        ("below450", "below450", 0),
        ("minus020", "expanded", -20),
        ("plus020", "expanded", 20),
    ]:
        rows, params = run(a, mode, offset, name in ("expanded", "linked"))
        res = stats(rows, params)
        report["experiments"][name] = dict(parameters=params, **res)
        dump(args.out / (name + ".csv"), rows)
        print(name, res["all"], res["history_coverage"], flush=True)
    (args.out / "report.json").write_text(
        json.dumps(report, indent=2, allow_nan=False) + "\n"
    )


if __name__ == "__main__":
    main()
