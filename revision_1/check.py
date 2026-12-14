"""Verify the revised pilot from saved tables. No network or raw catalog needed."""

import argparse
import csv
import hashlib
import json
from pathlib import Path

import numpy as np
import pilot_revised as p

ROOT = Path(__file__).resolve().parent


def require(cond, msg):
    if not cond:
        raise ValueError(msg)


def close(x, y, atol=1.0e-7):
    np.testing.assert_allclose(x, y, atol=atol, rtol=0)


def model_checks():
    require(p.quality("gc", 0, 2) and not p.quality("gc", 1, 0), "gc boundary")
    for loc in ("1d", "3d"):
        require(
            p.quality(loc, 1.99, 0.399)
            and not p.quality(loc, 2, 0)
            and not p.quality(loc, 0, 0.4)
            and not p.quality(loc, -1, 0.2)
            and not p.quality(loc, 1, -0.1),
            "location cuts",
        )
    t = 301 * p.DAY
    times = np.array([t - 300 * p.DAY - 1, t - 300 * p.DAY, t - 1, t, t, t + 1])
    np.testing.assert_array_equal(p.candidate_range(times, t), [1, 2])
    close(
        p.hinge(np.array([-0.20, -0.10, 0, 0.10, 0.20]), 0.20),
        [0.20, 0.10, 0.05, 0.10, 0.20],
        1.0e-13,
    )
    src = np.array([1.50, 3.0, 4.49, 4.50, 4.55, 5.25, 5.91])
    shape = p.predictor_spec("0.20", src)
    require(shape.shape == (7, 300), "source and target supports were coupled")
    for width in p.WIDTHS:
        mat = p.predictor_spec(str(width), src)
        b, f = p.laws([2.0, 2.15, 0.45], mat)
        close(f.sum(1), 1, 1.0e-12)
        close(b.sum(), 1, 1.0e-12)
        _, null = p.laws([2.0, 2.15, 0], mat)
        close(
            null, p.laws([2.0, 2.15, 0], p.predictor_spec("no_bend", src))[1], 1.0e-13
        )
    # Check an actual mixture with two large triggers and a simultaneous event.
    a = {
        "ms": np.array([t - 3600000, t - 1, t, t]),
        "target": np.array([False, False, False, True]),
        "mag100": np.array([450, 525, 500, 180]),
        "kind": np.array(["blank", "w", "l", "l"]),
        "cell": np.array([0, 0, 0, 0]),
        "method": np.array(["3d", "gc", "gc", "gc"]),
        "lat": np.full(4, 33.1),
        "lon": np.full(4, -119.4),
    }
    idx, bg, mix, grid, d = p.weights(a)
    require(
        idx.tolist() == [3] and d["n_ge450"][0] == 2 and d["hour"][0] == 1,
        "large or simultaneous trigger handling",
    )
    close(grid[mix.indices], [4.50, 5.25], 1.0e-13)
    score = p.Score(np.array([30]), bg, mix, p.predictor_spec("0.20", grid))
    theta = np.array([2.0, 2.15, 0.45])
    diff = np.eye(3) * 1e-5
    fd = np.array(
        [(score.obj(theta + v)[0] - score.obj(theta - v)[0]) / 2e-5 for v in diff]
    )
    close(score.obj(theta)[1], fd, 1.0e-6)


def table(path):
    with path.open() as f:
        names = f.readline().strip().split(",")
        matrix = np.loadtxt(f, delimiter=",")
    require(
        matrix.ndim == 2
        and matrix.shape[1] == len(names)
        and np.isfinite(matrix).all(),
        "bad data columns",
    )
    return dict(zip(names, matrix.T))


def check(path):
    model_checks()
    doc = json.loads((path / "report.json").read_text())
    require(doc["catalog_sha256"] == p.HASH, "wrong catalog")
    require(
        doc["linked_sha256"]
        == hashlib.sha256((ROOT / "linked_ml.csv").read_bytes()).hexdigest(),
        "linked file hash",
    )
    with (ROOT / "linked_ml.csv").open() as f:
        ml = list(csv.DictReader(f))
    require(len(ml) == 1224 and len({r["event_id"] for r in ml}) == 1224, "linked IDs")
    require(sum(bool(r["ml"]) for r in ml) == 1221, "available local magnitudes")
    require(
        sum(float(r["hys_m"]) >= 4.50 and r["ml"] != "" for r in ml) == 8,
        "large source matches",
    )
    require(
        sum(float(r["ml"]) < 1.5 for r in ml if r["ml"]) == 30,
        "membership under scale change",
    )
    with (path / "history.csv").open() as f:
        h = list(csv.DictReader(f))
    require(
        len(h) == len({r["event_id"] for r in h}) == 15158, "history size or uniqueness"
    )
    require(sum(r["location"] != "gc" for r in h) == 1079, "other locations")
    require(sum(int(r["ge450"]) for r in h) == 8, "large shocks")
    require(sum(int(r["warmup"]) for r in h) == 1726, "history initialization")
    require(
        sum(int(r["warmup"]) * int(r["target"]) for r in h) == 1614,
        "target initialization",
    )
    require(
        sum(
            r["target"] == "1" and r["warmup"] == "0" and int(r["year"]) < 2019
            for r in h
        )
        == 3593,
        "training size",
    )
    require(sum(int(r["linked_ge450"]) for r in h) == 15, "linked large shocks")
    require(
        {r["event_id"] for r in h if r["mag_type"] != "l"}
        == {r["event_id"] for r in ml},
        "type flags",
    )
    dev = [
        int(r["event_id"])
        for r in h
        if r["target"] == "1" and 2019 <= int(r["year"]) <= 2022
    ]
    require(len(dev) == 8727, "development size")
    exp = doc["experiments"]
    require(
        {"expanded", "linked", "legacy", "below450", "plus020", "minus020"} <= set(exp),
        "missing comparison",
    )
    allrows = {}
    for key, report in exp.items():
        x = table(path / (key + ".csv"))
        allrows[key] = x
        np.testing.assert_array_equal(x["event_id"], dev)
        require(
            np.all((x["background"] > 0) & (x["background"] <= 1)),
            "background probability",
        )
        for field in ["ge450", "added", "other_location"]:
            w = x["weight_" + field]
            n = x["n_" + field]
            require(
                np.all((w >= 0) & (w + x["background"] <= 1 + 1.0e-12))
                and np.array_equal(w > 0, n > 0),
                "bad trigger weights",
            )
            require(
                (n > 0).sum() == report["history_coverage"][field], "coverage mismatch"
            )
        hour = x["hour"] == 1
        day = x["day"] == 1
        require(not np.any(hour & ~day), "time masks")
        for subset, sel in [
            ("all", np.ones(len(dev), bool)),
            ("hour", hour),
            ("day", day),
            ("outside_hour", ~hour),
            ("outside_day", ~day),
        ]:
            d = report[subset]
            require(d["n"] == sel.sum(), "sample count")
            for name, total in d["sharp_minus"].items():
                require(np.all(x[name] <= 0) and np.all(x["0.00"] <= 0), "log mass")
                close((x["0.00"][sel] - x[name][sel]).sum(), total)
        # Independently resample via quarter multiplicities.
        q = x["quarter"].astype(int)
        require(set(q) == set(range(16)), "quarter IDs")
        blocks = np.eye(16)[q].T
        n = blocks.sum(1)
        d = blocks @ (x["0.00"] - x["0.20"])
        a = report["width020_quarters"]
        close(d, a["quarters"])
        draws = np.random.default_rng(1729).integers(0, 16, (10000, 16))
        freq = np.array([np.bincount(row, minlength=16) for row in draws])
        change = abs(len(dev) * (freq @ d) / (freq @ n) - d.sum())
        rad = np.quantile(change, 0.95, method="higher")
        close([d.sum() - rad, d.sum() + rad], a["range"])
        print(f"{key:12} N={len(dev)}, sharp minus 0.20: {d.sum():.6f} nats")
    x = allrows["expanded"]
    require(int(x["n_candidates"].sum()) == 5034194, "candidate pairs")
    require(
        int((x["n_ge450"] > 0).sum()) == 3334 and int((x["n_added"] > 0).sum()) == 8700,
        "coverage",
    )
    require(
        int(x["hour"].sum()) == 512 and int(x["day"].sum()) == 1724, "early targets"
    )
    require(
        np.all(allrows["legacy"]["n_candidates"] + x["n_added"] == x["n_candidates"]),
        "legacy membership",
    )
    require(
        np.all(allrows["below450"]["n_candidates"] + x["n_ge450"] == x["n_candidates"]),
        "upper cutoff",
    )
    z = allrows["linked"]
    for f in ["n_candidates", "n_other_location", "n_added"]:
        np.testing.assert_array_equal(x[f], z[f])
    require(int((z["n_ge450"] > 0).sum()) == 3987, "large linked sources")
    require(
        int(z["hour"].sum()) == 411 and int(z["day"].sum()) == 1672, "linked time masks"
    )
    for k in ["minus020", "plus020"]:
        for f in [
            "n_candidates",
            "hour",
            "day",
            "n_ge450",
            "n_added",
            "n_other_location",
        ]:
            np.testing.assert_array_equal(x[f], allrows[k][f])
    orig = ROOT.parent / "Triggered_Earthquakes" / "evidence" / "primary.csv"
    if orig.is_file():
        base = table(orig)
        for k in ["event_id", "0.00", "0.20", "no_bend"]:
            close(base[k], allrows["legacy"][k], 1.0e-7)
        print("Original event IDs and three archived log scores agree.")
    print(
        "Checks passed. These diagnostics do not calibrate a confidence set for width."
    )


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("path", nargs="?", type=Path, default=ROOT / "evidence")
    args = ap.parse_args()
    check(args.path)
