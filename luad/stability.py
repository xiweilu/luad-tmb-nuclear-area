"""Disjoint halves of 128-tile pools for patient-level repeatability."""

import hashlib
import json

import numpy as np
import pandas as pd
from scipy.stats import spearmanr

from .sampling import draws

SIZES = (8, 16, 32, 64)
REPS = 500


def split(output_dir, k, keys):
    # Independently seeded by patient, deterministic across restarts and patient order.
    seed = int(hashlib.sha256(("20261216/" + k).encode()).hexdigest()[:16], 16)
    gen = np.random.default_rng(seed)
    p = gen.permuted(np.tile(np.arange(128), (REPS, 1)), axis=1)
    assert (np.sort(p, axis=1) == np.arange(128)).all() and len(
        np.unique(p, axis=0)
    ) == REPS
    area = []
    for key in keys:
        d = json.loads((output_dir / "tiles" / k / f"{key}.json").read_text())
        assert (d["case_id"], d["key"]) == (k, key) and len(d["areas"]) == d["counts"][
            0
        ]
        a = np.array(d["areas"], dtype=float)
        assert np.isfinite(a).all() and (a > 0).all()
        area.append(a)
    result = np.full((REPS, 2, 4), np.nan)
    lengths = np.array(list(map(len, area)))
    for i, pair in enumerate(p.reshape(REPS, 2, 64)):
        for j, half in enumerate(pair):
            values = np.concatenate([area[v] for v in half])
            stops = np.cumsum(lengths[half])[np.array(SIZES) - 1]
            for m, n in enumerate(stops):
                if n < 30:
                    continue
                f = (n - 1) * 0.9
                lo = int(f)
                v = np.partition(values[:n], [lo, lo + 1])
                result[i, j, m] = v[lo] + (v[lo + 1] - v[lo]) * (f - lo)
                if i == 0 or i == REPS - 1:
                    ref = np.percentile(
                        np.concatenate([area[v] for v in half[: SIZES[m]]]), 90
                    )
                    assert abs(ref - result[i, j, m]) < 1e-9
    assert (np.diff(np.isfinite(result).astype(int), axis=2) >= 0).all()
    return result, p[0, :64]


def summarize(ids, data, clinical):
    rows = []
    for rep in range(REPS):
        paired = np.isfinite(data[:, rep]).all(axis=1)
        for kind in ["available", "common"]:
            for m, size in enumerate(SIZES):
                ok = paired[:, m] if kind == "available" else paired.all(axis=1)
                a, b = data[ok, rep, :, m].T
                delta = a - b
                lo, hi = np.percentile(delta, [2.5, 97.5])
                row = dict(
                    rep=rep,
                    subset=kind,
                    size=size,
                    n=len(a),
                    fraction=len(a) / len(ids),
                    rho=spearmanr(a, b).statistic,
                    median_absolute=np.median(abs(delta)),
                    lower=lo,
                    upper=hi,
                    median_signed=np.median(delta),
                )
                for col in ["prolif", "score"]:
                    y = clinical[col].values[ok]
                    keep = np.isfinite(y)
                    row["n_" + col] = keep.sum()
                    for label, values in [("A", a), ("B", b)]:
                        row[col + "_" + label] = spearmanr(
                            y[keep], values[keep]
                        ).statistic
                rows.append(row)
    r = pd.DataFrame(rows)
    assert len(r) == 4000 and np.isfinite(r.select_dtypes("number")).all().all()
    return r


def run(output_dir, clinical):
    t = draws(output_dir).query("arm=='pool'")
    assert not t.duplicated(["case_id", "patch_key"]).any()
    ids = []
    values = []
    first = []
    for k, g in t.groupby("case_id", sort=False):
        assert np.array_equal(g.draw, np.arange(128))
        a, idx = split(output_dir, k, g.patch_key.values)
        ids.append(k)
        values.append(a)
        first.append(dict(case_id=k, p90=a[0, 0, 3]))
    r = summarize(ids, np.stack(values), clinical.loc[ids])
    r.to_csv(output_dir / "stability_reps.csv", index=False)
    r.drop(columns="rep").groupby(["subset", "size"]).quantile(
        [0.025, 0.5, 0.975]
    ).rename_axis(["subset", "size", "quantile"]).to_csv(
        output_dir / "stability_summary.csv"
    )
    pd.DataFrame(first).to_csv(output_dir / "first64.csv", index=False)
