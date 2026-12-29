"""Fixed-score discrimination. Hospital resampling is stratified by TMB."""

import numpy as np
import pandas as pd
from sklearn.metrics import roc_auc_score as auc


def intervals(v, e, out):
    v = v.assign(tmb_status=(v.tmb_score >= 10).astype(int))
    e = e.rename(columns={"raw": "recut_raw", "tmb_score": "tmb"})
    rng = np.random.default_rng(20261216)
    rows = []
    for group, x in [("hospital", e), ("excluding_provisional", e[e.provisional == 0])]:
        y = x.tmb >= 10
        h = x.loc[y, "recut_raw"].values
        low_group = x.loc[~y, "recut_raw"].values
        mat = (h[:, None] > low_group) + 0.5 * (h[:, None] == low_group)
        draws = mat[
            rng.integers(len(h), size=(10000, len(h), 1)),
            rng.integers(len(low_group), size=(10000, 1, len(low_group))),
        ].mean((1, 2))
        lo, hi = np.percentile(draws, [2.5, 97.5])
        rows.append(
            dict(
                group=group,
                n=len(x),
                method="stratified_patient",
                auc=auc(y, x.recut_raw),
                low=lo,
                high=hi,
            )
        )
    sites = v.tss.to_numpy()
    for group in ["patient", "site"]:
        y = v.tmb_status.to_numpy()
        scores = v.raw.to_numpy()
        labels = (
            np.arange(len(y))
            if group == "patient"
            else np.unique(sites, return_inverse=True)[1]
        )
        weights = rng.multinomial(
            labels.max() + 1, np.ones(labels.max() + 1) / (labels.max() + 1), size=10000
        )
        # Patient or site multiplicities applied to the Mann-Whitney numerator, half-credit for ties.
        order = np.argsort(scores)
        ind = labels[order]
        starts = np.flatnonzero(np.r_[True, np.diff(scores[order]) != 0])
        res = []
        for w in np.array_split(weights, 50):
            a = np.add.reduceat(w[:, ind] * y[order], starts, axis=1)
            b = np.add.reduceat(w[:, ind] * (1 - y[order]), starts, axis=1)
            res.extend(
                (
                    (a * (b.cumsum(axis=1) - b * 0.5)).sum(axis=1)
                    / (a.sum(axis=1) * b.sum(axis=1))
                ).tolist()
            )
        lo, hi = np.percentile(res, [2.5, 97.5])
        rows.append(
            dict(
                group="TCGA",
                n=len(y),
                method=group,
                auc=auc(y, scores),
                low=lo,
                high=hi,
            )
        )

    pd.DataFrame(rows).to_csv(out / "auc_intervals.csv", index=False)
