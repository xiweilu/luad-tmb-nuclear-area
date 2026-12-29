"""Hospital report analyses from locally prepared variables only."""

import numpy as np
import pandas as pd
from scipy import stats
from scipy.stats import false_discovery_control, rankdata


def exact(x, y):
    ranks = np.rint(stats.rankdata(np.r_[x, y]) * 2).astype(int)
    n = len(ranks)
    k = len(y)
    exp = k * (n + 1)
    dist = abs(ranks[-k:].sum() - exp)
    dp = np.zeros((k + 1, 2 * n * k + 1), dtype=np.int64)
    dp[0, 0] = 1
    for j in ranks:
        dp[1:, j:] += dp[:-1, :-j].copy()
    from math import comb

    assert dp[k].sum() == comb(n, k)
    return dp[k, np.abs(np.arange(dp.shape[1]) - exp) >= dist].sum() / dp[k].sum()


def adj(v, col):
    X = np.column_stack([np.ones(len(v)), v.tp, np.log1p(v.tmb)])
    b = np.linalg.pinv(X)
    co = b @ v[col].values
    res = v[col].values - X @ co
    se = np.linalg.norm(b[1] * res / (1 - np.diag(X @ b)))
    w = stats.t.ppf(0.975, len(v) - 3) * se
    return co[1], co[1] - w, co[1] + w


def ki67(d, out):
    rng = np.random.default_rng(20261225)

    def unit(x):
        a = rankdata(x, axis=-1)
        a -= a.mean(axis=-1, keepdims=True)
        return a / np.linalg.norm(a, axis=-1, keepdims=True)

    rows = []
    for label, b in [
        ("full", d),
        ("tissue", d[d.tissue == 1]),
        ("no_hotspot", d[d.hot == 0]),
        ("no_provisional", d[d.provisional == 0]),
    ]:
        print(label, len(b), b.ki.describe().to_dict())
        for key in ["score", "p90"]:
            v = b[["ki", key, "tmb"]].dropna()
            n = len(v)
            x, y, t = v.values.T
            a, c, z = map(unit, [x, y, t])
            rho = a @ c
            perm = rng.permuted(np.tile(a, (99999, 1)), axis=1) @ c
            pv = (1 + (abs(perm) >= abs(rho) - 1e-12).sum()) / 100000
            ix = rng.integers(n, size=(10000, n))
            lo, hi = np.percentile((unit(x[ix]) * unit(y[ix])).sum(axis=1), [2.5, 97.5])
            partial = np.corrcoef(a - z * (z @ a), c - z * (z @ c))[0, 1]
            rows.append([label, key, n, rho, lo, hi, pv, partial])
    r = pd.DataFrame(
        rows, columns="sample variable n rho low high p partial_tmb".split()
    )
    r["q"] = r.groupby("sample").p.transform(
        lambda x: false_discovery_control(x.values)
    )
    print(r.round(5).to_string(index=False))
    r.to_csv(out / "correlations.csv", index=False)


def tp53(d, output_dir):
    P0 = output_dir
    rng = np.random.default_rng(20261224)

    def ci(a):
        return np.percentile(a, [2.5, 97.5])

    def boot(x):
        return rng.choice(x, size=(10000, len(x)))

    def auc(h, low_group):
        return (
            (h[..., None] > low_group[..., None, :])
            + 0.5 * (h[..., None] == low_group[..., None, :])
        ).mean(axis=(-1, -2))

    results = []
    sens = []
    d = d.sort_index()
    for label, sub in [("all", d), ("tissue", d[d.tissue == 1])]:
        for col in ["score", "p90", "delta"]:
            v = sub.dropna(subset=[col])
            x, y = [v.loc[v.tp == j, col].values for j in [1, 0]]
            diff = np.median(x) - np.median(y)
            results.append(
                [
                    label,
                    col,
                    len(x),
                    len(y),
                    *np.percentile(x, [25, 50, 75]),
                    *np.percentile(y, [25, 50, 75]),
                    diff,
                    *ci(np.median(boot(x), axis=1) - np.median(boot(y), axis=1)),
                    exact(x, y),
                    *(adj(v, col) if col != "delta" else [None] * 3),
                ]
            )
        r = sub.delta.dropna().values
        h, low_group = [
            sub.loc[(sub.tmb >= 10) == j, "score"].values for j in [True, False]
        ]
        if label == "all":
            prev = pd.read_csv(P0 / "effects.csv").iloc[0]
            old = (
                pd.read_csv(P0.parent / "auc_intervals.csv")
                .query("group=='hospital'")
                .iloc[0]
            )
            assert (
                abs(old.auc - auc(h, low_group)) < 1e-10
                and abs(prev["median"] - np.median(r)) < 1e-10
            )
            paired_ci = [prev.low, prev.high]
            auc_ci = [old.low, old.high]
        else:
            paired_ci = ci(np.median(boot(r), axis=1))
            auc_ci = ci(auc(boot(h), boot(low_group)))
        sens.append(
            [
                label,
                len(sub),
                len(r),
                sum(r > 0),
                np.median(r),
                *paired_ci,
                stats.binomtest(sum(r > 0), sum(r != 0)).pvalue,
                len(h),
                len(low_group),
                auc(h, low_group),
                *auc_ci,
                sum(h >= 50),
                sum(low_group < 50),
            ]
        )
    res = pd.DataFrame(
        results,
        columns="sample endpoint n_detected n_unreported q1_d median_d q3_d q1_u median_u q3_u difference low high p adjusted adj_low adj_high".split(),
    )
    res["q"] = res.groupby("sample").p.transform(
        lambda x: stats.false_discovery_control(x.values)
    )
    sen = pd.DataFrame(
        sens,
        columns="sample n pairs positive median low high p high_tmb low_tmb auc auc_low auc_high tp tn".split(),
    )
    for table, name in [(res, "TP53"), (sen, "sensitivity")]:
        table.to_csv(output_dir / (name + ".csv"), index=False)
        print(table.round(5).to_string(index=False))
