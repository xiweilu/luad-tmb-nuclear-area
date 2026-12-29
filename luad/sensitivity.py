"""Post hoc tile weighting, redraws and paired segmentation checks."""

import hashlib
import json

import numpy as np
import pandas as pd

from .sampling import read


def rng(s, year=20261228):
    return np.random.default_rng(
        int(hashlib.sha256(f"{year}/{s}".encode()).hexdigest()[:16], 16)
    )


def load(p):
    return json.loads(p.read_bytes())


def tile(d, k, i):
    a = load(d / "tiles" / k / f"{i}.json")
    assert (
        a["case_id"] == k
        and a["key"] == i
        and sum(a["counts"]) >= a["counts"][0] == len(a["areas"])
    )
    v = np.array(a["areas"], float)
    assert np.isfinite(v).all() and (v > 0).all()
    return v


def tails(A, k):
    with np.load(A / "scores" / f"{k}.npz") as z:
        r = z["raw"]
    ix = np.lexsort((rng(k + "/tie", 20261215).random(len(r)), r))
    n = len(ix) // 5
    assert r[ix[n - 1]] < r[ix[-n]]
    return r, {"low": ix[:n], "high": ix[-n:]}


def summary(x, key, site=False, lookup=None):
    x = x.dropna()
    a = x.to_numpy(float)
    n = len(a)
    if n == 0:
        return dict(n=0)
    s = rng(key)
    if not site:
        m = np.median(s.choice(a, (10000, n)), axis=1)
    else:
        sites = lookup.loc[x.index].to_numpy()
        order = np.argsort(a)
        labs, ix = np.unique(sites[order], return_inverse=True)
        g = len(labs)
        b = s.integers(g, size=(10000, g))
        cnt = np.zeros((len(b), g), int)
        np.add.at(cnt, (np.arange(len(b))[:, None], b), 1)
        w = cnt[:, ix].cumsum(1)
        half = w[:, -1, None] // 2
        i = (w <= (w[:, -1, None] - 1) // 2).sum(1)
        j = (w <= half).sum(1)
        m = (a[order[i]] + a[order[j]]) / 2
    lo, hi = np.percentile(m, [2.5, 97.5])
    return dict(
        n=n,
        positive=int((a > 0).sum()),
        zero=int((a == 0).sum()),
        negative=int((a < 0).sum()),
        median=np.median(a),
        lo=lo,
        hi=hi,
    )


def estimates(lookup, rows, tag, measure, x, sites=False):
    for cluster in [False, True] if sites and tag == "TCGA" else [False]:
        rows.append(
            dict(
                cohort=tag,
                measure=measure,
                bootstrap="site" if cluster else "case",
                **summary(x, tag + "/" + measure + "/" + str(cluster), cluster, lookup),
            )
        )


def output(R, rows, name):
    df = pd.DataFrame(rows)
    df.to_csv(R / (name + ".csv"), index=False)
    print(df.round(4).to_string(index=False), flush=True)


def delta(v):
    return np.percentile(v, 90) if len(v) >= 30 else np.nan


def inverse(v, w):
    ix = v.argsort()
    sw = np.cumsum(w[ix], dtype=np.float64)
    i = np.searchsorted(sw, 0.9 * sw[-1] - 1e-11)
    return v[ix[i]]


def weight(SETS, R, lookup):
    rows = []
    records = []
    qc = []
    for tag, d in SETS.items():
        t = read(d / "draws.csv").query("arm!='pool'")
        for (k, a), g in t.groupby(["case_id", "arm"]):
            u = [tile(d, k, i) for i in g.patch_key]
            sizes = np.array(list(map(len, u)))
            v = np.concatenate(u)
            z = dict(
                cohort=tag,
                case_id=k,
                arm=a,
                total=len(v),
                empty=int((sizes == 0).sum()),
                few=int(((sizes > 0) & (sizes < 30)).sum()),
                maxshare=sizes.max() / len(v) if len(v) else np.nan,
            )
            if len(v) >= 30:
                w = np.concatenate([np.full(len(x), 1 / len(x)) for x in u if len(x)])
                z.update(
                    linear=np.percentile(v, 90),
                    nuc=inverse(v, np.ones(len(v))),
                    equal=inverse(v, w),
                )
                assert z["nuc"] == np.percentile(v, 90, method="inverted_cdf")
            records.append(z)
        x = pd.DataFrame(records).query("cohort==@tag").set_index(["case_id", "arm"])
        q = x[["linear", "nuc", "equal"]]
        y = q.xs("high", level=1) - q.xs("low", level=1)
        ref = read(d / "paired.csv", index_col="case_id").p90.reindex(y.index)
        assert np.allclose(y.linear, ref, equal_nan=True, rtol=0, atol=1e-9)
        y = y.dropna()
        assert len(y) > 0
        y["equal_minus_nuc"] = y.equal - y.nuc
        y["nuc_minus_linear"] = y.nuc - y.linear
        y.to_csv(R / (tag + "_weights.csv"))
        for key in y:
            estimates(
                lookup,
                rows,
                tag,
                key,
                y[key],
                sites=key in ["linear", "equal", "equal_minus_nuc"],
            )
        for a in ["low", "high"]:
            g = x.xs(a, level=1).loc[y.index]
            qc.append(
                dict(
                    cohort=tag,
                    arm=a,
                    tiles=len(g) * 8,
                    empty=g["empty"].sum(),
                    few=g.few.sum(),
                    median_maxshare=g.maxshare.median(),
                    majority=(g.maxshare > 0.5).sum(),
                    arms=len(g),
                )
            )
        if tag == "TCGA":
            site = lookup.loc[y.index].to_numpy()
            leave = []
            for s in sorted(set(site)):
                a = y.loc[site != s]
                leave.append(
                    dict(
                        site=s,
                        removed=len(y) - len(a),
                        retained=len(a),
                        median=a.linear.median(),
                        positive=(a.linear > 0).sum(),
                    )
                )
            pd.DataFrame(leave).to_csv(R / "omit_site.csv", index=False)
            print(
                "leave out site range",
                len(leave),
                pd.DataFrame(leave)["median"].agg(["min", "max"]).tolist(),
            )
    output(R, rows, "weight_summary")
    output(R, qc, "weight_qc")
    pd.DataFrame(records).to_csv(R / "weight_by_arm.csv", index=False)


def sample(A, R, lookup):
    t = read(A / "draws.csv")
    orig = read(A / "paired.csv", index_col="case_id").p90
    results = []
    counts = []
    for k, g in t.groupby("case_id"):
        pool = g[g.arm == "pool"]
        if not len(pool):
            continue
        assert len(pool) == 128 and pool.patch_key.is_unique
        r, arms = tails(A, k)
        assert np.allclose(r[pool.patch_key], pool.logit, atol=1e-6)
        prev = set(g[g.arm != "pool"].patch_key)
        assert len(prev) == 16
        vv = {i: tile(A, k, i) for i in pool.patch_key}
        remaining = set(vv) - prev
        choices = {
            a: np.array(sorted(remaining & set(u)), int) for a, u in arms.items()
        }
        info = dict(
            case_id=k,
            nlow=len(choices["low"]),
            nhigh=len(choices["high"]),
            overlap=len(vv) - len(remaining),
            original=orig.at[k],
        )
        counts.append(info)
        if min(map(len, choices.values())) < 8:
            continue
        arms2 = {}
        for a, keys in choices.items():
            assert set(keys).isdisjoint(prev)
            pr = rng("resample/" + k + "/" + a).permuted(
                np.tile(keys, (500, 1)), axis=1
            )[:, :8]
            assert (np.diff(np.sort(pr, axis=1), axis=1) > 0).all()
            out = []
            for idx in pr:
                v = np.concatenate([vv[i] for i in idx])
                if len(v) < 30:
                    out.append(np.nan)
                    continue
                m = (len(v) - 1) * 0.9
                j = int(m)
                s = np.partition(v, [j, j + 1])
                out.append(s[j] + (m - j) * (s[j + 1] - s[j]))
            arms2[a] = np.array(out)
            assert np.isclose(
                out[0], delta(np.concatenate([vv[i] for i in pr[0]])), equal_nan=True
            )
            info[a + "_first"] = ",".join(map(str, pr[0]))
        y = arms2["high"] - arms2["low"]
        results.append((k, y))
        info.update(
            measurable=np.isfinite(y).sum(),
            positive=(y > 0).sum(),
            zero=(y == 0).sum(),
            negative=(y < 0).sum(),
        )
        if len(results) % 50 == 0:
            print("pool:", len(results), flush=True)
    assert counts
    z = pd.DataFrame(counts)
    z.to_csv(R / "redraw_patients.csv", index=False)
    print(
        "eligible",
        len(results),
        "of",
        len(counts),
        "min tails",
        z[["nlow", "nhigh"]].min().to_dict(),
    )
    assert results
    ids, mat = zip(*results)
    mat = np.stack(mat)

    old = orig.loc[list(ids)].to_numpy()
    rows = []
    for j, v in enumerate(mat.T):
        ok = np.isfinite(v)
        both = ok & np.isfinite(old)
        a = v[both]
        b = old[both]
        rows.append(
            dict(
                rep=j + 1,
                n=ok.sum(),
                positive=(v > 0).sum(),
                zero=(v == 0).sum(),
                fraction=np.mean(v[ok] > 0),
                median=np.median(v[ok]),
                common=both.sum(),
                common_median=np.median(a),
                original_median=np.median(b),
                sign_same=np.mean(np.sign(a) == np.sign(b)),
                newly_measured=(ok & ~both).sum(),
                lost=(~ok & np.isfinite(old)).sum(),
            )
        )
    df = pd.DataFrame(rows).set_index("rep")
    df.to_csv(R / "redraw_reps.csv")
    output(
        R,
        df.quantile([0.025, 0.5, 0.975])
        .rename_axis("quantile")
        .reset_index()
        .to_dict("records"),
        "redraw_summary",
    )


def direction(a):
    return np.where(
        a.isna(), "NA", np.where(a > 0, "positive", np.where(a < 0, "negative", "zero"))
    )


def compare(SETS, R, lookup):
    rows = []
    cross = []
    for tag, d in SETS.items():
        draw = read(d / "draws.csv").query("arm!='pool'")
        arms = []
        for (k, a), g in draw.groupby(["case_id", "arm"]):
            assert len(g) == 8 and g.patch_key.is_unique
            arr = []
            for j in g.patch_key:
                z = load(d / "cellvit" / k / f"{j}.json")
                assert z["case_id"] == k and z["key"] == j
                values = np.array(z["areas"], float)
                assert np.isfinite(values).all() and (values > 0).all()
                arr.append(values)
            v = np.concatenate(arr)
            arms.append([k, a, len(v), delta(v)])
        x = pd.DataFrame(arms, columns=["case_id", "arm", "n", "p90"])
        x.to_csv(R / f"{tag}_cellvit_arms.csv", index=False)
        ref = read(d / "arms.csv")
        q = x.merge(
            ref[["case_id", "arm", "n", "p90"]],
            on=["case_id", "arm"],
            suffixes=("_c", "_h"),
            validate="one_to_one",
        ).set_index(["case_id", "arm"])
        assert len(q) == len(x) == len(ref)
        hi = q.xs("high", level=1)
        lo = q.xs("low", level=1)
        y = hi.add_prefix("high_").join(lo.add_prefix("low_"))
        y["hover"] = hi.p90_h - lo.p90_h
        y["cellvit"] = hi.p90_c - lo.p90_c
        y["difference"] = y.cellvit - y.hover
        orig = read(d / "paired.csv", index_col="case_id").p90
        assert np.allclose(
            y.hover, orig.loc[y.index], equal_nan=True, rtol=0, atol=1e-8
        )
        y["hover_dir"] = direction(y.hover)
        y["cellvit_dir"] = direction(y.cellvit)
        y.to_csv(R / f"{tag}_comparison.csv")
        pd.crosstab(y.hover_dir, y.cellvit_dir).reindex(
            index=["positive", "zero", "negative", "NA"],
            columns=["positive", "zero", "negative", "NA"],
            fill_value=0,
        ).to_csv(R / f"{tag}_directions.csv")
        both = y.dropna(subset=["difference"])
        assert len(both) > 0
        cross.append(
            dict(
                cohort=tag,
                total=len(y),
                both=len(both),
                hover_only=y.hover.count() - len(both),
                cellvit_only=y.cellvit.count() - len(both),
                neither=(y.hover.isna() & y.cellvit.isna()).sum(),
                same=(both.hover_dir == both.cellvit_dir).sum(),
                fraction=(both.hover_dir == both.cellvit_dir).mean(),
            )
        )
        for label, v in [
            ("hover", y.hover),
            ("cellvit", y.cellvit),
            ("common_hover", both.hover),
            ("common_cellvit", both.cellvit),
            ("cellvit_minus_hover", both.difference),
        ]:
            estimates(lookup, rows, tag, label, v, sites=True)

    output(R, cross, "coverage")
    output(R, rows, "comparison_summary")
