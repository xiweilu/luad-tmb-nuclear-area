"""Primary high-minus-low contrasts, sign tests and HC3 image adjustment."""

import json

import numpy as np
import pandas as pd
from scipy import stats

from .sampling import draws, rng


def aggregate(k, arm, g, folder):
    a = []
    assert len(g) == 8 and g.patch_key.is_unique
    for j in g.patch_key:
        x = json.loads((folder / "tiles" / k / f"{j}.json").read_text())
        assert (x["case_id"], x["key"]) == (k, j) and len(x["areas"]) == x["counts"][0]
        a.append(x)
    area = np.concatenate([x["areas"] for x in a])
    den = sum(x["tissue"] for x in a)
    count = np.sum([x["counts"] for x in a], axis=0)
    pixels = sum(x["pixels"] for x in a)
    tile = [np.percentile(x["areas"], 90) for x in a if len(x["areas"]) >= 30]
    row = dict(
        case_id=k,
        arm=arm,
        n=len(area),
        fraction=pixels / (8 * 256**2),
        tile_p90=np.mean(tile) if len(tile) >= 4 else np.nan,
    )
    if pixels:
        row.update(
            sat=sum(x["sat_sum"] for x in a) / pixels,
            val=sum(x["val_sum"] for x in a) / pixels,
        )
        row.update(zip(["tumor", "inflammatory", "connective"], count[:3] / den))
    if len(area) >= 30:
        row.update(p90=np.percentile(area, 90), cv=area.std() / area.mean())
    return row


def paired(folder, output_dir, exclude=()):
    output_dir.mkdir(exist_ok=True, parents=True)
    t = draws(folder)
    t = t[t.arm.isin(["low", "high"]) & ~t.case_id.isin(exclude)]
    assert not t.duplicated(["case_id", "patch_key"]).any()
    assert t.groupby("case_id").size().eq(16).all()

    d = pd.DataFrame(
        [aggregate(k, arm, g, folder) for (k, arm), g in t.groupby(["case_id", "arm"])]
    )

    for col in ["p90", "cv", "sat", "val", "tumor", "inflammatory", "connective"]:
        if col not in d:
            d[col] = np.nan
    h, low_group = [
        d[d.arm == a].set_index("case_id").drop(columns="arm") for a in ["high", "low"]
    ]
    d.to_csv(output_dir / "arms.csv", index=False)
    pd.crosstab(
        h.n >= 30, low_group.n >= 30, rownames=["high_ok"], colnames=["low_ok"]
    ).to_csv(output_dir / "availability.csv")
    diff = h - low_group
    diff["p90_100"] = diff.p90.where((h.n >= 100) & (low_group.n >= 100))
    diff.to_csv(output_dir / "paired.csv")
    rows = []
    for name in [
        "p90",
        "cv",
        "tumor",
        "inflammatory",
        "connective",
        "tile_p90",
        "p90_100",
    ]:
        y = diff[name].dropna().values
        if not len(y):
            rows.append(dict(metric=name, n=0, p=np.nan))
            continue
        pos = int(sum(y > 0))
        nz = int(sum(y != 0))
        boot = np.median(rng(name, "boot").choice(y, (10000, len(y))), axis=1)
        lo, hi = np.percentile(boot, [2.5, 97.5])
        rows.append(
            dict(
                metric=name,
                n=len(y),
                positive=pos,
                zero=len(y) - nz,
                median=np.median(y),
                low=lo,
                high=hi,
                p=stats.binomtest(pos, nz).pvalue if nz else 1,
            )
        )
    r = pd.DataFrame(rows)
    r.loc[1:4, "q"] = stats.false_discovery_control(r.loc[1:4, "p"].fillna(1))
    r.to_csv(output_dir / "effects.csv", index=False)
    z = diff[["p90", "fraction", "sat", "val"]].dropna()
    X = np.column_stack([np.ones(len(z)), z.values[:, 1:]])
    if len(z) <= 4 or np.linalg.matrix_rank(X) != 4:
        raise ValueError(
            "Insufficient independent pairs for the image-adjusted contrast"
        )
    inv = np.linalg.pinv(X)
    beta = inv @ z.p90.values
    lev = (inv.T * X).sum(1)
    assert lev.max() < 0.999999
    se = np.linalg.norm(inv[0] * (z.p90.values - X @ beta) / (1 - lev))
    (output_dir / "adjusted.json").write_text(
        json.dumps(
            dict(
                n=len(z),
                mean=z.p90.mean(),
                adjusted=beta[0],
                low=beta[0] - 1.96 * se,
                high=beta[0] + 1.96 * se,
                max_leverage=lev.max(),
            ),
            indent=2,
        )
    )
    print("Complete", len(h))
