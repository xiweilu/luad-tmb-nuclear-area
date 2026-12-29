"""Complete cases first, then exclude sites with a single complete case."""

import numpy as np
import pandas as pd
from scipy import stats


def analyze(d, output_dir, sensitivity=False):
    d = d.copy()
    prefix = "pool64_" if sensitivity else ""
    d["complete"] = d.notna().all(axis=1)
    d["eligible"] = d.complete & (d.groupby("tss").complete.transform("sum") > 1)
    d.to_csv(output_dir / (prefix + "flow.csv"))
    a = d[d.eligible].drop(columns=["complete", "eligible"])
    print(len(d), d.complete.sum(), len(a), a.tss.nunique())

    a.describe().T.to_csv(output_dir / (prefix + "scales.csv"))
    rows = []

    def fit(model, terms, site=False, outcome="score", family="descriptive"):
        x = a[terms].copy()
        for col in set(terms) - {"TP53", "smoke_ever"}:
            x[col] = stats.zscore(x[col])
        if site:
            x = pd.concat(
                [x, pd.get_dummies(a.tss, drop_first=True, dtype=float)], axis=1
            )
        X = np.column_stack([np.ones(len(a)), x.to_numpy(float)])
        y = a[outcome].values
        inv = np.linalg.pinv(X)
        beta = inv @ y
        h = (inv.T * X).sum(1)
        assert np.linalg.matrix_rank(X) == X.shape[1] and h.max() < 0.999999
        se = np.linalg.norm(inv * ((y - X @ beta) / (1 - h)), axis=1)
        for j, t in enumerate(terms, 1):
            main = (
                family == "score" and t in ["logTMB", "prolif", "hover", "cellvit"]
            ) or (family == "rna" and t in ["hover", "cellvit"])
            rows.append(
                dict(
                    model=model,
                    outcome=outcome,
                    n=len(y),
                    term=t,
                    beta=beta[j],
                    se=se[j],
                    low=beta[j] - 1.96 * se[j],
                    high=beta[j] + 1.96 * se[j],
                    p=2 * stats.norm.sf(abs(beta[j] / se[j])),
                    family=family if main else "descriptive",
                    max_h=h.max(),
                    rank=X.shape[1],
                )
            )

    joint = ["logTMB", "prolif"]
    cov = ["TP53", "smoke_ever", "purity"]
    if not sensitivity:
        for j, terms in enumerate(
            [joint[:1], joint[1:], joint, joint + cov[:1], joint + cov], 1
        ):
            fit("M" + str(j), terms)
    fit("M6", joint + cov, True)
    for name in ["hover", "pool64"] if sensitivity else ["hover", "cellvit"]:
        fit("M7_" + name, joint + cov + [name], True, family="score")
        fit("RNA_" + name, ["score", "logTMB"] + cov + [name], True, "prolif", "rna")
    r = pd.DataFrame(rows)
    if not sensitivity:
        for family, n in [("score", 6), ("rna", 2)]:
            mask = r.family.eq(family)
            assert mask.sum() == n
            r.loc[mask, "q"] = stats.false_discovery_control(r.loc[mask, "p"])
    r.to_csv(output_dir / (prefix + "conditional.csv"), index=False)
    print(
        r[r.term.isin(["logTMB", "prolif", "hover", "cellvit", "pool64"])]
        .round(5)
        .to_string(index=False)
    )
