"""Site-held-out UNI tile logistic regression and external voting."""

import json

import numpy as np
import pandas as pd
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import roc_auc_score
from sklearn.preprocessing import StandardScaler
from threadpoolctl import threadpool_limits

from .sampling import read, select


def bags(folder, keys):
    for k in keys:
        x = np.load(folder / f"{k}.npy", mmap_mode="r", allow_pickle=False)
        assert (
            x.ndim == 2
            and x.shape[1] == 1024
            and 8 <= len(x) <= 1024
            and np.isfinite(x).all()
        )
        yield k, x


def fit(b, train, labels, fold):
    generator = np.random.default_rng(42 + fold)
    samples = []
    for key in train:
        bag = b[key]
        samples.append(
            bag[generator.choice(len(bag), min(64, len(bag)), replace=False)]
        )
    x = np.concatenate(samples)
    y = np.repeat(labels.loc[train].astype(int), [len(s) for s in samples])
    scaler = StandardScaler().fit(x)
    model = LogisticRegression(C=0.01, max_iter=2000).fit(scaler.transform(x), y)
    return scaler, model


def train_models(cohort, b, plan):
    assert len(plan) == 5 and {p["fold"] for p in plan} == set(range(1, 6))
    assert cohort.index.is_unique and cohort[["tss", "tmb_score"]].notna().all().all()
    models = {}
    held = {}
    for p in plan:
        train, test = p["original_train_ids"], p["heldout_ids"]
        assert len(train) + len(test) == len(cohort) and set(train + test) == set(
            cohort.index
        )
        assert test and not set(test) & held.keys()
        assert not set(cohort.loc[train, "tss"]) & set(cohort.loc[test, "tss"])
        models[p["fold"]] = fit(b, train, cohort.tmb_score >= 10, p["fold"])
        held.update(dict.fromkeys(test, p["fold"]))
    assert set(held) == set(cohort.index)
    return models, held


def decisions(x, models):
    values = np.stack([m.decision_function(s.transform(x)) for s, m in models])
    # External fractions are averaged AFTER the threshold. Ranking uses the mean decision value.
    return (values >= 0).mean(axis=1).mean(), values.mean(axis=0, dtype=float)


def run(root, colour=False):
    tc = root / "TCGA"
    cohort = read(tc / "cases.csv", index_col="case_id")
    assert np.isfinite(cohort.tmb_score).all()
    b = dict(bags(tc / "features", cohort.index))
    plan = json.loads((tc / "folds.json").read_text(encoding="utf8"))
    with threadpool_limits(4):
        models, held = train_models(cohort, b, plan)
        for name in ["TCGA", "Hospital"]:
            folder = root / name
            ids = read(folder / "cases.csv", index_col="case_id").index
            assert ids.is_unique
            (folder / "scores").mkdir(exist_ok=True)
            summary = []
            rows = []
            fixed = []
            for k, x in b.items() if name == "TCGA" else bags(folder / "features", ids):
                group = (
                    [models[held[k]]]
                    if name == "TCGA"
                    else [models[i] for i in range(1, 6)]
                )
                vote, r = decisions(x, group)
                slides = (
                    None
                    if name == "TCGA"
                    else np.load(folder / "slides" / f"{k}.npy", allow_pickle=False)
                )
                row = dict(case_id=k, raw=vote)
                if colour and name == "TCGA":
                    for alt in ["minus20", "plus20"]:
                        _, z = next(bags(tc / alt, [k]))
                        assert z.shape == x.shape
                        row[alt] = decisions(z, group)[0]
                summary.append(row)
                np.savez_compressed(folder / "scores" / f"{k}.npz", raw=r)
                for arm, j, key in select(k, r, slides):
                    rows.append((k, arm, j, key, r[key]))
                for key in np.linspace(0, len(x) - 1, 8, dtype=int):
                    fixed.append((k, key))
            results = pd.DataFrame(summary).set_index("case_id")
            results.to_csv(folder / "votes.csv")
            pd.DataFrame(
                rows, columns="case_id arm draw patch_key logit".split()
            ).to_csv(folder / "draws.csv", index=False)
            pd.DataFrame(fixed, columns=["case_id", "patch_key"]).to_csv(
                folder / "fixed.csv", index=False
            )
            if colour and name == "TCGA":
                y = cohort.tmb_score >= 10
                metrics = []
                for alt in ["raw", "minus20", "plus20"]:
                    shift = results[alt] - results.raw
                    metrics.append(
                        dict(
                            arm=alt,
                            auc=roc_auc_score(y, results[alt]),
                            median_shift=shift.median(),
                            decreased=(shift < 0).sum(),
                            increased=(shift > 0).sum(),
                        )
                    )
                pd.DataFrame(metrics).to_csv(folder / "colour.csv", index=False)
