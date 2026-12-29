"""Run one stage against a local analysis workspace."""

import argparse
import json
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import spearmanr

from . import (
    discrimination,
    expression,
    hospital,
    joint,
    paired,
    scoring,
    sensitivity,
    stability,
)
from .sampling import read


def cases(folder):
    d = read(folder / "cases.csv", index_col="case_id")
    assert d.index.is_unique and d.tmb_score.notna().all()
    votes = read(folder / "votes.csv", index_col="case_id")
    assert (
        votes.index.is_unique
        and set(votes.index) == set(d.index)
        and votes.raw.between(0, 1).all()
    )
    return d.join(votes[["raw"]])


def fixed(folder, method):
    keys = read(folder / "fixed.csv")
    rows = {}
    for k, g in keys.groupby("case_id"):
        assert len(g) == 8 and g.patch_key.nunique() == 8
        areas = []
        for j in g.patch_key:
            x = json.loads((folder / method / k / f"{int(j)}.json").read_bytes())
            assert x["case_id"] == k and x["key"] == j
            areas.extend(x["areas"])
        rows[k] = sensitivity.delta(areas)
    return pd.Series(rows)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "stage",
        choices=[
            "score",
            "paired",
            "weight",
            "redraw",
            "compare",
            "expression",
            "joint",
            "stability",
            "hospital",
            "figure3",
        ],
    )
    parser.add_argument("workspace", type=Path)
    parser.add_argument(
        "--colour",
        action="store_true",
        help="Score the two saturation variants during score",
    )
    args = parser.parse_args()
    if args.colour and args.stage != "score":
        parser.error("--colour applies only to score")
    if not __debug__:
        raise RuntimeError("Keep Python assertions enabled.")
    r = args.workspace.resolve()
    a = r / "TCGA"
    b = r / "Hospital"
    sets = {"TCGA": a, "Hospital": b}
    action = args.stage
    if action == "score":
        return scoring.run(r, args.colour)
    if action == "figure3":
        from .figure3 import draw

        return draw(r)
    if action == "paired":
        for folder in sets.values():
            paired.paired(folder, folder)
        meta = read(b / "cases.csv", index_col="case_id")
        if "provisional" in meta and meta.provisional.eq(1).any():
            paired.paired(b, b / "restricted", meta.index[meta.provisional == 1])
        return
    if action in {"redraw", "weight", "compare"}:
        lookup = read(a / "cases.csv", index_col="case_id").tss
    if action == "weight":
        return sensitivity.weight(sets, r, lookup)
    if action == "redraw":
        return sensitivity.sample(a, r, lookup)
    if action == "compare":
        return sensitivity.compare(sets, r, lookup)
    t = cases(a)
    if action == "hospital":
        h = cases(b)
        assert h[["tissue", "tp", "hot", "provisional"]].isin([0, 1]).all().all()
        discrimination.intervals(t, h, r)
        h["score"] = 100 * h.raw
        fixed_h = fixed(b, "tiles")
        assert set(fixed_h.index) == set(h.index)
        h["p90"] = fixed_h
        h["delta"] = read(b / "paired.csv", index_col="case_id").p90
        h = h.rename(columns={"tmb_score": "tmb"}).sort_index()
        h[["score", "tmb", "tp", "ki", "p90", "delta"]].to_csv(
            b / "plot_variables.csv", index=False
        )
        hospital.ki67(h, b)
        hospital.tp53(h, b)
        return
    tpm = read(a / "tpm.csv", index_col="case_id")
    assert tpm.index.isin(t.index).all()
    sig = expression.signatures(tpm)
    if action == "expression":
        ins = sig.join(t)
        ins["single_file"] = ins.rna_file_count == 1
        return expression.run(ins, r)
    d = t[["TP53", "smoke_ever", "purity", "tss"]].copy()
    d["prolif"] = sig.proliferation_10
    d["score"] = 100 * t.raw
    d["logTMB"] = np.log1p(t.tmb_score)
    for label, method in [("hover", "tiles"), ("cellvit", "cellvit")]:
        values = fixed(a, method)
        assert set(values.index) == set(d.index)
        d[label] = values
    if action == "joint":
        rows = []
        for x, y in [("hover", "prolif"), ("cellvit", "prolif"), ("hover", "cellvit")]:
            pair = d[[x, y]].dropna()
            rows.append(
                dict(
                    first=x,
                    second=y,
                    n=len(pair),
                    rho=spearmanr(pair[x], pair[y]).statistic,
                )
            )
        pd.DataFrame(rows).to_csv(r / "patient_correlations.csv", index=False)
        return joint.analyze(d, r)
    stability.run(a, d)
    d["pool64"] = read(a / "first64.csv", index_col="case_id").p90
    joint.analyze(d, r, True)


if __name__ == "__main__":
    main()
