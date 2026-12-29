"""Deterministic sampling from frozen slide-local tile rankings."""

import hashlib
import re

import numpy as np
import pandas as pd


def read(path, **kwargs):
    data = pd.read_csv(path, dtype={"case_id": str, "tss": str}, **kwargs)
    ids = data.index if data.index.name == "case_id" else data["case_id"]
    if not all(isinstance(k, str) and re.fullmatch(r"[a-zA-Z0-9_-]+", k) for k in ids):
        raise ValueError(
            "Use pseudonymous alphanumeric case keys with hyphens or underscores."
        )
    return data


def draws(folder):
    d = read(folder / "draws.csv")
    assert pd.api.types.is_integer_dtype(d.patch_key) and (d.patch_key >= 0).all()
    assert d.arm.isin(["low", "high", "pool"]).all()
    return d


def rng(cid, purpose):
    return np.random.default_rng(
        int(hashlib.sha256(f"20261215/{cid}/{purpose}".encode()).hexdigest()[:16], 16)
    )


def select(k, r, slides=None):
    """Yield arm, draw number and patient-wide tile index. None denotes TCGA."""
    n = len(r)
    assert r.shape == (n,) and np.isfinite(r).all()
    if slides is None:
        ix = np.arange(n)
    else:
        assert len(slides) == n and np.isfinite(slides).all()
        labels, counts = np.unique(slides, return_counts=True)
        ix = np.flatnonzero(slides == labels[counts.argmax()])
    order = ix[np.lexsort((rng(k, "tie").random(len(ix)), r[ix]))]
    q = len(ix) // 5
    if q >= 8:
        assert r[order[q - 1]] < r[order[-q]]
        for arm, keys in [("low", order[:q]), ("high", order[-q:])]:
            for j, key in enumerate(rng(k, arm).choice(keys, 8, replace=False)):
                yield arm, j, key
    if slides is None and n >= 128:
        for j, key in enumerate(rng(k, "pool").choice(n, 128, replace=False)):
            yield "pool", j, key
