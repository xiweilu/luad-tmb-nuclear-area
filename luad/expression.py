"""Four locked bulk RNA signatures, rank associations and adjusted models."""

import numpy as np
import pandas as pd
from scipy import stats


def boot_ci(x, y, func, RNG, n=10000):
    idx = np.arange(len(x))
    stats_ = np.empty(n)
    for b in range(n):
        s = RNG.choice(idx, size=len(idx), replace=True)
        stats_[b] = func(x[s], y[s])
    return np.percentile(stats_, [2.5, 97.5])


def spearman(x, y):
    return stats.spearmanr(x, y).statistic


def partial_spearman(x, y, cov):
    """Residual correlation of ranks after regression on the covariate rank."""
    rx, ry, rc = (stats.rankdata(v) for v in (x, y, cov))
    X = np.column_stack([np.ones(len(rc)), rc])
    bx = np.linalg.lstsq(X, rx, rcond=None)[0]
    by = np.linalg.lstsq(X, ry, rcond=None)[0]
    ex, ey = rx - X @ bx, ry - X @ by
    return np.corrcoef(ex, ey)[0, 1]


GENES = {
    "proliferation_10": [
        "MKI67",
        "TOP2A",
        "CCNB1",
        "CCNE1",
        "CDK1",
        "BUB1",
        "AURKA",
        "AURKB",
        "CDC20",
        "PCNA",
    ],
    "cytolytic_2": ["GZMA", "PRF1"],
    "cd8_tcell_8": ["CD8A", "CD8B", "CD3D", "CD3E", "GZMB", "NKG7", "LAG3", "PDCD1"],
    "stroma_caf_8": [
        "COL1A1",
        "COL1A2",
        "COL3A1",
        "ACTA2",
        "FAP",
        "DCN",
        "LUM",
        "PDGFRB",
    ],
}


def signatures(tpm):
    """Genes in columns, cases in rows. Use sample SD across cases."""
    genes = sum(GENES.values(), [])
    mat = tpm[genes]
    assert (
        mat.index.is_unique and np.isfinite(mat).all().all() and (mat >= 0).all().all()
    )
    log = np.log2(mat + 0.1)
    assert (log.std() > 0).all()
    z = (log - log.mean()) / log.std()
    return pd.DataFrame({k: z[cols].mean(axis=1) for k, cols in GENES.items()})


def run(df, ROOT):
    RNG = np.random.default_rng(20261125)
    N_BOOT = 10000
    df = df.dropna(subset=list(GENES) + ["tmb_score", "raw"])
    df.to_csv(ROOT / "rna_gene_set_scores.csv")
    targets = list(GENES)
    rows = []
    for subset_name, sub in [("full", df), ("single_file", df[df.single_file])]:
        x = sub["raw"].values
        tmb = sub["tmb_score"].values
        for name in targets:
            y = sub[name].values
            rho = spearman(x, y)
            ci = boot_ci(x, y, spearman, RNG)
            p = stats.spearmanr(x, y).pvalue
            prho = partial_spearman(x, y, tmb)

            idx = np.arange(len(x))
            boots = np.empty(N_BOOT)
            tmb_v = sub["tmb_score"].values
            for b in range(N_BOOT):
                s = RNG.choice(idx, size=len(idx), replace=True)
                boots[b] = partial_spearman(x[s], y[s], tmb_v[s])
            pci = np.percentile(boots, [2.5, 97.5])
            rows.append(
                dict(
                    subset=subset_name,
                    n=len(sub),
                    gene_set=name,
                    spearman=rho,
                    ci_lo=ci[0],
                    ci_hi=ci[1],
                    p_value=p,
                    partial_spearman_tmb=prho,
                    partial_ci_lo=pci[0],
                    partial_ci_hi=pci[1],
                )
            )
    res = pd.DataFrame(rows)
    main_mask = res.subset == "full"
    res.loc[main_mask, "fdr_bh"] = stats.false_discovery_control(
        res.loc[main_mask, "p_value"]
    )
    res.to_csv(ROOT / "rna_association_results.csv", index=False)
    print(res[res.subset == "full"].to_string())

    s = df
    sets = GENES
    D = ROOT
    g = s.dropna(subset=["smoke_ever", "purity"])
    n = g.groupby("tss").tss.transform("size")
    print("RNA", len(s), len(g), g.tss.nunique(), sum(n == 1))
    h = g[n > 1]
    rows = []
    for name in sets:
        X = np.column_stack(
            [h[["raw", "tmb_score", "purity", "smoke_ever"]], pd.get_dummies(h.tss)]
        ).astype(float)
        Y = h[name].values
        inv = np.linalg.pinv(X)
        lev = (X * inv.T).sum(1)
        assert np.linalg.matrix_rank(X) == X.shape[1] and lev.max() < 0.999999
        beta = inv @ Y
        se = np.linalg.norm(inv[0] * (Y - X @ beta) / (1 - lev))
        df = len(h) - X.shape[1]
        lo, hi = stats.t.interval(0.95, df, loc=beta[0], scale=se)
        rows.append(
            dict(
                gene_set=name,
                n=len(h),
                sites=h.tss.nunique(),
                beta=beta[0],
                se=se,
                low=lo,
                high=hi,
                p=2 * stats.t.sf(abs(beta[0] / se), df),
                max_h=lev.max(),
            )
        )
    r = pd.DataFrame(rows)
    r["q"] = stats.false_discovery_control(r.p)
    print(r.to_string(index=False))
    r.to_csv(D / "rna_adjusted.csv", index=False)
