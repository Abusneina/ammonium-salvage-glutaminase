"""Stage C, H2 and H2 benchmark, as registered (protocol v1.2 + Amendments 1 to 1.3).

Run only after the pinned files are in place. Usage:
    python3 -I stageC_H2.py DATA_DIR OUT_DIR
Inputs in DATA_DIR (DepMap Public 26Q3 unless noted):
    Model.csv, OmicsExpressionTPMLogp1HumanProteinCodingGenes.csv,
    prism_cb839.csv  (columns: ModelID, lfc; PRISM 24Q2 primary, BRD-K58070273, 2.5 uM)
    growth.csv       (columns: ModelID, growth; per Amendment 1.1 rule)
Nothing here is tuned; module membership and rules are copied from the protocol.
"""
import sys, os, numpy as np, pandas as pd

PROD = ["GLS", "GLS2", "GOT2", "SLC1A5", "SLC38A1", "SLC38A2"]
SALV = ["GLUL", "GLUD1", "GLUD2", "CPS1", "RHBG", "RHCG", "SLC4A11"]
MIN_LINES = 10          # per lineage, favored option in protocol section 10 (to be fixed by amendment)
N_BOOT, N_REP, K = 2000, 100, 10
rng = np.random.default_rng(20261104)


def gene_cols(df):
    """DepMap columns look like 'GLUL (2752)'; return {symbol: column}."""
    return {c.split(" (")[0]: c for c in df.columns if " (" in c}


def z(x):
    return (x - x.mean()) / x.std(ddof=1)


def ols(X, y):
    X = np.column_stack([np.ones(len(y)), X])
    b, *_ = np.linalg.lstsq(X, y, rcond=None)
    r = y - X @ b
    df = len(y) - X.shape[1]
    s2 = r @ r / df
    cov = s2 * np.linalg.pinv(X.T @ X)
    return b, np.sqrt(np.diag(cov)), df, r @ r


def design(d, exposure, cats=("Lineage", "MediumID")):
    D = pd.get_dummies(d[list(cats)].astype(str), drop_first=True).astype(float)
    return np.column_stack([d[exposure].values, d["growth_z"].values, D.values])


def dersimonian_laird(est, se):
    w = 1 / se**2
    fe = np.sum(w * est) / np.sum(w)
    q = np.sum(w * (est - fe) ** 2)
    tau2 = max(0.0, (q - (len(est) - 1)) / (w.sum() - (w**2).sum() / w.sum()))
    ws = 1 / (se**2 + tau2)
    m = np.sum(ws * est) / ws.sum()
    sm = np.sqrt(1 / ws.sum())
    return m, sm, tau2


def cv_r2(d, exposure_cols, folds=K):
    """Repeated 10-fold CV, stratified by lineage; returns mean out-of-sample R2 per repeat."""
    out = []
    y = d["lfc"].values
    for _ in range(N_REP):
        fold = np.empty(len(d), int)
        for _, idx in d.groupby("Lineage").indices.items():
            p = rng.permutation(idx)
            fold[p] = np.arange(len(p)) % folds
        pred = np.empty(len(d))
        for f in range(folds):
            tr, te = fold != f, fold == f
            Xa = np.column_stack([d[c].values for c in exposure_cols] + [d["growth_z"].values] +
                                 [pd.get_dummies(d[["Lineage", "MediumID"]].astype(str), drop_first=True).astype(float).values])
            b, *_ = np.linalg.lstsq(np.column_stack([np.ones(tr.sum()), Xa[tr]]), y[tr], rcond=None)
            pred[te] = np.column_stack([np.ones(te.sum()), Xa[te]]) @ b
        out.append(1 - np.sum((y - pred) ** 2) / np.sum((y - y.mean()) ** 2))
    return np.array(out)


def main(data, out):
    os.makedirs(out, exist_ok=True)
    M = pd.read_csv(f"{data}/Model.csv")
    M = M[M.OncotreeLineage != "Fibroblast"]            # Amendment 1.1
    X = pd.read_csv(f"{data}/OmicsExpressionTPMLogp1HumanProteinCodingGenes.csv")
    X = X[X.IsDefaultEntryForModel == "Yes"].set_index("ModelID")   # one profile per model
    gc = gene_cols(X)
    # 26Q3 expression is already log2(TPM+1); module score = mean over member genes.
    prod = X[[gc[g] for g in PROD if g in gc]].mean(axis=1)
    salv = X[[gc[g] for g in SALV if g in gc]].mean(axis=1)
    idx = pd.DataFrame({"prodscore": prod, "salvscore": salv})
    idx["salvage_index"] = z(idx.salvscore) - z(idx.prodscore)     # each standardized within dataset first
    idx["GLUL"] = X[gc["GLUL"]]
    idx["ratio"] = X[gc["GLS"]] - X[gc["GLUL"]]          # log2 GLS:GLUL on the log scale
    idx = idx.apply(lambda c: z(c) if c.name in ("salvage_index", "GLUL", "ratio") else c)

    P = pd.read_csv(f"{data}/prism_cb839.csv").set_index("ModelID")
    G = pd.read_csv(f"{data}/growth.csv").set_index("ModelID")
    d = (M.set_index("ModelID")[["OncotreeLineage", "OnboardedMedia"]]
         .rename(columns={"OncotreeLineage": "Lineage", "OnboardedMedia": "MediumID"})
         .join(idx).join(P).join(G, how="left").dropna(subset=["lfc", "salvage_index", "growth"]))
    d = d[d.groupby("Lineage")["lfc"].transform("size") >= MIN_LINES]   # Amendment 1.4: lineage minimum applies to all pooled models
    d["MediumID"] = d["MediumID"].fillna("missing")      # Amendment 1: missing is its own category
    d["growth_z"] = z(d["growth"])
    d.to_csv(f"{out}/H2_analysis_set.csv")

    # Pooled model (lineage, growth, medium) and per-lineage models pooled by random effects.
    b, se, df, _ = ols(design(d, "salvage_index"), d["lfc"].values)
    rows = [("pooled_lineage_adjusted", len(d), b[1], se[1])]
    per = []
    for lin, g in d.groupby("Lineage"):
        if len(g) < MIN_LINES:
            continue
        cats = ("MediumID",) if g.MediumID.nunique() > 1 else ()
        Xg = np.column_stack([g.salvage_index, g.growth_z] +
                             ([pd.get_dummies(g[list(cats)].astype(str), drop_first=True).astype(float).values] if cats else []))
        bb, ss, dd, _ = ols(Xg, g.lfc.values)
        per.append((lin, len(g), bb[1], ss[1]))
    pl = pd.DataFrame(per, columns=["Lineage", "n", "beta", "se"])
    m, sm, tau2 = dersimonian_laird(pl.beta.values, pl.se.values)
    pl.to_csv(f"{out}/H2_per_lineage.csv", index=False)

    # Benchmark: LRT for index given GLUL, and CV R2 gain over GLUL alone.
    def rss(cols):
        Xa = np.column_stack([d[c].values for c in cols] + [d["growth_z"].values] +
                             [pd.get_dummies(d[["Lineage", "MediumID"]].astype(str), drop_first=True).astype(float).values])
        return ols(Xa, d["lfc"].values)
    _, _, df1, rss1 = rss(["GLUL", "salvage_index"])
    _, _, df0, rss0 = rss(["GLUL"])
    from scipy import stats
    F = (rss0 - rss1) / (rss1 / df1)
    p_lrt = 1 - stats.f.cdf(F, 1, df1)
    gain = cv_r2(d, ["salvage_index"]) - cv_r2(d, ["GLUL"])
    boot = np.array([rng.choice(gain, len(gain)).mean() for _ in range(N_BOOT)])
    res = pd.DataFrame({
        "quantity": ["n lines", "pooled beta", "pooled se", "random-effects beta", "RE se", "tau2",
                     "LRT/F p (index | GLUL)", "CV R2 gain mean", "CV R2 gain 2.5%", "CV R2 gain 97.5%"],
        "value": [len(d), b[1], se[1], m, sm, tau2, p_lrt, gain.mean(), *np.percentile(boot, [2.5, 97.5])]})
    res.to_csv(f"{out}/H2_results.csv", index=False)
    print(res.to_string(index=False))


if __name__ == "__main__":
    main(sys.argv[1], sys.argv[2])
