"""Reviewer-requested sensitivity analyses for H2 (post hoc, not registered).
(a) module co-expression, (b) PC-based index, (c) leave-one-gene-out and alternative modules,
(d) random gene-set null, (e) REML / Paule-Mandel / Hartung-Knapp pooling with Q and I2,
(f-proxy) NRF2 target-gene score as a transcriptional proxy for KEAP1/NFE2L2 status.
Usage: python3 review_phase1.py real out_review
"""
import sys, os, numpy as np, pandas as pd
from scipy import stats, optimize
PROD = ["GLS", "GLS2", "GOT2", "SLC1A5", "SLC38A1", "SLC38A2"]
SALV = ["GLUL", "GLUD1", "GLUD2", "CPS1", "RHBG", "RHCG", "SLC4A11"]
NRF2 = ["NQO1", "AKR1C1", "AKR1C2", "AKR1C3", "GCLM", "GCLC", "TXNRD1", "SRXN1", "G6PD", "PGD", "TALDO1", "ME1"]
rng = np.random.default_rng(20261106)
z = lambda x: (x - x.mean()) / x.std(ddof=1)

def ols(X, y):
    X = np.column_stack([np.ones(len(y)), X]); b, *_ = np.linalg.lstsq(X, y, rcond=None)
    r = y - X @ b; df = len(y) - X.shape[1]; s2 = r @ r / df
    return b, np.sqrt(np.diag(s2 * np.linalg.pinv(X.T @ X)))

def per_lineage(d, expo, extra=()):
    out = []
    for lin, g in d.groupby("Lineage"):
        cols = [g[expo].values, g.growth_z.values] + [g[e].values for e in extra if g[e].std() > 0]
        if g.MediumID.nunique() > 1:
            cols.append(pd.get_dummies(g.MediumID.astype(str), drop_first=True).astype(float).values)
        b, s = ols(np.column_stack(cols), g.lfc.values)
        out.append((lin, len(g), b[1], s[1]))
    return pd.DataFrame(out, columns=["Lineage", "n", "beta", "se"])

def pool(y, se, method="DL", hk=False):
    v = se ** 2; k = len(y); w = 1 / v
    fe = (w * y).sum() / w.sum(); Q = (w * (y - fe) ** 2).sum()
    if method == "DL":
        tau2 = max(0, (Q - (k - 1)) / (w.sum() - (w ** 2).sum() / w.sum()))
    elif method == "PM":
        f = lambda t: (((y - ((y / (v + t)).sum() / (1 / (v + t)).sum())) ** 2) / (v + t)).sum() - (k - 1)
        tau2 = 0.0 if f(0) <= 0 else optimize.brentq(f, 0, 100)
    elif method == "REML":
        def nll(t):
            ws = 1 / (v + t); mu = (ws * y).sum() / ws.sum()
            return 0.5 * (np.log(v + t).sum() + np.log(ws.sum()) + (ws * (y - mu) ** 2).sum())
        tau2 = optimize.minimize_scalar(nll, bounds=(0, 100), method="bounded").x
    ws = 1 / (v + tau2); mu = (ws * y).sum() / ws.sum(); s = np.sqrt(1 / ws.sum())
    if hk:
        q = (ws * (y - mu) ** 2).sum() / (k - 1); s = np.sqrt(q / ws.sum()); crit = stats.t.ppf(0.975, k - 1)
        p = 2 * stats.t.sf(abs(mu / s), k - 1)
    else:
        crit = 1.959964; p = 2 * stats.norm.sf(abs(mu / s))
    I2 = max(0, (Q - (k - 1)) / Q) if Q > 0 else 0
    return dict(beta=mu, lo=mu - crit * s, hi=mu + crit * s, p=p, tau2=tau2, Q=Q, Q_p=stats.chi2.sf(Q, k - 1), I2=I2, k=k)

def main(data, out):
    os.makedirs(out, exist_ok=True)
    M = pd.read_csv(f"{data}/Model.csv"); M = M[M.OncotreeLineage != "Fibroblast"]
    X = pd.read_csv(f"{data}/OmicsExpressionTPMLogp1HumanProteinCodingGenes.csv")
    X = X[X.IsDefaultEntryForModel == "Yes"].set_index("ModelID")
    X = X[X.index.isin(M.ModelID)]
    gc = {c.split(" (")[0]: c for c in X.columns if " (" in c}
    E = pd.DataFrame({g: X[gc[g]] for g in PROD + SALV + [g for g in NRF2 if g in gc]})
    # (a) co-expression across all DepMap models (non-fibroblast)
    C = E[PROD + SALV].corr(method="spearman"); C.to_csv(f"{out}/a_coexpression_spearman.csv")
    def mean_off(gs1, gs2=None):
        sub = C.loc[gs1, gs2 or gs1].values
        return np.nanmean(sub[~np.eye(len(gs1), dtype=bool)]) if gs2 is None else np.nanmean(sub)
    def alpha(gs):
        Zs = E[gs].apply(z); k = len(gs); return k / (k - 1) * (1 - Zs.var(ddof=1).sum() / Zs.sum(axis=1).var(ddof=1))
    a = pd.DataFrame([("production", mean_off(PROD), alpha(PROD)), ("salvage", mean_off(SALV), alpha(SALV)),
                      ("between modules", mean_off(PROD, SALV), np.nan)], columns=["set", "mean_spearman", "cronbach_alpha"])
    a.to_csv(f"{out}/a_module_coherence.csv", index=False); print(a.to_string(index=False))
    # build analysis set as registered
    P = pd.read_csv(f"{data}/prism_cb839.csv").set_index("ModelID"); G = pd.read_csv(f"{data}/growth.csv").set_index("ModelID")
    base = (M.set_index("ModelID")[["OncotreeLineage", "OnboardedMedia"]].rename(columns={"OncotreeLineage": "Lineage", "OnboardedMedia": "MediumID"}))
    def index_from(prod, salv, how="mean"):
        if how == "mean":
            ps, ss = E[prod].mean(axis=1), E[salv].mean(axis=1)
        else:  # first principal component of standardized genes, sign aligned to the module mean
            def pc1(gs):
                Zs = E[gs].apply(z).fillna(0).values; u, s, vt = np.linalg.svd(Zs - Zs.mean(0), full_matrices=False)
                sc = pd.Series(u[:, 0] * s[0], index=E.index); return sc * np.sign(np.corrcoef(sc, E[gs].mean(axis=1))[0, 1])
            ps, ss = pc1(prod), pc1(salv)
        return z(z(ss) - z(ps))
    d0 = base.join(P).join(G, how="left").dropna(subset=["lfc", "growth"])
    d0 = d0[d0.index.isin(E.index)]
    d0 = d0[d0.groupby("Lineage")["lfc"].transform("size") >= 10].copy()
    d0["MediumID"] = d0["MediumID"].fillna("missing"); d0["growth_z"] = z(d0["growth"])
    def run(ix, label, extra=None):
        d = d0.copy(); d["expo"] = ix.reindex(d.index)
        ex = ()
        if extra is not None:
            d["cov"] = extra.reindex(d.index); ex = ("cov",)
        pl = per_lineage(d, "expo", ex)
        r = {"analysis": label, "n": int(pl.n.sum())}
        for m in ("DL", "REML", "PM"):
            for hk in (False, True):
                q = pool(pl.beta.values, pl.se.values, m, hk); tag = m + ("+HK" if hk else "")
                r.update({f"{tag}_beta": q["beta"], f"{tag}_lo": q["lo"], f"{tag}_hi": q["hi"], f"{tag}_p": q["p"]})
        q = pool(pl.beta.values, pl.se.values, "DL"); r.update(tau2_DL=q["tau2"], Q=q["Q"], Q_p=q["Q_p"], I2=q["I2"], k=q["k"])
        return r, pl
    rows = []
    r, pl = run(index_from(PROD, SALV), "Registered index (module means)"); rows.append(r); pl.to_csv(f"{out}/check_per_lineage.csv", index=False)
    rows.append(run(index_from(PROD, SALV, "pc"), "PC1 salvage minus PC1 production")[0])
    for gname in PROD + SALV:
        p_ = [g for g in PROD if g != gname]; s_ = [g for g in SALV if g != gname]
        rows.append(run(index_from(p_, s_), f"Leave out {gname}")[0])
    rows.append(run(index_from(["GLS"], ["GLUL", "GLUD1"]), "GLUL + GLUD1 minus GLS")[0])
    rows.append(run(index_from(PROD, ["GLUL", "GLUD1"]), "GLUL + GLUD1 minus production module")[0])
    rows.append(run(z(E["GLUL"]), "GLUL alone")[0])
    rows.append(run(z(E["GLS"]), "GLS alone")[0])
    rows.append(run(z(E[SALV].mean(axis=1)), "Salvage module alone")[0])
    rows.append(run(z(E[PROD].mean(axis=1)), "Production module alone")[0])
    nrf = z(E[[g for g in NRF2 if g in E]].apply(z).mean(axis=1))
    rows.append(run(index_from(PROD, SALV), "Registered index, adjusted for NRF2 target score", nrf)[0])
    R = pd.DataFrame(rows); R.to_csv(f"{out}/bce_sensitivity.csv", index=False)
    print(R[["analysis", "n", "DL_beta", "DL_lo", "DL_hi", "DL_p", "REML+HK_beta", "REML+HK_lo", "REML+HK_hi", "REML+HK_p", "I2", "Q_p"]].round(3).to_string(index=False))
    # NRF2 proxy correlation with index
    ix = index_from(PROD, SALV)
    print("Spearman index vs NRF2 score (all models):", round(stats.spearmanr(ix, nrf, nan_policy="omit")[0], 3))
    # (d) random gene-set null: 6 production-like and 7 salvage-like genes drawn from expressed genes
    allg = [c for c in X.columns if " (" in c]; expr = X[allg].mean() ; pool_g = expr[expr > 1].index.tolist()
    obs = rows[0]["DL_beta"]; null = []
    for i in range(1000):
        gs = rng.choice(pool_g, 13, replace=False)
        Ep = X[list(gs[:6])].mean(axis=1); Es = X[list(gs[6:])].mean(axis=1)
        ixr = z(z(Es) - z(Ep)); d = d0.copy(); d["expo"] = ixr.reindex(d.index)
        pl = per_lineage(d, "expo"); null.append(pool(pl.beta.values, pl.se.values, "DL")["beta"])
    null = np.array(null); pd.Series(null).to_csv(f"{out}/d_random_geneset_null.csv", index=False)
    print(f"(d) observed {obs:.3f}; null mean {null.mean():.3f}, SD {null.std():.3f}; 2.5-97.5% {np.percentile(null,2.5):.3f} to {np.percentile(null,97.5):.3f}; "
          f"share |null| >= |obs| = {(np.abs(null) >= abs(obs)).mean():.3f}")

if __name__ == "__main__":
    main(sys.argv[1], sys.argv[2])
