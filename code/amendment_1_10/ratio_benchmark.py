"""Amendment 1.10: GLS:GLUL ratio arm of the registered H2 benchmark, and exclusion precision.

    python3 -I ratio_benchmark.py gdsc2 DTRACE_DATA OUT     # post hoc extension (Amendment 1.7 set)
    python3 -I ratio_benchmark.py prism DEPMAP_26Q3 OUT     # registered arm (protocol v1.2)
    python3 -I ratio_benchmark.py prism_idx EXTRACT_DIR OUT   # registered arm from browser-extracted inputs
    python3 -I ratio_benchmark.py precision OUT              # exclusion line counts, no data needed

Each screen run first refits the registered index and stops unless it reproduces the
published estimate to three decimals (PRISM 0.053 / SE 0.076; GDSC2 -0.049 / SE 0.124).
"""
import os, sys
import numpy as np, pandas as pd
from scipy import stats
sys.path.insert(0, os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), "stageC"))
import stageC_H2 as H  # noqa: E402

REF = {"prism": (0.053, 0.076), "gdsc2": (-0.049, 0.124)}
z = H.z
SD_PRISM = -0.3478300409277061 / -0.41390596168002036  # SD of PRISM response in the H2 set (results/review/h_benchmark_keap1.csv)


def gdsc2_set(data):
    D = pd.read_csv(f"{data}/DrugResponse_IC50_v1.5.1_20191108.csv.gz", index_col=[0, 1, 2])
    y = D.loc[(1964, "CB-839", "GDSC2")].dropna().rename("lfc")
    X = pd.read_csv(f"{data}/rnaseq_voom.csv.gz", index_col=0)
    prod = X.loc[[g for g in H.PROD if g in X.index]].mean(); salv = X.loc[[g for g in H.SALV if g in X.index]].mean()
    idx = pd.DataFrame({"prodscore": prod, "salvscore": salv})
    idx["salvage_index"] = z(z(idx.salvscore) - z(idx.prodscore))
    idx["GLUL"] = z(X.loc["GLUL"]); idx["ratio"] = z(X.loc["GLS"] - X.loc["GLUL"])
    M = pd.read_csv(f"{data}/ModelList_20191106.csv", low_memory=False).set_index("model_id")
    G = pd.read_csv(f"{data}/GrowthRates_v1.3.0_20190222.csv").drop_duplicates("model_id").set_index("model_id")
    d = (M[["tissue"]].rename(columns={"tissue": "Lineage"}).join(idx).join(y)
         .join(G["GROWTH_RATE"].rename("growth")).dropna(subset=["lfc", "salvage_index", "growth", "Lineage"]))
    d["MediumID"] = "na"
    d = d[d.groupby("Lineage")["lfc"].transform("size") >= H.MIN_LINES].copy()
    d["growth_z"] = z(d["growth"])
    return d


def prism_set(data):
    M = pd.read_csv(f"{data}/Model.csv"); M = M[M.OncotreeLineage != "Fibroblast"]
    X = pd.read_csv(f"{data}/OmicsExpressionTPMLogp1HumanProteinCodingGenes.csv")
    X = X[X.IsDefaultEntryForModel == "Yes"].set_index("ModelID"); gc = H.gene_cols(X)
    prod = X[[gc[g] for g in H.PROD if g in gc]].mean(axis=1); salv = X[[gc[g] for g in H.SALV if g in gc]].mean(axis=1)
    idx = pd.DataFrame({"prodscore": prod, "salvscore": salv})
    idx["salvage_index"] = z(idx.salvscore) - z(idx.prodscore)
    idx["GLUL"] = X[gc["GLUL"]]; idx["ratio"] = X[gc["GLS"]] - X[gc["GLUL"]]
    idx = idx.apply(lambda c: z(c) if c.name in ("salvage_index", "GLUL", "ratio") else c)
    P = pd.read_csv(f"{data}/prism_cb839.csv").set_index("ModelID"); G = pd.read_csv(f"{data}/growth.csv").set_index("ModelID")
    d = (M.set_index("ModelID")[["OncotreeLineage", "OnboardedMedia"]]
         .rename(columns={"OncotreeLineage": "Lineage", "OnboardedMedia": "MediumID"})
         .join(idx).join(P).join(G, how="left").dropna(subset=["lfc", "salvage_index", "growth"]))
    d = d[d.groupby("Lineage")["lfc"].transform("size") >= H.MIN_LINES].copy()
    d["MediumID"] = d["MediumID"].fillna("missing"); d["growth_z"] = z(d["growth"])
    return d


def prism_idx_set(data):
    """Same as prism_set, from inputs extracted from DepMap 26Q3 / PRISM 24Q2 in the browser:
    idx.csv (salvage_index, GLUL, ratio already standardized across all expression models as in stageC_H2),
    model_subset.csv (ModelID, OncotreeLineage, OnboardedMedia), prism_cb839.csv, growth.csv (Amendment 1.1 rule)."""
    M = pd.read_csv(f"{data}/model_subset.csv"); M = M[M.OncotreeLineage != "Fibroblast"]
    idx = pd.read_csv(f"{data}/idx.csv").set_index("ModelID")
    P = pd.read_csv(f"{data}/prism_cb839.csv").set_index("ModelID"); G = pd.read_csv(f"{data}/growth.csv").set_index("ModelID")
    d = (M.set_index("ModelID")[["OncotreeLineage", "OnboardedMedia"]]
         .rename(columns={"OncotreeLineage": "Lineage", "OnboardedMedia": "MediumID"})
         .join(idx).join(P).join(G, how="left").dropna(subset=["lfc", "salvage_index", "growth"]))
    d = d[d.groupby("Lineage")["lfc"].transform("size") >= H.MIN_LINES].copy()
    d["MediumID"] = d["MediumID"].fillna("missing"); d["growth_z"] = z(d["growth"])
    return d


def fit(d, exposure):
    """Registered H2 form: per-lineage slopes (growth; medium within lineage if >1) pooled by DerSimonian-Laird."""
    per = []
    for lin, g in d.groupby("Lineage"):
        cats = ("MediumID",) if g.MediumID.nunique() > 1 else ()
        Xg = np.column_stack([g[exposure], g.growth_z] +
                             ([pd.get_dummies(g[list(cats)].astype(str), drop_first=True).astype(float).values] if cats else []))
        b, s, _, _ = H.ols(Xg, g.lfc.values); per.append((lin, len(g), b[1], s[1]))
    pl = pd.DataFrame(per, columns=["Lineage", "n", "beta", "se"])
    m, sm, tau2 = H.dersimonian_laird(pl.beta.values, pl.se.values)
    bp, sp, _, _ = H.ols(H.design(d, exposure), d["lfc"].values)
    sd = d["lfc"].std(ddof=1)
    r = {"exposure": exposure, "n": len(d), "lineages": d.Lineage.nunique(), "sd_outcome": sd,
         "pooled_beta": bp[1], "pooled_se": sp[1], "re_beta": m, "re_se": sm, "re_lo": m - 1.96 * sm, "re_hi": m + 1.96 * sm,
         "re_p": 2 * (1 - stats.norm.cdf(abs(m / sm))), "tau2": tau2,
         "std_slope": m / sd, "std_lo": (m - 1.96 * sm) / sd, "std_hi": (m + 1.96 * sm) / sd}
    for mg in (0.2, 0.3):
        dl = mg * sd
        r[f"tost_p_{mg}"] = max(1 - stats.norm.cdf((m + dl) / sm), 1 - stats.norm.cdf((dl - m) / sm))
    return r, pl


def screen(which, data, out):
    d = {"gdsc2": gdsc2_set, "prism": prism_set, "prism_idx": prism_idx_set}[which](data)
    which = "prism" if which == "prism_idx" else which
    print(f"[{which}] analysis set: {len(d)} lines, {d.Lineage.nunique()} lineages", flush=True)
    ri, _ = fit(d, "salvage_index")
    rb, rs = REF[which]
    ok = round(ri["re_beta"], 3) == rb and round(ri["re_se"], 3) == rs
    print(f"[{which}] reproduction check: index {ri['re_beta']:.4f} (SE {ri['re_se']:.4f}) vs published {rb} ({rs}) -> {'PASS' if ok else 'FAIL'}", flush=True)
    if not ok:
        sys.exit("Reproduction check failed; ratio result withheld as Amendment 1.10 requires.")
    rr, pl = fit(d, "ratio")
    rg, _ = fit(d, "GLUL")
    R = pd.DataFrame([ri, rr, rg]).set_index("exposure")
    R.to_csv(f"{out}/{which}_ratio_benchmark.csv"); pl.to_csv(f"{out}/{which}_ratio_per_lineage.csv", index=False)
    print(R.T.to_string())
    print(pl.to_string(index=False))


def precision(out):
    # Reported random-effects estimates in SD of response (manuscript, Results).
    rows = []
    for scr, b, se, n in [("PRISM", 0.05334564060996875 / SD_PRISM, 0.07593607732773355 / SD_PRISM, 358),
                          ("GDSC2", -0.03328084772115347, 0.12403683979671616 / 1.471097699300952, 303)]:
        for m in (0.1, 0.2, 0.3):
            cond = (m - abs(b)) / 1.645
            des = m / (1.645 + 1.2816)
            rows.append({"screen": scr, "n": n, "est_sd": b, "se_sd": se, "margin_sd": m,
                         "excluded_now": abs(b) + 1.645 * se < m,
                         "n_needed_conditional": n * (se / cond) ** 2 if cond > 0 else np.inf,
                         "n_needed_80pct_power_null": n * (se / des) ** 2})
    P = pd.DataFrame(rows); P.to_csv(f"{out}/exclusion_precision.csv", index=False); print(P.to_string(index=False))


if __name__ == "__main__":
    if sys.argv[1] == "precision":
        os.makedirs(sys.argv[2], exist_ok=True); precision(sys.argv[2])
    else:
        os.makedirs(sys.argv[3], exist_ok=True); screen(sys.argv[1], sys.argv[2], sys.argv[3])
