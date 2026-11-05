"""Amendment 1.7: replication of H2 in GDSC2 (CB-839 ln IC50). Usage: python3 gdsc_replication.py DTRACE_DATA OUT"""
import sys, os, numpy as np, pandas as pd
sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
import stageC_H2 as H
from scipy import stats
data, out = sys.argv[1], sys.argv[2]; os.makedirs(out, exist_ok=True)
D = pd.read_csv(f"{data}/drug/DrugResponse_IC50_v1.5.1_20191108.csv.gz", index_col=[0, 1, 2])
y = D.loc[(1964, "CB-839", "GDSC2")].dropna().rename("lfc")
X = pd.read_csv(f"{data}/genomic/rnaseq_voom.csv.gz", index_col=0)
z = H.z
prod = X.loc[[g for g in H.PROD if g in X.index]].mean(); salv = X.loc[[g for g in H.SALV if g in X.index]].mean()
idx = pd.DataFrame({"prodscore": prod, "salvscore": salv})
idx["salvage_index"] = z(z(idx.salvscore) - z(idx.prodscore))
idx["GLUL"] = z(X.loc["GLUL"]); idx["ratio"] = z(X.loc["GLS"] - X.loc["GLUL"])
M = pd.read_csv(f"{data}/meta/ModelList_20191106.csv", low_memory=False).set_index("model_id")
G = pd.read_csv(f"{data}/meta/GrowthRates_v1.3.0_20190222.csv").drop_duplicates("model_id").set_index("model_id")
d = M[["tissue"]].rename(columns={"tissue": "Lineage"}).join(idx).join(y).join(G["GROWTH_RATE"].rename("growth")).dropna(subset=["lfc", "salvage_index", "growth", "Lineage"])
d["MediumID"] = "na"
n0 = len(d)
d = d[d.groupby("Lineage")["lfc"].transform("size") >= H.MIN_LINES]
d["growth_z"] = z(d["growth"])
prism = pd.read_csv("out_H2/H2_analysis_set.csv").ModelID
bro = M.loc[d.index, "BROAD_ID"].dropna()
print("models with outcome+expression+growth:", n0, "| in lineages >=10:", len(d), "| lineages:", d.Lineage.nunique(), "| overlap with PRISM set (BROAD_ID):", len(set(bro) & set(prism)))

def run(d, tag):
    sd = d["lfc"].std(ddof=1)
    b, se, df, _ = H.ols(H.design(d, "salvage_index"), d["lfc"].values)
    per = []
    for lin, g in d.groupby("Lineage"):
        Xg = np.column_stack([g.salvage_index, g.growth_z]); bb, ss, dd, _ = H.ols(Xg, g.lfc.values); per.append((lin, len(g), bb[1], ss[1]))
    pl = pd.DataFrame(per, columns=["Lineage", "n", "beta", "se"]); m, sm, tau2 = H.dersimonian_laird(pl.beta.values, pl.se.values)
    p_re = 2 * (1 - stats.norm.cdf(abs(m / sm)))
    def rss(cols):
        Xa = np.column_stack([d[c].values for c in cols] + [d["growth_z"].values] + [pd.get_dummies(d[["Lineage"]].astype(str), drop_first=True).astype(float).values])
        return H.ols(Xa, d["lfc"].values)
    _, _, df1, r1 = rss(["GLUL", "salvage_index"]); _, _, df0, r0 = rss(["GLUL"])
    F = (r0 - r1) / (r1 / df1); p_f = 1 - stats.f.cdf(F, 1, df1)
    gain = H.cv_r2(d, ["salvage_index"]) - H.cv_r2(d, ["GLUL"]); boot = np.array([H.rng.choice(gain, len(gain)).mean() for _ in range(H.N_BOOT)])
    res = {"tag": tag, "n": len(d), "lineages": d.Lineage.nunique(), "sd_outcome": sd, "pooled_beta": b[1], "pooled_se": se[1],
           "re_beta": m, "re_se": sm, "re_lo": m - 1.96 * sm, "re_hi": m + 1.96 * sm, "re_p": p_re, "tau2": tau2,
           "std_slope": m / sd, "std_lo": (m - 1.96 * sm) / sd, "std_hi": (m + 1.96 * sm) / sd, "F_p_index_given_GLUL": p_f,
           "cv_gain_mean": gain.mean(), "cv_gain_lo": np.percentile(boot, 2.5), "cv_gain_hi": np.percentile(boot, 97.5)}
    for mg in (0.2, 0.3):
        dlt = mg * sd; res[f"tost_p_{mg}"] = max(1 - stats.norm.cdf((m + dlt) / sm), 1 - stats.norm.cdf((dlt - m) / sm))
    return res, pl
r1, pl = run(d, "primary")
r2, pl2 = run(d[d.Lineage != "Haematopoietic and Lymphoid"].copy(), "no haematopoietic")
pd.DataFrame([r1, r2]).T.to_csv(f"{out}/gdsc_replication_results.csv", header=False)
pl.to_csv(f"{out}/gdsc_per_lineage.csv", index=False); d.to_csv(f"{out}/gdsc_analysis_set.csv")
print(pd.DataFrame([r1, r2]).T.to_string()); print(pl.to_string(index=False))
