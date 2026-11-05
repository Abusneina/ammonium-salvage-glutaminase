"""Stage B single-cell index and H2 sensitivity (Amendment 1.8). Run from the project folder."""
import numpy as np, pandas as pd
from scipy.stats import spearmanr
from scipy import stats
OUT = "stageB"
PROD = ["GLS", "GLS2", "GOT2", "SLC1A5", "SLC38A1", "SLC38A2"]; SALV = ["GLUL", "GLUD1", "GLUD2", "CPS1", "RHBG", "RHCG", "SLC4A11"]
sc = pd.read_pickle(f"{OUT}/sc.pkl")
pg = [g for g in PROD if g in sc.index]; sg = [g for g in SALV if g in sc.index]
print("production genes present:", pg, "| salvage genes present:", sg)
z = lambda x: (x - x.mean()) / x.std(ddof=1)
prod = sc.loc[pg].mean(0); salv = sc.loc[sg].mean(0)
idx = z(z(salv) - z(prod) if False else z(salv)) - z(prod)
cells = pd.DataFrame({"idx": z(salv) - z(prod)})
cells["line"] = [c.split("|")[0] for c in sc.columns]
L = cells.groupby("line").idx.agg(["mean", "size"]).rename(columns={"mean": "sc_index", "size": "n_cells"})
L["stripped"] = L.index.str.rsplit("_", n=1).str[0]; L["tissue"] = L.index.str.rsplit("_", n=1).str[1]
M = pd.read_csv("real/Model.csv")[["ModelID", "StrippedCellLineName"]]
L = L.reset_index().merge(M, left_on="stripped", right_on="StrippedCellLineName", how="left")
print("lines matched to DepMap:", int(L.ModelID.notna().sum()), "of", len(L))
# bulk index for every line in the 26Q3 data (as in Stage C)
X = pd.read_csv("real/OmicsExpressionTPMLogp1HumanProteinCodingGenes.csv")
X = X[X.IsDefaultEntryForModel == "Yes"].set_index("ModelID")
gc = {c.split(" (")[0]: c for c in X.columns if " (" in c}
bp = X[[gc[g] for g in PROD if g in gc]].mean(axis=1); bs = X[[gc[g] for g in SALV if g in gc]].mean(axis=1)
bulk = (z(bs) - z(bp)).rename("bulk_index")
L = L.merge(bulk, left_on="ModelID", right_index=True, how="left")
ok = L.dropna(subset=["bulk_index"])
r, p = spearmanr(ok.sc_index, ok.bulk_index)
print(f"Spearman single-cell vs bulk index, {len(ok)} lines: rho={r:.3f}")
res = [("all", len(ok), r)]
for t, g in ok.groupby("tissue"):
    if len(g) >= 5: res.append((t, len(g), spearmanr(g.sc_index, g.bulk_index)[0]))
pd.DataFrame(res, columns=["group", "n_lines", "spearman"]).to_csv(f"{OUT}/stageB_index_correlation.csv", index=False)
L.to_csv(f"{OUT}/stageB_line_index.csv", index=False)
# H2 sensitivity: same lines, same covariates
H = pd.read_csv("out_H2/H2_analysis_set.csv").set_index("ModelID")
S = H.join(L.set_index("ModelID")[["sc_index", "bulk_index"]].rename(columns={"bulk_index": "bulk26"}), how="inner").dropna(subset=["sc_index"])
print("PRISM analysis lines with single-cell data:", len(S), S.Lineage.value_counts().to_dict())
def fit(S, col):
    d = S.copy(); d["x"] = (d[col] - d[col].mean()) / d[col].std(ddof=1)
    D = pd.get_dummies(d[["Lineage", "MediumID"]].astype(str), drop_first=True).astype(float)
    Xm = np.column_stack([np.ones(len(d)), d.x, d.growth_z, D.values]); y = d.lfc.values
    b, *_ = np.linalg.lstsq(Xm, y, rcond=None); r_ = y - Xm @ b; df = len(y) - np.linalg.matrix_rank(Xm)
    s2 = r_ @ r_ / df; cov = s2 * np.linalg.pinv(Xm.T @ Xm); se = np.sqrt(cov[1, 1])
    t_ = stats.t.ppf(0.975, df)
    return b[1], se, b[1] - t_ * se, b[1] + t_ * se, 2 * (1 - stats.t.cdf(abs(b[1] / se), df)), len(y)
rows = []
for name, col in [("single-cell index", "sc_index"), ("bulk index, same lines", "salvage_index")]:
    b, se, lo, hi, pv, n = fit(S, col); rows.append(dict(exposure=name, n=n, slope=b, se=se, ci_low=lo, ci_high=hi, p=pv))
R = pd.DataFrame(rows); R.to_csv(f"{OUT}/stageB_H2_sensitivity.csv", index=False); print(R.to_string(index=False))
