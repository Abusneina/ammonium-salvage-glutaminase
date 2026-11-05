"""Stage C: registered sensitivity analyses for H2, H3 and H5 (protocol v1.2 + Amendments 1-1.4).
python3 -I stageC_rest.py DATA_DIR CRISPR_CSV HALLMARK_GMT OUT_DIR
Same 358-line analysis set as H2 (CB-839 lines, lineage >=10 with CRISPR+RNA)."""
import sys, os, numpy as np, pandas as pd
from scipy import stats
sys.path.insert(0, os.path.dirname(__file__))
from stageC_H2 import PROD, SALV, MIN_LINES, gene_cols, z, ols, dersimonian_laird

def score(X, gc, genes): return X[[gc[g] for g in genes if g in gc]].mean(axis=1)

def gmt(path, name):
    for l in open(path):
        p = l.rstrip('\n').split('\t')
        if p[0] == name: return p[2:]

def fit_set(d, y, cols, target):
    """Pooled (lineage+growth+medium) and per-lineage RE estimate for term `target` among `cols`."""
    D = pd.get_dummies(d[["Lineage", "MediumID"]].astype(str), drop_first=True).astype(float).values
    X = np.column_stack([d[c].values for c in cols] + [d["growth_z"].values, D])
    b, se, df, _ = ols(X, d[y].values); k = cols.index(target)
    pooled = (b[1+k], se[1+k], 2*stats.t.sf(abs(b[1+k]/se[1+k]), df))
    per = []
    for lin, g in d.groupby("Lineage"):
        Dg = pd.get_dummies(g[["MediumID"]].astype(str), drop_first=True).astype(float).values if g.MediumID.nunique() > 1 else np.empty((len(g), 0))
        Xg = np.column_stack([g[c].values for c in cols] + [g["growth_z"].values, Dg])
        bb, ss, dd, _ = ols(Xg, g[y].values)
        if np.isfinite(ss[1+k]): per.append((bb[1+k], ss[1+k]))
    per = np.array(per); m, sm, t2 = dersimonian_laird(per[:, 0], per[:, 1])
    return dict(pooled_beta=pooled[0], pooled_se=pooled[1], pooled_p=pooled[2], re_beta=m, re_se=sm,
                re_lo=m-1.96*sm, re_hi=m+1.96*sm, re_p=2*stats.norm.sf(abs(m/sm)), tau2=t2, n=len(d), k_lineages=len(per))

def main(data, crispr, hm, out):
    os.makedirs(out, exist_ok=True)
    d = pd.read_csv(f"{data}/../out_H2/H2_analysis_set.csv", index_col=0)
    X = pd.read_csv(f"{data}/OmicsExpressionTPMLogp1HumanProteinCodingGenes.csv")
    X = X[X.IsDefaultEntryForModel == "Yes"].set_index("ModelID"); gc = gene_cols(X)   # scores computed and standardized over ALL models in the file, as registered
    S = lambda genes: z(score(X, gc, genes))
    ex = lambda gs: [g for g in SALV if g not in gs]
    full = pd.DataFrame({
        "si_primary": z(S(SALV) - S(PROD)),
        "si_noGLUD": z(S(ex(["GLUD1", "GLUD2"])) - S(PROD)),
        "si_noRH": z(S(ex(["RHBG", "RHCG"])) - S(PROD)),
    })
    # note: z(module) then difference then z(index) matches H2 script (z(salv) - z(prod), then z)
    ox = [g for g in gmt(hm, "HALLMARK_OXIDATIVE_PHOSPHORYLATION") if g in gc]
    hy = [g for g in gmt(hm, "HALLMARK_HYPOXIA") if g in gc]
    full["oxphos"] = S(ox); full["hypoxia"] = S(hy)
    full["acid"] = S(["LDHA", "SLC16A3", "SLC9A1", "SLC4A4"])
    full["si_x_acid"] = full.si_primary * full.acid
    d = d.drop(columns=[c for c in ["salvage_index"] if c in d.columns]).join(full, how="left")
    rows = []
    add = lambda name, r: rows.append(dict(analysis=name, **r))
    add("H2 primary (check)", fit_set(d, "lfc", ["si_primary"], "si_primary"))
    add("H2 sens: no GLUD1/GLUD2", fit_set(d, "lfc", ["si_noGLUD"], "si_noGLUD"))
    add("H2 sens: no RHBG/RHCG", fit_set(d, "lfc", ["si_noRH"], "si_noRH"))
    add(f"H2 sens: + Hallmark OXPHOS ({len(ox)} genes; NRF-1 set not applied)", fit_set(d, "lfc", ["si_primary", "oxphos"], "si_primary"))
    add("H5: index x acidification (adj. hypoxia)", fit_set(d, "lfc", ["si_primary", "acid", "si_x_acid", "hypoxia"], "si_x_acid"))
    G = pd.read_csv(crispr, usecols=lambda c: c == "Unnamed: 0" or c.split(" (")[0] in ["GLS", "GLUL", "GLUD1", "ATP6V0D1", "ATP6V1A", "RHBG", "RHCG", "SLC9A1"], index_col=0)
    gg = {c.split(" (")[0]: c for c in G.columns}
    for gname in ["GLS", "GLUL", "GLUD1", "ATP6V0D1", "ATP6V1A"]:
        dd = d.join(G[[gg[gname]]].rename(columns={gg[gname]: "dep"}), how="inner").dropna(subset=["dep"])
        add(f"H3: dependency {gname} ~ index", fit_set(dd, "dep", ["si_primary"], "si_primary"))
    for gname in ["RHBG", "RHCG", "SLC9A1"]:
        dd = d.join(G[[gg[gname]]].rename(columns={gg[gname]: "dep"}), how="inner").dropna(subset=["dep"])
        add(f"H5: dependency {gname} ~ acidification (adj. hypoxia)", fit_set(dd, "dep", ["acid", "hypoxia"], "acid"))
    R = pd.DataFrame(rows)
    R.to_csv(f"{out}/stageC_sensitivity_H3_H5.csv", index=False)
    pd.set_option("display.width", 250); pd.set_option("display.max_colwidth", 70)
    print(R[["analysis", "n", "k_lineages", "pooled_beta", "pooled_p", "re_beta", "re_lo", "re_hi", "re_p", "tau2"]].round(4).to_string(index=False))

if __name__ == "__main__":
    main(*sys.argv[1:5])
