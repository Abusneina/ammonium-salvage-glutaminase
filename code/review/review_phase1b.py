"""Reviewer-requested analyses, part b (post hoc):
(f) genotype: correlation of index with KEAP1/NFE2L2, STK11, KRAS status and H2 adjusted for them (Sanger WES, mapped to DepMap IDs);
(g) GDSC2 replication excluding lines shared with PRISM; GLUL-alone test in PRISM and GDSC2;
(h) benchmark effect: CB-839 response of KEAP1/NFE2L2-mutant vs wild-type lines, in SD of response.
Usage: python3 review_phase1b.py DTRACE_DATA out_review
"""
import sys, os, numpy as np, pandas as pd
from scipy import stats
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from review_phase1 import ols, pool
dt, out = sys.argv[1], sys.argv[2]
z = lambda x: (x - x.mean()) / x.std(ddof=1)
W = pd.read_csv(f"{dt}/genomic/WES_variants.csv.gz")
M = pd.read_csv(f"{dt}/meta/ModelList_20191106.csv", low_memory=False)
seq = set(W.model_id)
lof = {"missense", "nonsense", "frameshift", "ess_splice", "inframe"}
def mut(gene, aa_prefix=None):
    w = W[(W.Gene == gene) & W.Classification.isin(lof)]
    if aa_prefix: w = w[w.AA.str.match(aa_prefix, na=False)]
    return set(w.model_id)
kras = mut("KRAS", r"p\.(G12|G13|Q61)")
nrf = mut("KEAP1") | mut("NFE2L2"); stk = mut("STK11")
G = pd.DataFrame(index=sorted(seq)); G["KEAP1_NFE2L2"] = G.index.isin(nrf).astype(float); G["STK11"] = G.index.isin(stk).astype(float); G["KRAS"] = G.index.isin(kras).astype(float)
G = G.join(M.set_index("model_id")["BROAD_ID"])

# ---- PRISM
P = pd.read_csv("out_H2/H2_analysis_set.csv").set_index("ModelID")
Pg = P.join(G.dropna(subset=["BROAD_ID"]).set_index("BROAD_ID"), how="inner")
print(f"PRISM lines with Sanger WES: {len(Pg)} of {len(P)}; mutant counts:", Pg[["KEAP1_NFE2L2","STK11","KRAS"]].sum().to_dict())
rows = []
for gcol in ["KEAP1_NFE2L2", "STK11", "KRAS"]:
    r = stats.spearmanr(Pg.salvage_index, Pg[gcol]); mt = Pg[Pg[gcol] == 1].salvage_index; wt = Pg[Pg[gcol] == 0].salvage_index
    rows.append(dict(genotype=gcol, n_mut=len(mt), index_mut=mt.mean(), index_wt=wt.mean(), rho=r[0], p_mw=stats.mannwhitneyu(mt, wt).pvalue if len(mt) > 1 else np.nan))
pd.DataFrame(rows).to_csv(f"{out}/f_index_vs_genotype.csv", index=False); print(pd.DataFrame(rows).round(3).to_string(index=False))

def h2(d, expo, covs=(), yname="lfc", medium=True):
    per = []
    for lin, g in d.groupby("Lineage"):
        if len(g) < 10: continue
        cols = [g[expo].values, g.growth_z.values] + [g[c].values for c in covs if g[c].std() > 0]
        if medium and g.MediumID.nunique() > 1: cols.append(pd.get_dummies(g.MediumID.astype(str), drop_first=True).astype(float).values)
        b, s = ols(np.column_stack(cols), g[yname].values); per.append((lin, len(g), b[1], s[1]))
    pl = pd.DataFrame(per, columns=["Lineage", "n", "beta", "se"])
    return pool(pl.beta.values, pl.se.values, "DL"), pool(pl.beta.values, pl.se.values, "REML", True), int(pl.n.sum()), len(pl)
res = []
def add(label, d, expo="salvage_index", covs=(), medium=True, sd=None):
    a, b, n, k = h2(d, expo, covs, medium=medium); s = sd or d.lfc.std(ddof=1)
    res.append(dict(analysis=label, n=n, lineages=k, beta=a["beta"], lo=a["lo"], hi=a["hi"], p=a["p"], reml_hk_beta=b["beta"], reml_hk_lo=b["lo"], reml_hk_hi=b["hi"], reml_hk_p=b["p"],
                    std_beta=a["beta"] / s, std_lo=a["lo"] / s, std_hi=a["hi"] / s, I2=a["I2"]))
add("PRISM, lines with WES, unadjusted", Pg)
add("PRISM, lines with WES, adjusted for KEAP1/NFE2L2, STK11, KRAS", Pg, covs=("KEAP1_NFE2L2", "STK11", "KRAS"))
add("PRISM, GLUL alone (all lines)", P, expo="GLUL")
add("PRISM, GLUL alone, adjusted for genotype (WES lines)", Pg, expo="GLUL", covs=("KEAP1_NFE2L2", "STK11", "KRAS"))
# lung only, genotype-adjusted OLS
L = Pg[Pg.Lineage == "Lung"]
if len(L) >= 15:
    Xl = np.column_stack([L.salvage_index, L.growth_z, L.KEAP1_NFE2L2, L.STK11, L.KRAS]); b, s = ols(Xl, L.lfc.values)
    print(f"Lung (n={len(L)}): index slope adjusted for genotype {b[1]:.3f} (SE {s[1]:.3f}); KEAP1/NFE2L2 coef {b[3]:.3f} (SE {s[3]:.3f})")
# (h) benchmark: KEAP1/NFE2L2 effect on CB-839 response in SD units, within lineage (lung) and pooled with lineage dummies
sdP = P.lfc.std(ddof=1)
D = pd.get_dummies(Pg.Lineage.astype(str), drop_first=True).astype(float).values
b, s = ols(np.column_stack([Pg.KEAP1_NFE2L2, Pg.growth_z, D]), Pg.lfc.values)
bench = [dict(effect="KEAP1/NFE2L2 mutant vs wild type, lineage-adjusted (PRISM)", n_mut=int(Pg.KEAP1_NFE2L2.sum()), beta=b[1], se=s[1], std=b[1] / sdP, std_lo=(b[1] - 1.96 * s[1]) / sdP, std_hi=(b[1] + 1.96 * s[1]) / sdP)]
if len(L) >= 15:
    b, s = ols(np.column_stack([L.KEAP1_NFE2L2, L.growth_z]), L.lfc.values)
    bench.append(dict(effect="KEAP1/NFE2L2 mutant vs wild type, lung only (PRISM)", n_mut=int(L.KEAP1_NFE2L2.sum()), beta=b[1], se=s[1], std=b[1] / sdP, std_lo=(b[1] - 1.96 * s[1]) / sdP, std_hi=(b[1] + 1.96 * s[1]) / sdP))
pd.DataFrame(bench).to_csv(f"{out}/h_benchmark_keap1.csv", index=False); print(pd.DataFrame(bench).round(3).to_string(index=False))

# ---- GDSC2
Gd = pd.read_csv("repl/gdsc_analysis_set.csv").set_index("model_id")
prism_ids = set(P.index); br = M.set_index("model_id").BROAD_ID
shared = Gd.index[br.reindex(Gd.index).isin(prism_ids).values]
sdG = Gd.lfc.std(ddof=1)
add("GDSC2, all lines (check)", Gd, medium=False, sd=sdG)
add("GDSC2, excluding lines shared with PRISM", Gd.drop(shared), medium=False, sd=sdG)
add("GDSC2, GLUL alone", Gd, expo="GLUL", medium=False, sd=sdG)
Gg = Gd.join(G[["KEAP1_NFE2L2", "STK11", "KRAS"]], how="inner")
add("GDSC2, adjusted for KEAP1/NFE2L2, STK11, KRAS", Gg, covs=("KEAP1_NFE2L2", "STK11", "KRAS"), medium=False, sd=sdG)
print(f"GDSC2 shared with PRISM: {len(shared)}; GDSC2 with WES: {len(Gg)}")
R = pd.DataFrame(res); R.to_csv(f"{out}/fg_genotype_overlap_glul.csv", index=False)
print(R.round(3).to_string(index=False))
