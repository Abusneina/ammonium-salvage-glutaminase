"""Amendment 1.9: second glutaminase inhibitor (BPTES, GDSC1 ln IC50).

Same model as Amendment 1.7, with BPTES in place of CB-839 and GDSC1 in place of GDSC2.
Module membership, the index definition and the covariates are copied from the protocol
via stageC_H2; nothing here is tuned.

Usage:
    python3 -I bptes_gdsc1.py DTRACE_DATA GDSC1_XLSX OUT

DTRACE_DATA is the Goncalves et al. (Mol Syst Biol 2020) data folder, which supplies
genomic/rnaseq_voom.csv.gz, meta/ModelList_20191106.csv and
meta/GrowthRates_v1.3.0_20190222.csv. GDSC1_XLSX is GDSC1_fitted_dose_response_27Oct23.xlsx
from the public GDSC release of 27 October 2023.

Pre-specified in Amendment 1.9, before any response value was read: the primary analysis
uses ln(IC50) as reported for every analyzed line; a sensitivity analysis is restricted to
lines whose IC50 falls within the screened range; and if fewer than 20% of analyzed lines
have an IC50 within that range, the arm is reported as uninformative about the hypothesis
rather than as a null result.
"""
import os
import sys

import numpy as np
import pandas as pd
from scipy import stats

sys.path.insert(0, os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), "stageC"))
import stageC_H2 as H  # noqa: E402

DRUG_ID = 1425          # BPTES, screening site Sanger, target GLS
GATE = 0.20             # informativeness threshold fixed in Amendment 1.9

data, gdsc1_xlsx, out = sys.argv[1], sys.argv[2], sys.argv[3]
os.makedirs(out, exist_ok=True)
z = H.z

# ---- outcome -------------------------------------------------------------
print("reading GDSC1 ...", flush=True)
g1 = pd.read_excel(gdsc1_xlsx)
b = (g1[g1.DRUG_ID == DRUG_ID]
     .dropna(subset=["LN_IC50", "SANGER_MODEL_ID"])
     .drop_duplicates("SANGER_MODEL_ID"))
y = b.set_index("SANGER_MODEL_ID")["LN_IC50"].rename("lfc")
maxc = float(b.MAX_CONC.iloc[0])
print(f"  BPTES rows {len(y)} | MAX_CONC {maxc} uM", flush=True)

# ---- exposure, as in Amendment 1.7 --------------------------------------
print("reading voom matrix ...", flush=True)
X = pd.read_csv(f"{data}/genomic/rnaseq_voom.csv.gz", index_col=0)
prod = X.loc[[g for g in H.PROD if g in X.index]].mean()
salv = X.loc[[g for g in H.SALV if g in X.index]].mean()
idx = pd.DataFrame({"prodscore": prod, "salvscore": salv})
idx["salvage_index"] = z(z(idx.salvscore) - z(idx.prodscore))
idx["GLUL"] = z(X.loc["GLUL"])
idx["ratio"] = z(X.loc["GLS"] - X.loc["GLUL"])

M = pd.read_csv(f"{data}/meta/ModelList_20191106.csv", low_memory=False).set_index("model_id")
G = (pd.read_csv(f"{data}/meta/GrowthRates_v1.3.0_20190222.csv")
     .drop_duplicates("model_id").set_index("model_id"))

d = (M[["tissue"]].rename(columns={"tissue": "Lineage"})
     .join(idx).join(y).join(G["GROWTH_RATE"].rename("growth"))
     .dropna(subset=["lfc", "salvage_index", "growth", "Lineage"]))
d["MediumID"] = "na"
n0 = len(d)
d = d[d.groupby("Lineage")["lfc"].transform("size") >= H.MIN_LINES].copy()
d["growth_z"] = z(d["growth"])
d["within_range"] = d["lfc"] < np.log(maxc)
frac = d.within_range.mean()
print(f"  outcome+expression+growth {n0} | lineages >= {H.MIN_LINES}: {len(d)} "
      f"in {d.Lineage.nunique()} tissues", flush=True)
print(f"  informativeness gate: {d.within_range.sum()}/{len(d)} = {frac:.1%} within the screened "
      f"range (threshold {GATE:.0%}) -> "
      f"{'informative' if frac >= GATE else 'UNINFORMATIVE by the pre-specified rule'}", flush=True)


def run(dd, tag):
    print(f"  fitting: {tag} (n={len(dd)})", flush=True)
    sd = dd["lfc"].std(ddof=1)
    bb, se, _, _ = H.ols(H.design(dd, "salvage_index"), dd["lfc"].values)
    per = []
    for lin, g in dd.groupby("Lineage"):
        if len(g) < H.MIN_LINES:
            continue
        p, s, _, _ = H.ols(np.column_stack([g.salvage_index, g.growth_z]), g.lfc.values)
        per.append((lin, len(g), p[1], s[1]))
    pl = pd.DataFrame(per, columns=["Lineage", "n", "beta", "se"])
    m, sm, tau2 = H.dersimonian_laird(pl.beta.values, pl.se.values)
    p_re = 2 * (1 - stats.norm.cdf(abs(m / sm)))

    def rss(cols):
        Xa = np.column_stack(
            [dd[c].values for c in cols] + [dd["growth_z"].values]
            + [pd.get_dummies(dd[["Lineage", "MediumID"]].astype(str),
                              drop_first=True).astype(float).values])
        return H.ols(Xa, dd["lfc"].values)

    _, _, df1, r1 = rss(["GLUL", "salvage_index"])
    _, _, _, r0 = rss(["GLUL"])
    p_f = 1 - stats.f.cdf((r0 - r1) / (r1 / df1), 1, df1)
    gain = H.cv_r2(dd, ["salvage_index"]) - H.cv_r2(dd, ["GLUL"])
    boot = np.array([H.rng.choice(gain, len(gain)).mean() for _ in range(H.N_BOOT)])
    res = {"tag": tag, "n": len(dd), "lineages": int(dd.Lineage.nunique()),
           "frac_within_range": float(dd.within_range.mean()), "sd_outcome": sd,
           "pooled_beta": bb[1], "pooled_se": se[1], "re_beta": m, "re_se": sm,
           "re_lo": m - 1.96 * sm, "re_hi": m + 1.96 * sm, "re_p": p_re, "tau2": tau2,
           "std_slope": m / sd, "std_lo": (m - 1.96 * sm) / sd, "std_hi": (m + 1.96 * sm) / sd,
           "F_p_index_given_GLUL": p_f, "cv_gain_mean": gain.mean(),
           "cv_gain_lo": np.percentile(boot, 2.5), "cv_gain_hi": np.percentile(boot, 97.5)}
    for mg in (0.2, 0.3):
        dlt = mg * sd
        res[f"tost_p_{mg}"] = max(1 - stats.norm.cdf((m + dlt) / sm),
                                  1 - stats.norm.cdf((dlt - m) / sm))
    return res, pl


r_prim, pl_prim = run(d, "primary (all analyzed lines)")
dw = d[d.within_range].copy()
dw = dw[dw.groupby("Lineage")["lfc"].transform("size") >= H.MIN_LINES].copy()
r_in = run(dw, "sensitivity: IC50 within screened range")[0] if len(dw) >= 30 and dw.Lineage.nunique() >= 2 \
    else {"tag": "sensitivity: IC50 within screened range", "n": len(dw),
          "note": "too few lines in lineages of >= 10 to fit"}
r_nh = run(d[d.Lineage != "Haematopoietic and Lymphoid"].copy(), "sensitivity: no haematopoietic")[0]

R = pd.DataFrame([r_prim, r_in, r_nh]).T
R.to_csv(f"{out}/bptes_gdsc1_results.csv", header=False)
pl_prim.to_csv(f"{out}/bptes_per_lineage.csv", index=False)
d.to_csv(f"{out}/bptes_analysis_set.csv")
print(R.to_string())
print(pl_prim.to_string(index=False))
