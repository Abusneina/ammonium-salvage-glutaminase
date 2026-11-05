"""Stage E (secondary): TCGA clinical association, as registered with Amendment 1.3.
python3 -I stageE.py EB_TSV CDR_XLSX PURITY_TXT OUT_DIR"""
import sys, os, re, numpy as np, pandas as pd, warnings
from scipy import stats
from lifelines import CoxPHFitter
warnings.filterwarnings("ignore")
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from stageC_H2 import PROD, SALV, dersimonian_laird
SEXSPEC = {"OV", "UCEC", "UCS", "CESC", "PRAD", "TGCT"}
THR_COV, THR_EPV = 0.80, 10

def main(eb, cdr, pur, out):
    os.makedirs(out, exist_ok=True)
    # ---- expression: module genes only ----
    need = set(PROD + SALV); rows = {}
    with open(eb) as f:
        hdr = f.readline().rstrip("\n").split("\t"); samples = [s.strip('"') for s in hdr[1:]]
        for l in f:
            k = l[:l.index("\t")].strip('"').split("|")[0]
            if k in need: rows[k] = np.array([np.nan if v in ("NA","") else v for v in l.rstrip("\n").split("\t")[1:]], float)
    E = pd.DataFrame(rows, index=samples)
    E = np.log2(E.clip(lower=0) + 1)
    st = E.index.str.slice(13, 15)                       # sample type code
    E["patient"] = E.index.str.slice(0, 12); E["stype"] = st
    # one expression sample per patient: primary (-01); -06 only if no primary (SKCM)
    E["pri"] = E.stype.map({"01": 0, "06": 1}); E = E.dropna(subset=["pri"]).sort_values(["patient", "pri"])
    E = E.drop_duplicates("patient")
    # ---- purity ----
    P = pd.read_csv(pur, sep="\t"); P = P[(P["call status"] == "called") & P.purity.notna()].copy()
    P["patient"] = P["array"].str.slice(0, 12); P["stype"] = P["array"].str.slice(13, 15)
    P["pri"] = P.stype.map({"01": 0, "06": 1}); P = P.dropna(subset=["pri"]).sort_values(["patient", "pri"]).drop_duplicates("patient")
    # ---- clinical ----
    C = pd.read_excel(cdr, sheet_name="TCGA-CDR").rename(columns={"bcr_patient_barcode": "patient"})
    stage = C.ajcc_pathologic_tumor_stage.astype(str).str.extract(r"Stage (IV|III|II|I)(?![A-Za-z]*[IV])")[0]
    C["stage"] = stage.map({"I": 1, "II": 2, "III": 3, "IV": 4})
    C["grade"] = C.histological_grade.map({"G1": 1, "G2": 2, "G3": 3, "G4": 4, "Low Grade": 1, "High Grade": 2})
    C["male"] = (C.gender == "MALE").astype(float)
    C["age"] = pd.to_numeric(C.age_at_initial_pathologic_diagnosis, errors="coerce")
    D = C.merge(E[["patient"] + list(need)], on="patient").merge(P[["patient", "purity"]], on="patient", how="left")
    res, chosen = [], []
    for t, g in D.groupby("type"):
        g = g.copy(); n0 = len(g)
        # index scored per type: standardize modules within type, then the difference, then the index
        z = lambda x: (x - x.mean()) / x.std(ddof=1)
        g["index"] = z(z(g[[c for c in SALV]].mean(axis=1)) - z(g[[c for c in PROD]].mean(axis=1)))
        covs = ["age", "purity"] + ([] if t in SEXSPEC else ["male"])
        # stage/grade rule uses patients with expression and purity available (analysis frame)
        fr = g.dropna(subset=["purity"])
        for c in ["stage", "grade"]:
            if len(fr) and fr[c].notna().mean() >= THR_COV: covs.append(c)
        cc = fr.dropna(subset=covs + ["index"]); k = len(covs) + 1   # covariates incl. index
        ep = None
        for e in ["OS", "PFI"]:
            d_ = cc.dropna(subset=[e, e + ".time"]); d_ = d_[d_[e + ".time"] > 0]
            if d_[e].sum() >= THR_EPV * len(covs) and ep is None: ep = (e, d_)
        status = dict(type=t, n_patients=n0, n_complete=len(cc), covariates="+".join(covs))
        if ep is None:
            status.update(included=False); res.append(status); continue
        e, d_ = ep
        X = d_[covs + ["index"]].copy()
        for c in X.columns: X[c] = (X[c] - X[c].mean()) / X[c].std(ddof=1) if c in ("age", "purity") else X[c]
        X["T"] = d_[e + ".time"].values; X["E"] = d_[e].values
        try:
            m = CoxPHFitter().fit(X, "T", "E"); b = m.params_["index"]; se = m.standard_errors_["index"]
            status.update(included=True, endpoint=e, events=int(d_[e].sum()), logHR=b, se=se, HR=np.exp(b), p=m.summary.loc["index", "p"])
        except Exception as ex:
            status.update(included=False, error=str(ex)[:80])
        res.append(status)
    R = pd.DataFrame(res); R.to_csv(f"{out}/stageE_per_type.csv", index=False)
    inc = R[R.included == True]
    m, sm, t2 = dersimonian_laird(inc.logHR.values, inc.se.values)
    p = 2 * stats.norm.sf(abs(m / sm))
    # heterogeneity
    w = 1 / inc.se**2; Q = float((w * (inc.logHR - (w * inc.logHR).sum() / w.sum())**2).sum()); I2 = max(0, (Q - (len(inc) - 1)) / Q) if Q > 0 else 0
    P_ = pd.DataFrame([dict(k_types=len(inc), pooled_logHR=m, se=sm, HR=np.exp(m), HR_lo=np.exp(m - 1.96 * sm), HR_hi=np.exp(m + 1.96 * sm), p=p, tau2=t2, I2=I2)])
    P_.to_csv(f"{out}/stageE_pooled.csv", index=False)
    pd.set_option("display.width", 220)
    print("included:", sorted(inc.type), "\nexcluded:", sorted(R[R.included != True].type))
    print(inc[["type", "endpoint", "n_complete", "events", "covariates", "HR", "p"]].round(3).to_string(index=False))
    print(P_.round(4).to_string(index=False))

if __name__ == "__main__":
    main(*sys.argv[1:5])
