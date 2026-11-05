"""python3 -I stageA_match.py DISC_DIR VAL_DIR OUT_JSON
Operational recovery criteria, fixed before any validation result was read (logged in the Stage A record):
  meta-program recovered : best validation meta-program shares >=10 of 50 genes (Gavish threshold), hypergeometric p < 0.001
  state recovered        : best validation state shares >=10 of its top-50 signature genes, hypergeometric p < 0.001,
                           and that validation state has >=5 samples with >=10 cells and no sample above 50% of its cells
"""
import sys, json, pickle, numpy as np, pandas as pd
from scipy.stats import hypergeom, spearmanr
D, V, out = sys.argv[1:4]
def hg(k, n1, n2, N): return float(hypergeom.sf(k - 1, N, n1, n2))
def genes(d): return set(pd.read_csv(f"{d}/module_scores.csv", nrows=1).columns)  # placeholder, replaced below
dm = pickle.load(open(f"{D}/nmf_mps.pkl", "rb"))["mps"]; vm = pickle.load(open(f"{V}/nmf_mps.pkl", "rb"))["mps"]
N = 15000
res = {"meta_programs": [], "states": []}
for i, m in enumerate(dm, 1):
    ov = [len(set(m["genes"]) & set(v["genes"])) for v in vm] or [0]
    j = int(np.argmax(ov)); res["meta_programs"].append(dict(disc_mp=i, n_tumors=m["n_tumors"], best_val_mp=j + 1, overlap=ov[j], p=hg(ov[j], 50, 50, N), recovered=bool(ov[j] >= 10 and hg(ov[j], 50, 50, N) < 1e-3)))
ds = json.load(open(f"{D}/state_signatures.json")); vs = json.load(open(f"{V}/state_signatures.json"))
dp = pd.read_csv(f"{D}/state_profiles.csv").set_index("state"); vp = pd.read_csv(f"{V}/state_profiles.csv").set_index("state")
for s, sig in ds.items():
    ov = {t: len(set(sig) & set(g)) for t, g in vs.items()}
    t = max(ov, key=ov.get); ok_val = (vp.loc[int(t), "n_samples_ge10"] >= 5) and (vp.loc[int(t), "top_sample_frac"] <= 0.5)
    p = hg(ov[t], 50, 50, N)
    res["states"].append(dict(disc_state=int(s), disc_n=int(dp.loc[int(s), "n"]), disc_index=float(dp.loc[int(s), "index"]), best_val_state=int(t), overlap=ov[t], p=p,
                              val_index=float(vp.loc[int(t), "index"]), val_nonpatient_specific=bool(ok_val), recovered=bool(ov[t] >= 10 and p < 1e-3 and ok_val)))
st = pd.DataFrame(res["states"]); rec = st[st.recovered]
res["summary"] = dict(n_disc_mps=len(dm), n_mps_recovered=int(sum(x["recovered"] for x in res["meta_programs"])),
                      n_disc_states=len(st), n_states_recovered=int(len(rec)),
                      index_rank_corr_recovered=(float(spearmanr(rec.disc_index, rec.val_index)[0]) if len(rec) >= 4 else None))
json.dump(res, open(out, "w"), indent=1); print(json.dumps(res["summary"]))
