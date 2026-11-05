"""python3 -I stageA_discover.py STUDY OUTDIR [SUBSAMPLE]  — discovery run: scores, per-tumor NMF meta-programs, stability grid."""
import sys, json, pickle, time, numpy as np, pandas as pd, scipy.sparse as sp, scanpy as sc, igraph, leidenalg, harmonypy, itertools
from sklearn.metrics import adjusted_rand_score as ARI
sys.path.insert(0, "/home/claude/v12/stageA")
from stageA_core import *
STUDY = {"pal": (["pal_g1","pal_g2","pal_g3","pal_g4","pal_g5"], False), "hwang": (["hwang_g1","hwang_g2","hwang_g3"], True),
         "chan": (["chan"], False), "bassez": (["bassez"], False), "steele": (["steele"], False), "xing": (["xing"], False)}
study, out = sys.argv[1], sys.argv[2]; sub = int(sys.argv[3]) if len(sys.argv) > 3 else 0
import os; os.makedirs(out, exist_ok=True)
t0 = time.time(); log = lambda *m: print(f"[{time.time()-t0:6.0f}s]", *m, flush=True)
pre, normalized = STUDY[study]
a = load(pre, normalized)
if sub: a = a[rng.choice(a.n_obs, sub, replace=False)].copy()
mtg = int(a.obs["n_mt_genes"].iloc[0])
q = ((a.obs.mt_frac <= 0.2) & (a.obs.n_genes >= 200)) if (mtg and not normalized) else (a.obs.n_genes >= 200)
log("cells", a.n_obs, "fail QC", int((~q).sum()), "MT genes", mtg)
a = a if q.all() else a[q.values].copy()
cnt = a.obs.groupby("sample").size(); _ok = a.obs["sample"].isin(cnt[cnt >= 30].index); a = a if _ok.all() else a[_ok.values].copy()
log("after sample rule", a.n_obs, a.obs["sample"].nunique())
S, ng = module_scores(a); S.to_csv(f"{out}/module_scores.csv"); json.dump(ng, open(f"{out}/module_genes_found.json", "w"))
log("module genes found", ng)

# ---- per-tumor NMF -> meta-programs
if os.path.exists(f"{out}/nmf_mps.pkl"):
    _r = pickle.load(open(f"{out}/nmf_mps.pkl", "rb")); progs, mps, st = _r["progs"], _r["mps"], _r["stats"]; log("NMF loaded from checkpoint", st)
else:
    progs = tumor_nmf(a); mps, st = meta_programs(progs)
    log("NMF programs", st, "meta-programs", len(mps))
    pickle.dump(dict(progs=progs, mps=mps, stats=st), open(f"{out}/nmf_mps.pkl", "wb"))
# MP scores per cell and relation to module scores (within-sample centered)
rows = []
G = a.var_names
for i, m in enumerate(mps):
    idx = [G.get_loc(g) for g in m["genes"] if g in G]
    sc_ = np.asarray(a.X[:, idx].mean(1)).ravel()
    df = pd.DataFrame({"s": sc_, "sample": a.obs["sample"].values, **{k: S[k].values for k in ["index", "prod", "salv", "lyso", "acid"]}})
    c = df.groupby("sample").transform(lambda x: x - x.mean())
    r = {k: float(np.corrcoef(c["s"], c[k])[0, 1]) for k in ["index", "prod", "salv", "lyso", "acid"]}
    rows.append(dict(mp=i + 1, n_tumors=m["n_tumors"], top10=",".join(m["genes"][:10]), **{"within_r_" + k: v for k, v in r.items()}))
pd.DataFrame(rows).to_csv(f"{out}/mp_summary.csv", index=False)
log("MP summary written")

# ---- stability grid with Harmony
sc.pp.highly_variable_genes(a, flavor="seurat", n_top_genes=3000, batch_key="sample", subset=False)
hv = a.var.sort_values(["highly_variable_nbatches", "dispersions_norm"], ascending=False)
import gc
labels = pickle.load(open(f"{out}/grid_ckpt.pkl", "rb")) if os.path.exists(f"{out}/grid_ckpt.pkl") else {}
def graph(conn):
    c = sp.triu(conn, 1).tocoo(); g = igraph.Graph(n=conn.shape[0], edges=list(zip(c.row.tolist(), c.col.tolist())), directed=False)
    g.es["weight"] = c.data.tolist(); return g
for nh in (1000, 2000, 3000):
    if all((nh, npc_, al, r_) in labels for npc_ in (25, 30) for al in ("louvain", "refined", "leiden") for r_ in (0.5, 0.8, 1.2)):
        log("grid block", nh, "from checkpoint"); continue
    cols = [a.var_names.get_loc(x) for x in hv.index[:nh]]
    Xd = np.empty((a.n_obs, nh), np.float32)
    for s0 in range(0, a.n_obs, 5000): Xd[s0:s0 + 5000] = a.X[s0:s0 + 5000][:, cols].toarray()
    mu = Xd.mean(0); sd = Xd.std(0) + 1e-6
    Xd -= mu; Xd /= sd; np.clip(Xd, -10, 10, out=Xd)
    from sklearn.utils.extmath import randomized_svd
    U, Sg, _ = randomized_svd(Xd, 30, n_iter=4, random_state=0); del Xd
    b = ad.AnnData(np.zeros((a.n_obs, 1), np.float32), obs=a.obs[["sample"]].copy()); b.obsm["X_pca"] = (U * Sg).astype(np.float32); del U; gc.collect()
    for npc in (25, 30):
        H = harmonypy.run_harmony(b.obsm["X_pca"][:, :npc], b.obs, "sample", verbose=False).Z_corr.T
        H = np.asarray(H); H = H if H.shape[0] == b.n_obs else H.T; b.obsm["X_h"] = H; sc.pp.neighbors(b, use_rep="X_h", n_neighbors=15, random_state=0)
        g = graph(b.obsp["connectivities"]); w = g.es["weight"]
        for res in (0.5, 0.8, 1.2):
            lv = g.community_multilevel(weights=w, resolution=res).membership
            labels[(nh, npc, "louvain", res)] = lv
            labels[(nh, npc, "refined", res)] = leidenalg.find_partition(g, leidenalg.RBConfigurationVertexPartition, weights=w, resolution_parameter=res, initial_membership=lv, n_iterations=1, seed=0).membership
            labels[(nh, npc, "leiden", res)] = leidenalg.find_partition(g, leidenalg.RBConfigurationVertexPartition, weights=w, resolution_parameter=res, n_iterations=2, seed=0).membership
        log("PROGRESS grid", len(labels), "/54")
    pickle.dump(labels, open(f"{out}/grid_ckpt.pkl", "wb")); del b, g; gc.collect()
L = pd.DataFrame({"|".join(map(str, k)): v for k, v in labels.items()}, index=a.obs_names)
L.to_csv(f"{out}/grid_labels.csv.gz")
keys = list(L.columns); n = len(keys); A = np.eye(n)
for i, j in itertools.combinations(range(n), 2):
    A[i, j] = A[j, i] = ARI(L.iloc[:, i], L.iloc[:, j])
pd.DataFrame(A, index=keys, columns=keys).to_csv(f"{out}/grid_ari.csv")
med = int(np.argmax(A.mean(1))); cons = L.iloc[:, med].values
log("consensus solution", keys[med], "mean ARI to others", float((A[med].sum() - 1) / (n - 1)), "clusters", len(set(cons)))
a.obs["state"] = cons; S["state"] = cons; S["sample"] = a.obs["sample"].values
S.to_csv(f"{out}/module_scores.csv")
# cluster profiles and signatures
sig = {}
M = np.asarray(a.X.mean(0)).ravel()
rows = []
for cl in sorted(set(cons)):
    m = cons == cl; mc = np.asarray(a.X[m].mean(0)).ravel(); mo = np.asarray(a.X[~m].mean(0)).ravel()
    sig[int(cl)] = list(a.var_names[np.argsort(-(mc - mo))[:50]])
    vc = a.obs.loc[m, "sample"].value_counts()
    rows.append(dict(state=cl, n=int(m.sum()), n_samples_ge10=int((vc >= 10).sum()), top_sample_frac=float(vc.iloc[0] / m.sum()),
                     **{k: float(S.loc[m, k].mean()) for k in ["index", "prod", "salv", "lyso", "acid"]}, top10=",".join(sig[int(cl)][:10])))
pd.DataFrame(rows).to_csv(f"{out}/state_profiles.csv", index=False)
json.dump(sig, open(f"{out}/state_signatures.json", "w"))
# variance in module index explained by sample vs state
def eta2(y, g): return float(1 - sum(((y[g == k] - y[g == k].mean()) ** 2).sum() for k in set(g)) / ((y - y.mean()) ** 2).sum())
r = {"eta2_index_sample": eta2(S["index"].values, a.obs["sample"].values), "eta2_index_state": eta2(S["index"].values, cons),
     "ARI_state_vs_sample": ARI(cons, a.obs["sample"].values), "consensus": keys[med], "mean_ARI": float((A[med].sum() - 1) / (n - 1)), "grid_mean_ARI": float((A.sum() - n) / (n * (n - 1)))}
json.dump(r, open(f"{out}/summary.json", "w"), indent=1); log("DONE", r)
