"""Stage B, as registered in Amendment 1.8. Usage: python3 -I stageB_project.py  (run from the project folder)."""
import json, numpy as np, pandas as pd, scipy.sparse as sp
from sklearn.decomposition import PCA
from sklearn.neighbors import NearestNeighbors
from scipy.stats import spearmanr
SA = "stageA"; OUT = "stageB"
K, NPC, SEED = 10, 50, 20261105
rng = np.random.default_rng(SEED)
sc = pd.read_pickle(f"{OUT}/sc.pkl")                         # genes x cells, log2(CPM/10+1)
genes = [g.strip() for g in open("stageB_genes.txt") if g.strip()]
G = [g for g in genes if g in sc.index]
line_of = pd.Series([c.split("|")[0] for c in sc.columns], index=sc.columns)
tissue_of = line_of.str.split("_").str[-1]
# back to the Stage A scale: ln(1 + CP10K), where CP10K = (2^x - 1) / 10
X_line = np.log1p((np.exp2(sc.loc[G].values.T.astype(np.float32)) - 1) / 10)

REFS = {  # tissue -> {role: (study dir, file prefixes)}
 "LUNG": {"disc": ("outA_chan", ["chan"]), "val": ("outA_xing", ["xing"]), "match": "match_lung.json"},
 "BREAST": {"disc": ("outA_pal", ["pal_g1","pal_g2","pal_g3","pal_g4","pal_g5"]), "val": ("outA_bassez", ["bassez"]), "match": "match_breast.json"},
 "PANCREAS": {"disc": ("outA_hwang", ["hwang_g1", "hwang_g2", "hwang_g3"]), "val": ("outA_steele", ["steele"]), "match": "match_pancreas.json"}}

def load_ref(outdir, prefixes):
    mats, names = [], []
    for p in prefixes:
        m = sp.load_npz(f"{SA}/{p}_counts.npz").tocsr().astype(np.float32)
        g = [x.strip().strip('"') for x in open(f"{SA}/{p}_genes.txt") if x.strip()]
        cells = pd.read_csv(f"{SA}/{p}_cells.csv").cell_name.astype(str).values
        idx = {x: i for i, x in enumerate(g)}
        cols = [idx[x] if x in idx else -1 for x in G]
        m = m[:, [c for c in cols if c >= 0]]
        full = np.zeros((m.shape[0], len(G)), np.float32)
        full[:, [i for i, c in enumerate(cols) if c >= 0]] = m.toarray()
        tot = np.asarray(sp.load_npz(f"{SA}/{p}_counts.npz").sum(axis=1)).ravel()
        full = np.log1p(full / np.maximum(tot, 1)[:, None] * 1e4)
        mats.append(full); names.append(cells)
    X = np.vstack(mats); names = np.concatenate(names)
    cons = json.load(open(f"{SA}/{outdir}/summary.json"))["consensus"]
    L = pd.read_csv(f"{SA}/{outdir}/grid_labels.csv.gz").set_index("cell_name")
    lab = L.reindex(names)[cons].values
    ok = ~pd.isna(lab)
    print(outdir, 'cells', len(ok), 'labeled', int(ok.sum()), 'genes with signal', int((X[ok].std(0) > 0).sum()), 'of', len(G), flush=True)
    return X[ok], lab[ok].astype(int)

def project(ref, X):
    Xr, lab = ref
    mu, sd = Xr.mean(0), Xr.std(0) + 1e-6
    Z = np.clip((Xr - mu) / sd, -10, 10)
    pca = PCA(NPC, svd_solver="randomized", random_state=SEED).fit(Z)
    print('  PCA total variance', float(pca.explained_variance_.sum()), 'first PC share', float(pca.explained_variance_[0] / Z.var(0, ddof=1).sum()), flush=True)
    R = pca.transform(Z); Q = pca.transform(np.clip((X - mu) / sd, -10, 10))
    nn = NearestNeighbors(n_neighbors=K).fit(R)
    d, i = nn.kneighbors(Q)
    votes = lab[i]
    assign = np.array([np.bincount(v).argmax() for v in votes])
    sub = rng.choice(len(R), min(5000, len(R)), replace=False)
    dr, _ = NearestNeighbors(n_neighbors=K + 1).fit(R).kneighbors(R[sub])
    ref_d = dr[:, 1:].mean(1)
    return assign, d.mean(1), np.percentile(ref_d, 95)

shares, concord, flags = [], [], []
assign_store = {}
for t, cfg in REFS.items():
    sel = (tissue_of == t).values
    lines = line_of[sel]; Xs = X_line[sel]
    match = json.load(open(f"{SA}/{cfg['match']}"))["states"]
    res = {}
    for role in ("disc", "val"):
        out_d, pre = cfg[role]
        ref = load_ref(out_d, pre)
        a, dist, thr = project(ref, Xs)
        res[role] = (a, dist, thr)
        df = pd.DataFrame({"line": lines.values, "state": a, "dist": dist})
        sh = df.groupby(["line", "state"]).size().unstack(fill_value=0)
        sh = sh.div(sh.sum(1), axis=0).stack().rename("share").reset_index()
        sh.insert(0, "tissue", t); sh.insert(1, "reference", role)
        shares.append(sh)
        md = df.groupby("line").dist.median()
        for ln, v in md.items():
            flags.append(dict(tissue=t, reference=role, line=ln, n_cells=int((lines.values == ln).sum()), median_dist=float(v), threshold=float(thr), flagged=bool(v > thr)))
    ul = sorted(set(lines))
    for s in match:
        if not s["recovered"]: continue
        da, vb = s["disc_state"], s["best_val_state"]
        sd_ = [float((res["disc"][0][lines.values == l] == da).mean()) for l in ul]
        sv_ = [float((res["val"][0][lines.values == l] == vb).mean()) for l in ul]
        ok = len(ul) >= 5 and np.std(sd_) > 0 and np.std(sv_) > 0
        rho = float(spearmanr(sd_, sv_)[0]) if ok else None
        concord.append(dict(tissue=t, disc_state=da, val_state=vb, n_lines=len(ul), mean_share_disc=float(np.mean(sd_)), mean_share_val=float(np.mean(sv_)), spearman=rho))
    print(t, "done", flush=True)
pd.concat(shares).to_csv(f"{OUT}/stageB_state_shares.csv", index=False)
pd.DataFrame(concord).to_csv(f"{OUT}/stageB_concordance.csv", index=False)
fl = pd.DataFrame(flags); fl.to_csv(f"{OUT}/stageB_mapping_quality.csv", index=False)
print(fl.groupby(["tissue", "reference"]).flagged.agg(["sum", "count"]))
print(pd.DataFrame(concord).to_string())
