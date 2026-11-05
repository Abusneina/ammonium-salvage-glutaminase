"""Stage A core functions (protocol v1.2 section 6.1, Amendment 1.5). Malignant cells only."""
import numpy as np, pandas as pd, scipy.sparse as sp, anndata as ad, scanpy as sc, warnings
from sklearn.decomposition import NMF
warnings.filterwarnings("ignore")
MOD = dict(
 prod=["GLS","GLS2","GOT2","SLC1A5","SLC38A1","SLC38A2"],
 salv=["GLUL","GLUD1","GLUD2","CPS1","RHBG","RHCG","SLC4A11"],
 lyso=["ATP6V0D1","ATP6V1A","ATP6V1B2","TMEM175","TFEB","MAP1LC3B","SQSTM1","LAMP1","LAMP2"],
 acid=["LDHA","SLC16A3","SLC9A1","SLC4A4"])
rng = np.random.default_rng(20261105)

def load(prefixes, normalized=False):
    import gc
    Xs, Cs = [], []
    for p in prefixes:
        m = sp.load_npz(f"{p}_counts.npz")
        if m.dtype != np.float32: m = m.astype(np.float32)
        Xs.append(m); Cs.append(pd.read_csv(f"{p}_cells.csv"))
    genes = pd.read_csv(f"{prefixes[0]}_genes.txt", header=None)[0].astype(str).str.strip(chr(34)).values
    X = Xs[0] if len(Xs) == 1 else sp.vstack(Xs).tocsr(); del Xs; gc.collect()
    C = pd.concat(Cs, ignore_index=True)
    det = np.bincount(X.indices, minlength=len(genes))
    keep = det >= 10
    mtcols = np.where(pd.Series(genes).str.startswith("MT-").values)[0]
    tot = np.asarray(X.sum(1)).ravel(); mtf = np.asarray(X[:, mtcols].sum(1)).ravel() / np.maximum(tot, 1e-9)
    if not keep.all():
        X = X[:, np.where(keep)[0]].tocsr(); gc.collect()
    a = ad.AnnData(X, obs=C.set_index("cell_name"), var=pd.DataFrame(index=genes[keep]))
    a.var_names_make_unique(); a.obs["mt_frac"] = mtf; a.obs["n_mt_genes"] = len(mtcols)
    if not normalized:
        sc.pp.normalize_total(a, target_sum=1e4)
    sc.pp.log1p(a)
    a.obs["n_genes"] = np.diff(a.X.indptr)
    return a

def module_scores(a):
    out = {}
    E = a.X
    for m, gl in MOD.items():
        idx = [a.var_names.get_loc(g) for g in gl if g in a.var_names]
        sub = E[:, idx].toarray()
        out[m] = ((sub - sub.mean(0)) / (sub.std(0) + 1e-9)).mean(1)
        out[m + "_n"] = len(idx)
    sc_ = pd.DataFrame({k: v for k, v in out.items() if not k.endswith("_n")}, index=a.obs_names)
    z = lambda x: (x - x.mean()) / x.std()
    sc_["index"] = z(z(sc_["salv"]) - z(sc_["prod"]))
    return sc_, {k: v for k, v in out.items() if k.endswith("_n")}

def top_genes(W, genes, n=50):
    return [list(genes[np.argsort(-W[k])[:n]]) for k in range(W.shape[0])]

def tumor_nmf(a, ks=range(4, 10), max_cells=3000, ngenes=7000):
    """Per-tumor NMF (Gavish-style): centered, positive part, k=4..9, top-50 genes per program."""
    progs = []
    gnames = a.var_names.values
    groups = [(s, i) for s, i in a.obs.groupby("sample").indices.items() if len(i) >= 30]
    for n_done, (s, idx) in enumerate(groups, 1):
        print(f"PROGRESS NMF tumor {n_done}/{len(groups)}", flush=True)
        if len(idx) > max_cells: idx = rng.choice(idx, max_cells, replace=False)
        Xs = a.X[idx].toarray()
        top = np.argsort(-Xs.mean(0))[:ngenes]
        Z = Xs[:, top]; Z = Z - Z.mean(0); Z[Z < 0] = 0
        gn = gnames[top]
        for k in ks:
            if k >= len(idx) // 3: continue
            m = NMF(k, init="nndsvda", max_iter=300, tol=1e-3, random_state=0).fit(Z)
            for j, g in enumerate(top_genes(m.components_, gn)):
                progs.append(dict(sample=s, k=k, prog=j, genes=g))
    return progs

def meta_programs(progs, n=50, robust_ov=35, recur_ov=10, nonred_ov=10, min_tumors=2):
    """Robust within tumor (>=35/50 with a program of another k), recurrent (>=10/50 with a program from another tumor)."""
    P = [p for p in progs]
    S = [set(p["genes"]) for p in P]
    samp = np.array([p["sample"] for p in P]); ks = np.array([p["k"] for p in P])
    N = len(P)
    # overlap matrix via sparse incidence
    vocab = {g: i for i, g in enumerate(sorted(set().union(*S)))}
    M = sp.lil_matrix((N, len(vocab)), dtype=np.float32)
    for i, s in enumerate(S):
        M[i, [vocab[g] for g in s]] = 1
    M = M.tocsr(); O = (M @ M.T).toarray()
    same = samp[:, None] == samp[None, :]
    robust = ((O >= robust_ov) & same & (ks[:, None] != ks[None, :])).any(1)
    # non-redundant within tumor: keep the first of any pair with >=10 overlap in same tumor
    keep = robust.copy()
    for i in np.where(robust)[0]:
        if not keep[i]: continue
        dup = np.where(same[i] & (O[i] >= nonred_ov) & keep & (np.arange(N) > i))[0]
        keep[dup] = False
    idx = np.where(keep)[0]
    recurrent = [(i) for i in idx if ((O[i, idx] >= recur_ov) & (samp[idx] != samp[i])).any()]
    pool = list(recurrent); mps = []
    while len(pool) > 1:
        cnt = [(((O[i, pool] >= recur_ov) & (samp[pool] != samp[i])).sum(), i) for i in pool]
        c, best = max(cnt)
        if c < min_tumors - 1 or c < 1: break
        members = [best] + [j for j in pool if j != best and O[best, j] >= recur_ov and samp[j] != samp[best]]
        # one program per tumor, greedy by overlap with seed
        seen, mem = set(), []
        for j in sorted(members, key=lambda j: -O[best, j]):
            if samp[j] in seen: continue
            seen.add(samp[j]); mem.append(j)
        from collections import Counter
        freq = Counter(g for j in mem for g in P[j]["genes"])
        top = [g for g, _ in freq.most_common(n)]
        mps.append(dict(genes=top, n_tumors=len(mem), tumors=sorted(seen)))
        pool = [j for j in pool if j not in set(mem) and O[j, best] < recur_ov]
    return mps, dict(n_programs=N, n_robust=int(robust.sum()), n_nonredundant=int(keep.sum()), n_recurrent=len(recurrent))
