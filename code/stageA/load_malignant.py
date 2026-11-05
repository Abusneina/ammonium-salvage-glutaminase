"""Stage A loader: stream a 3CA Matrix Market file, keep only cells labeled Malignant in samples with >=30 such cells.
python3 -I load_malignant.py STUDY_DIR OUT_PREFIX  (STUDY_DIR holds Cells.csv, Genes.txt, Exp_data_UMIcounts.mtx)"""
import sys, numpy as np, pandas as pd, scipy.sparse as sp
d, out = sys.argv[1], sys.argv[2]
cellf, genef, mtxf = (sys.argv[3:6] if len(sys.argv) > 5 else ("Cells.csv", "Genes.txt", "Exp_data_UMIcounts.mtx"))
cells = pd.read_csv(f"{d}/{cellf}")
genes = [l.strip() for l in open(f"{d}/{genef}")]
mal = cells.cell_type.eq("Malignant")
ok = cells[mal].groupby("sample").size(); ok = ok[ok >= 30].index
if len(sys.argv) > 7: ok = [l.strip() for l in open(sys.argv[7])]
VT = np.float32 if (len(sys.argv) > 6 and sys.argv[6] == "float") else np.int32
keep = (mal & cells["sample"].isin(ok)).values
newidx = np.full(len(cells), -1, np.int64); newidx[keep] = np.arange(keep.sum())
print("malignant", int(mal.sum()), "kept", int(keep.sum()), "samples", len(ok), flush=True)
G, V = [], []
counts = np.zeros(int(keep.sum()), np.int64)
n = 0; last = -1
for ch in pd.read_csv(f"{d}/{mtxf}", sep=" ", skiprows=2, header=None, names=["g","c","v"],
                      dtype={"g": np.int32, "c": np.int32, "v": VT}, chunksize=20_000_000):
    c = ch.c.values - 1
    assert c[0] >= last and (np.diff(c) >= 0).all(), "matrix not sorted by cell"
    last = c[-1]; m = keep[c]
    G.append(ch.g.values[m] - 1); V.append(ch.v.values[m])
    counts += np.bincount(newidx[c[m]], minlength=len(counts)); n += len(ch)
    del ch
    print(n, flush=True)
indices = np.concatenate(G); del G
data = np.concatenate(V); del V
indptr = np.concatenate([[0], np.cumsum(counts)])
X = sp.csr_matrix((data, indices, indptr), shape=(int(keep.sum()), len(genes)))
sp.save_npz(f"{out}_counts.npz", X, compressed=False)
cells[keep].reset_index(drop=True).to_csv(f"{out}_cells.csv", index=False)
pd.Series(genes).to_csv(f"{out}_genes.txt", index=False, header=False)
print("done", X.shape, X.nnz)
