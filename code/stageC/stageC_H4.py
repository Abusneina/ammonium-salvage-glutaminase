"""H4 as defined in Amendment 1.6."""
import numpy as np, pandas as pd
A='/mnt/user-data/attachments/90d8258c-a1ec-56eb-934a-d53528f98a34/'
M=pd.read_csv(A+'18656ea3-Model.csv').set_index('ModelID')
cols=lambda: None
hdr=pd.read_csv('dl2/CRISPRGeneEffect.csv',nrows=0).columns
G=['GLS','GLUL','GLUD1','GOT2']; sym={c.split(' (')[0]:c for c in hdr[1:]}
X=pd.read_csv('dl2/CRISPRGeneEffect.csv',usecols=[hdr[0]]+[sym[g] for g in G],index_col=0)
X.columns=G
d=X.join(M[['OncotreeLineage']],how='inner').rename(columns={'OncotreeLineage':'L'})
d=d[~d.L.isin(['Fibroblast','Lymphoid','Myeloid'])].dropna()
n=d.groupby('L').size(); keep=n[n>=10].index; d=d[d.L.isin(keep)]
print(len(d),'models',len(keep),'lineages',sorted(keep))
rng=np.random.default_rng(20261104)
codes=pd.factorize(d.L)[0]; k=codes.max()+1
def r2(y,c):
    s=np.bincount(c,y,k); cnt=np.bincount(c,minlength=k)
    ssb=(s**2/cnt).sum()-y.sum()**2/len(y); sst=((y-y.mean())**2).sum(); return ssb/sst
rows=[]
for g in G:
    y=d[g].values; obs=r2(y,codes)
    null=np.array([r2(y,rng.permutation(codes)) for _ in range(10000)])
    p=(1+(null>=obs).sum())/(10001)
    frac=d.assign(b=d[g]<-0.5).groupby('L').b.mean()
    rows.append(dict(gene=g,R2=obs,null_mean=null.mean(),null_p99=np.percentile(null,99),p=p,min_frac_below_m05=frac.min(),common_dependency=bool((frac>=0.9).all())))
R=pd.DataFrame(rows)
o=np.argsort(R.p.values); adj=np.empty(4); run=0
for i,j in enumerate(o): run=max(run,min(1,(4-i)*R.p.values[j])); adj[j]=run
R['p_holm']=adj; R.to_csv('out_H2/H4_lineage_structure.csv',index=False)
pd.set_option('display.width',200);print(R.round(4).to_string(index=False))
sig=(R.p_holm<0.05).sum(); com=R.common_dependency.any()
print('H4:', 'refuted' if com else ('supported' if sig>=2 else 'inconclusive'), '| genes with Holm p<0.05:',sig)
