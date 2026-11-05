import sys,os,numpy as np,pandas as pd
sys.path.insert(0,os.path.dirname(os.path.abspath(__file__)))
from scipy import stats
from stageC_H2 import PROD,SALV,gene_cols,z,ols,dersimonian_laird
A='/mnt/user-data/attachments/90d8258c-a1ec-56eb-934a-d53528f98a34/'
M=pd.read_csv(A+'18656ea3-Model.csv').set_index('ModelID')
X=pd.read_csv('/mnt/user-data/uploads/OmicsExpressionTPMLogp1HumanProteinCodingGenes_2.csv')
X=X[X.IsDefaultEntryForModel=='Yes'].set_index('ModelID'); gc=gene_cols(X)
S=lambda g:z(X[[gc[x] for x in g]].mean(axis=1))
idx=pd.DataFrame({'index':z(S(SALV)-S(PROD)),'GLUL':z(X[gc['GLUL']]),'acid':S(["LDHA","SLC16A3","SLC9A1","SLC4A4"])})
mt=pd.read_csv(A+'aeb328f5-CCLE_metabolomics_20190502.csv').set_index('DepMap_ID')
mt=mt[['glutamine','glutamate','alpha-ketoglutarate','lactate']].apply(lambda c:z(np.log2(c.clip(lower=1e-9))) if c.min()>0 else z(c))
d=idx.join(mt,how='inner').join(M[['OncotreeLineage']]).dropna()
d=d[~d.OncotreeLineage.isin(['Lymphoid','Myeloid','Fibroblast'])]
d=d[d.groupby('OncotreeLineage')['index'].transform('size')>=10]
print(len(d),d.OncotreeLineage.nunique())
def est(d,y,x):
    D=pd.get_dummies(d.OncotreeLineage,drop_first=True).astype(float).values
    b,se,df,_=ols(np.column_stack([d[x],D]),d[y].values)
    per=[]
    for l,g in d.groupby('OncotreeLineage'):
        bb,ss,_,_=ols(g[[x]].values,g[y].values); per.append((bb[1],ss[1]))
    per=np.array(per);m,sm,t=dersimonian_laird(per[:,0],per[:,1])
    return dict(y=y,x=x,pooled_beta=b[1],pooled_p=2*stats.t.sf(abs(b[1]/se[1]),df),re_beta=m,re_lo=m-1.96*sm,re_hi=m+1.96*sm,re_p=2*stats.norm.sf(abs(m/sm)),tau2=t)
rows=[est(d,y,'index') for y in ['glutamine','glutamate','alpha-ketoglutarate']]
rows+=[est(d,y,'GLUL') for y in ['glutamine','glutamate','alpha-ketoglutarate']]
rows+=[est(d,'lactate','acid')]
R=pd.DataFrame(rows);R.to_csv('out_H2/stageC_metabolomics.csv',index=False)
pd.set_option('display.width',200);print(R.round(4).to_string(index=False))
