import json, numpy as np, pandas as pd, matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from scipy.stats import spearmanr
CR,PU,BK,GR,LG='#E4003A','#6A1B9A','#000000','#000000','#BFBFBF'
TINT={0.3:'#EEEEEE',0.2:'#D9D9D9',0.1:'#BDBDBD'}
plt.rcParams.update({'font.family':['Arial','Liberation Sans','DejaVu Sans'],'font.size':8.5,'font.weight':'bold','axes.labelweight':'bold','axes.titleweight':'bold','axes.spines.top':False,'axes.spines.right':False,'axes.linewidth':1.5,'xtick.major.width':1.5,'ytick.major.width':1.5,'xtick.major.size':4,'ytick.major.size':4,'axes.labelpad':4,'lines.linewidth':1.6,'text.color':BK,'axes.labelcolor':BK,'xtick.color':BK,'ytick.color':BK})
import matplotlib.axes as mxa, re
_st=mxa.Axes.set_title
def _set_title(self,label,*a,**k):
    m=re.match(r'^([A-H])  (.*)$',label,re.S)
    if m:
        k.pop('loc',None); k['fontweight']='bold'; k['fontsize']=9
        self.annotate(m.group(1),xy=(0,1),xycoords='axes fraction',xytext=(-40,18),textcoords='offset points',fontsize=13,fontweight='bold',ha='left',va='bottom',annotation_clip=False)
        return _st(self,m.group(2),*a,**k)
    return _st(self,label,*a,**k)
mxa.Axes.set_title=_set_title

import matplotlib.colors as mcol
_bar=mxa.Axes.bar
def _obar(self,x,height,width=0.8,*a,**k):
    col=k.pop('color',None)
    cols=col if isinstance(col,(list,tuple,np.ndarray)) else None
    if col is not None:
        base=cols if cols is not None else [col]*len(np.atleast_1d(x))
        k['facecolor']=[mcol.to_rgba(c,0.18) for c in base]; k['edgecolor']=list(base); k['linewidth']=1.8
    return _bar(self,x,height,width,*a,**k)
mxa.Axes.bar=_obar
_eb=mxa.Axes.errorbar
def _errorbar(self,*a,**k):
    k['elinewidth']=max(k.get('elinewidth',1.6),1.8)
    if k.get('fmt')!='none': k['capsize']=max(k.get('capsize',0),3); k['capthick']=1.8; k['ms']=max(k.get('ms',5),6)
    return _eb(self,*a,**k)
mxa.Axes.errorbar=_errorbar
rngj=np.random.default_rng(7)
def dots(a,x,vals,col,w=0.14,s=14):
    a.scatter(x+rngj.uniform(-w,w,len(vals)),vals,s=s,color=col,edgecolor='white',lw=0.4,zorder=4)
def bracket(a,x1,x2,y,txt,h=0.02):
    yl=a.get_ylim(); d=(yl[1]-yl[0])*h
    a.plot([x1,x1,x2,x2],[y,y+d,y+d,y],color=BK,lw=1.4,clip_on=False); a.text((x1+x2)/2,y+d*1.2,txt,ha='center',va='bottom',fontsize=9)
def save(fig,n): fig.savefig(f'fig/Fig{n}.png',dpi=220,bbox_inches='tight'); plt.close(fig)
SA=json.load(open('stageA/stageA_tables.json'))
V=pd.read_csv('out_H2/H2_results.csv').set_index('quantity').value
b,se=V['random-effects beta'],V['RE se']; sd=0.84036
# ---- Fig1 Stage A summary
studies=[('chan','Chan'),('xing','Xing'),('pal','Pal'),('bassez','Bassez'),('hwang','Hwang'),('steele','Steele')]
fig,ax=plt.subplots(1,2,figsize=(7.2,3.1),gridspec_kw={'width_ratios':[1.25,1],'wspace':0.35})
a=ax[0]; x=np.arange(6); w=0.38
a.bar(x-w/2,[SA['info'][k]['eta_sample'] for k,_ in studies],w,color=CR,label='Sample')
a.bar(x+w/2,[SA['info'][k]['eta_state'] for k,_ in studies],w,color=PU,label='Consensus state')
a.set_xticks(x); a.set_xticklabels([f"{n}\n({'D' if i%2==0 else 'V'})" for i,(k,n) in enumerate(studies)],fontsize=7)
a.set_ylabel('Share of index variance (η²)'); a.legend(frameon=False,fontsize=7)
a.set_title('A  Index variance explained',loc='left',fontsize=8.5,fontweight='bold')
c=ax[1]; t=['Lung','Breast','Pancreas']; x=np.arange(3)
fs=[SA['pairs'][k]['n_states_recovered']/SA['pairs'][k]['n_disc_states'] for k in t]
fm=[SA['pairs'][k]['n_mps_recovered']/SA['pairs'][k]['n_disc_mps'] for k in t]
c.bar(x-w/2,fs,w,color=CR,label='States'); c.bar(x+w/2,fm,w,color=LG,label='Meta-programs')
for i,k in enumerate(t):
    p=SA['pairs'][k]; c.text(i-w/2,fs[i]+0.02,f"{p['n_states_recovered']}/{p['n_disc_states']}",ha='center',fontsize=6.5)
    c.text(i+w/2,fm[i]+0.02,f"{p['n_mps_recovered']}/{p['n_disc_mps']}",ha='center',fontsize=6.5)
c.set_xticks(x); c.set_xticklabels(t); c.set_ylim(0,0.75); c.set_ylabel('Fraction recovered in held-out study'); c.legend(frameon=False,fontsize=7)
c.set_title('B  Recovery',loc='left',fontsize=8.5,fontweight='bold')
save(fig,1)
# ---- Fig2 recovered pairs
fig,ax=plt.subplots(1,2,figsize=(7.2,3.4),gridspec_kw={'wspace':0.3})
for a,(tn,col,key) in zip(ax,[('Lung',CR,'lung'),('Breast',PU,'breast')]):
    st=[s for s in json.load(open(f'stageA/match_{key}.json'))['states'] if s['recovered']]
    x=np.array([s['disc_index'] for s in st]); y=np.array([s['val_index'] for s in st])
    a.axhline(0,color=LG,lw=0.6); a.axvline(0,color=LG,lw=0.6)
    a.scatter(x,y,s=[12+np.sqrt(s['disc_n'])*0.9 for s in st],color=col,alpha=0.85,edgecolor='white',lw=0.5)
    for s,xx,yy in zip(st,x,y): a.annotate(f"{s['disc_state']}→{s['best_val_state']}",(xx,yy),xytext=(4,4),textcoords='offset points',fontsize=6.5,color=BK)
    rho=spearmanr(x,y)[0]; a.set_title(f"{'A' if tn=='Lung' else 'B'}  {tn} ({len(st)} recovered pairs, ρ = {rho:.2f})",loc='left',fontsize=8.5,fontweight='bold')
    a.set_xlabel('Index of discovery state'); a.set_ylabel('Index of matched validation state')
save(fig,2)
# ---- Fig3 H2 forest + equivalence
pl=pd.read_csv('out_H2/H2_per_lineage.csv').sort_values('beta')
fig=plt.figure(figsize=(8.2,6.6)); gs=fig.add_gridspec(2,2,width_ratios=[1,1.35],wspace=0.95,hspace=0.6); ax=[fig.add_subplot(gs[:,1]),fig.add_subplot(gs[1,0])]; ax0=[fig.add_subplot(gs[0,0])]
H=pd.read_csv('out_H2/H2_analysis_set.csv'); H['xc']=H.salvage_index-H.groupby('Lineage').salvage_index.transform('mean'); H['yc']=H.lfc-H.groupby('Lineage').lfc.transform('mean')
s0=ax0[0]; s0.scatter(H.xc,H.yc,s=11,color=CR,alpha=0.55,edgecolor='none'); xx=np.linspace(H.xc.min(),H.xc.max(),10); sl=np.polyfit(H.xc,H.yc,1); s0.plot(xx,np.polyval(sl,xx),color=BK,lw=2)
s0.set_xlabel('Salvage index\n(centered within lineage)'); s0.set_ylabel('CB-839 log fold change\n(centered within lineage)'); s0.set_title('A  358 cell lines',fontsize=9)
s0.text(0.04,0.96,f'Centered slope {sl[0]:.3f}',transform=s0.transAxes,va='top',fontsize=7)
a=ax[0]; y=np.arange(len(pl))+1
a.axvline(0,color=GR,lw=0.6)
a.errorbar(pl.beta,y,xerr=1.96*pl.se,fmt='o',color=CR,ecolor=CR,ms=3.5,elinewidth=0.9,capsize=0)
a.set_yticks(y); a.set_yticklabels([f"{r.Lineage} (n={r.n})" for r in pl.itertuples()],fontsize=7)
a.errorbar([b],[0.2],xerr=[[1.96*se],[1.96*se]],fmt='D',color=PU,ms=5,elinewidth=1.6,capsize=3)
a.text(b,-0.6,f"Pooled {b:.3f}\n(95% CI {b-1.96*se:.3f} to {b+1.96*se:.3f})",ha='center',va='top',fontsize=7,color=BK,fontweight='bold',bbox=dict(fc='white',ec='none',pad=1.5))
a.set_xlim(-2.6,3.0); a.set_ylim(-2.4,len(pl)+0.8)
a.set_xlabel('Slope of CB-839 log fold change per SD of index\n(positive = weaker response)')
a.set_title('B  Lineage-specific slopes',loc='left',fontsize=8.5,fontweight='bold')
c=ax[1]; ci90=(b-1.645*se,b+1.645*se)
for m in (0.3,0.2,0.1): c.axvspan(-m*sd,m*sd,color=TINT[m],lw=0)
c.axvline(0,color=GR,lw=0.6)
c.errorbar([b],[0],xerr=[[b-ci90[0]],[ci90[1]-b]],fmt='s',color=CR,ms=5,elinewidth=1.6,capsize=3)
for (m,p),yy in zip([(0.1,0.343),(0.2,0.065),(0.3,0.004)],[0.95,0.75,0.55]): c.text(m*sd+0.005,yy,f"±{m} SD, p = {p:.3f}",ha='left',va='center',fontsize=6.5,color=GR)
c.set_ylim(-0.6,1.1); c.set_yticks([]); c.set_xlim(-0.32,0.5)
c.set_xlabel('Random-effects slope, 90% CI\n(log2 fold-change units per SD of index)')
c.set_title('C  Post hoc equivalence margins',loc='left',fontsize=8.5,fontweight='bold'); c.spines['left'].set_visible(False)
save(fig,3)
# ---- Fig4 replication
R=pd.read_csv('repl/gdsc_replication_results.csv',index_col=0,header=None); g=lambda r,k: float(R.loc[k,r])
rows=[('PRISM 24Q2, CB-839\n(discovery, n = 358)',b/sd,(b-1.96*se)/sd,(b+1.96*se)/sd,CR),
      ('GDSC2, CB-839\n(replication, n = 303)',g(1,'std_slope'),g(1,'std_lo'),g(1,'std_hi'),PU),
      ('GDSC2 without haematopoietic\n(n = 278)',g(2,'std_slope'),g(2,'std_lo'),g(2,'std_hi'),BK)]
fig,a=plt.subplots(figsize=(6.2,2.6))
for m in (0.3,0.2): a.axvspan(-m,m,color=TINT[m],lw=0)
a.axvline(0,color=GR,lw=0.6)
for i,(lab,e,lo,hi,col) in enumerate(rows):
    yy=len(rows)-i; a.errorbar([e],[yy],xerr=[[e-lo],[hi-e]],fmt='o',color=col,ms=5,elinewidth=1.6,capsize=3)
a.set_yticks([3,2,1]); a.set_yticklabels([r[0] for r in rows],fontsize=7); a.set_ylim(0.4,3.9); a.set_xlim(-0.45,0.45)
a.text(0.295,3.75,'±0.3 SD',fontsize=6.5,color=GR,ha='right'); a.text(0.195,3.75,'±0.2 SD',fontsize=6.5,color=GR,ha='right')
a.set_xlabel('Random-effects slope in SD of response per SD of index (95% CI)\n(positive = weaker response)')
save(fig,4)
# ---- Fig5 sensitivity, H3, H5 forest
S=pd.read_csv('out_H2/stageC_sensitivity_H3_H5.csv').set_index('analysis')
spec=[('H2 primary (check)','H2 primary',CR,'H2 and sensitivity'),('H2 sens: no GLUD1/GLUD2','H2, without GLUD1/GLUD2',CR,'H2 and sensitivity'),('H2 sens: no RHBG/RHCG','H2, without RHBG/RHCG',CR,'H2 and sensitivity'),
 ('H2 sens: + Hallmark OXPHOS (199 genes; NRF-1 set not applied)','H2, plus Hallmark OXPHOS',CR,'H2 and sensitivity'),
 ('H5: index x acidification (adj. hypoxia)','H5 interaction (index × acidification)',PU,'H5'),
 ('H3: dependency GLS ~ index','GLS dependency',BK,'H3: dependency vs index'),('H3: dependency GLUL ~ index','GLUL dependency',BK,'H3: dependency vs index'),('H3: dependency GLUD1 ~ index','GLUD1 dependency',BK,'H3: dependency vs index'),
 ('H3: dependency ATP6V0D1 ~ index','ATP6V0D1 dependency',BK,'H3: dependency vs index'),('H3: dependency ATP6V1A ~ index','ATP6V1A dependency',BK,'H3: dependency vs index'),
 ('H5: dependency RHCG ~ acidification (adj. hypoxia)','RHCG dependency',GR,'Dependency vs acidification score'),('H5: dependency SLC9A1 ~ acidification (adj. hypoxia)','SLC9A1 dependency',GR,'Dependency vs acidification score')]
fig,a=plt.subplots(figsize=(6.4,4.3)); yy=0; ticks=[];labs=[];last=None
a.axvline(0,color=GR,lw=0.6)
for k,l,col,grp in spec:
    if grp!=last: yy-=0.9; a.text(-0.57,yy,grp,fontsize=7,fontweight='bold',va='center',ha='left'); yy-=0.9; last=grp
    r=S.loc[k]; a.errorbar([r.re_beta],[yy],xerr=[[r.re_beta-r.re_lo],[r.re_hi-r.re_beta]],fmt='o',color=col,ms=4.5,elinewidth=1.3,capsize=2.5)
    ticks.append(yy); labs.append(l); yy-=1
a.set_yticks(ticks); a.set_yticklabels(labs,fontsize=7); a.set_xlim(-0.6,0.6)
a.set_xlabel('Random-effects slope (95% CI)')
save(fig,5)
# ---- Fig6 H4
h=pd.read_csv('out_H2/H4_lineage_structure.csv')
fig,a=plt.subplots(figsize=(4.6,3.0)); x=np.arange(len(h))
a.bar(x,h.R2*100,0.55,color=[CR if p<0.05 else LG for p in h.p_holm],label='Observed')
a.scatter(x,h.null_mean*100,color=BK,s=14,zorder=3,label='Permutation mean')
a.hlines(h.null_p99*100,x-0.4,x+0.4,color=BK,lw=1.4,label='Permutation 99th percentile')
for i,r in h.iterrows(): a.text(i,r.R2*100+0.2,f"Holm p {('<0.001' if r.p_holm<0.001 else f'{r.p_holm:.3f}')}",ha='center',fontsize=6.5)
a.set_xticks(x); a.set_xticklabels(h.gene); a.set_ylabel('Variance in dependency explained by lineage (%)'); a.set_ylim(0,7.6); a.legend(frameon=False,fontsize=6.5,loc='upper left')
save(fig,6)
# ---- Fig7 metabolomics
M=pd.read_csv('out_H2/stageC_metabolomics.csv')
order=[('glutamine','index','Glutamine ~ index',CR),('glutamine','GLUL','Glutamine ~ GLUL',PU),('glutamate','index','Glutamate ~ index',CR),('glutamate','GLUL','Glutamate ~ GLUL',PU),
       ('alpha-ketoglutarate','index','α-Ketoglutarate ~ index',CR),('alpha-ketoglutarate','GLUL','α-Ketoglutarate ~ GLUL',PU),('lactate','acid','Lactate ~ acidification score',BK)]
fig,a=plt.subplots(figsize=(5.6,2.9)); a.axvline(0,color=GR,lw=0.6)
for i,(yv,xv,lab,col) in enumerate(order):
    r=M[(M.y==yv)&(M.x==xv)].iloc[0]; yy=len(order)-i
    a.errorbar([r.re_beta],[yy],xerr=[[r.re_beta-r.re_lo],[r.re_hi-r.re_beta]],fmt='o',color=col,ms=4.5,elinewidth=1.3,capsize=2.5)
a.set_yticks(range(len(order),0,-1)); a.set_yticklabels([o[2] for o in order],fontsize=7); a.set_xlabel('Random-effects slope (95% CI)')
save(fig,7)
# ---- Fig8 Stage E
e=pd.read_csv('out_E/stageE_per_type.csv'); e=e[e.included==True].copy(); e['logHR']=e.logHR.astype(float); e['se']=e.se.astype(float)
e=e.sort_values('logHR'); P=pd.read_csv('out_E/stageE_pooled.csv').iloc[0]
fig,a=plt.subplots(figsize=(4.6,5.6)); y=np.arange(len(e))+2
a.axvline(1,color=GR,lw=0.6); sig=(e.p.astype(float)<0.05).values
a.errorbar(np.exp(e.logHR),y,xerr=[np.exp(e.logHR)-np.exp(e.logHR-1.96*e.se),np.exp(e.logHR+1.96*e.se)-np.exp(e.logHR)],fmt='none',ecolor=LG,elinewidth=0.8)
a.scatter(np.exp(e.logHR[~sig]),y[~sig],s=14,color=GR,zorder=3); a.scatter(np.exp(e.logHR[sig]),y[sig],s=18,color=CR,zorder=3)
a.set_yticks(list(y)+[0.5]); a.set_yticklabels([f"{r.type} ({r.endpoint})" for r in e.itertuples()]+['Pooled'],fontsize=7)
a.errorbar([P.HR],[0.5],xerr=[[P.HR-P.HR_lo],[P.HR_hi-P.HR]],fmt='D',color=PU,ms=6,elinewidth=1.8,capsize=3)
a.set_xscale('log'); a.minorticks_off(); a.set_xticks([0.5,0.75,1,1.5,2.5]); a.set_xticklabels(['0.5','0.75','1','1.5','2.5'])
a.set_xlabel('Hazard ratio per SD of index (95% CI)'); a.set_ylim(-0.3,len(e)+2)
save(fig,8)

# ---- Fig9 Stage B
L=pd.read_csv('stageB/stageB_line_index.csv').dropna(subset=['bulk_index']); C=pd.read_csv('stageB/stageB_concordance.csv')
TC={'LUNG':CR,'BREAST':PU,'PANCREAS':BK}
fig=plt.figure(figsize=(7.2,3.3)); gs=fig.add_gridspec(1,2,width_ratios=[1,1.05],wspace=0.5)
a=fig.add_subplot(gs[0]); a.set_title('A')
for t,c in TC.items():
    d=L[L.tissue==t]; a.scatter(d.bulk_index,d.sc_index,s=20,facecolor=mcol.to_rgba(c,0.35),edgecolor=c,linewidth=1.3,label=t.capitalize(),zorder=3)
rho=spearmanr(L.bulk_index,L.sc_index)[0]
a.set_xlabel('Bulk index (z)'); a.set_ylabel('Single-cell index (mean)'); a.text(0.04,0.95,f'Spearman ρ = {rho:.2f}\nn = {len(L)} lines',transform=a.transAxes,va='top',fontsize=7.5)
a.legend(frameon=False,fontsize=7,loc='lower right',handletextpad=0.2)
b=fig.add_subplot(gs[1]); b.set_title('B'); b.axhline(0,color=GR,lw=0.6)
Cv=C.dropna(subset=['spearman']).copy(); Cv['tissue']=pd.Categorical(Cv.tissue,['LUNG','BREAST','PANCREAS']); Cv=Cv.sort_values(['tissue','spearman'])
for i,(r) in enumerate(Cv.itertuples()):
    b.scatter(i,r.spearman,s=28,facecolor=mcol.to_rgba(TC[r.tissue],0.35),edgecolor=TC[r.tissue],linewidth=1.3,zorder=3)
b.set_xticks(range(len(Cv))); b.set_xticklabels([f'{r.disc_state}→{r.val_state}' for r in Cv.itertuples()],rotation=60,ha='right',fontsize=6.5)
b.set_ylabel('Spearman ρ of state shares\n(discovery vs validation)'); b.set_ylim(-0.3,1.1)
save(fig,9)
