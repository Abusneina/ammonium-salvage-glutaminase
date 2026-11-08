# Medical Oncology style: grayscale, Arial, lowercase bold panel letters, no in-figure titles, 174 mm width
import json, numpy as np, pandas as pd, matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import matplotlib.colors as mcol
from scipy.stats import spearmanr
BK,DG,MG,LG,VL='#000000','#4D4D4D','#808080','#BFBFBF','#E6E6E6'
plt.rcParams.update({'font.family':['Arial','Liberation Sans','DejaVu Sans'],'font.size':8,'axes.labelweight':'bold','axes.labelsize':8,
 'axes.spines.top':False,'axes.spines.right':False,'axes.linewidth':1.0,'xtick.major.width':1.0,'ytick.major.width':1.0,
 'xtick.major.size':3.5,'ytick.major.size':3.5,'xtick.labelsize':7,'ytick.labelsize':7,'legend.fontsize':7,'lines.linewidth':1.2,
 'text.color':BK,'axes.labelcolor':BK,'xtick.color':BK,'ytick.color':BK,'axes.edgecolor':BK})
W=174/25.4
OUT='fig_mo'
def lab(a,t,dx=-0.16,dy=1.04): a.text(dx,dy,t,transform=a.transAxes,fontsize=10,fontweight='bold',va='bottom',ha='left')
def save(fig,name):
    fig.savefig(f'{OUT}/{name}.png',dpi=600,bbox_inches='tight')
    fig.savefig(f'{OUT}/{name}.tif',dpi=600,bbox_inches='tight',pil_kwargs={'compression':'tiff_lzw'})
    plt.close(fig)
def eb(a,x,y,lo,hi,mk='o',col=BK,ms=4,fill=True,**k):
    a.errorbar([x],[y],xerr=[[x-lo],[hi-x]],fmt=mk,color=col,mfc=col if fill else 'white',mec=col,ms=ms,elinewidth=1.0,capsize=2.5,capthick=1.0,**k)
SA=json.load(open('stageA/stageA_tables.json'))
V=pd.read_csv('out_H2/H2_results.csv').set_index('quantity').value
b,se=V['random-effects beta'],V['RE se']; sd=0.84036

# ===== Fig 1: H2 primary, lineage slopes, equivalence, replication
pl=pd.read_csv('out_H2/H2_per_lineage.csv').sort_values('beta')
H=pd.read_csv('out_H2/H2_analysis_set.csv'); H['xc']=H.salvage_index-H.groupby('Lineage').salvage_index.transform('mean'); H['yc']=H.lfc-H.groupby('Lineage').lfc.transform('mean')
fig=plt.figure(figsize=(W,7.0)); gs=fig.add_gridspec(3,2,width_ratios=[1,1.15],height_ratios=[1.25,0.7,0.8],wspace=0.75,hspace=0.75)
a=fig.add_subplot(gs[0,0]); lab(a,'a',-0.3)
a.scatter(H.xc,H.yc,s=7,facecolor='white',edgecolor=DG,lw=0.6)
sl=np.polyfit(H.xc,H.yc,1); xx=np.linspace(H.xc.min(),H.xc.max(),10); a.plot(xx,np.polyval(sl,xx),color=BK,lw=1.5)
a.set_xlabel('Salvage index\n(centered within lineage)'); a.set_ylabel('CB-839 log2 fold change\n(centered within lineage)')
a.text(0.04,0.97,f'n = {len(H)} cell lines',transform=a.transAxes,va='top',fontsize=7)
f=fig.add_subplot(gs[:,1]); lab(f,'b',-0.42,1.01)
y=np.arange(len(pl))+1; f.axvline(0,color=MG,lw=0.7,ls='--')
for yy,r in zip(y,pl.itertuples()): eb(f,r.beta,yy,r.beta-1.96*r.se,r.beta+1.96*r.se,'s',DG,3.2)
eb(f,b,0,b-1.96*se,b+1.96*se,'D',BK,5)
f.set_yticks(list(y)+[0]); f.set_yticklabels([f"{r.Lineage} ({r.n})" for r in pl.itertuples()]+['Random effects'],fontsize=7)
f.get_yticklabels()[-1].set_fontweight('bold'); f.set_ylim(-0.8,len(pl)+0.8); f.set_xlim(-2.6,3.0)
f.set_xlabel('Slope per SD of index (95% CI)\n(positive = weaker response)')
c=fig.add_subplot(gs[1,0]); lab(c,'c',-0.3)
for m,col in ((0.3,VL),(0.2,'#D4D4D4'),(0.1,LG)): c.axvspan(-m*sd,m*sd,color=col,lw=0)
c.axvline(0,color=MG,lw=0.7,ls='--'); eb(c,b,0,b-1.645*se,b+1.645*se,'D',BK,5)
c.set_yticks([]); c.spines['left'].set_visible(False); c.set_ylim(-0.6,0.9); c.set_xlim(-0.32,0.32)
c.set_xlabel('Slope, 90% CI (log2 FC per SD)')
d=fig.add_subplot(gs[2,0]); lab(d,'d',-0.3)
R=pd.read_csv('repl/gdsc_replication_results.csv',index_col=0,header=None); g=lambda r,k: float(R.loc[k,r])
rows=[('PRISM (n = 358)',b/sd,(b-1.96*se)/sd,(b+1.96*se)/sd,'D',True),('GDSC2 (n = 303)',g(1,'std_slope'),g(1,'std_lo'),g(1,'std_hi'),'o',True),('GDSC2, no haem. (n = 278)',g(2,'std_slope'),g(2,'std_lo'),g(2,'std_hi'),'o',False)]
for m,col in ((0.3,VL),(0.2,'#D4D4D4')): d.axvspan(-m,m,color=col,lw=0)
d.axvline(0,color=MG,lw=0.7,ls='--')
for i,(l,e,lo,hi,mk,fl) in enumerate(rows): eb(d,e,3-i,lo,hi,mk,BK,4.5,fl)
d.set_yticks([3,2,1]); d.set_yticklabels([r[0] for r in rows]); d.set_ylim(0.4,3.6); d.set_xlim(-0.42,0.42)
d.set_xlabel('Slope, SD of response per SD (95% CI)')
save(fig,'Fig1')

# ===== Fig 2: sensitivity/H3/H5 forest + H4
S=pd.read_csv('out_H2/stageC_sensitivity_H3_H5.csv').set_index('analysis')
spec=[('H2 primary (check)','H2 primary','D','H2 and sensitivity'),('H2 sens: no GLUD1/GLUD2','Without GLUD1/GLUD2','o','H2 and sensitivity'),('H2 sens: no RHBG/RHCG','Without RHBG/RHCG','o','H2 and sensitivity'),
 ('H2 sens: + Hallmark OXPHOS (199 genes; NRF-1 set not applied)','Plus Hallmark OXPHOS','o','H2 and sensitivity'),
 ('H5: index x acidification (adj. hypoxia)','Index × acidification','D','H5'),
 ('H3: dependency GLS ~ index','GLS','s','H3: dependency vs index'),('H3: dependency GLUL ~ index','GLUL','s','H3: dependency vs index'),('H3: dependency GLUD1 ~ index','GLUD1','s','H3: dependency vs index'),
 ('H3: dependency ATP6V0D1 ~ index','ATP6V0D1','s','H3: dependency vs index'),('H3: dependency ATP6V1A ~ index','ATP6V1A','s','H3: dependency vs index'),
 ('H5: dependency RHCG ~ acidification (adj. hypoxia)','RHCG','^','Dependency vs acidification'),('H5: dependency SLC9A1 ~ acidification (adj. hypoxia)','SLC9A1','^','Dependency vs acidification')]
fig=plt.figure(figsize=(W,3.9)); gs=fig.add_gridspec(1,2,width_ratios=[1.3,1],wspace=0.55)
a=fig.add_subplot(gs[0]); lab(a,'a',-0.42,1.01); a.axvline(0,color=MG,lw=0.7,ls='--'); yy=0; ticks=[];labs=[];last=None
for k,l,mk,grp in spec:
    if grp!=last:
        yy-=0.6; a.text(0.02,yy,grp,fontsize=6.8,fontweight='bold',va='center',ha='left',transform=a.get_yaxis_transform()); yy-=0.9; last=grp
    r=S.loc[k]; eb(a,r.re_beta,yy,r.re_lo,r.re_hi,mk,BK,3.8,mk!='o'); ticks.append(yy); labs.append(l); yy-=1
a.set_yticks(ticks); a.set_yticklabels(labs); a.set_xlim(-0.6,0.6); a.set_xlabel('Random-effects estimate (95% CI)')
h=pd.read_csv('out_H2/H4_lineage_structure.csv')
c=fig.add_subplot(gs[1]); lab(c,'b',-0.3); x=np.arange(len(h))
c.bar(x,h.R2*100,0.55,color=[DG if p<0.05 else 'white' for p in h.p_holm],edgecolor=BK,lw=1.0,label='Observed R²')
c.scatter(x,h.null_mean*100,marker='o',facecolor='white',edgecolor=BK,s=14,zorder=3,label='Permutation mean')
c.hlines(h.null_p99*100,x-0.38,x+0.38,color=BK,lw=1.2,ls='--',label='Permutation 99th pct')
for i,r in h.iterrows(): c.text(i,r.R2*100+0.25,('***' if r.p_holm<0.001 else '*' if r.p_holm<0.05 else 'ns'),ha='center',fontsize=7)
c.set_xticks(x); c.set_xticklabels(h.gene,fontstyle='italic'); c.set_ylabel('Dependency variance explained\nby lineage (%)'); c.set_ylim(0,7.8); c.legend(frameon=False,loc='upper left',fontsize=6.3)
save(fig,'Fig3')

# ===== Fig 3: metabolomics + Stage E
M=pd.read_csv('out_H2/stageC_metabolomics.csv')
order=[('glutamine','index','Glutamine ~ index','D'),('glutamine','GLUL','Glutamine ~ GLUL','o'),('glutamate','index','Glutamate ~ index','D'),('glutamate','GLUL','Glutamate ~ GLUL','o'),
       ('alpha-ketoglutarate','index','α-KG ~ index','D'),('alpha-ketoglutarate','GLUL','α-KG ~ GLUL','o'),('lactate','acid','Lactate ~ acidification','s')]
e=pd.read_csv('out_E/stageE_per_type.csv'); e=e[e.included==True].copy(); e['logHR']=e.logHR.astype(float); e['se']=e.se.astype(float); e=e.sort_values('logHR'); P=pd.read_csv('out_E/stageE_pooled.csv').iloc[0]
fig=plt.figure(figsize=(W,5.2)); gs=fig.add_gridspec(1,2,width_ratios=[1,1],wspace=0.7)
a=fig.add_subplot(gs[0]); lab(a,'a',-0.6,1.01); a.axvline(0,color=MG,lw=0.7,ls='--')
for i,(yv,xv,l,mk) in enumerate(order):
    r=M[(M.y==yv)&(M.x==xv)].iloc[0]; eb(a,r.re_beta,len(order)-i,r.re_lo,r.re_hi,mk,BK,4,mk!='o')
a.set_yticks(range(len(order),0,-1)); a.set_yticklabels([o[2] for o in order]); a.set_xlabel('Random-effects slope (95% CI)'); a.set_ylim(0.3,len(order)+0.7)
c=fig.add_subplot(gs[1]); lab(c,'b',-0.42,1.01); y=np.arange(len(e))+2; c.axvline(1,color=MG,lw=0.7,ls='--')
sig=(e.p.astype(float)<0.05).values
for yy,r,s_ in zip(y,e.itertuples(),sig):
    hr=np.exp(r.logHR); eb(c,hr,yy,np.exp(r.logHR-1.96*r.se),np.exp(r.logHR+1.96*r.se),'s',BK,3.2,bool(s_))
eb(c,P.HR,0.5,P.HR_lo,P.HR_hi,'D',BK,5.5)
c.set_yticks(list(y)+[0.5]); c.set_yticklabels([f"{r.type} ({r.endpoint})" for r in e.itertuples()]+['Pooled'],fontsize=6.5); c.get_yticklabels()[-1].set_fontweight('bold')
c.set_xscale('log'); c.minorticks_off(); c.set_xticks([0.5,0.75,1,1.5,2.5]); c.set_xticklabels(['0.5','0.75','1','1.5','2.5'])
c.set_xlabel('Hazard ratio per SD of index (95% CI)'); c.set_ylim(-0.3,len(e)+2)
save(fig,'Fig4')

# ===== Fig 4: Stage A
studies=[('chan','Chan'),('xing','Xing'),('pal','Pal'),('bassez','Bassez'),('hwang','Hwang'),('steele','Steele')]
fig=plt.figure(figsize=(W,5.6)); gs=fig.add_gridspec(2,2,wspace=0.42,hspace=0.55)
a=fig.add_subplot(gs[0,0]); lab(a,'a',-0.22); x=np.arange(6); w=0.38
a.bar(x-w/2,[SA['info'][k]['eta_sample'] for k,_ in studies],w,color=DG,edgecolor=BK,lw=1.0,label='Sample')
a.bar(x+w/2,[SA['info'][k]['eta_state'] for k,_ in studies],w,color='white',edgecolor=BK,lw=1.0,label='Consensus state')
a.set_xticks(x); a.set_xticklabels([f"{n}\n({'D' if i%2==0 else 'V'})" for i,(k,n) in enumerate(studies)])
a.set_ylabel('Index variance explained (η²)'); a.legend(frameon=False)
c=fig.add_subplot(gs[0,1]); lab(c,'b',-0.22); t=['Lung','Breast','Pancreas']; x=np.arange(3)
fs=[SA['pairs'][k]['n_states_recovered']/SA['pairs'][k]['n_disc_states'] for k in t]; fm=[SA['pairs'][k]['n_mps_recovered']/SA['pairs'][k]['n_disc_mps'] for k in t]
c.bar(x-w/2,fs,w,color=DG,edgecolor=BK,lw=1.0,label='States'); c.bar(x+w/2,fm,w,color='white',edgecolor=BK,lw=1.0,label='Meta-programs')
for i,k in enumerate(t):
    p=SA['pairs'][k]; c.text(i-w/2,fs[i]+0.02,f"{p['n_states_recovered']}/{p['n_disc_states']}",ha='center',fontsize=6.5); c.text(i+w/2,fm[i]+0.02,f"{p['n_mps_recovered']}/{p['n_disc_mps']}",ha='center',fontsize=6.5)
c.set_xticks(x); c.set_xticklabels(t); c.set_ylim(0,0.75); c.set_ylabel('Fraction recovered\nin held-out study'); c.legend(frameon=False)
for i,(tn,key,mk) in enumerate([('Lung','lung','o'),('Breast','breast','s')]):
    a=fig.add_subplot(gs[1,i]); lab(a,'cd'[i],-0.22)
    st=[s for s in json.load(open(f'stageA/match_{key}.json'))['states'] if s['recovered']]
    xx=np.array([s['disc_index'] for s in st]); yy=np.array([s['val_index'] for s in st])
    a.axhline(0,color=LG,lw=0.6); a.axvline(0,color=LG,lw=0.6)
    a.scatter(xx,yy,s=[10+np.sqrt(s['disc_n'])*0.7 for s in st],marker=mk,facecolor=LG,edgecolor=BK,lw=0.8,zorder=3)
    OFF={'6→7':(4,-9),'12→11':(4,6),'1→4':(6,-8)}
    for s,x1,y1 in zip(st,xx,yy):
        tl=f"{s['disc_state']}→{s['best_val_state']}"; a.annotate(tl,(x1,y1),xytext=OFF.get(tl,(4,3)),textcoords='offset points',fontsize=6)
    a.text(0.03,0.97,f"{tn}: {len(st)} pairs, ρ = {spearmanr(xx,yy)[0]:.2f}",transform=a.transAxes,va='top',fontsize=7)
    lo,hi=a.get_ylim(); a.set_ylim(lo,hi+(hi-lo)*0.25)
    a.set_xlabel('Index of discovery state'); a.set_ylabel('Index of validation state')
save(fig,'Fig5')

# ===== Fig 5: Stage B
L=pd.read_csv('stageB/stageB_line_index.csv').dropna(subset=['bulk_index']); C=pd.read_csv('stageB/stageB_concordance.csv')
TM={'LUNG':('o',DG),'BREAST':('s','white'),'PANCREAS':('^',LG)}
fig=plt.figure(figsize=(W,2.9)); gs=fig.add_gridspec(1,2,width_ratios=[1,1.05],wspace=0.45)
a=fig.add_subplot(gs[0]); lab(a,'a',-0.22)
for t,(mk,fc) in TM.items():
    d=L[L.tissue==t]; a.scatter(d.bulk_index,d.sc_index,s=16,marker=mk,facecolor=fc,edgecolor=BK,lw=0.8,label=t.capitalize(),zorder=3)
a.set_xlabel('Bulk index (z)'); a.set_ylabel('Single-cell index (mean)')
a.text(0.03,0.97,f'ρ = {spearmanr(L.bulk_index,L.sc_index)[0]:.2f}, n = {len(L)}',transform=a.transAxes,va='top',fontsize=7); a.legend(frameon=False,loc='lower right',handletextpad=0.2)
c=fig.add_subplot(gs[1]); lab(c,'b',-0.22); c.axhline(0,color=MG,lw=0.7,ls='--')
Cv=C.dropna(subset=['spearman']).copy(); Cv['tissue']=pd.Categorical(Cv.tissue,['LUNG','BREAST','PANCREAS']); Cv=Cv.sort_values(['tissue','spearman'])
for i,r in enumerate(Cv.itertuples()): mk,fc=TM[r.tissue]; c.scatter(i,r.spearman,s=22,marker=mk,facecolor=fc,edgecolor=BK,lw=0.8,zorder=3)
c.set_xticks(range(len(Cv))); c.set_xticklabels([f'{r.disc_state}→{r.val_state}' for r in Cv.itertuples()],rotation=60,ha='right',fontsize=6.5)
c.set_ylabel('Spearman ρ of state shares'); c.set_ylim(-0.3,1.1); c.set_xlabel('Discovery → validation state')
save(fig,'FigS1')
print('done')

# ===== Fig 5: construct validity (post hoc)
Cc=pd.read_csv('out_review/a_coexpression_spearman.csv',index_col=0)
Rv=pd.read_csv('out_review/bce_sensitivity.csv').set_index('analysis'); Gt=pd.read_csv('out_review/fg_genotype_overlap_glul.csv').set_index('analysis')
Bm=pd.read_csv('out_review/h_benchmark_keap1.csv'); nul=pd.read_csv('out_review/d_random_geneset_null.csv').iloc[:,0].values
fig=plt.figure(figsize=(W,6.4)); gs=fig.add_gridspec(2,2,width_ratios=[1,0.95],height_ratios=[1.15,0.85],wspace=1.15,hspace=0.6)
a=fig.add_subplot(gs[0,0]); lab(a,'a',-0.32)
im=a.imshow(Cc.values,cmap='Greys',vmin=-0.2,vmax=0.8)
a.set_xticks(range(13)); a.set_yticks(range(13)); a.set_xticklabels(Cc.columns,rotation=90,fontstyle='italic',fontsize=6); a.set_yticklabels(Cc.index,fontstyle='italic',fontsize=6)
a.axhline(5.5,color=BK,lw=1.2); a.axvline(5.5,color=BK,lw=1.2)
for sp in a.spines.values(): sp.set_visible(True)
cb=fig.colorbar(im,ax=a,fraction=0.045,pad=0.03); cb.set_label('Spearman ρ',fontsize=7,fontweight='bold'); cb.ax.tick_params(labelsize=6)
b=fig.add_subplot(gs[:,1]); lab(b,'b',-0.62,1.01); b.axvline(0,color=MG,lw=0.7,ls='--')
for m,col in ((0.3,VL),(0.2,'#D4D4D4')): b.axvspan(-m,m,color=col,lw=0,zorder=0)
sdP=pd.read_csv('out_H2/H2_analysis_set.csv').lfc.std(ddof=1); sdG=pd.read_csv('repl/gdsc_analysis_set.csv').lfc.std(ddof=1)
items=[('Registered index',Rv.loc['Registered index (module means)',['DL_beta','DL_lo','DL_hi']].values/sdP,'D',True),
 ('REML + Hartung–Knapp',Rv.loc['Registered index (module means)',['REML+HK_beta','REML+HK_lo','REML+HK_hi']].values/sdP,'D',False),
 ('PC-based index',Rv.loc['PC1 salvage minus PC1 production',['DL_beta','DL_lo','DL_hi']].values/sdP,'o',False),
 ('GLUL + GLUD1 minus GLS',Rv.loc['GLUL + GLUD1 minus GLS',['DL_beta','DL_lo','DL_hi']].values/sdP,'o',False),
 ('Adjusted for genotype',Gt.loc['PRISM, lines with WES, adjusted for KEAP1/NFE2L2, STK11, KRAS',['std_beta','std_lo','std_hi']].values,'o',False),
 ('GLUL alone, PRISM',Gt.loc['PRISM, GLUL alone (all lines)',['std_beta','std_lo','std_hi']].values,'s',True),
 ('GLUL alone, GDSC2',Gt.loc['GDSC2, GLUL alone',['std_beta','std_lo','std_hi']].values,'s',False),
 ('KEAP1/NFE2L2 mutation\n(benchmark), PRISM',Bm.iloc[0][['std','std_lo','std_hi']].values.astype(float),'^',True)]
lo_logo=[Rv.loc[f'Leave out {g}','DL_beta']/sdP for g in Cc.index]
for i,(l,(e,lo,hi),mk,fl) in enumerate(items):
    eb(b,e,len(items)-i,lo,hi,mk,BK,4.2,fl)
b.plot([min(lo_logo),max(lo_logo)],[len(items)+1]*2,color=BK,lw=3,solid_capstyle='butt'); 
b.set_yticks(list(range(len(items),0,-1))+[len(items)+1]); b.set_yticklabels([x[0] for x in items]+['Leave-one-gene-out\n(range of 13)'],fontsize=6.6)
b.set_ylim(0.4,len(items)+1.6); b.set_xlim(-0.85,0.5); b.set_xlabel('Effect, SD of response (95% CI)')
c=fig.add_subplot(gs[1,0]); lab(c,'c',-0.32)
c.hist(nul/sdP,bins=30,color=LG,edgecolor=BK,lw=0.5); obs=Rv.loc['Registered index (module means)','DL_beta']/sdP
c.axvline(obs,color=BK,lw=1.5); c.text(obs,c.get_ylim()[1]*0.95,' registered\n index',fontsize=6.5,va='top')
c.set_xlabel('Slope of random gene-set index\n(SD of response)'); c.set_ylabel('Gene sets (n = 1,000)')
save(fig,'Fig2')
print('fig5 done')
