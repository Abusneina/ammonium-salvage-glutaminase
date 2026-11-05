import json, numpy as np, pandas as pd, matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
MAR,TER,PLUM,GREY='#7A1F3D','#B4654A','#8E5A7E','#6B6B6B'
plt.rcParams.update({'font.family':'DejaVu Sans','font.size':8,'axes.spines.top':False,'axes.spines.right':False,'axes.linewidth':0.6})
# ---- Fig 1
pl=pd.read_csv('out_H2/H2_per_lineage.csv').sort_values('beta')
V=pd.read_csv('out_H2/H2_results.csv').set_index('quantity').value
b,se=V['random-effects beta'],V['RE se']; sd=0.84036
fig,ax=plt.subplots(1,2,figsize=(7.2,3.9),gridspec_kw={'width_ratios':[1.35,1],'wspace':0.45})
a=ax[0]; y=np.arange(len(pl))+1
a.axvline(0,color=GREY,lw=0.6)
a.errorbar(pl.beta,y,xerr=1.96*pl.se,fmt='o',color=MAR,ecolor=MAR,ms=3.5,elinewidth=0.9,capsize=0)
a.set_yticks(y); a.set_yticklabels([f"{r.Lineage} (n={r.n})" for r in pl.itertuples()],fontsize=7)
a.errorbar([b],[0.2],xerr=[[1.96*se],[1.96*se]],fmt='D',color=TER,ms=5,elinewidth=1.6,capsize=3)
a.text(b,-0.6,f"Pooled {b:.3f}\n(95% CI {b-1.96*se:.3f} to {b+1.96*se:.3f})",ha='center',va='top',fontsize=7,color=TER)
a.set_xlim(-2.6,3.0); a.set_ylim(-2.4,len(pl)+0.8)
a.set_xlabel('Slope of CB-839 log fold change per SD of index\n(positive = weaker response)')
a.set_title('a  Lineage-specific slopes',loc='left',fontsize=8.5,fontweight='bold')
c=ax[1]
ci90=(b-1.645*se,b+1.645*se)
for m,col in [(0.3,'#E6D3DA'),(0.2,'#D3B1BF'),(0.1,'#BD8CA0')]:
    c.axvspan(-m*sd,m*sd,color=col,alpha=0.55,lw=0)
c.axvline(0,color=GREY,lw=0.6)
c.errorbar([b],[0],xerr=[[b-ci90[0]],[ci90[1]-b]],fmt='s',color=MAR,ms=5,elinewidth=1.6,capsize=3)
for (m,p),yy in zip([(0.1,0.343),(0.2,0.065),(0.3,0.004)],[0.95,0.75,0.55]):
    c.text(m*sd+0.005,yy,f"±{m} SD, p = {p:.3f}",ha='left',va='center',fontsize=6.5,color=GREY)
c.set_ylim(-0.6,1.1); c.set_yticks([]); c.set_xlim(-0.32,0.5)
c.set_xlabel('Random-effects slope, 90% CI\n(log2 fold-change units per SD of index)')
c.set_title('b  Post hoc equivalence margins',loc='left',fontsize=8.5,fontweight='bold')
c.spines['left'].set_visible(False)
fig.savefig('fig/Figure1.png',dpi=220,bbox_inches='tight'); plt.close(fig)
# ---- Fig 2 (Stage A)
SA=json.load(open('stageA/stageA_tables.json'))
studies=[('chan','Chan'),('xing','Xing'),('pal','Pal'),('bassez','Bassez'),('hwang','Hwang'),('steele','Steele')]
fig,ax=plt.subplots(1,2,figsize=(7.2,3.1),gridspec_kw={'width_ratios':[1.25,1],'wspace':0.35})
a=ax[0]; x=np.arange(6); w=0.38
a.bar(x-w/2,[SA['info'][k]['eta_sample'] for k,_ in studies],w,color=MAR,label='Sample')
a.bar(x+w/2,[SA['info'][k]['eta_state'] for k,_ in studies],w,color=PLUM,label='Consensus state')
a.set_xticks(x); a.set_xticklabels([f"{n}\n({'D' if i%2==0 else 'V'})" for i,(k,n) in enumerate(studies)],fontsize=7)
a.set_ylabel('Share of index variance (η²)'); a.legend(frameon=False,fontsize=7)
a.set_title('a  Index variance explained',loc='left',fontsize=8.5,fontweight='bold')
c=ax[1]; t=['Lung','Breast','Pancreas']; x=np.arange(3); w=0.38
fs=[SA['pairs'][k]['n_states_recovered']/SA['pairs'][k]['n_disc_states'] for k in t]
fm=[SA['pairs'][k]['n_mps_recovered']/SA['pairs'][k]['n_disc_mps'] for k in t]
c.bar(x-w/2,fs,w,color=MAR,label='States'); c.bar(x+w/2,fm,w,color=TER,label='Meta-programs')
for i,k in enumerate(t):
    p=SA['pairs'][k]; c.text(i-w/2,fs[i]+0.02,f"{p['n_states_recovered']}/{p['n_disc_states']}",ha='center',fontsize=6.5)
    c.text(i+w/2,fm[i]+0.02,f"{p['n_mps_recovered']}/{p['n_disc_mps']}",ha='center',fontsize=6.5)
c.set_xticks(x); c.set_xticklabels(t); c.set_ylim(0,0.75); c.set_ylabel('Fraction recovered in held-out study'); c.legend(frameon=False,fontsize=7)
c.set_title('b  Recovery',loc='left',fontsize=8.5,fontweight='bold')
fig.savefig('fig/Figure2.png',dpi=220,bbox_inches='tight'); plt.close(fig)
# ---- Fig 3 (Stage E)
e=pd.read_csv('out_E/stageE_per_type.csv'); e=e[e.included==True].copy(); e['logHR']=e.logHR.astype(float); e['se']=e.se.astype(float)
e=e.sort_values('logHR'); P=pd.read_csv('out_E/stageE_pooled.csv').iloc[0]
fig,a=plt.subplots(figsize=(4.6,5.6)); y=np.arange(len(e))+2
a.axvline(1,color=GREY,lw=0.6)
sig=(e.p.astype(float)<0.05).values
a.errorbar(np.exp(e.logHR),y,xerr=[np.exp(e.logHR)-np.exp(e.logHR-1.96*e.se),np.exp(e.logHR+1.96*e.se)-np.exp(e.logHR)],fmt='none',ecolor=GREY,elinewidth=0.8)
a.scatter(np.exp(e.logHR[~sig]),y[~sig],s=14,color=GREY,zorder=3); a.scatter(np.exp(e.logHR[sig]),y[sig],s=18,color=MAR,zorder=3)
a.set_yticks(list(y)+[0.5]); a.set_yticklabels([f"{r.type} ({r.endpoint})" for r in e.itertuples()]+['Pooled'],fontsize=7)
a.fill_betweenx([0,1],P.HR_lo,P.HR_hi,color=TER,alpha=0.3,lw=0); 
a.errorbar([P.HR],[0.5],xerr=[[P.HR-P.HR_lo],[P.HR_hi-P.HR]],fmt='D',color=TER,ms=6,elinewidth=1.8,capsize=3)
a.set_xscale('log'); a.minorticks_off(); a.set_xticks([0.5,0.75,1,1.5,2.5]); a.set_xticklabels(['0.5','0.75','1','1.5','2.5'])
a.set_xlabel('Hazard ratio per SD of index (95% CI)'); a.set_ylim(-0.3,len(e)+2)
fig.savefig('fig/Figure3.png',dpi=220,bbox_inches='tight'); plt.close(fig)
# ---- Fig 4 replication
R=pd.read_csv('repl/gdsc_replication_results.csv',index_col=0,header=None)
g=lambda r,k: float(R.loc[k,r])
rows=[('PRISM 24Q2, CB-839\n(discovery, n = 358)',b/sd,(b-1.96*se)/sd,(b+1.96*se)/sd,MAR),
      ('GDSC2, CB-839\n(replication, n = 303)',g(1,'std_slope'),g(1,'std_lo'),g(1,'std_hi'),TER),
      ('GDSC2 without haematopoietic\n(n = 278)',g(2,'std_slope'),g(2,'std_lo'),g(2,'std_hi'),PLUM)]
fig,a=plt.subplots(figsize=(6.2,2.6))
for m,col in [(0.3,'#E6D3DA'),(0.2,'#D3B1BF')]: a.axvspan(-m,m,color=col,alpha=0.55,lw=0)
a.axvline(0,color=GREY,lw=0.6)
for i,(lab,e,lo,hi,col) in enumerate(rows):
    y=len(rows)-i; a.errorbar([e],[y],xerr=[[e-lo],[hi-e]],fmt='o',color=col,ms=5,elinewidth=1.6,capsize=3)
a.set_yticks([3,2,1]); a.set_yticklabels([r[0] for r in rows],fontsize=7); a.set_ylim(0.4,3.9); a.set_xlim(-0.45,0.45)
a.text(0.295,3.75,'±0.3 SD',fontsize=6.5,color=GREY,ha='right'); a.text(0.195,3.75,'±0.2 SD',fontsize=6.5,color=GREY,ha='right')
a.set_xlabel('Random-effects slope in SD of response per SD of index (95% CI)\n(positive = weaker response)')
fig.savefig('fig/Figure4.png',dpi=220,bbox_inches='tight'); plt.close(fig)
