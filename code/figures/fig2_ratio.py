"""Fig. 2 (construct validity), as in make_figs_mo.py, with the GLS:GLUL ratio of Amendment 1.10 added to panel b.
Usage: python3 fig2_ratio.py RESULTS_DIR OUT_DIR   (RESULTS_DIR = repository results/)"""
import sys, numpy as np, pandas as pd, matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
R, OUT = sys.argv[1], sys.argv[2]
BK,DG,MG,LG,VL='#000000','#4D4D4D','#808080','#BFBFBF','#E6E6E6'
plt.rcParams.update({'font.family':['Arial','Liberation Sans','DejaVu Sans'],'font.size':8,'axes.labelweight':'bold','axes.labelsize':8,
 'axes.spines.top':False,'axes.spines.right':False,'axes.linewidth':1.0,'xtick.major.width':1.0,'ytick.major.width':1.0,
 'xtick.major.size':3.5,'ytick.major.size':3.5,'xtick.labelsize':7,'ytick.labelsize':7,'legend.fontsize':7,'lines.linewidth':1.2,
 'text.color':BK,'axes.labelcolor':BK,'xtick.color':BK,'ytick.color':BK,'axes.edgecolor':BK})
W=174/25.4
def lab(a,t,dx=-0.16,dy=1.04): a.text(dx,dy,t,transform=a.transAxes,fontsize=10,fontweight='bold',va='bottom',ha='left')
def eb(a,x,y,lo,hi,mk='o',col=BK,ms=4,fill=True,**k):
    a.errorbar([x],[y],xerr=[[x-lo],[hi-x]],fmt=mk,color=col,mfc=col if fill else 'white',mec=col,ms=ms,elinewidth=1.0,capsize=2.5,capthick=1.0,**k)
Cc=pd.read_csv(f'{R}/review/a_coexpression_spearman.csv',index_col=0)
Rv=pd.read_csv(f'{R}/review/bce_sensitivity.csv').set_index('analysis'); Gt=pd.read_csv(f'{R}/review/fg_genotype_overlap_glul.csv').set_index('analysis')
Bm=pd.read_csv(f'{R}/review/h_benchmark_keap1.csv'); nul=pd.read_csv(f'{R}/review/d_random_geneset_null.csv').iloc[:,0].values
RP=pd.read_csv(f'{R}/amendment_1_10/prism_ratio_benchmark.csv').set_index('exposure')
RG=pd.read_csv(f'{R}/amendment_1_10/gdsc2_ratio_benchmark.csv').set_index('exposure')
sdP=RP.loc['ratio','sd_outcome']
fig=plt.figure(figsize=(W,6.4)); gs=fig.add_gridspec(2,2,width_ratios=[1,0.95],height_ratios=[1.15,0.85],wspace=1.15,hspace=0.6)
a=fig.add_subplot(gs[0,0]); lab(a,'a',-0.32)
im=a.imshow(Cc.values,cmap='Greys',vmin=-0.2,vmax=0.8)
a.set_xticks(range(13)); a.set_yticks(range(13)); a.set_xticklabels(Cc.columns,rotation=90,fontstyle='italic',fontsize=6); a.set_yticklabels(Cc.index,fontstyle='italic',fontsize=6)
a.axhline(5.5,color=BK,lw=1.2); a.axvline(5.5,color=BK,lw=1.2)
for sp in a.spines.values(): sp.set_visible(True)
cb=fig.colorbar(im,ax=a,fraction=0.045,pad=0.03); cb.set_label('Spearman ρ',fontsize=7,fontweight='bold'); cb.ax.tick_params(labelsize=6)
b=fig.add_subplot(gs[:,1]); lab(b,'b',-0.62,1.01); b.axvline(0,color=MG,lw=0.7,ls='--')
for m,col in ((0.3,VL),(0.2,'#D4D4D4')): b.axvspan(-m,m,color=col,lw=0,zorder=0)
items=[('Registered index',Rv.loc['Registered index (module means)',['DL_beta','DL_lo','DL_hi']].values/sdP,'D',True),
 ('REML + Hartung–Knapp',Rv.loc['Registered index (module means)',['REML+HK_beta','REML+HK_lo','REML+HK_hi']].values/sdP,'D',False),
 ('PC-based index',Rv.loc['PC1 salvage minus PC1 production',['DL_beta','DL_lo','DL_hi']].values/sdP,'o',False),
 ('GLUL + GLUD1 minus GLS',Rv.loc['GLUL + GLUD1 minus GLS',['DL_beta','DL_lo','DL_hi']].values/sdP,'o',False),
 ('Adjusted for genotype',Gt.loc['PRISM, lines with WES, adjusted for KEAP1/NFE2L2, STK11, KRAS',['std_beta','std_lo','std_hi']].values,'o',False),
 ('GLUL alone, PRISM',Gt.loc['PRISM, GLUL alone (all lines)',['std_beta','std_lo','std_hi']].values,'s',True),
 ('GLUL alone, GDSC2',Gt.loc['GDSC2, GLUL alone',['std_beta','std_lo','std_hi']].values,'s',False),
 ('GLS:GLUL ratio, PRISM',RP.loc['ratio',['std_slope','std_lo','std_hi']].values.astype(float),'v',True),
 ('GLS:GLUL ratio, GDSC2',RG.loc['ratio',['std_slope','std_lo','std_hi']].values.astype(float),'v',False),
 ('KEAP1/NFE2L2 mutation\n(benchmark), PRISM',Bm.iloc[0][['std','std_lo','std_hi']].values.astype(float),'^',True)]
lo_logo=[Rv.loc[f'Leave out {g}','DL_beta']/sdP for g in Cc.index]
for i,(l,(e,lo,hi),mk,fl) in enumerate(items):
    eb(b,e,len(items)-i,lo,hi,mk,BK,4.2,fl)
b.plot([min(lo_logo),max(lo_logo)],[len(items)+1]*2,color=BK,lw=3,solid_capstyle='butt')
b.set_yticks(list(range(len(items),0,-1))+[len(items)+1]); b.set_yticklabels([x[0] for x in items]+['Leave-one-gene-out\n(range of 13)'],fontsize=6.6)
for t in b.get_yticklabels():
    if t.get_text().startswith('GLS:GLUL') or t.get_text().startswith('GLUL alone'): pass
b.set_ylim(0.4,len(items)+1.6); b.set_xlim(-0.85,0.5); b.set_xlabel('Effect, SD of response (95% CI)')
c=fig.add_subplot(gs[1,0]); lab(c,'c',-0.32)
c.hist(nul/sdP,bins=30,color=LG,edgecolor=BK,lw=0.5); obs=Rv.loc['Registered index (module means)','DL_beta']/sdP
c.axvline(obs,color=BK,lw=1.5); c.text(obs,c.get_ylim()[1]*0.95,' registered\n index',fontsize=6.5,va='top')
c.set_xlabel('Slope of random gene-set index\n(SD of response)'); c.set_ylabel('Gene sets (n = 1,000)')
fig.savefig(f'{OUT}/Fig2.png',dpi=600,bbox_inches='tight')
fig.savefig(f'{OUT}/Fig2.tif',dpi=600,bbox_inches='tight',pil_kwargs={'compression':'tiff_lzw'})
FIG=fig
