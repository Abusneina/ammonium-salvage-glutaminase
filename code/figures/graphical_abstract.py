import matplotlib; matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch, FancyArrowPatch
plt.rcParams.update({'font.family':['Liberation Sans'],'font.size':9,'text.color':'#000000'})
BK,DG,MG,LG,VL='#000000','#4D4D4D','#808080','#BFBFBF','#EDEDED'
fig=plt.figure(figsize=(174/25.4,3.6)); ax=fig.add_axes([0,0,1,1]); ax.set_xlim(0,174); ax.set_ylim(0,91); ax.axis('off')
def box(x,y,w,h,fc='white',lw=1.2): ax.add_patch(FancyBboxPatch((x,y),w,h,boxstyle='round,pad=0,rounding_size=2',fc=fc,ec=BK,lw=lw))
def arr(x1,y1,x2,y2,lw=1.3): ax.add_patch(FancyArrowPatch((x1,y1),(x2,y2),arrowstyle='-|>',mutation_scale=10,color=BK,lw=lw))
# panel titles
for x,t in ((3,'Hypothesis'),(62,'Pre-registered tests'),(119,'Result')): ax.text(x,85,t,fontsize=10,fontweight='bold')
# Hypothesis: glutamine -> glutamate + NH4+, salvage vs production
box(3,8,54,73,VL)
ax.text(30,72,'Glutamine',ha='center',fontweight='bold'); arr(30,69,30,59)
ax.text(32,63.5,'GLS',fontstyle='italic',fontsize=8); ax.text(12,62,'CB-839',fontsize=8,ha='center',color=BK,bbox=dict(boxstyle='round,pad=0.25',fc='white',ec=BK,lw=0.8))
ax.plot([18,28],[64,64],color=BK,lw=1.2); ax.plot([28,28],[61,67],color=BK,lw=1.8)
ax.text(22,54,'Glutamate',ha='center',fontweight='bold'); ax.text(42,54,'NH$_4^+$',ha='center',fontweight='bold')
arr(42,51,42,39)
ax.text(42,33,'Salvage',ha='center',fontweight='bold',fontsize=8.5); ax.text(42,27.5,'GLUL  GLUD1  CPS1',ha='center',fontsize=7.5,fontstyle='italic')
ax.text(30,15,'Salvage index =\nsalvage − production expression',ha='center',fontsize=7.8,va='center')
ax.text(30,4,'Predicts weaker CB-839 response?',ha='center',fontsize=8,fontstyle='italic')
arr(58,45,63,45)
# Tests
rows=[('PRISM','358 cell lines, 14 lineages'),('GDSC2','303 cell lines (replication)'),('DepMap CRISPR','dependency, lineage'),('TCGA','24 cancer types, survival'),('Single-cell','256,316 malignant cells')]
box(63,8,51,73)
for i,(a,b) in enumerate(rows):
    y=72-i*13.5; ax.text(66,y,a,fontweight='bold',fontsize=8.5); ax.text(66,y-5,b,fontsize=7.6)
arr(115,45,120,45)
# Result mini forest with equivalence bands
box(120,8,51,73)
x0,sc=150,50  # 1 SD = 60 mm? scale for ±0.3 -> ±18
for m,col in ((0.3,VL),(0.2,LG)): ax.add_patch(plt.Rectangle((x0-m*sc,47),2*m*sc,26,fc=col,ec='none'))
ax.plot([x0,x0],[47,73],color=MG,lw=0.8,ls='--')
for y,est,lo,hi,lab in ((65,0.063,-0.113,0.240,'PRISM'),(55,-0.033,-0.199,0.132,'GDSC2')):
    ax.plot([x0+lo*sc,x0+hi*sc],[y,y],color=BK,lw=1.3); ax.plot(x0+est*sc,y,'D',color=BK,ms=4.5)
    ax.text(x0-0.3*sc-1,y,lab,ha='right',va='center',fontsize=7.2)
ax.text(x0,43.5,'Slope, SD of response (95% CI)',ha='center',fontsize=6.8)
ax.text(x0+0.2*sc,74.5,'±0.2',ha='center',fontsize=6.3); ax.text(x0+0.3*sc,74.5,'±0.3',ha='left',fontsize=6.3)
ax.text(145.5,35,'No association with CB-839 response',ha='center',fontsize=7.4,fontweight='bold')
ax.text(145.5,29,'No gain over GLUL alone',ha='center',fontsize=7.8)
ax.text(145.5,23.5,'Effects > 0.3 SD excluded',ha='center',fontsize=7.8)
ax.text(145.5,15,'Not a response marker for\nglutaminase inhibition',ha='center',va='center',fontsize=8.3,fontweight='bold')
for ext in ('png','tif'): fig.savefig(f'fig_mo/Graphical_abstract.{ext}',dpi=600,**({'pil_kwargs':{'compression':'tiff_lzw'}} if ext=='tif' else {}))
