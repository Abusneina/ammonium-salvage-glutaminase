import matplotlib; matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch, FancyArrowPatch, Ellipse, Rectangle
plt.rcParams.update({'font.family':['Liberation Sans'],'font.size':8,'text.color':'#000000'})
BK,DG,MG,LG,VL,RD='#000000','#4D4D4D','#808080','#BFBFBF','#EDEDED','#E4003A'
fig=plt.figure(figsize=(174/25.4,108/25.4)); ax=fig.add_axes([0,0,1,1]); ax.set_xlim(0,174); ax.set_ylim(0,108); ax.axis('off')
def box(x,y,w,h,fc='white',ec=BK,lw=1.0): ax.add_patch(FancyBboxPatch((x,y),w,h,boxstyle='round,pad=0,rounding_size=2',fc=fc,ec=ec,lw=lw))
def arr(p1,p2,col=BK,lw=1.2,cs='arc3,rad=0'): ax.add_patch(FancyArrowPatch(p1,p2,arrowstyle='-|>',mutation_scale=9,color=col,lw=lw,connectionstyle=cs))
# title banner
ax.add_patch(Rectangle((0,98),174,10,fc=BK,ec='none'))
ax.text(87,103,'AMMONIUM SALVAGE INDEX AND RESPONSE TO GLUTAMINASE INHIBITION',color='white',ha='center',va='center',fontsize=9.5,fontweight='bold')
# panel frames
for x,w,t in ((2,58,'Hypothesis'),(62,50,'Pre-registered tests'),(114,58,'Result')):
    box(x,14,w,82,VL,BK,0.8); ax.text(x+w/2,91,t,ha='center',fontsize=9,fontweight='bold')
# --- panel 1: cell
ax.add_patch(Ellipse((31,55),52,56,fc='white',ec=BK,lw=1.4))
ax.add_patch(Ellipse((33,47),30,17,fc=LG,ec=BK,lw=1.0)); ax.text(33,40.5,'Mitochondrion',ha='center',fontsize=6.3,color=DG)
ax.add_patch(Rectangle((12,78),4,6,fc=MG,ec=BK,lw=0.8)); ax.text(18,84.5,'SLC1A5',fontsize=6.5)
ax.text(5,88,'Glutamine',fontsize=7.5); arr((14,86),(14,75))
ax.text(11,69,'Glutamine',fontsize=7.5,fontweight='bold'); arr((17,68),(24,53))
ax.add_patch(Ellipse((27,50),9,5.5,fc='white',ec=BK,lw=1)); ax.text(27,50,'GLS',ha='center',va='center',fontsize=7,fontweight='bold')
ax.text(11,55,'CB-839',color=RD,fontsize=7.5,fontweight='bold',ha='center'); ax.plot([14,21.6],[53.5,50.6],color=RD,lw=1.6); ax.plot([21,22.2],[52.6,48.6],color=RD,lw=2.2)
arr((31.5,49),(38,46)); ax.text(39,44.5,'Glutamate',fontsize=7,fontweight='bold')
arr((30,52.5),(44,60)); ax.text(44,60.5,'NH$_4^+$',fontsize=8.5,fontweight='bold')
arr((44,64),(26,69.5),DG,1.1,'arc3,rad=0.25'); ax.text(34,73,'Salvage: GLUL, GLUD1, CPS1',fontsize=6.3,fontweight='bold',ha='center',va='bottom')
ax.text(31,22.5,'Salvage index =\nsalvage − production gene expression',ha='center',va='center',fontsize=7)
ax.text(31,16.5,'Does it predict CB-839 response?',ha='center',fontsize=7,fontstyle='italic')
# --- panel 2
rows=[('PRISM drug screen','358 cell lines, 14 lineages'),('GDSC2 screen','303 cell lines (replication)'),('DepMap CRISPR','gene dependency'),('Construct checks','alternative indices, genotype'),('TCGA, exploratory','24 tumor types'),('Single-cell RNA-seq','256,316 malignant cells')]
for i,(a,b) in enumerate(rows):
    y=83-i*10.5; ax.add_patch(Rectangle((65,y-5.5),2.2,7,fc=RD if i<2 else MG,ec='none'))
    ax.text(69,y,a,fontweight='bold',fontsize=7.4); ax.text(69,y-4,b,fontsize=6.8)
box(72,17,30,6,'white',BK,0.8); ax.text(87,20,'Registered on OSF',ha='center',va='center',fontsize=6.8)
# --- panel 3: forest
x0,sc=143,55; y0,y1=58,84
ax.add_patch(Rectangle((x0-0.3*sc,y0),0.6*sc,y1-y0,fc='#DDDDDD',ec='none'))
ax.add_patch(Rectangle((x0-0.2*sc,y0),0.4*sc,y1-y0,fc='#B3B3B3',ec='none'))
ax.plot([x0,x0],[y0,y1],color=DG,lw=0.8,ls='--')
for y,est,lo,hi,lab in ((76,0.063,-0.113,0.240,'PRISM'),(66,-0.033,-0.199,0.132,'GDSC2')):
    ax.plot([x0+lo*sc,x0+hi*sc],[y,y],color=BK,lw=1.4); ax.plot(x0+est*sc,y,'D',color=BK,ms=4.5); ax.text(x0-0.3*sc-1.2,y,lab,ha='right',va='center',fontsize=7)
for v in (-0.3,-0.2,0,0.2,0.3): ax.plot([x0+v*sc]*2,[y0,y0-1],color=BK,lw=0.8); ax.text(x0+v*sc,y0-3.3,('0' if v==0 else f'{v:+.1f}'),ha='center',fontsize=5.8)
ax.plot([x0-0.3*sc,x0+0.3*sc],[y0,y0],color=BK,lw=0.8)
ax.text(x0,y0-7,'Slope, SD of response (95% CI)',ha='center',fontsize=6.3)
ax.text(x0,y0-11,'Bands: ±0.2 SD (dark), ±0.3 SD (light)',ha='center',fontsize=5.8)
box(117,17,52,27,'white',BK,0.8)
for i,t in enumerate(['No association with CB-839 response','No gain over GLUL alone','Effects > 0.3 SD excluded','Same with alternative indices','and genotype adjustment']):
    ax.text(120,40-i*4.6,('• ' if i<4 else '   ')+t,fontsize=6.8,va='center')
# bottom banner
ax.add_patch(Rectangle((0,0),174,11,fc=BK,ec='none'))
ax.text(87,5.5,'A transcriptional ammonium salvage index does not predict glutaminase-inhibitor response in cell-line screens',color='white',ha='center',va='center',fontsize=7.6,fontweight='bold')
for ext in ('png','tif'): fig.savefig(f'fig_mo/Graphical_abstract.{ext}',dpi=600,**({'pil_kwargs':{'compression':'tiff_lzw'}} if ext=='tif' else {}))
