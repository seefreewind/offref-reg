from pathlib import Path
import csv,matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle
from PIL import Image
R=Path(__file__).resolve().parent
flow=[[int(v) if v.isdigit() else v for v in r]for r in csv.reader(open(R/"SAMPLING_FLOW_AUDIT.csv"))]
AG='#17677E';BO='#454D55';INS='#17677E';REF='#885D35';LIGHT='#D4DADD';GRAY='#68747B'
plt.rcParams.update({'font.family':'Arial','font.size':9,'axes.labelsize':9,'xtick.labelsize':8.5,'ytick.labelsize':8.5,'axes.titlesize':9,'axes.spines.top':False,'axes.spines.right':False,'axes.linewidth':.65,'lines.linewidth':.8,'legend.fontsize':8.5,'legend.frameon':False,'svg.fonttype':'none','pdf.fonttype':42,'ps.fonttype':42,'savefig.facecolor':'white'})
def fig(n,height):
 global N;N=n;return plt.figure(figsize=(174/25.4,height/25.4))
def ax(f,rect,l,title,off=False,files=(),cols='',den='',boot='Not applicable'):
 a=f.add_axes(rect);f.text(max(.01,rect[0]-.04),rect[1]+rect[3]+.017,l,weight='bold',fontsize=11,va='bottom');a.set_title(title,loc='left',pad=10)
 if off:a.set(xlim=(0,1),ylim=(0,1));a.axis('off')
 return a
def tx(a,x,y,t,size=8.5,**kw):return a.text(x,y,t,fontsize=size,transform=a.transAxes,**kw)
def box(a,x,y,w,h,t,col=AG,size=8.5):
 a.add_patch(Rectangle((x,y),w,h,fc='white',ec=col,lw=.7,transform=a.transAxes,clip_on=False));tx(a,x+w/2,y+h/2,t,size,ha='center',va='center',color=col)
def arrow(a,start,end):a.annotate('',xy=end,xytext=start,xycoords='axes fraction',arrowprops={'arrowstyle':'->','color':GRAY,'lw':.8})
f=fig(1,153)
a=ax(f,[.06,.69,.47,.23],'a','Sequence-resolved alleles',True,['Figure1_source.tsv'],'condition','Schematic; no genomic coordinates')
for yy,label,present in [(.62,'REF: absent',False),(.24,'ALT: present',True)]:
 tx(a,0,yy+.15,label,weight='bold');a.plot([.28,.99],[yy,yy],c=GRAY,lw=1,transform=a.transAxes)
 a.add_patch(Rectangle((.28,yy-.035),.21,.07,fc=LIGHT,transform=a.transAxes));a.add_patch(Rectangle((.75,yy-.035),.24,.07,fc=LIGHT,transform=a.transAxes))
 if present:a.add_patch(Rectangle((.49,yy-.05),.26,.10,fc=AG,transform=a.transAxes))
for x,t in [(.28,'Left flank'),(.55,'Insertion'),(.79,'Right flank')]:tx(a,x,.04,t)
tx(a,0,-.13,'Complete natural sequence · schematic')
b=ax(f,[.59,.607,.384,.327],'b','Sampling and scoring',True)
for i,(label,v) in enumerate([('Class B insertions',flow[1][2]),('GNRS reserved',flow[2][1]),('Remaining',flow[2][2]),('Short left / right flank',str(flow[4][1])+' / '+str(flow[5][1])),('Eligible pool',flow[6][2]),('Stratified core',flow[7][2]),('Scorable / unavailable',str(flow[8][2])+' / '+str(flow[8][1]))]):
 y=.94-i*.134
 if i in (0,4,5):b.add_patch(Rectangle((0,y-.06),1,.122,fc='#E3F0F2',ec='none'))
 tx(b,.02,y,label,va='center',color=BO)
 tx(b,.98,y,f'{v:,}' if isinstance(v,int)else v,ha='right',va='center',weight='bold',color=AG)
tx(b,0,-.06,'Separate extension: 67 · Core subset: 100',8.25)
c=ax(f,[.07,.17,.60,.34],'c','Homology-aware RNA scoring',True,['Figure1_source.tsv'],'REF/ALT homologous-exon definition','Same retained homologous bases; per-base mean')
for y,label in [(.76,'REF'),(.43,'ALT')]:
 tx(c,0,y,label,weight='bold');c.plot([.13,.96],[y,y],color=GRAY,lw=1,transform=c.transAxes)
# Insertion-specific ALT bases have no REF partner and are excluded from the shared mask.
c.add_patch(Rectangle((.43,.385),.19,.09,fc=BO,transform=c.transAxes));tx(c,.525,.28,'Insertion-specific\nnot integrated',ha='center')
for xref,xalt in [(.23,.23),(.54,.73),(.67,.86)]:
 for x,y in [(xref,.76),(xalt,.43)]:c.add_patch(Rectangle((x-.025,y-.04),.05,.08,fc=AG,transform=c.transAxes))
 c.plot([xref,xalt],[.715,.475],ls=':',c=GRAY,lw=.75,transform=c.transAxes)
tx(c,.48,.96,'Downstream coordinate displacement',ha='center');tx(c,0,.09,'Both models integrate identical homologous exon bases')
tx(c,0,-.06,'ΔRNA = mean ALT density − mean REF density',weight='bold');tx(c,0,-.21,'Same retained exon length · model-specific units · schematic')
d=ax(f,[.75,.17,.22,.34],'d','Evidence dimensions',True,['Figure1_source.tsv'],'evidence dimensions','Conceptual; no inference arrows')
for y,t in [(.71,'Technical\nvalidity'),(.38,'Cross-model\nagreement'),(.05,'Biological\ncalibration')]:box(d,0,y,.98,.23,t,BO)
f.savefig(R/'Figure_1_Final.pdf')
f.savefig(R/'Figure_1_Final.png',dpi=450)
f.savefig(R/'Figure_1_Final.tiff',dpi=600,pil_kwargs={'compression':'tiff_lzw'})
im=Image.open(R/'Figure_1_Final.tiff').convert('RGB')
im.save(R/'Figure_1_Final.tiff',dpi=(600,600),compression='tiff_lzw')
im.thumbnail((650,650));im.save(R/'view.png')
