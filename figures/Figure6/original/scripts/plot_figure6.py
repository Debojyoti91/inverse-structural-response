"""Locked asymmetric architecture; all quantitative values come from extract_data.py CSVs.
Run extract_data.py first. Molecular rasters are the original verified PyMOL assets.
"""
from pathlib import Path
import json,csv
import numpy as np
from PIL import Image
import matplotlib
matplotlib.use('Agg')
from matplotlib import pyplot as plt,font_manager
from matplotlib.lines import Line2D
from matplotlib.patches import Rectangle,ConnectionPatch
ROOT=Path(__file__).resolve().parents[1];SD=ROOT/'source_data';AS=ROOT/'assets'
font=Path('/System/Library/Fonts/Supplemental/Arial.ttf')
if font.exists(): font_manager.fontManager.addfont(str(font))
plt.rcParams.update({'font.family':'Arial','font.size':6,'font.weight':'normal','axes.labelsize':6,'axes.linewidth':.55,'axes.spines.top':False,'axes.spines.right':False,'xtick.labelsize':5.7,'ytick.labelsize':5.7,'xtick.major.width':.5,'ytick.major.width':.5,'xtick.major.size':2.3,'ytick.major.size':2.3,'xtick.major.pad':2,'ytick.major.pad':2,'axes.labelpad':3,'text.color':'#242a30','axes.labelcolor':'#242a30','axes.edgecolor':'#586168','xtick.color':'#586168','ytick.color':'#586168','pdf.fonttype':42,'svg.fonttype':'none','savefig.facecolor':'white','legend.fontsize':5.8})
BLUE,TEAL,GRAY,PURPLE,PINK,INK='#385f96','#16867c','#818a93','#6554a0','#b65a7e','#242a30'
W,H=183,145
fig=plt.figure(figsize=(W/25.4,H/25.4),dpi=600)
def ax(x,y,w,h): return fig.add_axes([x/W,1-(y+h)/H,w/W,h/H])
def text(x,y,s,**kw): return fig.text(x/W,1-y/H,s,va='top',**kw)
def title(x,y,letter,s):
    text(x,y,letter,fontsize=9,fontweight='bold');text(x+4.7,y+.25,s,fontsize=7.2)
def image_ax(name,x,y,w,h):
    a=ax(x,y,w,h);im=Image.open(AS/name);a.imshow(im,extent=[0,im.width,im.height,0],interpolation='lanczos');a.set_xlim(0,im.width);a.set_ylim(im.height,0);a.axis('off');return a
def rd(name): return list(csv.DictReader((SD/name).open()))
# a: actual protein and original enlargement, minimal scientific callout.
title(3,3,'a','KSI active-site context')
m=json.loads((AS/'protein_meta.json').read_text());mf,mc=m['full'],m['closeup']
af=image_ax('protein_full_white.png',2.8,10,43,43*mf['H']/mf['W'])
ac=image_ax('protein_closeup_white.png',48.5,14,23.5,23.5)
r=np.array(mf['closeup_rect_px']);af.add_patch(Rectangle(r[0],r[1,0]-r[0,0],r[2,1]-r[0,1],fill=False,ec='#999e9f',lw=.4))
# Outline is retained only to identify the enlarged site.
ac.add_patch(Rectangle((0,0),mc['W'],mc['H'],fill=False,ec='#999e9f',lw=.4,clip_on=False))
for p,q in [(r[1],(0,0)),(r[2],(0,mc['H']))]:
    fig.add_artist(ConnectionPatch(p,q,'data','data',axesA=af,axesB=ac,color='#999e9f',lw=.4))
for name,key in [('Chain A','chainA_px'),('Chain B','chainB_px')]:
    p=np.array(mf[key]);af.text(np.median(p[:,0]),p[:,1].max()+170,name,fontsize=5.1,color=GRAY,ha='center')
for l in mc['labels']:
    if l['text']!='19-Nortestosterone':ac.text(l['px'],l['py'],l['text'],fontsize=5.0,ha='center',va='center')
text(60.25,39,'19-Nortestosterone',fontsize=5.2,ha='center')
# b: identical framing of both original response renders, including displacement arrows.
title(3,50,'b','Probe-fixed collective response')
m=json.loads((AS/'isr_meta.json').read_text())
for name,x,head in [('isr_minus5_white.png',4,'−5 MV/cm target'),('isr_plus5_white.png',39,'+5 MV/cm target')]:
    text(x+16,57,head,fontsize=6,ha='center')
    a=image_ax(name,x,60,32,32*m['H']/m['W'])
    for l in m['labels']:
        a.text(l['px'],l['py'],'Probe' if l['text'].startswith('Probe') else l['text'],fontsize=5.5,ha='center',va='center')
# c: both original parity plots; exact coordinates, no decorative offsets.
title(3,99,'c','Independent DFT evaluation')
C=rd('panel_c_all_eight_endpoints.csv');colors={'unrestricted':PURPLE,'probe_frozen':TEAL,'bond_preserving':PINK}
a=ax(11,109,24,24);b=ax(48,109,24,24)
xs=np.linspace(-11.5,11.5,401);tol=np.maximum(1,.1*abs(xs))
a.fill_between(xs,xs-tol,xs+tol,color='#e8ebef',lw=0);a.plot(xs,xs,'--',color=GRAY,lw=.65)
xs=np.linspace(0,2.8,101);b.fill_between(xs,.8*xs,1.2*xs,color='#e8ebef',lw=0);b.plot(xs,xs,'--',color=GRAY,lw=.65)
for r in C:
    col=colors[r['variant']];mark='^' if float(r['target'])>0 else 'v';filled=r['field_pass']=='True' and r['energy_pass']=='True'
    for aa,x,y in [(a,'target','DFT_field'),(b,'harmonic_energy','DFT_energy')]:
        aa.plot(float(r[x]),float(r[y]),marker=mark,ls='none',ms=4.2,mfc=col if filled else 'white',mec=col,mew=.7,zorder=4)
a.set(xlim=(-11.5,11.5),ylim=(-11.5,11.5),xticks=[-10,0,10],yticks=[-10,0,10],xlabel='Target ΔF (MV/cm)',ylabel='DFT ΔF (MV/cm)')
b.set(xlim=(0,2.8),ylim=(0,2.8),xticks=[0,1,2],yticks=[0,1,2],xlabel='Harmonic ΔE (kcal/mol)',ylabel='DFT ΔE (kcal/mol)')
handles=[Line2D([],[],marker='o',ls='',ms=3.4,color=c,mfc='white' if key=='bond_preserving' else c,label=label) for key,c,label in [('unrestricted',PURPLE,'Unrestricted'),('probe_frozen',TEAL,'Probe fixed'),('bond_preserving',PINK,'Bond preserving')]]
fig.legend(handles=handles,loc='lower left',bbox_to_anchor=(3/W,1-144/H),frameon=False,ncol=3,fontsize=5.1,handletextpad=.3,columnspacing=.75,borderaxespad=0)
# d: horizontal absolute-distance intervals, only interpolation inside Table S5.
title(80,3,'d','Reference-distance sensitivity')
a=ax(109,14,58,25);a.set(xlim=(2.475,2.67),ylim=(-.6,2.6));a.axis('off')
D=rd('panel_d_distance_intervals.csv')
for row,y,label in zip(D,[2,1,0],['Wu & Boxer (2016)','Wu & Boxer (2016),\ninterpolated','DFT (this work)']):
    col=TEAL if y==0 else GRAY;v=[float(row['start']),float(row['end'])]
    a.plot(v,[y,y],color=col,lw=1.7,ls='--' if y==1 else '-',marker='o',ms=4.4,mfc='white' if y==1 else col,mew=.9)
    a.text(2.471,y,label,ha='right',va='center',fontsize=5.8,color=INK,clip_on=False)
    if y!=1:
        for x in v:a.text(x,y+.22,f'{x:.3f}',ha='center',va='bottom',color=col,fontsize=5.6)
    a.text(2.686,y,f"{float(row['dF']):.2f}",ha='left',va='center',fontsize=6.5,color=col,clip_on=False)
text(176,10.5,'ΔF\n(MV/cm)',fontsize=5.6,ha='center')
text(138,42,'Tyr16–probe O···O distance (Å)',fontsize=6.3,ha='center')
# e: dominant quantitative panel; frozen Taylor derivatives, never endpoint fitted.
title(80,50,'e','Nonlinear electronic response')
a=ax(91,60,86,46)
cur=rd('panel_e_curves.csv');s=np.array([float(r['s']) for r in cur]);a.axvspan(0,.05,color=TEAL,alpha=.065,lw=0)
a.plot(s,[float(r['ISR1']) for r in cur],color=BLUE,ls=(0,(4,2)),lw=1.25,label='ISR-1')
a.plot(s,[float(r['ISR2']) for r in cur],color=TEAL,lw=1.45,label='ISR-2')
E=[r for r in rd('panel_e_endpoints.csv') if r['model']=='ISR-2']
a.plot([float(r['s']) for r in E],[float(r['published']) for r in E],ls='',marker='D',mfc='white',mec=GRAY,mew=1,ms=4.8,label='Wu & Boxer (2016)')
a.errorbar([float(r['s']) for r in E],[float(r['DFT']) for r in E],yerr=[2*float(r['DFT_se']) for r in E],fmt='o',mfc=INK,mec=INK,ms=4,ecolor=INK,elinewidth=.7,capsize=3,capthick=.7,label='DFT (this work)',zorder=5)
a.set(xlim=(0,.211),ylim=(0,17),xticks=[0,.05,.1,.15,.2],yticks=[0,4,8,12,16],xlabel='Rigid Tyr16 translation (Å)',ylabel='ΔF (MV/cm)')
a.set_xticklabels(['0.00','0.05','0.10','0.15','0.20']);a.legend(frameon=False,loc='upper left',handlelength=2.3,borderpad=.2,labelspacing=.4)
# f: compact grouped bars, absolute relative error and transformed archived 2-SE ranges.
title(80,115,'f','Prediction errors against same-protocol DFT')
a=ax(91,124,86,16.5)
F=rd('panel_f_absolute_errors.csv')
for off,model,col in [(-.15,'ISR-1',BLUE),(.15,'ISR-2',TEAL)]:
    rr=[r for r in F if r['model']==model];vals=np.array([float(r['absolute_relative_error_pct']) for r in rr]);low=np.array([float(r['lower_2SE_transformed_pct']) for r in rr]);hi=np.array([float(r['upper_2SE_transformed_pct']) for r in rr])
    a.bar(np.arange(2)+off,vals,.28,color=col,label=model,yerr=np.array([vals-low,hi-vals]),error_kw={'elinewidth':.65,'ecolor':INK,'capsize':2,'capthick':.65})
a.set(xlim=(-.55,1.55),ylim=(0,42),yticks=[0,20,40],xticks=[0,1],xticklabels=['0.10 Å','0.20 Å'],ylabel='Absolute relative\nerror (%)')
a.legend(frameon=False,loc='lower right',bbox_to_anchor=(1,1.04),ncol=2,handlelength=1.4,columnspacing=1.1,borderaxespad=0)
# Exact physical size; no tight bounding-box resizing.
for ext in ['pdf','svg','png']:fig.savefig(ROOT/f'Figure6_ISR_Final.{ext}',dpi=600)
im=Image.open(ROOT/'Figure6_ISR_Final.png').convert('RGB');im.save(ROOT/'Figure6_ISR_Final.tiff',dpi=(600,600),compression='tiff_lzw')
im.resize((1441,1142),Image.Resampling.LANCZOS).save(ROOT/'checks/preview_183mm.png')
print('Exported 183 × 145 mm; raster',im.size)
