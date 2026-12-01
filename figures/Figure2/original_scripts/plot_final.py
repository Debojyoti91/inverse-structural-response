"""Figure 2: archived triazine displacement and independent QM validation."""
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from isr_plot_style import *
from matplotlib.patches import Arc
from matplotlib.lines import Line2D

HERE=Path(__file__).resolve().parent
g=read(2,'fig1_geometry.csv'); r=read(2,'fig1_replicates.csv'); t=read(2,'fig1_targets.csv')
assert len(r)==6 and (abs(r.energy_ratio-1).max()<.002)
fig=plt.figure(figsize=(7.09,4.0),facecolor='white')
gs=fig.add_gridspec(2,2,left=.055,right=.985,bottom=.14,top=.91,width_ratios=[.40,.60],hspace=.24,wspace=.33)
a=fig.add_subplot(gs[:,0]); b=fig.add_subplot(gs[0,1]); c=fig.add_subplot(gs[1,1],sharex=b)
rows=g[g.target_e>0].sort_values('atom'); xy=rows[['x0_A','y0_A']].to_numpy(); delta=rows[['dx_A','dy_A']].to_numpy(); symbols=rows.symbol.to_list()
# Draw connectivity from the archived equilibrium geometry.
for i in range(len(xy)):
 for j in range(i):
  dist=np.linalg.norm(xy[i]-xy[j]); cutoff=1.25 if 'H' in (symbols[i],symbols[j]) else 1.65
  if .6<dist<cutoff: a.plot(xy[[i,j],0],xy[[i,j],1],color=INK,lw=1.4,zorder=1)
# Each arrow uses its stored vector multiplied by 60. Atom circles sit above arrows.
for p,d in zip(xy,delta):
 a.annotate('',xy=p+60*d,xytext=p,arrowprops={'arrowstyle':'->','color':'#377490','lw':1.5,'mutation_scale':11},zorder=2)
for i,(pos,sym) in enumerate(zip(xy,symbols)):
 a.scatter(*pos,s=105 if sym!='H' else 40,facecolor=TEAL if sym=='N' else FROST if sym=='C' else 'white',edgecolor='#31667A' if i==1 else INK,linewidth=1.5 if i==1 else .8,zorder=4)
 a.text(*pos,sym,ha='center',va='center',fontsize=7.5 if sym!='H' else 6,zorder=5,color=INK)
# True N1–N2–C3 internal angle arc, defined by the two archived bond directions.
n1,n2,c3=xy[:3]; v1=n1-n2; v3=c3-n2
start=np.degrees(np.arctan2(v1[1],v1[0])); end=np.degrees(np.arctan2(v3[1],v3[0])); end += 360 if end<start else 0
if end-start>180: start,end=end,start+360
arc=Arc(n2,.66,.66,theta1=start,theta2=end,color='#377490',lw=1.05,zorder=3); a.add_patch(arc)
a.annotate('N2',xy=n2,xytext=(1.62,1.21),ha='left',va='center',fontsize=8,color=INK,arrowprops={'arrowstyle':'-','color':INK,'lw':.65})
a.annotate('+2.04°',xy=n2+np.array([-.25,-.15]),xytext=(1.35,-.03),ha='left',va='center',fontsize=7.5,color=INK,arrowprops={'arrowstyle':'-','color':INK,'lw':.6})
a.set_xlim(-2.48,2.64); a.set_ylim(-2.05,2.08); a.set_aspect('equal'); a.set_anchor('N'); a.axis('off')
a.text(.5,-.03,'+0.010 e  ·  arrows ×60',transform=a.transAxes,ha='center',va='top',fontsize=7.5,color=INK)
# Share positions, target encoding and category axis for the two data panels.
labels=['1,2,4-triazine','1,2,3-triazine','1,2,5-thiadiazole']; names=r.molecule.drop_duplicates().to_list(); offsets={True:-.11,False:.11}
b.axhspan(-.8,.8,color=ICE,alpha=.16,lw=0); b.axhline(0,color=INK,lw=.75,zorder=1)
for i,name in enumerate(names):
 for _,v in r[r.molecule==name].iterrows():
  positive=v.target_e>0; x=i+offsets[positive]; face=TEAL if positive else 'white'
  b.scatter(x,1000*(v.qm_change_e-v.target_e),s=40,marker='o',facecolor=face,edgecolor='#316B73',linewidth=1,zorder=4)
  c.scatter(x,v.energy_ratio,s=40,marker='o',facecolor=face,edgecolor='#316B73',linewidth=1,zorder=4)
  error=1000*(v.qm_change_e-v.target_e)
  b.annotate(f'{error:+.3f}',(x,error),xytext=(-5,8) if positive else (5,8),textcoords='offset points',ha='right' if positive else 'left',fontsize=6,color=INK)
  co,ha=((-4,8),'right') if positive else ((4,-12),'left')
  if i==1 and positive: co,ha=(5,-10),'left'
  if i==1 and not positive: co,ha=(5,8),'left'
  c.annotate(f'{v.energy_ratio:.5f}',(x,v.energy_ratio),xytext=co,textcoords='offset points',ha=ha,fontsize=6,color=INK)
b.text(.015,.92,'±0.8 × 10⁻³ e tolerance',transform=b.transAxes,fontsize=7,color=INK,ha='left',va='top')
b.set_ylabel('QM − target (10⁻³ e)'); b.set_ylim(-1.0,1.0); b.set_yticks([-.8,-.4,0,.4,.8]); b.tick_params(axis='x',bottom=False,labelbottom=False)
c.axhline(1,color=INK,lw=.8,ls='--',zorder=1); c.set_ylabel('QM / harmonic energy'); c.set_ylim(.9977,1.0023); c.set_yticks([.998,.999,1,1.001,1.002]); c.set_xlim(-.52,2.52); c.set_xticks([0,1,2],labels,fontsize=7)
c.text(.02,.94,'maximum |deviation| < 0.2%',transform=c.transAxes,ha='left',va='top',fontsize=7,color=INK)
# A single legend is placed above the plotting region.
handles=[Line2D([],[],marker='o',ls='',markersize=6,markerfacecolor=TEAL,markeredgecolor='#316B73',label='+0.010 e target'),Line2D([],[],marker='o',ls='',markersize=6,markerfacecolor='white',markeredgecolor='#316B73',label='−0.010 e target')]
fig.legend(handles=handles,loc='upper right',bbox_to_anchor=(.987,.995),frameon=False,ncol=2,fontsize=7,handletextpad=.35,columnspacing=1.1)
fig.canvas.draw()
# Panel letters align with the top of the corresponding grid cells.
posb=b.get_position(); posa=gs[:,0].get_position(fig); posc=c.get_position()
for ch,x,y in [('a',posa.x0-.035,posb.y1+.005),('b',posb.x0-.055,posb.y1+.005),('c',posc.x0-.055,posc.y1+.005)]: fig.text(x,y,ch,fontsize=10,fontweight='bold',va='bottom',color=INK)
for ext in ['png','pdf','svg']: fig.savefig(HERE/f'Figure_2_final.{ext}',dpi=600,facecolor='white')
plt.close(fig)
