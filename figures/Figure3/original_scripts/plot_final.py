"""Reconstruct Figure 3 from the archived source tables, without new QM."""
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from isr_plot_style import *
from matplotlib.lines import Line2D

HERE=Path(__file__).resolve().parent
m=read(3,'fig2_modes.csv'); cat=read(3,'fig2_compliance_by_category.csv'); geo=read(3,'fig2_displacement.csv'); curves=read(3,'fig2_price_curves.csv'); ladder=read(3,'fig2_energy_ladder.csv'); ip=read(3,'fig2_crosstalk.csv')
assert len(m)==21 and (m.plane_parity<0).sum()==6
colors={'ring deformation':TEAL,'ring stretch':ICE,'C-H in-plane bend':LILAC,'C-H stretch':LAV,'out-of-plane':GRAY}
def motion(s):
 if s.startswith('out-of-plane'): return 'out-of-plane'
 if s.startswith('in-plane ring'): return 'ring deformation'
 if s=='ring bond stretching': return 'ring stretch'
 if s=='in-plane C-H bend': return 'C-H in-plane bend'
 return 'C-H stretch'
m['color']=[colors[motion(s)] for s in m['class']]
cat=cat.sort_values('compliance_share_PED_weighted',ascending=False).reset_index(drop=True)
top=m.nlargest(6,'compliance_share'); assert round(100*top.compliance_share.sum(),1)==90.0
fig=plt.figure(figsize=(7.09,8.8),facecolor='white',layout='constrained'); gs=fig.add_gridspec(3,2,width_ratios=[1.18,.95],height_ratios=[1.2,1,1.12])
asub=gs[0,0].subgridspec(2,1,height_ratios=[4.5,1],hspace=.10); a=fig.add_subplot(asub[0]); strip=fig.add_subplot(asub[1],sharex=a); b=fig.add_subplot(gs[0,1]); c=fig.add_subplot(gs[1,0]); d=fig.add_subplot(gs[1,1]); e=fig.add_subplot(gs[2,0]); f=fig.add_subplot(gs[2,1])
# a: all mode values on a linear scale; tiny values remain present at baseline.
topids=set(top['mode']); a.bar(m['mode'],100*m.compliance_share,color=m['color'],edgecolor=INK,linewidth=.35,width=.7)
for _,r in top.iterrows(): a.text(r['mode'],100*r.compliance_share+.65,str(int(r['mode'])),ha='center',va='bottom',fontsize=6,color=INK)
a.set_ylim(0,34); a.set_xlim(.3,21.7); a.set_ylabel('Compliance share (%)'); a.tick_params(axis='x',bottom=False,labelbottom=False)
a.text(.98,.98,'six modes: 90.0%',transform=a.transAxes,ha='right',va='top',fontsize=7,color=INK)
a.text(.63,.84,'Mode   Frequency (cm⁻¹)\n  3: 635       4: 727       9: 1024\n10: 1069     11: 1103     18: 1601',transform=a.transAxes,ha='left',va='top',fontsize=5.4,color=INK)
oop=m[m.plane_parity<0]; strip.scatter(oop['mode'],oop.compliance_share*100,marker='x',c='#728A9C',s=17,linewidths=.85); strip.set_yscale('log'); strip.set_ylim(1e-23,1e-15); strip.set_yticks([1e-22,1e-16]); strip.tick_params(axis='y',labelsize=5); strip.set_xticks([1,5,10,15,20]); strip.set_xlabel('Vibrational mode',fontsize=7); strip.text(.98,.77,'out-of-plane (%)',ha='right',va='top',transform=strip.transAxes,fontsize=5.8,color=INK); panel(a,'a')
# b: numerical PED shares, using matching motion colors.
y=np.arange(len(cat)); b.barh(y,100*cat.compliance_share_PED_weighted,color=[colors[v] for v in cat.category],edgecolor=INK,lw=.45,height=.69); b.set_yticks(y,cat.category,fontsize=6.3); b.invert_yaxis(); b.set_xlim(0,55); b.set_xlabel('PED-weighted share (%)');
for i,v in enumerate(cat.compliance_share_PED_weighted*100): b.text(v+.6,i,'≈0%' if 0<v<.05 else f'{v:.1f}%',va='center',fontsize=6.5,color=INK)
panel(b,'b')
# c: signed modal contributions, shared motion-class colors.
c.bar(m['mode'],m.dtheta_N1N2C3_deg,color=m['color'],edgecolor=INK,lw=.3,width=.72); c.axhline(0,color=INK,lw=.7); c.set_xticks(range(1,22)); c.tick_params(axis='x',labelsize=5); c.set_xlabel('Vibrational mode'); c.set_ylabel('N1–N2–C3 contribution (°)'); c.text(.97,.97,'total +2.038°',transform=c.transAxes,ha='right',va='top',fontsize=7,color=INK); panel(c,'c')
# d: two actual coordinate fields; arrows behind atomic circles.
d.axis('off'); d.text(-.12,1.04,'d',transform=d.transAxes,fontsize=11,fontweight='bold',va='bottom',color=INK)
sub=gs[1,1].subgridspec(1,2,wspace=.06); d1=fig.add_subplot(sub[0]); d2=fig.add_subplot(sub[1]);
def draw(ax,dx,dy,label,energy):
 xy=geo[['x0_A','y0_A']].to_numpy(); dv=geo[[dx,dy]].to_numpy(); sym=geo.symbol.tolist()
 for i in range(len(xy)):
  for j in range(i):
   dis=np.linalg.norm(xy[i]-xy[j]); cutoff=1.25 if 'H' in (sym[i],sym[j]) else 1.65
   if .6<dis<cutoff: ax.plot(xy[[i,j],0],xy[[i,j],1],color=INK,lw=1.3,zorder=1)
 for p,v in zip(xy,dv): ax.annotate('',xy=p+60*v,xytext=p,arrowprops={'arrowstyle':'->','color':'#377490','lw':1.2,'mutation_scale':8},zorder=2)
 for i,(p,s) in enumerate(zip(xy,sym)):
  ax.scatter(*p,s=62 if s!='H' else 24,facecolor=TEAL if s=='N' else FROST if s=='C' else 'white',edgecolor=INK,lw=.65,zorder=4); ax.text(*p,s,ha='center',va='center',fontsize=5.5 if s!='H' else 4.5,zorder=5,color=INK)
 ax.set_xlim(-2.23,2.38); ax.set_ylim(-1.96,2.30); ax.set_aspect('equal'); ax.axis('off'); ax.set_title(f'{label}\n{energy} kcal mol⁻¹',fontsize=7,pad=3)
draw(d1,'dx_isr1_A','dy_isr1_A','Weighted ISR','0.3023'); draw(d2,'dx_euclid_A','dy_euclid_A','Unweighted','0.4285'); d.text(.5,-.02,'arrows ×60',transform=d.transAxes,ha='center',va='top',fontsize=6.5,color=INK)
# e: the sampled harmonic curves are archived model evaluations, not new QM data.
for key,color,style,label in [('E_isr1_kcal','#5E94B3','-','Collective ISR'),('E_angle_clamp_kcal','#8580B6','-','Relaxed angle clamp'),('E_unweighted_step_kcal','#8095A6','--','Unweighted (model)')]: e.plot(curves.dfminus_e,curves[key],color=color,lw=1.5,ls=style,label=label)
for _,r in ladder[ladder.route.str.contains('QM')].iterrows():
 full=r.route.startswith('ISR-1'); e.scatter(r.property_change_e,r.energy_kcal,marker='o' if full else 's',s=33,facecolor=TEAL,edgecolor=INK,lw=.7,zorder=4)
angle=ladder[ladder.route.str.startswith('angle-only')].iloc[0]; e.scatter(angle.property_change_e,angle.energy_kcal,marker='D',s=30,facecolor='white',edgecolor=INK,lw=.8,zorder=4)
e.scatter([],[],marker='o',s=25,c=TEAL,edgecolor=INK,label='ISR endpoint QM'); e.scatter([],[],marker='s',s=25,c=TEAL,edgecolor=INK,label='Angle-clamp QM'); e.scatter([],[],marker='D',s=25,facecolor='white',edgecolor=INK,label='Angle-only (model)'); e.set_xlabel('Electronic change (e)'); e.set_ylabel('Energy (kcal mol⁻¹)'); e.legend(frameon=False,fontsize=5.5,ncol=2,loc='upper center',columnspacing=.8,handlelength=1.5); panel(e,'e')
# f: source data kept signed, labels rounded to 0.01 meV.
labels=['QM + target','QM − target','First-order (+)','QM odd','QM even']; vals=ip.IP_change_meV.to_numpy(); f.barh(range(5),vals,color=[TEAL,TEAL,ICE,TEAL,TEAL],edgecolor=INK,lw=.4,height=.67); f.set_yticks(range(5),labels,fontsize=6.3); f.invert_yaxis(); f.axvline(0,c=INK,lw=.7); f.set_xlim(-24,9); f.set_xlabel('Vertical IP change (meV)')
for i,v in enumerate(vals): f.text(v+(.35 if v>=0 else -.35),i,f'{v:+.2f}',ha='left' if v>=0 else 'right',va='center',fontsize=6.4,color=INK)
panel(f,'f')
for ext in ('png','pdf','svg'): fig.savefig(HERE/f'Figure_3_final.{ext}',dpi=600,facecolor='white')
plt.close(fig)
