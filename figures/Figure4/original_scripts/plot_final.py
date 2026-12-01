"""Figure 4 reconstruction from validated archived model and QM tables."""
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from isr_plot_style import *
from matplotlib.lines import Line2D
from matplotlib.patches import Patch
HERE=Path(__file__).resolve().parent
branch=read(4,'fig3_surrogate_branch.csv'); branch=branch[branch.target_eV>0].sort_values('lambda'); poles=read(4,'fig3_poles.csv'); roots=read(4,'fig3_roots.csv'); ends=read(4,'fig3_endpoints.csv'); mg=read(4,'fig3_methylaminyl_guard.csv'); cohort=read(4,'fig3_pole_rule.csv')
fig=plt.figure(figsize=(7.09,7.5),layout='constrained',facecolor='white'); master=fig.add_gridspec(2,1,height_ratios=[1.45,1]); upper=master[0].subgridspec(1,2,width_ratios=[.37,.63],wspace=.22); a=fig.add_subplot(upper[0]); bc=upper[1].subgridspec(2,1,hspace=.10); b=fig.add_subplot(bc[0]); c=fig.add_subplot(bc[1],sharex=b); low=master[1].subgridspec(1,3,width_ratios=[.85,.85,1.30],wspace=.35); d=fig.add_subplot(low[0]); e=fig.add_subplot(low[1]); f=fig.add_subplot(low[2]);
# a: four genuine closure errors; threshold is the frozen 2 meV band.
x=np.arange(2); width=.31
for j,(key,col,label) in enumerate([('isr1_closure_meV',ICE,'ISR-1'),('isr2_closure_meV',LAV,'ISR-2')]):
 for i,r in mg.iterrows():
  val=abs(r[key]); a.bar(i+(j-.5)*width,val,width*.9,facecolor=col,edgecolor=INK,lw=.55,label=label if i==0 else None); a.annotate(f'{val:.2f}',(i+(j-.5)*width,val),xytext=(0,4),textcoords='offset points',ha='center',va='bottom',fontsize=6,color=INK)
a.axhline(2,c=INK,ls='--',lw=.8,label='2 meV'); a.set_yscale('log'); a.set_ylim(.1,150); a.set_xticks(x,['−0.05','+0.05']); a.set_xlabel('Target (eV)'); a.set_ylabel('Absolute QM error (meV)'); a.legend(frameon=False,fontsize=6,loc='upper left'); panel(a,'a')
# b/c: connect points only within the same pole-delimited interval.
polevals=sorted(poles.pole_lambda[(poles.pole_lambda>-12)&(poles.pole_lambda<12)]); lam=branch['lambda'].to_numpy(); split=np.diff(lam)>.02
for p in polevals: split|=(lam[:-1]<p)&(lam[1:]>p)
for idx in np.split(np.arange(len(lam)),np.flatnonzero(split)+1):
 b.plot(lam[idx],(branch.first_order_eV+branch.second_order_eV).to_numpy()[idx],c='#8580B6',lw=1.1); c.plot(lam[idx],branch.torsion_Q1.to_numpy()[idx],c='#8580B6',lw=1.1)
for ax in (b,c):
 for p in polevals: ax.axvline(p,c='#8599AB',lw=.8,ls=':')
 ax.set_xlim(-12,12)
for p,ytext in zip(polevals,[.92,.92]): b.text(p,ytext,f'{p:+.3f}',ha='center',va='top',fontsize=5.5,color=INK,transform=b.get_xaxis_transform())
for targ in (-.05,.05): b.axhline(targ,c=GRAY,lw=.65)
b.plot([-12,12],np.array([-12,12])*mg.kappa_eV_per_lambda.iloc[0],c='#5E94B3',lw=1,ls='--')
for _,r in roots[(roots['lambda']>-12)&(roots['lambda']<12)].sort_values('selected').iterrows():
 selected=bool(r.selected); b.scatter(r['lambda'],r.target_eV,s=27 if selected else 23,facecolors=LAV if selected else 'white',edgecolors=INK,lw=.8,zorder=4)
 if selected: c.scatter(r['lambda'],r.torsion_Q1,s=25,facecolors=LAV,edgecolors=INK,lw=.8,zorder=4)
b.set_ylim(-.25,.25); b.set_ylabel('Model Δω (eV)'); b.tick_params(axis='x',bottom=False,labelbottom=False)
b.legend(handles=[Line2D([],[],color='#8580B6',lw=1,label='Second order'),Line2D([],[],color='#5E94B3',lw=1,ls='--',label='First order'),Line2D([],[],marker='o',ls='',mfc=LAV,mec=INK,ms=4,label='Selected'),Line2D([],[],marker='o',ls='',mfc='white',mec=INK,ms=4,label='Alternative')],frameon=False,ncol=2,fontsize=5.2,loc='lower right',handlelength=1.4,columnspacing=.7)
# Detail of the two genuine positive-target roots; x coordinates are not jittered.
ins=b.inset_axes([.035,.56,.20,.34]); ins.axvline(2.2031349371842626,c=GRAY,lw=.65,ls=':'); near=roots[(roots.target_eV>0)&(roots['lambda']>2.16)&(roots['lambda']<2.24)]
for _,r in near.sort_values('selected').iterrows(): ins.scatter(r['lambda'],r.target_eV,facecolor=LAV if r.selected else 'white',edgecolor=INK,s=19,lw=.7,zorder=3)
ins.set_xlim(2.16,2.24); ins.set_ylim(.047,.053); ins.set_xticks([2.18,2.22]); ins.set_yticks([]); ins.tick_params(labelsize=4.6,length=2); ins.set_title('near + pole',fontsize=5,pad=1)
c.set_ylim(-2,2); c.set_xlabel('Lagrange multiplier λ'); c.set_ylabel('Torsion Q₁ (bohr amu$^{1/2}$)'); panel(b,'b'); panel(c,'c')
# d: harmonic outlines match their corresponding methods; fill indicates QM.
keys=['isr1_harm_kcal','isr1_qm_kcal','isr2_harm_kcal','isr2_qm_kcal','benchmark_qm_kcal']; colors=[ICE,ICE,LAV,LAV,GRAY]; labs=['ISR-1 harm.','ISR-1 QM','ISR-2 harm.','ISR-2 QM','Constrained QM found']; w=.145
for j,(key,color,lab) in enumerate(zip(keys,colors,labs)):
 d.bar(x+(j-2)*w,mg[key],w*.92,facecolor='white' if j in (0,2) else color,edgecolor=['#5E94B3','#5E94B3','#8580B6','#8580B6',INK][j],hatch='///' if j in (0,2) else None,lw=.8,label=lab)
for j,key in [(1,'isr1_qm_kcal'),(3,'isr2_qm_kcal'),(4,'benchmark_qm_kcal')]:
 for i,v in enumerate(mg[key]):
  if j==4: d.text(i+(j-2)*w,v*.5,f'{v:.2f}',ha='center',va='center',fontsize=4.7,color=INK)
  else: d.annotate(f'{v:.2f}',(i+(j-2)*w,v),xytext=(0,3),textcoords='offset points',ha='center',va='bottom',fontsize=4.9,color=INK)
d.set_xticks(x,['−0.05','+0.05']); d.set_xlabel('Target (eV)'); d.set_ylabel('Energy above R0 (kcal mol⁻¹)'); d.set_ylim(0,17.5); d.legend(frameon=False,fontsize=5.3,ncol=1,loc='upper left',handlelength=1.1); panel(d,'d')
# e: absolute rotations are directly calculated from the signed archived values.
methods=['ISR-1','ISR-2','nonlinear constrained QM']
for j,method in enumerate(methods):
 for _,r in ends[ends.method==method].iterrows():
  v=abs(r.mean_methyl_torsion_change_deg); plus=r.target_eV>0; xx=j+(.14 if plus else -.14); e.scatter(xx,v,s=31,facecolor=TEAL if plus else 'white',edgecolor=INK,lw=.8,zorder=3); dx=4 if plus else -4; offset=(dx,4); ha='left' if plus else 'right'; offset=(0,9) if j==0 and not plus else offset; ha='center' if j==0 and not plus else ha; offset=(4,4) if j==2 and not plus else offset; ha='left' if j==2 and not plus else ha; e.annotate(f'{v:.1f}°',(xx,v),xytext=offset,textcoords='offset points',ha=ha,fontsize=5.6,color=INK)
e.set_xticks([0,1,2],['ISR-1','ISR-2','QM\nfound'],fontsize=6); e.set_xlim(-.55,2.55); e.set_ylim(-3,68); e.set_ylabel('Absolute methyl rotation (°)'); e.legend(handles=[Line2D([],[],marker='o',ls='',mfc='white',mec=INK,ms=4,label='−0.05 eV'),Line2D([],[],marker='o',ls='',mfc=TEAL,mec=INK,ms=4,label='+0.05 eV')],loc='upper left',frameon=False,fontsize=5.6); panel(e,'e')
# f: numeric coordinates are never jittered; classification colors, outcome shapes.
cell_colors={'TP':'#8580B6','FN':'#5E94B3','FP':'#8799A8','TN':'#52978F'}; shapes={'PASS':'o','PARTIAL':'s','FAIL':'X'}
for _,r in cohort.iterrows():
 if r.outcome=='NO_QUADRATIC_ROOT': continue
 cell=str(r.cell)[:2]; f.scatter(r.pole_margin,r.condition_number,marker=shapes[r.outcome],s=26,facecolor=cell_colors[cell],edgecolor=INK,lw=.45,zorder=3)
 if r.q2_over_q1>1.5: f.scatter(r.pole_margin,r.condition_number,marker='o',s=68,facecolor='none',edgecolor=INK,lw=.65,zorder=4)
f.axvline(.1,c=INK,ls='--',lw=.7); f.axhline(1000,c=INK,ls='--',lw=.7); f.set_xscale('log'); f.set_yscale('log'); f.set_xlim(1e-8,3); f.set_ylim(3,1e9); f.set_xlabel('Pole margin'); f.set_ylabel('Condition number'); f.set_xticks([1e-8,1e-6,1e-4,1e-2,1],['10⁻⁸','10⁻⁶','10⁻⁴','10⁻²','1']); f.tick_params(labelsize=5.5)
f.text(.30,.97,'TP 6  FN 3  FP 1  TN 5\n1 no-root → fallback',transform=f.transAxes,ha='left',va='top',fontsize=5.2,color=INK)
f.text(.1,.86,'0.10',transform=f.get_xaxis_transform(),ha='center',va='top',fontsize=5,color=INK)
f.text(.68,1000,' 1000',transform=f.get_yaxis_transform(),ha='right',va='bottom',fontsize=5,color=INK)
f.text(.02,-.22,'○ outside: |q₂|/|q₁| > 1.5',transform=f.transAxes,ha='left',va='bottom',fontsize=5.1,color=INK)

# Magnify the densely populated safe/local region, preserving both axes and coordinates.
zoom=f.inset_axes([.035,.40,.36,.29]); zoom.set_xscale('log'); zoom.set_yscale('log')
for _,r in cohort.iterrows():
 if r.outcome=='NO_QUADRATIC_ROOT' or not (.18<=r.pole_margin<=1.25 and 8<=r.condition_number<=2500): continue
 cell=str(r.cell)[:2]; marker_size=(38 if r.target_eV<0 else 11) if r.radical=='pyrazin_2yl' else 17; zoom.scatter(r.pole_margin,r.condition_number,marker=shapes[r.outcome],s=marker_size,facecolor=cell_colors[cell],edgecolor=INK,lw=.6,zorder=3)
 if r.q2_over_q1>1.5: zoom.scatter(r.pole_margin,r.condition_number,marker='o',s=68,facecolor='none',edgecolor=INK,lw=.7,zorder=4)
zoom.axvline(.1,c=INK,ls='--',lw=.6); zoom.axhline(1000,c=INK,ls='--',lw=.6)
zoom.set_xlim(.18,1.25); zoom.set_ylim(8,2500); zoom.set_xticks([.2,.5,1],['0.2','0.5','1']); zoom.set_yticks([10,100,1000],['10','100','1000']); from matplotlib.ticker import NullLocator, NullFormatter
zoom.yaxis.tick_right(); zoom.xaxis.set_minor_locator(NullLocator()); zoom.yaxis.set_minor_locator(NullLocator()); zoom.xaxis.set_minor_formatter(NullFormatter()); zoom.yaxis.set_minor_formatter(NullFormatter()); zoom.xaxis.get_offset_text().set_visible(False); zoom.yaxis.get_offset_text().set_visible(False); zoom.tick_params(labelsize=5,length=2); zoom.set_title('cluster detail',fontsize=5.2,pad=1)
f.legend(handles=[Line2D([],[],marker='o',ls='',mfc=v,mec=INK,ms=4,label=k) for k,v in cell_colors.items()]+[Line2D([],[],marker=mk,ls='',mfc='white',mec=INK,ms=4,label=lab) for mk,lab in [('o','PASS'),('s','PARTIAL'),('X','FAIL')]],loc='lower left',bbox_to_anchor=(0,.04),ncol=2,frameon=False,fontsize=5.2,handletextpad=.3,columnspacing=.5); panel(f,'f')
for ext in ('png','pdf','svg'): fig.savefig(HERE/f'Figure_4_final.{ext}',dpi=600,facecolor='white')
plt.close(fig)
