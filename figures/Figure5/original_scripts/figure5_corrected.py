"""Figure 5 from archived tables and the hash-verified forecast transcription."""
from pathlib import Path
import sys
sys.path.insert(0,'<HOME>/Desktop/SI_GEOMETRIES/Pyscf_calc_run/nature_presubmission_archive_verification/verification_scripts/figure_build')
from isr_plot_style import *
from matplotlib.lines import Line2D
from matplotlib.patches import Patch
HERE=Path('<HOME>/Desktop/SI_GEOMETRIES/Pyscf_calc_run/nature_presubmission_archive_verification/corrected_figures/Figure_5')
s=read(5,'fig5_slope_transfer.csv'); fr=read(5,'fig5_frozen_forecasts.csv'); dec=read(5,'fig5_decomposition.csv'); land=read(5,'fig5_tier2_landscape.csv'); conf=read(5,'fig5_t02_conformers.csv'); th=read(5,'fig5_thermal.csv')
fig=plt.figure(figsize=(7.09,9.2),layout='constrained',facecolor='white'); gs=fig.add_gridspec(4,2,height_ratios=[1.05,1.23,.95,.95],width_ratios=[1.07,.93]); a=fig.add_subplot(gs[0,0]); b=fig.add_subplot(gs[0,1]); cs=gs[1,:].subgridspec(1,3,width_ratios=[3.2,1.75,1.55],wspace=.03); c=fig.add_subplot(cs[0]); status=fig.add_subplot(cs[1],sharey=c); ctrl=fig.add_subplot(cs[2],sharey=c); d=fig.add_subplot(gs[2:,0]); e=fig.add_subplot(gs[2,1]); f=fig.add_subplot(gs[3,1])
# a: observed-geometry conditional estimates, with preregistered agreement band.
x=np.linspace(-19,1,300); tol=np.maximum(1,.25*np.abs(x)); a.fill_between(x,x-tol,x+tol,color=ICE,alpha=.16,lw=0); a.plot(x,x,ls='--',lw=.75,c='#8298A8')
for _,r in s.iterrows():
 dev=r.study.startswith('development'); ind=r.system=='T06'; unresolved=r.system=='Q06'; marker='s' if dev else 'D' if ind else '^' if unresolved else 'o'; face='white' if (ind or unresolved) else ICE if dev else TEAL
 a.scatter(r.A_pred_kJmol,r.A_B3LYP_kJmol,s=31,marker=marker,facecolor=face,edgecolor=INK,lw=.8,zorder=3)
 offsets={'T01':(3,5),'T02':(7,10),'T03':(-18,-10),'L21':(-28,12),'P5':(-12,7),'T06':(5,-2),'Q06':(4,5)}
 a.annotate(r.system,(r.A_pred_kJmol,r.A_B3LYP_kJmol),xytext=offsets[r.system],textcoords='offset points',fontsize=5.6,color=INK,arrowprops={'arrowstyle':'-','lw':.4,'color':INK} if r.system in ('T03','L21','T02') else None)
a.text(.97,.05,'band: max(1, 0.25 |A|)',transform=a.transAxes,ha='right',va='bottom',fontsize=5.5,color=INK); a.set_xlim(-19,1); a.set_ylim(-19,2); a.set_xlabel('Conditional prediction A (kJ mol⁻¹)'); a.set_ylabel('Counterfactual QM A (kJ mol⁻¹)')
a.legend(handles=[Line2D([],[],ls='',marker=mk,mfc=fc,mec=INK,ms=4,label=lab) for mk,fc,lab in [('s',ICE,'Development'),('o',TEAL,'Prospective'),('D','white','Indeterminate'),('^','white','Unresolved')]],frameon=False,fontsize=5,loc='upper left',ncol=2,handletextpad=.2,columnspacing=.4); panel(a,'a')
# b: forecast and subsequent QM positions; interval has no midpoint marker.
for i,r in fr.iterrows():
 b.plot([r.forecast_low_kJmol,r.forecast_high_kJmol],[i-.1,i-.1],color='#5E94B3',lw=2.5,solid_capstyle='butt')
 if r.forecast_low_kJmol==r.forecast_high_kJmol: b.scatter(r.forecast_low_kJmol,i-.1,s=32,color=ICE,edgecolor=INK,lw=.7,zorder=3)
 b.scatter(r.qm_kJmol,i+.1,marker='D',s=28,color=TEAL,edgecolor=INK,lw=.7,zorder=3)
 if r.system=='T02': b.text(r.forecast_low_kJmol-.1,i-.23,'[−8.97, −7.26]',ha='right',va='bottom',fontsize=6,color=INK)
 else: b.annotate(f'{r.forecast_low_kJmol:.2f}',(r.forecast_low_kJmol,i-.1),xytext=(4,-5),textcoords='offset points',ha='left',fontsize=6,color=INK)
 b.annotate(f'{r.qm_kJmol:.2f}',(r.qm_kJmol,i+.1),xytext=(-4,2),textcoords='offset points',ha='right',fontsize=6,color=INK)
b.set_yticks(range(3),fr.system); b.set_ylim(2.5,-.6); b.set_xlim(-19,-6.3); b.set_xlabel('Geometry-associated A (kJ mol⁻¹)'); b.legend(handles=[Line2D([],[],marker='o',ls='',mfc=ICE,mec=INK,ms=4,label='Frozen point'),Line2D([],[],ls='-',color='#5E94B3',lw=2,label='Frozen interval'),Line2D([],[],marker='D',ls='',mfc=TEAL,mec=INK,ms=4,label='Subsequent QM')],frameon=False,fontsize=5.2,loc='lower left',ncol=1,handlelength=1.3); panel(b,'b')
# c: all nine decomposition records, one shared row scale; Q06 has its own x scale.
y=np.arange(len(dec)); comps=[('A',ICE),('C',LAV),('R',GRAY)]
def stacked(ax,row,yi):
 pos=neg=0
 for key,color in comps:
  v=row[key]; start=neg if v<0 else pos; ax.barh(yi,v,left=start,height=.7,color=color,edgecolor='white',lw=.5); neg+=min(v,0); pos+=max(v,0)
 ax.scatter(row.N,yi,marker='|',s=100,color=INK,zorder=4)
for i,r in dec.iterrows(): stacked(ctrl if r.system=='Q06' else c,r,i)
c.set_yticks(y[:-1],[f'{r.system} {r.functional}' for _,r in dec.iloc[:-1].iterrows()],fontsize=6); c.set_ylim(len(dec)-.5,-.5); c.set_xlim(-26,6); c.axvline(0,c=INK,lw=.6); c.axvline(-6.66,c='#7894A8',ls='--',lw=.8); c.text(-6.8,-.7,'triazine τ = −6.66',ha='right',fontsize=5.4,color=INK); c.set_xlabel('Signed terms (kJ mol⁻¹); tick = N')
status.axis('off'); verdict={'L21':'E1, development','T01':'E1 certified','T02':'E1, kept pair','T03':'not E1','T06':'indeterminate','Q06':'not E1'}
status.text(.02,1.04,'Geometric γ',transform=status.transAxes,fontsize=6,va='bottom',color=INK); status.text(.49,1.04,'Certification',transform=status.transAxes,fontsize=6,va='bottom',color=INK)
for i,r in dec.iterrows(): status.text(.02,i,('Q06  ' if r.system=='Q06' else '')+f'{r.gamma:.3f}',fontsize=5.9,va='center',color=INK); status.text(.49,i,verdict[r.system] if r.functional=='B3LYP' else 'PBE0 check',fontsize=5.7,va='center',color=INK)
ctrl.set_xlim(-5,51); ctrl.axvline(0,c=INK,lw=.6); ctrl.tick_params(axis='y',left=False,labelleft=False); ctrl.set_title('Q06 B3LYP control',fontsize=6); ctrl.set_xlabel('kJ mol⁻¹',fontsize=6); ctrl.tick_params(axis='x',labelsize=5.5); ctrl.set_xticks([0,25,50]);
c.legend(handles=[Patch(facecolor=col,label=lab) for _,col,lab in [('A',ICE,'A: geometry'),('C',LAV,'C: chemistry'),('R',GRAY,'R: relaxation')]],frameon=False,ncol=3,fontsize=5.4,bbox_to_anchor=(.01,1.01),loc='lower left',handlelength=1,columnspacing=.7); panel(c,'c')
# d: actual normalized results; Q06 is explicitly off-scale at its true x.
tri=land.family.str.startswith('1,2,4'); d.axhspan(-4.25,-1,color=ICE,alpha=.12,lw=0,zorder=0); d.axhline(-1,c=INK,ls='--',lw=.7); d.axvline(.5,c=INK,ls=':',lw=.7)
spots={'T01':(1.13,-3.0),'T02':(.68,-1.92),'T03':(.86,-3.72),'T04':(.36,-2.7),'T05':(.02,.18),'T06':(.13,-2.73),'Q01':(.74,.95),'Q02':(.89,-.57),'Q03':(-.39,2.04),'Q04':(.20,.76),'Q05':(-.30,2.52),'Q06':(.78,3.18),'Q07':(.40,1.18)}
for _,r in land.iterrows():
 yv=r.N_kJmol/abs(r.tau_kJmol); istri=r.family.startswith('1,2,4'); isref=r.id=='Q07'; isoff=r.id=='Q06'; py=2.95 if isoff else yv; screened_e1='E1_CANDIDATE' in str(r.flag)
 d.scatter(r.rho,py,marker='^' if isoff else '*' if isref else 'o' if istri else 's',s=43 if isref else 31,facecolor=(ICE if istri else TEAL) if screened_e1 or isref else 'white',edgecolor=INK,lw=.8,zorder=3,clip_on=False)
 text=f'Q06 +{yv:.2f} (off-scale)' if isoff else r.id
 d.annotate(text,(r.rho,py),xytext=spots[r.id],textcoords='data',ha='center',fontsize=5.3,color=INK,arrowprops={'arrowstyle':'-','lw':.45,'color':INK} if r.id not in () else None)
d.set_xlim(-.58,1.43); d.set_ylim(-4.25,3.6); d.set_xlabel('Structural-coordinate attainment ρ'); d.set_ylabel('N / |τ|'); d.text(.02,.98,'○ triazine   □ pyrimidine\n★ Q07 reference; filled = E1 screen',transform=d.transAxes,ha='left',va='top',fontsize=5.5,color=INK); d.text(.02,.03,'screening flags; not final certification',transform=d.transAxes,ha='left',va='bottom',fontsize=5.5,color=INK); panel(d,'d')
# e: dots instead of bars, kept pair highlighted; all energies are signed.
for i,r in conf.iterrows():
 marker='D' if r.kind=='population' else 'o'; fc=ICE if r.kind=='kept' else TEAL if r.kind=='population' else 'white'; e.scatter(r.N_kJmol,i,marker=marker,s=28,facecolor=fc,edgecolor=INK,lw=.7,zorder=3); e.annotate(f'{r.N_kJmol:.2f}',(r.N_kJmol,i),xytext=(-4,0),textcoords='offset points',ha='right',va='center',fontsize=5.6,color=INK)
e.set_yticks(range(5),['syn-1 / syn-3  (kept)','syn-3 / syn-3','syn-1 / syn-1','syn-3 / syn-1','Boltzmann (elec.)'],fontsize=5.4); e.invert_yaxis(); e.set_xlim(-16.1,-11.0); e.set_xticks([-16,-15,-14,-13,-12,-11]); e.set_xlabel('T02 N (kJ mol⁻¹)'); panel(e,'e')
# f: four temperatures and distinct electronic references.
for k,col in [('T01','#5E94B3'),('T02','#8580B6')]:
 q=th[th.system==k]; f.plot(q.T_K,q.ddG_kJmol,'-o',color=col,markerfacecolor=ICE if k=='T01' else LAV,markeredgecolor=INK,markeredgewidth=.6,markersize=3.5,lw=1,label=k+' ΔΔG'); f.axhline(q.N_electronic_kJmol.iloc[0],c=col,ls='--',lw=.8,label=k+' electronic')
f.set_xlabel('Temperature (K)'); f.set_ylabel('N2−N1 selectivity\n(kJ mol⁻¹)'); f.set_xticks([250,300,350,400]); f.legend(frameon=False,ncol=2,fontsize=5,loc='center right',columnspacing=.6,handlelength=1.5); panel(f,'f')
for ext in ('png','pdf','svg'): fig.savefig(HERE/f'Figure_5_final.{ext}',dpi=600,facecolor='white')
plt.close(fig)
