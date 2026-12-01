"""Extended-data figure renderer. Reads archived source tables; no QM calculations."""
from pathlib import Path
import sys
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from scipy.stats import spearmanr
from mpl_toolkits.axes_grid1.inset_locator import inset_axes
HERE=Path(__file__).resolve().parent; ROOT=HERE.parent; PROJECT=ROOT.parent/'Pyscf_calc_run'/'publication_finalization'/'SOURCE_DATA'
sys.path.insert(0,str(ROOT))
from isr_plot_style import ICE,TEAL,LAV,FROST,LILAC,GRAY,INK
plt.rcParams.update({'font.size':8,'axes.labelsize':8,'xtick.labelsize':7,'ytick.labelsize':7,'axes.titlesize':8.3,'axes.titleweight':'normal','legend.fontsize':6.8,'legend.frameon':False,'svg.fonttype':'none','pdf.fonttype':42})
B='#477D9C'; T='#48887F'; P='#7770AE'; G='#748799'; C='#817595'
colors={'ISR':ICE,'GRADIENT':LAV,'CHEMISTRY':TEAL,'CONTROL':GRAY}
edges={'ISR':B,'GRADIENT':P,'CHEMISTRY':T,'CONTROL':G}
markers={'ISR':'o','GRADIENT':'s','CHEMISTRY':'^','CONTROL':'D'}
roles=['ISR','GRADIENT','CHEMISTRY','CONTROL']; names=['Compliance','Gradient','Chemistry','Control']
def src(i):
 p=PROJECT/('ExtendedData1' if i==1 else f'SuppFig{i-1}'); return pd.read_csv(next(p.glob('*.csv')))
def pp(ax,s): ax.text(-.13,1.04,s,transform=ax.transAxes,fontsize=10,fontweight='bold',color=INK,va='bottom')
def nice(ax): ax.tick_params(length=3,width=.7,colors=INK);ax.spines['left'].set_color(INK);ax.spines['bottom'].set_color(INK)
def mark(ax,x,y,r,filled=True,**kw): ax.scatter(x,y,marker=markers[r],facecolor=colors[r] if filled else 'white',edgecolor=edges[r],linewidth=.9,s=40,zorder=4,**kw)
def legendroles():return [Line2D([],[],marker=markers[r],ls='',mfc=colors[r],mec=edges[r],label=n,ms=6) for r,n in zip(roles,names)]
def out(fig,i):
 for ax in fig.axes: nice(ax)
 for ext in ['png','pdf','svg']: fig.savefig(HERE/f'Extended_Data_Figure_{i:02d}_final.{ext}',dpi=600,facecolor='white')
 plt.close(fig)
def figure(i):
 d=src(i)
 if i==1:
  fig,ax=plt.subplots(figsize=(7.09,3.55),layout='constrained'); cs={'EXH':G,'CHEM':T,'GEOM':P,'ISR':B}; labs={'EXH':'EXH · library','CHEM':'CHEM · chemistry','GEOM':'GEOM · angle','ISR':'ISR · guided'}
  for arm in cs:
   z=d[d.arm==arm]; x=np.r_[0,z.cumulative_alloc_core_h]; y=np.r_[0,z.certified_E1]; ax.step(x,y,where='post',color=cs[arm],lw=1.8,ls={'EXH':'-','CHEM':'--','GEOM':':','ISR':'-.'}[arm],label=labs[arm]); changes=np.flatnonzero(np.diff(y)>0); ax.scatter(x[changes+1],y[changes+1],color=cs[arm],s=30,marker={'EXH':'o','CHEM':'s','GEOM':'^','ISR':'D'}[arm],zorder=3)
  ax.set(xlim=(0,88),ylim=(-.05,2.5),xlabel='Cumulative allocated core-hours',ylabel='Cumulative certified molecules'); ax.set_yticks([0,1,2]);ax.legend(loc='upper left',ncol=2)
  ax.text(.98,.34,'Second certification (core-hours)\nEXH 38.2  ·  CHEM 48.1\nISR 52.6  ·  GEOM 68.8',transform=ax.transAxes,ha='right',va='top',fontsize=7.2,color=INK);ax.text(.98,.08,'Descriptive replay · 6 candidates',transform=ax.transAxes,ha='right',fontsize=7,color=G)
 elif i==2:
  fig,axs=plt.subplots(1,2,figsize=(7.09,3.7),sharey=True,layout='constrained')
  for ax,mol,letter in zip(axs,['acrolein','vinylacetylene'],'ab'):
   z=d[d.molecule==mol];ax.axhspan(-2,2,color=ICE,alpha=.18,lw=0);ax.axhline(0,color=INK,lw=.65)
   for _,r in z.iterrows():
    x=(0 if r.target_eV<0 else 1)+{'ISR':-.27,'GRADIENT':-.09,'CHEMISTRY':.09,'CONTROL':.27}[r.role]; mark(ax,x,r.signed_target_error_meV,r.role,r.primary_success)
   ax.set(xlim=(-.5,1.5),xticks=[0,1],xticklabels=['−25 meV','+25 meV'],xlabel='Electronic target',title=mol.capitalize());pp(ax,letter)
  # Magnified vinylacetylene tolerance range; all observations stay at their archive coordinates.
  ia=axs[1].inset_axes([.12,.10,.76,.40]); ia.axhspan(-2,2,color=ICE,alpha=.18,lw=0);ia.axhline(0,color=INK,lw=.6)
  for r in d[d.molecule=='vinylacetylene'].itertuples():
   x=(0 if r.target_eV<0 else 1)+{'ISR':-.27,'GRADIENT':-.09,'CHEMISTRY':.09,'CONTROL':.27}[r.role];mark(ia,x,r.signed_target_error_meV,r.role,bool(r.primary_success))
  ia.set(xlim=(-.5,1.5),ylim=(-2.3,2.3),xticks=[0,1],xticklabels=['−','+'],yticks=[-2,0,2]);ia.tick_params(labelsize=6,length=2);ia.text(.98,.95,'Tolerance region',ha='right',va='top',transform=ia.transAxes,fontsize=6,color=G)
  axs[0].set_ylabel('QM − target (meV)');axs[0].text(.98,.98,'±2 meV tolerance',transform=axs[0].transAxes,ha='right',va='top',fontsize=6.5,color=G);fig.legend(handles=legendroles()+[Line2D([],[],marker='o',ls='',mfc='white',mec=INK,label='Target miss',ms=6)],loc='outside lower center',ncol=5);fig.suptitle('')
 elif i==3:
  fig,(a,b)=plt.subplots(1,2,figsize=(7.09,3.7),layout='constrained',gridspec_kw={'width_ratios':[1.4,1]});z=d[d.figure=='F2a']
  for j,r in enumerate(z.itertuples()):
   a.plot([j,j],[r.ISR_abs_error_meV,r.gradient_abs_error_meV],color=GRAY,lw=1.3);mark(a,j,r.ISR_abs_error_meV,'ISR',bool(r.ISR_success));mark(a,j,r.gradient_abs_error_meV,'GRADIENT',bool(r.gradient_success))
  a.axhline(2,color=G,ls='--',lw=.9);a.text(3.4,2.3,'2 meV',ha='right',fontsize=7,color=G);a.set_yscale('log');a.set_ylim(1e-4,20);a.set_xticks(range(4),['Acrolein\n−','Acrolein\n+','Vinylacet.\n−','Vinylacet.\n+']);a.set_ylabel('Absolute target error (meV)');a.set_xlabel('Molecule and target sign')
  z=d[d.figure=='F2b'];labs=['Compliance','Gradient','Chemistry','Chemistry\nalternative']
  for j,r in enumerate(z.itertuples()):
   b.bar(j,r.primary_successes_of_4,color=[ICE,LAV,TEAL,GRAY][j],edgecolor=[B,P,T,G][j],width=.68);b.text(j,r.primary_successes_of_4+.10,f'{int(r.primary_successes_of_4)}/4',ha='center',fontsize=8)
  b.set(ylim=(0,4.7),ylabel='Successful selections (of 4)',xticks=range(4),xticklabels=labs);b.set_yticks(range(5));pp(a,'a');pp(b,'b');fig.legend(handles=legendroles()[:2]+[Line2D([],[],marker='o',ls='',mfc='white',mec=INK,label='Target miss',ms=6)],loc='outside lower center',ncol=3)
 elif i==4:
  fig,(a,b)=plt.subplots(1,2,figsize=(7.09,3.7),layout='constrained');z=d[d.figure=='F3a'];a.plot([0,2.4],[0,2.4],ls='--',color=G,lw=.8)
  def parity(ax,rows):
   for r in rows.sort_values('target_eV',ascending=False).itertuples():
    mark(ax,r.harmonic_predicted_kcal,r.QM_deformation_kcal,r.role,bool(r.primary_success))
    if r.target_eV<0: ax.scatter(r.harmonic_predicted_kcal,r.QM_deformation_kcal,marker=markers[r.role],s=82,facecolors='none',edgecolors=edges[r.role],linewidth=.8,zorder=5)
  parity(a,z)
  ia=a.inset_axes([.14,.57,.40,.40]);ia.plot([0,.58],[0,.58],ls='--',color=G,lw=.7);parity(ia,z);ia.set(xlim=(0,.58),ylim=(0,.58),xticks=[0,.25,.5],yticks=[0,.25,.5]);ia.tick_params(labelsize=6,length=2);ia.text(.02,1.02,'Low-energy detail',transform=ia.transAxes,va='bottom',fontsize=6,color=G)
  a.set(xlim=(0,2.2),ylim=(0,2.3),xlabel='Harmonic prediction (kcal mol⁻¹)',ylabel='QM deformation (kcal mol⁻¹)');a.set_aspect('equal')
  z=d[d.figure=='F3b'];cells=[('acrolein',-.025),('acrolein',.025),('vinylacetylene',-.025),('vinylacetylene',.025)]
  for j,(mol,sign) in enumerate(cells):
   rows=z[(z.molecule==mol)&(z.target_eV==sign)]
   for k,r in enumerate(rows.itertuples()):
    x=j+(k-1.5)*.16
    if pd.notna(r.QM_deformation_kcal_plotted): mark(b,x,r.QM_deformation_kcal_plotted,r.role)
    else:pass
  b.set(xticks=range(4),xticklabels=['Acro.\n−','Acro.\n+','Vinyl.\n−','Vinyl.\n+'],ylim=(0,.65),ylabel='QM deformation (kcal mol⁻¹)',xlabel='Target-attaining states');b.text(.98,.98,'Acrolein: gradient and other\ncomparisons unavailable (target miss)',ha='right',va='top',transform=b.transAxes,fontsize=6.8,color=INK)
  pp(a,'a');pp(b,'b');fig.legend(handles=legendroles()+[Line2D([],[],marker='o',ls='',mfc='white',mec=INK,label='Target miss',ms=6),Line2D([],[],marker='o',ls='',mfc='none',mec=INK,label='Outer ring: negative target',ms=8)],loc='outside lower center',ncol=3)
 elif i==5:
  fig,(a,b)=plt.subplots(1,2,figsize=(7.09,3.7),layout='constrained',gridspec_kw={'width_ratios':[1.15,1]});z=d[d.figure=='F5a'];labs=['Reused reference + IP gradient','Reused Hessian stencils','Fresh references (2)','Candidate evaluations (16)','Replicas (4)']
  for j,r in enumerate(z.itertuples()):a.barh(j,r.allocated_core_h,color=[GRAY,FROST,TEAL,ICE,LAV][j],edgecolor=[G,G,T,B,P][j],height=.62);a.text(r.allocated_core_h+.025,j,f'{r.allocated_core_h:.3f}',va='center',fontsize=7)
  a.set(yticks=range(5),yticklabels=labs,xlim=(0,2.65),xlabel='Allocated core-hours');a.invert_yaxis();a.axhline(1.5,color=GRAY,lw=.8,ls='--');fresh=z.allocated_core_h.iloc[2:].sum();a.text(.98,.98,f'Fresh campaign total: {fresh:.4f} core-h',transform=a.transAxes,ha='right',va='top',fontsize=6.3,color=INK);z=d[d.figure=='F5b']
  for j,r in enumerate(z.itertuples()):b.scatter(j,r.abs_IP_difference_eV,facecolor=ICE if 'd1_' in r.replica else LAV,edgecolor=B if 'd1_' in r.replica else P,s=42,zorder=3)
  b.axhline(2e-4,ls='--',color=P,lw=.9,label='Replica: 2 × 10⁻⁴ eV');b.axhline(2e-3,ls=':',color=G,lw=1,label='Primary: 2 × 10⁻³ eV');b.set_yscale('log');b.set_ylim(5e-11,1e-2);b.set(xticks=range(4),xticklabels=['Acro.\nISR','Acro.\ngrad.','Vinyl.\nISR','Vinyl.\ngrad.'],ylabel='|IP replica − primary| (eV)');b.legend(loc='center right');pp(a,'a');pp(b,'b')
 elif i==6:
  fig,(a,b,c)=plt.subplots(1,3,figsize=(7.09,4),layout='constrained',gridspec_kw={'width_ratios':[1.3,1,1]});z=d[d.figure=='F4a'];a.axhspan(-2,2,color=ICE,alpha=.18);a.axhline(0,color=G,lw=.7)
  for j,r in enumerate(z.itertuples()):
   a.bar(j-.18,r.even_part_meV,width=.34,color=ICE if j<4 else TEAL,edgecolor=B if j<4 else T,lw=.7);a.bar(j+.18,r.odd_part_minus_25meV_meV,width=.34,color='white',edgecolor=B if j<4 else T,lw=.9)
  a.set(xticks=range(8),xticklabels=['A '+v if j<4 else 'V '+v for j,v in enumerate(z.actuator)],ylabel='IP response component (meV)');a.tick_params(axis='x',rotation=60,labelsize=6.1);a.text(.01,1.02,'A: acrolein   V: vinylacetylene',transform=a.transAxes,fontsize=6.2,color=G,va='bottom');a.legend(handles=[plt.Rectangle((0,0),1,1,fc=ICE,ec=B,label='Even'),plt.Rectangle((0,0),1,1,fc='white',ec=B,label='Odd − 25 meV')],loc='lower right')
  z=d[d.figure=='F4b'];rho=spearmanr(z.harmonic_predicted_kcal,z.abs_even_part_meV).statistic
  for j,r in enumerate(z.itertuples()):b.scatter(r.harmonic_predicted_kcal,r.abs_even_part_meV,s=36,marker='o' if r.molecule=='acrolein' else 's',fc=ICE if r.molecule=='acrolein' else TEAL,ec=B if r.molecule=='acrolein' else T)
  b.set_xscale('log');b.set_yscale('log');b.set(xlabel='Harmonic energy (kcal mol⁻¹)',ylabel='|Even IP response| (meV)');b.text(.05,.95,f'Spearman ρ = {rho:.2f}\nexploratory, n = 8',transform=b.transAxes,va='top',fontsize=6.5)
  z=d[d.figure=='F4c'].sort_values('tolerance_meV');b.text(.98,.04,'○ Acrolein  □ Vinylacetylene',transform=b.transAxes,ha='right',fontsize=6.1,color=G)
  # Determine exact success-count changes from the archived paired target errors.
  pairs=src(3).query("figure == 'F2a'");events=np.unique(np.r_[1.,pairs.ISR_abs_error_meV,pairs.gradient_abs_error_meV,20.]);events=events[(events>=1)&(events<=20)]
  ds=[((pairs.ISR_abs_error_meV<=t).sum()-(pairs.gradient_abs_error_meV<=t).sum())/4 for t in events]
  assert np.allclose([((pairs.ISR_abs_error_meV<=t).sum()-(pairs.gradient_abs_error_meV<=t).sum())/4 for t in z.tolerance_meV],z.D_S_full_universe_target_only)
  c.step(events,ds,where='post',color=B,lw=1.6,label='Original universe');c.step(z.tolerance_meV,z.D_S_bond_only,where='post',color=P,ls='--',lw=1.4,label='Bonded only · archived');c.axvline(2,color=G,ls=':',lw=1,label='Frozen 2 meV');c.set_xscale('log');c.set(xlabel='Tolerance (meV)',ylabel='Success difference $D_S$',ylim=(-.08,.65));c.legend(loc='upper right',fontsize=6.3)
  for ax,l in zip((a,b,c),'abc'):pp(ax,l)
 elif i==7:
  fig,axs=plt.subplots(1,2,figsize=(7.09,3.8),sharey=True,layout='constrained')
  for ax,mol,l in zip(axs,['acrolein','vinylacetylene'],'ab'):
   for r in (.01,.03,.1,.3):
    xx=np.geomspace(1,120,200);ax.plot(xx,r*xx,color=GRAY,lw=.8);ax.text(115,r*115,f'{r:g}',fontsize=6,color=G,ha='right',va='bottom')
   ax.axhline(2,color=G,ls='--',lw=.8)
   for r in d[d.molecule==mol].sort_values('target_eV',ascending=False).itertuples():
    ax.scatter(r.harmonic_strain_meV,r.abs_chord_quadratic_meV,marker=markers[r.role],s=27 if r.target_eV>0 else 105,facecolor=colors[r.role] if r.target_eV>0 else 'none',edgecolor=edges[r.role],linewidth=1.15,zorder=4)
   ax.set_xscale('log');ax.set_yscale('log');ax.set(xlim=(1,120),ylim=(.005,40),xlabel='Harmonic strain (meV)',title=mol.capitalize());pp(ax,l)
  axs[0].set_ylabel('|Second-order IP term| (meV)');axs[0].text(.05,.62,'2 meV',transform=axs[0].transAxes,fontsize=6.4,color=G);axs[1].text(.04,.96,'Lines: |ρ| = curvature / strain',transform=axs[1].transAxes,va='top',fontsize=6.4,color=G)
  fig.legend(handles=legendroles()+[Line2D([],[],marker='o',ls='',mfc='white',mec=INK,label='Negative target',ms=6),Line2D([],[],marker='o',ls='',mfc=GRAY,mec=INK,label='Positive target',ms=6)],loc='outside lower center',ncol=3)
 elif i==8:
  fig,ax=plt.subplots(figsize=(7.09,4.0),layout='constrained');ax.axhspan(-2,2,color=ICE,alpha=.18);ax.axhline(0,color=G,lw=.7)
  phase4=ROOT.parent/'Pyscf_calc_run'/'publication_finalization'/'REPRODUCIBILITY_PACKAGE'/'archive_mirror'/'stage32_isr_comparative_benchmark'/'phase4_mechanism_generalization'
  signed=pd.concat([pd.read_csv(phase4/'ACROLEIN_RESPONSE_DATA.csv'),pd.read_csv(phase4/'VINYLACETYLENE_RESPONSE_DATA.csv')],ignore_index=True)
  families=list(d[['molecule','actuator']].drop_duplicates().itertuples(index=False,name=None));ests=list(d.estimator.unique());ms=['o','s','^','D'];xs=[-.27,-.09,.09,.27]
  for k,(mol,act) in enumerate(families):
   z=d[(d.molecule==mol)&(d.actuator==act)]
   for j,e in enumerate(ests):
    vals=z[z.estimator==e].value_meV.to_numpy()
    for n,v in enumerate(vals):
     dx=(n-(len(vals)-1)/2)*.09 if len(vals)>1 else 0
     face=ICE if mol=='acrolein' else TEAL
     if j==3:
      matches=signed[(signed.molecule==mol)&(signed.actuator==act)&np.isclose(signed.chord_quadratic_b_eV*1000,v,rtol=1e-10,atol=1e-10)];assert len(matches)==1
      if matches.target_eV.iloc[0]<0: face='white'
     ax.scatter(k+xs[j]+dx,v,marker=ms[j],s=30,facecolor=face,edgecolor=B if mol=='acrolein' else T,lw=.85,zorder=3)
  ax.set(xticks=range(8),xticklabels=[('A ' if m=='acrolein' else 'V ')+a for m,a in families],ylabel='Electronic second-order term (meV)');ax.tick_params(axis='x',rotation=45);ax.text(.02,.96,'A: acrolein   V: vinylacetylene   ·   band: ±2 meV',transform=ax.transAxes,va='top',fontsize=7,color=G)
  labels=['Endpoint even','Scaled midpoint even','Four-point fit'];fig.legend(handles=[Line2D([],[],ls='',marker=m,mfc=FROST,mec=INK,ms=6,label=l) for m,l in zip(ms,labels)]+[Line2D([],[],ls='',marker='D',mfc='white',mec=INK,ms=6,label='Chord − target'),Line2D([],[],ls='',marker='D',mfc=FROST,mec=INK,ms=6,label='Chord + target')],loc='outside lower center',ncol=3)
 elif i==9:
  fig,axs=plt.subplots(2,1,figsize=(7.09,5.0),layout='constrained',sharey=True)
  for ax,mol,l in zip(axs,['acrolein','vinylacetylene'],'ab'):
   acts=d[d.molecule==mol].actuator.unique();z=d[(d.molecule==mol)&(d.actuator==acts[0])].sort_values('mode');x=np.arange(len(z))
   for j,act in enumerate(acts):
    rows=d[(d.molecule==mol)&(d.actuator==act)].sort_values('mode');ax.bar(x+(-.19 if j==0 else .19),100*rows.energy_fraction_pred,width=.37,color=ICE if j==0 else LAV,edgecolor=B if j==0 else P,lw=.5,label=f'{act} · '+('compliance' if j==0 else 'gradient'))
   for j,act in enumerate(acts):
    rows=d[(d.molecule==mol)&(d.actuator==act)].sort_values('mode').reset_index(drop=True)
    for k in rows.energy_fraction_pred.nlargest(2).index:
     val=100*rows.loc[k,'energy_fraction_pred'];ax.annotate(f'{val:.0f}%',(k+(-.19 if j==0 else .19),val),xytext=(0,3),textcoords='offset points',ha='center',fontsize=6.2,color=B if j==0 else P)
   ax.set(xticks=x,xticklabels=[str(round(v)) for v in z.frequency_cm1],ylabel='Harmonic strain share (%)',title=mol.capitalize());ax.tick_params(axis='x',rotation=90,labelsize=6);ax.set_ylim(0,90);ax.legend(loc='upper left',ncol=2,fontsize=6.4);pp(ax,l)
  axs[-1].set_xlabel('Mode frequency (cm⁻¹; equally spaced categories)')
 elif i==10:
  fig,(a,b)=plt.subplots(1,2,figsize=(7.09,4.5),layout='constrained',gridspec_kw={'width_ratios':[1,1.35]});z=d[d.figure=='P4-4a']
  for r in z.itertuples():
   if r.radical=='acrolein_QM_IP': a.scatter(r.competitive_E_range_ratio,r.competitive_abs_rho_range_ratio,marker='*',s=95,facecolor=TEAL,edgecolor=T,zorder=5)
   else:a.scatter(r.competitive_E_range_ratio,r.competitive_abs_rho_range_ratio,s=43,facecolor=ICE if r.ISR_is_min_abs_t2==True else 'white',edgecolor=B,zorder=4)
  a.set_yscale('log');a.set(xlabel='Competitive strain range (max/min)',ylabel='Competitive |ρ| range (max/min)',xlim=(1,2.2));fig.legend(handles=[Line2D([],[],marker='o',ls='',mfc=ICE,mec=B,label='Lowest strain also lowest |second-order term|',ms=6),Line2D([],[],marker='o',ls='',mfc='white',mec=B,label='Other radical',ms=6),Line2D([],[],marker='*',ls='',mfc=TEAL,mec=T,label='Acrolein · independent QM IP',ms=8)],loc='outside lower center',fontsize=6,ncol=3)
  z=d[d.figure=='P4-4b'].sort_values('spearman_abs_rho_vs_retention');b.axvline(-.8,color=P,ls='--',lw=1);b.axvline(0,color=G,lw=.7)
  chem_names={'12difluoroethyl':'1,2-difluoroethyl','2_fluoroethyl_oxidanyl':'2-fluoroethyl oxidanyl','methylsulfanyl_methyl':'methylsulfanylmethyl','n_methylformamidyl':'N-methylformamidyl','2hydroxy_ethyl':'2-hydroxyethyl'}
  b.scatter(z.spearman_abs_rho_vs_retention,range(len(z)),s=29,facecolor=ICE,edgecolor=B);b.set(yticks=range(len(z)),yticklabels=[chem_names.get(x,x.replace('_',' ')) for x in z.radical],xlabel='Within-radical Spearman ρ',xlim=(-1.1,1.1));b.tick_params(axis='y',labelsize=6.4);b.text(.98,.03,'Dashed: −0.8, QM IP comparison',transform=b.transAxes,ha='right',va='bottom',fontsize=6.3,color=P);pp(a,'a');pp(b,'b')
 out(fig,i)
if __name__=='__main__':
 for i in (map(int,sys.argv[1:]) if len(sys.argv)>1 else range(1,11)):figure(i)
