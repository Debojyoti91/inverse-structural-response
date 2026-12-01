"""Rebuild Figure 1 final. Molecular data are archived; model diagrams are illustrative."""
from pathlib import Path
import sys
import numpy as np
import matplotlib.pyplot as plt
from matplotlib.colors import ListedColormap
import matplotlib.patheffects as pe

HERE = Path('<HOME>/Desktop/SI_GEOMETRIES/Pyscf_calc_run/nature_presubmission_archive_verification/corrected_figures/Figure_1')
sys.path.insert(0, '<HOME>/Desktop/SI_GEOMETRIES/Pyscf_calc_run/nature_presubmission_archive_verification/verification_scripts/figure_build')
from isr_plot_style import ICE, TEAL, LAV, FROST, LILAC, GRAY, INK, read
from matplotlib.colors import to_rgb

BLUE='#477D9C'; GREEN='#48887F'; PURPLE='#7770AE'; GREY='#748799'
plt.rcParams.update({'font.size':7.5, 'axes.labelsize':7.5, 'xtick.labelsize':6.5, 'ytick.labelsize':6.5})
halo=[pe.withStroke(linewidth=2., foreground='white')]

# Archived displacement and its equilibrium geometry; do not recalculate molecular data.
g=read(2,'fig1_geometry.csv'); g=g[g.target_e>0].sort_values('atom')
xy=g[['x0_A','y0_A']].to_numpy(); dq=g[['dx_A','dy_A']].to_numpy(); symbols=g.symbol.tolist()
def molecule(ax, displaced=False):
    for i in range(len(xy)):
        for j in range(i):
            d=np.linalg.norm(xy[i]-xy[j]); cutoff=1.25 if 'H' in (symbols[i],symbols[j]) else 1.65
            if .6<d<cutoff: ax.plot(xy[[i,j],0],xy[[i,j],1],color=INK,lw=1.25,zorder=1)
    if displaced:
        for p,d in zip(xy,dq):
            ax.annotate('',xy=p+60*d,xytext=p,arrowprops=dict(arrowstyle='->',color=BLUE,lw=1.35,mutation_scale=9),zorder=2)
    for p,sym in zip(xy,symbols):
        ax.scatter(*p,s=95 if sym!='H' else 38,facecolor=TEAL if sym=='N' else FROST if sym=='C' else 'white',edgecolor=INK,lw=.8,zorder=3)
        ax.text(*p,sym,ha='center',va='center',fontsize=7 if sym!='H' else 5.4,color=INK,zorder=4)
    ax.set(xlim=(-2.35,2.35),ylim=(-2.35,2.35),aspect='equal'); ax.axis('off')

# Positive-definite illustrative harmonic Hessian, not a molecular calculation.
H=np.array([[1.7,-.8],[-.8,3.1]]); grad=np.array([1.,1.]); target=1.8
assert np.linalg.eigvalsh(H).min()>0
v=np.linalg.solve(H,grad); qstar=target*v/(grad@v); qun=target*grad/(grad@grad)
def energy(q): return .5*q@H@q
assert np.isclose(grad@qstar,target) and np.isclose(grad@qun,target)
assert np.linalg.norm(H@qstar-target/(grad@v)*grad)<1e-12
assert energy(qstar)<energy(qun)

fig=plt.figure(figsize=(7.09,6.2),facecolor='white')
gs=fig.add_gridspec(2,2,left=.075,right=.98,bottom=.09,top=.97,height_ratios=[.72,1.55],width_ratios=[1.35,1],hspace=.20,wspace=.38)
a=fig.add_subplot(gs[0,:]); a.axis('off'); a.text(-.05,1.01,'a',transform=a.transAxes,fontsize=10.5,fontweight='bold',color=INK)
p=a.get_position()
def inset_a(rect): return fig.add_axes([p.x0+rect[0]*p.width,p.y0+rect[1]*p.height,rect[2]*p.width,rect[3]*p.height])
ma=inset_a([.005,.02,.275,.98]); mb=inset_a([.29,.02,.275,.98]); molecule(ma); molecule(mb,True)
a.text(.14,.99,'Reference',ha='center',va='top',fontsize=7.3,color=INK,transform=a.transAxes)
a.text(.43,.03,'ISR displacement · vectors ×60',ha='center',va='bottom',fontsize=6.5,color=INK,transform=a.transAxes)
a.annotate('',xy=(.315,.52),xytext=(.265,.52),xycoords='axes fraction',arrowprops=dict(arrowstyle='->',color=INK,lw=1,mutation_scale=9))
a.text(.29,.59,r'$q$',transform=a.transAxes,ha='center',va='bottom',fontsize=7.5,color=INK)
a.annotate('',xy=(.765,.64),xytext=(.575,.64),xycoords='axes fraction',arrowprops=dict(arrowstyle='->',color=BLUE,lw=1.25,mutation_scale=10))
a.annotate('',xy=(.575,.30),xytext=(.765,.30),xycoords='axes fraction',arrowprops=dict(arrowstyle='->',color=PURPLE,lw=1.25,mutation_scale=10))
a.text(.67,.70,'Forward',ha='center',fontsize=7,color=BLUE,transform=a.transAxes)
a.text(.67,.18,'Inverse',ha='center',fontsize=7,color=PURPLE,transform=a.transAxes)
# The observable is a diagram of a change, not a numerical data plot.
obs=inset_a([.79,.20,.20,.55]); obs.set(xlim=(0,1),ylim=(0,1)); obs.axis('off')
obs.plot([.12,.88],[.22,.22],color=GREY,lw=.7)
obs.plot([.28,.28],[.19,.66],color=GREY,lw=.7,ls=':'); obs.plot([.72,.72],[.19,.66],color=GREY,lw=.7,ls=':')
obs.scatter([.28,.72],[.50,.50],s=36,facecolor=[FROST,TEAL],edgecolor=[BLUE,GREEN],linewidth=.9,zorder=3)
obs.annotate('',xy=(.72,.50),xytext=(.28,.50),arrowprops=dict(arrowstyle='->',color=INK,lw=.8,shrinkA=6,shrinkB=6))
obs.text(.50,.80,r'Observable change $\Delta P$',ha='center',fontsize=7.4,color=INK)
obs.text(.50,.02,'change (schematic)',ha='center',fontsize=6.1,color=GREY)

b=fig.add_subplot(gs[1,0]); b.text(-.125,1.04,'b',transform=b.transAxes,fontsize=10.5,fontweight='bold',color=INK)
b.text(.02,1.025,'Harmonic landscape (model)',transform=b.transAxes,fontsize=7.4,color=INK,va='bottom')
x=np.linspace(-1.1,2.25,500); y=np.linspace(-.8,2.05,500); X,Y=np.meshgrid(x,y)
E=.5*(H[0,0]*X**2+2*H[0,1]*X*Y+H[1,1]*Y**2)
# Discrete, flat color bands; all contours use the same exact quadratic surface.
levels=[0,.3,.6,1.,1.5,2.2,3.1,4.3,9.5]
base=np.array(to_rgb(ICE)); colors=[tuple((1-t)*np.ones(3)+t*base) for t in [.13,.20,.27,.34,.42,.50,.58,.66]]
filled=b.contourf(X,Y,E,levels=levels,cmap=ListedColormap(colors),extend='max')
b.contour(X,Y,E,levels=levels[1:-1],colors='#A4BECF',linewidths=.45,alpha=.8)
# Exact isolines through both feasible endpoints illustrate their different strains.
b.contour(X,Y,E,levels=[energy(qstar)],colors=[BLUE],linewidths=1.0)
b.contour(X,Y,E,levels=[energy(qun)],colors=[GREY],linewidths=1.,linestyles='--')
t=np.linspace(-1.1,2.25,400); b.plot(t,target-t,color=PURPLE,lw=1.45,zorder=4)
b.scatter(0,0,s=28,facecolor='white',edgecolor=INK,lw=1,zorder=6)
for q,col,edge,m in [(qstar,ICE,BLUE,'o'),(qun,LILAC,PURPLE,'s')]:
    b.annotate('',xy=q,xytext=(0,0),arrowprops=dict(arrowstyle='->',color=edge,lw=1.4,mutation_scale=10),zorder=5)
    b.scatter(*q,s=54,marker=m,facecolor=col,edgecolor=edge,lw=1.05,zorder=7)
b.annotate('ISR · lower strain',xy=qstar,xytext=(1.28,.88),fontsize=6.6,color=INK,path_effects=halo,arrowprops=dict(arrowstyle='-',color=INK,lw=.6))
b.annotate('Unweighted · higher strain',xy=qun,xytext=(-.95,1.25),fontsize=6.5,color=INK,path_effects=halo,arrowprops=dict(arrowstyle='-',color=INK,lw=.6))
b.annotate('Equilibrium',xy=(0,0),xytext=(-.87,-.37),fontsize=6.5,color=INK,path_effects=halo,arrowprops=dict(arrowstyle='-',color=INK,lw=.6))
b.text(.99,.97,'Electronic constraint',transform=b.transAxes,fontsize=6.5,color=PURPLE,ha='right',va='top',path_effects=halo)
b.text(.04,.05,r'$q^*=H^{-1}g\,\Delta P\,/\,(g^{T}H^{-1}g)$',transform=b.transAxes,fontsize=7.2,color=INK,path_effects=halo)
b.set(xlim=(-1.1,2.25),ylim=(-.8,2.05),xlabel='Displacement $q_1$ (model units)',ylabel='Displacement $q_2$ (model units)'); b.set_aspect('equal',adjustable='box')
# Compact discrete scale conveys energy ordering without suggesting physical units.
cbax=b.inset_axes([.64,1.045,.34,.020])
cb=fig.colorbar(filled,cax=cbax,orientation='horizontal',ticks=[],extend='max')
cb.outline.set_visible(False)
cbax.text(.5,1.55,'Harmonic strain  →',ha='center',va='bottom',transform=cbax.transAxes,fontsize=6.1,color=INK)

# Distinct illustrations: constraint, independent endpoint, energy branches.
cgs=gs[1,1].subgridspec(3,1,height_ratios=[.66,.72,1.30],hspace=.33)
c1,c2,c3=[fig.add_subplot(cgs[i]) for i in range(3)]
# Align panel letters to the top of the actual contour axes.
fig.canvas.draw()
fig.text(c1.get_position().x0-.045,c1.get_position().y1+.012,'c',fontsize=10.5,fontweight='bold',color=INK,va='baseline')
fig.text(c1.get_position().x0,c1.get_position().y1+.012,'Algebraic attainment',fontsize=7.5,color=INK,va='baseline')
c1.set(xlim=(0,1),ylim=(0,1)); c1.axis('off')
c1.plot([.08,.92],[.42,.42],color=GREY,lw=.8)
c1.plot([.68,.68],[.20,.73],ls='--',color=PURPLE,lw=1)
c1.scatter([.68],[.42],s=48,facecolor=ICE,edgecolor=BLUE,lw=1,zorder=3)
c1.text(.68,.82,'Prescribed target',ha='center',fontsize=6.5,color=PURPLE)
c1.text(.68,.04,'Model response',ha='center',fontsize=6.5,color=BLUE)

c2.set_title('Independent QM closure',loc='left',fontsize=7.5,color=INK,pad=5)
c2.set(xlim=(0,1),ylim=(0,1)); c2.axis('off')
c2.plot([.10,.90],[.36,.36],color=PURPLE,lw=.85,ls='--')
c2.scatter([.54],[.68],s=48,facecolor=TEAL,edgecolor=GREEN,lw=1,zorder=3)
c2.annotate('',xy=(.54,.65),xytext=(.54,.39),arrowprops=dict(arrowstyle='<->',color=INK,lw=.8,mutation_scale=7))
c2.text(.07,.21,'Target',fontsize=6.5,color=PURPLE)
c2.text(.64,.70,'QM endpoint',fontsize=6.5,color=GREEN,va='center')
c2.text(.64,.48,r'$\Delta P_{\mathrm{QM}}-\Delta P_{\mathrm{target}}$',fontsize=6.3,color=INK,va='center')
c2.text(.98,.04,'schematic',ha='right',fontsize=6.3,color=GREY)

c3.set_title('Physical realizability · model',loc='left',fontsize=7.5,color=INK,pad=5)
z=np.linspace(-.55,2.8,400); nonlinear=.55*z*z*(z-2.1)**2+.035*z*z; harmonic=(.55*2.1**2+.035)*z*z
c3.plot(z,harmonic,color=BLUE,lw=1.05,ls='--',label='harmonic'); c3.plot(z,nonlinear,color=PURPLE,lw=1.5,label='nonlinear')
c3.set(xlim=(-.55,2.8),ylim=(0,2.65),xlabel='Conformational coordinate (model)',ylabel='Energy (model)')
c3.set_xticks([0,2.1],['reference','alternative']); c3.set_yticks([])
c3.legend(frameon=False,fontsize=6.2,loc='upper right',handlelength=1.7)
for ax in [b,c3]:
    ax.spines['left'].set_color(INK); ax.spines['bottom'].set_color(INK); ax.tick_params(colors=INK,width=.65,length=2.5)
for ext in ('png','pdf','svg'): fig.savefig(HERE/f'Figure_1_final.{ext}',dpi=600,facecolor='white')
plt.close(fig)
