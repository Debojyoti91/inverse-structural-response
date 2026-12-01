from pathlib import Path
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
ROOT=Path('<HOME>/Desktop/SI_GEOMETRIES/Pyscf_calc_run/nature_presubmission_archive_verification/corrected_figures')
ICE='#9CCBE5'; TEAL='#9FD5CF'; LAV='#B9B5E3'; FROST='#C9D9E9'; LILAC='#D9C7E8'; GRAY='#B7C6D4'; INK='#344054'
plt.rcParams.update({'font.family':'sans-serif','font.sans-serif':['DejaVu Sans','Arial','Helvetica'],'font.size':8,'axes.labelsize':8,'xtick.labelsize':7,'ytick.labelsize':7,'axes.spines.top':False,'axes.spines.right':False,'svg.fonttype':'none','pdf.fonttype':42,'axes.labelweight':'normal','figure.facecolor':'white'})
def read(n,f): return pd.read_csv(ROOT/f'Figure_{n}'/f)
def panel(ax,s): ax.text(-.13,1.04,s,transform=ax.transAxes,fontsize=11,fontweight='bold',va='bottom')
def save(fig,n):
 for ext in ('png','pdf','svg'): fig.savefig(ROOT/f'Figure_{n}'/f'Figure_{n}.{ext}',dpi=600,facecolor='white')
 plt.close(fig)
def mol(ax,df,dx,dy,scale=60):
 xy=df[['x0_A','y0_A']].to_numpy(); sym=df.symbol.tolist()
 for i in range(len(xy)):
  for j in range(i):
   dist=np.linalg.norm(xy[i]-xy[j]); cutoff=1.25 if 'H' in (sym[i],sym[j]) else 1.65
   if .6<dist<cutoff: ax.plot(xy[[i,j],0],xy[[i,j],1],color=INK,lw=1,zorder=1)
 for (x,y),s in zip(xy,sym):
  ax.scatter(x,y,s=100 if s!='H' else 40,facecolor=TEAL if s=='N' else (FROST if s=='C' else 'white'),edgecolor=INK,lw=.7,zorder=3); ax.text(x,y,s,ha='center',va='center',fontsize=6,zorder=4)
 for (x,y),u,v in zip(xy,df[dx],df[dy]): ax.annotate('',xy=(x+scale*u,y+scale*v),xytext=(x,y),arrowprops={'arrowstyle':'->','color':'#376985','lw':1},zorder=2)
 ends=xy+scale*df[[dx,dy]].to_numpy(); extent=np.vstack([xy,ends]); lo=extent.min(axis=0); hi=extent.max(axis=0); pad=.18; ax.set_xlim(lo[0]-pad,hi[0]+pad); ax.set_ylim(lo[1]-pad,hi[1]+pad); ax.set_aspect('equal'); ax.axis('off')
