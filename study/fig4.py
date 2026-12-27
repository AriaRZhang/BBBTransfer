"""Figure 4. No mouse-level error bars."""
from pathlib import Path
import matplotlib as mpl
mpl.use('Agg')
import matplotlib.pyplot as plt
import pandas as pd
import numpy as np
from matplotlib.lines import Line2D
from matplotlib.ticker import FuncFormatter
out=Path(__file__).resolve().parent/'results'
d=pd.read_csv(out/'Figure3_contrasts.csv')
mpl.rcParams.update({'font.family':'Liberation Sans','font.size':7,'svg.fonttype':'none','svg.hashsalt':'AGE-WP2','axes.linewidth':.5})
navy='#172932'; muted='#4d616d';teal='#007D80';orange='#C84C25';blue='#385B88';light='#c5cfd3'
fig=plt.figure(figsize=(7.2,3.46))
def label(x,y,t,size=7,color=navy,bold=False,align='left'):
    fig.text(x,y,t,fontsize=size,color=color,weight='bold' if bold else 'normal',ha=align,va='center')
def bar(l,b,w,h,ticks,lim,yp):
    ax=fig.add_axes([l,b,w,h])
    ax.set(xlim=lim,ylim=yp,xticks=ticks,yticks=[])
    ax.spines[['left','top','right']].set_visible(False)
    ax.spines['bottom'].set_color(muted)
    ax.tick_params(axis='x',length=2,width=.45,labelsize=6.6,colors=muted,pad=2)
    ax.xaxis.set_major_formatter(FuncFormatter(lambda v,i:f'{v:g}'.replace('-','−')))
    ax.axvline(0,ls=(0,(2,2)),lw=.65,color='#8B9AA1',zorder=0)
    return ax
label(.01,.953,'a',10,bold=True)
label(.04,.953,'P1 score',8,bold=True)
label(.516,.953,'b',10,bold=True)
label(.546,.953,'Full reference',8,bold=True)
label(.04,.881,'All 2,034 cells, grouped by plate format',7,muted)
label(.546,.881,'Cortex and ME scaled separately',7,muted)
A=bar(.145,.635,.327,.19,[-.1,0,.1,.2,.3,.4,.5],(-.10,.50),(-.58,1.58))
B=bar(.647,.635,.327,.19,[-.1,0,.1,.2,.3,.4,.5],(-.10,.50),(-.58,1.58))
for i,row in enumerate(d[d.analysis=='all_cells'].itertuples()):
    y=1-i
    for ax in [A,B]:
        ax.text(-.04,y,['384-well','96-well'][i],ha='right',va='center',transform=ax.get_yaxis_transform(),color=navy)
    A.hlines(y,0,row.P1,color=blue,lw=1.4)
    A.scatter(row.P1,y,s=21,color=blue,zorder=4,edgecolors='none')
    A.text(row.P1+.021,y,f'{row.P1:+.3f}'.replace('-','−'),va='center',size=6.7,color=blue)
    B.hlines(y,row.L,row.G,color=light,lw=1.3)
    B.scatter(row.L,y,s=21,color=teal,edgecolors='none',zorder=4)
    B.scatter(row.G,y,s=18,color=orange,marker='D',edgecolors='none',zorder=3)
label(.31,.535,'Aged − young (P1)',7,muted,align='center')
def key(x,y,c,mark,txt):
    fig.add_artist(Line2D([x],[y],marker=mark,color=c,markersize=3.9,markeredgewidth=0,transform=fig.transFigure))
    label(x+.014,y,txt,6.9,c)
key(.593,.535,teal,'o','Cortex signature decrease (L)')
key(.818,.535,orange,'D','ME signature increase (G)')
label(.01,.444,'c',10,bold=True)
label(.04,.444,'Sensitivity of the 96-well P1 contrast',8,bold=True)
label(.975,.444,'Aged − young (P1)',7,muted,align='right')
C=bar(.493,.087,.48,.30,[-.1,0,.1,.2,.3,.4],(-.10,.40),(-.6,4.6))
for i,(k,t) in enumerate([('all_cells','All 96-well cells'),('shared_genes','Genes scored in both studies'),('equal_cell_weight','Equal weight per cell'),('marker_proxy','Marker-defined subset'),('omit_old_CRE_fixed_scale','Excluding old_CRE cells, original scale')]):
    r=d[(d.analysis==k)&(d.stratum=='original_96')].iloc[0]
    y=4-i
    C.text(-.96,y,t,transform=C.get_yaxis_transform(),ha='left',va='center',size=7,color=navy,weight='bold' if i==0 else 'normal')
    C.text(-.063,y,f'{r.P1:+.3f}'.replace('-','−'),transform=C.get_yaxis_transform(),ha='right',va='center',size=7,color=blue)
    C.hlines(y,0,r.P1,color=blue,lw=1)
    C.scatter(r.P1,y,marker='o',s=14,fc=blue if i==0 else 'white',ec=blue,lw=.85,zorder=4)
for ext in ['svg','pdf','png']:
    fig.savefig(out.parent/'figures'/('Figure_4.'+ext),dpi=320,metadata={'Date':None} if ext=='svg' else None)
