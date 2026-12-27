"""Editable plots of Munji results. SVG text is live and positions are in score units."""
from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.ticker import FuncFormatter
p=Path(__file__).resolve().parent/'results'
r=pd.read_csv(p/'directional.csv')
s=pd.read_csv(p/'scores.csv').rename(columns={'P1_weighted':'P1'}).set_index('Sample_name')
dark='#172932'; gray='#5D6F78'; teal='#007D80'; rust='#C84C25'; line='#CFD9DC'
plt.rcParams.update({'svg.fonttype':'none','svg.hashsalt':'WP2','font.family':'Liberation Sans','font.size':7,'axes.linewidth':.55,'text.color':dark,'axes.edgecolor':gray,'xtick.color':dark,'ytick.color':dark,'pdf.fonttype':42})
fig=plt.figure(figsize=(7.2,3.79))
Y=-np.arange(12)-.48*(np.arange(12)//3)
def axis(pos,width,limits,ticks,letter,title,subtitle):
    ax=fig.add_axes([pos,.12,width,.704])
    ax.set(xlim=limits,ylim=(Y[-1]-.6,.6),yticks=[],xticks=ticks)
    ax.spines[['left','top','right']].set_visible(False)
    ax.tick_params(length=2,pad=3,labelsize=6.6,width=.55)
    ax.xaxis.set_major_formatter(FuncFormatter(lambda x,pos:f'{x:g}'.replace('-','−')))
    ax.axvline(0,color='#94A6AC',lw=.65,ls=(0,(2,2)),zorder=0)
    for i in [2,5,8]:ax.axhline((Y[i]+Y[i+1])/2,color=line,lw=.45,zorder=0)
    fig.text(pos-.008,.934,letter,weight='bold',size=10)
    fig.text(pos+.016,.935,title,weight='bold',size=7.6)
    fig.text(pos-.005,.884,subtitle,size=6.65,color=gray)
    return ax
A=axis(.187,.169,(-1,1.55),[-1,0,1],'a','P1 by sample','Individual mice')
B=axis(.391,.165,(-4,3.25),[-4,-2,0,2],'b','P1 difference','Mean difference and 95% CI')
E=axis(.595,.168,(-.53,1.09),[-.5,0,.5,1],'c','P1 contributions','Shared denominator')
F=axis(.808,.174,(-.53,1.09),[-.5,0,.5,1],'d','Full reference','Each direction rescaled')
for i,k in r.iterrows():
    y=Y[i]
    if i%3==0:
        A.text(-.55,Y[i+1],{'Epilepsy':'Seizure'}.get(k.Disease,k.Disease),transform=A.get_yaxis_transform(),ha='right',va='center',size=7,weight='bold')
    A.text(-.065,y,k.Stage,transform=A.get_yaxis_transform(),ha='right',va='center',size=6.8)
    for field,off,fill,edge in [('controls',.22,'white',gray),('cases',-.22,dark,dark)]:
        vals=s.loc[k[field].split('|'),'P1'].sort_values().values
        A.scatter(vals,y+off+np.linspace(-.19,.19,len(vals)),s=6,fc=fill,ec=edge,lw=.65,zorder=4)
    B.hlines(y,k.P1_low,k.P1_high,lw=.9,color='#597080')
    B.scatter(k.P1,y,s=14,c=dark,lw=0,zorder=3)
    E.barh(y+.16,k.P1_cortex,height=.26,color=teal)
    E.barh(y-.16,k.P1_ME,height=.26,color=rust)
    for val,off,col,mark in [(k.P1_cortex,.16,teal,'o'),(k.P1_ME,-.16,rust,'D')]:
        E.scatter(val,y+off,s=6,c=col,marker=mark,lw=0,zorder=4)
    F.hlines(y,min(k.L,k.G),max(k.L,k.G),lw=.9,color='#B9C5C7')
    F.scatter(k.L,y,s=14,c=teal,lw=0,zorder=4)
    F.scatter(k.G,y,s=13,c=rust,marker='D',lw=0,zorder=3)
fig.text(.017,.934,'Model',weight='bold',size=7.5)
fig.text(.089,.934,'Stage',weight='bold',size=7.5)
for pos,marker,color,label,filled in [(.193,'o',gray,'Control',False),(.281,'o',dark,'Disease',True),(.605,'o',teal,'Cortex signature ↓',True),(.799,'D',rust,'ME signature ↑',True)]:
    fig.add_artist(Line2D([pos],[.849],transform=fig.transFigure,marker=marker,markersize=3.2,mec=color,mfc=color if filled else 'white',mew=.7))
    fig.text(pos+.011,.849,label,size=6.45,va='center')
fig.text(.268,.012,'P1 score',ha='center',size=7)
fig.text(.684,.012,'Disease − matched control (score units)',ha='center',size=7)
for ext in ['svg','pdf','png']:
    fig.savefig(p.parent/'figures'/('Figure_2.'+ext),dpi=320,metadata={'Date':None} if ext=='svg' else None)
