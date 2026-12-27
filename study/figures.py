"""Build the study diagrams directly from the release tables."""
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle
from matplotlib.lines import Line2D
import pandas as pd
base=Path(__file__).resolve().parent
p=base/'results'
out=base/'figures'
out.mkdir(exist_ok=True)
navy='#152E3E';grey='#4C6572';line='#CBD9DF';teal='#007879';red='#BA4B22';blue='#415C9A';gold='#F2BD47'
plt.rcParams.update({'font.family':'Liberation Sans','font.size':7.5,'svg.fonttype':'none','svg.hashsalt':'BiB1','pdf.fonttype':42,'text.color':navy,'axes.edgecolor':line,'xtick.color':grey,'ytick.color':grey,'axes.linewidth':.55})
def text(x,y,s,size=7.5,c=navy,b=False,ha='left'):
    fig.text(x,y,s,fontsize=size,color=c,weight='bold' if b else 'normal',ha=ha,va='center')
def rule(x,y,x2,y2,c=line,lw=.6):
    fig.add_artist(Line2D([x,x2],[y,y2],color=c,lw=lw,transform=fig.transFigure,solid_capstyle='butt'))
def block(x,y,w,h,c):
    fig.add_artist(Rectangle((x,y),w,h,color=c,transform=fig.transFigure,lw=0))
def panel(x,y,l,s):
    text(x,y,l,10.5,navy,True);text(x+.033,y,s,8.6,navy,True)
def save(name):
    for ext in ['svg','pdf','png']:
        fig.savefig(out/(name+'.'+ext),dpi=350,metadata={'Date':None} if ext=='svg' else None)
    plt.close(fig)
cov=pd.read_csv(p/'coverage.csv')
d=pd.read_csv(p/'directional.csv')
tab=pd.read_csv(p/'comparison.csv').query("set=='P1'").set_index('method')
fig=plt.figure(figsize=(7.15,3.98))
panel(.012,.958,'a','Reference and transfer cohorts')
for x,a,b,c,k in [(.015,'Physiological reference','26 regional pools','Cortex and ME · GSE160519',teal),(.351,'Disease contrasts','52 individual mice','4 models · GSE95401',blue),(.68,'Ageing aggregates','2,034 cells','2 plate formats · GSE146395',red)]:
    rule(x,.886,x+.302,.886,k,1.7)
    text(x,.826,a,7.6,k,True);text(x,.754,b,11,navy,True);text(x,.689,c,7,grey)
rule(.013,.624,.987,.624)
panel(.012,.56,'b','Gene coverage in disease')
panel(.504,.56,'c','Absolute weight by direction')
for x,t in [(.018,'Set'),(.169,'Defined'),(.285,'Scored'),(.39,'Retained')]:text(x,.458,t,7.2,grey,True)
for label,y in zip(['P1','P2','Full'],[.367,.267,.167]):
    v=cov[cov.set==label].set_index('arm')
    row=v.loc['all']
    share=v.loc['cortex','mass']/row.mass
    for x,t in [(.018,label),(.185,str(int(row.defined))),(.3,str(int(row.scored))),(.39,f'{100*row.fraction:.1f}%')]:
        text(x,y,t,8,navy,label=='P1')
    text(.522,y,label,7.5,navy,True)
    for start,w,c in [(0,share,teal),(share,1-share,red)]:
        block(.585+start*.342,y-.026,w*.342,.052,c)
    text(.936,y,f'{100*share:.1f}%',7,teal,True)
text(.585,.456,'Cortex',7.4,teal,True)
text(.88,.456,'ME',7.4,red,True,'right')
text(.991,.456,'Cortex %',6.6,grey,False,'right')
text(.018,.055,'Retained = fraction of original absolute weight.',7,grey)
text(.52,.055,'Weights describe the score, not the observed effect.',7,grey)
save('Figure_1')

fig=plt.figure(figsize=(7.15,5.2))
panel(.012,.961,'a','P1 scoring on the same 150 genes and 52 mice')
text(.018,.892,'Scoring rule',7.2,grey,True)
text(.335,.892,'Median absolute Hedges’ g',7.2,grey,True)
text(.804,.892,'Higher',7.2,grey,True)
text(.972,.892,'ρ',8,grey,True,'right')
labels=['weighted','unweighted','balanced','singscore','ssGSEA','singscore_mass','ssGSEA_mass']
names=['Frozen weights','Equal gene weights','Equal arms, gene z scores','singscore','ssGSEA','singscore, matched arm weights','ssGSEA, matched arm weights']
for i in range(4):
    x=.335+.129*i
    rule(x,.489,x,.853,line,.5)
    text(x,.464,str(i),7,grey,False,'center')
for j,(method,name) in enumerate(zip(labels,names)):
    v=tab.loc[method]
    y=.825-j*.051
    c=[navy,grey,grey,blue,blue,teal,teal][j]
    text(.018,y,name,7.45,c,j==0)
    xx=.335+.129*v.median_abs_g
    rule(.335,y,xx,y,c,1.25)
    fig.add_artist(Line2D([xx],[y],color=c,marker='o',ms=4,mew=0,transform=fig.transFigure))
    text(xx+.012,y,f'{v.median_abs_g:.3f}',7.3,c,True)
    text(.845,y,str(int(v.higher))+'/12',7.3,navy,False,'center')
    text(.977,y,f'{v.rho_contrasts:.3f}',7.3,navy,False,'right')
rule(.012,.423,.986,.423)
panel(.012,.377,'b','P1 against matched random sets')
panel(.496,.377,'c','ME component after stroke')
null=pd.read_csv(base/'inputs/P1_archived_null.csv').Median_absolute_Hedges_g
ax=fig.add_axes([.077,.108,.37,.201])
ax.hist(null,bins=np.arange(0,2.66,.055),color='#8DC1C1',edgecolor='white',linewidth=.25)
ax.axvline(null.quantile(.95),color=grey,lw=.85,ls='--')
ax.axvline(tab.loc['weighted','median_abs_g'],color=red,lw=1.4)
ax.set(xlim=(0,2.72),xticks=[0,1,2],xlabel='Median absolute Hedges’ g',ylabel='Random sets')
ax.spines[['top','right']].set_visible(False)
ax.tick_params(length=2,labelsize=6.9)
ax.text(.47,.8,'95th percentile\n1.101',transform=ax.transAxes,color=grey,size=7)
ax.text(.885,.5,'P1\n2.478',transform=ax.transAxes,color=red,size=7.1,weight='bold',ha='right')
a=pd.read_csv(p/'differences.csv').query("Disease=='Stroke'")
b=pd.read_csv(p/'log_scale.csv').query("Disease=='Stroke'")
vals=[a.G,b.G_logCPM,a.Full_singscore_G,a.Full_ssGSEA_G]
for j,t in enumerate(['Acute','Subacute','Chronic']):text(.74+j*.099,.304,t,7.1,grey,False,'center')
for i,(name,vv) in enumerate(zip(['Gene z scores','Log expression','singscore','ssGSEA'],vals)):
    y=.25-.051*i
    text(.517,y,name,7.4)
    for j,val in enumerate(vv):
        x=.74+j*.099
        block(x-.046,y-.022,.092,.044,'#F9E8DC' if val>0 else '#DBECF0')
        text(x,y,'+' if val>0 else '−',10,red if val>0 else blue,True,'center')
text(.517,.039,'Full reference       + higher in stroke       − lower in stroke',6.9,grey)
save('Figure_S1')

fig=plt.figure(figsize=(8,3.2))
text(.026,.912,'How much does each direction count in an endothelial score?',13,navy,True)
rule(.025,.831,.975,.831,navy,.9)
text(.029,.734,'Mouse brain endothelium',9,navy,True)
text(.029,.626,'Cortex and median eminence (ME)',8,grey)
text(.029,.488,'P1 in 52 mice across four models',8,navy,True)
share=cov.query("set=='P1' and arm=='cortex'").mass.iloc[0]/cov.query("set=='P1' and arm=='all'").mass.iloc[0]
block(.029,.349,.32*share,.068,teal);block(.029+.32*share,.349,.32*(1-share),.068,red)
text(.029,.278,'92.7% cortex',8,teal,True);text(.35,.278,'7.3% ME',8,red,True,'right')
text(.029,.169,'Share of absolute gene weight',7.4,grey)
rule(.389,.134,.389,.742)
text(.43,.735,'Median absolute Hedges’ g across 12 contrasts',9,navy,True)
text(.656,.615,'Equal arms',7.6,blue,True,'center')
text(.875,.615,'P1 arm weights',7.6,teal,True,'center')
for name,y in [('singscore',.479),('ssGSEA',.331)]:
    text(.43,y,name,8.7,navy,True)
    text(.655,y,f"{tab.loc[name,'median_abs_g']:.3f}",10,blue,True,'center')
    text(.766,y,'→',12,grey,True,'center')
    text(.875,y,f"{tab.loc[name+'_mass','median_abs_g']:.3f}",10,teal,True,'center')
text(.43,.17,'Same gene sets and ranks, different weights for each direction.',7.7,grey)
save('graphical_abstract')

T=pd.read_csv(p/'alpha_summary.csv')
W=pd.read_csv(p/'alpha_crossings.csv')
U=pd.read_csv(p/'alpha_null_grid.csv')
R=pd.read_csv(p/'alpha_curves.csv')
colors=[navy,teal,red]
def draw(ax,meth,tb,col,style):
    line=ax.plot(tb.alpha,tb.median_abs_g,c=col,lw=1.25,ls=style)
def axes(box,limits,yts):
    a=fig.add_axes(box)
    a.set(xlim=(0,1),xticks=[0,.25,.5,.75,1],xticklabels=['0','.25','.50','.75','1'],ylim=limits,yticks=yts)
    a.tick_params(length=2,pad=2,labelsize=7)
    a.spines[['top','right']].set_visible(False)
    a.grid(axis='y',color='#e0e7e9',lw=.5)
    a.set_axisbelow(True)
    a.axvline(.5,color=grey,lw=.7,ls=':')
    return a
fig=plt.figure(figsize=(7.15,5.25))
panel(.012,.961,'a','Effect magnitude across 12 contrasts')
methods=['z','singscore','ssGSEA']
styles=['-','--',(0,(1.2,1.3))]
for i,name in enumerate(['Gene z','singscore','ssGSEA']):
    xx=.535+i*.15
    fig.add_artist(Line2D([xx,xx+.04],[.961,.961],transform=fig.transFigure,lw=1.45,color=colors[i],ls=styles[i]))
    text(xx+.049,.961,name,7.4,colors[i],True)
for i,k in enumerate(['P1','P2','Full']):
    wi=W[W.signature==k]
    mass=wi.alpha_ref.iloc[0]
    x=.069+.318*i
    text(x,.89,['P1   ·   150 genes','P2   ·   248 genes','Full   ·   398 genes'][i],8,navy,True)
    a=axes([x,.599,.27,.245],(0,3.55),[0,1,2,3])
    q=U[(U.signature==k)&(U.evaluation=='grid')]
    a.fill_between(q.alpha,q.q025,q.q975,color='#e3e8ed',lw=0)
    a.axvline(mass,color='#95680E',lw=1)
    for j,meth in enumerate(methods):
        tb=T[(T.signature==k)&(T.method==meth)&(T.evaluation=='grid')]
        draw(a,meth,tb,colors[j],styles[j])
    if i==0:a.set_ylabel('Median absolute g',fontsize=7.7)
    text(x+.27,.89,f'α₀ = {mass:.3f}',7.25,'#835900',True,'right')
text(.519,.526,'Cortical coefficient α',8,navy,False,'center')
block(.076,.464,.026,.02,'#e3e8ed')
text(.112,.474,'Central 95% of matched random sets (gene z only)',7,grey)
rule(.574,.474,.607,.474,'#95680E',1.15);text(.62,.474,'Reference coefficient',7,grey)
text(.821,.474,'Dotted line at α = 0.5',7,grey)
rule(.012,.427,.985,.427)
panel(.012,.379,'b','Acute stroke, P1')
panel(.505,.379,'c','Reversals by scoring rule')
a=axes([.077,.108,.364,.222],(-2.25,4.3),[-2,0,2,4])
a.axhline(0,c=grey,lw=.75)
a.set_ylabel('Signed Hedges’ g')
a.set_xlabel('Cortical coefficient α',labelpad=2)
for j,meth in enumerate(methods):
    rr=R.query("signature=='P1' and method==@meth and disease=='Stroke' and stage=='Acute'").iloc[:-1]
    a.plot(rr.alpha,rr.g,c=colors[j],ls=styles[j],lw=1.35)
    root=W.query("signature=='P1' and method==@meth and Disease=='Stroke' and Stage=='Acute'").alpha_star.iloc[0]
    a.scatter(root,0,marker='o',s=15,c=colors[j],edgecolor='white',lw=.5,zorder=5)
a.axvline(.9269396776643051,color='#95680E',lw=1)
for x,t in zip([.731,.829,.927],['P1','P2','Full']):text(x,.31,t,7.7,navy,True,'center')
for j,meth in enumerate(methods):
    yy=.25-j*.066
    text(.528,yy,['Gene z','singscore','ssGSEA'][j],7.6,colors[j],True)
    for i,k in enumerate(['P1','P2','Full']):
        wi=W.query("signature==@k and method==@meth")
        x=.731+.098*i
        block(x-.046,yy-.026,.092,.052,'#e5f2f0' if wi.flip_equal_ref.sum() else '#eff2f5')
        text(x,yy,f'{wi.alpha_star.count()}  /  {wi.flip_equal_ref.sum()}',8,navy,True,'center')
text(.53,.047,'Any interior crossing   /   sign change from 0.5 to α₀',7.15,grey)
save('Figure_3')
