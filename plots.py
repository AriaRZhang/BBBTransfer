from pathlib import Path
import matplotlib as mpl
mpl.use('Agg')
import matplotlib.pyplot as plt
import pandas as pd,numpy as np
mpl.rcParams.update({'svg.fonttype':'none','svg.hashsalt':'v6','pdf.fonttype':42,'font.size':11,'axes.spines.top':False,'axes.spines.right':False,'axes.edgecolor':'#a0b4bd','text.color':'#183547','axes.labelcolor':'#183547','ytick.color':'#183547','xtick.color':'#183547','axes.titleweight':'bold','axes.titlepad':13})
teal='#007870';rust='#c34b21';ink='#183547';blue='#495da2';line='#d6e0e4'
o=Path('figures');o.mkdir(exist_ok=True)
def read(n):return pd.read_csv('tables/'+n+'.csv')
def save(name):
 for ex in ['svg','pdf','png']:plt.savefig(o/(name+'.'+ex),dpi=320)
 plt.close()
d=read('S3/directional')
names={'Epilepsy':'Seizure','EAE':'Autoimmune encephalomyelitis','TBI':'Traumatic brain injury','Stroke':'Stroke'}
labels=[names[r.Disease]+' · '+r.Stage.lower() for r in d.itertuples()]
y=np.arange(12)
def rows(axs):
 for i,a in enumerate(axs):
  a.set_ylim(11.65,-.65);a.set_yticks(y,labels if i==0 else ['']*12);a.tick_params(axis='y',length=0,pad=8)
  for j in [2.5,5.5,8.5]:a.axhline(j,c=line,lw=.7)
  a.axvline(0,c='#88a0ac',lw=.9);a.spines['left'].set_visible(False)
fig,axs=plt.subplots(1,3,figsize=(12.7,6.4))
fig.subplots_adjust(left=.307,bottom=.12,top=.88,right=.98,wspace=.14)
rows(axs)
for a,key,title,c in zip(axs,['full_reference','L','G'],['a    Full score','b    Cortical loss','c    Median eminence gain'],[ink,teal,rust]):
 a.set_title(title,loc='left');a.set_xlim(-.52,1.03);a.hlines(y,0,d[key],color=c,lw=2);a.scatter(d[key],y,color=c,s=32);a.set_xticks([-.5,0,.5,1])
fig.supxlabel('Disease minus control · standardised score units',fontsize=11,y=.025);save('Figure_1')
u=read('S10/alpha_overview')
fig,axs=plt.subplots(1,2,figsize=(11,5),gridspec_kw={'width_ratios':[1.4,1]})
fig.subplots_adjust(left=.175,wspace=.23,right=.95,top=.79,bottom=.14)
for i,a in enumerate(axs):
 for j,k in enumerate(['Full','P1','P2']):
  for l,m in enumerate(['z','singscore','ssGSEA']):
   r=u[(u.signature==k)&(u.method==m)].iloc[0];h=j*3+l
   if not i:
    a.plot([r.g50,r.g_ref],[h,h],c='#a4b8c1',lw=2)
    a.scatter([r.g50],[h],s=55,fc='white',ec=ink,zorder=3,label='Equal' if not h else '')
    a.scatter([r.g_ref],[h],s=35,c=teal,zorder=4,label='Reference' if not h else '')
   else:
    a.barh(h,r.flips,color=rust,height=.5);a.text(r.flips+.14,h,str(r.flips),va='center')
 a.set_yticks(range(9),[k+'   ·   '+m if not i else '' for k in ['Full','P1','P2'] for m in ['z','singscore','ssGSEA']]);a.set_ylim(8.65,-.65)
 for h in [2.5,5.5]:a.axhline(h,color=line,lw=.8)
 a.set_title(['a    Median absolute effect','b    Sign reversals'][i],loc='left')
axs[0].set(xlim=(0,3),xlabel='Median |Hedges’ g|');axs[1].set(xlim=(0,5),xticks=range(5),xlabel='Contrasts out of 12')
axs[0].legend(loc='lower left',bbox_to_anchor=(0,1.125),ncol=2,frameon=False)
save('Figure_2')
a=read('S14/WP11_midpoints').query("cohort=='External' and signature in ['Full','P1'] and setting in ['native','median_ratio']").set_index(['signature','rank','setting'])
p=read('S13/pool_scores').query("signature=='Full' and method=='z'")
fig=plt.figure(figsize=(11.8,6.7))
ax=fig.add_axes([.085,.57,.22,.31]);ax.set_title('a    Full reference',loc='left')
for i,gr in enumerate(['Sham','MCAo']):
 v=p[p.group==gr].retained.to_numpy();ax.scatter(i+np.linspace(-.13,.13,4),v,s=48,c=[blue,teal][i]);ax.hlines(v.mean(),i-.23,i+.23,color=ink,lw=1.6)
ax.set(xlim=(-.5,1.5),xticks=[0,1],xticklabels=['Sham','Stroke'],ylabel='Reference-weighted score')
ax=fig.add_axes([.48,.57,.48,.31]);ax.set_title('b    P1 effect sizes',loc='left')
for i,m in enumerate(['ssGSEA','singscore']):
 r=a.loc['P1',m,'native'];ax.plot([r.rank_equal,r.rank_ref],[i,i],c=ink)
 for x,mark,fc in [(r.rank_equal,'o','white'),(r.rank_ref,'o',ink),(r.z_midpoint,'D','#ffcb4a')]:
  ax.scatter(x,i,marker=mark,s=58,fc=fc,ec=ink,zorder=4);ax.text(x,i-.29,f'{x:.3f}',ha='center',fontsize=10)
for s,c,n in [('native',teal,'Counts per million'),('median_ratio',rust,'Median ratio')]:
 z=a.loc['P1','singscore',s].z_ref;ax.vlines(z,-.34,1.27,color=c,ls='--');ax.text(z,1.43,n+f'  {z:.3f}',ha='center',color=c,weight='bold',size=10)
ax.set(xlim=(0,2.88),ylim=(-.48,1.72),yticks=[0,1],yticklabels=['ssGSEA','singscore'],xlabel='Signed Hedges’ g')
def gains(ax,ga=False):
 for j,(k,m) in enumerate([('Full','singscore'),('Full','ssGSEA'),('P1','singscore'),('P1','ssGSEA')]):
  for s,c,n,h in [('native',teal,'Counts per million',-.17),('median_ratio',rust,'Median ratio',.17)]:
   v=a.loc[k,m,s].gain
   ax.barh(j+h,v,height=.29,color=c,label=n if j==0 else '')
   ax.text(v+np.sign(v)*.036,j+h,f'{v:+.3f}',ha='left' if v>0 else 'right',va='center',color=c,fontsize=12 if ga else 10)
 ax.axvline(0,color=ink,lw=.8);ax.axhline(1.5,c=line,lw=.8);ax.set(yticks=range(4),yticklabels=['Full  ·  singscore','Full  ·  ssGSEA','P1  ·  singscore','P1  ·  ssGSEA'],ylim=(3.55,-.55),xlim=(-.94,2.14),xticks=[-.5,0,.5,1,1.5,2])
 ax.spines['left'].set_visible(False);ax.tick_params(axis='y',length=0)
 ax.set_xlabel('Wider      ←      Reduction in absolute effect gap      →      Narrower')
 ax.legend(frameon=False,ncol=2,loc='lower right',bbox_to_anchor=(1,1.01),fontsize=12 if ga else 10)
ax=fig.add_axes([.20,.105,.76,.29]);gains(ax);ax.set_title('c    Weight matching',loc='left')
save('Figure_3')
with mpl.rc_context({'font.size':12}):
 fig,ax=plt.subplots(figsize=(10,4));fig.subplots_adjust(left=.20,bottom=.18,top=.84,right=.98);gains(ax,True);save('graphical_abstract')
fig,ax=plt.subplots(figsize=(8,4.3));fig.subplots_adjust(left=.26,bottom=.17,right=.93,top=.87)
q=read('S10/alpha_curves').query("signature=='P1' and disease=='Stroke' and stage=='Acute'")
for m,c in zip(['z','singscore','ssGSEA'],[ink,teal,rust]):
 w=q[q.method==m].sort_values('alpha');ax.plot(w.alpha,w.g,c=c,label=m,lw=2)
for x in [.5,.92694]:ax.axvline(x,c=ink,ls=':',lw=1)
ax.axhline(0,c=line);ax.set(xlabel='Weight on cortical loss',ylabel='Signed Hedges’ g');ax.legend(frameon=False,ncol=3,loc='lower left',bbox_to_anchor=(0,1));save('Figure_S1')
fig,ax=plt.subplots(figsize=(7,3.7));fig.subplots_adjust(left=.19,bottom=.21,right=.95,top=.84)
q=read('S8/age_methods')
for k,c,h in [('full_reference',ink,-.14),('P1',teal,.14)]:ax.bar(np.arange(2)+h,q[k],width=.26,color=c,label='Full' if h<0 else k)
ax.axhline(0,c=ink,lw=.8);ax.set(xticks=[0,1],xticklabels=['384 wells','96 wells'],ylabel='Aged minus young score');ax.legend(frameon=False,ncol=2,loc='lower left',bbox_to_anchor=(0,1));save('Figure_S2')
v=read('S14/symmetric_check').query("setting=='native' and cohort=='Munji'")
fig,axs=plt.subplots(1,2,figsize=(10,4.4));fig.subplots_adjust(left=.18,right=.98,bottom=.16,top=.72,wspace=.23)
for i,ax in enumerate(axs):
 for j,k in enumerate(['Full','P1','P2']):
  for l,m in enumerate(['singscore','ssGSEA']):
   t=v[(v.signature==k)&(v['rank']==m)][['gain_ref','symmetric_gain'][i]]
   start=0
   for n,c,name in zip([(t>1e-10).sum(),(t.abs()<=1e-10).sum(),(t< -1e-10).sum()],[teal,'#e3e9ed',rust],['Narrower','Unchanged','Wider']):
    h=j*2+l;ax.barh(h,n,left=start,color=c,height=.66,label=name if h==0 else '')
    if n:ax.text(start+n/2,h,str(n),ha='center',va='center',color=ink if name=='Unchanged' else 'white')
    start+=n
 ax.set(ylim=(5.5,-.5),xlim=(0,12),xticks=range(0,13,3),yticks=range(6),yticklabels=[k+' · '+m if i==0 else '' for k in ['Full','P1','P2'] for m in ['singscore','ssGSEA']],xlabel='Number of contrasts')
 ax.set_title(['a    Fixed z weights','b    Symmetric comparison'][i],loc='left')
fig.legend(*axs[0].get_legend_handles_labels(),loc='upper center',ncol=3,frameon=False);save('Figure_S3')
q=read('S4/local_standardisation')
fig,axs=plt.subplots(1,2,figsize=(11.4,6));fig.subplots_adjust(left=.33,bottom=.14,top=.8,right=.97,wspace=.18);rows(axs)
for i,(ax,k) in enumerate(zip(axs,['Full','P1'])):
 w=q[q.signature==k];ax.hlines(y,w.global_delta,w.local_delta,color=line,lw=2)
 for f,c,m,lab in [('global_delta',ink,'o','All 52 mice'),('local_delta',rust,'x','Within model')]:ax.scatter(w[f],y,c=c,marker=m,s=34,label=lab)
 ax.set_title(['a    Full reference','b    P1'][i],loc='left');ax.set_xlabel('Disease minus control')
fig.legend(*axs[0].get_legend_handles_labels(),loc='upper center',ncol=2,frameon=False);save('Figure_S4')
