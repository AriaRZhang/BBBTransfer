"""New post hoc matched random controls for the z-score sweep only."""
from pathlib import Path
import numpy as np
import pandas as pd
from bbbtransfer import BBBTransfer
from bbbtransfer.sensitivity import crossing
root=Path(__file__).resolve().parent
o=root/'results'
read=lambda f:pd.read_csv(f,float_precision='round_trip')
c=read(o/'directional.csv')
x=BBBTransfer.prepare(read(root/'inputs/munji.csv').set_index('Ensembl_ID').drop(columns='Gene'),'ensembl').sort_index()
x=x[x.std(axis=1,ddof=0)>1e-12]
sd=x.std(axis=1,ddof=0)
mid=x.mean(axis=1)
z=x.sub(mid,axis=0).div(sd,axis=0).to_numpy()
bins=pd.qcut(mid,5,labels=False)*5+pd.qcut(sd,5,labels=False)
ex=read(root/'inputs/score_membership.csv').query("score!='Munji_136'").Ensembl_ID.unique()
bg=~x.index.isin(ex)
m=read(o/'mapping.csv').query("status=='scored'").set_index('key')
assert m.index.isin(ex).all()
rng=np.random.default_rng(20261227)
n=1000
summary=[];stats=[];draws={};obs=read(o/'alpha_overview.csv').query("method=='z'").set_index('signature')
pd.DataFrame({'id':x.index,'bin':bins.values,'background':bg}).to_csv(o/'alpha_background.csv',index=False)
for k in ['P1','P2','Full']:
    w=m.weight if k=='Full' else m.weight[m.module==k]
    alpha=w[w<0].abs().sum()/w.abs().sum()
    strata=bins.loc[w.index].to_numpy()
    ix=np.zeros((n,len(w)),int)
    for b in np.unique(strata):
        positions=np.flatnonzero(strata==b)
        pool=np.flatnonzero(bg & (bins.values==b))
        ix[:,positions]=np.stack([rng.choice(pool,len(positions),replace=False) for _ in range(n)])
    assert (np.diff(np.sort(ix,axis=1),axis=1)>0).all() and np.all(bins.values[ix]==strata)
    draws[k+'_ids']=ix.astype('int32')
    draws[k+'_target']=w.index.to_numpy(dtype=str)
    draws[k+'_weights']=w.to_numpy()
    def arm(sign):
        sel=w.values*sign>0
        weight=w.values[sel]
        return np.einsum('rgs,g->rs',z[ix[:,sel]],weight/abs(weight).sum())
    L,G=arm(-1),arm(1)
    grid=np.r_[np.linspace(0,1,101),alpha]
    gs=[];rev=np.zeros(n);flips=np.zeros(n)
    for v in c.itertuples():
        a,b=[x.columns.get_indexer(i.split('|')) for i in [v.cases,v.controls]]
        assert (a>=0).all() and (b>=0).all()
        l=L[:,a].mean(1)-L[:,b].mean(1)
        g=G[:,a].mean(1)-G[:,b].mean(1)
        rev+=np.isfinite(crossing(l,g))
        delta=l[:,None]*grid+g[:,None]*(1-grid)
        flips+=(delta[:,50]*delta[:,-1]<0)
        df=len(a)+len(b)-2
        def ss(cols):
            val=L[:,cols,None]*grid+G[:,cols,None]*(1-grid)
            return val.var(axis=1,ddof=1)*(len(cols)-1)
        gs.append((1-3/(4*df-1))*delta/np.sqrt((ss(a)+ss(b))/df))
    median=np.median(abs(np.stack(gs)),axis=0)
    draws[k+'_median_abs_g']=median
    for i,t in enumerate(grid):
        summary.append([k,t,'reference' if i==101 else 'grid',*np.quantile(median[:,i],[.025,.5,.975])])
    for metric,arr,value in [('roots',rev,obs.loc[k,'roots']),('flips',flips,obs.loc[k,'flips']),
        ('change_median_abs_g',median[:,-1]-median[:,50],obs.loc[k,'g_ref']-obs.loc[k,'g50'])]:
        stats.append([k,metric,value,*np.quantile(arr,[.025,.5,.975]),int((arr>=value-1e-10).sum()),int((arr<=value+1e-10).sum())])
        draws[k+'_'+metric]=arr
np.savez_compressed(o/'alpha_draws.npz',**draws)
pd.DataFrame(summary,columns='signature alpha evaluation q025 median q975'.split()).to_csv(o/'alpha_null_grid.csv',index=False)
S=pd.DataFrame(stats,columns='signature metric observed q025 median q975 n_ge n_le'.split())
print(S.to_string(index=False));S.to_csv(o/'alpha_null_summary.csv',index=False)
