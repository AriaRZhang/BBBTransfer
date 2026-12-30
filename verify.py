"""Run from a folder containing tables/S1 to tables/S14. No network or raw data required."""
import pandas as pd,numpy as np
from bbbtransfer import __version__
from bbbtransfer.audit import audit,midpoint
if __version__!='0.3.1' or not __debug__:raise RuntimeError('Use BBBTransfer 0.3.1 without -O')
def read(n):return pd.read_csv('tables/'+n+'.csv',float_precision='round_trip')
D=read('S3/directional');A=read('S10/alpha_components').set_index('Sample_name')
E=read('S13/pool_scores')
groups={(r.Disease,r.Stage):(r.cases.split('|'),r.controls.split('|')) for r in D.itertuples()}
groups['Stroke','72h']=tuple(E.loc[E.group==grp,'pool'].unique().tolist() for grp in ['MCAo','Sham'])
V=read('S14/decomposition');S=read('S14/symmetric_check').query("setting=='native'")
results=[]
for (co,k,ds,st),v in V.groupby(['cohort','signature','disease','stage']):
 a,b=groups[ds,st]
 if co=='External':f=E[(E.signature==k)&(E.method!='log')].rename(columns={'pool':'sample'})
 else:f=pd.concat([pd.DataFrame(dict(sample=A.index,method=m,L=A[k+'_'+m+'_L'],G=A[k+'_'+m+'_G'])) for m in ['z','singscore','ssGSEA']])
 f=f[f['sample'].isin(a+b)].copy()
 f['group']=np.where(f['sample'].isin(a),'case','control')
 out=audit(f,v.alpha_ref.iloc[0]);ef=out['effects'].set_index('method')
 cols=['g_equal','g_ref','delta_equal','delta_ref','sd_equal','sd_ref','mean_term','sd_term']
 diff=np.abs(ef[cols]-v.set_index('method')[cols]);assert not diff.isna().any().any()
 gaps=out['comparisons'].set_index('method')
 ref=S[(S.cohort==co)&(S.signature==k)&(S.disease==ds)&(S.stage==st)].set_index('rank')
 err=(gaps-ref[gaps.columns]).abs()
 assert not err.isna().any().any() and max(diff.max().max(),err.max().max())<1e-8
 results.append([co,k,ds,st])
assert len(results)==39
w=read('S14/WP11_midpoints')
for r in w.itertuples():
 v=midpoint(r.z_ref,r.rank_equal,r.rank_ref)
 assert v['gap_direction']==r.gap_direction and abs(v['gain']-r.gain_ref)<1e-10
m=read('S11/alpha_background');b=np.load('tables/S11/alpha_draws.npz')
for k in ['Full','P1','P2']:
 ix=b[k+'_ids']
 assert len(ix)==1000 and m.background.values[ix].all() and (np.diff(np.sort(ix,axis=1),axis=1)>0).all()
 assert (m.bin.values[ix]==m.set_index('id').loc[b[k+'_target'],'bin'].values).all()
print('PASS',len(results)*3,'effects,',len(results)*2,'native gaps,',len(w),'midpoint checks, 3000 matched draws')
