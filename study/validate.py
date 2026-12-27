"""Independent arithmetical checks against the saved outputs for all 52 mice."""
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.stats import rankdata
p=Path(__file__).resolve().parent
s=pd.read_csv(p/'results/scores.csv',index_col=0)
x=pd.read_csv(p/'inputs/munji.csv',index_col=0,float_precision='round_trip').drop(columns='Gene').sort_index()
x.columns=x.columns.str.strip()
x=x.loc[:,s.index]
z=pd.read_csv(p/'results/mapping.csv').query("status=='scored'")
r=rankdata(x,axis=0,method='min')
for name,q in [('P1',z[z.module=='P1']),('Full',z)]:
    y=np.zeros(x.shape[1])
    for sign in [-1,1]:
        ids=q.loc[q.weight*sign>0,'key']
        a=r[x.index.get_indexer(ids)]
        k=len(ids)
        y+=sign*(a.sum(axis=0)-k*(len(r)+1)/2)/(k*(len(r)-k))
    error=np.max(abs(s[name+'_singscore']-y))
    print(name,'sum-of-ranks max absolute error',error)
    assert error<1e-12
old=pd.read_csv(p/'inputs/previous.csv',index_col='Sample_name').loc[s.index]
for k in ['P1','P2','L','G','D','P1_cortex','P1_ME','P1_L','P1_G','full_reference']:
    err=abs(s[{'P1':'P1_weighted','full_reference':'Full_weighted'}.get(k,k)]-old[k]).max()
    print(k,'archived max absolute error',err)
    assert err<1e-10
df=pd.read_csv(p/'results/effects.csv')
assert np.isfinite(df[['delta','g']]).all().all()
assert len(df)==df.method.nunique()*12 and not df.duplicated(['Disease','Stage','method']).any()
print('52 samples, 12 contrasts per method, finite effect estimates')
