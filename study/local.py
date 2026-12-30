from pathlib import Path
import pandas as pd,numpy as np
from scipy.stats import spearmanr
from bbbtransfer import BBBTransfer
import sys
base=Path(sys.argv[1]);out=Path(sys.argv[2]);out.mkdir(exist_ok=True,parents=True)
def read(f):return pd.read_csv(base/f,float_precision='round_trip')
x=BBBTransfer.prepare(read('inputs/munji.csv').set_index('Ensembl_ID').drop(columns='Gene'),'ensembl').sort_index()
s=read('results/scores.csv').set_index('Sample_name')
d=read('results/directional.csv')
m=read('results/mapping.csv').query("status=='scored'").set_index('key')
rows=[]
for k in ['Full','P1']:
 w0=m.weight if k=='Full' else m.loc[m.module==k,'weight']
 for model,t in s.groupby('Disease'):
  y=x.loc[w0.index,t.index]
  sd=y.std(axis=1,ddof=0)
  w=w0[sd>1e-12]; y=y.loc[w.index];sd=sd.loc[w.index];print(k,model,len(w))
  score=w@y.sub(y.mean(axis=1),axis=0).div(sd,axis=0)/w.abs().sum()
  if k=='P1':np.testing.assert_allclose(score,t.P1_local_z,atol=1e-10)
  for r in d[d.Disease==model].itertuples():
   a,b=score[r.cases.split('|')],score[r.controls.split('|')]
   df=len(a)+len(b)-2
   g=(1-3/(4*df-1))*(a.mean()-b.mean())/np.sqrt(((len(a)-1)*a.var()+(len(b)-1)*b.var())/df)
   rows.append([k,model,r.Stage,len(w),r.full_reference if k=='Full' else r.P1,a.mean()-b.mean(),g])
v=pd.DataFrame(rows,columns='signature disease stage genes global_delta local_delta local_g'.split())
v.to_csv(out/'local_standardisation.csv',index=False)
for k,t in v.groupby('signature'):print(k,(t.global_delta*t.local_delta>0).sum(),t.local_g.abs().median(),spearmanr(t.global_delta,t.local_delta).statistic)
