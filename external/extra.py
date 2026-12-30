"""Post hoc additional stress tests. Must be run in the same process after run_wp6.py."""
import run_wp6 as main
from run_wp6 import *
base=raw.loc[(raw>0).all(axis=1)]
size=base.div(np.exp(np.log(base).mean(axis=1)),axis=0).median(axis=0)
size=size/np.exp(np.log(size).mean())
denom=np.exp(np.log(raw.sum()).mean())
alt=np.log2(1+raw/size*1e6/denom).sort_index()
assert mapped(alt)[1].index.equals(re.index)
altout=[]
for (k,met),x in components(alt,re).items():
 altout.append(dict(signature=k,method=met,**measure(x,a,b,ae[k])))
save(altout,'extra_median_ratio')
out=[]
for pool in a+b:
 y=E.drop(columns=pool)
 sub=mapped(y)[1]
 assert sub.index.equals(re.index)
 for k,v in scopes(sub).items():
  w=v.weight;z=y.loc[w.index];z=z.sub(z.mean(axis=1),axis=0).div(z.std(axis=1,ddof=0),axis=0)
  def arm(u):return u@z.loc[u.index]/u.abs().sum()
  pair=pd.DataFrame({'L':arm(w[w<0]),'G':arm(w[w>0])})
  out.append(dict(signature=k,method='z',omitted=pool,**measure(pair,[p for p in a if p!=pool],[p for p in b if p!=pool],ae[k])))
save(out,'extra_refit_z')
# independent validation of primary scores using array operations
w=re.query("module=='P1'").weight
xx=raw.loc[w.index].to_numpy()
mat=np.log1p(xx*1e6/raw.sum().to_numpy())/np.log(2)
from scipy.stats import zscore,permutation_test
ss=w.to_numpy()@zscore(mat,axis=1)/np.abs(w.to_numpy()).sum()
np.testing.assert_allclose(ss,fe.scores.loc[a+b,'P1'].values,atol=1e-10)
q=permutation_test((ss[:4],ss[4:]),lambda x,y:abs(x.mean()-y.mean()),n_resamples=np.inf,alternative='greater',vectorized=False)
np.testing.assert_allclose(q.pvalue,p.query("signature=='P1' and method=='z' and rule=='retained'").p.iloc[0])
assert len(summary)==9 and len(loo)==72 and len(infer)==18
print('PASS independently recalculated P1 and exact P, n=70. Median ratio and re-estimated z below.')
print(pd.DataFrame(altout).query("signature=='P1' or (signature=='Full' and method=='z')").round(4).to_string(index=False))
print(pd.DataFrame(out).query("signature=='P1'")[['delta_L','delta_G','delta_ref','g_ref','abs_g_change']].agg(['min','max']))
# Post hoc: explicitly evaluate significance sensitivity, median-ratio scale and top abundance
import scipy
assert len(base)>0
save(pd.DataFrame({'pool':raw.columns,'n_positive_in_all':len(base),'total_assigned':raw.sum(),'library_relative':raw.sum()/denom,'median_ratio_relative':size,'ratio_median_to_library':size*denom/raw.sum(),'top_100_share':raw.apply(lambda x:x.nlargest(100).sum()/x.sum())}),'extra_factors')
ax=components(alt,re)
r2=[]
for (k,met),pair in ax.items():
 if met=='log':continue
 for setting,wt in [('equal',.5),('retained',ae[k])]:
  r2.append(dict(signature=k,method=met,rule=setting,**tests(pair,wt)))
save(r2,'extra_permutation')
print(pd.DataFrame(r2).query("signature=='P1' and rule=='retained'"))
