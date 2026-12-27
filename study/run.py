"""Reproduce all main analyses from the study inputs. Run after installing BBBTransfer."""
from pathlib import Path
import hashlib,sys,itertools
import numpy as np
import pandas as pd
from scipy.stats import spearmanr,t,rankdata
from bbbtransfer import BBBTransfer
from bbbtransfer.ranks import rank_scores,singscore

base=Path(__file__).resolve().parent
src=base/'inputs'
out=base/'results'
out.mkdir(exist_ok=True)
if (base/'inputs.sha256').exists():
    for row in (base/'inputs.sha256').read_text().splitlines():
        sha,name=row.split(maxsplit=1)
        assert hashlib.sha256((base/name).read_bytes()).hexdigest()==sha,name
def read(name):return pd.read_csv(src/(name+'.csv'),float_precision='round_trip')
def save(x,name,index=False):x.to_csv(out/(name+'.csv'),index=index)
def check(a,b):np.testing.assert_allclose(a,b,atol=1e-10,rtol=0)
def bh(p):
    i=np.argsort(p)
    return np.minimum(1,np.minimum.accumulate((np.asarray(p)[i]*len(i)/np.arange(1,len(i)+1))[::-1])[::-1])[np.argsort(i)]
def interval(a,b):
    u=a.var(ddof=1)/len(a);v=b.var(ddof=1)/len(b)
    df=(u+v)**2/(u*u/(len(a)-1)+v*v/(len(b)-1))
    e=t.ppf(.975,df)*np.sqrt(u+v)
    return (a.mean()-b.mean()-e,a.mean()-b.mean()+e)
def exact(a,b):
    x=np.r_[a,b];stat=[]
    for i in itertools.combinations(range(len(x)),len(a)):
        j=np.isin(np.arange(len(x)),i)
        stat.append(abs(x[j].mean()-x[~j].mean()))
    return np.mean(np.asarray(stat)>=abs(a.mean()-b.mean())-1e-12)
def effect(a,b):
    df=len(a)+len(b)-2
    sd=np.sqrt(((len(a)-1)*a.var(ddof=1)+(len(b)-1)*b.var(ddof=1))/df)
    return (1-3/(4*df-1))*(a.mean()-b.mean())/sd if sd>0 else np.nan

model=BBBTransfer()
meta=read('samples')
meta.Sample_name=meta.Sample_name.str.strip()
meta=meta.set_index('Sample_name',verify_integrity=True)
x=read('munji').set_index('Ensembl_ID').drop(columns='Gene')
x=model.prepare(x,'ensembl').loc[:,meta.index].sort_index()
assert x.shape==(37991,52)
fit=model.analyse(x,ids='ensembl')
save(fit.coverage,'coverage')
save(fit.mapping,'mapping',True)
save(fit.contributions,'module_contributions',True)
legacy=read('previous').set_index('Sample_name').loc[meta.index]
for k in set(legacy)&set(fit.scores):check(legacy[k],fit.scores[k])
mem=read('score_membership')
sd=x.std(axis=1,ddof=0)
z=x.sub(x.mean(axis=1),axis=0).div(sd.where(sd>1e-12),axis=0)
s=fit.scores.rename(columns={'P1':'P1_weighted','full_reference':'Full_weighted'}).copy()
for k,g in mem.groupby('score'):
    w=g.set_index('Ensembl_ID').coefficient
    value=w@z.loc[w.index]
    if k in s:check(s[k],value)
    elif k not in ['Full_reference','Cortex_loss','ME_gain','P2_weighted']:
        s[k]=value
assert len(fit.mapping.query("module=='P1' and status=='scored'"))==150
# Hold scorable membership and input background constant for all methods.
from bbbtransfer.ranks import compare
a=compare(x,ids="ensembl")
for k in ["P1_weighted","Full_weighted"]:
    check(s[k],a[k])
a=a.drop(columns=["P1_weighted","Full_weighted"])
check(s.P1_unweighted,a.P1_unweighted)
s=s.drop(columns='P1_unweighted').join(a)
# Assess alternate tie rules/order without changing the primary results.
alt=rank_scores(x.iloc[::-1],fit.mapping,ties='average')
s=s.join(alt.add_suffix('_ties'))
var=rank_scores(x.loc[sd>1e-12],fit.mapping)
s=s.join(var.add_suffix('_variable'))
# Change standardization cohort, retaining original 150 P1 genes.
for modelname,grp in meta.groupby('Disease'):
    y=x.loc[:,grp.index]
    w=fit.mapping.query("module=='P1' and status=='scored'").set_index('key').weight
    y=y.loc[w.index]
    assert (y.std(axis=1)>1e-12).all()
    s.loc[grp.index,'P1_local_z']=w@y.sub(y.mean(axis=1),axis=0).div(y.std(axis=1,ddof=0),axis=0)/w.abs().sum()
assert np.isfinite(s.to_numpy()).all()
save(meta.join(s),'scores',True)
contr=read('contrasts')
rows=[];ci=[]
for v in contr.itertuples():
    case=v.cases.split('|');ctrl=v.controls.split('|')
    assert all(meta.loc[case].Condition==v.Stage) and all(meta.loc[ctrl].Condition==('Control_'+v.Stage if v.Disease=='TBI' else 'Control'))
    assert all(meta.loc[case+ctrl].Disease==v.Disease)
    r={'Disease':v.Disease,'Stage':v.Stage,'cases':v.cases,'controls':v.controls}
    for k in s.columns:
        one=s.loc[case,k];two=s.loc[ctrl,k];d=one.mean()-two.mean()
        rows.append([v.Disease,v.Stage,k,len(one),len(two),d,effect(one,two)])
        key={'P1_weighted':'P1','Full_weighted':'full_reference'}.get(k,k)
        if hasattr(v,key):
            check(d,getattr(v,key));r[key]=d
            if hasattr(v,key+'_low'):
                r[key+'_low'],r[key+'_high']=interval(one,two)
                check(r[key+'_low'],getattr(v,key+'_low'))
            if key=='D':r['D_exact_p']=exact(one,two)
    ci.append(r)
ci=pd.DataFrame(ci);ci['D_BH_q']=bh(ci.D_exact_p)
check(contr.D_BH_q,ci.D_BH_q)
save(ci,'directional')
eff=pd.DataFrame(rows,columns='Disease Stage method n_case n_control delta g'.split())
save(eff,'effects')
key=['Disease','Stage']
d=eff.pivot(index=key,columns='method',values='delta').loc[ci.set_index(key).index]
g=eff.pivot(index=key,columns='method',values='g').loc[d.index]
save(d,'differences',True);save(g,'hedges',True)
stats=[]
for scope in ['P1','Full']:
    for method in ['weighted','unweighted','balanced','singscore','ssGSEA','singscore_ties','ssGSEA_ties','singscore_mass','ssGSEA_mass','singscore_variable','ssGSEA_variable']+(['local_z'] if scope=='P1' else []):
        k=scope+'_'+method;ref=scope+'_weighted'
        stats.append([scope,method,int((d[k]>0).sum()),int((d[k]<0).sum()),g[k].abs().median(),int((np.sign(d[k])==np.sign(d[ref])).sum()),spearmanr(d[k],d[ref]).statistic,spearmanr(s[k],s[ref]).statistic])
summary=pd.DataFrame(stats,columns='set method higher lower median_abs_g sign_matches rho_contrasts rho_samples'.split())
save(summary,'comparison')
for r in read('benchmark_summary').itertuples():
    name={'Full_reference':'Full_weighted','Cortex_loss':'L','ME_gain':'G','P2_weighted':'P2'}.get(r.score,r.score)
    check(r.Median_absolute_Hedges_g,g[name].abs().median())
# Replay archived null summaries, including all 18 original comparisons.
null=read('Munji_Step3_6B_RandomSet_Null_Summary')
assert len(null)==6000 and not null.duplicated(['Score','Replicate']).any()
tests=[]
for k in null.Score.unique():
    val={'P1':'P1_weighted'}.get(k,k)
    m=d[val].groupby(level=0).median()
    for metric,obs in [('Consistency_12',max((d[val]>0).mean(),(d[val]<0).mean())),('Disease_median_consistency',max((m>0).mean(),(m<0).mean())),('Median_absolute_Hedges_g',g[val].abs().median())]:
        draws=null.loc[null.Score==k,metric];assert len(draws)==1000
        tests.append([k,metric,obs,draws.median(),draws.quantile(.95),(1+(draws>=obs-1e-12).sum())/1001])
tt=pd.DataFrame(tests,columns='Dimension Metric Observed median q95 p'.split());tt['q']=bh(tt.p)
orig=read('null_tests').dropna(subset=['BH_all_18'])
check(tt.merge(orig,on=['Dimension','Metric']).BH_all_18,tt.q)
save(tt,'random_tests')
print(summary.round(4).to_string(index=False))
print(d[['P1_weighted','P1_singscore','P1_ssGSEA','L','G','Full_singscore_L','Full_singscore_G','Full_ssGSEA_L','Full_ssGSEA_G']].round(4).to_string())
print('Largest tie-order difference', (s.P1_ssGSEA-s.P1_ssGSEA_ties).abs().max())
arr=[]
for label,arm1,arm2 in [('weighted','L','G'),('singscore','Full_singscore_L','Full_singscore_G'),('ssGSEA','Full_ssGSEA_L','Full_ssGSEA_G')]:
    for ix,row in d.iterrows():
        arr.append([label,*ix,row[arm1],row[arm2],int(row[arm1]>0 and row[arm2]<0)])
save(pd.DataFrame(arr,columns='scale Disease Stage L G concurrent_decline'.split()),'direction_by_scale')
# Cohort-standardized P1 vs direct within-gene log expression.
mat=fit.mapping.query("status=='scored'")
raw=pd.DataFrame(index=x.columns)
for arm,mask in [('L',mat.weight<0),('G',mat.weight>0)]:
    w=mat.loc[mask].set_index('key').weight
    raw[arm]=w@x.loc[w.index]/w.abs().sum()
tab=[]
for v in contr.itertuples():
    delta=raw.loc[v.cases.split('|')].mean()-raw.loc[v.controls.split('|')].mean()
    tab.append([v.Disease,v.Stage,*delta])
save(pd.DataFrame(tab,columns=['Disease','Stage','L_logCPM','G_logCPM']),'log_scale')
print(pd.DataFrame(tab).round(4))
