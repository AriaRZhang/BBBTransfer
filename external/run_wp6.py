"""WP6. Run from this directory with Python 3.12."""
from pathlib import Path
import gzip,csv,hashlib,itertools
import numpy as np,pandas as pd
from scipy.stats import t,false_discovery_control
from bbbtransfer import BBBTransfer
from bbbtransfer.ranks import singscore,ssgsea
from bbbtransfer.sensitivity import sweep,crossing
I=Path('inputs');O=Path('results');O.mkdir(exist_ok=True)
for l in Path('frozen.sha256').read_text().splitlines():
 digest,f=l.split()
 assert hashlib.sha256(Path(f).read_bytes()).hexdigest()==digest,f
def save(x,f):pd.DataFrame(x).to_csv(O/(f+'.csv'),index=False)
def read(f):return pd.read_csv(I/(f+'.csv'),float_precision='round_trip')
model=BBBTransfer.load_reference()
with gzip.open(I/'matrix.gz','rt') as h:
 meta=list(csv.reader([t for t in h if t.startswith('!Sample_')],delimiter='\t'))
def attr(x):
 return next(r[1:] for r in meta if r[0]=='!Sample_'+x)
info=pd.DataFrame({'gsm':attr('geo_accession'),'title':attr('title')})
for r in meta:
 if r[0]=='!Sample_characteristics_ch1':
  key=r[1].split(': ')[0];info[key]=[v.split(': ')[1] for v in r[1:]]
assert all('72 hours' in a for a in attr('treatment_protocol_ch1'))
info['column']=info.genotype.map({'CTRL':'WT','YT-iKO':'KO'})+info.treatment.replace({'MCAo':'MCAO'})+info.replicate
info['used']=info.genotype=='CTRL';info['unit']='pool of 2-4 mice';info['hours']=72
raw=pd.read_csv(I/'raw.gz',sep='\t',low_memory=False)
assert (raw.PrimaryID==raw.ENSEMBL).all() and raw.PrimaryID.is_unique
assert list(raw.columns[6:])==list(info.column)
save(info,'manifest')
W=info[info.used]; a=W[W.treatment=='MCAo'].column.tolist(); b=W[W.treatment=='Sham'].column.tolist()
assert len(a)==len(b)==4
raw=raw.set_index('PrimaryID')[a+b]
assert raw.shape==(37003,8) and (raw.ge(0)&raw.mod(1).eq(0)).all().all()
E=np.log2(1+1e6*raw/raw.sum()).sort_index()
save(pd.DataFrame({'pool':raw.columns,'counts':raw.sum(),'nonzero':raw.gt(0).sum(),'zero_fraction':raw.eq(0).mean(),'median_peer_spearman':E.corr(method='spearman').mask(np.eye(8,dtype=bool)).median()}),'sample_qc')
M=model.prepare(read('munji').set_index('Ensembl_ID').drop(columns='Gene'),'ensembl').sort_index()
assert M.shape==(37991,52)
def mapped(x):
 f=model.analyse(x,'ensembl');r=f.mapping
 return f,r[r.status=='scored'].set_index('key')
fm,rm=mapped(M);fe,re=mapped(E)
save(fm.mapping.reset_index().rename(columns={'status':'Munji'}).assign(external=fe.mapping.status.values),'mapping')
def scopes(r):
 return {'P1':r[r.module=='P1'],'P2':r[r.module=='P2'],'Full':r}
def alpha(w):return w[w<0].abs().sum()/w.abs().sum()
def masses(r):return {k:alpha(v.weight) for k,v in scopes(r).items()}
am=masses(rm);ae=masses(re);orig=masses(model.reference)
cov=[]
for name,f in [('Munji',fm),('External',fe)]:
 c=f.coverage.iloc[:9].copy();c['cohort']=name;c['alpha_all_defined']=c.set.map(orig)
 c['alpha_retained']=c.set.map(am if name=='Munji' else ae);c['qc']=(c.scored>=10)&(c.fraction>=.70);cov.append(c)
save(pd.concat(cov),'coverage')
idx=rm.index.intersection(re.index)
common=rm.loc[idx]
bg=M.index.intersection(E.index).sort_values()
ctr=read('directional').query("Disease=='Stroke'")
cases={r.Stage:(r.cases.split('|'),r.controls.split('|')) for r in ctr.itertuples() if r.Stage in ['Acute','Subacute']}
def components(x,r,mode='native'):
 sets={};out={}
 for k,v in scopes(r).items():
  w=v.weight;y=x.loc[v.index]
  z=y.sub(y.mean(axis=1),axis=0).div(y.std(axis=1,ddof=0),axis=0)
  assert np.isfinite(z.values).all()
  def arm(t,mat):return t@mat.loc[t.index]/t.abs().sum()
  for sign,lab in [(-1,'L'),(1,'G')]:
   u=w[w*sign>0];sets[k+lab]=u.index.tolist()
  out[k,'z']=pd.DataFrame({'L':arm(w[w<0],z),'G':arm(w[w>0],z)})
  out[k,'log']=pd.DataFrame({'L':arm(w[w<0],y),'G':arm(w[w>0],y)})
 ranks={'singscore':singscore(x,sets,'average' if mode=='ties' else 'min'),'ssGSEA':ssgsea(x.iloc[::-1] if mode=='ties' else x,sets)}
 for k in scopes(r):
  for met,d in ranks.items():
   out[k,met]=pd.DataFrame({'L':-d[k+'L'],'G':d[k+'G']})
 return out
def measure(pair,case,ctrl,wt):
 u=pair.loc[case].values;v=pair.loc[ctrl].values
 L,G=u.mean(0)-v.mean(0);q=float(crossing(L,G))
 d,g=sweep(u,v,[.5,wt])
 np.testing.assert_allclose(d,[.5*(L+G),wt*L+(1-wt)*G],atol=1e-10)
 return dict(alpha_ref=wt,delta_L=L,delta_G=G,alpha_star=q,delta_equal=d[0],delta_ref=d[1],g_equal=g[0],g_ref=g[1],flip_equal_ref=bool(d[0]*d[1]<0),abs_g_change=abs(g[1])-abs(g[0]))
def tests(pair,alpha):
 x=pair.loc[a+b].values@np.array([alpha,1-alpha]);u=x[:4];v=x[4:]
 d=u.mean()-v.mean()
 dist=np.array([x[list(ix)].mean()-np.delete(x,ix).mean() for ix in itertools.combinations(range(8),4)])
 extreme=int(sum(abs(dist)>=abs(d)-1e-12))
 s1=u.var(ddof=1)/4;s2=v.var(ddof=1)/4
 df=3*(s1+s2)**2/(s1**2+s2**2)
 half=t.ppf(.975,df)*np.sqrt(s1+s2)
 return dict(case_mean=u.mean(),sham_mean=v.mean(),delta=d,welch_low=d-half,welch_high=d+half,extreme=extreme,allocations=70,p=extreme/70)
rows=[];loo=[];curves=[];scores=[];infer=[];summary=[]
def evaluate(cohort,mode,x,r,contrasts,override=None):
 mm=masses(r) if override is None else override
 comp=components(x,r,mode)
 for (k,met),pair in comp.items():
  wt=mm[k]
  if mode=='native' and met=='z':
   np.testing.assert_allclose(pair.L*wt+pair.G*(1-wt),(fm if cohort=='Munji' else fe).scores[k if k!='Full' else 'full_reference'],atol=1e-10)
  for stage,(case,ctrl) in contrasts.items():
   key=dict(cohort=cohort,setting=mode,stage=stage,signature=k,method=met)
   row=measure(pair,case,ctrl,wt)
   rows.append({**key,'n_background':len(x),'n_genes':len(scopes(r)[k]),**row})
   if cohort!='External' or mode!='native':continue
   for pool in case+ctrl:
    ss=pair.loc[pool]
    scores.append({**key,'pool':pool,'group':'MCAo' if pool in case else 'Sham','L':ss.L,'G':ss.G,'equal':ss.mean(),'retained':ss.L*wt+ss.G*(1-wt)})
   if met=='log':continue
   for setting,tgt in [('equal',.5),('retained',wt)]:
    infer.append({**key,'rule':setting,'alpha':tgt,**tests(pair,tgt)})
   grid=np.r_[np.linspace(0,1,101),wt]
   d,g=sweep(pair.loc[case].values,pair.loc[ctrl].values,grid)
   curves.extend([{**key,'alpha':t,'delta':di,'g':gi} for t,di,gi in zip(grid,d,g)])
   checks=[]
   for pool in case+ctrl:
    res=measure(pair,[p for p in case if p!=pool],[p for p in ctrl if p!=pool],wt)
    loo.append({**key,'omitted':pool,**res});checks.append(res)
   z=pd.DataFrame(checks)
   summary.append({**key,**row,'loo_positive_ref':sum(z.delta_ref>0),'loo_flip':sum(z.flip_equal_ref),'loo_positive_L':sum(z.delta_L>0),'loo_positive_G':sum(z.delta_G>0),'loo_abs_g_increase':sum(z.abs_g_change>0),'loo_g_min':z.g_ref.min(),'loo_g_max':z.g_ref.max()})
evaluate('Munji','native',M,rm,cases)
v4=read('alpha_crossings').query("Disease=='Stroke' and Stage in ['Acute','Subacute']").rename(columns={'Stage':'stage'})
cols=['signature','method','stage']
vv=pd.DataFrame(rows).query("method!='log'").merge(v4,on=cols,validate='1:1')
assert len(vv)==18
for k in ['alpha_ref','delta_L','delta_G','alpha_star','delta_equal','delta_ref','g_equal','g_ref','flip_equal_ref']:
 np.testing.assert_allclose(vv[k+'_x'],vv[k+'_y'],atol=1e-9,rtol=0,equal_nan=True)
print('V4 matched all 18 rows')
ext={'72h':(a,b)}
evaluate('External','native',E,re,ext)
save(summary,'primary');save(scores,'pool_scores');save(loo,'omit_one');save(curves,'curves')
p=pd.DataFrame(infer);p['BH18']=false_discovery_control(p.p.values);save(p,'permutation')
print(pd.DataFrame(summary).drop(columns=['cohort','setting','stage']).round(4).to_string(index=False))
print(p.query("signature=='P1'").round(5).to_string(index=False))
for coh,x,r,c in [('Munji',M,rm,cases),('External',E,re,ext)]:
 evaluate(coh,'shared_signature',x,common,c)
 evaluate(coh,'shared_background',x.loc[bg],common,c)
 evaluate(coh,'ties',x,r,c)
 evaluate(coh,'variable_background',x.loc[x.std(axis=1,ddof=0)>1e-12],r,c)
 if coh=='External':evaluate(coh,'Munji_alpha',x,r,c,am)
m72=M.loc[:,sum(cases['Subacute'],[])]
rm72=mapped(m72)[1]; rc=common.loc[common.index.intersection(rm72.index)]
evaluate('Munji','matched_72h',m72.loc[bg],rc,{'Subacute':cases['Subacute']})
evaluate('External','matched_72h',E.loc[bg],rc,ext)
df=pd.DataFrame(rows);save(df,'all_contrasts')
ds=[]
for (co,mode,st,k),grp in df.groupby(['cohort','setting','stage','signature']):
 v=grp.set_index('method');z=v.loc['z']
 for alg in ['singscore','ssGSEA']:
  y=v.loc[alg];gap_orig=abs(z.g_ref-y.g_equal);dr=abs(z.g_ref-y.g_ref);de=abs(z.g_equal-y.g_equal)
  ds.append([co,mode,st,k,alg,gap_orig,dr,de,gap_orig-dr,gap_orig-de])
save(pd.DataFrame(ds,columns='cohort setting stage signature rank_method original same_retained same_equal reduction_ref reduction_equal'.split()),'method_gap')
print('shared background',len(bg),'common signature',len(common),'matched 72h',len(rc))
