"""Exploratory external transfer in GSE146395. Run from the unzipped directory."""
from pathlib import Path
import json, re, hashlib
import numpy as np
import pandas as pd
ROOT=Path(__file__).resolve().parent
src=ROOT/'inputs'
out=ROOT/'results'
out.mkdir(exist_ok=True)
def save(d,name):d.to_csv(out/(name+'.csv'),index=False)
for line in (ROOT/'inputs.sha256').read_text().splitlines():
    sha,fn=line.split(maxsplit=1)
    assert hashlib.sha256((ROOT/fn).read_bytes()).hexdigest()==sha,fn
from bbbtransfer import BBBTransfer
from bbbtransfer.ranks import rank_scores
model=BBBTransfer()
ref=model.reference.set_index('gene').rename(columns={'weight':'frozen_signed_weight'})
ref['published_direction']=np.where(ref.frozen_signed_weight<0,'Cortex_enriched','ME_enriched')
assert len(ref)==444
w0=ref.frozen_signed_weight
np.testing.assert_allclose(w0,np.tanh(ref.published_log2FC/2),atol=1e-12)
assert ((w0<0)==ref.published_direction.eq('Cortex_enriched')).all()
assert ((w0>0)==ref.published_direction.eq('ME_enriched')).all()
X=pd.read_csv(src/'GSE146395_normal_aging_count.csv.gz',index_col=0)
assert X.shape==(22964,2034) and X.index.is_unique and X.columns.is_unique
assert np.issubdtype(X.values.dtype,np.integer) and X.values.min()>=0
lib=X.sum()
assert lib.min()>0
h=pd.DataFrame(index=X.columns.rename('cell'))
h['library_counts']=lib
h['format']=h.index.to_series().str.extract('_(original_96|new_384)$',expand=False)
h['label']=h.index.str.replace(r'^[A-P]\d+_','',regex=True).str.replace(r'_[A-P]\d+_(original_96|new_384)$','',regex=True)
lower=h.label.str.lower()
assert (lower.str.contains('young') ^ lower.str.contains('old|aged')).all()
h['age']=np.where(lower.str.contains('young'),'Young','Aged')
h['prefix']=h.label.str.extract('^(m[123])_(?:Young|Aged)$',expand=False)
assert h.format.notna().all() and h.prefix.notna().equals(h.format.eq('new_384'))
assert h.age.value_counts().to_dict()=={'Young':981,'Aged':1053}
h['old_CRE']=h.label.str.startswith('old_CRE_')
assert h.old_CRE.sum()==211 and h.loc[h.old_CRE,'age'].eq('Aged').all()
markers=['Slc16a1','Gja4','Bmx','Nr2f2','Vcam1']
h['capillary_proxy']=(X.loc['Slc16a1']>0)&(X.loc[markers[1:]].sum()==0)
h['biological_replicate']='unresolved'
save(h.reset_index(),'cell_metadata')
save(h.groupby(['format','age','label'],as_index=False).agg(cells=('age','size'),total_counts=('library_counts','sum'),proxy_cells=('capillary_proxy','sum')),'label_summary')
munji=pd.read_csv(out/'mapping.csv').set_index('gene',verify_integrity=True)
shared=munji.index[munji.status.eq('scored')]
assert len(shared)==398 and set(munji.index)==set(ref.index)
features=ref.index.intersection(X.index)
M=X.loc[features]
coverage=[]; contrasts=[]; scores=[]; detail=[]; audit=[]; scaling=[]
def profile(meta,by,cell_equal=False):
    # CPM denominator includes all 22,964 genes
    xx=M[meta.index]
    if cell_equal:xx=xx.div(lib[meta.index],axis=1)
    lab=[meta[by],meta.age]
    totals=xx.T.groupby(lab).sum().T
    denom=meta.groupby([by,'age']).size() if cell_equal else meta.groupby([by,'age']).library_counts.sum()
    return np.log2(1+1e6*totals.div(denom,axis=1))
base=profile(h,'format')
def run(name,meta,by='format',allowed=None,equal=False,fixed=False):
    f=profile(meta,by,equal)
    basis=base if fixed else f
    sd=basis.std(axis=1,ddof=0)
    ok=sd[sd>1e-12].index
    if allowed is not None: ok=ok.intersection(allowed)
    z=f.sub(basis.mean(axis=1),axis=0).div(sd,axis=0).loc[ok]
    assert np.isfinite(z.values).all()
    w=w0.loc[ok]
    p=ref.loc[ok,'module'].eq('P1')
    c=w<0
    def score(mask,denom=None):
        if denom is None:denom=mask
        return w[mask]@z.loc[w[mask].index]/w[denom].abs().sum()
    A=pd.DataFrame(dict(P1=score(p),P1_cortex=score(p&c,p),P1_ME=score(p&~c,p),L=score(c),G=score(~c)))
    A['D']=A.L-A.G
    np.testing.assert_allclose(A.P1,A.P1_cortex+A.P1_ME,atol=1e-12)
    n=meta.groupby([by,'age']).size()
    scores.append(A.rename_axis(['stratum','age']).assign(n_cells=n,analysis=name).reset_index())
    for group in A.index.get_level_values(0).unique():
        d=A.loc[(group,'Aged')]-A.loc[(group,'Young')]
        dz=z[(group,'Aged')]-z[(group,'Young')]
        logdelta=f.loc[ok,(group,'Aged')]-f.loc[ok,(group,'Young')]
        gene=pd.DataFrame(dict(analysis=name,stratum=group,gene=ok,module=ref.loc[ok,'module'],direction=ref.loc[ok,'published_direction'],weight=w,delta_logCPM=logdelta,delta_z=dz,contribution_P1=(w*dz).where(p,0)/w[p].abs().sum(),contribution_L=(w*dz).where(c,0)/w[c].abs().sum(),contribution_G=(w*dz).where(~c,0)/w[~c].abs().sum()))
        for v in ['P1','L','G']:np.testing.assert_allclose(gene['contribution_'+v].sum(),d[v],atol=1e-12)
        detail.append(gene)
        contrasts.append(dict(analysis=name,stratum=group,n_young=n[(group,'Young')],n_aged=n[(group,'Aged')],**d.to_dict(),stroke_like=bool(d.L>0 and d.G<0)))
        if name=='all_cells':
            for term,mask in [('P1',p),('L',c),('G',~c)]:
                scaling.append(dict(stratum=group,term=term,standardized=d[term],unscaled_logCPM=(w[mask]@logdelta[mask])/w[mask].abs().sum()))
    for k,scope in [('P1',ref.module=='P1'),('Cortex',w0<0),('ME',w0>0),('Full',w0!=0)]:
        ww=w0[scope]
        stayed=ww[ww.index.isin(ok)]
        coverage.append(dict(analysis=name,group=k,defined=len(ww),scored=len(stayed),weight_fraction=stayed.abs().sum()/ww.abs().sum()))
    if name=='prefix_replay':
        prev=pd.read_csv(src/'Figure1E_GSE146395_Ageing_Source_Data.csv')
        for row in prev.itertuples():
            for age in ['Young','Aged']:
                old=getattr(row,age+'_P1_score')
                new=A.loc[(row.Prefix,age),'P1']
                audit.append(dict(prefix=row.Prefix,age=age,archived=old,replicated=new,error=abs(old-new)))
                assert abs(old-new)<1e-10
    if name in ['all_cells','prefix_replay']:
        ref[name]=np.select([~ref.index.isin(X.index),ref.index.isin(ok)],['absent_symbol','scored'],default='zero_variance')
run('all_cells',h)
run('prefix_replay',h[h.prefix.notna()],by='prefix')
run('shared_genes',h,allowed=shared)
run('equal_cell_weight',h,equal=True)
run('omit_old_CRE_fixed_scale',h[~h.old_CRE],fixed=True)
run('omit_old_CRE_rescaled',h[~h.old_CRE])
run('marker_proxy',h[h.capillary_proxy],allowed=features.difference(markers,sort=False))
r=pd.DataFrame(contrasts)
save(r,'Figure3_contrasts')
save(pd.DataFrame(coverage),'gene_coverage')
save(pd.concat(scores),'aggregate_scores')
save(pd.DataFrame(audit),'prefix_reconstruction')
save(pd.DataFrame(scaling),'scaling_sensitivity')
save(ref.reset_index(),'reference_genes')
save(pd.concat(detail),'gene_contributions')
print(r.round(5).to_string(index=False))
print(pd.DataFrame(coverage).head(8))
print('max archived score discrepancy',max(a['error'] for a in audit))
# External descriptive analysis. All genes provide the rank background.
pools=X.T.groupby([h['format'],h.age]).sum().T
xx=np.log2(1+1e6*pools.div(pools.sum(axis=0),axis=1))
xx.columns=['_'.join(a) for a in xx.columns]
xx=xx.sort_index()
res=model.analyse(xx)
rs=rank_scores(xx,res.mapping)
scores=res.scores.join(rs)
scores.to_csv(out/'age_scores.csv')
table=[]
for group in ['new_384','original_96']:
    diff=scores.loc[group+'_Aged']-scores.loc[group+'_Young']
    v=r.loc[(r.analysis=='all_cells')&(r.stratum==group)].iloc[0]
    np.testing.assert_allclose(diff[['P1','L','G']].astype(float),v[['P1','L','G']].astype(float),atol=1e-10)
    table.append({'format':group,**diff.to_dict()})
save(pd.DataFrame(table),'age_methods')
print(pd.DataFrame(table)[['format','P1','P1_singscore','P1_ssGSEA']])
