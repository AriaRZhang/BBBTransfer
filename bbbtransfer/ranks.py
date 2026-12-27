"""Optional direction-aware rank baselines. Provide a full expression background."""
import pandas as pd
import numpy as np

def singscore(x, sets, ties='min'):
    """Independent implementation of the directed, centered singscore arm formula."""
    if ties not in ('min','average'):
        raise ValueError('Unknown tie rule')
    ranks=x.rank(method=ties,axis=0)
    n=len(x)
    result={}
    for label, genes in sets.items():
        k=len(genes)
        if not 0<k<n or len(set(genes))!=k:
            raise ValueError("Need a unique nonempty proper subset")
        result[label]=(ranks.loc[genes].mean(axis=0)-(k+1)/2)/(n-k)-0.5
    return pd.DataFrame(result)

def ssgsea(x, sets):
    """Raw ssGSEA ES per arm, without range normalization across samples."""
    import gseapy as gp
    fit=gp.ssgsea(data=x.copy(),gene_sets=sets,outdir=None,sample_norm_method='rank',
                  correl_norm_type='rank',min_size=1,max_size=len(x)-1,weight=0.25,
                  permutation_num=0,ascending=False,threads=1,no_plot=True,seed=123)
    es=fit.res2d.pivot(index='Name',columns='Term',values='ES')
    return es.loc[x.columns,list(sets)].astype(float)

def rank_scores(x, mapping, ties='min'):
    """Use mapped variable genes, two arms per scope. Positive = ME-like shift."""
    keep=mapping.query("status=='scored'")
    sets={}
    for scope in ['P1','Full']:
        r=keep[keep.module=='P1'] if scope=='P1' else keep
        sets[scope+'_L']=r.loc[r.weight<0,'key'].tolist()
        sets[scope+'_G']=r.loc[r.weight>0,'key'].tolist()
    out={}
    for name,table in [('singscore',singscore(x,sets,ties)),('ssGSEA',ssgsea(x,sets))]:
        for scope in ['P1','Full']:
            key=scope+'_'+name
            out[key+'_L']=-table[scope+'_L']
            out[key+'_G']= table[scope+'_G']
            out[key]=out[key+'_L']+out[key+'_G']
    return pd.DataFrame(out)

def compare(x, ids='symbol', ties='min'):
    """Compute benchmark scores from the full normalized matrix. Each column is a sample.
    The returned frame is indexed by sample. Mass matching only reweights the two arms.
    """
    from .core import BBBTransfer
    model=BBBTransfer()
    x=model.prepare(x,ids).sort_index()
    fit=model.analyse(x,ids=ids)
    if len(x)<=len(fit.mapping.query("status=='scored'")):
        raise ValueError("A full-transcriptome ranking background is needed")
    rank=rank_scores(x,fit.mapping,ties)
    selected=fit.mapping[fit.mapping.status=='scored']
    for k in ['P1','Full']:
        ww=selected if k=='Full' else selected[selected.module=='P1']
        w=ww.set_index('key').weight
        y=x.loc[w.index]
        zz=y.sub(y.mean(axis=1),axis=0).div(y.std(axis=1,ddof=0),axis=0)
        rank[k+'_weighted']=fit.scores['P1' if k=='P1' else 'full_reference']
        rank[k+'_unweighted']=np.sign(w)@zz/len(w)
        rank[k+'_balanced']=(zz[w>0].mean()-zz[w<0].mean())/2
        for algorithm in ['singscore','ssGSEA']:
            key=k+'_'+algorithm
            f=w[w<0].abs().sum()/w.abs().sum()
            rank[key+'_mass']=rank[key+'_L']*f+rank[key+'_G']*(1-f)
    return rank.rename_axis('sample')
