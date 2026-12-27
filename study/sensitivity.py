"""Continuous analysis on 52 original mice. Programme selection and analyses exploratory."""
from pathlib import Path
import pandas as pd
import numpy as np
from bbbtransfer.ranks import singscore,ssgsea
from bbbtransfer.sensitivity import sweep,crossing
from bbbtransfer import BBBTransfer
root=Path(__file__).resolve().parent
o=root/'results'
def read(name):return pd.read_csv(o/(name+'.csv'),float_precision='round_trip')
s=read('scores').set_index('Sample_name')
c=read('directional')
x=pd.read_csv(root/'inputs/munji.csv',float_precision='round_trip').set_index('Ensembl_ID').drop(columns='Gene')
x=BBBTransfer.prepare(x,'ensembl').sort_index().loc[:,s.index]
sd=x.std(axis=1,ddof=0)
xv=x[sd>1e-12]
z=xv.sub(xv.mean(axis=1),axis=0).div(sd.loc[xv.index],axis=0)
m=read('mapping').query("status=='scored'").set_index('key')
sets={'P1':m[m.module=='P1'],'P2':m[m.module=='P2'],'Full':m}
ranksets={}
for k,r in sets.items():
    for label,sign in [('L',-1),('G',1)]:
        ranksets[k+label]=list(r.index[r.weight*sign>0])
ranks={'singscore':singscore(x,ranksets),'ssGSEA':ssgsea(x,ranksets)}
alpha=np.linspace(0,1,101)
rows=[];curves=[];summ=[];arms=pd.DataFrame(index=s.index)
for k,r in sets.items():
    w=r.weight
    mass=w[w<0].abs().sum()/w.abs().sum()
    def component(t):return t@z.loc[t.index]/t.abs().sum()
    Z=pd.DataFrame({'L':component(w[w<0]),'G':component(w[w>0])})
    for method in ['z','singscore','ssGSEA']:
        pair=Z if method=='z' else pd.DataFrame({'L':-ranks[method][k+'L'],'G':ranks[method][k+'G']})
        arms[[k+'_'+method+'_L',k+'_'+method+'_G']]=pair
        if method=='z':
            np.testing.assert_allclose(pair.L*mass+pair.G*(1-mass),s[k+'_weighted' if k!='P2' else k],atol=1e-10)
        elif k!='P2':
            np.testing.assert_allclose(pair.sum(axis=1),s[k+'_'+method],atol=1e-9)
            np.testing.assert_allclose(pair.L*mass+pair.G*(1-mass),s[k+'_'+method+'_mass'],atol=1e-9)
        grid=np.r_[alpha,mass]
        effects=[];changes=[];rr=[]
        for v in c.itertuples():
            a,b=[pair.loc[i.split('|')].values for i in [v.cases,v.controls]]
            dl,dg=a.mean(0)-b.mean(0)
            q=float(crossing(dl,dg))
            d,g=sweep(a,b,grid)
            np.testing.assert_allclose(d,dl*grid+(1-grid)*dg,atol=1e-9)
            if np.isfinite(q):
                assert abs(q*dl+(1-q)*dg)<1e-9
            flip=d[50]*d[-1]<0
            # Single-mouse omission within the contrast, holding all gene transforms fixed.
            loo=np.array([np.delete(a,i,axis=0).mean(0)-b.mean(0) for i in range(len(a))]+
                         [a.mean(0)-np.delete(b,i,axis=0).mean(0) for i in range(len(b))])
            roots=crossing(*loo.T)
            persistent=np.all((loo*np.array([dl,dg]))>0) and np.isfinite(q)
            rr.append(dict(signature=k,method=method,Disease=v.Disease,Stage=v.Stage,alpha_ref=mass,
                         delta_L=dl,delta_G=dg,alpha_star=q,delta_equal=d[50],delta_ref=d[-1],
                         g_equal=g[50],g_ref=g[-1],flip_equal_ref=flip,stable_opposition=persistent,
                         n_omit=len(loo),n_omit_with_root=np.isfinite(roots).sum(),
                         min_omission_root=roots.min() if persistent else np.nan,
                         max_omission_root=roots.max() if persistent else np.nan))
            effects.append(g);changes.append(d)
            curves.extend([k,method,v.Disease,v.Stage,aa,dd,gg] for aa,dd,gg in zip(grid,d,g))
        effects=np.asarray(effects);changes=np.asarray(changes)
        assert np.isfinite(effects).all()
        rows.extend(rr)
        for j,f in enumerate(grid):
            summ.append([k,method,f,'reference' if j==101 else 'grid',np.median(abs(effects[:,j])),
                (changes[:,j]>0).sum(),(changes[:,j]*changes[:,50]<0).sum()])
pd.DataFrame(curves,columns='signature method disease stage alpha delta g'.split()).to_csv(o/'alpha_curves.csv',index=False)
arms.to_csv(o/'alpha_components.csv')
R=pd.DataFrame(rows);R.to_csv(o/'alpha_crossings.csv',index=False)
T=pd.DataFrame(summ,columns='signature method alpha evaluation median_abs_g higher flips_vs_equal'.split())
T.to_csv(o/'alpha_summary.csv',index=False)
H=R.groupby(['signature','method'],sort=False).agg(roots=('alpha_star','count'),stable=('stable_opposition','sum'),flips=('flip_equal_ref','sum'),g50=('g_equal',lambda a:a.abs().median()),g_ref=('g_ref',lambda a:a.abs().median()))
H.to_csv(o/'alpha_overview.csv')
print(H)
print(R.query("signature=='Full' and Disease=='Stroke' and method=='z'").T)
print(R[R.flip_equal_ref][['signature','method','Disease','Stage','alpha_star']])
