"""Audit one biological contrast from aligned, paired scoring methods."""
import argparse
from pathlib import Path
import numpy as np
import pandas as pd
from .sensitivity import sweep, crossing

def decompose(case, control, alpha):
    """Compare equal and retained arm weights at fixed sample-level L and G."""
    a,b=np.asarray(case,float),np.asarray(control,float)
    d,g=sweep(a,b,[.5,alpha])
    if not np.isfinite(g).all():
        raise ValueError("Undefined g: zero or nonfinite pooled SD")
    u,v=a.mean(0)-b.mean(0)
    df=len(a)+len(b)-2
    j=1-3/(4*df-1)
    cov=((len(a)-1)*np.cov(a.T)+(len(b)-1)*np.cov(b.T))/df
    w=np.array([[.5,.5],[alpha,1-alpha]])
    sd=np.sqrt(np.diag(w@cov@w.T))
    if not np.all(sd>0):
        raise ValueError("Invalid variance")
    scale=j/sd
    mean_term=(abs(d[1])-abs(d[0]))*scale.mean()
    sd_term=np.abs(d).mean()*(scale[1]-scale[0])
    return dict(alpha_ref=alpha,delta_L=u,delta_G=v,alpha_star=float(crossing(u,v)),
                flip=bool(d[0]*d[1]<0),delta_equal=d[0],delta_ref=d[1],
                sd_equal=sd[0],sd_ref=sd[1],pooled_cov_LG=cov[0,1],
                g_equal=g[0],g_ref=g[1],change_abs_g=abs(g[1])-abs(g[0]),
                mean_term=mean_term,sd_term=sd_term)

def gaps(z_equal,z_ref,rank_equal,rank_ref):
    """Absolute gaps between signed g values. Positive gain means smaller gap."""
    if not np.isfinite([z_equal,z_ref,rank_equal,rank_ref]).all():
        raise ValueError("g must be finite")
    mixed=abs(z_ref-rank_equal)
    reverse=abs(z_equal-rank_ref)
    equal=abs(z_equal-rank_equal)
    ref=abs(z_ref-rank_ref)
    return dict(mixed=mixed,reverse_mixed=reverse,equal=equal,ref=ref,
                gain_ref=mixed-ref,gain_equal=mixed-equal,
                symmetric_gain=(mixed+reverse-ref-equal)/2)

def midpoint(z_ref, rank_equal, rank_ref):
    """Fixed-z absolute-gap diagnostic for signed effects, with 1e-10 tie tolerance."""
    z,a,b=map(float,(z_ref,rank_equal,rank_ref))
    if not np.isfinite([z,a,b]).all():
        raise ValueError("g must be finite")
    m=a/2+b/2 if a!=b else None
    gain=abs(z-a)-abs(z-b)
    decision="unchanged" if abs(gain)<=1e-10 else ("narrower" if (b>a)==(z>m) else "wider")
    return dict(z_ref=z,rank_equal=a,rank_ref=b,z_midpoint=m,
                z_minus_midpoint=None if m is None else z-m,
                gain=gain,gap_direction=decision)

def audit(frame,alpha):
    """Input one signature, one contrast. Each scoring method uses identical sample IDs."""
    cols=['sample','group','method','L','G']
    if not set(cols).issubset(frame):
        raise ValueError('Required columns: '+','.join(cols))
    t=frame[cols].copy()
    if t.empty or t.isna().any().any():
        raise ValueError('Input contains missing values')
    for col in cols[:3]:
        t[col]=t[col].astype(str).str.strip()
        if t[col].eq('').any():
            raise ValueError('Empty identifier')
    if set(t.group)!={'case','control'} or 'z' not in set(t.method) or t.method.nunique()<2:
        raise ValueError('Use case/control and z plus at least one comparison method')
    if t.duplicated(['sample','method']).any() or t.groupby('sample').group.nunique().max()>1:
        raise ValueError('Duplicate or conflicting samples')
    rows=[];paths=[];omitted=[]
    for method,p in t.groupby('method'):
        if len(p)!=t['sample'].nunique():
            raise ValueError('All methods require identical sample sets')
        a,b=[p.loc[p.group==c,['L','G']].to_numpy(float) for c in ('case','control')]
        out=decompose(a,b,alpha)
        rows.append(dict(method=method,**out))
        grid=np.linspace(.5,alpha,101)
        delta,g=sweep(a,b,grid)
        paths.extend(dict(method=method,alpha=x,delta=y,g=h) for x,y,h in zip(grid,delta,g))
        for name in p['sample']:
            sub=p[p['sample']!=name]
            one,two=[sub.loc[sub.group==c,['L','G']].to_numpy(float).mean(0) for c in ('case','control')]
            u,v=one-two
            de=(u+v)/2
            dr=alpha*u+(1-alpha)*v
            omitted.append(dict(method=method,omitted=name,delta_equal=de,delta_ref=dr,
                                alpha_star=float(crossing(u,v)),flip=de*dr<0))
    r=pd.DataFrame(rows).set_index('method')
    z=r.loc['z']
    comparison=[dict(method=m,**gaps(z.g_equal,z.g_ref,y.g_equal,y.g_ref))
                for m,y in r.iterrows() if m!='z']
    mid=[dict(method=m,**midpoint(z.g_ref,y.g_equal,y.g_ref))
         for m,y in r.iterrows() if m!='z']
    return dict(midpoints=pd.DataFrame(mid),effects=r.reset_index(),paths=pd.DataFrame(paths),
                comparisons=pd.DataFrame(comparison),omissions=pd.DataFrame(omitted))

def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('components')
    parser.add_argument('--alpha',type=float,required=True)
    parser.add_argument('--out',type=Path,required=True)
    args=parser.parse_args()
    tables=audit(pd.read_csv(args.components,dtype={'sample':str}),args.alpha)
    args.out.mkdir(parents=True,exist_ok=True)
    for name,frame in tables.items():
        frame.to_csv(args.out/(name+'.csv'),index=False)
if __name__=='__main__':
    main()
