"""Sensitivity of a signed two-component score to the cortical coefficient."""
import numpy as np

def crossing(delta_L, delta_G):
    """Interior zeros only. Endpoint zeros, equal inputs and flat zeros return NaN."""
    l,g=np.broadcast_arrays(np.asarray(delta_L,float),np.asarray(delta_G,float))
    if not (np.isfinite(l).all() and np.isfinite(g).all()):
        raise ValueError("Contrasts must be finite")
    opposite=((l>0)&(g<0))|((l<0)&(g>0))
    return np.divide(-g,l-g,out=np.full_like(l,np.nan),where=opposite)

def sweep(case,control,alpha):
    """Return mean differences and signed Hedges' g. Rows are mice, columns L and G."""
    case,control,alpha=[np.asarray(t,float) for t in (case,control,alpha)]
    if (alpha.ndim!=1 or not len(alpha) or not np.isfinite(alpha).all() or
        np.any((alpha<0)|(alpha>1))):
        raise ValueError("Supply a nonempty vector of weights in [0,1]")
    if any(t.ndim!=2 or len(t)<2 or t.shape[1]!=2 or not np.isfinite(t).all()
           for t in (case,control)):
        raise ValueError("Use a finite n by 2 matrix with n >= 2 per group")
    weights=np.stack((alpha,1-alpha))
    a,b=case@weights,control@weights
    diff=a.mean(axis=0)-b.mean(axis=0)
    df=len(a)+len(b)-2
    sd=np.sqrt(((len(a)-1)*a.var(axis=0,ddof=1)+(len(b)-1)*b.var(axis=0,ddof=1))/df)
    return diff,np.divide((1-3/(4*df-1))*diff,sd,out=np.full_like(diff,np.nan),where=sd>0)
