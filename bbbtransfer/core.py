"""Apply the archived mouse reference to a normalized gene-by-sample cohort."""
from dataclasses import dataclass
from pathlib import Path
import numpy as np
import pandas as pd

ROOT = Path(__file__).parent

@dataclass
class Result:
    scores: pd.DataFrame
    coverage: pd.DataFrame
    mapping: pd.DataFrame
    contributions: pd.DataFrame

    def save(self, folder):
        path = Path(folder)
        path.mkdir(parents=True, exist_ok=True)
        for name, table in vars(self).items():
            table.to_csv(path/(name+'.csv'))

class BBBTransfer:
    """Immutable specification version, with cohort-specific centering and scaling."""
    version = "1.0.1"

    @classmethod
    def load_reference(cls, version="1.0.1"):
        if version != cls.version:
            raise ValueError("Only model 1.0.1 is bundled")
        return cls()

    def __init__(self):
        self.reference = pd.read_csv(ROOT/"reference.csv",float_precision="round_trip")
        self.axes = pd.read_csv(ROOT/"axes.csv")
        r = self.reference
        if (len(r)!=444 or not r.gene.is_unique or not r.ensembl.dropna().is_unique
            or not np.allclose(np.tanh(r.published_log2FC/2),r.weight,atol=1e-12,rtol=0)):
            raise ValueError("Invalid reference table")

    @staticmethod
    def prepare(x, ids):
        if ids not in ('symbol','ensembl'):
            raise ValueError("ids must be symbol or ensembl")
        if not isinstance(x,pd.DataFrame) or x.shape[1]<2 or not len(x):
            raise ValueError("Supply a genes x samples DataFrame with at least two samples")
        if x.index.hasnans or x.columns.hasnans:
            raise ValueError("Missing identifiers")
        x = x.astype(float).copy()
        x.index = x.index.astype(str).str.strip()
        x.columns = x.columns.astype(str).str.strip()
        if ids=='ensembl':
            x.index = x.index.str.replace(r'\.\d+$','',regex=True)
        if (not x.index.is_unique or not x.columns.is_unique or '' in x.index or '' in x.columns
            or not np.isfinite(x.to_numpy()).all()):
            raise ValueError("Use unique nonempty identifiers and finite expression values")
        return x

    def analyse(self, x, ids='symbol', min_coverage=0.0):
        """Return scores, weight coverage, gene audit and additive module contributions.
        min_coverage applies to retained absolute weight for each module and arm.
        """
        if not 0<=min_coverage<=1:
            raise ValueError("min_coverage must lie in [0,1]")
        x = self.prepare(x,ids)
        r = self.reference.set_index("gene").copy()
        r["key"] = r.ensembl if ids=='ensembl' else r.index
        sd = x.std(axis=1,ddof=0)
        z = x.sub(x.mean(axis=1),axis=0).div(sd.where(sd>1e-12),axis=0)
        r['status'] = np.select([r.key.isna(),~r.key.isin(x.index),r.key.map(sd)<=1e-12],
                                 ['no_unique_ID','absent','constant'],default='scored')
        ok = r.status.eq('scored')
        w = r.weight
        contrib = z.reindex(r.key[ok]).set_axis(r.index[ok]).mul(w[ok],axis=0)
        scores, coverage = {}, []
        for label, mask in [('P1',r.module=='P1'),('P2',r.module=='P2'),('Full',r.module.notna())]:
            mass = w[ok & mask].abs().sum()
            for arm, use in [('all',mask),('cortex',mask & (w<0)),('ME',mask & (w>0))]:
                selected = use & ok
                denom = w[selected].abs().sum()
                frac = denom/w[use].abs().sum()
                coverage.append([label,arm,int(use.sum()),int(selected.sum()),denom,frac])
                if label=='P2' and not mass:
                    scores['P2'] = pd.Series(np.nan,index=x.columns)
                if label=='P2' and not min_coverage and (arm!='all' or not mass):
                    continue
                if denom==0 or frac+1e-14<min_coverage:
                    raise ValueError(f"Insufficient coverage for {label} {arm}: {frac:.3f}")
                total = contrib.loc[r.index[selected]].sum(axis=0)
                if arm=='all':
                    scores[label if label!='Full' else 'full_reference'] = total/mass
                elif label!='P2':
                    if label=='P1':
                        scores['P1_'+arm] = total/mass
                    key = ('P1_' if label=='P1' else '') + ('L' if arm=='cortex' else 'G')
                    scores[key] = total/denom
        scores['D'] = scores['L'] - scores['G']
        for name, group in self.axes.groupby("axis",sort=False):
            wt = group.set_index("gene" if ids=='symbol' else "ensembl_id").orientation
            keep = wt.index.intersection(sd[sd>1e-12].index)
            scores[name] = z.loc[keep].mul(wt.loc[keep],axis=0).mean()
            coverage.append([name,'all',len(wt),len(keep),float(len(keep)),len(keep)/len(wt)])
        c = pd.DataFrame(coverage,columns=['set','arm','defined','scored','mass','fraction'])
        c.index.name='row'
        contrib = contrib.div(w[ok].abs().groupby(r.module[ok]).transform('sum'),axis=0)
        return Result(pd.DataFrame(scores).rename_axis('sample'),c,r,contrib)

    def score(self, x, **kwargs):
        return self.analyse(x,**kwargs).scores

    def decompose(self, x, **kwargs):
        return self.score(x,**kwargs)[['P1_cortex','P1_ME','P1_L','P1_G','L','G','D']]
