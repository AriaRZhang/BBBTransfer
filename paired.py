"""Recalculate paired results from the companion tables."""
from pathlib import Path
import pandas as pd,numpy as np
Path("recomputed").mkdir(exist_ok=True)
def read(n):
 k={'alpha_components':10,'directional':3,'pool_scores':13,'all_contrasts':13,'extra_median_ratio':13,'alpha_crossings':10}[n]
 return pd.read_csv(f'tables/S{k}/{n}.csv',float_precision='round_trip')
def save(t,n):
 p=Path('recomputed')/(n+'.csv')
 t.to_csv(p,index=False)
 old=pd.read_csv(f'tables/S14/{n}.csv')
 pd.testing.assert_frame_equal(old.reset_index(drop=True),pd.read_csv(p),rtol=1e-8,atol=1e-8)
A=read('alpha_components').set_index('Sample_name')
E=read('pool_scores')

groups={(r.Disease,r.Stage):(r.cases.split('|'),r.controls.split('|')) for r in read('directional').itertuples()}
groups['Stroke','72h']=tuple(E.loc[E.group==grp,'pool'].unique().tolist() for grp in ['MCAo','Sham'])
m=read('alpha_crossings').rename(columns={'Disease':'disease','Stage':'stage'}).assign(cohort='Munji')
ext=read('all_contrasts').query("cohort=='External' and method!='log'").assign(disease='Stroke')
extra=read('extra_median_ratio').query("method!='log'").assign(cohort='External',stage='72h',disease='Stroke',setting='median_ratio')
more=read('all_contrasts').query("cohort=='Munji' and method!='log' and setting!='native'").assign(disease='Stroke')
main=pd.concat([m.assign(setting='native'),ext,extra,more],ignore_index=True).assign(qc_pass=True,role='physiology')
data=main.reset_index(drop=True)
keys=['role','cohort','signature','qc_pass']
unit=keys+['disease','stage']
metrics=['z','singscore','ssGSEA']
gaps=[]
for k,v in data.groupby(unit+['setting']):
 assert len(v)==3 and v.alpha_ref.nunique()==1
 t=v.set_index('method')
 z=t.loc['z']
 for alg in metrics[1:]:
  r=t.loc[alg];mix=abs(z.g_ref-r.g_equal);eq=abs(z.g_equal-r.g_equal);ref=abs(z.g_ref-r.g_ref)
  gaps.append([*k,alg,mix,ref,eq,mix-ref,mix-eq,abs(z.g_equal-r.g_ref)])
g=pd.DataFrame(gaps,columns=unit+['setting','rank','mixed','ref','equal','gain_ref','gain_equal','reverse_mixed'])
save(g,'method_gaps')
ng=g.query("setting=='native'")
def summ(g):
 return g.groupby(keys+['rank']).agg(n=('ref','size'),mixed=('mixed','median'),ref=('ref','median'),equal=('equal','median'),smaller_ref=('gain_ref',lambda s:sum(s>1.e-10)),smaller_equal=('gain_equal',lambda s:sum(s>1.e-10)),median_gain_ref=('gain_ref','median'),median_gain_equal=('gain_equal','median')).reset_index()
s=summ(ng);save(s,'paired_summary')
save(pd.concat([summ(ng[(ng.cohort=='Munji')&(ng.disease!=i)]).assign(excluded=i) for i in m.disease.unique()]),'drop_model')
grid=[];dec=[]
for row in data.query("setting=='native'").itertuples():
 k,met=row.signature,row.method
 if row.cohort=='Munji':p=A[[k+'_'+met+'_'+i for i in 'LG']]
 else:p=E[(E.signature==k)&(E.method==met)].set_index('pool')[['L','G']]
 case,ct=groups[row.disease,row.stage];u=p.loc[case].values;v=p.loc[ct].values
 df=len(u)+len(v)-2;J=1-3/(4*df-1)
 cov=((len(u)-1)*np.cov(u.T)+(len(v)-1)*np.cov(v.T))/df
 info={i:getattr(row,i) for i in unit+['method']}
 def calc(w):
  c=np.array([w,1-w]);sd=np.sqrt(c@cov@c);mu=(u.mean(0)-v.mean(0))@c
  return mu,sd,J*mu/sd
 d0,sd0,g0=calc(.5);d1,sd1,g1=calc(row.alpha_ref)
 np.testing.assert_allclose([d0,d1,g0,g1],[row.delta_equal,row.delta_ref,row.g_equal,row.g_ref],atol=1e-8,rtol=1e-9)
 num=.5*J*(abs(d1)-abs(d0))*(1/sd1+1/sd0)
 den=.5*J*(abs(d1)+abs(d0))*(1/sd1-1/sd0)
 np.testing.assert_allclose(num+den,abs(g1)-abs(g0),atol=1e-10)
 ds=[]
 for x in np.linspace(0,1,101):
  w=.5+x*(row.alpha_ref-.5);d,sd,y=calc(w);ds.append(abs(y-g0))
  grid.append({**info,'fraction':x,'alpha':w,'g':y,'delta':d,'pooled_sd':sd,'distance_from_equal':ds[-1]})
 dec.append({**info,'alpha_ref':row.alpha_ref,'delta_equal':d0,'delta_ref':d1,'sd_equal':sd0,'sd_ref':sd1,'pooled_var_L':cov[0,0],'pooled_var_G':cov[1,1],'pooled_cov_LG':cov[0,1],'g_equal':g0,'g_ref':g1,'flip':g0*g1<0,'change_abs_g':abs(g1)-abs(g0),'mean_term':num,'sd_term':den,'distance':abs(g1-g0),'monotone_distance':min(np.diff(ds))>=-1e-9})
dec=pd.DataFrame(dec);grid=pd.DataFrame(grid)
assert len(dec)==117 and len(ng)==78
save(dec,'decomposition');save(grid,'paths')
q=dec.groupby(keys+['method']).agg(n=('g_ref','size'),alpha=('alpha_ref','first'),eq=('g_equal',lambda x:x.abs().median()),ref=('g_ref',lambda x:x.abs().median()),median_movement=('distance','median'),increase=('change_abs_g',lambda s:sum(s>0)),flips=('flip','sum'),monotone=('monotone_distance','sum')).reset_index()
save(q,'weight_summary')
save(grid.groupby(keys+['method','fraction']).distance_from_equal.median().reset_index(),'median_path')
# Additional diagnostic, equally weight both mixed cells of the two-by-two design.
s2=g.copy()
s2['mixed_avg']=(s2.mixed+s2.reverse_mixed)/2
s2['matched_avg']=(s2.ref+s2.equal)/2
s2['symmetric_gain']=s2.mixed_avg-s2.matched_avg
s2['direction']=np.select([s2.symmetric_gain>1e-10,s2.symmetric_gain< -1e-10],['smaller','larger'],default='unchanged')
save(s2,'symmetric_check')
print("Paired tables verified")
