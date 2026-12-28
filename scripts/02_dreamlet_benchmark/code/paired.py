"""Pairwise event tables on the frozen strict sample, and context from unselected M1."""
import pandas as pd,numpy as np
from scipy.stats import spearmanr
def load(p):return pd.read_table(p+'.tsv',keep_default_na=False,na_values=['NA'],float_precision='round_trip')
def save(u,p):pd.DataFrame(u).to_csv('results/Dreamlet_'+p+'.tsv',sep='\t',index=False,na_rep='NA',float_format='%.15g')
keys=['gene','cell','axis']
s=load('results/Dreamlet_estimates')
base=load('../ref/stage_A').query('family=="main" and model=="M1"')
c=load('../sea/results/comparisons').set_index(keys,verify_integrity=True)
g=s.query('model=="M1"').merge(base,on=keys,validate='1:1',suffixes=['_dl','_nb'])
assert len(g)==38914 and not s.duplicated(keys+['model']).any()
all_summary=[]
for name,w in [('all',g)]+list(g.groupby('cell')):
 v=w[w.valid&(w.status=='OK')]
 all_summary.append(dict(cell=name,n=len(w),joint=len(v),rho=spearmanr(v.beta_dl,v.beta_nb).statistic,flips=(v.beta_dl*v.beta_nb<0).sum(),mad=np.median(abs(v.beta_dl-v.beta_nb)),median_se_ratio=np.median(v.se_dl/v.se_nb)))
save(all_summary,'unselected_M1')
records=[]
for (cl,ax,j),w in s.groupby(['cell','axis','model']):
 assert w.logCPM_max_error.nunique()==1
 assert (w.valid==(np.isfinite(w.beta)&np.isfinite(w.se)&(w.se>0)&w.p.between(0,1))).all()
 records.append(dict(cell=cl,axis=ax,model=j,n=len(w),valid=w.valid.sum(),failed=(~w.valid).sum(),max_logCPM_error=w.logCPM_max_error.max()))
save(records,'fit_QC')
d=s[s.valid].pivot(index=keys,columns='model',values='beta').reindex(c.index)
r=c.loc[c.strict]
q=d.loc[r.index]
u=r[['M1_beta','M2_beta','M3_beta','M4_beta','beta']].copy()
u.columns=['M1','M2','M3','M4','B']
def events(x):
 e=pd.DataFrame(index=x.index)
 a=x.div(x.M1.replace(0,np.nan),axis=0).abs()
 e[['M2','M3','M4']]=a[['M2','M3','M4']]
 e['restriction']=a[['M3','M4']].min(axis=1,skipna=False)
 e['B_lower']=e['B_higher']=e['B_either']=a.B
 return e
nb=events(u);dl=events(q)
rows=[]
for label,group in [('all',nb)]+list(nb.groupby(level='axis'))+list(nb.groupby(level='cell'))+list(nb.groupby(level=['cell','axis'])):
 for event in group:
  pair=pd.concat([group[event],dl.loc[group.index,event]],axis=1,keys=['n','d']).dropna()
  flag=(pair>1.30) if event=='B_higher' else ((pair<.7)|(pair>1.30)) if event=='B_either' else (pair<.7)
  b=flag.n;h=flag.d
  rows.append(dict(stratum=' / '.join(label) if isinstance(label,tuple) else label,event=event,strict=len(group),joint=len(pair),nb=b.sum(),dl=h.sum(),both=(b&h).sum(),nb_only=(b&~h).sum(),dl_only=(~b&h).sum(),neither=(~b&~h).sum(),median_abs_ratio_gap=np.median(abs(pair.n-pair.d))))
save(rows,'paired')
j=s[s.gene.eq('GLRX3')&s.cell.eq('Oli')&s.axis.eq('CPS_Global_pTau')].copy()
assert len(j)==5
j['fixed_cutoff']=r.cutoff.iloc[0];j['support']=(j.p<=j.fixed_cutoff).where(j.valid)
j['retained']=abs(j.beta/j[j.model=='M1'].beta.item()).where(j.valid)
save(j,'GLRX3')
print('PASS | full model QC, unscreened M1 and paired events',len(rows),'strata')
