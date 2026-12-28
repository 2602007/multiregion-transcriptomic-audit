from pathlib import Path as P
import numpy as np,pandas as pd
from scipy.stats import norm
D=P('source_data');R=P('results')
def read(f):return pd.read_table(f,keep_default_na=False,na_values=['NA'],float_precision='round_trip')
def save(df,p):df.to_csv(p,sep='\t',index=False,na_rep='NA',float_format='%.15g')
def rd(n):return read((D if n.startswith(('P0_','P1_','V5_')) else R)/(n+'.tsv'))
def pick(x,**kw):
 for k,v in kw.items():x=x[x[k]==v]
 return x
def one(x,**kw):
 t=pick(x,**kw);assert len(t)==1,kw
 return t.iloc[0]
def n(x):return f'{int(x):,}'
def fmt(x,k=3):return f'{x:.{k}f}'.replace('-','−')
def pct(x):return fmt(100*x,2)+'%'
cs=['Ast','Exc','Inh','Oli','Opc'];regs=['AnG','DFC','HIP','LEC','MEC','MTG'];axes=['CPS_Global_ABeta','CPS_Global_pTau']
ad=rd('comparisons');s=ad[ad.strict];v=s[s.status==0];w=rd('slopes');summ=rd('summary');bd=rd('boundary');ov=rd('overlap');cases=rd('cases')
cov=rd('V5_availability').query('cell!="MicroPVM"').pivot(index='cell',columns='region',values='eligible').loc[cs,regs]
cl=rd('V5_class_filter').set_index('cell').loc[cs]
d=rd('V5_deep').query('family=="main"');dd=d[d.ld_actual==d.ld_support]
th=pick(rd('V5_threshold_sensitivity'),family='main',subset='strict',baseline='M1').set_index('target')
mc=rd('P0_montecarlo').set_index('test');jd=rd('P0_joint_draws');q=rd('P0_quality');rin=rd('P0_rin').set_index('cell')
lin=rd('P0_linear_summary').set_index('model');sim=rd('P1_outcomes').set_index('sid');tg=rd('P1_targets').set_index(['sid','model'])
small=rd('P1_small_sample');fresh=rd('P1_independent_summary');pair=rd('P1_paired');prot=pick(rd('P0_backlink'),stage='strict',rule='expanded')
tech=pick(rd('P0_panel_summary'),axis='both',test='M3_M4_vs_M1').set_index('scenario')
scenes={'exclude_SA':'Exclude severe','SA_adjust':'Adjust severe','ph':'Brain pH','ph_PC':'pH + subtype PCs','ph_RIN':'pH + RIN','separate_multi':'Platform fractions','median_ratio':'Median ratio','nuc100':'Higher nucleus floor'}
a=one(summ,scope='all',cell='all',axis='both');z=one(summ,scope='strict',cell='all',axis='both')
bo=pick(bd,scope='all',cell='all',axis='both').set_index('bin')
def qual(c,k,g):return one(q,cell=c,variable=k,retained=g)['mean']
def smd(c,k):
 x=pick(q,cell=c,variable=k).set_index('retained')
 return (x.loc['in','mean']-x.loc['out','mean'])/np.sqrt(np.mean(x.sd**2))
core_counts={c:int(one(rin.reset_index(),cell=c).kept) for c in cs}
PANEL=tech.loc[list(scenes)]
def trow(i,key):return tg.loc[(i,str(key))]
def sp(i,k):return one(small,sid=i,method=k)
def pr(a,k):return one(prot,axis=a,metric=k)
def write_tables():
 t1=pd.DataFrame([[c,n(cl.loc[c].eligible),n(cl.loc[c].donors),n(cl.loc[c].rows),n(core_counts[c]),n(g.hits),n(g.strict)] for c in cs for g in [one(rd('input_checks'),cell=c)]],columns=['Class','Genes','Donors','Rows','Complete','M1 hits','Strict'])
 t2=pd.DataFrame([[k,n(v.valid),n(v.BH_loss),n(v.same_only_tighter_BH),n(v.same_fails_both),n(v.attenuation),fmt(v.median_ratio)] for k,v in th.iterrows()],columns=['Fit','Valid','Lost','BH only','Both lines','Reduced','Ratio'])
 t3=pd.DataFrame([[g.cell,n(g.total),n(g.valid),n(g.atten),n(g.amp),n(g.lost),fmt(g.se50),fmt(g.se90)] for g in pick(summ,scope='strict',axis='both').itertuples()],columns=['Class','Strict','Valid','Lower','Higher','Lost','SE ratio','P90'])
 t4=pd.DataFrame([[lab,method,fmt(p.before),fmt(p.after),fmt(p.random025)+' to '+fmt(p.random975),fmt(p.cluster025)+' to '+fmt(p.cluster975)] for lab,ax in zip(['pTau','Aβ'],axes[::-1]) for k,method in zip(['pair','equal','median'],['Pair','Gene weight','Gene median']) for p in [pr(ax,k)]],columns=['Axis','Unit','Before','After','Matched range','Change interval'])
 for i,x in enumerate([t1,t2,t3,t4],1):save(x,P(f'tables/Table_{i}.tsv'))
if __name__=='__main__':write_tables()

