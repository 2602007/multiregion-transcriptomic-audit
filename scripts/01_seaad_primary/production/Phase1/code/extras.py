from analysis import *
import subprocess
subprocess.run(['python3','code/no8.py'],check=True)
w=table('deep');a=table('stage_A')
q=w[key+['support_no8']]
if len(table('new_no8')):q=pd.concat([q,table('no8_extra')])
x=a[(a.model=='M1')&(a.q_no8<.05)].merge(q,how='left',on=key,validate='1:1')
assert x.support_no8.notna().all()
x['loss']=False
for m in ['M3','M4']:
 j=a[a.model==m][key+['beta','q_no8']].rename(columns={'beta':'b','q_no8':'q8'})
 x=x.merge(j,on=key,validate='1:1')
 x['loss']|=(x.q8>=.05)|(x.b*x.beta<0)|(abs(x.b/x.beta)<.7)
 x=x.drop(columns=['b','q8'])
x['allpass']=x.support_no8==x.n
x['event']=x['loss']&x.allpass
put(x.groupby('family').agg(selected=('gene','size'),strict=('allpass','sum'),events=('event','sum'),fraction=('event','mean')).reset_index(),'sensitivity_no8')
# synchronized random deletion contrasts; avoid estimating probabilities by treating correlated genes as independent
r=collect('random').merge(w[key+['family','M1_beta','M2_beta','ld_all_pass']],on=key,validate='m:1')
assert len(r)==100*len(w)
r['full_atten']=abs(r.ball)<.70*abs(r.M1_beta)
r['core_atten']=abs(r.bcore)<.70*abs(r.M2_beta)
r['valid_both']=r.ball.notna()&r.bcore.notna()
r['either_M1']=((abs(r.bcore)<.70*abs(r.M1_beta))|r.full_atten)&(r.ld_all_pass==1)
z=r.groupby(['family','draw']).agg(attempts=('gene','size'),both_ok=('valid_both','sum'),full_atten=('full_atten','sum'),core_atten=('core_atten','sum'),strict_any_vs_M1=('either_M1','sum')).reset_index()
put(z,'synchronized_draws')
summary=[]
for f,x in w.groupby('family'):
 v=z[z.family==f].strict_any_vs_M1
 obs=int(((x.ld_all_pass==1)&x.atten_either).sum())
 summary.append([f,obs,v.min(),v.median(),v.max(),(1+(v>=obs).sum())/(1+len(v))])
put(pd.DataFrame(summary,columns=['family','observed','min','median','max','empirical_tail']),'synchronized_tail')
# Descriptive risk strata. No causal or model-selection interpretation.
features=[]
for f,x in w[w.ld_all_pass==1].groupby('family'):
 x=x.copy()
 x['expression']=pd.qcut(x.median_umi.rank(method='average'),4,labels=False,duplicates='drop')
 x['inter_BH']=np.where(x.inter_p.isna(),'invalid',np.where(x.inter_p_q<.05,'yes','no'))
 x['curve_BH']=np.where(x.curve_p.isna(),'invalid',np.where(x.curve_p_q<.05,'yes','no'))
 for k in ['cell','axis','expression','inter_BH','curve_BH','ld_peak_in_tail']:
  for level,v in x.groupby(k):
   features.append([f,k,level,len(v),v.loss_or_atten.sum(),v.loss_or_atten.mean(),v.atten_either.mean()])
put(pd.DataFrame(features,columns=['family','feature','level','strict_n','events','event_fraction','atten_fraction']),'vulnerability_strata')
# Regional availability and demographic covariates
from prepare import layout,derived,design,D,B,cells
d,_,_=layout();s=design(d)
v=derived('donor_covariates').set_index(D)
g=derived('global_scores').set_index(D)
g['LATE']=v.LATE.map({'Not Identified':0,**{'LATE Stage '+str(i):i for i in range(1,4)}})
res=[]
for c in cells:
 df=d[d.cell==c]
 for reg in ['AnG','DFC','HIP','LEC','MEC','MTG','M3vsM1']:
  z=g.loc[df[D].unique()] if reg=='M3vsM1' else g
  if reg=='M3vsM1':
   n=df[df[B].isin(['DFC','MEC','MTG'])].groupby(D).size()
   kept=n[n==3].index
  else:kept=df[df[B]==reg][D]
  for ax in ['CPS_Global_ABeta','CPS_Global_pTau','LATE']:
   i=z.index.isin(kept)
   y=z.loc[i,ax].dropna();h=z.loc[~i,ax].dropna()
   smd=(y.mean()-h.mean())/np.sqrt((y.var()+h.var())*.5) if min(len(y),len(h))>=5 else np.nan
   res.append([c,reg,ax,len(y),len(h),y.mean() if len(y)>=5 else np.nan,h.mean() if len(h)>=5 else np.nan,smd])
put(pd.DataFrame(res,columns='cell region axis kept_n absent_n kept_mean absent_mean smd'.split()),'missingness')
from strata import extra
extra()
from threshold import audit
audit()
