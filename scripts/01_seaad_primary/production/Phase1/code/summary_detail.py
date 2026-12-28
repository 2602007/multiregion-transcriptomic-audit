from analysis import *
w=table('deep')
def subsetrows():
 for fam,u in w.groupby('family'):
  for ax,r in [('both',u)]+list(u.groupby('axis')):
   for name,v in [('strict',r[r.ld_all_pass==1]),('high',r[r.ld_atleast80==1])]:
    for event in ['lost_either','atten_either','loss_or_atten']:
     x=v[v[event]];q=x[x.both_tail]
     y=q.extreme.sum();z=q.extreme_BH.sum()
     yield [fam,ax,name,event,len(r),len(v),len(x),len(x)/len(r),len(x)/len(v) if len(v) else np.nan,len(q),y,y/len(q) if len(q) else np.nan,z,z/len(q) if len(q) else np.nan]
put(pd.DataFrame(subsetrows(),columns='family axis LODO event M1 passed joint fraction_M1 fraction_passed both_valid nominal fraction_nominal BH fraction_BH'.split()),'event_summary')
# Leave whole genes out of each descriptive rate to detect domination by a repeated gene.
a=w[(w.family=='main')&(w.ld_all_pass==1)].copy()
a['inter_BH']=np.where(a.inter_p.isna(),'invalid',np.where(a.inter_p_q<.05,'yes','no'))
a['expression']=pd.qcut(a.median_umi.rank(method='average'),4,labels=False,duplicates='drop')
a['curve_BH']=np.where(a.curve_p.isna(),'invalid',np.where(a.curve_p_q<.05,'yes','no'))
rows=[]
for col in ['cell','axis','expression','inter_BH','curve_BH','ld_peak_in_tail']:
 for lev,r in a.groupby(col):
  n=len(r);h=r.atten_either.sum()
  z=r.groupby('gene').agg(lost=('atten_either','sum'),n=('gene','size'))
  v=(h-z.lost)/(n-z.n)
  rows.append([col,lev,n,len(z),h,h/n,v.min(),v.max()])
put(pd.DataFrame(rows,columns='feature level strict genes severe fraction min_leave_gene max_leave_gene'.split()),'feature_stability')
cases=table('worked_cases')
t=cases.merge(w[key+['M3_ratio','M4_ratio','dual_p_q','ld_actual','m3_tail_q','m4_tail_q']],on=key,how='left',validate='1:1')
put(t,'case_detail')
# Compare counts among keys valid across all 100 paired masks.
r=collect('random').merge(w[key+['family','ld_all_pass','M1_beta','atten_either','indeterminate']],on=key,validate='m:1')
r=r[(r.ld_all_pass==1)&~r.indeterminate].copy()
r['ok']=r.bcore.notna()&r.ball.notna()
r=r[r.groupby(key).ok.transform('all')]
r['severe']=(r.bcore.abs()<.7*r.M1_beta.abs())|(r.ball.abs()<.7*r.M1_beta.abs())
rows=[]
for f,y in r.groupby('family'):
 for ax,t in [('both',y)]+list(y.groupby('axis')):
  v=t.groupby('draw').severe.sum()
  u=t[t.draw==1];obs=u.atten_either.sum()
  rows.append([f,ax,len(u),obs,v.min(),v.median(),v.max(),(1+(v>=obs).sum())/(1+len(v))])
put(pd.DataFrame(rows,columns='family axis valid_all observed min median max empirical_tail'.split()),'synchronized_complete')
