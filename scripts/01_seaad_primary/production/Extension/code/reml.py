# Independent profile likelihood for a Gaussian random intercept model.
import numpy as np, pandas as pd
from scipy.optimize import minimize_scalar
from scipy.stats import norm
def rd(p):return pd.read_table(p,float_precision='round_trip',keep_default_na=False,na_values=['NA'])
a=rd('results/benchmark.tsv')
res=[]
for cl,sub in a.groupby('cell'):
 d=rd('../v0.6_final/private/'+cl+'.tsv')
 H=pd.get_dummies(d.region,dtype=float).values
 J=pd.get_dummies(d.id,dtype=float).values
 k=J.sum(0);n=len(d)
 for ax,b in sub.groupby('axis'):
  z=d[ax].values
  # region-specific intercepts/slopes, not treatment coding
  X=np.c_[H,H*z[:,None],d.sex,d.multi,(d.age-d.age.mean())/8,(d.pmi-d.pmi.mean())/4]
  g=np.r_[np.zeros(6),np.full(6,1/6),np.zeros(4)]
  Y=np.log((d[['y'+str(i) for i in b.idx]].values+.5)/d.lib.values[:,None])+np.log(1e6)
  df=n-X.shape[1];XX=X.T@X;XY=X.T@Y;YY=(Y*Y).sum(0);T=J.T@X;U=J.T@Y
  for j,v in enumerate(b.itertuples()):
   u=U[:,j]
   def evaluate(theta,final=False):
    # V/sigma^2=I+exp(theta) JJ'
    w=1/(np.exp(-theta)+k)
    gram=XX-T.T@(w[:,None]*T);rhs=XY[:,j]-T.T@(w*u)
    beta=np.linalg.solve(gram,rhs)
    v0=(YY[j]-np.dot(w,u*u)-beta@rhs)/df
    if final:return g@beta,np.sqrt(v0*(g@np.linalg.solve(gram,g)))
    return np.log1p(k*np.exp(theta)).sum()+np.linalg.slogdet(gram)[1]+df*np.log(v0)
   sol=minimize_scalar(evaluate,method='bounded',bounds=(-26,10),options={'xatol':1e-8})
   assert sol.success
   B,S=evaluate(sol.x,True)
   res.append([v.idx,B,S,abs(B-v.lme_beta),abs(S-v.lme_se),abs(B/S)>norm.isf(v.cutoff/2),v.lme_p<=v.cutoff])
r=pd.DataFrame(res,columns='idx beta se diff_beta diff_se pass_check pass_R'.split())
r.to_csv('results/REML_verification.tsv',index=False,sep='\t')
print('profile checks',len(r),r.diff_beta.max(),r.diff_se.max(),(r.pass_check!=r.pass_R).sum())
print(r.nlargest(4,'diff_beta').to_string(index=False))
