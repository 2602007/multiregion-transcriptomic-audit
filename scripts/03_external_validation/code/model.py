from common import *
import ctypes as ct
lib=ct.CDLL(str(P('private/reml.dylib').absolute()))
lib.fit.argtypes=[ct.c_int]*3+[np.ctypeslib.ndpointer(dtype=np.float64,flags='C_CONTIGUOUS')]*4
lib.fit.restype=None
def model(t,Y,ax,inter=False,adj=False):
 R=pd.get_dummies(t.region,dtype=float)
 z=t[ax+'_z'].values[:,None]
 age=t.age_z.values[:,None]
 nuisance=[age]
 if adj:nuisance+=[t[['ph_z','pmi_min']].values,pd.get_dummies(t[['sex','race']],drop_first=True,dtype=float).values]
 X=np.column_stack([*nuisance,R,z*R.values if inter else z])
 Z=pd.get_dummies(t.id,dtype=float).values
 p=X.shape[1];m=len(t)-p
 assert np.linalg.matrix_rank(X)==p and m>Z.shape[1]
 # In the residual space of X, diagonalise (I-H)ZZ'(I-H) via its donor Gram matrix.
 inv=np.linalg.inv(X.T@X);pinv=inv@X.T;G=pinv@Z
 lam,U=np.linalg.eigh(np.diag(Z.sum(0))-(X.T@Z).T@G);ok=lam>1e-8
 # Null directions of the projected incidence Gram matrix do not contribute
 # residual information but enter Var(beta) with coefficient h.
 G0=G@U[:,~ok]
 lam=lam[ok];U=U[:,ok];G=G@U
 b0=pinv@Y;res=Y-X@b0;proj=U.T@(Z.T@res)
 v=np.ascontiguousarray((proj**2/lam[:,None]).T)
 e=np.sum(res*res,axis=0)-v.sum(axis=1)
 assert np.min(e)>0
 h=np.zeros(len(e));lib.fit(len(h),len(lam),m,lam,v,e,h)
 k=1/(1+lam[:,None]*h);f=k*h
 sig2=(e+(v.T*k).sum(axis=0))/m
 dim=R.shape[1] if inter else 1
 b=b0[-dim:]-G[-dim:]@(f*proj)
 def contrast(w):
  w=np.atleast_2d(w);c=w@G[-dim:]
  return w@b,np.sqrt((np.diag(w@inv[-dim:,-dim:]@w.T)[:,None]+(c*c)@f+((w@G0[-dim:])**2).sum(axis=1)[:,None]*h)*sig2)
 if inter:
  a=R.mean().values;r=np.ones(dim)/dim;u=R.columns.isin(core)/3
  W=np.vstack([a,r,u,r-a,u-r,np.eye(dim)])
  labels=['A','B','C','B_A','C_B']+list(R.columns)
 else:W=[[1]];labels=['common']
 bet,se=contrast(W)
 return bet,se,h,sig2,labels
def prob(b,s):return 2*stats.norm.sf(abs(b/s))
def full():
 d=read('private/d');y=np.load('private/y.npy');genes=read('results/genes').query('n_probes>0').gene.tolist()
 for dn in 'AB':
  models=subset(d,dn);rows=[];region=[]
  for ax in axes:
   o={'gene':genes,'axis':ax}
   for name,t in list(models.items())+[('Int',models['M1']),('adj',models['M1']),('adjM3',models['M3']),('adjM4',models['M4']),('adjInt',models['M1'])]:
    inter=name.endswith('Int')
    b,se,h,sig,labs=model(t,y[t.index],ax,inter,name.startswith('adj'))
    o[name+'_lambda']=h;o[name+'_sigma2']=sig
    for i,tag in enumerate(labs):
     if i>=5:
      if name=='Int':region.append(pd.DataFrame(dict(gene=genes,axis=ax,region=tag,beta=b[i],se=se[i])))
      continue
     key=(('adj' if name.startswith('adj') else '')+tag) if inter else name
     o[key]=b[i];o[key+'_se']=se[i];o[key+'_p']=prob(b[i],se[i]);o[key+'_t']=2*stats.t.sf(abs(b[i]/se[i]),t.id.nunique()-3)
   rows.append(pd.DataFrame(o))
  r=pd.concat(rows,ignore_index=True)
  for k in list(r):
   if k.endswith('_p'):r[k[:-2]+'_q']=bh(r[k].values)
   if k.endswith('_t'):r[k[:-2]+'_tq']=bh(r[k].values)
  r=r.copy()
  for k in ['B_A','C_B','A','B','C','M1']:
   r[k+'_lo']=r[k]-stats.norm.ppf(.975)*r[k+'_se'];r[k+'_hi']=r[k]+stats.norm.ppf(.975)*r[k+'_se']
  save(r,'results/MSBB_'+dn+'_estimates');save(pd.concat(region),'results/MSBB_'+dn+'_slopes')
  print(dn,r.groupby('axis').agg({'M1_q':lambda s:(s<.05).sum(),'M1_tq':lambda s:(s<.05).sum()}),r.isna().sum().sum(),flush=True)
  raw=r.loc[r.M1_q<.05,'M1_p'].max()
  for ax in axes:
   rr=r[(r.axis==ax)&(r.M1_q<.05)]
   if not len(rr):continue
   w=y[:,[genes.index(g) for g in rr.gene]]
   tab=[];t=models['M1']
   for did in sorted(t.id.unique()):
    s=t[t.id!=did]
    b,se,h,sig,_=model(s,w[s.index],ax)
    tab.append(pd.DataFrame(dict(gene=rr.gene,axis=ax,omitted=did,n_removed=len(t)-len(s),beta=b[0],se=se[0],p=prob(b[0],se[0]),variance_ratio=h)))
   pd.concat(tab).to_csv('private/LODO_'+dn+'_'+ax+'.tsv.gz',sep='\t',index=False)
   print(dn,ax,len(rr)*t.id.nunique(),raw,flush=True)
if __name__=='__main__':full()
