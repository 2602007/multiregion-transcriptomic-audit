"""Independent conditional GLS validation at every fitted variance ratio by block inverse."""
from common import *
from scipy.special import ndtr
d=read('private/d');Y=np.load('private/y.npy')
out=[]
def gls(t,v,x,h):
 ids,idx,n=np.unique(t.id,return_inverse=True,return_counts=True)
 sr=np.zeros((len(ids),x.shape[1]));np.add.at(sr,idx,x)
 ys=np.zeros((len(ids),v.shape[1]));np.add.at(ys,idx,v)
 V=[];beta=[];var=[];score=[]
 S=x.T@x;F=x.T@v
 for i in range(0,len(h),256):
  sl=slice(i,i+256);u=h[sl]
  a=u[:,None]/(1+u[:,None]*n)
  K=S-((a[:,:,None]*sr).transpose(0,2,1)@sr)
  b=F[:,sl].T-(a*ys[:,sl].T)@sr
  inv=np.linalg.inv(K)
  theta=(inv@b[:,:,None])[:,:,0]
  e=v[:,sl]-x@theta.T;er=ys[:,sl].T-theta@sr.T
  phi=((e**2).sum(axis=0)-(a*er**2).sum(axis=1))/(len(t)-x.shape[1])
  W=sr/(1+u[:,None,None]*n[None,:,None])
  score.append(((n/(1+u[:,None]*n)).sum(1)-(W*(W@inv)).sum((1,2))-((er/(1+u[:,None]*n))**2).sum(1)/phi))
  V.append(inv*phi[:,None,None]);beta.append(theta);var.append(phi)
 return np.vstack(beta),np.concatenate(V),np.concatenate(score)
def check(t,dn,k,axis,r,genes,omit=None):
 g=pd.get_dummies(t.region,dtype=float);nx=g.shape[1];xx=t[axis+'_z'].values[:,None]
 extra=[t.age_z]
 if k.startswith('adj'):extra+=[t[['ph_z','pmi_min']],pd.get_dummies(t[['sex','race']],drop_first=True,dtype=float)]
 inter=k.endswith('Int')
 X=np.column_stack([*extra,g,g.values*xx if inter else xx]);u=Y[t.index][:,genes]
 h=r[k+'_lambda'].to_numpy() if omit==None else r.variance_ratio.to_numpy()
 b,V,s=gls(t,u,X,h)
 if inter:
  a=g.mean().values;j=np.repeat(1/nx,nx);c=np.isin(g.columns,core)/3
  L=np.vstack([a,j,c,j-a,c-j]);keys=[('adj' if k.startswith('adj') else '')+v for v in ['A','B','C','B_A','C_B']]
 else:L=np.ones((1,1));keys=[k]
 z=L.shape[1];p=b[:,-z:]@L.T;se=np.sqrt(((L@V[:,-z:,-z:])*L).sum(axis=2))
 ob=r[keys].values if omit==None else r[['beta']].values
 os=r[[v+'_se' for v in keys]].values if omit==None else r[['se']].values
 op=r[[v+'_p' for v in keys]].values if omit==None else r[['p']].values
 diffs=[np.max(abs(p-ob)),np.max(abs(os-se)),np.max(abs(2*ndtr(-abs(p/se))-op)),np.max(np.where(h==0,np.maximum(-s,0),abs(s)))]
 out.append([dn,k,axis,len(p),p.size,*diffs])
for dn in 'AB':
 m=subset(d,dn);o=read('results/MSBB_'+dn+'_estimates')
 for ax in axes:
  r=o[o.axis==ax]
  for k in ['M1','M2','M3','M4','M1c','Int','adj','adjM3','adjM4','adjInt']:
   t=m[k[3:] if k in ['adjM3','adjM4'] else (k if k in m else 'M1')]
   check(t,dn,k,ax,r,np.arange(len(r)))
  t=m['M1'];sel=(r.M1_q<.05).values
  l=pd.read_table('private/LODO_'+dn+'_'+ax+'.tsv.gz',keep_default_na=False,float_precision='round_trip')
  for did,uu in l.groupby('omitted'):
   assert uu.gene.tolist()==r.gene[sel].tolist()
   check(t[t.id!=did],dn,'LODO',ax,uu,sel,did)
  print(dn,ax,'done',flush=True)
a=pd.DataFrame(out,columns='design model axis fits contrasts max_beta max_SE max_p max_score'.split())
a=a.groupby(['design','model','axis']).agg({'fits':'sum','contrasts':'sum','max_beta':'max','max_SE':'max','max_p':'max','max_score':'max'}).reset_index()
save(a,'results/GLS_checks')
print(a.iloc[:,3:5].sum(),a.iloc[:,5:].max())
assert a.iloc[:,5:8].max().max()<1e-8 and a.max_score.max()<1.e-4
print('PASS | block inverse of all mixed models, decision probabilities and REML scores')
