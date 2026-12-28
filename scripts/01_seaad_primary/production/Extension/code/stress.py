from nb import *
d=read(A/'private/Ast.tsv',usecols=range(16))
t=d.drop_duplicates('id').sort_values('id')
assert t.id.tolist()==list(range(84))
ii=np.ascontiguousarray(d.id.values,dtype=np.int64);j=np.array([reg.index(r) for r in d.region])
mi=d[d.region.isin(core)].groupby('id').size().reindex(range(84),fill_value=0).values<3
z=t[axes[1]].values;q=(t.ph.values-t.ph.mean())/t.ph.std()
pr=np.exp(.85*z-.65*q);pr/=pr.sum()
m=d.multi.values;lib=d.lib.values/np.median(d.lib);o=np.log(lib).copy()
tech=m-d.groupby('region').multi.transform('mean').values
sl=np.array([.19,-.04,.12,.27,.02,-.08]);bl=np.array([.25,-.40,.55,-.65,.10,0.])
par=np.array([0.,65.,.16])
def draw(r):
 rng=np.random.default_rng([61226191,r])
 p=np.arange(84)
 v=rng.choice(84,sum(mi),replace=False,p=pr)
 p[mi]=rng.permutation(v);p[~mi]=rng.permutation(np.setdiff1d(np.arange(84),v))
 u=p[ii];b=rng.normal(0,.16,84)
 a=t.age.values[u];s=t.sex.values[u];pm=t.pmi.values[u]
 mu=240*lib*np.exp(b[ii]+bl[j]+sl[j]*z[u]+.12*q[u]+.04*(a-88)/8-.03*s+.03*(pm-7)/4+.08*tech)
 y=rng.negative_binomial(65,65/(65+mu)).astype(float)
 def smd(x):
  h=x[p[~mi]];e=x[p[mi]]
  return (h.mean()-e.mean())/np.sqrt((h.var(ddof=1)+e.var(ddof=1))/2)
 return y,[matrix(j,6,z[u],a,s,pm,m,e) for e in (None,q[u])],smd(z),smd(q)
if __name__=='__main__':
 rows=[]
 for r in range(3000):
  y,XX,zs,qs=draw(r)
  for label,x in zip(['omit_pH','adjust_pH'],XX):
   status,b,se=fit(x,ii,o,y,6,par)
   rows.append([r,label,zs,qs,status,b,se,sl.mean()])
 save(pd.DataFrame(rows,columns='rep model smd_tau smd_pH status beta se truth'.split()),'stress')
 print('stress finished',len(rows))
