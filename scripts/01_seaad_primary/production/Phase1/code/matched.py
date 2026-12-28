from analysis import *
def perf(x,col):
 v=x[col];p=x.log2FC_raw
 k=(p!=0)&(v!=0)
 return np.array([v.rank().corr(p.rank()) if len(x)>2 and p.nunique()>1 and v.nunique()>1 else np.nan,(v[k]*p[k]<0).mean()])
def run():
 rng=np.random.default_rng(20261225)
 x=table('backlink_pairs');rows=[];traces=[]
 for ax,y in x.groupby('axis'):
  y=y.copy()
  y['quartile']=y.groupby('cell').median_umi.transform(lambda v:np.ceil(4*v.rank(pct=True)).astype(int))
  for name,keep in [('robust',y.kept),('robust_ratio',y.kept_strong)]:
   d=y[keep]
   if not len(d):continue
   strata=[(v.index,int(keep.loc[v.index].sum())) for _,v in y.groupby(['cell','quartile'])]
   perms=[y.loc[np.concatenate([rng.choice(pool,size=n,replace=False) for pool,n in strata if n])] for k in range(100)]
   for col in ['Nebula','M1_beta']:
    null=np.array([perf(u,col) for u in perms])
    for j,metric in enumerate(['rho','opposite_fraction']):
     orig=perf(y,col)[j];obs=perf(d,col)[j]
     v=null[:,j];v=v[np.isfinite(v)]
     q=np.quantile(v,[.025,.5,.975]) if len(v) else [np.nan]*3
     rows.append([ax,name,col,metric,len(y),len(d),orig,obs,obs-orig,len(v),*q])
     traces.extend([[ax,name,col,metric,i+1,z] for i,z in enumerate(null[:,j])])
 put(pd.DataFrame(rows,columns='axis stage RNA metric n_from n_to before after delta valid random_025 random_median random_975'.split()),'backlink_matched')
 put(pd.DataFrame(traces,columns='axis stage RNA metric draw value'.split()),'backlink_draws')
