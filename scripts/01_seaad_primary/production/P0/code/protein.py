from base import *
x=tab(S/'backlink_pairs.tsv')
rng=np.random.default_rng(6122603);reps=1999
def cache(y):
 g,idx=np.unique(y.gene,return_inverse=True)
 f=y[['M1_beta','log2FC_raw']].values
 signs=(f[:,0]*f[:,1])
 med=y.groupby('gene')[['M1_beta','log2FC_raw']].median().values
 def rank(v):return [np.unique(t,return_inverse=True)[1] for t in v.T]
 return idx,rank(f),rank(med),signs
def corr(t,w):
 def mr(ix):
  a=np.bincount(ix,weights=w)
  return (np.cumsum(a)-a*.5)[ix]-w.sum()*.5
 u=mr(t[0]);v=mr(t[1]);den=np.sqrt((w*u*u).sum()*(w*v*v).sum())
 return (u*v*w).sum()/den if den>0 else np.nan
def stats(c,b=None):
 g,f,med,sg=c
 n=np.bincount(g)
 if b is None:b=np.ones(len(n))
 w=b[g];eq=w/n[g];nonzero=w[sg!=0].sum()
 return np.array([corr(f,w),corr(f,eq),corr(med,b),w[sg<0].sum()/nonzero if nonzero else np.nan])
names=['pair','equal','median','opposite'];res=[];boot=[];mat=[];com=[];by=[]
for ax,y in x.groupby('axis'):
 y=y.copy();y['q']=y.groupby('cell').median_umi.transform(lambda k:np.ceil(4*k.rank(pct=True))).astype(int)
 y['detect']=(y.log2FC_raw!=0).astype(int);y['mult']=y.groupby('gene').gene.transform('size')
 full=cache(y);genes=np.unique(y.gene);base=stats(full)
 for st,keep in [('support',y.kept),('strict',y.kept_strong)]:
  t=y[keep];ct=cache(t);obs=stats(ct)
  for label,f in [('all',y),(st,t)]:
   for cell,g in [('pool',f),*f.groupby('cell')]:
    by.append([ax,label,cell,len(g),g.gene.nunique(),(g.log2FC_raw!=0).sum(),*stats(cache(g))])
  sel=np.searchsorted(genes,np.unique(t.gene))
  b=np.array([rng.multinomial(len(genes),np.ones(len(genes))/len(genes)) for _ in range(reps)])
  diff=np.array([stats(ct,h[sel])-stats(full,h) for h in b])
  boot.extend([[ax,st,j,*row] for j,row in enumerate(diff)])
  for rule,fields in [('legacy',['cell','q']),('expanded',['cell','q','detect','mult'])]:
   sets=[(g.index.values,int(keep.loc[g.index].sum())) for _,g in y.groupby(fields) if keep.loc[g.index].any()]
   fixed=sum(k for g,k in sets if len(g)==k)
   draws=[]
   for j in range(reps):
    ix=np.concatenate([rng.choice(g,k,replace=False) for g,k in sets]);f=y.loc[ix]
    draws.append(stats(cache(f)))
    mat.append([ax,st,rule,j,f.gene.nunique(),*draws[-1]])
   for i,metric in enumerate(names):
    v=np.array(draws)[:,i]
    res.append([ax,st,rule,metric,len(t),t.gene.nunique(),fixed,base[i],obs[i],obs[i]-base[i],*np.nanquantile(diff[:,i],[.025,.975]),*np.nanquantile(v,[.025,.5,.975]),np.sum(v<=obs[i]),np.sum(v>=obs[i])])
  for n,g in t.groupby(t.groupby('gene').gene.transform('size')):
   com.append([ax,st,n,len(g),g.gene.nunique(),*stats(cache(g))])
  print(ax,st,flush=True)
put(pd.DataFrame(res,columns='axis stage rule metric pairs genes fixed before after delta cluster025 cluster975 random025 random50 random975 low high'.split()),'backlink')
put(pd.DataFrame(by,columns=['axis','stage','cell','pairs','genes','nonzero']+names).drop_duplicates(),'backlink_bycell')
put(pd.DataFrame(mat,columns=['axis','stage','rule','draw','genes']+names),'backlink_matched')
put(pd.DataFrame(boot,columns=['axis','stage','draw']+names),'backlink_boot')
put(pd.DataFrame(com,columns=['axis','stage','repeat','pairs','genes']+names),'backlink_multiple')
