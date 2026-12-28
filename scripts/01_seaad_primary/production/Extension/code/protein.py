from common import *
from scipy.stats import rankdata
from collections import defaultdict
def cor(x,y,w):
 def mid(x):
  ix=np.unique(x,return_inverse=True)[1]
  s=np.bincount(ix,weights=w)
  return (np.cumsum(s)-s/2)[ix]-w.sum()/2
 a=mid(x);b=mid(y)
 return (w*a*b).sum()/np.sqrt((w*a*a).sum()*(w*b*b).sum())
def stat(f,ix):
 x=f.M1_beta.values[ix];y=f.log2FC_raw.values[ix]
 g,idx,count=np.unique(f.G.values[ix],return_inverse=True,return_counts=True)
 w=1/count[idx];xr=np.zeros(len(g));yr=np.zeros(len(g))
 xr[idx]=x;yr[idx]=y
 ix2=np.argsort(idx,kind='stable');xs=x[ix2];z=0
 for n in np.unique(count):
  if n>1:
   h=np.where(count==n)[0]
   a=(np.cumsum(count)-count)[h]
   xr[h]=np.median(xs[a[:,None]+np.arange(n)],axis=1)
 return [cor(x,y,np.ones(len(x))),cor(x,y,w),cor(xr,yr,np.ones(len(g)))]
rng=np.random.default_rng(61226192)
data=read(D/'V5_backlink_pairs.tsv')
p0=read(D/'P0_backlink_matched.tsv').query("stage=='strict' and rule=='expanded'")
trace=[];stats=[];diagnostics=[]
for ax in axes:
 f=data[data.axis==ax].reset_index(drop=True).copy()
 f['G']=pd.factorize(f.gene,sort=True)[0]
 f['quartile']=np.ceil(4*f.groupby('cell').median_umi.rank(pct=True)).astype(int)
 f['detect']=f.log2FC_raw.ne(0).astype(int)
 f['mult']=f.groupby('gene').gene.transform('size')
 assert f.groupby('gene').log2FC_raw.nunique().max()==1 and not f.duplicated(['G','cell']).any()
 selected=np.flatnonzero(f.kept_strong)
 target=f.iloc[selected]
 observed=stat(f,selected)
 orig=p0[p0.axis==ax]
 def summarize(label,d):
  for j,key in enumerate(['pair','equal','median']):
   v=d[:,j];o=observed[j];q0,q1,q2=np.percentile(v,[2.5,50,97.5])
   stats.append([ax,label,key,len(selected),target.G.nunique(),o,len(v),q0,q1,q2,(v<=o+1e-12).sum(),(v>=o-1e-12).sum(),v.std(ddof=1),len(np.unique(np.round(v,12)))])
 summarize('P0_pairs',orig[['pair','equal','median']].values)
 items=list(f.groupby('G',sort=True));ng=len(items)
 cellsort=sorted(f.cell.unique())
 ci=f.cell.map({x:i for i,x in enumerate(cellsort)}).values
 M=np.full((ng,len(cellsort)),-1,dtype=int);M[f.G,ci]=f.index
 g=f.G.values[selected];col=ci[selected];hist=np.bincount(np.bincount(g,minlength=ng))
 for label in ['gene','gene_Q']:
  bins=defaultdict(list)
  for gid,u in items:
   key=(tuple(sorted(u.cell)),u.detect.iat[0])
   if label=='gene_Q':key+=(tuple(u.sort_values('cell').quartile),)
   bins[key].append(gid)
  # shuffle all source genes (including empty slots). The same assignment is used in all cells of each slot.
  active=[np.array(v) for v in bins.values() if len(v)>1 and any(i in set(g) for i in v)]
  possible=np.isin(g,np.concatenate(active))
  diagnostics.append([ax,label,len(items),len(bins),len(active),len(selected),len(set(g)),sum(~possible),len(set(g[~possible])),orig.genes.min(),orig.genes.median(),orig.genes.max(),(orig.genes<=len(set(g))).sum(),*np.pad(hist[1:],(0,5-len(hist[1:])))])
  emp=[]
  draws=np.tile(np.arange(ng),(1999,1))
  for block in active:
   draws[:,block]=rng.permuted(draws[:,block],axis=1)
  ids=M[draws[:,g],col]
  assert ids.min()>=0 and np.all(np.diff(np.sort(ids,axis=1),axis=1)>0)
  for k in ['cell','detect','mult']+(['quartile'] if label=='gene_Q' else []):
   assert np.all(f[k].values[ids]==f[k].values[selected])
  np.savez_compressed(P('private')/f'{ax}_{label}.npz',ids=ids)
  for j,ix in enumerate(ids):
   cc=np.bincount(f.G.values[ix],minlength=ng)
   assert np.array_equal(np.bincount(cc),hist)
   val=stat(f,ix)
   emp.append(val);trace.append([ax,label,j,*val,(cc>0).sum(),sum(ix==selected)])
  summarize(label,np.array(emp))
save(pd.DataFrame(stats,columns='axis rule metric pairs genes observed draws low median high le ge sd unique'.split()),'protein_summary')
save(pd.DataFrame(diagnostics,columns='axis rule base_genes strata active pair_n gene_n frozen_pairs frozen_genes P0min P0median P0max P0le repeat1 repeat2 repeat3 repeat4 repeat5'.split()),'protein_support')
save(pd.DataFrame(trace,columns='axis rule draw pair equal median genes identical_slots'.split()),'protein_draws')
