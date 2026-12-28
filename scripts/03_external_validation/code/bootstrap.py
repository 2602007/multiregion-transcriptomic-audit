from model import *
from multiprocessing import get_context
import time,sys
dn,axis=sys.argv[1:3]
def init():
 global base,ids,y,idx
 d=read('private/d'); base=subset(d,dn)['M1'].copy()
 q=read('results/MSBB_'+dn+'_estimates');genes=read('results/genes').query('n_probes>0').gene.tolist()
 sel=q[(q.axis==axis)&(q.M1_q<.05)]
 y=np.load('private/y.npy')[:,[genes.index(g) for g in sel.gene]]
 ids=sorted(base.id.unique())
 idx=[base.index[base.id==j].values for j in ids]
def task(seed):
 rng=np.random.default_rng(seed);D=len(ids)
 sample=rng.integers(0,D,size=D)
 keys=[idx[j] for j in sample]
 t=base.loc[np.concatenate(keys)].copy()
 t['id']=np.repeat(np.arange(D),[len(k) for k in keys])
 sub=subset(t,dn)
 def fit(u):return model(u,y[u.index],axis)[0][0]
 c=sub['M3'].id.nunique()
 if c<30 or sub['M4'].region.nunique()<base.region.nunique() or sub['M4'].region.value_counts().min()<10:return seed,c,0,0,0,0,'support'
 b=fit(t);e=np.minimum(abs(fit(sub['M3'])),abs(fit(sub['M4'])))
 h=np.full(len(b),np.inf)
 for i in np.unique(sample,return_index=True)[1]:
  h=np.minimum(h,abs(fit(t[t.id!=i])))
 assert np.isfinite(h+b+e).all() and np.all(b!=0)
 r=(e<.7*abs(b)).sum();l=(h<.7*abs(b)).sum()
 return seed,c,len(b),l,r,(r-l)/len(b),'ok'
if __name__=='__main__':
 start=time.time()
 with get_context('spawn').Pool(int(os.environ.get("BOOT_CORES","1")),initializer=init) as p,open('results/bootstrap_'+dn+'_'+axis+'.tsv','w') as f:
  print('seed core_n tests lodo region diff status'.replace(' ','\t'),file=f)
  for i,row in enumerate(p.imap(task,range(65001,65400))):
   print(*row,sep='\t',file=f,flush=True)
   if i%10==0:print(i,round(time.time()-start,1),row,flush=True)
