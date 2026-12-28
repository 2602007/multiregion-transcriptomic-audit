from pathlib import Path as P
import numpy as np,pandas as pd,ctypes as ct, time,multiprocessing as mp,sys
from scipy.special import ndtri
from scipy.stats import nbinom
Q=P('private');R=P('results');P0=P('../v0.6_pre_submission')
cells=['Ast','Inh','Exc','Oli','Opc'];reg=['AnG','DFC','HIP','LEC','MEC','MTG']
sel=.0058092069405098;crit=ndtri(1-sel/2)
def quad(n):
 x,w=np.polynomial.hermite_e.hermegauss(n)
 return np.r_[x,np.log(w)+x*x*.5]
nodes=np.r_[quad(9),quad(17)]
fn=ct.CDLL(str(Q/'nb20.dylib')).simfit
fn.argtypes=[ct.c_int]*5+[ct.c_double]+[ct.c_void_p]*6;fn.restype=None
def cal():
 x=pd.read_table('../v0.5_methods_audit/Phase1/results/stage_A.tsv',keep_default_na=False,na_values=['NA'])
 x=x[(x.model=='M1')&(x.axis=='CPS_Global_pTau')&(x.status=='OK')&(x.family=='main')]
 f=x.groupby('cell')[['sigma','phi','median_umi']].median()
 f['signal']=x[x.q<.05].groupby('cell').beta.apply(lambda x:x.abs().median())
 f['fixed_p']=sel;f.to_csv(R/'calibration.tsv',sep='\t')
def setup():
 global cs,designs
 cs=pd.read_table(R/'calibration.tsv',index_col=0)
 designs={}
 for cell in cells:
  x=pd.read_table(P0/'private'/f'{cell}.tsv',usecols=['id','region','lib','age','sex','pmi','multi','CPS_Global_pTau','ph'])
  ids=np.unique(x.id);i=np.searchsorted(ids,x.id);j=np.array([reg.index(z) for z in x.region])
  d=x.drop_duplicates('id').sort_values('id')
  v=np.column_stack([d.CPS_Global_pTau,(d.age-88)/8,d.sex,(d.pmi-7)/4,(d.ph-d.ph.mean())/d.ph.std()])
  l=np.zeros((len(ids),6,2));l[i,j]=np.c_[x.lib/np.median(x.lib),x.multi]
  designs[cell]=l,v
def grid():
 o=[]
 def add(study,cell,n,mask,kind,reps):o.append([len(o),study,cell,n,mask,kind,reps])
 for mask in ['random','balance','smd05','smd10','smd15','observed']:
  for k in ['uniform','moderate','strong','reverse']:add('mechanism','Ast',84,mask,k,6000 if k=='strong' else 1200)
 for cell in cells[1:]:
  for mask in ['random','observed']:
   for k in ['uniform','moderate']:add('class',cell,83 if cell=='Oli' else 84,mask,k,1200)
 for mask in ['random','observed']:
  for k in ['weak','sparse','cancel','qnull','qadjust']:add('stress','Ast',84,mask,k,2000)
 for n in [84,60,48,36]:
  for mask in ['near','subset']:
   for k in ['null','weak','uniform']:add('size','Ast',n,mask,k,5000 if k=='null' else 1000)
 for cell in ['Inh','Ast']:
  for mask in ['near','subset']:
   for k in ['null','uniform']:add('transfer',cell,48,mask,k,5000 if k=='null' else 1000)
 return pd.DataFrame(o,columns='sid study cell N mask kind reps'.split())
def pick(z,loss,how,rng):
 if how=='random':return rng.permutation(len(z))[:loss]
 trg={'balance':0,'smd05':-.5,'smd10':-1,'smd15':-1.5}[how]
 # weighted sampling without replacement via Gumbel top-k, choose nearest across nested candidate groups
 k=rng.gumbel(size=(350,len(z)))+np.repeat([0,.5,1,1.5,2,3,5],50)[:,None]*z
 ix=np.argpartition(-k,loss,axis=1)[:,:loss]
 y=z[ix];a=y.sum(1);b=(y*y).sum(1);n=len(z)-loss
 m=(z.sum()-a)/n;s=(z@z-b-n*m*m)/(n-1)
 v=(m-a/loss)/np.sqrt((s+(b-a*a/loss)/(loss-1))*.5)
 return ix[np.argmin(abs(v-trg))]
def make(row,rep):
 sid,study,cell,n,mask,kind,reps=row
 c=cells.index(cell);lib,v=designs[cell];alln=len(lib)
 seed=[6122701,c,n,rep]
 rng=np.random.default_rng(seed+[1]);ix=np.sort(rng.choice(alln,n,replace=False)) if n<alln else np.arange(n)
 v=v[ix].copy();lib0=lib;lib=lib[ix].copy()
 if mask=='near':
  for j in range(6):
   bad=lib[:,j,0]==0;pool=lib0[lib0[:,j,0]>0,j,:]
   lib[bad,j]=pool[rng.integers(len(pool),size=sum(bad))]
  nbad=round(n*5/48);lib[rng.permutation(n)[:nbad],rng.integers(6,size=nbad)]=0
 has=lib[:,:,0]>0;keep=has[:,[1,4,5]].all(1)
 perm=np.arange(n)
 if mask not in ('near','observed','subset'):
  miss=pick(v[:,0],sum(~keep),mask,rng)
  perm[~keep]=rng.permutation(miss);perm[keep]=rng.permutation(np.setdiff1d(np.arange(n),miss))
 v=v[perm]
 z=v[:,0]
 smd=(z[keep].mean()-z[~keep].mean())/np.sqrt(.5*(z[keep].var(ddof=1)+z[~keep].var(ddof=1))) if sum(~keep)>1 else np.nan
 i,j=np.where(has);cor=np.isin(j,[1,4,5])
 sigma,phi,umi,signal,_=cs.loc[cell].values
 h={'strong':1.,'reverse':-.5,'moderate':.5,'weak':.5,'sparse':.5}.get(kind,0.)
 if study in ['size','transfer']:h=0.
 b=0. if kind in ['cancel','qnull','qadjust','null'] else signal*(.5 if kind=='weak' else 1.)
 diff=signal if kind=='cancel' else h*b
 if kind=='sparse' or (study=='transfer' and cell=='Ast'):phi=12.;umi=10.
 qeff=.12 if kind in ('qnull','qadjust') else 0.
 latent=np.random.default_rng(seed+[2]).normal(0,sigma,n)
 mu=lib[i,j,0]*umi*np.exp(latent[perm][i]+z[i]*(b+np.where(cor,-diff,diff))+qeff*v[i,4])
 gen=np.random.default_rng(seed+[3])
 if study in ['mechanism','class','stress']:
  y=nbinom.ppf(gen.random(len(i)),phi,phi/(phi+mu))
 else:y=gen.negative_binomial(phi,phi/(phi+mu)).astype(float)
 info=[sid,rep,n,sum(keep),len(y),smd,b,b-diff,b+diff,sigma,phi,umi,qeff]
 def model(selected,eq=False):
  ii=i[selected];jj=j[selected];a=lib[ii,jj,1]
  lev,code=np.unique(jj,return_inverse=True)
  t=a-(np.bincount(code,weights=a)/np.bincount(code))[code]
  regx=np.eye(len(lev))[code,1:];x=np.c_[np.ones(len(ii)),v[ii,:4],regx,t]
  if kind=='qadjust':x=np.c_[x,v[ii,4]]
  if eq:x=np.c_[x,regx*z[ii,None]]
  return np.ascontiguousarray(x),ii.astype('int64'),np.log(lib[ii,jj,0]),y[selected],jj
 return info,model,np.ones(len(y),bool),cor,keep[i]

def fit(dat,eq=False,do=False):
 x,i,o,y,j=dat
 ids,count=np.unique(i,return_counts=True)
 if len(ids)<30 or sum(count>=2)<20 or min(np.bincount(j)[np.unique(j)])<10 or np.linalg.matrix_rank(x)<x.shape[1]:return [9,np.nan,np.nan,np.nan,0,0]
 assert x.shape[1]+2<=20 and len(y)<=520 and max(i)<84
 out=np.array([0.,np.nan,np.nan,np.nan,0.,0.])
 fn(*x.shape,len(ids),eq,do,crit,*[v.ctypes.data for v in [x,i,o,y,nodes,out]])
 if do and out[3]==1:
  # A single dropped donor removes at most one per region.
  if len(ids)<31 or min(np.bincount(j))<=10 or sum(count>=2)<=20:out[3]=-1;out[5]=9
 return out.tolist()
def single(row,r):
 info,makeX,allrows,co,k=make(row,r)
 a=fit(makeX(allrows),False,True)
 out=info+a
 for mask in [co,co&k,k]:out+=fit(makeX(mask))[:3]
 if row[1] in ('mechanism','class','stress'):out+=fit(makeX(allrows,True),True)[:3]
 else:out+=[-1,np.nan,np.nan]
 return out
names='sid rep n nc rows smd truth core_true other_true sigma phi umi quality s1 b1 e1 strict deletions fail_del s2 b2 e2 s3 b3 e3 s4 b4 e4 sequal beq eeq'.split()
def batch(t):
 row,start,end=t
 return np.array([single(row,r) for r in range(start,end)])
if __name__=='__main__':
 cal();setup()
 g=grid();g.to_csv(R/'grid.tsv',sep='\t',index=False)
 jobs=[]
 for row in g.itertuples(index=False,name=None):
  n=row[-1]
  for i in range(0,n,100):jobs.append((row,i,min(n,i+100)))
 jobs.sort(key=lambda t: t[0][1] not in ("size","transfer"))
 if len(sys.argv)>2:jobs=[t for t in jobs if not (Q/('block_%03d_%04d.npy'%(t[0][0],t[1]))).is_file()]
 print(len(jobs),sum(t[2]-t[1] for t in jobs),flush=True)
 t=time.time()
 with mp.get_context('fork').Pool(int(sys.argv[1])) as pool:
  for ix,v in enumerate(pool.imap_unordered(batch,jobs)):
   if ix%25==0:print(ix,len(jobs),round(time.time()-t,2),flush=True)
   np.save(Q/('block_%03d_%04d.npy'%(v[0,0],v[0,1])),v)
 print('done',time.time()-t)
