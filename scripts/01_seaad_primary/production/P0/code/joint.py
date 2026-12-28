from base import *
import ctypes as ct,multiprocessing as mp,time,sys
fn=ct.CDLL(str(Q/'fit.dylib')).run
fn.argtypes=[ct.c_int]*3+[ct.c_void_p]*8;fn.restype=None
def cont(x):return np.ascontiguousarray(x,dtype='float64')
def quadr(k):
 u,w=np.polynomial.hermite_e.hermegauss(k)
 return np.r_[u,np.log(w)+u*u/2]
quad=np.r_[quadr(9),quadr(17)]
ka=np.load(Q/'mask.npy')
def fit(task):
 c,ax,j,first,last,start,end=task
 a=np.load(Q/f'{c}_{ax}_{j}.npz')
 ix=a['idx'][first:last];out=np.empty((len(ix),end-start,2))
 x=cont(a['x']);id=np.ascontiguousarray(a['id'],dtype='int64');off=cont(a['off'])
 assert (np.diff(id)>=0).all() and max(np.bincount(id))<=6 and x.shape[1]<=16
 mask=np.ascontiguousarray(ka[start:end,:,cls.index(c)],dtype='uint8')
 y=cont(a['y'][first:last]);theta=np.linalg.lstsq(x,(np.log(y+.5)-off).T,rcond=None)[0].T
 pars=a['pars'][first:last];theta[:,1]=pars[:,0];theta=cont(np.c_[theta,np.log(pars[:,1:])])
 for h in range(len(y)):
  fn(*x.shape,len(mask),*[v.ctypes.data for v in [x,id,off,y[h],theta[h],quad,mask,out[h]]])
 return j,ix,out
if __name__=='__main__':
 start,end,workers=map(int,sys.argv[1:4]);t=time.time();v=np.full((2,2821,end-start,2),np.nan)
 tasks=[]
 for c in cls:
  for ax in axes:
   for j in [1,2]:
    size=len(np.load(Q/f'{c}_{ax}_{j}.npz')['idx'])
    tasks.extend((c,ax,j,i,i+10,start,end) for i in range(0,size,10))
 if len(sys.argv)>4:tasks=tasks[::int(sys.argv[4])]
 with mp.get_context('fork').Pool(workers) as pool:
  for ii,(j,ix,out) in enumerate(pool.imap_unordered(fit,tasks)):
   v[j-1,ix]=out
   if (ii+1)%25==0:print(ii+1,len(tasks),round(time.time()-t,1),flush=True)
 print('duration',time.time()-t,'fits',np.isfinite(v[:,:,:,1]).sum(),np.unique(v[:,:,:,1],return_counts=True))
 np.save(Q/f'joint_{start}_{end}',v)
 if start==0:
  a=inp()
  for j in [0,1]:
   e=np.abs(a[['M4_beta','M3_beta'][j]]-v[j,:,0,0]);print(e.describe(),(e>1e-5).sum())
