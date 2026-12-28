from nb import *
import multiprocessing as mp,time,sys
def setup():
 global db,par,targets
 db={};targets=[]
 for cl,d,ii,j,m,q in setup_core():
  for ax in axes:
   ix=q[(q.cell==cl)&(q.axis==ax)&q.panel].index
   if not len(ix):continue
   y=np.ascontiguousarray(d[['g'+str(t) for t in ix]].to_numpy(float).T)
   db[cl,ax]=ix,newX(d,j,ax),ii,np.ascontiguousarray(np.log(d.lib.values)),y,m
   targets.extend(ix)
 assert len(targets)==99
 par=read(D/'V5_deep.tsv').query("family=='main'").set_index(['cell','axis','gene']).loc[pd.MultiIndex.from_frame(q[['cell','axis','gene']])][['M1_beta','M1_phi','M1_sigma']].to_numpy(float).copy(order='C')
def job(jobid):
 scheme,mode,start,stop=jobid
 p=P('private')/f'nb_{scheme}_{mode}_{start}.npz'
 if p.exists():return
 tt=[];t0=time.time()
 for (cell,axis),(idx,design,ids,offset,counts,m) in db.items():
  for b in range(start,stop):
   w=m[scheme,mode][b]
   x=design[w];i=ids[w];off=offset[w];yy=np.ascontiguousarray(counts[:,w])
   assert np.linalg.matrix_rank(x)==10 and len(np.unique(i))>=50
   for k,z in enumerate(idx):
    tt.append((b,z,*fit(x,i,off,yy[k],3,par[z])))
 np.savez_compressed(p,rows=np.array(tt))
 print(scheme,mode,start,stop,len(tt),round(time.time()-t0,2),flush=True)
if __name__=='__main__':
 setup()
 jobs=[('random','avail',0,1)]+[(s,k,i,min(1000,i+20)) for i in range(1,1000,20) for s in ['random','burden'] for k in ['avail','full']]
 with mp.get_context('fork').Pool(6) as pool:list(pool.imap_unordered(job,jobs))
 Y=[]
 for s,k,i,stop in jobs:
  df=pd.DataFrame(np.load(f'private/nb_{s}_{k}_{i}.npz')['rows'],columns=['draw','slot','status','beta','se'])
  assert len(df)==99*(stop-i)
  Y.append(df.assign(scheme=s,method=k))
 df=pd.concat(Y).astype({'draw':int,'slot':int,'status':int})
 df.to_csv(O/'mask_NB2_fits.tsv.gz',sep='\t',index=False,na_rep='NA')
