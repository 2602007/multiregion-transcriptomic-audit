from base import *
import subprocess, time
l,m,z=data();a=inp();y=counts(a);k=np.load(Q/'mask.npy')
for i,c in enumerate(cls):
 d=l[l.cell==c]; j=a[a.cell==c].index
 cols=['id','region','lib','age','sex','pmi','multi','ht','nuc','ph','SA','pc1','pc2','pc3']+axes
 pd.concat([d[cols].reset_index(drop=True),pd.DataFrame(y[d.ix][:,j],columns=['g'+str(u) for u in j])],axis=1).to_csv(Q/f'{c}.tsv',index=False,sep='\t')
 np.savetxt(Q/f'{c}_mask.tsv',k[:,:,i],fmt='%i',delimiter='\t')
for start,end in [(0,101),(101,400),(400,700),(700,1000)]:
 path=Q/f'joint_{start}_{end}.npy'
 while not path.exists():time.sleep(5)
 time.sleep(2);v=np.load(path);r=[]
 for j,idx,b in zip(*np.where(v[:,:,:,1]>0)):
  if start+b>0:r.append([j,idx,b+start,'rescue',np.nan])
 rng=np.random.default_rng(323+start)
 for (c,ax),g in a.groupby(['cell','axis']):
  for j in (0,1):
   for h in rng.choice(g.index,4,replace=False):
    b=rng.integers(max(0,1-start),end-start)
    if np.isfinite(v[j,h,b,0]):r.append([j,h,b+start,'verify',v[j,h,b,0]])
 d=pd.DataFrame(r,columns=['j','idx','draw','role','cpp']).join(a[['axis','cell','gene']],on='idx')
 d.to_csv(Q/f'rescue_{start}.tsv',sep='\t',index=False,na_rep='NA')
 print(start,len(d),flush=True)
 subprocess.run(['Rscript','--vanilla','code/rescue.R',str(start)],check=True)
