from prepare import *
from acquire import a,src
def cache(g,c,z,ix):
 p=P('inputs/cache')/(c+'.npy')
 if p.exists():return np.load(p)
 q=read(src(c))
 assert q.sample_id.equals(z.sample_id) and len(q)==117743
 y=q.summed_counts.to_numpy()
 assert (y>=0).all() and (y==np.floor(y)).all() and (y<=z.total_counts).all()
 if g in z:assert np.array_equal(y,z[g])
 v=np.bincount(ix,weights=y)[1:].astype('int64')
 np.save(p,v);return v
if __name__=='__main__':
 assert P('results/ga_gate.txt').read_text().strip()=='PASS'
 d,z,ix=layout();s=design(d);assert s.shape[1]==10
 jobs={i//20:a.iloc[i:i+20] for i in range(0,len(a),20)}
 while jobs:
  for j,r in list(jobs.items()):
   dest=P(f'logs/A/{j:03}.tsv')
   if dest.exists():del jobs[j];break
   if not all(src(c).exists() for c in r.gene_column):continue
   m={g:cache(g,c,z,ix) for g,c in zip(r.gene,r.gene_column)}
   tmp=dest.with_suffix('.tmp')
   print(time.ctime(),'start',j,flush=True)
   sp.run(['Rscript','--vanilla','code/A.R',str(tmp)],input=pd.concat([s,pd.DataFrame(m)],axis=1).to_csv(sep='\t',index=False),text=True,check=True)
   f=pd.read_table(tmp,keep_default_na=False)
   assert len(f)>0 and f.status.eq('OK').any() and not f.duplicated(['gene','cell','axis','model']).any()
   tmp.rename(dest);del jobs[j]
   print(time.ctime(),j,len(f),f.status.value_counts().to_dict(),len(jobs),'left',flush=True)
   break
  else:time.sleep(12)
 print(time.ctime(),'finished',flush=True)
