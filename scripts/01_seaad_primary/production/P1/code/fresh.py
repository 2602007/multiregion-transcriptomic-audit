"""Secondary independence check. No changes to primary grid or its thresholds."""
import sim
import pandas as pd,numpy as np
sim.setup()
out=[]
for row in sim.grid().itertuples(index=False,name=None):
 if row[0] not in (64,67,75,77,79,81):continue
 for r in range(10000,11000):
  info,model,a,co,k=sim.make(row,r)
  j,b,se=sim.fit(model(a))[:3]
  out.append([row[0],r,info[6],j,b,se])
 print(row[0],len(out),flush=True)
pd.DataFrame(out,columns=['sid','rep','truth','status','b1','e1']).to_csv('results/independent_power.tsv.gz',index=False,sep='\t',na_rep='NA',compression=dict(method='gzip',mtime=0))

